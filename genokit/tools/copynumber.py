"""Cancer genomics: copy-number segmentation (CBS), purity/ploidy estimation, and clonal structure from CCFs."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .. import synth_cancer
from ..core_cbs import breakpoint_scores, robust_sd, segment
from ..core_purity import fit_purity_ploidy, folded_baf
from ..core_util import split_truth
from ..registry import Param, Tool, register
from ..results import Result


def _col(df: pd.DataFrame, names, what: str, required: bool = True):
    low = {c.lower(): c for c in df.columns}
    for n in names:
        if n in low:
            return df[low[n]]
    if required:
        raise ValueError(f"missing column for {what}: expected one of {list(names)}; found {list(df.columns)}")
    return None


def log2_ratios(df: pd.DataFrame, centre: str = "total") -> np.ndarray:
    """log2 copy ratio per bin: from a log2 column, or log2(tumour/normal) after scaling both to the same total
    ('total', keeps the genome-average ratio at 1 so purity_ploidy's model holds) or centring the median at 0."""
    lr = _col(df, ["log2", "log2r", "log2_ratio", "log2ratio"], "log2 ratio", required=False)
    if lr is None:
        t = _col(df, ["tumor", "tumour", "tumor_depth", "tumour_depth", "t_depth"], "tumour depth").astype(float)
        n = _col(df, ["normal", "normal_depth", "n_depth"], "normal depth").astype(float)
        ok = (t > 0) & (n > 0)
        lr = np.full(len(df), np.nan)
        lr[ok] = np.log2((t[ok] / t[ok].sum()) / (n[ok] / n[ok].sum()))
        if centre == "median":
            lr = lr - np.nanmedian(lr)
    else:
        lr = lr.to_numpy(float)
        if centre == "median":
            lr = lr - np.nanmedian(lr)
    return np.asarray(lr, float)


def segment_bins(df: pd.DataFrame, alpha=0.01, min_bins=3, undo_sd=1.0, nperm=100, centre="total"):
    """CBS per chromosome. Returns (segments DataFrame, bin log2 ratios, fitted value per bin, change-point indices)."""
    if df is None or len(df) == 0:
        raise ValueError("the bin table is empty")
    chrom = _col(df, ["chrom", "chromosome", "chr", "contig"], "chromosome").astype(str).to_numpy()
    start = _col(df, ["start"], "start").to_numpy()
    end = _col(df, ["end", "stop"], "end").to_numpy()
    baf = _col(df, ["baf", "b_allele_freq"], "BAF", required=False)
    lr = log2_ratios(df, centre)
    good = np.isfinite(lr)
    sigma = robust_sd(lr[good])
    fitted = np.full(len(df), np.nan)
    rows, cps = [], []
    for c in pd.unique(chrom):
        idx = np.nonzero((chrom == c) & good)[0]
        if not len(idx):
            continue
        for k, (a, b) in enumerate(segment(lr[idx], sigma, alpha, nperm, min_bins, undo_sd, seed=len(rows))):
            sel = idx[a:b]
            if k:
                cps.append(int(sel[0]))
            val = float(np.log2(np.mean(2 ** lr[sel])))
            fitted[sel] = val
            bf = float(np.nanmedian(baf.to_numpy(float)[sel])) if baf is not None else float("nan")
            rows.append([c, int(start[sel[0]]), int(end[sel[-1]]), len(sel), round(val, 4), round(bf, 4)])
    seg = pd.DataFrame(rows, columns=["chrom", "start", "end", "n_bins", "log2r", "baf"])
    return seg, lr, fitted, cps, sigma


def _run_cnv(data, alpha, min_bins, undo_sd, nperm, centre):
    df, truth = split_truth(data, "table")
    seg, lr, fitted, cps, sigma = segment_bins(df, alpha, min_bins, undo_sd, nperm, centre)
    res = Result(title="Copy-number segmentation (CBS)")
    res.metric("Segments", len(seg), help="Regions of constant copy ratio found by circular binary segmentation.")
    res.metric("Change points", len(cps), help="Boundaries between segments inside chromosomes.")
    res.metric("Bin noise (SD)", sigma, "log2", help="Robust noise estimate from neighbouring-bin differences; changes "
               "much smaller than this are hard to detect.")
    if truth:
        chrom = df["chrom"].astype(str).to_numpy()
        chrom_starts = {i for i in range(1, len(chrom)) if chrom[i] != chrom[i - 1]}
        tb = [b for b in truth["breaks"] if b not in chrom_starts]
        tp, fp, fn = breakpoint_scores(cps, tb, tol=2)
        res.metric("Breakpoint recall", tp / max(tp + fn, 1), help="True change points found within +-2 bins.")
        res.metric("Breakpoint precision", tp / max(tp + fp, 1), help="Reported change points that are real "
                   "(within +-2 bins).")
        res.metric("Segment-mean error", float(np.nanmean(np.abs(fitted - truth["true_log2"]))), "log2",
                   help="Mean absolute difference between the fitted and the true log2 ratio over all bins.")
    x = np.arange(len(lr))
    series = [{"name": "bins", "x": x, "y": lr, "kind": "scatter", "color": "#7d8bb0"},
              {"name": "segments", "x": x, "y": fitted, "kind": "line", "width": 3}]
    if truth:
        series.append({"name": "truth", "x": x, "y": truth["true_log2"], "kind": "line", "dash": True})
    chroms = list(pd.unique(df["chrom"].astype(str)))
    res.plot("Genome-wide log2 copy ratio", series, xlabel="bin (" + ", ".join(chroms) + " in order)",
             ylabel="log2 tumour / normal", caption="Dots: bins. Solid: CBS segment means. Dashed: simulated truth.")
    res.table("Segments", list(seg.columns), seg.values.tolist(),
              caption="Feed this table to purity_ploidy (it uses log2r, baf and n_bins).")
    res.note("Gains sit above 0 and losses below; the step sizes are compressed by normal-cell contamination "
             "(purity < 1), which is why purity and ploidy must be estimated before copy numbers can be read off.")
    return res


register(Tool(
    id="cnv_segment", title="Copy-number segmentation (CBS)", area="Cancer genomics", level="advanced",
    summary="Split a tumour/normal read-depth profile into segments of constant copy ratio with circular binary "
            "segmentation.",
    help="""**What it does.** Turns noisy per-bin read depths into a few *segments* of constant copy ratio: the gains,
losses and deletions of a tumour genome. The output table (with a B-allele fraction per segment when bins carry one)
is the input for purity and ploidy estimation.

**When to use it.** Exome, panel or low-pass whole-genome sequencing of tumours (and CNV detection in general), after
counting reads in fixed bins (e.g. 100 kb) for the tumour and a matched or pooled normal.

**How it works.** The *log2 ratio* per bin is log2(tumour share / normal share), with both libraries scaled to the
same total (`centre = total`, so the genome average is 0) or centred on the median. For each chromosome, CBS considers
every arc i..j and computes Z = (mean inside - mean outside) / (sigma sqrt(1/L + 1/(n - L))), with sigma the robust
bin noise. If max |Z| beats the permutation null (bins shuffled `nperm` times, level `alpha`) the chromosome is cut
there and each piece is searched again. Neighbouring segments closer than `undo_sd` x sigma are merged.

**Pitfalls.** GC content and mappability bias read depth; real pipelines correct for them first (CNVkit, ichorCNA).
Short events need several bins (`min_bins`). Very noisy bins (low coverage, FFPE) give over-segmentation; raise
`undo_sd`. Median centring assumes most of the genome has the typical copy number, which fails in highly aneuploid
tumours; the purity model here expects the `total` centring.

**On the demo data.** 900 synthetic 100 kb bins on 7 chromosomes from a tumour of purity 0.65 with 13 true segments
(copy numbers 0-5, including loss of heterozygosity), about 250 reads per bin; truth is drawn dashed.""",
    input_kind="table", run=_run_cnv, demo=lambda: synth_cancer.bins_demo(),
    input_help="CSV/TSV of bins in genome order: chrom, start, end and either tumor + normal read counts or a log2 "
               "column (log2 / log2r); optional baf (mirrored B-allele fraction of het SNPs, 0.5-1).",
    params=[
        Param("alpha", "Significance level", "float", 0.01, "Permutation-test level for accepting a change point. "
              "Smaller = fewer, more certain segments.", 1e-4, 0.2, 0.005),
        Param("min_bins", "Min bins per segment", "int", 3, "Shortest segment allowed, in bins.", 1, 50, 1,
              unit="bins"),
        Param("undo_sd", "Merge below (SD)", "float", 1.0, "Merge neighbouring segments whose means differ by less "
              "than this many noise SDs (0 = never merge).", 0, 5, 0.1, unit="SD"),
        Param("nperm", "Permutations", "int", 100, "Shuffles used to build the null distribution of max |Z|.",
              20, 1000, 10),
        Param("centre", "Centring", "choice", "total", "'total': scale tumour and normal to equal totals (genome "
              "average = 0, needed by purity_ploidy); 'median': put the median bin at 0.", choices=["total", "median"]),
    ],
    references=["Olshen A.B., Venkatraman E.S., Lucito R., Wigler M. (2004) Circular binary segmentation for the "
                "analysis of array-based DNA copy number data. Biostatistics 5:557-572.",
                "Venkatraman E.S., Olshen A.B. (2007) A faster circular binary segmentation algorithm for the analysis "
                "of array CGH data. Bioinformatics 23:657-663.",
                "Talevich E. et al. (2016) CNVkit: genome-wide copy number detection and visualization from targeted "
                "DNA sequencing. PLoS Comput Biol 12:e1004873."],
    tags=["cancer", "copy number", "CNV", "segmentation", "CBS", "log2 ratio"],
))


# ---- purity and ploidy ------------------------------------------------------------------------------------------
def _run_purity(data, max_cn, sd_log2, sd_baf, baf_sd):
    df, truth = split_truth(data, "table")
    if df is None or len(df) == 0:
        raise ValueError("the segment table is empty")
    lr = _col(df, ["log2r", "log2", "log2_ratio", "log2ratio"], "segment log2 ratio").to_numpy(float)
    baf = _col(df, ["baf"], "BAF", required=False)
    w = _col(df, ["n_bins", "bins", "weight"], "weight", required=False)
    if w is None and {"start", "end"} <= set(df.columns):
        w = df["end"] - df["start"]
    w = np.ones(len(df)) if w is None else w.to_numpy(float)
    ok = np.isfinite(lr) & (w > 0)
    f = fit_purity_ploidy(lr[ok], None if baf is None else baf.to_numpy(float)[ok], w[ok], max_cn=max_cn,
                          sd_log2=sd_log2, sd_baf=sd_baf, baf_sd=baf_sd)
    p, psi = f["purity"], f["ploidy"]
    res = Result(title="Tumour purity and ploidy")
    res.metric("Purity", p, help="Fraction of cells in the sample that are tumour cells.")
    res.metric("Ploidy", psi, help="Average copy number of the tumour genome (2 = diploid, ~4 after whole-genome "
               "doubling).")
    if truth:
        res.metric("True purity", truth["purity"], help="Purity used to simulate the data.")
        res.metric("True ploidy", round(truth["ploidy"], 3), help="Length-weighted mean of the true copy numbers.")
        segs = truth["segments"]
        if len(segs) == ok.sum():
            res.metric("Copy-number accuracy", float(np.mean(f["cn"] == segs.cn.values[ok])), help="Fraction of "
                       "segments given the true integer total copy number.")
            res.metric("Minor-CN accuracy", float(np.mean(f["minor"] == segs.minor.values[ok])), help="Fraction of "
                       "segments with the true minor-allele copy number (0 = loss of heterozygosity).")
    S = np.log10(f["score"] + 1e-3)
    img = np.kron(S[::-1], np.ones((3, 2)))
    yi = (len(f["purities"]) - 1 - int(np.argmin(np.abs(f["purities"] - p)))) * 3 + 1.5
    xi = int(np.argmin(np.abs(f["ploidies"] - psi))) * 2 + 1
    ov = [{"x": [xi], "y": [yi], "color": "#3dff8f", "r": 6}]
    if truth:
        yt = (len(f["purities"]) - 1 - int(np.argmin(np.abs(f["purities"] - truth["purity"])))) * 3 + 1.5
        xt = int(np.argmin(np.abs(f["ploidies"] - truth["ploidy"]))) * 2 + 1
        ov.append({"x": [xt], "y": [yt], "color": "#ff6b3d", "r": 10})
    res.image("Fit score over purity (rows, 1.0 at top) x ploidy (columns, 1.5 to 5)", img,
              "Dark = good fit (log10 score). Green circle: best solution" + ("; orange: truth." if truth else "."),
              cmap="magma", overlay=ov)
    dna = p * f["cn"] + 2 * (1 - p)
    exp_lr = np.log2(np.maximum(dna / (p * psi + 2 * (1 - p)), 1e-3))
    exp_b = folded_baf(1 - (p * f["minor"] + (1 - p)) / np.maximum(dna, 1e-9), baf_sd)
    x = np.arange(ok.sum())
    levels = [{"name": f"CN {n}" if n in (0, 2, 4) else "", "x": [-0.5, ok.sum() - 0.5],
               "y": [float(np.log2(max((p * n + 2 * (1 - p)) / (p * psi + 2 * (1 - p)), 1e-3)))] * 2,
               "kind": "line", "dash": True, "width": 1, "color": "#56607a"} for n in range(0, 7)]
    res.plot("Segment log2 ratios against the integer copy-number ladder",
             levels + [{"name": "segments", "x": x, "y": lr[ok], "kind": "scatter"}],
             xlabel="segment", ylabel="log2 ratio",
             caption="Dashed lines: where segments of copy number 0..6 should sit for the fitted purity and ploidy.")
    rows = [[*df.loc[ok, [c for c in ("chrom", "start", "end") if c in df.columns]].values[i].tolist(),
             round(float(lr[ok][i]), 3), round(float(exp_lr[i]), 3),
             None if baf is None else round(float(baf.to_numpy(float)[ok][i]), 3), round(float(exp_b[i]), 3),
             int(f["cn"][i]), int(f["minor"][i])] for i in range(ok.sum())]
    cols = [c for c in ("chrom", "start", "end") if c in df.columns] + ["log2r", "expected log2r", "baf",
                                                                       "expected baf", "total CN", "minor CN"]
    res.table("Segments with integer copy numbers", cols, rows)
    alt = f["alternative"]
    if alt:
        res.note(f"Best fit: purity {p:.2f}, ploidy {psi:.2f}. The best solution with a clearly different ploidy is "
                 f"purity {alt['purity']:.2f}, ploidy {alt['ploidy']:.2f} (score {alt['score']:.2f} vs "
                 f"{f['best_score']:.2f}). Purity and ploidy trade off: a sample that looks like 'purity p, ploidy 2' "
                 "can often also be explained by a lower purity and a doubled genome. "
                 + ("B-allele fractions break most of these ties." if f["used_baf"] else
                    "Without a BAF column the fit uses log2 ratios only and such ties are common: add BAF if you can."))
    return res


register(Tool(
    id="purity_ploidy", title="Tumour purity and ploidy", area="Cancer genomics", level="advanced",
    summary="Estimate the tumour-cell fraction and average copy number by fitting integer copy numbers to segment "
            "log2 ratios and B-allele fractions.",
    help="""**What it does.** Estimates tumour *purity* (fraction of tumour cells in the sample) and *ploidy* (average
copy number of the tumour genome) and assigns every segment an integer total and minor copy number, in the spirit of
ABSOLUTE, ASCAT and FACETS.

**When to use it.** After copy-number segmentation (cnv_segment) of a tumour. Purity is needed to interpret VAFs
(cancer cell fractions, clonality), to call homozygous deletions and amplifications, and as QC (low purity hides
mutations).

**How it works.** With purity p and ploidy psi, a segment with n tumour copies has expected copy ratio
R = (p n + 2(1-p)) / (p psi + 2(1-p)) and, with m copies of the minor allele, an expected major-allele fraction
b = 1 - (p m + 1 - p) / (p n + 2(1-p)) at heterozygous SNPs. Observed mirrored BAF is pushed above b by noise, so the
model uses the folded-normal mean with per-SNP SD `baf_sd`. Every (p, psi) on a grid (p 0.10-1.00 by 0.01, psi
1.5-5.0 by 0.02) is scored: each segment takes its best (n, m), the squared standardised residuals (`sd_log2`,
`sd_baf`) are averaged with segment-length weights, and a self-consistency term requires psi to equal the mean of the
assigned n. The lowest score wins.

**Pitfalls.** Purity and ploidy are partly *degenerate*: a diploid tumour at purity p and a tetraploid one at lower
purity can explain the same log2 ratios, and without BAF the fit cannot tell them apart. Subclonal copy-number changes
fit no integer state well. Very low purity (< 0.2) flattens everything towards 0. Always inspect the score map and the
alternative solution.

**On the demo data.** 13 segments from a synthetic tumour of purity 0.65 and ploidy ~2.54 (copy numbers 0-5, two LOH
segments), with log2 ratios and BAFs averaged from simulated bins (orange circle = truth).""",
    input_kind="table", run=_run_purity, demo=lambda: synth_cancer.segments_demo(),
    input_help="CSV/TSV of segments: log2r (log2 copy ratio, genome average = 0), optional baf (mirrored B-allele "
               "fraction, 0.5-1) and n_bins (or start/end) as weights; e.g. the Segments table of cnv_segment.",
    params=[
        Param("max_cn", "Max copy number", "int", 8, "Highest integer total copy number a segment may take.", 2, 20, 1),
        Param("sd_log2", "log2 ratio tolerance", "float", 0.08, "Expected SD of a segment's log2 ratio around its "
              "integer level; smaller trusts log2 ratios more.", 0.01, 1, 0.01, unit="log2"),
        Param("sd_baf", "BAF tolerance", "float", 0.03, "Expected SD of a segment's BAF around its model value; "
              "smaller trusts BAF more.", 0.005, 0.3, 0.005),
        Param("baf_sd", "Per-SNP BAF noise", "float", 0.05, "SD of a single SNP's BAF (about sqrt(0.25 / SNP depth)); "
              "used to correct the upward bias of mirrored BAF.", 0, 0.3, 0.005),
    ],
    references=["Carter S.L. et al. (2012) Absolute quantification of somatic DNA alterations in human cancer. "
                "Nat Biotechnol 30:413-421.",
                "Van Loo P. et al. (2010) Allele-specific copy number analysis of tumors. PNAS 107:16910-16915.",
                "Shen R., Seshan V.E. (2016) FACETS: allele-specific copy number and clonal heterogeneity analysis "
                "tool for high-throughput DNA sequencing. Nucleic Acids Res 44:e131."],
    tags=["cancer", "purity", "ploidy", "copy number", "ABSOLUTE", "ASCAT", "BAF", "LOH"],
))

from . import clonal as _clonal  # noqa: E402,F401  (clonal_ccf: own module, keeps this file under 500 lines)
