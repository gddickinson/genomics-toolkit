"""Mutational signatures: build the SBS96 catalogue, extract signatures de novo (NMF), refit known signatures (NNLS).

The demo signatures (SYN-A ... SYN-F, synth_signatures.py) are synthetic; no COSMIC data is bundled.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import pearsonr

from .. import core_signatures as cs
from ..core_util import need, split_truth
from ..formats_aln import Vcf, write_vcf
from ..registry import Param, Tool, register
from ..results import Result
from ..synth_genome import demo_genome
from ..synth_signatures import plant_mutations, synthetic_catalogues, synthetic_signatures

COLOURS = ["#3ee8ff", "#7d7d7d", "#ff5a5a", "#c6d4ee", "#a6ff3e", "#ffb3c7"]  # one per class, C>A ... T>G
AREA = "Mutational signatures"
SIG_REFS = [
    "Alexandrov LB, Nik-Zainal S, Wedge DC, Campbell PJ, Stratton MR (2013) Deciphering signatures of mutational "
    "processes operative in human cancer. Cell Rep 3:246-259.",
    "Alexandrov LB et al. (2013) Signatures of mutational processes in human cancer. Nature 500:415-421.",
    "Alexandrov LB et al. (2020) The repertoire of mutational signatures in human cancer. Nature 578:94-101.",
]


def sbs_plot(res, title, v, caption="", ylabel="mutations"):
    """96 bars, one coloured series per substitution class (x = type index 0-95)."""
    series = [{"name": c, "kind": "bar", "color": COLOURS[i], "x": list(range(16 * i, 16 * i + 16)),
               "y": list(np.asarray(v, float)[16 * i:16 * i + 16])} for i, c in enumerate(cs.CLASSES)]
    res.plot(title, series, "SBS96 type (16 contexts per class, 5'-base then 3'-base A,C,G,T)", ylabel, caption)


# ---- sbs96_catalog ------------------------------------------------------------------------------------------------
def _cat_demo():
    g = demo_genome()
    S, names = synthetic_signatures(["SYN-A", "SYN-C"])
    expo = np.array([0.7, 0.3])
    vs, drawn = plant_mutations(g.ref, S, expo, 300)
    return {"fasta": g.ref, "vcf": Vcf(vs), "truth": {"drawn": drawn,
            "expected": S @ expo, "names": names, "exposure": expo}}


def _cat_run(data, pass_only):
    data, truth = split_truth(data)
    ref = need(data, "fasta", "a reference FASTA (.fa) so the bases around each SNV can be looked up")
    vcf = need(data, "vcf", "a VCF (.vcf) of somatic SNVs")
    vs = [v for v in vcf.variants if not pass_only or v.filter in ("PASS", ".")]
    counts, info = cs.catalogue(vs, ref)
    res = Result(title="SBS96 mutational catalogue")
    res.metric("SNVs counted", info["used"], help="SNVs placed in one of the 96 classes.")
    res.metric("Skipped", sum(v for k, v in info.items() if k != "used"),
               help="Indels/MNVs, REF not matching the reference, unknown contig, N or contig-edge context, or failed "
                    "FILTER (when 'PASS only').")
    frac = counts / max(counts.sum(), 1)
    res.metric("C>T share", frac[32:48].sum(), help="Fraction of SNVs that are C>T (G>A): the commonest class in most "
                                                    "cancers (deamination of methylated cytosine).")
    if truth:
        res.metric("Matches drawn counts", float(np.array_equal(counts, truth["drawn"])),
                   help="1 if the catalogue equals the counts of the SBS96 types drawn by the simulator exactly.")
        res.metric("Cosine to expected", cs.cosine(counts, truth["expected"]),
                   help="Cosine similarity of the catalogue to the expected spectrum (signature mix it was drawn "
                        "from); below 1 only because of sampling noise from 300 mutations.")
    sbs_plot(res, "SBS96 catalogue", counts, "Bars grouped by substitution class (pyrimidine of the mutated pair).")
    if truth:
        sbs_plot(res, "Expected spectrum (truth)", truth["expected"] * counts.sum(),
                 f"{' + '.join(f'{e:.0%} {n}' for n, e in zip(truth['names'], truth['exposure']))}, scaled to the "
                 "number of SNVs.", "expected mutations")
    res.plot("Substitution classes", [{"name": "fraction", "kind": "bar", "x": list(range(6)),
             "y": [frac[16 * i:16 * i + 16].sum() for i in range(6)]}],
             "class: 0 C>A, 1 C>G, 2 C>T, 3 T>A, 4 T>C, 5 T>G", "fraction of SNVs")
    res.table("SBS96 counts", ["MutationType", "count", "fraction"],
              [[t, int(c), round(float(f), 5)] for t, c, f in zip(cs.SBS96, counts, frac)])
    res.attach("sbs96_catalogue.csv", cs.matrix_to_table(counts[:, None], ["sample"]).to_csv(index=False))
    if "vcf" in data and truth:
        res.attach("demo_somatic.vcf", write_vcf(vs, {c: len(s) for c, s in ref.items()}))
    res.note("Read the plot left to right: six coloured blocks (C>A, C>G, C>T, T>A, T>C, T>G), each with 16 bars "
             "for the 5' and 3' neighbours. The demo mix is dominated by SYN-A (C>T before G), so the C>T block "
             "peaks at the xCG contexts. Feed several samples' catalogues to `signatures_extract` or "
             "`signatures_refit`.")
    return res


register(Tool(
    id="sbs96_catalog", title="SBS96 mutational catalogue", area=AREA, level="advanced",
    summary="Count somatic SNVs in the 96 single-base-substitution classes (substitution x 5' and 3' neighbour).",
    help="""**What it does.** Turns a list of somatic SNVs into a *mutational catalogue*: counts of the 96 SBS types
(6 substitution classes x 16 trinucleotide contexts). This 96-number profile is the input to signature analysis.

**When to use it.** After somatic calling (`somatic_caller`), to see which mutational processes (UV light, tobacco,
APOBEC, defective mismatch repair...) shaped a tumour genome.

**How it works.** For each SNV the reference base and its two neighbours are read from the FASTA. Because the two DNA
strands are equivalent, the event is named from the pyrimidine of the base pair: if REF is G or A, the trinucleotide is
reverse-complemented and ALT complemented, so `G>T in CGA` becomes `T[C>A]G`. Counts are listed in the conventional
order (C>A, C>G, C>T, T>A, T>C, T>G; 5' base A,C,G,T; 3' base A,C,G,T).

**Pitfalls.** The REF in the VCF must match the FASTA (same genome build); mismatches are skipped and counted. A few
hundred mutations are needed for a stable profile; exomes give far fewer than genomes. Germline variants or artefacts
left in the VCF distort the profile (e.g. oxidative-damage artefacts add C>A). Counts are not normalised for how often
each trinucleotide occurs in the genome.

**On the demo data.** 300 SNVs drawn from a 70:30 mix of two synthetic signatures (SYN-A, SYN-C; not COSMIC) were
placed at random positions of the synthetic reference with matching contexts. The catalogue reproduces the drawn counts
exactly, and its cosine similarity to the expected spectrum shows how much 300 mutations scatter around it.""",
    input_kind="bundle", run=_cat_run, demo=_cat_demo,
    input_help="Two files: the reference genome (.fa/.fasta) and a VCF (.vcf) of SNVs on that reference "
               "(indels are ignored). Also accepted as one .zip holding both.",
    params=[Param("pass_only", "PASS only", "bool", True,
                  "Count only variants whose FILTER column is PASS or '.', i.e. skip calls a caller flagged as "
                  "doubtful.")],
    references=SIG_REFS[:2],
    tags=["cancer", "signature", "SBS96", "trinucleotide"],
))


# ---- signatures_extract -------------------------------------------------------------------------------------------
def _ext_demo():
    V, S, E, names = synthetic_catalogues()
    return {"table": cs.matrix_to_table(V, [f"S{i + 1}" for i in range(V.shape[1])]),
            "truth": {"S": S, "E": E, "names": names}}


def _ext_run(data, k, k_max, n_runs, min_stability):
    df, truth = split_truth(data, "table")
    V, samples = cs.table_to_matrix(df)
    if V.sum() == 0:
        raise ValueError("catalogue: all counts are zero")
    if k_max < 2:
        raise ValueError("k_max must be at least 2")
    res = Result(title="De novo signature extraction (NMF)")
    if k == 0:
        k, table = cs.choose_k(V, 2, k_max, n_runs=n_runs, min_stability=min_stability)
        e = next(t for t in table if t["k"] == k)
        res.plot("Choosing the number of signatures", [
            {"name": "min stability", "kind": "line", "x": [t["k"] for t in table],
             "y": [t["min_stability"] for t in table]},
            {"name": "mean reconstruction cosine", "kind": "line", "x": [t["k"] for t in table],
             "y": [t["mean_cosine"] for t in table]}], "k (number of signatures)", "value",
            f"Chosen k = {k}: the largest k whose signatures are all reproducible (stability >= {min_stability}) and "
            "that still improves the fit.")
    else:
        if k > min(V.shape):
            raise ValueError(f"k = {k} is larger than the number of samples ({V.shape[1]})")
        e = cs.extract(V, k, n_runs=n_runs)
    W, H = e["W"], e["H"]
    res.metric("Signatures (k)", k, help="Number of signatures extracted.")
    res.metric("Min stability", e["min_stability"], help="Lowest mean cosine between a signature and its copies from "
                                                         "bootstrap re-runs; < 0.9 suggests k is too high.")
    res.metric("Mean reconstruction cosine", e["mean_cosine"],
               help="How well signatures x exposures reproduce each sample's catalogue (1 = perfectly).")
    names = [f"Sig{chr(65 + j)}" for j in range(k)]
    if truth:
        r, c, cos = cs.match_signatures(W, truth["S"])
        res.metric("Mean cosine to truth", float(np.mean(cos)),
                   help="Each extracted signature paired with a true one (Hungarian algorithm); 1 = identical shape.")
        Et = truth["E"][c]
        Ef = H[r]
        res.metric("Exposure correlation", pearsonr(Ef.ravel(), Et.ravel())[0],
                   help="Pearson r between extracted and true per-sample mutation counts for matched signatures.")
        names = [f"Sig{chr(65 + j)}" for j in range(k)]
        for ri, ci, co in zip(r, c, cos):
            names[ri] = f"Sig{chr(65 + ri)} (~{truth['names'][ci]}, cos {co:.3f})"
        if len(truth["names"]) != k:
            res.note(f"The truth has {len(truth['names'])} signatures but k = {k} was used.")
    for j in range(k):
        sbs_plot(res, f"Signature {names[j]}", W[:, j], f"Stability {e['stability'][j]:.3f}.", "probability")
    order = np.argsort(-V.sum(axis=0))
    res.plot("Exposures per sample", [{"name": names[j].split(" ")[0], "kind": "bar", "x": list(range(len(samples))),
             "y": list(H[j, order])} for j in range(k)], "sample (sorted by burden)", "mutations")
    res.table("Exposures (mutations)", ["sample"] + [n.split(" ")[0] for n in names] + ["reconstruction cosine"],
              [[samples[s]] + [round(float(H[j, s]), 1) for j in range(k)] + [round(float(e["recon_cosine"][s]), 4)]
               for s in range(len(samples))])
    res.attach("signatures.csv", cs.matrix_to_table(W, [n.split(" ")[0] for n in names]).to_csv(index=False))
    res.note("NMF finds signatures only up to what the samples share: a process active in one sample may be missed, "
             "and two processes always active together merge. Compare extracted signatures with a reference set "
             "(your own CSV, e.g. COSMIC under its licence) and confirm with `signatures_refit`.")
    return res


register(Tool(
    id="signatures_extract", title="De novo signature extraction (NMF)", area=AREA, level="advanced",
    summary="Factor many samples' SBS96 catalogues into mutational signatures and their exposures with NMF.",
    help="""**What it does.** Finds the *mutational signatures* (characteristic 96-type profiles of mutational
processes) and each sample's *exposures* (mutations contributed by each signature) from a matrix of catalogues,
without prior knowledge.

**When to use it.** A cohort of tumours (tens or more) where new or unexpected processes may be present; the first step
of a signature study before assigning known signatures.

**How it works.** Non-negative matrix factorisation: V (96 x samples) ~ W (96 x k) H (k x samples), all entries >= 0,
fitted with Lee-Seung multiplicative updates minimising the Kullback-Leibler divergence (a good match to Poisson
counts). The fit is repeated on bootstrap (Poisson-resampled) catalogues; signatures from each run are paired with the
first run's by the Hungarian algorithm and averaged. *Stability* = mean cosine of the copies to their average.
With k = 0 the tool tries k = 2..k_max and keeps the largest k whose signatures are all stable and that still
improves the reconstruction (the idea behind SigProfilerExtractor, simplified). Exposures are then refitted to the
original data by NNLS.

**Pitfalls.** Needs many samples and mutations; with few samples, signatures blur together. Picking k is the hardest
part: too small merges processes, too large splits one into unstable pieces. Flat signatures (no sharp peaks) are hard
to extract and easy to confuse. Results depend on random starts: look at stability.

**On the demo data.** 30 synthetic samples (Poisson counts, about 400 mutations each) built from four synthetic
signatures (SYN-A, SYN-B, SYN-C, SYN-E; not COSMIC), each active in about 60 % of samples. The tool recovers k = 4 and
each signature with cosine > 0.99 to the truth; at k = 5 the minimum stability falls to about 0.64.""",
    input_kind="table", run=_ext_run, demo=_ext_demo,
    input_help="CSV/TSV with 96 rows: a first text column of SBS96 labels (A[C>A]A ... T[T>G]T, any order) and one "
               "numeric column of mutation counts per sample (e.g. several `sbs96_catalogue.csv` columns joined).",
    params=[
        Param("k", "Number of signatures", "int", 0, "How many signatures to extract; 0 = choose automatically from "
              "stability and reconstruction over k = 2..k_max.", 0, 12, 1),
        Param("k_max", "Largest k tried", "int", 6, "Upper end of the automatic search (more = slower).", 2, 12, 1),
        Param("n_runs", "Bootstrap runs", "int", 8, "NMF runs on resampled catalogues used to average signatures and "
              "measure their stability. More = steadier, slower.", 2, 30, 1),
        Param("min_stability", "Min stability", "float", 0.9, "A k is accepted only if every signature's stability "
              "(mean cosine of bootstrap copies) is at least this.", 0.5, 1.0, 0.01),
    ],
    references=SIG_REFS + ["Lee DD, Seung HS (1999) Learning the parts of objects by non-negative matrix "
                           "factorization. Nature 401:788-791."],
    tags=["cancer", "signature", "NMF", "SBS96"],
))


# ---- signatures_refit ---------------------------------------------------------------------------------------------
def _ref_demo():
    S_all, names_all = synthetic_signatures()
    V, S, E, names = synthetic_catalogues(n_samples=10, sig_names=("SYN-A", "SYN-C", "SYN-E"), mean_burden=500, seed=5)
    Et = np.zeros((len(names_all), V.shape[1]))
    for i, n in enumerate(names):
        Et[names_all.index(n)] = E[i]
    return {"tables": [("catalogue.csv", cs.matrix_to_table(V, [f"T{i + 1}" for i in range(V.shape[1])])),
                       ("signatures.csv", cs.matrix_to_table(S_all, names_all))],
            "truth": {"E": Et}}


def _ref_run(data, threshold, n_boot, min_share):
    data, truth = split_truth(data)
    tables = need(data, "tables", "two CSV tables: the samples' SBS96 catalogue and a signature matrix")
    sig = [t for t in tables if "signature" in t[0].lower()]
    cat = [t for t in tables if "signature" not in t[0].lower()]
    if len(sig) != 1 or len(cat) != 1:
        raise ValueError("give exactly two tables: the signature matrix (file name containing 'signature') and the "
                         "catalogue (any other name)")
    V, samples = cs.table_to_matrix(cat[0][1], "catalogue")
    S, names = cs.table_to_matrix(sig[0][1], "signature matrix")
    S = S / np.maximum(S.sum(axis=0, keepdims=True), 1e-300)
    out = cs.refit(V, S, threshold=threshold, n_boot=n_boot)
    E = out["E"]
    tot = np.maximum(V.sum(axis=0), 1)
    share = E / tot
    res = Result(title="Signature refitting (NNLS)")
    res.metric("Samples", V.shape[1], help="Columns in the catalogue table.")
    res.metric("Mean reconstruction cosine", float(np.nanmean(out["cosine"])),
               help="Cosine between each catalogue and signatures x exposures; < 0.9 hints at a missing signature.")
    res.metric("Signatures used", int((share >= min_share).any(axis=1).sum()),
               help=f"Signatures with at least {min_share:.0%} of a sample's mutations in some sample.")
    if truth:
        Et = truth["E"]
        res.metric("Exposure error", float(np.mean(np.abs(share - Et / tot))),
                   help="Mean absolute difference between fitted and true exposure shares (fraction of a sample's "
                        "mutations), over all signatures and samples.")
        fp = int(((share >= min_share) & (Et == 0)).sum())
        res.metric("False-positive assignments", fp,
                   help=f"Signature-sample pairs given >= {min_share:.0%} of mutations although the signature was not "
                        "used to simulate that sample.")
    used = np.nonzero((share >= min_share).any(axis=1))[0]
    res.plot("Exposure shares per sample", [{"name": names[j], "kind": "bar", "x": list(range(V.shape[1])),
             "y": list(share[j])} for j in used], "sample", "fraction of mutations")
    s0 = 0
    sbs_plot(res, f"Sample {samples[s0]}: observed vs reconstructed", V[:, s0],
             f"Reconstruction cosine {out['cosine'][s0]:.3f}.")
    rec = S @ E[:, s0]
    res.plot(f"Sample {samples[s0]}: residual", [{"name": "observed - reconstructed", "kind": "bar",
             "x": list(range(96)), "y": list(V[:, s0] - rec)}], "SBS96 type", "mutations",
             "Structure left in the residual (a cluster of same-colour bars) points to a signature missing from the "
             "matrix.")
    rows = []
    for s in range(V.shape[1]):
        for j in range(S.shape[1]):
            if E[j, s] > 0:
                row = [samples[s], names[j], round(float(E[j, s]), 1), round(float(share[j, s]), 4),
                       round(float(out["lo"][j, s]), 1), round(float(out["hi"][j, s]), 1)]
                if truth:
                    row.append(round(float(truth["E"][j, s]), 1))
                rows.append(row)
    res.table("Exposures with bootstrap 95 % intervals", ["sample", "signature", "mutations", "share", "CI low",
              "CI high"] + (["true mutations"] if truth else []), rows)
    res.note("Refitting can only report signatures that are in the matrix you give it, and similar signatures (flat "
             "ones especially) trade exposure with each other: wide intervals show where. The demo matrix holds six "
             "synthetic SYN signatures (not COSMIC); for real data supply your own signature CSV.")
    return res


register(Tool(
    id="signatures_refit", title="Signature refitting (NNLS)", area=AREA, level="advanced",
    summary="Estimate how many mutations each known signature contributed to each sample, with bootstrap intervals.",
    help="""**What it does.** Given a matrix of known signatures and one or more catalogues, finds the non-negative
mix of signatures that best reconstructs each catalogue: the *exposures* (mutations attributed to each signature).

**When to use it.** Single samples or small cohorts (too few for de novo extraction), clinical reports (e.g. evidence
of mismatch-repair or homologous-recombination defects), or after `signatures_extract` to assign its signatures.

**How it works.** For each sample v, non-negative least squares (Lawson & Hanson) solves min ||v - S e|| with e >= 0.
Then backward elimination: the signature whose removal lowers the cosine similarity least is dropped while that loss
is below the threshold, giving sparser, more plausible answers (the idea used by deconstructSigs and
SigProfilerAssignment). Uncertainty: the sample's mutations are resampled (multinomial bootstrap) and refitted with the
kept signatures; the 2.5-97.5 percentiles give an interval.

**Pitfalls.** Only signatures in your matrix can be found; a missing one is absorbed by similar ones (look at the
residual). Flat signatures soak up noise, so low exposures (< 5-10 %) are often not real. Use a signature set suited to
the data (genome vs exome contexts, tissue).

**On the demo data.** Ten synthetic tumours built from three of the six synthetic signatures (SYN-A, SYN-C, SYN-E),
about 500 mutations each, refitted against all six. The metrics compare fitted with true exposure shares and count
signatures wrongly given >= 5 % of a sample's mutations. No COSMIC data is bundled: supply your own signature CSV
(for example downloaded from COSMIC under its licence) for real analyses.""",
    input_kind="bundle", run=_ref_run, demo=_ref_demo,
    input_help="Two CSV/TSV files, each with 96 rows and a first column of SBS96 labels (A[C>A]A ...): the catalogue "
               "(one column per sample) and the signature matrix (one column per signature; its FILE NAME must "
               "contain 'signature', e.g. my_signatures.csv). Columns are rescaled to sum to 1.",
    params=[
        Param("threshold", "Elimination threshold", "float", 0.01, "Drop a signature if removing it lowers the "
              "reconstruction cosine by less than this. 0 = keep every signature NNLS uses.", 0.0, 0.1, 0.005),
        Param("n_boot", "Bootstrap resamples", "int", 100, "Resampled catalogues used for the 95 % intervals "
              "(0 = no intervals).", 0, 1000, 10),
        Param("min_share", "Reporting share", "float", 0.05, "A signature counts as present in a sample if it explains "
              "at least this fraction of the mutations.", 0.0, 0.5, 0.01),
    ],
    references=SIG_REFS[1:] + [
        "Lawson CL, Hanson RJ (1974) Solving Least Squares Problems. Prentice-Hall (NNLS algorithm).",
        "Rosenthal R, McGranahan N, Herrero J, Taylor BS, Swanton C (2016) deconstructSigs: delineating mutational "
        "processes in single tumors distinguishes DNA repair deficiencies and patterns of carcinoma evolution. "
        "Genome Biol 17:31."],
    tags=["cancer", "signature", "NNLS", "SBS96"],
))
