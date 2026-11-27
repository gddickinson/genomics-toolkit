"""Synthetic cancer-genomics data with known truth (seeded; nothing comes from a real tumour).

- somatic_demo():  reference + tumour SAM + normal SAM (true alignments of simulated reads) + the somatic SNV truth.
- tmb_demo():      a somatic VCF with consequences, artefacts and germline polymorphisms + the true TMB.
- cn_profile():    a tumour copy-number profile (segments with total and minor copy number), purity and ploidy.
- bins_demo():     read-depth bins (tumour, normal, B-allele fraction) drawn from that profile.
- segments_demo(): segment-level log2 ratio and BAF (bins averaged within the true segments).
- clonal_demo():   mutation read counts from three clones at known cancer cell fractions.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .formats_aln import Variant, write_vcf
from .synth_genome import demo_genome
from .synth_reads import Somatic, simulate


# ---- tumour / normal reads ---------------------------------------------------------------------------------------
def somatic_mutations(g, n: int = 30, seed: int = 11, ccfs=(1.0, 1.0, 1.0, 0.5, 0.25)) -> list[Somatic]:
    """Random somatic SNVs away from germline variants; cancer cell fractions cycled from `ccfs`."""
    rng = np.random.default_rng(seed)
    busy = {(v.chrom, p) for v in g.variants for p in range(v.pos - 8, v.pos + len(v.ref) + 8)}
    out, used = [], set()
    contigs = list(g.ref)
    lens = np.array([len(g.ref[c]) for c in contigs], float)
    while len(out) < n:
        c = contigs[rng.choice(len(contigs), p=lens / lens.sum())]
        p = int(rng.integers(150, len(g.ref[c]) - 150))
        if (c, p + 1) in busy or any(abs(p - q) < 30 for cc, q in used if cc == c):
            continue
        r = g.ref[c][p]
        if r not in "ACGT":
            continue
        alt = str(rng.choice([b for b in "ACGT" if b != r]))
        out.append(Somatic(c, p, r, alt, int(rng.integers(2)), float(ccfs[len(out) % len(ccfs)])))
        used.add((c, p))
    return out


def somatic_demo(seed: int = 1, purity: float = 0.7, tumour_cov: float = 50, normal_cov: float = 30,
                 n_mut: int = 30) -> dict:
    """Bundle-style dict: {"fasta", "sam": [tumour, normal], "names", "truth"}; truth VAF = purity * ccf / 2."""
    g = demo_genome(seed=seed)
    muts = somatic_mutations(g, n=n_mut, seed=seed + 10)
    _, t_sam, _ = simulate(g, coverage=tumour_cov, seed=seed + 20, somatic=muts, purity=purity)
    _, n_sam, _ = simulate(g, coverage=normal_cov, seed=seed + 30)
    truth = [Variant(m.chrom, m.pos + 1, m.ref, m.alt, info={"CCF": m.ccf, "EXP_VAF": purity * m.ccf / 2})
             for m in muts]
    return {"fasta": g.ref, "sam": [t_sam, n_sam], "names": {"sam": ["tumour.sam", "normal.sam"]},
            "truth": {"variants": truth, "purity": purity, "germline": g.variants}}


# ---- tumour mutational burden ------------------------------------------------------------------------------------
NONSYN = ["missense_variant", "stop_gained", "frameshift_variant", "inframe_deletion", "splice_donor_variant",
          "start_lost"]


def tmb_demo(seed: int = 4, panel_mb: float = 1.5, n_true: int = 18) -> dict:
    """A somatic panel VCF: n_true real coding non-synonymous mutations plus synonymous, intronic, low-VAF
    artefacts, low-depth calls and common germline polymorphisms that should all be excluded from TMB."""
    rng = np.random.default_rng(seed)
    vs = []

    def add(kind, csq, af, dp, pop=None):
        r = str(rng.choice(list("ACGT")))
        a = str(rng.choice([b for b in "ACGT" if b != r]))
        info = {"DP": int(dp), "AF": f"{af:.3f}", "CSQ": csq}
        if pop is not None:
            info["POP_AF"] = f"{pop:.4f}"
        v = Variant(f"chr{int(rng.integers(1, 23))}", int(rng.integers(1e6, 2e8)), r, a, 60.0, "PASS", info)
        v.id = kind
        vs.append(v)

    for _ in range(n_true):
        add("true", str(rng.choice(NONSYN, p=[0.7, 0.1, 0.08, 0.04, 0.04, 0.04])), rng.uniform(0.1, 0.45),
            rng.integers(150, 600))
    for _ in range(7):
        add("synonymous", "synonymous_variant", rng.uniform(0.1, 0.45), rng.integers(150, 600))
    for _ in range(9):
        add("noncoding", str(rng.choice(["intron_variant", "intergenic_variant", "3_prime_UTR_variant"])),
            rng.uniform(0.1, 0.45), rng.integers(150, 600))
    for _ in range(6):
        add("low_vaf_artefact", "missense_variant", rng.uniform(0.005, 0.03), rng.integers(150, 600))
    for _ in range(4):
        add("low_depth", "missense_variant", rng.uniform(0.1, 0.45), rng.integers(8, 40))
    for _ in range(5):
        add("germline", "missense_variant", rng.uniform(0.45, 0.55), rng.integers(150, 600),
            pop=rng.uniform(0.02, 0.4))
    vs.sort(key=lambda v: (int(v.chrom[3:]), v.pos))
    from .formats_aln import read_vcf
    vcf = read_vcf(write_vcf(vs))
    return {"vcf": vcf, "truth": {"tmb": n_true / panel_mb, "n_true": n_true, "panel_mb": panel_mb,
                                  "true_ids": [v.id for v in vs]}}


# ---- copy number -------------------------------------------------------------------------------------------------
PROFILE = [  # (chrom, n_bins, total CN, minor CN)
    ("chr1", 90, 2, 1), ("chr1", 60, 3, 1),
    ("chr2", 120, 2, 0),
    ("chr3", 50, 1, 0), ("chr3", 70, 2, 1),
    ("chr4", 80, 4, 2), ("chr4", 40, 3, 1), ("chr4", 30, 5, 2),
    ("chr5", 100, 3, 0),
    ("chr6", 60, 2, 1), ("chr6", 20, 0, 0), ("chr6", 60, 4, 1),
    ("chr7", 110, 2, 1),
]


def cn_profile(purity: float = 0.65):
    segs = pd.DataFrame(PROFILE, columns=["chrom", "n_bins", "cn", "minor"])
    ploidy = float((segs.cn * segs.n_bins).sum() / segs.n_bins.sum())
    return segs, purity, ploidy


def expected_ratio(cn, purity, ploidy):
    return (purity * np.asarray(cn, float) + 2 * (1 - purity)) / (purity * ploidy + 2 * (1 - purity))


def expected_baf(cn, minor, purity):
    """B-allele fraction of germline het SNPs: (p*minor + (1-p)) / (p*cn + 2(1-p)), mirrored to <= 0.5."""
    b = (purity * np.asarray(minor, float) + (1 - purity)) / (purity * np.asarray(cn, float) + 2 * (1 - purity))
    return np.minimum(b, 1 - b)


def bins_demo(seed: int = 7, purity: float = 0.65, depth: float = 250, bin_kb: int = 100, snps_per_bin: int = 8,
              snp_depth: int = 100) -> dict:
    """Read-depth bins: tumour counts proportional to the tumour DNA amount (normalised to the same library size as
    the normal), normal counts at constant depth, and the mirrored B-allele fraction (>= 0.5) of het SNPs per bin."""
    rng = np.random.default_rng(seed)
    segs, p, psi = cn_profile(purity)
    rows, used = [], {}
    for ch, nb, cn, mi in segs.itertuples(index=False):
        ratio = expected_ratio(cn, p, psi)
        b = 1 - expected_baf(cn, mi, p)  # major-allele fraction
        for _ in range(nb):
            i = used.get(ch, 0)
            used[ch] = i + 1
            gc_bias = 1 + 0.05 * rng.normal()  # shared by tumour and normal, cancels in the ratio
            t = rng.poisson(depth * ratio * gc_bias)
            n = rng.poisson(depth * gc_bias)
            snp = rng.binomial(snp_depth, b, snps_per_bin) / snp_depth
            baf = float(np.mean(np.maximum(snp, 1 - snp)))
            rows.append([ch, i * bin_kb * 1000, (i + 1) * bin_kb * 1000, t, n, round(baf, 4)])
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "tumor", "normal", "baf"])
    # true bin-level truth: segment id per bin and breakpoints (index of first bin of each new segment)
    seg_id = np.repeat(np.arange(len(segs)), segs.n_bins.values)
    starts = np.r_[0, np.cumsum(segs.n_bins.values)[:-1]]
    truth = {"seg_id": seg_id, "breaks": [int(s) for s in starts[1:]], "segments": segs, "purity": p, "ploidy": psi,
             "true_log2": np.log2(expected_ratio(segs.cn.values[seg_id], p, psi))}
    return {"table": df, "truth": truth}


def segments_demo(seed: int = 7, purity: float = 0.65) -> dict:
    """Segment table (chrom,start,end,n_bins,log2r,baf) from the bins averaged within the true segments."""
    d = bins_demo(seed=seed, purity=purity)
    b, t = d["table"], d["truth"]
    lr = np.log2((b.tumor / b.tumor.sum()) / (b.normal / b.normal.sum()) + 1e-9)
    rows = []
    for k, s in enumerate(t["segments"].itertuples(index=False)):
        m = t["seg_id"] == k
        rows.append([s.chrom, int(b.start[m].min()), int(b.end[m].max()), int(m.sum()),
                     round(float(np.log2(np.mean(2 ** lr[m]))), 4), round(float(np.median(b.baf[m])), 4)])
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "n_bins", "log2r", "baf"])
    return {"table": df, "truth": {"purity": t["purity"], "ploidy": t["ploidy"], "segments": t["segments"]}}


def clonal_demo(seed: int = 9, purity: float = 0.7, n: int = 300, clones=((1.0, 0.6), (0.5, 0.25), (0.2, 0.15)),
                depth: float = 120) -> dict:
    """Mutations from clones at known cancer cell fractions (CCF), in regions of known copy number, multiplicity 1."""
    rng = np.random.default_rng(seed)
    ccf = np.array([c for c, _ in clones])
    lab = rng.choice(len(clones), size=n, p=[w for _, w in clones])
    cn = rng.choice([1, 2, 2, 2, 3, 4], size=n)
    vaf = purity * ccf[lab] / (purity * cn + 2 * (1 - purity))
    dp = rng.poisson(depth, n) + 10
    alt = rng.binomial(dp, vaf)
    df = pd.DataFrame({"mutation": [f"m{i + 1}" for i in range(n)], "t_alt": alt, "t_depth": dp, "cn": cn})
    return {"table": df, "truth": {"labels": lab, "ccf": ccf, "purity": purity}}
