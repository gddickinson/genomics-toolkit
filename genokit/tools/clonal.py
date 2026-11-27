"""Cancer genomics: cancer cell fractions and clone clustering (imported by copynumber.py; registers `clonal_ccf`)."""
from __future__ import annotations

import numpy as np

from .. import synth_cancer
from ..core_purity import cluster_ccf
from ..core_util import split_truth
from ..registry import Param, Tool, register
from ..results import Result


def _col(df, names, default=None):
    low = {c.lower(): c for c in df.columns}
    for n in names:
        if n in low:
            return df[low[n]].to_numpy(float)
    if default is None:
        raise ValueError(f"missing column: expected one of {list(names)}; found {list(df.columns)}")
    return np.full(len(df), float(default))


def _run(data, purity, k_max):
    df, truth = split_truth(data, "table")
    if df is None or len(df) == 0:
        raise ValueError("the mutation table is empty")
    alt = _col(df, ["t_alt", "alt", "alt_count", "t_alt_count"])
    dp = _col(df, ["t_depth", "depth", "dp", "t_dp"])
    cn = _col(df, ["cn", "total_cn", "copy_number", "tcn"], default=2)
    if (alt > dp).any() or (dp <= 0).any():
        raise ValueError("every row needs depth > 0 and alt <= depth")
    if len(df) < 3:
        raise ValueError("at least 3 mutations are needed to cluster")
    fit = cluster_ccf(alt, dp, cn, purity, k_max=k_max)
    lab = fit["labels"]
    res = Result(title="Clonal structure from cancer cell fractions")
    res.metric("Clusters (clones)", fit["K"], help="Number of mutation clusters chosen by BIC; each is a clone or "
               "subclone defined by the mutations it carries.")
    res.metric("Clonal fraction", float(np.mean(fit["phi"][lab] >= 0.9)), help="Share of mutations in clusters with "
               "CCF >= 0.9, i.e. present in (nearly) every tumour cell.")
    if truth:
        from sklearn.metrics import adjusted_rand_score
        res.metric("Adjusted Rand index", adjusted_rand_score(truth["labels"], lab), help="Agreement between found "
                   "and true clone memberships (1 = perfect, 0 = random).")
        tc = np.sort(truth["ccf"])[::-1]
        if len(tc) == fit["K"]:
            res.metric("Cluster CCF error", float(np.max(np.abs(np.sort(fit["phi"])[::-1] - tc))),
                       help="Largest difference between a found cluster CCF and the matching true clone CCF.")
    pt = fit["point"]
    h, e = np.histogram(np.clip(pt, 0, 1.5), bins=np.linspace(0, 1.5, 46))
    ser = [{"name": "mutations", "x": (e[:-1] + e[1:]) / 2, "y": h, "kind": "bar"}]
    for k, phi in enumerate(fit["phi"]):
        ser.append({"name": f"cluster {k + 1}: CCF {phi:.2f}" , "x": [phi, phi], "y": [0, max(h.max(), 1)],
                    "kind": "line", "dash": True})
    res.plot("Cancer cell fraction of each mutation", ser, xlabel="CCF (point estimate)", ylabel="mutations",
             caption="Point CCFs are noisy (binomial sampling of reads); the clusters use the full likelihood.")
    vaf = alt / dp
    res.plot("VAF and copy number", [{"name": f"cluster {k + 1}", "x": cn[lab == k] + 0.15 * (k - 1),
                                      "y": vaf[lab == k], "kind": "scatter"} for k in range(fit["K"])],
             xlabel="total copy number (jittered by cluster)", ylabel="VAF",
             caption="The same CCF gives a lower VAF where the tumour has more copies: CCF corrects for this.")
    res.plot("Model choice (BIC)", [{"name": "BIC", "x": [b[0] for b in fit["bic"]], "y": [b[1] for b in fit["bic"]],
                                     "kind": "line"}], xlabel="number of clusters K", ylabel="BIC (lower is better)")
    res.table("Clusters", ["cluster", "CCF", "weight", "mutations", "type"],
              [[k + 1, round(float(fit["phi"][k]), 3), round(float(fit["pi"][k]), 3), int((lab == k).sum()),
                "clonal" if fit["phi"][k] >= 0.9 else "subclonal"] for k in range(fit["K"])])
    names = df[df.columns[0]].astype(str).tolist()
    res.table("Mutations", ["mutation", "alt", "depth", "CN", "VAF", "CCF point", "cluster"],
              [[names[i], int(alt[i]), int(dp[i]), int(cn[i]), round(float(vaf[i]), 3), round(float(pt[i]), 3),
                int(lab[i]) + 1] for i in range(len(df))])
    res.note("A cluster at CCF ~1 is the *clonal* trunk (mutations in the founding cell); clusters at lower CCF are "
             "*subclones*. Point CCFs above 1 come from sampling noise or a multiplicity > 1 (mutation on a gained "
             "copy), which this simplified model does not fit.")
    return res


register(Tool(
    id="clonal_ccf", title="Clonal structure (CCF clustering)", area="Cancer genomics", level="advanced",
    summary="Convert mutation VAFs to cancer cell fractions using purity and copy number, then cluster them into "
            "clones.",
    help="""**What it does.** Estimates for each somatic mutation its *cancer cell fraction* (CCF: the share of tumour
cells carrying it) and groups mutations into clusters, each representing a clone or subclone. This reveals whether a
tumour is one clone or a mixture, which matters for resistance and for choosing truly clonal drug targets.

**When to use it.** After somatic calling, copy-number and purity estimation (cnv_segment + purity_ploidy) of a
tumour, especially with deep sequencing (>= 100x), multi-region or longitudinal samples.

**How it works.** A mutation present in a fraction c of tumour cells, on 1 of the n tumour copies of its locus, has
expected VAF = p c / (p n + 2(1-p)), with p the purity. The point estimate inverts this:
CCF = VAF (p n + 2(1-p)) / p. Clustering uses the read counts directly: cluster k has CCF phi_k and each mutation's alt
count ~ Binomial(depth, VAF(phi_k)). An EM algorithm fits weights and phi_k (grid maximisation on 0.01-1.2, 4
restarts) for K = 1..`k_max`, and K is chosen by the Bayesian information criterion
BIC = -2 log L + (2K - 1) log N.

**Pitfalls.** Wrong purity or copy number shifts every CCF. Mutations on amplified copies (multiplicity > 1) look like
CCF > 1. With shallow coverage, subclones closer than ~0.2 in CCF merge. Full methods (PyClone-VI, DPClust,
PhylogicNDT) also model multiplicity, use Dirichlet processes and combine several samples.

**On the demo data.** 300 synthetic mutations from three clones at CCF 1.0 (60 %), 0.5 (25 %) and 0.2 (15 %), purity
0.7, copy numbers 1-4, depth ~120.""",
    input_kind="table", run=_run, demo=lambda: synth_cancer.clonal_demo(),
    input_help="CSV/TSV with one row per mutation (first column = name): t_alt (or alt) and t_depth (or depth); "
               "optional cn (total tumour copy number at the locus, default 2).",
    params=[
        Param("purity", "Tumour purity", "float", 0.7, "Fraction of tumour cells in the sample (from purity_ploidy "
              "or pathology).", 0.05, 1.0, 0.01),
        Param("k_max", "Max clusters", "int", 6, "Largest number of clones tried; BIC picks the best K up to this.",
              1, 10, 1),
    ],
    references=["Roth A. et al. (2014) PyClone: statistical inference of clonal population structure in cancer. "
                "Nat Methods 11:396-398.",
                "Dentro S.C., Wedge D.C., Van Loo P. (2017) Principles of reconstructing the subclonal architecture "
                "of cancers. Cold Spring Harb Perspect Med 7:a026625.",
                "Schwarz G. (1978) Estimating the dimension of a model. Ann Stat 6:461-464."],
    tags=["cancer", "clonality", "CCF", "subclone", "VAF", "EM", "BIC"],
))
