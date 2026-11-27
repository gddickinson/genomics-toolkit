"""Population genetics (allele frequencies, Hardy-Weinberg, PCA) and phylogenetics (neighbour-joining trees)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..core_popgen import (allele_freq, fst_hudson, genotype_pca, geno_counts, hwe_table, jukes_cantor,
                           neighbour_joining, p_distance, robinson_foulds)
from ..core_util import split_truth
from ..registry import Param, Tool, register
from ..results import Result
from ..synth_popgen import balding_nichols, jc69_tree

AREA = "Editing, populations & phylogeny"
PALETTE = ["#3ee8ff", "#a6ff3e", "#ff6b3d", "#c6d4ee", "#ffb3c7", "#ffd93d", "#9b8cff", "#5ad7a0"]


# ---- popgen_pca ---------------------------------------------------------------------------------------------------
def _pca_demo():
    bn = balding_nichols(fst=0.10, excess_hom=0.8)
    df = pd.DataFrame(bn["G"], columns=[f"snp{i + 1}" for i in range(bn["G"].shape[1])])
    df.insert(0, "sample", [f"ind{i + 1}" for i in range(len(df))])
    df.insert(1, "population", bn["labels"])
    return {"table": df, "truth": {"violating": set(map(int, bn["violating"])), "fst": bn["fst"],
                                   "labels": bn["labels"]}}


def _genotype_matrix(df: pd.DataFrame):
    """Split a genotype table into (dosage matrix, sample names, population labels or None)."""
    if df is None or len(df) == 0:
        raise ValueError("input: the genotype table is empty")
    df = df.copy()
    lower = {str(c).lower(): c for c in df.columns}
    samples = None
    labels = None
    for key in ("sample", "sample_id", "id", "iid"):
        if key in lower:
            samples = df.pop(lower[key]).astype(str).tolist()
            break
    for key in ("population", "pop", "group"):
        if key in lower:
            labels = df.pop(lower[key]).astype(str).to_numpy()
            break
    num = df.apply(pd.to_numeric, errors="coerce")
    G = num.to_numpy(float)
    G = np.where(np.isfinite(G), G, -1)
    if G.shape[1] < 2:
        raise ValueError("input: at least 2 SNP columns of genotypes coded 0, 1, 2 are needed")
    bad = (G >= 0) & ~np.isin(G, [0, 1, 2])
    if bad.any():
        raise ValueError("genotypes must be 0, 1 or 2 copies of the alternative allele (missing: empty or -1)")
    return G, samples or [f"sample{i + 1}" for i in range(len(G))], labels


def _pca_run(data, n_pc, maf_min, alpha, use_populations):
    df, truth = split_truth(data, "table")
    G, samples, labels = _genotype_matrix(df)
    if not use_populations:
        labels = None
    if len(G) < 3:
        raise ValueError("at least 3 samples are needed for a PCA")
    freq = allele_freq(G)
    maf = np.minimum(freq, 1 - freq)
    h = hwe_table(G, labels)
    thresh = alpha / G.shape[1]  # Bonferroni over SNPs
    sig = np.nonzero(h["p"] < thresh)[0]
    scores, var, n_kept = genotype_pca(G, n_pc, maf_min)
    res = Result(title="Allele frequencies, Hardy-Weinberg and PCA")
    res.metric("Samples", len(G), help="Rows of the genotype table.")
    res.metric("SNPs", G.shape[1], help="Genotype columns; PCA used those passing the MAF filter.")
    res.metric("Mean MAF", float(np.nanmean(maf)), help="Mean minor-allele frequency: how variable these SNPs are.")
    res.metric("HWE outliers", len(sig),
               help=f"SNPs rejecting Hardy-Weinberg proportions at p < {alpha}/number of SNPs (Bonferroni). "
                    "In real data these are usually genotyping problems, not biology.")
    if labels is not None:
        res.metric("F_ST", fst_hudson(G, labels), help="Hudson's F_ST between the labelled populations: the fraction "
                                                       "of genetic variation that is between rather than within them "
                                                       "(humans worldwide: about 0.05-0.1).")
    res.metric("PC1 variance", var[0], help="Fraction of the standardised genotype variance along the first principal "
                                            "component.")
    pooled_sig = np.nonzero(h["pooled_p"] < thresh)[0]
    if labels is not None:
        res.metric("Extra outliers if pooled", len(set(map(int, pooled_sig)) - set(map(int, sig))),
                   help="SNPs the same test flags when populations are pooled instead of tested separately: the "
                        "Wahlund effect manufacturing apparent Hardy-Weinberg violations.")
    if truth:
        tv = truth["violating"]
        res.metric("Planted HWE SNPs found", len(tv & set(map(int, sig))) / max(len(tv), 1),
                   help=f"Recall of the {len(tv)} SNPs the simulator put out of Hardy-Weinberg proportions "
                        "(heterozygotes turned into homozygotes, as allele drop-out does).")
        res.metric("HWE false positives", len(set(map(int, sig)) - tv),
                   help="SNPs flagged although the simulator left them in equilibrium.")
    if labels is not None:
        from sklearn.cluster import KMeans
        from sklearn.metrics import adjusted_rand_score
        k = len(np.unique(labels))
        if k > 1 and len(G) > k:
            km = KMeans(k, n_init=10, random_state=0).fit_predict(scores[:, :max(2, min(2, n_pc))])
            res.metric("Cluster agreement (ARI)", adjusted_rand_score(labels, km),
                       help="Adjusted Rand index between k-means clusters of PC1-PC2 and the population labels "
                            "(1 = the PCs separate the populations perfectly, 0 = no better than chance).")
    groups = np.unique(labels) if labels is not None else np.array(["all samples"])
    series = []
    for i, grp in enumerate(groups):
        m = (labels == grp) if labels is not None else np.ones(len(G), bool)
        series.append({"name": str(grp), "kind": "scatter", "color": PALETTE[i % len(PALETTE)],
                       "x": list(scores[m, 0]), "y": list(scores[m, 1] if n_pc > 1 else np.zeros(m.sum()))})
    res.plot("PCA of genotypes (PC1 vs PC2)", series, f"PC1 ({var[0]:.1%} of variance)",
             f"PC2 ({var[1]:.1%})" if len(var) > 1 else "PC2",
             "Each point is one individual; clusters are populations, and samples between clusters are usually "
             "admixed (or mislabelled).")
    res.plot("Scree plot", [{"name": "variance explained", "kind": "bar", "x": list(range(1, len(var) + 1)),
             "y": list(var)}], "principal component", "fraction of variance",
             "With K populations, about K-1 PCs stand out above the rest.")
    hist, edges = np.histogram(freq[np.isfinite(freq)], bins=20, range=(0, 1))
    res.plot("Allele-frequency spectrum", [{"name": "SNPs", "kind": "bar",
             "x": list((edges[:-1] + edges[1:]) / 2), "y": list(hist)}], "alternative-allele frequency", "SNPs")
    lp = -np.log10(np.maximum(h["p"], 1e-300))
    res.plot("Hardy-Weinberg test per SNP", [
        {"name": "within populations" if labels is not None else "all samples", "kind": "scatter",
         "x": list(range(G.shape[1])), "y": list(lp)},
        {"name": "pooled (ignoring populations)", "kind": "scatter", "color": "#ff6b3d",
         "x": list(range(G.shape[1])), "y": list(-np.log10(np.maximum(h["pooled_p"], 1e-300)))},
        {"name": f"threshold (p = {alpha}/{G.shape[1]})", "kind": "line", "color": "#c6d4ee",
         "x": [0, G.shape[1] - 1], "y": [-np.log10(thresh)] * 2}],
        "SNP index", "-log10 p (HWE exact test)",
        "Pooling populations with different allele frequencies creates an apparent excess of homozygotes (the Wahlund "
        "effect), so the orange points sit higher than the blue ones even for SNPs that are in equilibrium.")
    rr, rh, aa = geno_counts(G)
    worst = np.argsort(h["p"])[:40]
    res.table("SNPs furthest from Hardy-Weinberg", ["SNP", "alt frequency", "obs hom-ref", "obs het", "obs hom-alt",
              "exp het", "p (within populations)", "p (pooled)"],
              [[df.columns[j] if j < len(df.columns) else f"snp{j + 1}", round(float(freq[j]), 4), int(rr[j]),
                int(rh[j]), int(aa[j]), round(float(2 * freq[j] * (1 - freq[j]) * (rr[j] + rh[j] + aa[j])), 1),
                float(f"{h['p'][j]:.3g}"), float(f"{h['pooled_p'][j]:.3g}")] for j in worst])
    res.table("Principal components", ["sample"] + ([("population")] if labels is not None else [])
              + [f"PC{i + 1}" for i in range(scores.shape[1])],
              [[samples[i]] + ([str(labels[i])] if labels is not None else [])
               + [round(float(x), 4) for x in scores[i]] for i in range(len(G))])
    res.note(f"PCA used {n_kept} SNPs with minor-allele frequency >= {maf_min}. Standardising each SNP by "
             "sqrt(p(1-p)) (Patterson et al. 2006) makes the axes reflect drift between populations rather than a few "
             "common SNPs. The Hardy-Weinberg test asks whether genotype counts match p^2 : 2p(1-p) : (1-p)^2; test it "
             "within populations, because population structure alone breaks it.")
    return res


register(Tool(
    id="popgen_pca", title="Allele frequencies, Hardy-Weinberg and PCA", area=AREA, level="routine",
    summary="Summarise a genotype matrix: allele frequencies, exact Hardy-Weinberg tests, F_ST and a PCA of samples.",
    help="""**What it does.** The standard first look at a genotype table: how variable each SNP is, which SNPs have
genotype counts that do not fit Hardy-Weinberg proportions, how far apart the populations are (F_ST), and where the
samples sit in a PCA.

**When to use it.** Quality control of a genotyping or sequencing panel (HWE outliers are usually assay failures),
checking reported ancestry or batch effects, or choosing covariates for an association study.

**How it works.** *Allele frequency* p is the alternative-allele count divided by twice the number of called samples.
*Hardy-Weinberg* expects genotype proportions p^2 : 2p(1-p) : (1-p)^2 in a large, randomly mating population without
selection on that locus; the exact test (Wigginton et al. 2005) gives the probability of every genotype table with the
same allele counts and sums those no more likely than the observed one. With population labels each population is
tested separately, because mixing populations with different frequencies creates an excess of homozygotes (the Wahlund
effect) and would flag healthy SNPs. *F_ST* uses Hudson's estimator, a ratio of averages over SNPs.
*PCA*: genotypes are centred on 2p and divided by sqrt(p(1-p)) (Patterson et al. 2006), then the sample-by-SNP matrix
is decomposed by SVD; with K populations about K-1 PCs stand out.

**Pitfalls.** Missing calls are mean-imputed, which shrinks samples towards the middle, so filter badly called SNPs
first. Rare SNPs have almost no power in the HWE test; common ones in long runs of linkage disequilibrium dominate PCs
(prune by LD for real data). PCs are not ancestry proportions, and their sign and scale are arbitrary.

**On the demo data.** 120 individuals from 3 populations simulated under the Balding-Nichols model with F_ST = 0.10,
600 SNPs, and 20 SNPs given an excess of homozygotes (80 % of heterozygotes converted) as a genotyping artefact.
Measured: estimated F_ST 0.098, all 20 planted SNPs recovered with no false positives, and k-means on PC1-PC2 matches
the population labels exactly (adjusted Rand index 1.00). Pooling the populations instead flags 3 further SNPs that
are in fact in equilibrium, and raises the mean -log10 p of the equilibrium SNPs from 0.23 to 0.64: the Wahlund effect.
At the lower F_ST = 0.03 the pooled test flags no extra SNPs at this sample size, so the effect is real but needs
either stronger structure or more samples to break the Bonferroni threshold.""",
    input_kind="table", run=_pca_run, demo=_pca_demo,
    input_help="CSV/TSV with one row per individual: optional 'sample' and 'population' columns, then one column per "
               "SNP with genotypes coded 0, 1 or 2 copies of the alternative allele (missing: empty or -1).",
    params=[
        Param("n_pc", "Principal components", "int", 4, "How many PCs to compute and show in the scree plot and "
              "table.", 2, 20, 1),
        Param("maf_min", "Min minor-allele frequency", "float", 0.02, "SNPs rarer than this are left out of the PCA "
              "(they add noise, not structure).", 0.0, 0.5, 0.01),
        Param("alpha", "HWE significance level", "float", 0.05, "Family-wise level; the per-SNP threshold is this "
              "divided by the number of SNPs (Bonferroni).", 1e-4, 0.5, 0.01),
        Param("use_populations", "Test within populations", "bool", True,
              "Use the 'population' column: test Hardy-Weinberg inside each population instead of the pooled sample. "
              "Switch off to see the Wahlund effect."),
    ],
    references=[
        "Wigginton JE, Cutler DJ, Abecasis GR (2005) A note on exact tests of Hardy-Weinberg equilibrium. "
        "Am J Hum Genet 76:887-893.",
        "Patterson N, Price AL, Reich D (2006) Population structure and eigenanalysis. PLoS Genet 2:e190.",
        "Hudson RR, Slatkin M, Maddison WP (1992) Estimation of levels of gene flow from DNA sequence data. "
        "Genetics 132:583-589.",
    ],
    tags=["population genetics", "HWE", "PCA", "F_ST", "genotypes"],
))


# ---- nj_tree ------------------------------------------------------------------------------------------------------
def _nj_demo():
    t = jc69_tree(n_leaves=8, length=1500, mean_branch=0.05, seed=1)
    return {"fasta": t["seqs"], "truth": {"edges": t["edges"], "n_leaves": t["n_leaves"]}}


def _layout(edges, n_leaves, labels):
    """Rectangular layout of an unrooted tree drawn from its highest-numbered node: returns (x, y) per node and the
    leaf order, with x = distance from that node and y = leaf index (internal nodes at the mean of their children)."""
    import networkx as nx
    G = nx.Graph()
    for a, b, w in edges:
        G.add_edge(a, b, weight=max(w, 0.0))
    root = max(G.nodes)
    x = nx.single_source_dijkstra_path_length(G, root)
    order, seen = [], {root}
    stack = [root]
    while stack:  # depth-first, so leaves come out in drawing order
        node = stack.pop()
        kids = [k for k in G.neighbors(node) if k not in seen]
        seen.update(kids)
        if not kids and node < n_leaves:
            order.append(node)
        stack.extend(sorted(kids, reverse=True))
    y = {leaf: i for i, leaf in enumerate(order)}
    for node in sorted(G.nodes, key=lambda nd: -x[nd]):
        if node not in y:
            kids = [k for k in G.neighbors(node) if k in y and x[k] > x[node]]
            y[node] = float(np.mean([y[k] for k in kids])) if kids else 0.0
    del labels
    return x, y, order


def _nj_run(data, model, bootstrap):
    seqs, truth = split_truth(data, "fasta")
    if not isinstance(seqs, dict) or len(seqs) < 3:
        raise ValueError("input: a FASTA with at least 3 sequences is needed")
    names = list(seqs)
    L = {len(s) for s in seqs.values()}
    if len(L) != 1:
        raise ValueError(f"the sequences must be aligned (equal length); lengths range {min(L)}-{max(L)}")
    P = p_distance(list(seqs.values()))
    D = jukes_cantor(P) if model == "jukes-cantor" else P
    tree = neighbour_joining(D, names)
    res = Result(title="Neighbour-joining tree")
    res.metric("Sequences", len(names), help="Leaves of the tree.")
    res.metric("Alignment length", next(iter(L)), unit="bp", help="Columns in the alignment.")
    off = ~np.eye(len(names), dtype=bool)
    res.metric("Mean p-distance", float(np.nanmean(P[off])),
               help="Mean fraction of differing sites between pairs; above about 0.3 the Jukes-Cantor correction "
                    "matters a lot.")
    res.metric("Mean corrected distance", float(np.nanmean(D[off])),
               help="Mean distance actually used for the tree (substitutions per site under the chosen model).")
    if truth:
        rf, denom = robinson_foulds(tree["edges"], truth["edges"], truth["n_leaves"])
        res.metric("Robinson-Foulds distance", rf,
                   help=f"Splits present in one tree but not the other (0 = the inferred topology equals the true one; "
                        f"maximum here {denom}).")
        res.metric("Splits recovered", 1 - rf / max(denom, 1),
                   help="Fraction of internal branches shared with the true tree.")
    if bootstrap:
        rng = np.random.default_rng(0)
        arr = np.array([list(s) for s in seqs.values()])
        from ..core_popgen import splits as _splits
        ref_splits = _splits(tree["edges"], len(names), 0)
        support = dict.fromkeys(ref_splits, 0)
        for _ in range(bootstrap):
            cols = rng.integers(0, arr.shape[1], arr.shape[1])
            bs = ["".join(row) for row in arr[:, cols]]
            Pb = p_distance(bs)
            Db = jukes_cantor(Pb) if model == "jukes-cantor" else Pb
            try:
                sb = _splits(neighbour_joining(Db, names)["edges"], len(names), 0)
            except ValueError:
                continue
            for s in ref_splits & sb:
                support[s] += 1
        vals = np.array(sorted(support.values())) / bootstrap if support else np.array([np.nan])
        res.metric("Min bootstrap support", float(vals.min()),
                   help=f"Lowest fraction of {bootstrap} resampled alignments recovering a branch of this tree; "
                        "branches below about 0.7 should not be trusted.")
        res.table("Bootstrap support per branch", ["branch (taxa on one side)", "support"],
                  [[", ".join(sorted(names[i] for i in s)), round(c / bootstrap, 3)]
                   for s, c in sorted(support.items(), key=lambda kv: kv[1])])
    x, y, order = _layout(tree["edges"], len(names), names)
    series = []
    for a, b, _w in tree["edges"]:  # one L-shaped path per branch (a plot series cannot be broken into pieces)
        hi, lo = (a, b) if x[a] < x[b] else (b, a)
        series.append({"kind": "line", "color": "#8899bb", "width": 1.6,
                       "x": [x[hi], x[hi], x[lo]], "y": [y[hi], y[lo], y[lo]]})
    for i, leaf in enumerate(order):  # named tips, so the legend maps colours to taxa
        series.append({"name": names[leaf], "kind": "scatter", "color": PALETTE[i % len(PALETTE)],
                       "x": [x[leaf]], "y": [y[leaf]]})
    res.plot("Neighbour-joining tree", series, "substitutions per site from the deepest node", "taxon (see legend)",
             "Horizontal distance is evolutionary change; the vertical order carries no meaning. Tip colours match the "
             "legend.")
    res.table("Distance matrix (corrected)", ["taxon"] + names,
              [[names[i]] + [round(float(D[i, j]), 4) for j in range(len(names))] for i in range(len(names))])
    res.plot("Jukes-Cantor correction", [
        {"name": "corrected distance", "kind": "line", "x": list(np.linspace(0, 0.7, 50)),
         "y": list(jukes_cantor(np.linspace(0, 0.7, 50)))},
        {"name": "uncorrected (p-distance)", "kind": "line", "color": "#ff6b3d", "x": [0, 0.7], "y": [0, 0.7]}],
        "observed fraction of differing sites", "substitutions per site",
        "Sites can change more than once, so the observed difference saturates: the correction stretches large "
        "distances back out.")
    res.attach("tree.nwk", tree["newick"] + "\n")
    res.note("Neighbour joining builds one tree quickly by repeatedly joining the pair of taxa that is closest after "
             "correcting for each taxon's overall divergence (the Q criterion), which keeps a fast-evolving lineage "
             "from being dragged to the base. It gives branch lengths and is consistent if the distances are additive, "
             "but it reports no measure of uncertainty by itself: use the bootstrap column, and maximum likelihood "
             "(RAxML, IQ-TREE) for publication trees. The Newick string is attached as tree.nwk.")
    return res


register(Tool(
    id="nj_tree", title="Neighbour-joining tree", area=AREA, level="routine",
    summary="Build a phylogenetic tree from aligned sequences by neighbour joining, with bootstrap support.",
    help="""**What it does.** Turns an alignment into pairwise genetic distances and builds a neighbour-joining tree,
with optional bootstrap support for each branch and a Newick file you can open in any tree viewer.

**When to use it.** A quick tree for a gene family, a set of isolates or barcode sequences; a starting tree for
maximum-likelihood methods; checking which samples group together (outbreak clusters, contamination).

**How it works.** *Distances*: the p-distance is the fraction of differing columns. Because a site can change more than
once, p saturates; the Jukes-Cantor correction d = -3/4 ln(1 - 4p/3) estimates the number of substitutions per site
under the simplest model (equal base frequencies, equal rates). *Neighbour joining* (Saitou & Nei 1987) repeatedly
joins the pair minimising Q_ij = (n-2) d_ij - sum_k d_ik - sum_k d_jk; subtracting each taxon's total divergence means a
fast-evolving taxon is not joined to the root by mistake. Each join gives branch lengths and replaces the pair by one
node, until two nodes remain. *Bootstrap*: alignment columns are resampled with replacement and the tree rebuilt; the
support of a branch is the fraction of replicates containing the same split.

**Pitfalls.** The sequences must be aligned (equal length); gaps and Ns are skipped pairwise. Jukes-Cantor ignores
unequal base composition and transition/transversion bias, so distant sequences are underestimated (use a richer
model, or maximum likelihood). Neighbour joining returns a single tree with no likelihood, and long-branch taxa can
still be misplaced. The tree is unrooted: the leftmost node here is an arbitrary starting point, not an ancestor.

**On the demo data.** Eight sequences of 1500 bp evolved down a random tree under Jukes-Cantor (mean branch 0.05
substitutions/site). The Robinson-Foulds distance to the true topology is 0 (every split recovered). With faster
branches (0.08) and the same length the method occasionally misplaces one short internal branch, which the bootstrap
column then shows as low support.""",
    input_kind="fasta", run=_nj_run, demo=_nj_demo,
    input_help="A FASTA file of ALIGNED sequences (all the same length, gaps as '-'), 3 or more records; the record "
               "names become the tip labels.",
    params=[
        Param("model", "Distance model", "choice", "jukes-cantor", "How to turn observed differences into distances: "
              "'p-distance' is the raw fraction of differing sites; 'jukes-cantor' corrects for repeated substitutions "
              "at the same site.", choices=["jukes-cantor", "p-distance"]),
        Param("bootstrap", "Bootstrap replicates", "int", 100, "Resampled alignments used to measure branch support "
              "(0 = skip; 100 is usual, 1000 for publication).", 0, 500, 10),
    ],
    references=[
        "Saitou N, Nei M (1987) The neighbor-joining method: a new method for reconstructing phylogenetic trees. "
        "Mol Biol Evol 4:406-425.",
        "Jukes TH, Cantor CR (1969) Evolution of protein molecules. In: Mammalian Protein Metabolism, pp. 21-132.",
        "Felsenstein J (1985) Confidence limits on phylogenies: an approach using the bootstrap. Evolution 39:783-791.",
        "Robinson DF, Foulds LR (1981) Comparison of phylogenetic trees. Math Biosci 53:131-147.",
    ],
    tags=["phylogenetics", "tree", "neighbour joining", "Newick", "distance"],
))
