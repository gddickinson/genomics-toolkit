"""Population genetics and phylogenetics basics: allele frequencies, the Hardy-Weinberg exact test, PCA on genotypes,
genetic distances and neighbour-joining trees.

Genotypes are coded 0, 1, 2 = copies of the alternative allele (missing = -1 or NaN), the usual "dosage" matrix with
samples in rows and SNPs in columns.
"""
from __future__ import annotations

import numpy as np

# ---- allele frequencies and Hardy-Weinberg -----------------------------------------------------------------------


def geno_counts(g: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Counts of homozygous reference, heterozygous and homozygous alternative genotypes per SNP (columns of g)."""
    g = np.asarray(g, float)
    ok = np.isfinite(g) & (g >= 0)
    return ((ok & (g == 0)).sum(0), (ok & (g == 1)).sum(0), (ok & (g == 2)).sum(0))


def allele_freq(g: np.ndarray) -> np.ndarray:
    """Alternative-allele frequency per SNP, ignoring missing calls."""
    g = np.asarray(g, float)
    ok = np.isfinite(g) & (g >= 0)
    n = ok.sum(0)
    return np.where(n > 0, np.where(ok, g, 0).sum(0) / np.maximum(2 * n, 1), np.nan)


def hwe_exact(n_hom_ref: int, n_het: int, n_hom_alt: int) -> float:
    """Exact test of Hardy-Weinberg proportions for one biallelic SNP (Wigginton, Cutler & Abecasis 2005).

    Conditional on the allele counts, the probability of a genotype table with `h` heterozygotes is
      P(h) = n! / (n_rr! n_rh! n_aa!) * 2^h * (n_r! n_a!) / (2n)!,
    computed here by the recursion P(h-2)/P(h) used in the original paper. The p value is the total probability of
    every h whose probability is <= that of the observed h (a two-sided exact test).
    """
    n_hom_ref, n_het, n_hom_alt = int(n_hom_ref), int(n_het), int(n_hom_alt)
    n = n_hom_ref + n_het + n_hom_alt
    if n == 0:
        return float("nan")
    rare = 2 * min(n_hom_ref, n_hom_alt) + n_het  # copies of the rarer allele
    if rare == 0 or rare == 2 * n:
        return 1.0
    probs = np.zeros(rare + 1)
    mid = rare * (2 * n - rare) // (2 * n)
    if (mid & 1) != (rare & 1):
        mid += 1
    probs[mid] = 1.0
    total = probs[mid]
    # downwards: fewer heterozygotes
    curr_hom_r, curr_hom_a = (rare - mid) // 2, n - mid - (rare - mid) // 2
    h = mid
    while h > 1:
        probs[h - 2] = probs[h] * h * (h - 1.0) / (4.0 * (curr_hom_r + 1) * (curr_hom_a + 1))
        total += probs[h - 2]
        curr_hom_r += 1
        curr_hom_a += 1
        h -= 2
    # upwards: more heterozygotes
    curr_hom_r, curr_hom_a = (rare - mid) // 2, n - mid - (rare - mid) // 2
    h = mid
    while h <= rare - 2:
        probs[h + 2] = probs[h] * 4.0 * curr_hom_r * curr_hom_a / ((h + 2.0) * (h + 1.0))
        total += probs[h + 2]
        curr_hom_r -= 1
        curr_hom_a -= 1
        h += 2
    probs /= total
    p = probs[probs <= probs[n_het] * (1 + 1e-12)].sum()
    return float(min(p, 1.0))


def hwe_table(g: np.ndarray, labels=None) -> dict:
    """Per-SNP HWE exact p values. With population `labels`, each population is tested separately and the per-SNP
    p value is the smallest one (Bonferroni-adjusted by the number of populations), which avoids calling SNPs out of
    equilibrium merely because the sample mixes populations (the Wahlund effect)."""
    g = np.asarray(g, float)
    groups = [(None, np.ones(len(g), bool))]
    if labels is not None:
        labels = np.asarray(labels)
        groups = [(lab, labels == lab) for lab in np.unique(labels)]
    per = []
    for _, m in groups:
        rr, rh, aa = geno_counts(g[m])
        per.append(np.array([hwe_exact(a, b, c) for a, b, c in zip(rr, rh, aa)]))
    per = np.array(per)
    p = np.minimum(per.min(axis=0) * len(groups), 1.0) if len(groups) > 1 else per[0]
    rr, rh, aa = geno_counts(g)
    return {"p": p, "per_pop": per, "pops": [lab for lab, _ in groups], "pooled_p": np.array(
        [hwe_exact(a, b, c) for a, b, c in zip(rr, rh, aa)]), "counts": (rr, rh, aa)}


def fst_hudson(g: np.ndarray, labels) -> float:
    """Mean F_ST between two or more populations (Hudson 1992 estimator averaged over SNPs, ratio of averages)."""
    labels = np.asarray(labels)
    pops = np.unique(labels)
    if len(pops) < 2:
        return float("nan")
    num, den = [], []
    for i in range(len(pops)):
        for j in range(i + 1, len(pops)):
            gi, gj = g[labels == pops[i]], g[labels == pops[j]]
            p1, p2 = allele_freq(gi), allele_freq(gj)
            n1, n2 = 2 * len(gi), 2 * len(gj)
            n = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
            d = p1 * (1 - p2) + p2 * (1 - p1)
            num.append(np.nansum(n))
            den.append(np.nansum(d))
    return float(np.sum(num) / np.sum(den)) if np.sum(den) > 0 else float("nan")


# ---- PCA ----------------------------------------------------------------------------------------------------------
def genotype_pca(g: np.ndarray, n_pc: int = 4, maf_min: float = 0.02):
    """PCA of a genotype dosage matrix, standardised as in Patterson et al. 2006: each SNP is centred on 2p and divided
    by sqrt(p(1-p)) (its binomial standard deviation), so SNPs contribute according to drift rather than frequency.

    Returns (scores samples x n_pc, explained variance fraction per PC, SNPs kept).
    """
    g = np.asarray(g, float)
    g = np.where(np.isfinite(g) & (g >= 0), g, np.nan)
    p = allele_freq(g)
    keep = np.isfinite(p) & (np.minimum(p, 1 - p) >= maf_min)
    if keep.sum() < 2:
        raise ValueError("fewer than 2 SNPs pass the minor-allele-frequency filter")
    X = g[:, keep]
    p = p[keep]
    X = np.where(np.isnan(X), 2 * p, X)  # mean imputation
    Z = (X - 2 * p) / np.sqrt(np.maximum(p * (1 - p), 1e-12))
    Z -= Z.mean(0)
    n_pc = int(min(n_pc, min(Z.shape) - 1))
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    var = S ** 2 / np.sum(S ** 2)
    return U[:, :n_pc] * S[:n_pc], var[:n_pc], int(keep.sum())


# ---- distances and neighbour joining -------------------------------------------------------------------------------
def p_distance(seqs: list[str]) -> np.ndarray:
    """Pairwise proportion of differing sites between aligned sequences (gaps and Ns ignored pairwise)."""
    arr = np.array([np.frombuffer(s.upper().encode(), np.uint8) for s in seqs])
    bad = ~np.isin(arr, [ord(b) for b in "ACGT"])
    n = len(seqs)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            ok = ~(bad[i] | bad[j])
            D[i, j] = D[j, i] = (arr[i][ok] != arr[j][ok]).mean() if ok.any() else np.nan
    return D


def jukes_cantor(D: np.ndarray) -> np.ndarray:
    """Jukes-Cantor (1969) correction for multiple substitutions at the same site:
    d = -3/4 ln(1 - 4p/3). Saturated pairs (p >= 0.75) give infinity, so they are capped."""
    p = np.clip(np.asarray(D, float), 0, 0.7499)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = -0.75 * np.log(1 - 4 * p / 3)
    return np.nan_to_num(d, nan=0.0, posinf=3.0)


def neighbour_joining(D: np.ndarray, names: list[str]) -> dict:
    """Neighbour joining (Saitou & Nei 1987): repeatedly join the pair minimising
    Q_ij = (n-2) d_ij - sum_k d_ik - sum_k d_jk, which corrects the naive "closest pair" rule for unequal
    evolutionary rates, until one node is left. Returns {"newick", "edges", "nodes"}."""
    D = np.array(D, float)
    n0 = len(names)
    if n0 < 3:
        raise ValueError("neighbour joining needs at least 3 sequences")
    active = list(range(n0))
    label = {i: names[i] for i in range(n0)}
    newick = {i: names[i] for i in range(n0)}
    edges = []
    nxt = n0
    M = {(i, j): D[i, j] for i in range(n0) for j in range(n0)}
    while len(active) > 2:
        n = len(active)
        tot = {i: sum(M[(i, k)] for k in active if k != i) for i in active}
        best, pair = None, None
        for a in range(n):
            for b in range(a + 1, n):
                i, j = active[a], active[b]
                q = (n - 2) * M[(i, j)] - tot[i] - tot[j]
                if best is None or q < best:
                    best, pair = q, (i, j)
        i, j = pair
        dij = M[(i, j)]
        li = 0.5 * dij + (tot[i] - tot[j]) / (2 * (n - 2))
        lj = dij - li
        u = nxt
        nxt += 1
        edges.append((u, i, max(li, 0.0)))
        edges.append((u, j, max(lj, 0.0)))
        newick[u] = f"({newick[i]}:{max(li, 0.0):.5f},{newick[j]}:{max(lj, 0.0):.5f})"
        label[u] = f"n{u}"
        for k in active:
            if k in (i, j):
                continue
            M[(u, k)] = M[(k, u)] = 0.5 * (M[(i, k)] + M[(j, k)] - dij)
        M[(u, u)] = 0.0
        active = [k for k in active if k not in (i, j)] + [u]
    i, j = active
    d = max(M[(i, j)], 0.0)
    edges.append((i, j, d))
    return {"newick": f"({newick[i]}:{d:.5f},{newick[j]}:0.00000);", "edges": edges, "n_leaves": n0,
            "labels": label}


def splits(edges: list[tuple], n_leaves: int, n_nodes: int) -> set:
    """The set of non-trivial splits (bipartitions of the leaves) of an unrooted tree given as (parent, child, length)
    edges; used to compare tree topologies."""
    import networkx as nx
    G = nx.Graph()
    for a, b, w in edges:
        G.add_edge(a, b, weight=w)
    leaves = set(range(n_leaves))
    out = set()
    for a, b in G.edges():
        H = G.copy()
        H.remove_edge(a, b)
        side = frozenset(nx.node_connected_component(H, a) & leaves)
        other = frozenset(leaves - side)
        if 2 <= len(side) <= n_leaves - 2:
            out.add(min(side, other, key=lambda s: (len(s), sorted(s))))
    del n_nodes
    return out


def robinson_foulds(edges_a, edges_b, n_leaves: int) -> tuple[int, int]:
    """Robinson-Foulds distance (Robinson & Foulds 1981): the number of splits present in one tree but not the other,
    with the maximum possible value for this number of leaves."""
    sa = splits(edges_a, n_leaves, 0)
    sb = splits(edges_b, n_leaves, 0)
    return len(sa ^ sb), len(sa) + len(sb)
