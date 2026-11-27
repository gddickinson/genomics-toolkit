"""Synthetic population-genetic and phylogenetic data with known truth.

- `balding_nichols`: genotypes for several populations drifted apart by a chosen F_ST, plus SNPs deliberately put out
  of Hardy-Weinberg proportions (an excess of homozygotes, as a genotyping artefact would give).
- `jc69_tree`: sequences evolved down a random binary tree under the Jukes-Cantor model, with the true topology.
"""
from __future__ import annotations

import numpy as np


def balding_nichols(n_pops: int = 3, n_per_pop: int = 40, n_snps: int = 600, fst: float = 0.03,
                    n_violating: int = 20, excess_hom: float = 0.5, seed: int = 4) -> dict:
    """Balding-Nichols model: an ancestral allele frequency p is drawn per SNP, each population's frequency is then
    drawn from Beta(p(1-F)/F, (1-p)(1-F)/F) (mean p, variance F p(1-p)), and genotypes are Binomial(2, p_pop).

    `n_violating` SNPs are then given an excess of homozygotes within every population (a fraction `excess_hom` of
    the heterozygotes are made homozygous), imitating allele drop-out.
    Returns the genotype matrix (samples x SNPs), population labels and the indices of the violating SNPs.
    """
    rng = np.random.default_rng(seed)
    p = rng.uniform(0.1, 0.9, n_snps)
    a = p * (1 - fst) / fst
    b = (1 - p) * (1 - fst) / fst
    labels = np.repeat([f"POP{i + 1}" for i in range(n_pops)], n_per_pop)
    G = np.zeros((n_pops * n_per_pop, n_snps), np.int8)
    for i in range(n_pops):
        pi = rng.beta(a, b)
        G[i * n_per_pop:(i + 1) * n_per_pop] = rng.binomial(2, pi, size=(n_per_pop, n_snps))
    viol = np.sort(rng.choice(n_snps, size=n_violating, replace=False))
    for j in viol:
        het = np.nonzero(G[:, j] == 1)[0]
        pick = rng.choice(het, size=int(round(excess_hom * len(het))), replace=False) if len(het) else []
        for s in pick:
            G[s, j] = 2 * rng.integers(2)
    return {"G": G, "labels": labels, "violating": viol, "fst": fst}


def random_tree(n_leaves: int, rng, mean_branch: float = 0.08) -> list[tuple]:
    """Random binary tree built by repeatedly joining two active nodes. Returns (parent, child, length) edges with
    leaves numbered 0..n_leaves-1 and internal nodes from n_leaves upwards."""
    active = list(range(n_leaves))
    edges = []
    nxt = n_leaves
    while len(active) > 2:
        i, j = rng.choice(len(active), size=2, replace=False)
        a, b = active[int(i)], active[int(j)]
        edges.append((nxt, a, float(rng.exponential(mean_branch))))
        edges.append((nxt, b, float(rng.exponential(mean_branch))))
        active = [k for k in active if k not in (a, b)] + [nxt]
        nxt += 1
    edges.append((max(active), min(active), float(rng.exponential(mean_branch))))
    return edges  # every edge is (higher node, lower node), so the highest node is a valid root for traversal


def jc69_tree(n_leaves: int = 8, length: int = 1200, mean_branch: float = 0.08, seed: int = 9) -> dict:
    """Evolve a random sequence down a random tree under Jukes-Cantor: along a branch of length d, each site changes to
    a different base with probability 3/4 (1 - exp(-4d/3)), the new base chosen uniformly from the other three.

    Returns {"seqs": {name: sequence}, "edges": true tree edges, "n_leaves": n}.
    """
    rng = np.random.default_rng(seed)
    edges = random_tree(n_leaves, rng, mean_branch)
    root = max(max(a, b) for a, b, _ in edges)
    seqs = {root: rng.integers(0, 4, length)}
    children: dict[int, list] = {}
    for a, b, w in edges:
        children.setdefault(a, []).append((b, w))
    stack = [root]
    while stack:
        node = stack.pop()
        for child, w in children.get(node, []):
            p_change = 0.75 * (1 - np.exp(-4 * w / 3))
            s = seqs[node].copy()
            ch = rng.random(length) < p_change
            s[ch] = (s[ch] + rng.integers(1, 4, ch.sum())) % 4
            seqs[child] = s
            stack.append(child)
    out = {f"taxon{i + 1}": "".join("ACGT"[b] for b in seqs[i]) for i in range(n_leaves)}
    return {"seqs": out, "edges": edges, "n_leaves": n_leaves, "names": list(out)}
