"""CRISPR guide design, population genetics and neighbour joining, scored against known truth."""
from math import lgamma

import numpy as np
import pytest

from genokit import core_crispr as cc
from genokit import core_popgen as cp
from genokit import registry
from genokit.core_seq import revcomp
from genokit.synth_popgen import balding_nichols, jc69_tree
from genokit.tools.crispr import plant_off_targets


# ---- CRISPR -------------------------------------------------------------------------------------------------------
def test_find_guides_respects_the_pam():
    # forward: 20-nt protospacer then AGG; reverse: CCT then 20 nt
    fwd = "AAAAA" + "ACGT" * 5 + "AGG" + "AAAAA"
    guides = cc.find_guides(fwd, 0, len(fwd))
    plus = [g for g in guides if g["strand"] == "+"]
    assert any(g["guide"] == "ACGT" * 5 and g["pam"] == "AGG" and g["pos"] == 5 for g in plus)
    for g in guides:
        assert len(g["guide"]) == 20 and g["pam"][1:] in ("GG",)
        if g["strand"] == "-":
            assert revcomp(fwd[g["pos"]:g["pos"] + 20]) == g["guide"]
    assert all(g["pam"][1:] == "GG" for g in cc.find_guides("ACGT" * 10, 0, 40))


def test_mit_score_behaviour():
    assert cc.mit_score([]) == 100.0
    # a mismatch next to the PAM (position 20, index 19) hurts far more than one at the far end
    assert cc.mit_score([19]) < cc.mit_score([0])
    assert cc.mit_score([0]) == pytest.approx(100.0, abs=1e-9)   # weight 0 at position 1
    assert cc.mit_score([17, 18]) < cc.mit_score([17])
    assert cc.specificity([]) == 100.0
    assert cc.specificity([100.0]) == pytest.approx(50.0)
    assert 0 < cc.specificity([50, 30, 20]) < 100


def test_heuristic_flags_bad_guides():
    good, flags = cc.heuristic_score("GACCTGAGCATCGAGTACAG")
    poly, pflags = cc.heuristic_score("GATTTTCAGATCGAGTACAG")
    at_rich, aflags = cc.heuristic_score("AAATAAATAAATAAATAAAT")
    assert good > poly and good > at_rich
    assert any("poly-T" in f for f in pflags)
    assert any("GC" in f for f in aflags)
    assert flags == [] and 0 <= good <= 100


def test_off_target_scan_finds_planted_sites():
    ref = {"c1": "".join(np.random.default_rng(5).choice(list("ACGT"), 6000))}
    guide = cc.find_guides(ref["c1"], 1000, 1200)[0]["guide"]  # a real guide, i.e. one with an NGG PAM
    ref2, planted = plant_off_targets(ref, guide, n_one=2, n_two=3, seed=2)
    hits = cc.off_targets(guide, ref2, max_mm=3, allow_nag=True)
    found = {h["pos"] for h in hits}
    assert any(h["n_mm"] == 0 for h in hits), "the guide's own site must be found"
    assert all(p["pos"] in found for p in planted), "every planted off-target must be found"
    assert sum(h["n_mm"] == 1 for h in hits) >= 2
    for h in hits:
        assert len(h["mm_positions"]) == h["n_mm"]
        assert all(1 <= p <= 20 for p in h["mm_positions"])
        assert h["score"] <= 100.0 + 1e-9
    assert found, "at least one site"
    with pytest.raises(ValueError):
        cc.off_targets("ACGT", ref2)          # wrong guide length
    with pytest.raises(ValueError):
        cc.off_targets("N" * 20, ref2)        # not A/C/G/T


def test_crispr_demo_recovers_every_planted_off_target():
    res = registry.get("crispr_guides").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["Guides found"] > 10
    assert m["Planted off-targets found"] == 1.0
    assert m["Worst specificity"] < 60, "the guide with planted off-targets must score poorly"
    assert "guides.fa" in res.files
    with pytest.raises(ValueError):
        registry.get("crispr_guides").execute({"fasta": {"c1": "ACGT" * 50}}, {"contig": "nope"})
    with pytest.raises(ValueError):
        registry.get("crispr_guides").execute({"fasta": {"c1": "ACGT" * 50}}, {"contig": "c1", "start": 100,
                                                                               "end": 50})
    empty = registry.get("crispr_guides").execute({"fasta": {"c1": "A" * 300}}, {"contig": "c1", "start": 0,
                                                                                 "end": 300})
    assert {x["label"]: x["value"] for x in empty.metrics}["Guides found"] == 0


# ---- population genetics -------------------------------------------------------------------------------------------
def _brute_hwe(a, b, c):
    """Exact HWE p value computed directly from the multinomial formula, for checking the fast recursion."""
    n, nA, na = a + b + c, 2 * a + b, 2 * c + b
    hs = [h for h in range(min(nA, na) + 1) if (nA - h) % 2 == 0]

    def lp(h):
        hr, ha = (nA - h) // 2, (na - h) // 2
        return (lgamma(n + 1) - lgamma(hr + 1) - lgamma(h + 1) - lgamma(ha + 1) + h * np.log(2)
                + lgamma(nA + 1) + lgamma(na + 1) - lgamma(2 * n + 1))
    ps = np.exp([lp(h) for h in hs])
    ps /= ps.sum()
    return float(ps[ps <= ps[hs.index(b)] * (1 + 1e-12)].sum())


def test_hwe_exact_matches_direct_computation():
    rng = np.random.default_rng(0)
    for _ in range(60):
        n = int(rng.integers(5, 150))
        g = rng.binomial(2, rng.uniform(0.05, 0.5), n)
        a, b, c = (g == 0).sum(), (g == 1).sum(), (g == 2).sum()
        assert cp.hwe_exact(a, b, c) == pytest.approx(_brute_hwe(a, b, c), abs=1e-9)
    assert cp.hwe_exact(10, 0, 0) == 1.0          # monomorphic
    assert np.isnan(cp.hwe_exact(0, 0, 0))        # no samples
    assert cp.hwe_exact(50, 0, 50) < 1e-10        # every individual homozygous: far from equilibrium


def test_allele_frequency_and_missing_data():
    g = np.array([[0, 1, -1], [2, 1, 2], [1, 1, 2]], float)
    assert cp.allele_freq(g) == pytest.approx([0.5, 0.5, 1.0])
    rr, rh, aa = cp.geno_counts(g)
    assert list(rr) == [1, 0, 0] and list(rh) == [1, 3, 0] and list(aa) == [1, 0, 2]


def test_structure_recovered_by_pca_and_fst():
    bn = balding_nichols(n_pops=3, n_per_pop=40, n_snps=600, fst=0.03, excess_hom=0.8, seed=4)
    G, labels = bn["G"], bn["labels"]
    fst = cp.fst_hudson(G, labels)
    assert 0.015 < fst < 0.05, f"F_ST {fst:.3f} should be near the simulated 0.03"
    assert np.isnan(cp.fst_hudson(G, np.full(len(G), "one"))), "F_ST needs at least two populations"
    scores, var, kept = cp.genotype_pca(G, 4)
    assert kept > 500 and scores.shape == (120, 4)
    assert var[0] > var[-1]
    from sklearn.cluster import KMeans
    from sklearn.metrics import adjusted_rand_score
    ari = adjusted_rand_score(labels, KMeans(3, n_init=10, random_state=0).fit_predict(scores[:, :2]))
    assert ari > 0.8, f"adjusted Rand index {ari:.3f}"
    with pytest.raises(ValueError):
        cp.genotype_pca(np.zeros((5, 3)), 2)      # no variable SNPs


def test_hwe_within_populations_beats_pooling():
    bn = balding_nichols(fst=0.10, excess_hom=0.8, seed=4)
    h = cp.hwe_table(bn["G"], bn["labels"])
    thresh = 0.05 / bn["G"].shape[1]
    within = set(np.nonzero(h["p"] < thresh)[0])
    pooled = set(np.nonzero(h["pooled_p"] < thresh)[0])
    planted = set(map(int, bn["violating"]))
    assert len(within & planted) / len(planted) == 1.0, "every planted SNP should be detected"
    assert not (within - planted), "no false positives when testing within populations"
    assert len(pooled - planted) > len(within - planted), "pooling populations creates false positives (Wahlund)"
    eq = sorted(set(range(bn["G"].shape[1])) - planted)
    lp = lambda p: float(np.mean(-np.log10(np.maximum(p[eq], 1e-300))))  # noqa: E731
    assert lp(h["pooled_p"]) > 2 * lp(h["p"]), "pooled tests are inflated even where SNPs are in equilibrium"


def test_popgen_tool_demo_and_errors():
    res = registry.get("popgen_pca").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["Planted HWE SNPs found"] == 1.0 and m["HWE false positives"] == 0
    assert m["Cluster agreement (ARI)"] > 0.8
    assert 0.07 < m["F_ST"] < 0.13
    assert m["Extra outliers if pooled"] > 0
    import pandas as pd
    t = registry.get("popgen_pca")
    with pytest.raises(ValueError):
        t.execute({"table": pd.DataFrame()})
    with pytest.raises(ValueError):
        t.execute({"table": pd.DataFrame({"sample": ["a", "b", "c"], "snp1": [0, 1, 2]})})   # one SNP only
    with pytest.raises(ValueError):
        t.execute({"table": pd.DataFrame({"snp1": [0, 5, 2], "snp2": [0, 1, 2]})})           # genotype 5


# ---- phylogenetics --------------------------------------------------------------------------------------------------
def test_jukes_cantor_correction():
    assert cp.jukes_cantor(np.array([0.0]))[0] == 0.0
    assert cp.jukes_cantor(np.array([0.1]))[0] > 0.1          # correction stretches distances
    assert cp.jukes_cantor(np.array([0.74]))[0] > 2.0         # near saturation
    assert np.isfinite(cp.jukes_cantor(np.array([0.9]))[0])   # capped, not infinite


def test_p_distance_and_nj_on_a_known_tree():
    t = jc69_tree(n_leaves=8, length=1500, mean_branch=0.05, seed=1)
    seqs = list(t["seqs"].values())
    P = cp.p_distance(seqs)
    assert np.allclose(np.diag(P), 0) and np.allclose(P, P.T)
    tree = cp.neighbour_joining(cp.jukes_cantor(P), t["names"])
    rf, denom = cp.robinson_foulds(tree["edges"], t["edges"], 8)
    assert rf == 0, f"Robinson-Foulds distance {rf} of {denom}"
    assert tree["newick"].endswith(");") and tree["newick"].count("(") == tree["newick"].count(")")
    assert all(name in tree["newick"] for name in t["names"])
    with pytest.raises(ValueError):
        cp.neighbour_joining(np.zeros((2, 2)), ["a", "b"])     # fewer than 3 taxa


def test_nj_tool_demo_and_errors():
    res = registry.get("nj_tree").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["Robinson-Foulds distance"] == 0 and m["Splits recovered"] == 1.0
    assert 0 < m["Mean p-distance"] < m["Mean corrected distance"]
    assert "tree.nwk" in res.files
    t = registry.get("nj_tree")
    with pytest.raises(ValueError):
        t.execute({"fasta": {"a": "ACGT", "b": "ACGA"}})                       # fewer than 3 sequences
    with pytest.raises(ValueError):
        t.execute({"fasta": {"a": "ACGT", "b": "ACG", "c": "ACGTA"}})          # not aligned
    res2 = t.execute({"fasta": {k: v[:300] for k, v in jc69_tree(n_leaves=4, seed=2)["seqs"].items()}},
                     {"model": "p-distance", "bootstrap": 0})
    assert {x["label"] for x in res2.metrics} >= {"Sequences", "Mean p-distance"}
