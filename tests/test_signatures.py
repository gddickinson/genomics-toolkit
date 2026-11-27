"""Mutational signatures: the SBS96 catalogue, NMF extraction and NNLS refitting, scored against known truth."""
import numpy as np
import pytest

from genokit import core_signatures as cs
from genokit import registry
from genokit.formats_aln import Variant
from genokit.synth_genome import demo_genome
from genokit.synth_signatures import plant_mutations, synthetic_catalogues, synthetic_signatures


def test_sbs_type_strand_convention():
    assert cs.sbs_type("ACG", "T") == "A[C>T]G"          # already pyrimidine-centred
    assert cs.sbs_type("CGT", "T") == "A[C>A]G"          # G>T on the given strand = C>A on the other
    assert cs.sbs_type("TTA", "C") == "T[T>C]A"
    assert cs.sbs_type("ANG", "T") is None               # N in the context
    assert cs.sbs_type("ACG", "C") is None               # ALT equals REF
    assert len(cs.SBS96) == 96 and len(set(cs.SBS96)) == 96
    assert cs.SBS96[0] == "A[C>A]A" and cs.SBS96[-1] == "T[T>G]T"


def test_catalogue_counts_match_what_was_planted():
    g = demo_genome()
    S, _ = synthetic_signatures(["SYN-A", "SYN-C"])
    expo = np.array([0.7, 0.3])
    variants, drawn = plant_mutations(g.ref, S, expo, 250, seed=3)
    counts, info = cs.catalogue(variants, g.ref)
    assert info["used"] == len(variants) == drawn.sum()
    assert np.array_equal(counts, drawn)
    assert cs.cosine(counts, S @ expo) > 0.9


def test_catalogue_skips_bad_records():
    ref = {"c1": "ACGTACGTACGTACGT"}
    bad = [Variant("c1", 5, "A", "AC"),            # not an SNV
           Variant("c1", 5, "T", "G"),             # REF does not match (c1[4] = A)
           Variant("cX", 5, "A", "G"),             # unknown contig
           Variant("c1", 1, "A", "G")]             # no 5' context (contig edge)
    counts, info = cs.catalogue(bad, ref)
    assert counts.sum() == 0
    assert (info["not_snv"], info["ref_mismatch"], info["no_contig"], info["bad_context"]) == (1, 1, 1, 1)


def test_cosine_and_matching():
    S, names = synthetic_signatures()
    assert np.allclose(np.diag(cs.cosine_matrix(S, S)), 1.0)
    shuffled = S[:, ::-1]
    r, c, cos = cs.match_signatures(shuffled, S)
    assert np.allclose(cos, 1.0)
    assert np.allclose(np.linalg.norm(S.sum(axis=0) - 1), 0, atol=1e-9)
    assert len(names) == 6


def test_extract_recovers_synthetic_signatures():
    V, S, E, _ = synthetic_catalogues(n_samples=24, seed=7)
    out = cs.extract(V, 4, n_runs=5, seed=1)
    _, c, cos = cs.match_signatures(out["W"], S)
    assert cos.min() > 0.9, f"worst signature cosine {cos.min():.3f}"
    assert out["mean_cosine"] > 0.95
    assert out["min_stability"] > 0.8
    r = np.corrcoef(out["H"].ravel(), E[c].ravel())[0, 1]
    assert r > 0.9, f"exposure correlation {r:.3f}"


def test_choose_k_finds_the_right_number():
    V, S, _, _ = synthetic_catalogues(n_samples=30, seed=21)
    k, table = cs.choose_k(V, 2, 5, n_runs=5, seed=0)
    assert k == S.shape[1] == 4
    assert [t["k"] for t in table] == [2, 3, 4, 5]


def test_refit_exposures_and_no_false_positives():
    S, names = synthetic_signatures()
    V, Sused, E, used = synthetic_catalogues(n_samples=8, sig_names=("SYN-A", "SYN-C", "SYN-E"), mean_burden=600,
                                             seed=5)
    out = cs.refit(V, S, threshold=0.01, n_boot=20, seed=0)
    share = out["E"] / V.sum(axis=0)
    truth = np.zeros_like(share)
    for i, n in enumerate(used):
        truth[names.index(n)] = E[i] / V.sum(axis=0)
    assert np.abs(share - truth).mean() < 0.05
    unused = [j for j, n in enumerate(names) if n not in used]
    assert share[unused].max() < 0.15
    assert np.nanmean(out["cosine"]) > 0.95
    lo, hi = out["lo"], out["hi"]
    inside = ((out["E"] >= lo - 1e-9) & (out["E"] <= hi + 1e-9))[out["E"] > 0]
    assert inside.mean() > 0.8


def test_refit_drops_signatures_that_do_not_help():
    S, _ = synthetic_signatures()
    v = S[:, 0] * 1000
    e_all, keep_all = cs.refit_sample(v, S, threshold=0.0)
    e_sparse, keep = cs.refit_sample(v, S, threshold=0.02)
    assert keep == [0]
    assert len(keep_all) >= len(keep)
    assert e_sparse[0] == pytest.approx(1000, rel=0.02)


def test_table_round_trip_and_errors():
    V, _, _, _ = synthetic_catalogues(n_samples=3, seed=2)
    df = cs.matrix_to_table(V, ["a", "b", "c"])
    M, names = cs.table_to_matrix(df)
    assert names == ["a", "b", "c"] and np.array_equal(M, V)
    shuffled = df.sample(frac=1, random_state=0)
    M2, _ = cs.table_to_matrix(shuffled)
    assert np.array_equal(M2, V), "row order must not matter"
    with pytest.raises(ValueError):
        cs.table_to_matrix(df.iloc[:50])          # not 96 rows
    with pytest.raises(ValueError):
        cs.table_to_matrix(df.iloc[:0])           # empty
    with pytest.raises(ValueError):
        cs.table_to_matrix(df[["MutationType"]])  # no numeric columns


def test_tools_report_accuracy_on_demo_data():
    res = registry.get("sbs96_catalog").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["SNVs counted"] == 300 and m["Skipped"] == 0
    assert m["Matches drawn counts"] == 1.0
    assert m["Cosine to expected"] > 0.9
    assert any(b["type"] == "plot" for b in res.to_dict()["blocks"])

    res = registry.get("signatures_extract").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["Signatures (k)"] == 4
    assert m["Mean cosine to truth"] > 0.95 and m["Exposure correlation"] > 0.9

    res = registry.get("signatures_refit").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["Exposure error"] < 0.05 and m["False-positive assignments"] == 0
    assert m["Mean reconstruction cosine"] > 0.95


def test_tool_input_errors():
    t = registry.get("signatures_extract")
    with pytest.raises(ValueError):
        t.execute({"table": cs.matrix_to_table(np.zeros((96, 2)), ["a", "b"])})  # all zero
    with pytest.raises(ValueError):
        t.resolve({"k_max": 1})          # below the parameter minimum
    r = registry.get("signatures_refit")
    with pytest.raises(ValueError):
        r.execute({"tables": []})        # no files
    V, _, _, _ = synthetic_catalogues(n_samples=2, seed=1)
    with pytest.raises(ValueError):
        r.execute({"tables": [("catalogue.csv", cs.matrix_to_table(V, ["a", "b"]))]})  # signature matrix missing
    with pytest.raises(ValueError):
        registry.get("sbs96_catalog").execute({"fasta": {"c1": "ACGT"}})               # VCF missing
