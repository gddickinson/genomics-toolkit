"""Alignment & coverage: Gotoh aligner vs a brute-force reference, mapper accuracy, coverage / duplicate stats."""
import numpy as np
import pytest

from genokit import registry
from genokit.core_align import align
from genokit.core_mapper import map_reads, placement_accuracy
from genokit.formats_aln import Sam, SamRecord
from genokit.synth_genome import demo_genome
from genokit.synth_reads import simulate
from genokit.tools.coverage import depth_arrays, mark_duplicates


def naive(a, b, mode, ma=2, mi=-3, go=5, ge=2):
    """Plain triple-loop Gotoh, for checking the vectorised version."""
    n, m, NEG = len(a), len(b), -10 ** 9
    H = [[0] * (m + 1) for _ in range(n + 1)]
    E = [[NEG] * (m + 1) for _ in range(n + 1)]
    F = [[NEG] * (m + 1) for _ in range(n + 1)]
    g = lambda L: -(go + (L - 1) * ge)  # noqa: E731
    for j in range(1, m + 1):
        H[0][j] = g(j) if mode == "global" else 0
        F[0][j] = H[0][j] if mode == "global" else NEG
    for i in range(1, n + 1):
        H[i][0] = 0 if mode == "local" else g(i)
        E[i][0] = H[i][0] if mode != "local" else NEG
        for j in range(1, m + 1):
            E[i][j] = max(H[i - 1][j] - go, E[i - 1][j] - ge)
            F[i][j] = max(H[i][j - 1] - go, F[i][j - 1] - ge)
            v = max(H[i - 1][j - 1] + (ma if a[i - 1] == b[j - 1] else mi), E[i][j], F[i][j])
            H[i][j] = max(v, 0) if mode == "local" else v
    return H[n][m] if mode == "global" else max(H[n]) if mode == "fit" else max(max(r) for r in H)


@pytest.mark.parametrize("mode", ["global", "local", "fit"])
def test_gotoh_matches_bruteforce(mode):
    rng = np.random.default_rng(1)
    for _ in range(60):
        a = "".join(rng.choice(list("ACGT"), rng.integers(1, 20)))
        b = "".join(rng.choice(list("ACGT"), rng.integers(1, 20)))
        x = align(a, b, mode)
        assert x.score == naive(a, b, mode)
        assert x.a_aln.replace("-", "") == a[x.a_start:x.a_end]
        assert x.b_aln.replace("-", "") == b[x.b_start:x.b_end]


def test_affine_gap_kept_in_one_block():
    a = "ACGTACGTTTGACCAGTACGATCAG"
    b = a[:10] + a[14:]
    x = align(a, b, "global", gap_open=6, gap_extend=1)
    assert "4I" in x.cigar and x.cigar.count("I") == 1
    with pytest.raises(ValueError):
        align("AC", "AC", "global", gap_open=1, gap_extend=3)


def test_mapper_places_reads_correctly():
    g = demo_genome()
    reads, _, _ = simulate(g, coverage=6, seed=77)
    sam, st = map_reads(g.ref, reads)
    assert placement_accuracy(sam) > 0.98
    assert st["unmapped"] / len(reads) < 0.01


def test_mapper_demo_metrics():
    m = {x["label"]: x["value"] for x in registry.get("read_mapper").execute().metrics}
    assert m["Correctly placed (truth)"] > 99 and m["Mapped"] > 99


def test_duplicates_and_depth():
    recs = [SamRecord("a", 0, "c", 10, 60, "10M", "A" * 10, "I" * 10),
            SamRecord("b", 0, "c", 10, 60, "10M", "A" * 10, "5" * 10),  # duplicate of a, lower quality
            SamRecord("c", 16, "c", 12, 60, "8M", "A" * 8, "I" * 8),  # reverse: 5' end at 20
            SamRecord("d", 16, "c", 14, 60, "2S6M", "A" * 8, "I" * 8)]  # 5' end also 20 -> duplicate
    sam = Sam({"c": 30}, recs)
    assert list(mark_duplicates(sam)) == [False, True, False, True]
    d = depth_arrays(sam)["c"]
    assert d[10] == 2 and d[15] == 4 and d[25] == 0


def test_coverage_demo_depth_and_duplicates():
    m = {x["label"]: x["value"] for x in registry.get("coverage_stats").execute().metrics}
    assert m["Mean depth"] == pytest.approx(25 * 0.85 * 0.95, rel=0.1)  # 15 % duplicates removed
    assert m["True duplicate rate"] <= m["Duplicate rate"] < m["True duplicate rate"] + 8


def test_pairwise_needs_two_sequences():
    with pytest.raises(ValueError):
        registry.get("pairwise_align").execute({"only": "ACGT"})
