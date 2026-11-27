"""Reads & QC: Phred maths, adapter / quality trimming and the k-mer spectrum model, checked against known answers."""
import numpy as np
import pytest

from genokit import core_qc, registry
from genokit.core_seq import canonical, kmer_codes, kmer_to_str, encode, phred_to_prob, prob_to_phred, revcomp
from genokit.formats_seq import Reads
from genokit.tools.kmers import fit_spectrum, kmer_histogram, two_peak


def test_phred_and_revcomp():
    assert phred_to_prob(20) == pytest.approx(0.01) and prob_to_phred(0.001) == pytest.approx(30)
    assert revcomp("AACGTN") == "NACGTT"


def test_canonical_kmers_match_both_strands():
    s = "ACGTTGCAAGGCTTAC"
    k = 5
    f, _ = kmer_codes(encode(s), k)
    r, _ = kmer_codes(encode(revcomp(s)), k)
    assert sorted(canonical(f, k)) == sorted(canonical(r, k))
    assert kmer_to_str(f[0], k) == s[:k]


def test_quality_trim_rule():
    # cutoff 20: qualities 30 x 6 then 10 x 4 -> cut after 6 bases
    q = np.array([[30] * 6 + [10] * 4], np.int16)
    assert core_qc.quality_trim_points(q, np.array([10]), 20)[0] == 6
    # an isolated good base inside a bad tail does not stop trimming
    q2 = np.array([[30] * 6 + [10, 25, 10, 10]], np.int16)
    assert core_qc.quality_trim_points(q2, np.array([10]), 20)[0] == 6


def test_adapter_found_exactly_and_partial():
    ad = "AGATCGGAAGAGC"
    r = Reads()
    r.append("full", "ACGTACGTACGTAC" + ad + "TTT", "I" * 30)
    r.append("partial", "CCCCGGGGTTTTAAAACCCCGGGGTTAGA", "I" * 29)
    r.append("clean", "ACGTACGTACGTACGTACGTACGTACGT", "I" * 28)
    B, _, _ = core_qc.to_matrix(r)
    pos = core_qc.adapter_positions(B, ad, min_overlap=3)
    assert list(pos) == [14, 26, -1]


def test_trim_demo_recovers_adapter_positions():
    res = registry.get("fastq_trim").execute()
    m = {x["label"]: x["value"] for x in res.metrics}
    assert m["Adapter recall (truth)"] >= 0.99 and m["Exact cut (truth)"] >= 0.98
    assert m["Clean reads cut"] < 5  # random 3' matches of the adapter start


def test_qc_demo_detects_adapters():
    m = {x["label"]: x["value"] for x in registry.get("fastq_qc").execute().metrics}
    assert m["Adapter recall (truth)"] >= 0.98 and 30 < m["Mean quality"] < 36


def test_kmer_model_on_synthetic_histogram():
    c = np.arange(200)
    h = np.round(two_peak(c, 20000, 80000, 25.0, 30, 500)).astype(int)
    h[1] += 60000
    h[2] += 8000
    fit = fit_spectrum(h, 21)
    assert fit["lambda"] == pytest.approx(25, rel=0.03)
    assert fit["genome_size"] == pytest.approx(20000 / 2 + 80000 + 1000, rel=0.03)


def test_kmer_demo_genome_size_and_heterozygosity():
    m = {x["label"]: x["value"] for x in registry.get("kmer_spectrum").execute().metrics}
    assert abs(m["Genome size error (truth)"]) < 5
    assert m["Heterozygosity"] == pytest.approx(m["True heterozygosity"], rel=0.25)
    assert m["Base coverage (diploid)"] == pytest.approx(50, rel=0.1)


def test_reads_edge_cases():
    with pytest.raises(ValueError):
        registry.get("fastq_qc").execute(Reads())
    short = Reads()
    short.append("a", "ACGT", "IIII")
    with pytest.raises(ValueError):
        kmer_histogram(short, 21)
    with pytest.raises(ValueError):
        registry.get("fastq_trim").execute(short, {"adapter": "NOTDNA!"})
