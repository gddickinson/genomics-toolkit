"""Germline variants: likelihood maths, normalisation, caller accuracy vs truth, filters and annotation."""
import numpy as np
import pytest

from genokit import registry
from genokit.core_annotate import annotate
from genokit.core_variants import normalize, posterior, site_log_likelihoods
from genokit.formats_aln import Variant, Vcf
from genokit.formats_seq import Transcript
from genokit.tools.vcf_tools import fisher_strand


def test_genotype_posteriors_follow_the_data():
    q = np.full(20, 30)
    het = posterior(site_log_likelihoods(np.r_[np.zeros(10), np.ones(10)], q, 0, 1), 0.001)
    hom = posterior(site_log_likelihoods(np.ones(20), q, 0, 1), 0.001)
    ref = posterior(site_log_likelihoods(np.r_[np.zeros(19), np.ones(1)], q, 0, 1), 0.001)
    assert het.argmax() == 1 and hom.argmax() == 2 and ref.argmax() == 0


def test_indel_left_normalisation():
    s = "GGGCACACAGTTTT"
    assert normalize(s, 7, "ACA", "A") == (3, "GCA", "G")
    assert normalize(s, 13, "T", "TT") == (10, "G", "GT")
    assert normalize(s, 5, "A", "T") == (5, "A", "T")


def test_caller_demo_precision_recall():
    m = {x["label"]: x["value"] for x in registry.get("germline_caller").execute().metrics}
    assert m["Recall"] > 0.93 and m["Precision"] > 0.9 and m["Genotype concordance"] > 0.95
    assert m["Indel recall"] >= 0.7


def test_caller_perfect_on_true_alignments():
    from genokit.core_germline import call_germline
    from genokit.core_pileup import build_pileup
    from genokit.core_variants import compare
    from genokit.synth_genome import demo_genome
    from genokit.synth_reads import simulate
    g = demo_genome()
    _, sam, _ = simulate(g, coverage=20, seed=9)
    c = compare(call_germline(build_pileup(sam, g.ref), g.ref), g.variants, g.ref)
    assert c["all"]["recall"] > 0.97 and c["all"]["precision"] > 0.97


def test_caller_rejects_mismatched_reference():
    from genokit.formats_aln import Sam, SamRecord
    sam = Sam({"chrX": 50}, [SamRecord("r", 0, "chrX", 0, 60, "4M", "ACGT", "IIII")])
    with pytest.raises(ValueError, match="missing from the reference"):
        registry.get("germline_caller").execute({"fasta": {"chr1": "ACGT"}, "sam": [sam]})


def test_fisher_strand():
    assert fisher_strand("10,10,10,10") < 1
    assert fisher_strand("15,15,0,20") > 30


def test_filter_demo_improves_precision_and_titv():
    m = {x["label"]: x["value"] for x in registry.get("vcf_filter").execute().metrics}
    assert m["Precision after"] > m["Precision before"] + 0.15 and m["Recall after"] > 0.95
    assert m["Ti/Tv after"] > m["Ti/Tv before"]


def test_annotation_demo_matches_design():
    m = {x["label"]: x["value"] for x in registry.get("variant_annotate").execute().metrics}
    assert m["Accuracy vs design"] == 1.0


def test_annotation_minus_strand_codon():
    # minus-strand gene: CDS = revcomp of the genome segment
    genome = {"c": "AAA" + "TTACATCAT" + "AAA"}  # revcomp(TTACATCAT) = ATGATGTAA = Met Met Stop
    tx = Transcript("t", "G", "c", "-", [(3, 12)])
    v = Variant("c", 7, "C", "T")  # genome C at 0-based 6 = CDS index 5 (G>A): ATG ATG -> ATG ATA (Met>Ile)
    a = annotate(v, [tx], genome)[0]
    assert a.consequence == "missense" and a.hgvs_p == "p.Met2Ile"
    assert annotate(Variant("c", 1, "A", "G"), [tx], genome)[0].consequence == "intergenic"


def test_filter_empty_vcf():
    with pytest.raises(ValueError):
        registry.get("vcf_filter").execute(Vcf([]))
