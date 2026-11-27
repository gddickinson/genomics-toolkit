"""Cancer genomics tools: quantitative checks against the synthetic truth, plus edge cases."""
import numpy as np
import pandas as pd
import pytest

from genokit import registry, synth_cancer
from genokit.core_cbs import breakpoint_scores, max_arc_z, segment
from genokit.core_purity import ccf_point, cluster_ccf, fit_purity_ploidy, folded_baf, vaf_from_ccf
from genokit.formats_aln import read_vcf
from genokit.tools.copynumber import segment_bins
from genokit.tools.somatic import call_somatic, compute_tmb, pick_pair, purity_from_vaf


def _metrics(res):
    return {m["label"]: m["value"] for m in res.metrics}


@pytest.fixture(scope="module")
def somatic():
    return synth_cancer.somatic_demo()


def test_somatic_recall_precision(somatic):
    m = _metrics(registry.get("somatic_caller").execute(somatic))
    assert m["Precision"] >= 0.95
    assert m["Recall"] >= 0.75  # all clonal mutations; subclonal ones at 4-7 reads are partly missed
    assert m["Germline sites rejected"] >= 50
    assert abs(m["Purity from VAF peak"] - 0.7) < 0.1


def test_somatic_clonal_all_found(somatic):
    t, n = pick_pair(somatic)
    calls = {(c["chrom"], c["pos"]): c for c in call_somatic(somatic["fasta"], t, n) if c["filter"] == "PASS"}
    clonal = [v for v in somatic["truth"]["variants"] if v.info["CCF"] == 1.0]
    assert all((v.chrom, v.pos) in calls for v in clonal)


def test_pick_pair_by_name(somatic):
    t, n = somatic["sam"]
    b = {"sam": [n, t], "names": {"sam": ["x_normal.sam", "x_tumor.sam"]}}
    assert pick_pair(b) == (t, n)
    with pytest.raises(ValueError):
        pick_pair({"sam": [t]})
    with pytest.raises(ValueError):
        registry.get("somatic_caller").execute({"sam": [t, n]})  # no reference


def test_purity_from_vaf():
    rng = np.random.default_rng(0)
    assert abs(purity_from_vaf(rng.normal(0.3, 0.03, 200)) - 0.6) < 0.05
    assert np.isnan(purity_from_vaf([0.2]))


def test_tmb_matches_truth():
    d = synth_cancer.tmb_demo()
    tmb, counted, rows, has_csq = compute_tmb(d["vcf"], panel_mb=1.5)
    assert has_csq and tmb == pytest.approx(d["truth"]["tmb"], rel=0.05)
    assert all(v.id == "true" for v in counted)
    tmb_syn, *_ = compute_tmb(d["vcf"], panel_mb=1.5, include_synonymous=True)
    assert tmb_syn > tmb
    with pytest.raises(ValueError):
        compute_tmb(d["vcf"], panel_mb=0)


def test_tmb_without_annotation_counts_all():
    vcf = read_vcf("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr1\t10\t.\tA\tG\t50\tPASS\tDP=100;AF=0.3\nchr1\t20\t.\tC\tT\t50\tPASS\tDP=100;AF=0.01\n")
    tmb, counted, _, has_csq = compute_tmb(vcf, panel_mb=1.0)
    assert not has_csq and len(counted) == 1 and tmb == 1.0
    res = registry.get("tmb").execute(vcf)
    assert any("No consequence" in b.get("text", "") for b in res.to_dict()["blocks"])


def test_cbs_finds_single_step():
    rng = np.random.default_rng(1)
    x = np.r_[rng.normal(0, 0.1, 60), rng.normal(0.5, 0.1, 40)]
    segs = segment(x)
    assert len(segs) == 2 and abs(segs[0][1] - 60) <= 1
    z, i, j = max_arc_z(x, 0.1)
    assert z > 10
    assert segment(rng.normal(0, 0.1, 80)) == [(0, 80)]  # no change: one segment
    assert segment(np.array([])) == []


def test_cbs_demo_breakpoints():
    d = synth_cancer.bins_demo()
    seg, lr, fitted, cps, sigma = segment_bins(d["table"])
    chrom = d["table"].chrom.to_numpy()
    starts = {i for i in range(1, len(chrom)) if chrom[i] != chrom[i - 1]}
    tb = [b for b in d["truth"]["breaks"] if b not in starts]
    tp, fp, fn = breakpoint_scores(cps, tb)
    assert tp / (tp + fn) >= 0.8 and tp / max(tp + fp, 1) >= 0.8
    assert np.nanmean(np.abs(fitted - d["truth"]["true_log2"])) < 0.05
    assert list(seg.columns) == ["chrom", "start", "end", "n_bins", "log2r", "baf"]


def test_cnv_log2_column_and_errors():
    df = pd.DataFrame({"chrom": ["1"] * 30, "start": np.arange(30) * 10, "end": np.arange(1, 31) * 10,
                       "log2": np.r_[np.zeros(15), np.ones(15)] + np.random.default_rng(2).normal(0, 0.05, 30)})
    seg, *_ = segment_bins(df, centre="median")
    assert len(seg) == 2
    with pytest.raises(ValueError):
        segment_bins(pd.DataFrame({"chrom": ["1"], "start": [0], "end": [1]}))  # no depth or log2 column
    with pytest.raises(ValueError):
        registry.get("cnv_segment").execute(df, {"alpha": 5})


def test_purity_ploidy_recovers_truth():
    d = synth_cancer.segments_demo()
    t = d["table"]
    f = fit_purity_ploidy(t.log2r, t.baf, t.n_bins)
    assert abs(f["purity"] - d["truth"]["purity"]) <= 0.05
    assert abs(f["ploidy"] - d["truth"]["ploidy"]) <= 0.3
    assert np.mean(f["cn"] == d["truth"]["segments"].cn.values) >= 0.9


def test_purity_from_cbs_output():
    """Workflow check: segments found by cnv_segment feed purity_ploidy."""
    seg, *_ = segment_bins(synth_cancer.bins_demo()["table"])
    f = fit_purity_ploidy(seg.log2r, seg.baf, seg.n_bins)
    assert abs(f["purity"] - 0.65) <= 0.1 and abs(f["ploidy"] - 2.54) <= 0.3


def test_folded_baf():
    assert folded_baf(0.5, 0.05) > 0.5  # noise biases a balanced BAF upwards
    assert folded_baf(0.9, 0.05) == pytest.approx(0.9, abs=1e-3)
    assert folded_baf(0.7, 0) == pytest.approx(0.7)


def test_ccf_roundtrip_and_clustering():
    assert ccf_point(35, 100, 0.7, 2) == pytest.approx(1.0)
    assert vaf_from_ccf(1.0, 0.7, 2) == pytest.approx(0.35)
    d = synth_cancer.clonal_demo()
    t = d["table"]
    fit = cluster_ccf(t.t_alt, t.t_depth, t.cn, 0.7)
    from sklearn.metrics import adjusted_rand_score
    assert fit["K"] == 3
    assert np.max(np.abs(fit["phi"] - d["truth"]["ccf"])) < 0.08
    assert adjusted_rand_score(d["truth"]["labels"], fit["labels"]) > 0.8


def test_clonal_errors():
    bad = pd.DataFrame({"m": ["a", "b", "c"], "alt": [5, 50, 3], "depth": [10, 20, 30]})
    with pytest.raises(ValueError):
        registry.get("clonal_ccf").execute(bad)
    with pytest.raises(ValueError):
        registry.get("clonal_ccf").execute(pd.DataFrame({"m": ["a"], "depth": [10]}))
