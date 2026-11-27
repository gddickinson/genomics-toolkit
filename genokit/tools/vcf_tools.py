"""Germline variants: hard-filtering a VCF with summary statistics, and consequence annotation against a gene model."""
from __future__ import annotations

from collections import Counter
from functools import cache

import numpy as np
from scipy.stats import fisher_exact

from ..core_annotate import IMPACT, annotate
from ..core_util import need, split_truth
from ..core_variants import ti_tv
from ..formats_aln import Vcf, write_vcf
from ..registry import Param, Tool, register
from ..results import Result

AREA = "Germline variants"


def fisher_strand(sb: str) -> float:
    """GATK-style FS: Phred-scaled two-sided Fisher exact p-value that REF and ALT reads have the same strand ratio.
    `sb` = 'ref_fwd,ref_rev,alt_fwd,alt_rev'."""
    a, b, c, d = (int(x) for x in str(sb).split(","))
    p = fisher_exact([[a, b], [c, d]])[1]
    return float(min(999.0, -10 * np.log10(max(p, 1e-100))))


def apply_filters(vcf: Vcf, min_qual: float, min_dp: int, max_dp_factor: float, max_fs: float,
                  min_qd: float) -> list[list[str]]:
    """FILTER reasons per variant (empty list = PASS). DP from INFO DP or FORMAT DP; QD = QUAL / DP."""
    dps = np.array([float(v.info.get("DP", v.fmt.get("DP", np.nan)) or np.nan) for v in vcf.variants])
    med = np.nanmedian(dps) if np.isfinite(dps).any() else np.nan
    out = []
    for v, dp in zip(vcf.variants, dps):
        why = []
        if v.qual is not None and v.qual < min_qual:
            why.append("LowQual")
        if np.isfinite(dp):
            if dp < min_dp:
                why.append("LowDP")
            if np.isfinite(med) and dp > max_dp_factor * med:
                why.append("HighDP")
            if v.qual is not None and dp > 0 and v.qual / dp < min_qd:
                why.append("LowQD")
        if "SB" in v.info and v.is_snv and fisher_strand(v.info["SB"]) > max_fs:
            why.append("StrandBias")
        out.append(why)
    return out


@cache
def _filter_demo_cached():
    from ..synth_variants import filter_demo_vcf
    vs, lab = filter_demo_vcf()
    return vs, lab


def _filter_demo():
    vs, lab = _filter_demo_cached()
    return {"vcf": Vcf([v for v in vs]), "truth": lab}


def _filter_run(data, min_qual, min_dp, max_dp_factor, max_fs, min_qd):
    vcf, truth = split_truth(data, "vcf")
    if not vcf.variants:
        raise ValueError("the VCF has no variant records")
    reasons = apply_filters(vcf, min_qual, min_dp, max_dp_factor, max_fs, min_qd)
    passed = np.array([not r for r in reasons])
    vs = vcf.variants
    kept = [v for v, p in zip(vs, passed) if p]
    res = Result(title="VCF hard filtering and summary")
    res.metric("Variants in", len(vs), help="Records in the input VCF (multi-allelic sites split per ALT).")
    res.metric("Pass", int(passed.sum()), help="Records passing every filter.")
    res.metric("Ti/Tv before", ti_tv(vs), help="Transition / transversion ratio of all SNVs. Expect ~2.0-2.1 for "
                                               "human whole-genome germline SNVs, ~3 in exomes; errors are ~0.5.")
    res.metric("Ti/Tv after", ti_tv(kept), help="Ti/Tv of passing SNVs; rising towards the expected value means the "
                                                "filters removed mostly artefacts.")
    if truth is not None:
        t = np.asarray(truth, bool)
        res.metric("Precision before", float(t.mean()), help="Synthetic truth: fraction of input records that are "
                                                             "real variants.")
        res.metric("Precision after", float(t[passed].mean()) if passed.any() else float("nan"),
                   help="Synthetic truth: fraction of passing records that are real.")
        res.metric("Recall after", float(passed[t].mean()), help="Synthetic truth: fraction of real variants that "
                                                                 "survive filtering.")
    names = ["LowQual", "LowDP", "HighDP", "LowQD", "StrandBias"]
    rows = []
    for n in names:
        hit = np.array([n in r for r in reasons])
        row = [n, int(hit.sum())]
        if truth is not None:
            row += [int((hit & np.asarray(truth)).sum()), int((hit & ~np.asarray(truth, bool)).sum())]
        rows.append(row)
    res.table("Records failing each filter", ["filter", "records"] + (["real", "artefact"] if truth is not None
                                                                         else []), rows,
              caption="A record can fail several filters. Good filters remove many artefacts and few real variants.")
    q = np.array([v.qual or 0 for v in vs])
    dp = np.array([float(v.info.get("DP", v.fmt.get("DP", 0)) or 0) for v in vs])
    if truth is not None:
        t = np.asarray(truth, bool)
        series = [{"name": "real", "x": dp[t], "y": q[t], "kind": "scatter"},
                  {"name": "artefact", "x": dp[~t], "y": q[~t], "kind": "scatter"}]
    else:
        series = [{"name": "pass", "x": dp[passed], "y": q[passed], "kind": "scatter"},
                  {"name": "filtered", "x": dp[~passed], "y": q[~passed], "kind": "scatter"}]
    series.append({"name": "QUAL threshold", "x": [0, float(dp.max())], "y": [min_qual, min_qual], "kind": "line",
                   "dash": True, "width": 1})
    res.plot("Depth vs QUAL", series, "depth (DP)", "QUAL", "Artefacts sit at low QUAL, at very high depth "
             "(collapsed repeats), or have normal QUAL but all ALT reads on one strand.")
    fs = np.array([fisher_strand(v.info["SB"]) if "SB" in v.info and v.is_snv else 0 for v in vs])
    hist_series = []
    for name, sel in ([("real", np.asarray(truth, bool)), ("artefact", ~np.asarray(truth, bool))]
                      if truth is not None else [("all", np.ones(len(vs), bool))]):
        h, e = np.histogram(np.minimum(fs[sel], 200), bins=np.arange(0, 210, 10))
        hist_series.append({"name": name, "x": e[:-1] + 5, "y": h, "kind": "bar"})
    res.plot("Strand bias (FS) distribution", hist_series, "FS (Phred-scaled Fisher p)", "records",
             f"Records with FS > {max_fs:g} are flagged: their ALT reads come mostly from one strand, a typical "
             "artefact of PCR or oxidative damage.")
    kinds = Counter(("SNV" if v.is_snv else "insertion" if len(v.alt) > len(v.ref) else "deletion") for v in kept)
    gts = Counter(v.fmt.get("GT", ".") for v in kept)
    res.table("Passing variants by type and genotype", ["class", "count"],
              [[k, n] for k, n in kinds.items()] + [[f"GT {k}", n] for k, n in gts.items()])
    for v, r in zip(vs, reasons):
        v.filter = ";".join(r) if r else "PASS"
    res.attach("filtered.vcf", write_vcf(vs, sample="SAMPLE"))
    res.note("Hard filters are simple thresholds (GATK's recommended germline SNV set uses QD < 2, FS > 60, "
             "QUAL < 30 among others). Machine-learned filters (VQSR, DeepVariant) do better, but thresholds are "
             "transparent and often enough for small studies.")
    return res


register(Tool(
    id="vcf_filter", title="VCF filtering, Ti/Tv and summary", area=AREA, level="routine",
    summary="Hard-filter a VCF on QUAL, depth, quality-by-depth and Fisher strand bias; report Ti/Tv, types and "
            "genotypes before and after.",
    help="""**What it does.** Applies hard filters to each variant record and labels it PASS or with the reasons it
failed (LowQual, LowDP, HighDP, LowQD, StrandBias), then summarises the call set: Ti/Tv, variant types, genotypes.

**When to use it.** After variant calling, before annotation or interpretation. Also as QC: a germline call set
with Ti/Tv far below 2 contains many errors.

**How it works.** QUAL is the caller's confidence. DP (read depth) below a minimum gives weak evidence; far above the
median often means reads from several copies of a repeat collapsed onto one place. QD = QUAL / DP normalises
confidence by depth. Strand bias: real variants are seen on reads from both strands in the same proportion as the
reference allele; the Fisher exact test on the 2 x 2 table (ref fwd, ref rev, alt fwd, alt rev from INFO SB) gives a
p-value, reported Phred-scaled as FS (GATK). Ti/Tv: transitions (purine <-> purine, pyrimidine <-> pyrimidine) are
about twice as common as transversions in real germline variation; random errors give about 0.5.

**Pitfalls.** Thresholds depend on depth and technology; re-tune for exomes, panels or low-coverage data. Strand
bias needs per-strand counts (INFO SB); without them only QUAL / depth filters apply. Somatic and RNA-seq calls need
different filters.

**On the demo data.** 420 records: 300 real (Ti/Tv about 2.1) and 120 artefacts of four kinds (strand-biased,
low quality, excess depth, and plausible-looking ones no filter can catch). Precision and recall are measured
against the labels.""",
    input_kind="vcf", run=_filter_run, demo=_filter_demo,
    input_help="A VCF (.vcf / .vcf.gz). Uses QUAL, INFO DP (or FORMAT DP), and INFO SB=ref_fwd,ref_rev,alt_fwd,alt_rev "
               "for strand bias when present (germline_caller writes these).",
    params=[
        Param("min_qual", "Minimum QUAL", "float", 30, "Flag records with QUAL below this as LowQual.", 0, 1000, 1),
        Param("min_dp", "Minimum depth", "int", 10, "Flag records with fewer reads as LowDP.", 0, 1000, 1,
              unit="reads"),
        Param("max_dp_factor", "Maximum depth (x median)", "float", 2.5, "Flag records deeper than this multiple of "
              "the median depth as HighDP (collapsed repeats, CNV gains).", 1, 20, 0.1),
        Param("max_fs", "Maximum strand bias (FS)", "float", 30, "Flag SNVs whose Fisher strand-bias score exceeds "
              "this. GATK's lenient published value is 60; at ~30x depth a fully one-sided ALT gives FS ~30-45, so 30 "
              "is used here (lower is stricter).", 0, 999, 1),
        Param("min_qd", "Minimum QD", "float", 2, "Flag records with QUAL / depth below this as LowQD.", 0, 50, 0.5),
    ],
    references=["DePristo MA et al. (2011) A framework for variation discovery and genotyping using next-generation "
                "DNA sequencing data. Nat Genet 43:491-498.",
                "Danecek P et al. (2011) The variant call format and VCFtools. Bioinformatics 27:2156-2158.",
                "Wang J et al. (2015) Genome measures used for quality control are dependent on gene function and "
                "ancestry. Bioinformatics 31:318-323."],
    tags=["VCF", "hard filter", "Ti/Tv", "strand bias", "QD"],
))


# ---- annotation --------------------------------------------------------------------------------------------------
@cache
def _annot_demo_cached():
    from ..synth_genome import demo_genome
    from ..synth_variants import design_coding_variants
    g = demo_genome()
    vs, cls = design_coding_variants(g)
    return g, vs, cls


def _annot_demo():
    g, vs, cls = _annot_demo_cached()
    return {"fasta": g.ref, "gff": g.transcripts, "vcf": Vcf(list(vs)), "truth": cls}


def _annot_run(data, impact_min):
    bundle, truth = split_truth(data)
    ref = need(bundle, "fasta", "a reference FASTA (.fa)")
    txs = need(bundle, "gff", "a GFF3 gene model with CDS features (.gff3)")
    vcf = need(bundle, "vcf", "a VCF of variants (.vcf)")
    order = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
    rows, cons, anns = [], [], []
    for v in vcf.variants:
        if v.chrom not in ref:
            raise ValueError(f"contig {v.chrom!r} from the VCF is not in the reference")
        a = annotate(v, txs, ref)[0]
        anns.append(a)
        cons.append(a.consequence)
        v.info["CSQ"] = f"{a.consequence}|{a.impact}|{a.gene}|{a.hgvs_c}|{a.hgvs_p}"
        if order.index(a.impact) <= order.index(impact_min):
            rows.append([v.chrom, v.pos, v.ref, v.alt, a.gene, a.consequence, a.impact, a.hgvs_c, a.hgvs_p]
                        + ([truth[len(anns) - 1]] if truth is not None else []))
    res = Result(title="Variant consequences")
    cnt = Counter(cons)
    res.metric("Variants", len(vcf.variants), help="Records annotated (first ALT allele per record).")
    res.metric("Protein-altering", sum(IMPACT[c] in ("HIGH", "MODERATE") for c in cons),
               help="Missense, nonsense, frameshift, in-frame indels, start/stop changes and splice-region variants.")
    res.metric("Loss-of-function", sum(IMPACT[c] == "HIGH" for c in cons),
               help="Stop-gained, frameshift, start-lost and stop-lost: likely to destroy the protein.")
    if truth is not None:
        res.metric("Accuracy vs design", float(np.mean([a == b for a, b in zip(cons, truth)])),
                   help="Synthetic truth: fraction of variants whose consequence matches the class they were designed "
                        "to have (designed in CDS space with the codon table, independently of the annotator).")
    classes = list(IMPACT)
    res.plot("Consequence counts", [{"name": imp, "x": [i for i, c in enumerate(classes) if IMPACT[c] == imp],
                                     "y": [cnt.get(c, 0) for c in classes if IMPACT[c] == imp], "kind": "bar"}
                                    for imp in order], "consequence class (see table)", "variants",
             "Bars grouped by impact: " + ", ".join(f"{i}={c}" for i, c in enumerate(classes)))
    res.table("Annotated variants", ["CHROM", "POS", "REF", "ALT", "gene", "consequence", "impact", "HGVS c.",
                                     "HGVS p."] + (["designed as"] if truth is not None else []), rows,
              caption="HGVS-style names on the coding sequence (c.) and protein (p.); Ter = stop codon, fs = "
                      "frameshift, = synonymous. Indels are not shifted 3' as full HGVS requires.")
    res.attach("annotated.vcf", write_vcf(vcf.variants, {c: len(s) for c, s in ref.items()}, meta=[
        '##INFO=<ID=CSQ,Number=1,Type=String,Description="consequence|impact|gene|HGVS.c|HGVS.p">']))
    res.note("Consequences are computed by translating the reference and the mutated coding sequence of each "
             "transcript and comparing the proteins. Only the first overlapping transcript is reported; tools like "
             "VEP report every transcript and add population frequencies and pathogenicity predictions.")
    return res


register(Tool(
    id="variant_annotate", title="Variant consequence annotation", area=AREA, level="routine",
    summary="Predict each variant's effect on protein-coding genes (synonymous, missense, nonsense, frameshift, "
            "splice region ...) from a GFF gene model.",
    help="""**What it does.** For each variant in a VCF, finds the gene it falls in and predicts the consequence for
the protein: synonymous, missense, stop gained (nonsense), stop lost, start lost, frameshift, in-frame insertion or
deletion, splice region, intron or intergenic, with an impact level and HGVS-style names (c.123C>T, p.Arg41Ter).

**When to use it.** After filtering, to prioritise variants: in rare disease and cancer, HIGH and MODERATE impact
variants in relevant genes are reviewed first. Also needed to compute TMB (nonsynonymous mutations per Mb).

**How it works.** The gene model (GFF3) lists each transcript's coding segments (CDS). For a variant inside a CDS,
the coding sequence is rebuilt with the ALT allele (reverse-complemented for minus-strand genes), both versions are
translated with the standard genetic code and compared. An indel whose length is not a multiple of 3 shifts the
reading frame (frameshift). Variants within 3 bp of an exon boundary on the intron side are splice_region.

**Pitfalls.** Only CDS features are used (no UTRs, non-coding RNAs, or regulatory regions). Multi-transcript genes
can have different consequences per transcript; here the first is reported. The consequence says nothing about
pathogenicity on its own.

**On the demo data.** 44 variants designed on the 7 synthetic genes to be of known classes (two of each coding
class per gene, intronic and intergenic controls); the annotator's answer is compared to the design.""",
    input_kind="bundle", run=_annot_run, demo=_annot_demo,
    input_help="Three files (or a .zip): reference FASTA (.fa), GFF3 gene model with CDS lines whose Parent is the "
               "transcript (.gff3), and the VCF to annotate (.vcf).",
    params=[
        Param("impact_min", "Show impact at least", "choice", "MODIFIER", "Table shows only variants with this impact "
              "or higher (all variants are annotated in the output VCF).",
              choices=["HIGH", "MODERATE", "LOW", "MODIFIER"]),
    ],
    references=["McLaren W et al. (2016) The Ensembl Variant Effect Predictor. Genome Biol 17:122.",
                "Cingolani P et al. (2012) A program for annotating and predicting the effects of single nucleotide "
                "polymorphisms, SnpEff. Fly 6:80-92.",
                "den Dunnen JT et al. (2016) HGVS recommendations for the description of sequence variants: 2016 "
                "update. Hum Mutat 37:564-569."],
    tags=["annotation", "VEP", "SnpEff", "HGVS", "missense", "nonsense"],
))
