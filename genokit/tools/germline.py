"""Germline variants: a genotype-likelihood explorer (teaching) and a pileup-based Bayesian SNV / indel caller."""
from __future__ import annotations

from functools import cache

import numpy as np

from ..core_germline import call_germline
from ..core_pileup import build_pileup
from ..core_util import need, pr_metrics, split_truth
from ..core_variants import compare, norm_key, phred, pl_values, posterior, site_log_likelihoods, ti_tv
from ..formats_aln import write_vcf
from ..registry import Param, Tool, register
from ..results import Result

AREA = "Germline variants"


# ---- genotype likelihood explorer --------------------------------------------------------------------------------
def _gl_demo():
    return {}


def _gl_run(data, depth, alt_reads, base_quality, theta):
    if alt_reads > depth:
        raise ValueError("ALT reads cannot exceed the depth")
    bases = np.array([0] * (depth - alt_reads) + [1] * alt_reads)
    quals = np.full(depth, base_quality)
    ll = site_log_likelihoods(bases, quals, 0, 1)
    post = posterior(ll, theta)
    g = int(np.argmax(post))
    names = ["0/0 (hom ref)", "0/1 (het)", "1/1 (hom alt)"]
    res = Result(title=f"{alt_reads} ALT of {depth} reads at Q{base_quality}")
    res.metric("Called genotype", names[g], help="Genotype with the highest posterior probability.")
    res.metric("QUAL", float(phred(post[0])), help="Phred-scaled probability that the site is NOT variant "
                                                   "(posterior of 0/0): QUAL 30 = 1 in 1000 chance of no variant.")
    res.metric("GQ", float(min(99, phred(1 - post[g]))), help="Genotype quality: Phred probability that the called "
                                                             "genotype is wrong (capped at 99, as in VCF).")
    res.metric("VAF", alt_reads / depth if depth else 0.0, help="Variant allele fraction = ALT reads / depth; "
                                                                "about 0.5 for a heterozygote, 1 for hom-alt.")
    pl = pl_values(ll)
    res.table("Genotype likelihoods", ["genotype", "log10 P(data | G)", "PL", "prior", "posterior"],
              [[names[i], round(ll[i] / np.log(10), 3), int(pl[i]),
                [1 - 1.5 * theta, theta, theta / 2][i], float(f"{post[i]:.4g}")] for i in range(3)],
              caption="PL = -10 log10 likelihood, shifted so the best genotype is 0 (as in the VCF PL field).")
    ks = np.arange(depth + 1)
    curves = np.array([posterior(site_log_likelihoods(np.r_[np.zeros(depth - k), np.ones(k)], quals, 0, 1), theta)
                       for k in ks])
    res.plot(f"Posterior genotype probability at depth {depth}", [
        {"name": names[i], "x": ks, "y": curves[:, i], "kind": "line"} for i in range(3)] + [
        {"name": "this site", "x": [alt_reads, alt_reads], "y": [0, 1], "kind": "line", "dash": True, "width": 1}],
        "ALT reads", "posterior probability",
        "Where the curves cross are the calling boundaries; with more depth the het window narrows around 50 %.")
    dd = np.arange(2, 61)
    het_q = [float(phred(posterior(site_log_likelihoods(np.r_[np.zeros(d - d // 2), np.ones(d // 2)],
                                                         np.full(d, base_quality), 0, 1), theta)[0])) for d in dd]
    res.plot("QUAL of a balanced heterozygote vs depth", [{"x": dd, "y": het_q, "kind": "line"}], "depth (reads)",
             "QUAL", "Confidence grows roughly linearly with depth; a 4-read het is already fairly certain at Q30, "
                     "but a 1-of-2 site is not.")
    res.note("**Model.** Each read base comes from one of the two chromosomes: P(b | {x, y}) = (P(b | x) + P(b | y)) / "
             "2, with P(b | x) = 1 - e if b = x, else e / 3, and e = 10^(-Q/10). Likelihoods are multiplied over "
             "reads, then combined with priors from heterozygosity theta by Bayes' rule.")
    return res


register(Tool(
    id="genotype_likelihood", title="Genotype likelihood explorer", area=AREA, level="routine",
    summary="See how depth, ALT read count and base quality turn into genotype likelihoods, PL, QUAL and GQ.",
    help="""**What it does.** Computes, for one site, the probability of the observed reads under each diploid
genotype (0/0, 0/1, 1/1), the posterior probabilities, and the VCF fields QUAL, GQ and PL.

**When to use it.** To understand variant caller output: why a 3-of-6 site is a confident het, why 2-of-40 is not a
variant, or how base quality changes the call.

**How it works.** The error probability of a base with Phred quality Q is e = 10^(-Q/10). Under genotype {x, y}, a
read samples either chromosome with probability 1/2, so P(b | G) = (P(b | x) + P(b | y)) / 2 with P(b | x) = 1 - e if
the base matches x and e / 3 otherwise. The likelihood multiplies over reads. Priors come from the population
heterozygosity theta (about 0.001 in humans): P(0/1) = theta, P(1/1) = theta / 2. Posterior = likelihood x prior,
normalised. QUAL = -10 log10 P(0/0 | data); GQ = -10 log10 (1 - P(called genotype | data)).

**Pitfalls.** Assumes independent errors; real errors correlate (PCR duplicates, mapping errors, strand artefacts),
which is why callers add filters. Somatic variants at low VAF break the diploid 0 / 0.5 / 1 model (see the somatic
caller).

**On the demo data.** No file: 6 ALT reads out of 20 at Q30. Change the numbers and press Run.""",
    input_kind="none", run=_gl_run, demo=_gl_demo,
    params=[
        Param("depth", "Depth", "int", 20, "Number of reads covering the site.", 1, 200, 1, unit="reads"),
        Param("alt_reads", "ALT reads", "int", 6, "Reads showing the alternative base.", 0, 200, 1, unit="reads"),
        Param("base_quality", "Base quality", "int", 30, "Phred quality of every base (Q30 = 0.1 % error).", 2, 45,
              1, unit="Phred"),
        Param("theta", "Heterozygosity prior", "float", 0.001, "Expected heterozygous sites per base in the "
              "population; sets the prior against calling a variant.", 1e-5, 0.1, 0.0001),
    ],
    references=["Li H. (2011) A statistical framework for SNP calling, mutation discovery, association mapping and "
                "population genetical parameter estimation from sequencing data. Bioinformatics 27:2987-2993.",
                "Nielsen R, Paul JS, Albrechtsen A, Song YS. (2011) Genotype and SNP calling from next-generation "
                "sequencing data. Nat Rev Genet 12:443-451.",
                "Danecek P et al. (2011) The variant call format and VCFtools. Bioinformatics 27:2156-2158."],
    tags=["genotype likelihood", "PL", "GQ", "QUAL", "Bayes"],
))


# ---- germline caller ---------------------------------------------------------------------------------------------
@cache
def _call_demo_cached():
    from ..core_mapper import map_reads
    from ..synth_genome import demo_genome
    from ..synth_reads import simulate
    g = demo_genome()
    reads, _, _ = simulate(g, coverage=25, read_len=100, seed=41)
    sam, _ = map_reads(g.ref, reads)
    return g, sam


def _call_demo():
    g, sam = _call_demo_cached()
    return {"fasta": g.ref, "sam": [sam], "truth": g.variants}


def _call_run(data, min_mapq, min_bq, theta, min_qual, min_alt, min_af):
    bundle, truth = split_truth(data)
    ref = need(bundle, "fasta", "a reference FASTA (.fa)")
    sam = need(bundle, "sam", "a SAM file of aligned reads (.sam)")[0]
    missing = set(c for c in sam.refs if c not in ref)
    if missing:
        raise ValueError(f"contigs in the SAM file are missing from the reference: {sorted(missing)[:5]}")
    pile = build_pileup(sam, ref, min_mapq=min_mapq, min_bq=min_bq)
    calls = call_germline(pile, ref, theta=theta, min_qual=min_qual, min_alt=min_alt, min_af=min_af)
    res = Result(title="Germline variant calls")
    n_snv = sum(v.is_snv for v in calls)
    res.metric("Variants", len(calls), help="Sites whose most likely genotype is not 0/0 and QUAL >= the minimum.")
    res.metric("SNVs / indels", f"{n_snv} / {len(calls) - n_snv}", help="Single-nucleotide variants vs insertions "
                                                                        "and deletions.")
    res.metric("Ti/Tv", ti_tv(calls), help="Transitions (A<->G, C<->T) / transversions. Real human SNVs give ~2.0-2.1 "
                                           "genome-wide; random errors give ~0.5. The demo genome was built with 2.")
    het = sum(v.fmt["GT"] == "0/1" for v in calls)
    res.metric("Het / hom-alt", f"{het} / {len(calls) - het}", help="Genotype counts; the het:hom ratio is a sample "
                                                                    "QC metric (~1.5-2 in outbred humans).")
    cmp = None
    if truth is not None:
        cmp = compare(calls, truth, ref)
        pr_metrics(res, cmp["all"])
        res.metric("Indel recall", cmp["indel"]["recall"], help="Recall for insertions and deletions only (after "
                                                                "left-normalisation).")
        res.metric("Genotype concordance", cmp["gt_concordance"], help="Among true positives, fraction with the "
                                                                       "correct genotype (0/1 vs 1/1).")
    q = np.array([v.qual for v in calls]) if calls else np.zeros(0)
    tp = cmp["tp_keys"] if cmp else set()
    is_tp = np.array([norm_key(v, ref) in tp for v in calls]) if cmp else np.ones(len(calls), bool)
    af = np.array([v.info["AF"] for v in calls]) if calls else np.zeros(0)
    dp = np.array([v.info["DP"] for v in calls]) if calls else np.zeros(0)
    series = [{"name": "true positive" if cmp else "call", "x": af[is_tp], "y": q[is_tp], "kind": "scatter"}]
    if cmp:
        series.append({"name": "false positive", "x": af[~is_tp], "y": q[~is_tp], "kind": "scatter"})
    res.plot("Allele fraction vs QUAL", series, "ALT allele fraction (VAF)", "QUAL",
             "Heterozygotes cluster near VAF 0.5, homozygotes near 1. False positives tend to sit at low VAF.")
    h, e = np.histogram(dp, bins=np.arange(0, max(int(dp.max()) + 5, 10), 2)) if len(dp) else (np.zeros(1), [0, 1])
    res.plot("Depth at called sites", [{"x": (np.array(e[:-1]) + 1), "y": h, "kind": "bar"}], "depth (reads)",
             "variants")
    rows = [[v.chrom, v.pos, v.ref, v.alt, v.qual, v.fmt["GT"], v.fmt["GQ"], v.fmt["AD"], v.info["DP"],
             v.info["AF"]] + (["TP" if norm_key(v, ref) in tp else "FP"] if cmp else []) for v in calls]
    res.table("Calls", ["CHROM", "POS", "REF", "ALT", "QUAL", "GT", "GQ", "AD (ref,alt)", "DP", "VAF"]
              + (["truth"] if cmp else []), rows)
    if cmp and cmp["fn_keys"]:
        res.table("Missed true variants", ["CHROM", "POS", "REF", "ALT"], [list(k) for k in sorted(cmp["fn_keys"])])
    res.attach("calls.vcf", write_vcf(calls, {c: len(s) for c, s in ref.items()}, sample="SAMPLE", meta=[
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele fraction in the reads">',
        '##INFO=<ID=SB,Number=4,Type=Integer,Description="ref fwd, ref rev, alt fwd, alt rev base counts">',
        '##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Insertion or deletion">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">']))
    if cmp:
        res.note("False positives on the demo cluster next to true indels: reads ending near an indel were placed "
                 "with mismatches instead of a gap. Local realignment / haplotype assembly (GATK HaplotypeCaller, "
                 "DeepVariant) exists to fix exactly this; vcf_filter's strand-bias and depth filters remove some.")
    return res


register(Tool(
    id="germline_caller", title="Germline SNV and indel caller", area=AREA, level="routine",
    summary="Call SNVs and short indels from aligned reads with a Bayesian diploid genotype-likelihood model; "
            "writes VCF and scores precision / recall against truth.",
    help="""**What it does.** Stacks the aligned reads at every reference position (a pileup), finds positions where
reads disagree with the reference, and decides with a probability model whether the sample is 0/0, 0/1 or 1/1
there. Output is a VCF with QUAL, genotype (GT), genotype quality (GQ), allelic depths (AD) and PL.

**When to use it.** Germline variant discovery from a mapped sample: inherited variants in a patient, a strain or a
cell line. In production use GATK HaplotypeCaller, DeepVariant or bcftools; this tool shows how they decide.

**How it works.** Reads are filtered by mapping quality, bases by base quality. At each position the most frequent
non-reference base is the candidate. Genotype likelihoods use every base quality (see genotype_likelihood); priors
come from heterozygosity theta; QUAL = Phred P(0/0 | data). Indels are counted from CIGAR I/D operations,
left-normalised so the same event in a repeat is counted once, and scored with a binomial model (k of n reads,
probability eps, 1/2 or 1 - eps). Calls are scored against the truth after normalisation, separately for SNVs and
indels.

**Pitfalls.** No local realignment: mismatches next to indels can become false SNVs. Only one ALT per site.
Duplicates should be marked first (they fake independent evidence). Very low or high depth regions (repeats, CNVs)
give poor calls; apply vcf_filter afterwards.

**On the demo data.** 25x reads simulated from the diploid synthetic genome (77 true variants, 10 indels), mapped
with read_mapper. Recall, precision and F1 are measured against the known variants.""",
    input_kind="bundle", run=_call_run, demo=_call_demo,
    input_help="Two files (or a .zip): the reference FASTA (.fa) and a text SAM of reads aligned to it (.sam).",
    params=[
        Param("min_mapq", "Minimum MAPQ", "int", 20, "Ignore reads that may be placed wrongly (repeats).", 0, 60, 1),
        Param("min_bq", "Minimum base quality", "int", 13, "Ignore bases below this Phred quality.", 0, 40, 1,
              unit="Phred"),
        Param("theta", "Heterozygosity prior", "float", 0.001, "Prior probability of a het site per base; higher "
              "makes calling more permissive.", 1e-5, 0.1, 0.0001),
        Param("min_qual", "Minimum QUAL", "float", 20, "Report sites with QUAL at least this (20 = 1 % chance of no "
              "variant).", 0, 1000, 1),
        Param("min_alt", "Minimum ALT reads", "int", 2, "A candidate needs at least this many supporting reads.", 1,
              50, 1, unit="reads"),
        Param("min_af", "Minimum ALT fraction", "float", 0.15, "A candidate needs at least this fraction of reads "
              "supporting it (germline hets are ~0.5).", 0.01, 1, 0.01),
    ],
    references=["Li H. (2011) A statistical framework for SNP calling, mutation discovery, association mapping and "
                "population genetical parameter estimation from sequencing data. Bioinformatics 27:2987-2993.",
                "DePristo MA et al. (2011) A framework for variation discovery and genotyping using next-generation "
                "DNA sequencing data. Nat Genet 43:491-498.",
                "Tan A, Abecasis GR, Kang HM. (2015) Unified representation of genetic variants. Bioinformatics "
                "31:2202-2204."],
    tags=["variant calling", "VCF", "SNV", "indel", "GATK", "bcftools"],
))
