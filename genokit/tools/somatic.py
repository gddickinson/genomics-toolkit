"""Cancer genomics: somatic SNV calling from a tumour-normal pair, and tumour mutational burden (TMB)."""
from __future__ import annotations

import numpy as np
from scipy.stats import fisher_exact, gaussian_kde

from .. import synth_cancer
from ..core_pileup import build_pileup
from ..core_seq import encode
from ..core_util import fmt, need, pr_metrics, split_truth
from ..core_variants import compare
from ..formats_aln import Variant, write_vcf
from ..registry import Param, Tool, register
from ..results import Result


def pick_pair(bundle: dict):
    """(tumour SAM, normal SAM) from a bundle: by file name ('normal' vs 'tumour'/'tumor'), else first = tumour."""
    sams = need(bundle, "sam", "two SAM files (tumour and normal)")
    if len(sams) != 2:
        raise ValueError(f"somatic calling needs exactly two SAM files (tumour and normal), got {len(sams)}")
    names = [n.lower() for n in bundle.get("names", {}).get("sam", [])]
    if len(names) == 2:
        if "normal" in names[0] and "normal" not in names[1]:
            return sams[1], sams[0]
        if any(k in names[1] for k in ("tumour", "tumor")) and not any(k in names[0] for k in ("tumour", "tumor")):
            return sams[1], sams[0]
    return sams[0], sams[1]


def call_somatic(ref: dict, tumour, normal, min_alt: int = 3, min_vaf: float = 0.05, min_tumour_depth: int = 10,
                 min_normal_depth: int = 8, max_normal_vaf: float = 0.03, max_pvalue: float = 0.05,
                 min_mapq: int = 20, min_bq: int = 20) -> list[dict]:
    """Candidate somatic SNVs with read counts, Fisher p-value and a FILTER verdict (PASS or the failed rule)."""
    pt = build_pileup(tumour, ref, min_mapq=min_mapq, min_bq=min_bq)
    pn = build_pileup(normal, ref, min_mapq=min_mapq, min_bq=min_bq)
    out = []
    for c, seq in ref.items():
        if c not in pt.obs or c not in pn.obs:
            continue
        rc = encode(seq)
        ct, cn = pt.counts(c), pn.counts(c)
        st = pt.strand_counts(c)
        idx = np.arange(len(seq))
        masked = ct.copy()
        ok_ref = rc < 4
        masked[idx[ok_ref], rc[ok_ref]] = -1
        alt = np.argmax(masked, axis=1)
        t_alt, t_dp = ct[idx, alt], ct.sum(1)
        cand = ok_ref & (t_alt >= min_alt) & (t_dp >= min_tumour_depth) & (t_alt >= min_vaf * np.maximum(t_dp, 1))
        for i in np.nonzero(cand)[0]:
            a, r = int(alt[i]), int(rc[i])
            ta, tr = int(t_alt[i]), int(ct[i, r])
            na, nd = int(cn[i, a]), int(cn[i].sum())
            nr = int(cn[i, r])
            p = fisher_exact([[ta, tr], [na, nr]], alternative="greater")[1]
            nvaf = na / nd if nd else float("nan")
            af, ar = int(st[i, a, 0]), int(st[i, a, 1])
            if nd < min_normal_depth:
                filt = "low_normal_depth"
            elif nvaf > max_normal_vaf:
                filt = "germline_or_normal_evidence"
            elif p > max_pvalue:
                filt = "fisher_not_significant"
            elif ta >= 6 and min(af, ar) == 0:
                filt = "strand_bias"
            else:
                filt = "PASS"
            out.append({"chrom": c, "pos": int(i) + 1, "ref": "ACGT"[r], "alt": "ACGT"[a], "t_alt": ta,
                        "t_depth": int(t_dp[i]), "t_vaf": ta / t_dp[i], "n_alt": na, "n_depth": nd, "n_vaf": nvaf,
                        "p": float(p), "qual": float(min(-10 * np.log10(max(p, 1e-300)), 999)), "filter": filt,
                        "alt_fwd": af, "alt_rev": ar})
    return out


def to_variants(calls: list[dict], only_pass: bool = True) -> list[Variant]:
    vs = []
    for c in calls:
        if only_pass and c["filter"] != "PASS":
            continue
        vs.append(Variant(c["chrom"], c["pos"], c["ref"], c["alt"], c["qual"], c["filter"],
                          {"SOMATIC": True, "TDP": c["t_depth"], "TAF": f"{c['t_vaf']:.3f}",
                           "NDP": c["n_depth"], "NAF": f"{c['n_vaf']:.3f}", "FISHER_P": f"{c['p']:.3g}"}))
    return vs


def purity_from_vaf(vafs) -> float:
    """Purity ~ 2 x the VAF of the main (clonal, heterozygous, copy-neutral) peak, from a kernel density estimate."""
    v = np.asarray(vafs, float)
    if len(v) < 5:
        return float("nan")
    x = np.linspace(0.01, 0.6, 300)
    kde = gaussian_kde(v)(x)
    return float(min(1.0, 2 * x[int(np.argmax(kde))]))


def _demo_somatic():
    return synth_cancer.somatic_demo()


def _run_somatic(data, min_alt, min_vaf, max_normal_vaf, max_pvalue, min_normal_depth, min_bq):
    bundle, truth = split_truth(data)
    ref = need(bundle, "fasta", "the reference FASTA")
    tumour, normal = pick_pair(bundle)
    calls = call_somatic(ref, tumour, normal, min_alt=min_alt, min_vaf=min_vaf, max_normal_vaf=max_normal_vaf,
                         max_pvalue=max_pvalue, min_normal_depth=min_normal_depth, min_bq=min_bq)
    passed = [c for c in calls if c["filter"] == "PASS"]
    res = Result(title="Somatic SNVs (tumour vs normal)")
    res.metric("Somatic SNVs (PASS)", len(passed), help="Candidates that passed every filter.")
    res.metric("Candidates", len(calls), help="Sites with enough alternative reads in the tumour, before filtering.")
    est = purity_from_vaf([c["t_vaf"] for c in passed])
    res.metric("Purity from VAF peak", est, help="2 x the most common tumour VAF: clonal heterozygous mutations in "
               "copy-neutral regions have VAF = purity / 2. A rough check, not a full purity model.")
    status = {}
    if truth:
        cmp = compare(to_variants(calls), truth["variants"], ref)
        pr_metrics(res, cmp["all"], "somatic SNVs")
        res.metric("True purity", truth["purity"], help="Purity used to simulate the tumour reads.")
        status = {k: "TP" for k in cmp["tp_keys"]} | {k: "FP" for k in cmp["fp_keys"]}
        germ = {(v.chrom, v.pos) for v in truth["germline"]}
        n_germ_rej = sum(c["filter"] == "germline_or_normal_evidence" and (c["chrom"], c["pos"]) in germ for c in calls)
        res.metric("Germline sites rejected", n_germ_rej, help="Candidates at true germline variant positions that "
                   "were correctly removed because the normal also carries the allele.")
    vcf = write_vcf(to_variants(calls, only_pass=False), {c: len(s) for c, s in ref.items()},
                    meta=['##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic candidate">',
                          '##INFO=<ID=TAF,Number=1,Type=Float,Description="Tumour VAF">',
                          '##INFO=<ID=NAF,Number=1,Type=Float,Description="Normal VAF">'])
    res.attach("somatic.vcf", vcf)
    groups = {"PASS": [], "germline_or_normal_evidence": [], "other filters": []}
    for c in calls:
        g = c["filter"] if c["filter"] in groups else "other filters"
        groups[g].append(c)
    res.plot("Tumour VAF vs normal VAF", [
        {"name": f"{k} ({len(v)})", "x": [c["n_vaf"] for c in v], "y": [c["t_vaf"] for c in v], "kind": "scatter"}
        for k, v in groups.items() if v], xlabel="normal VAF", ylabel="tumour VAF",
        caption="Somatic mutations sit on the left edge (absent in the normal); germline heterozygous sites sit near "
                "normal VAF 0.5.")
    if passed:
        h, e = np.histogram([c["t_vaf"] for c in passed], bins=np.linspace(0, 0.6, 25))
        res.plot("Tumour VAF of PASS calls", [{"name": "calls", "x": (e[:-1] + e[1:]) / 2, "y": h, "kind": "bar"}],
                 xlabel="tumour VAF", ylabel="mutations",
                 caption="Clonal mutations pile up at purity / 2; subclonal ones at lower VAF.")
    cols = ["chrom", "pos", "ref", "alt", "t_alt", "t_depth", "t_vaf", "n_alt", "n_depth", "n_vaf", "fisher_p", "qual",
            "filter"] + (["truth"] if truth else [])
    rows = [[c["chrom"], c["pos"], c["ref"], c["alt"], c["t_alt"], c["t_depth"], round(c["t_vaf"], 3), c["n_alt"],
             c["n_depth"], round(c["n_vaf"], 3), float(f"{c['p']:.3g}"), round(c["qual"], 1), c["filter"]]
            + ([status.get((c["chrom"], c["pos"], c["ref"], c["alt"]), "")] if truth else []) for c in calls]
    res.table("Candidate somatic SNVs", cols, rows)
    if truth:
        res.note(f"Recall {fmt(cmp['all']['recall'])} and precision {fmt(cmp['all']['precision'])} against the "
                 f"{len(truth['variants'])} simulated somatic SNVs. Missed mutations are mostly subclonal ones "
                 "(cancer cell fraction 0.5 or 0.25, expected VAF 0.18 or 0.09) with only 4-7 supporting reads: "
                 "against a 30x normal the Fisher test cannot reach significance. A deeper normal or a caller that "
                 "models sequencing error directly (MuTect-style likelihoods) recovers more of them.")
    return res


register(Tool(
    id="somatic_caller", title="Somatic SNV calling (tumour-normal)", area="Cancer genomics", level="advanced",
    summary="Find mutations present in the tumour but not the matched normal, with a Fisher exact test per site.",
    help="""**What it does.** Compares a tumour and a matched normal sample (blood or adjacent tissue from the same
patient) position by position and reports single-nucleotide variants seen only in the tumour: the *somatic* mutations
acquired by the cancer. Inherited (*germline*) variants appear in both samples and are rejected.

**When to use it.** Tumour-normal exome, panel or genome sequencing, before mutational burden, signatures and clonal
analysis. With no matched normal you need a panel of normals and population databases instead (not covered here).

**How it works.** Both SAM files are piled up (reads with MAPQ >= 20, bases with quality >= `min_bq`). A site is a
candidate if the tumour has >= `min_alt` reads with the same non-reference base and VAF >= `min_vaf`, where the
*variant allele fraction* VAF = alt reads / depth. Each candidate gets a one-sided Fisher exact test on the 2x2 table
[[tumour alt, tumour ref], [normal alt, normal ref]]; QUAL = -10 log10 p. Filters, in order: normal depth too low to
rule out a germline variant; normal VAF above `max_normal_vaf` (germline or contamination); p above `max_pvalue`;
all alt reads on one strand (with >= 6 alt reads, a typical artefact). The tool also estimates purity as
2 x the main VAF peak, because a clonal heterozygous mutation in a diploid region has VAF = purity / 2.

**Pitfalls.** Low purity and subclonal mutations give low VAFs that need deep coverage: at 50x a mutation with VAF
0.08 has about 4 supporting reads. The Fisher test is also limited by the *normal* depth: 5 alt reads out of 50
against 0 of 30 in the normal gives p ~ 0.1, so it cannot separate a real low-VAF mutation from chance.
Tumour-in-normal contamination (e.g. leukaemia in blood) makes real mutations look
germline; raise `max_normal_vaf` with care. Real callers (MuTect2, Strelka2) also model mapping artefacts, local
realignment, orientation bias (FFPE) and use panels of normals; this is a transparent teaching version.

**On the demo data.** The 30 kb synthetic genome with germline variants, a tumour (purity 0.7, 50x) carrying 30
somatic SNVs (cancer cell fractions 1.0, 0.5 and 0.25) and a normal (30x). Truth recall and precision are shown; the
scatter shows germline sites at normal VAF ~0.5 being rejected.""",
    input_kind="bundle", run=_run_somatic, demo=_demo_somatic,
    input_help="Three files (or one .zip): reference FASTA (.fa), tumour SAM and normal SAM (text SAM aligned to that "
               "reference; name the normal file with 'normal' in it, otherwise the first SAM is taken as tumour).",
    params=[
        Param("min_alt", "Min alt reads (tumour)", "int", 3, "Fewest tumour reads that must show the same alternative "
              "base for a site to be considered.", 1, 50, 1, unit="reads"),
        Param("min_vaf", "Min tumour VAF", "float", 0.05, "Lowest variant allele fraction in the tumour. Lower finds "
              "more subclonal mutations but more sequencing errors.", 0.0, 1.0, 0.01),
        Param("max_normal_vaf", "Max normal VAF", "float", 0.03, "Highest allele fraction allowed in the normal; above "
              "this the variant is treated as germline (inherited) or contamination.", 0.0, 0.5, 0.01),
        Param("max_pvalue", "Max Fisher p-value", "float", 0.05, "Significance cut-off of the one-sided Fisher exact "
              "test that the tumour has more alt reads than the normal (0.05 is VarScan 2's default).", 1e-10, 1.0),
        Param("min_normal_depth", "Min normal depth", "int", 8, "Normal reads needed at the site to be confident the "
              "variant is absent there.", 1, 500, 1, unit="reads"),
        Param("min_bq", "Min base quality", "int", 20, "Bases below this Phred quality are ignored in the pileup "
              "(Q20 = 1 % error).", 0, 60, 1, unit="Phred"),
    ],
    references=["Cibulskis K. et al. (2013) Sensitive detection of somatic point mutations in impure and heterogeneous "
                "cancer samples. Nat Biotechnol 31:213-219.",
                "Koboldt D.C. et al. (2012) VarScan 2: somatic mutation and copy number alteration discovery in cancer "
                "by exome sequencing. Genome Res 22:568-576.",
                "Fisher R.A. (1922) On the interpretation of chi-square from contingency tables, and the calculation "
                "of P. J R Stat Soc 85:87-94."],
    tags=["cancer", "somatic", "tumour", "normal", "VAF", "Fisher", "variant calling"],
))


# ---- tumour mutational burden -----------------------------------------------------------------------------------
CODING_NONSYN = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
                 "inframe_insertion", "inframe_deletion", "splice_donor_variant", "splice_acceptor_variant",
                 "protein_altering_variant", "missense", "nonsense", "frameshift"}
SYNONYMOUS = {"synonymous_variant", "synonymous", "stop_retained_variant"}


def consequence(v: Variant) -> str | None:
    """Consequence term from INFO CSQ (VEP: Allele|Consequence|...), ANN (snpEff: Allele|Annotation|...), CONSEQUENCE
    or EFFECT; the most severe of '&'-joined terms is not ranked, the first coding one is used."""
    for key in ("CSQ", "ANN", "CONSEQUENCE", "EFFECT"):
        val = v.info.get(key)
        if not val or val is True:
            continue
        val = str(val).split(",")[0]
        field = val.split("|")[1] if "|" in val else val
        terms = field.split("&")
        return next((t for t in terms if t in CODING_NONSYN), terms[0])
    return None


def _af(v: Variant) -> float | None:
    for src in (v.info, v.fmt):
        for k in ("AF", "VAF", "TAF"):
            if k in src and src[k] not in (True, "."):
                return float(str(src[k]).split(",")[0])
    ad = v.fmt.get("AD")
    if ad and "," in ad:
        r, a = (float(x) for x in ad.split(",")[:2])
        return a / (r + a) if r + a else None
    return None


def _dp(v: Variant) -> float | None:
    for src in (v.info, v.fmt):
        for k in ("DP", "TDP"):
            if k in src and src[k] not in (True, "."):
                return float(src[k])
    return None


def compute_tmb(vcf, panel_mb: float = 1.5, min_vaf: float = 0.05, min_depth: int = 50, max_pop_af: float = 0.01,
                include_synonymous: bool = False):
    """Classify each variant as counted or excluded (with the reason); TMB = counted / panel size in Mb."""
    if panel_mb <= 0:
        raise ValueError("panel size must be positive")
    rows, counted = [], []
    has_csq = any(consequence(v) is not None for v in vcf.variants)
    for v in vcf.variants:
        af, dp, csq = _af(v), _dp(v), consequence(v)
        pop = v.info.get("POP_AF") or v.info.get("gnomAD_AF") or v.info.get("MAX_AF")
        pop = float(pop) if pop not in (None, True, ".") else None
        if v.filter not in ("PASS", "."):
            why = f"FILTER {v.filter}"
        elif af is not None and af < min_vaf:
            why = "low VAF"
        elif dp is not None and dp < min_depth:
            why = "low depth"
        elif pop is not None and pop > max_pop_af:
            why = "common germline polymorphism"
        elif has_csq and csq in SYNONYMOUS and not include_synonymous:
            why = "synonymous"
        elif has_csq and csq not in CODING_NONSYN and csq not in SYNONYMOUS:
            why = "non-coding"
        else:
            why = "counted"
            counted.append(v)
        rows.append([v.chrom, v.pos, v.ref, v.alt, csq or "", af, dp, pop, why])
    return len(counted) / panel_mb, counted, rows, has_csq


def _run_tmb(data, panel_mb, min_vaf, min_depth, max_pop_af, include_synonymous, high_cutoff):
    vcf, truth = split_truth(data, "vcf")
    tmb, counted, rows, has_csq = compute_tmb(vcf, panel_mb, min_vaf, min_depth, max_pop_af, include_synonymous)
    res = Result(title="Tumour mutational burden")
    res.metric("TMB", tmb, "mut/Mb", help="Counted somatic mutations divided by the sequenced (callable) territory "
               "in megabases.")
    res.metric("Mutations counted", len(counted), help="Variants that passed every filter and are coding "
               "non-synonymous (plus synonymous if that option is on).")
    res.metric("TMB-high", "yes" if tmb >= high_cutoff else "no", help=f"TMB >= {high_cutoff} mut/Mb, the cut-off "
               "used for pembrolizumab eligibility (FDA 2020, F1CDx assay); cut-offs differ between assays.")
    if truth:
        res.metric("True TMB", truth["tmb"], "mut/Mb", help="TMB from the simulated true somatic coding mutations.")
        correct = sum(v.id == "true" for v in counted)
        res.metric("Counted that are real", f"{correct}/{len(counted)}", help="How many counted variants were "
                   "simulated as true somatic coding mutations (the rest are artefacts that slipped through).")
    reasons = {}
    for r in rows:
        reasons[r[-1]] = reasons.get(r[-1], 0) + 1
    names = list(reasons)
    res.plot("Why variants were counted or excluded", [{"name": "variants", "x": list(range(len(names))),
             "y": [reasons[k] for k in names], "kind": "bar"}], xlabel=" | ".join(f"{i}: {k}" for i, k in
             enumerate(names)), ylabel="variants")
    res.table("Exclusion summary", ["reason", "variants"], [[k, reasons[k]] for k in names])
    res.table("Variants", ["chrom", "pos", "ref", "alt", "consequence", "VAF", "depth", "population AF", "decision"],
              rows)
    if not has_csq:
        res.note("No consequence annotation (INFO CSQ / ANN) was found, so **every** passing variant was counted. "
                 "Annotate first (e.g. the variant_annotate tool) to count only coding non-synonymous mutations.")
    res.note(f"TMB = {len(counted)} / {panel_mb} Mb = **{tmb:.1f} mut/Mb**. Panel TMB depends on the panel size, the "
             "filters and whether synonymous mutations are counted, so compare values only within one assay.")
    return res


register(Tool(
    id="tmb", title="Tumour mutational burden (TMB)", area="Cancer genomics", level="routine",
    summary="Count coding somatic mutations per megabase, after removing artefacts and germline polymorphisms.",
    help="""**What it does.** Computes the tumour mutational burden: the number of somatic coding mutations per
megabase (Mb) of sequenced territory. High TMB tumours carry many neo-antigens and respond more often to immune
checkpoint inhibitors, so TMB is reported by clinical panels such as FoundationOne CDx.

**When to use it.** After somatic calling and annotation of a tumour panel, exome or genome, when a biomarker report
or a comparison between tumours is needed.

**How it works.** Each variant passes through filters in order: FILTER must be PASS; VAF >= `min_vaf` (drops
sequencing and FFPE artefacts); depth >= `min_depth`; population allele frequency (INFO POP_AF, gnomAD_AF or MAX_AF)
<= `max_pop_af` (drops germline polymorphisms that leak through tumour-only calling); then only coding
non-synonymous consequences are kept (synonymous too if `include_synonymous`). TMB = counted / `panel_mb`.

**Pitfalls.** The denominator must be the *callable* territory (bases with enough coverage), not the nominal panel
size. Tumour-only panels inflate TMB with germline variants, especially in under-represented ancestries. Values are
assay-specific: harmonisation studies show systematic offsets between panels and exomes.

**On the demo data.** A synthetic 1.5 Mb panel VCF with 18 true coding somatic mutations (TMB 12 mut/Mb) mixed with
synonymous and non-coding variants, low-VAF artefacts, low-depth calls and common germline polymorphisms.""",
    input_kind="vcf", run=_run_tmb, demo=lambda: synth_cancer.tmb_demo(),
    input_help="A somatic VCF. Uses INFO AF (or VAF/TAF, or FORMAT AF/AD) for VAF, INFO DP for depth, INFO CSQ/ANN "
               "(VEP or snpEff) or CONSEQUENCE for the consequence, and INFO POP_AF / gnomAD_AF if present.",
    params=[
        Param("panel_mb", "Panel size", "float", 1.5, "Callable territory of the assay in megabases; the TMB "
              "denominator.", 0.01, 3500, 0.1, unit="Mb"),
        Param("min_vaf", "Min VAF", "float", 0.05, "Variants below this allele fraction are treated as artefacts.",
              0.0, 1.0, 0.01),
        Param("min_depth", "Min depth", "int", 50, "Variants with fewer reads at the site are not counted.", 0, 5000, 1,
              unit="reads"),
        Param("max_pop_af", "Max population AF", "float", 0.01, "Variants more common than this in the population "
              "database field are treated as germline polymorphisms.", 0.0, 1.0, 0.001),
        Param("include_synonymous", "Count synonymous", "bool", False, "Some assays (e.g. FoundationOne) count "
              "synonymous coding mutations too, to reduce sampling noise."),
        Param("high_cutoff", "TMB-high cut-off", "float", 10.0, "Threshold for calling a tumour TMB-high.", 0, 1000, 1,
              unit="mut/Mb"),
    ],
    references=["Chalmers Z.R. et al. (2017) Analysis of 100,000 human cancer genomes reveals the landscape of tumor "
                "mutational burden. Genome Med 9:34.",
                "Samstein R.M. et al. (2019) Tumor mutational load predicts survival after immunotherapy across "
                "multiple cancer types. Nat Genet 51:202-206."],
    tags=["cancer", "TMB", "immunotherapy", "biomarker", "VCF"],
))
