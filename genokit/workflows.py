"""Worked workflows: which tools to chain for a common task, and why (shown on the Workflows page).

Each workflow: id, title, goal (one sentence), roles (job titles that do this work), steps [{tool, why}].
Every `tool` must be a registered tool id (checked by tests/test_registry.py).
"""
WORKFLOWS = [
    {"id": "germline-from-fastq", "title": "Germline variant calling from FASTQ",
     "goal": "Go from raw reads to filtered, annotated germline variants (the pipeline in pipelines/ runs exactly "
             "these steps with Snakemake, Nextflow or plain Python).",
     "roles": ["NGS analyst", "Bioinformatics scientist", "Clinical genomics scientist", "Bioinformatics engineer"],
     "steps": [
         {"tool": "fastq_qc", "why": "Check base quality, adapter content and duplication before spending compute."},
         {"tool": "fastq_trim", "why": "Remove adapter read-through and low-quality 3' tails that would cause "
                                       "mismatches and mis-mapping."},
         {"tool": "read_mapper", "why": "Place reads on the reference (SAM); check mapping rate and MAPQ."},
         {"tool": "coverage_stats", "why": "Confirm enough even depth (e.g. >= 20x over >= 90 % of targets) and a "
                                           "sane duplicate rate."},
         {"tool": "germline_caller", "why": "Bayesian genotype likelihoods turn the pileup into a VCF with QUAL, GT "
                                            "and GQ."},
         {"tool": "vcf_filter", "why": "Hard-filter artefacts (low QUAL / QD, strand bias, excess depth) and check "
                                       "Ti/Tv."},
         {"tool": "variant_annotate", "why": "Predict protein consequences and prioritise HIGH / MODERATE impact "
                                             "variants."},
     ]},
    {"id": "tumour-normal", "title": "Tumour-normal somatic analysis",
     "goal": "Find mutations present in the tumour but not the patient's normal tissue, then report their effect, "
             "the tumour mutational burden and the clonal structure.",
     "roles": ["Computational biologist (oncology)", "Clinical genomics scientist", "Bioinformatics scientist"],
     "steps": [
         {"tool": "somatic_caller", "why": "Compare tumour and matched-normal pileups (VAF, Fisher test) so germline "
                                           "variants and artefacts are removed."},
         {"tool": "variant_annotate", "why": "Give each somatic mutation its protein consequence."},
         {"tool": "tmb", "why": "Count coding non-synonymous somatic mutations per Mb (an immunotherapy biomarker)."},
         {"tool": "clonal_ccf", "why": "Convert VAFs to cancer cell fractions using purity and copy number, and "
                                       "group mutations into clones."},
     ]},
    {"id": "copy-number-purity", "title": "Copy number, purity and ploidy",
     "goal": "Segment tumour / normal read depth into copy-number states, then estimate tumour purity and ploidy "
             "and integer allele-specific copy numbers.",
     "roles": ["Computational biologist (oncology)", "Bioinformatics scientist", "Clinical genomics scientist"],
     "steps": [
         {"tool": "coverage_stats", "why": "Check depth is even enough that ratio changes reflect copy number, not "
                                           "noise or GC bias."},
         {"tool": "cnv_segment", "why": "Circular binary segmentation of log2 tumour / normal ratios into segments "
                                        "with mean log2 ratio and BAF."},
         {"tool": "purity_ploidy", "why": "Grid search over purity and ploidy so every segment fits an integer "
                                          "total and minor copy number (ABSOLUTE-like)."},
         {"tool": "clonal_ccf", "why": "With purity and local copy number known, mutation VAFs become cancer cell "
                                       "fractions."},
     ]},
    {"id": "mutational-signatures", "title": "Mutational signatures",
     "goal": "Describe which mutational processes (e.g. UV, tobacco, defective repair) shaped a tumour's "
             "somatic mutations.",
     "roles": ["Computational biologist (oncology)", "Bioinformatics scientist", "Cancer genomics researcher"],
     "steps": [
         {"tool": "somatic_caller", "why": "Signatures need somatic SNVs only; germline variants would add noise."},
         {"tool": "sbs96_catalog", "why": "Count each SNV by its pyrimidine-centred trinucleotide context (96 "
                                          "classes)."},
         {"tool": "signatures_extract", "why": "With many samples, NMF discovers the signatures de novo and how "
                                               "much each sample has of each."},
         {"tool": "signatures_refit", "why": "For one or a few samples, fit known signatures (your own matrix, e.g. "
                                             "from COSMIC under its licence) by NNLS with bootstrap confidence."},
     ]},
    {"id": "crispr-design", "title": "CRISPR guide design for a target gene",
     "goal": "Pick SpCas9 guides in a target region that are likely to cut well and unlikely to cut elsewhere, then "
             "plan how to check the edit.",
     "roles": ["Bioinformatics scientist", "Genome engineering scientist", "Research associate"],
     "steps": [
         {"tool": "crispr_guides", "why": "Find NGG PAM sites, score guides (GC, poly-T, heuristic on-target) and scan "
                                          "the whole reference for off-targets with up to N mismatches."},
         {"tool": "pairwise_align", "why": "Check a chosen guide or a sequenced edited allele against the reference "
                                           "(indels at the cut site show up as gaps)."},
         {"tool": "variant_annotate", "why": "Predict the protein effect of the intended edit (frameshift = "
                                             "knockout)."},
     ]},
    {"id": "population-structure", "title": "Population structure and relationships",
     "goal": "Check genotype quality with Hardy-Weinberg tests, reveal population structure by PCA, and relate "
             "samples with a distance tree.",
     "roles": ["Statistical geneticist", "Bioinformatics scientist", "Computational biologist"],
     "steps": [
         {"tool": "vcf_filter", "why": "Start from a clean, filtered call set."},
         {"tool": "popgen_pca", "why": "Allele frequencies, HWE tests within populations (genotyping QC) and PCA of "
                                       "the genotype matrix."},
         {"tool": "nj_tree", "why": "Neighbour-joining tree from pairwise distances of aligned sequences."},
     ]},
]
