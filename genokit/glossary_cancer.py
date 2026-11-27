"""Glossary: cancer genomics terms (somatic calling, copy number, purity, clonality, TMB)."""
TERMS = {
    "Somatic mutation": "A mutation acquired by a cell during life (e.g. in a tumour), absent from the germline; found "
                        "by comparing tumour DNA with a matched normal sample.",
    "Germline variant": "A variant inherited from the parents and present in every cell, so it appears in both the "
                        "tumour and the normal sample (VAF ~0.5 or ~1 in the normal).",
    "Matched normal": "DNA from non-tumour tissue of the same patient (often blood), sequenced to subtract germline "
                      "variants and patient-specific artefacts from tumour calls.",
    "Panel of normals": "A collection of normal samples used to flag recurrent artefacts and common germline variants, "
                        "especially when no matched normal exists (tumour-only calling).",
    "VAF": "Variant allele fraction: reads showing the alternative allele divided by all reads at the site. A clonal "
           "heterozygous mutation in a diploid region of a pure tumour has VAF 0.5.",
    "Tumour purity": "Fraction of cells in a sample that are cancer cells. Normal-cell contamination lowers VAFs and "
                     "compresses copy-number changes.",
    "Ploidy": "Average number of copies of the genome per cell: 2 for a normal diploid cell; tumours are often "
              "near-triploid or near-tetraploid.",
    "Whole-genome doubling": "Duplication of an entire tumour genome, giving ploidy near 4; a common event that "
                             "makes purity/ploidy fits ambiguous.",
    "Copy number": "Number of copies of a genomic segment in a cell. Gains (amplifications) and losses (deletions) "
                   "drive many cancers, e.g. ERBB2 amplification.",
    "Allele-specific copy number": "Copy numbers of the two parental alleles of a segment (major and minor); a minor "
                                   "copy number of 0 means loss of heterozygosity.",
    "LOH": "Loss of heterozygosity: one parental allele is lost in a region, so heterozygous SNPs become homozygous in "
           "the tumour (BAF moves away from 0.5), even if the total copy number is unchanged (copy-neutral LOH).",
    "BAF": "B-allele fraction: at a germline heterozygous SNP, the fraction of reads carrying one of the two alleles; "
           "0.5 in balanced regions, shifted by gains, losses and LOH. Often mirrored to 0.5-1.",
    "log2 ratio": "log2 of tumour over normal read depth in a region after library-size scaling: 0 = average copy "
                  "number, positive = gain, negative = loss.",
    "CBS": "Circular binary segmentation: recursively finds the arc of bins whose mean differs most from the rest "
           "and cuts there if a permutation test says the difference is real.",
    "Segmentation": "Dividing a noisy per-bin signal (e.g. log2 ratio) into segments of constant level, each "
                    "representing one copy-number state.",
    "CCF": "Cancer cell fraction: the fraction of tumour cells that carry a mutation (1 = clonal). "
           "CCF = VAF x (purity x CN + 2(1 - purity)) / purity for a mutation on one copy.",
    "Clonal": "Present in every cancer cell (CCF ~1): the mutation arose in the founding cell of the tumour.",
    "Subclonal": "Present in only part of the tumour (CCF < 1): it arose later in a branch of the tumour's evolution.",
    "Multiplicity": "Number of tumour copies of a locus that carry a mutation; a mutation before a gain can be on 2 "
                    "of 3 copies, raising its VAF.",
    "Fisher exact test": "Exact test of association in a 2x2 table; here, whether the tumour has more alt reads than "
                         "the normal than chance would give.",
    "TMB": "Tumour mutational burden: somatic coding mutations per megabase sequenced; a biomarker for response to "
           "immune checkpoint inhibitors (TMB-high often >= 10 mut/Mb).",
    "BIC": "Bayesian information criterion, -2 log L + (parameters) log N: compares models of different complexity, "
           "e.g. the number of clones; lower is better.",
}
