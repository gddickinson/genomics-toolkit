"""Glossary: sequencing, reads, alignment, germline variants and pipelines (other topics in glossary_*.py)."""
TERMS = {
    "Ground truth": "The known correct answer for synthetic data, used to measure how well a method works.",
    "NGS": "Next-generation sequencing: massively parallel short-read sequencing (mostly Illumina), producing millions "
           "of reads per run.",
    "Read": "One sequenced DNA fragment end, typically 100-150 bases for Illumina. Paired-end sequencing reads both "
            "ends of each fragment.",
    "FASTQ": "Text format for reads: four lines per read (@name, bases, +, one quality character per base).",
    "FASTA": "Text format for sequences: a '>' header line followed by the sequence; used for reference genomes.",
    "Phred quality": "Q = -10 log10(P error). Q10 = 1 error in 10, Q20 = 1 in 100, Q30 = 1 in 1000. Stored in FASTQ "
                     "as the character chr(Q + 33).",
    "Adapter read-through": "When a DNA fragment is shorter than the read length, the sequencer reads past its end "
                            "into the adapter, so the read's 3' end is not genomic sequence.",
    "Trimming": "Cutting adapter sequence and low-quality ends from reads before alignment.",
    "GC content": "Fraction of G and C bases. Each genome has a typical GC; PCR and capture favour mid-GC regions "
                  "(GC bias).",
    "k-mer": "A substring of length k. Counting k-mers in raw reads reveals genome size, heterozygosity, errors and "
             "contamination without a reference.",
    "Canonical k-mer": "The lexicographically smaller of a k-mer and its reverse complement, so the same genomic "
                       "position counts once whichever strand was read.",
    "Heterozygosity": "Fraction of positions where the two copies (haplotypes) of a diploid genome differ.",
    "Haplotype": "The sequence of one of the two copies of a chromosome in a diploid individual.",
    "Reference genome": "An assembled representative genome sequence that reads are aligned to and variants are "
                        "described against.",
    "Alignment": "Placing two sequences against each other so that corresponding bases line up, allowing "
                 "mismatches and gaps.",
    "Affine gap penalty": "Gap cost = open + (length - 1) x extend: opening a gap costs more than extending it, "
                          "matching how real indels arise.",
    "Needleman-Wunsch": "Global alignment by dynamic programming: aligns two sequences end to end.",
    "Smith-Waterman": "Local alignment by dynamic programming: finds the best-matching pair of sub-regions.",
    "Seed and extend": "Read-mapping strategy: find short exact matches (seeds) via an index, then extend them into "
                       "a full alignment around the candidate locus.",
    "SAM / BAM": "Sequence Alignment/Map format: one line per read with contig, 1-based position, FLAG, MAPQ, CIGAR, "
                 "sequence and qualities. BAM is the compressed binary version.",
    "CIGAR": "Compact alignment description, e.g. 50M2I48M: 50 aligned bases, 2 inserted, 48 aligned. "
             "M match/mismatch, I insertion, D deletion, S soft clip.",
    "FLAG": "SAM bit field: 4 = unmapped, 16 = reverse strand, 256 = secondary, 1024 = duplicate, 2048 = "
            "supplementary.",
    "MAPQ": "Mapping quality: Phred-scaled probability that a read is placed at the wrong locus. 0 means equally "
            "good elsewhere (repeat).",
    "Coverage / depth": "Number of reads overlapping a base. Mean depth = reads x read length / genome size "
                        "(Lander-Waterman).",
    "Fold-80 penalty": "Mean depth divided by the 20th-percentile depth: extra sequencing needed to bring 80 % of "
                       "bases to the mean. 1 = perfectly even.",
    "PCR duplicate": "Several reads from copies of the same original molecule; they are not independent evidence and "
                     "are marked by identical start positions.",
    "Pileup": "All read bases stacked at each reference position: the raw evidence a variant caller looks at.",
    "SNV": "Single-nucleotide variant: one base replaced by another.",
    "Indel": "Short insertion or deletion of bases relative to the reference.",
    "Left-normalisation": "Writing an indel at its leftmost possible position with minimal alleles, so the same event "
                          "in a repeat has one representation.",
    "Genotype": "The pair of alleles at a site in a diploid sample: 0/0 (both reference), 0/1 (heterozygous), 1/1 "
                "(homozygous alternative).",
    "Genotype likelihood": "P(observed reads | genotype), computed from the bases and their qualities; combined with "
                           "a prior to give posterior genotype probabilities.",
    "PL": "VCF field: Phred-scaled genotype likelihoods, normalised so the most likely genotype is 0.",
    "GQ": "Genotype quality: Phred-scaled probability that the reported genotype is wrong (capped at 99).",
    "QUAL": "Phred-scaled probability that the site is not variant at all; QUAL 30 = 1 in 1000 chance of no variant.",
    "VCF": "Variant Call Format: one line per variant site with CHROM, POS (1-based), REF, ALT, QUAL, FILTER, INFO "
           "and per-sample FORMAT fields such as GT, AD, DP.",
    "Allelic depth (AD)": "Number of reads supporting the reference and each alternative allele at a site.",
    "Ti/Tv": "Ratio of transitions (A<->G, C<->T) to transversions. About 2.0-2.1 for human genome-wide germline SNVs; "
             "random errors give about 0.5, so a low ratio means many false calls.",
    "Strand bias": "ALT allele seen mostly on reads from one strand while the reference allele is not: a sign of a "
                   "sequencing or PCR artefact. Measured by the Fisher strand (FS) score.",
    "Hard filter": "A fixed threshold on a variant annotation (QUAL, depth, QD, FS) used to remove likely false calls.",
    "Precision / recall": "Precision = real calls / all calls; recall (sensitivity) = real variants found / all real "
                          "variants. F1 is their harmonic mean.",
    "Synonymous": "A coding change that does not alter the amino acid (silent).",
    "Missense": "A coding change that replaces one amino acid with another.",
    "Nonsense (stop gained)": "A change that creates a premature stop codon, truncating the protein.",
    "Frameshift": "An indel whose length is not a multiple of 3 inside a coding sequence: every codon after it is "
                  "read in the wrong frame.",
    "HGVS": "Standard variant naming, e.g. c.215C>G on the coding sequence and p.Pro72Arg on the protein.",
    "GFF3": "Tab-separated gene-model format: one line per feature (gene, mRNA, exon, CDS) with 1-based coordinates "
            "and Parent links.",
    "Workflow manager": "Software (Snakemake, Nextflow) that runs a pipeline's steps in dependency order, re-runs only "
                        "what changed, and scales to clusters and clouds.",
    "DAG": "Directed acyclic graph: the steps of a pipeline and the files flowing between them, with no loops.",
    "Container": "A packaged, versioned software environment (Docker, Apptainer/Singularity) so a tool runs the same "
                 "everywhere.",
}
