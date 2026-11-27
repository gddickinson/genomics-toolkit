"""Glossary: CRISPR editing, population genetics and phylogenetics."""
TERMS = {
    "CRISPR-Cas9": "A bacterial defence system used as a programmable nuclease: the Cas9 protein cuts DNA wherever a "
        "short guide RNA matches, letting a lab knock out, tag or repair a chosen gene.",
    "Guide RNA": "The short RNA (about 100 nt, of which 20 pair with DNA) that tells Cas9 where to cut. Its 20-nt "
        "targeting part is the reverse complement of the protospacer.",
    "Protospacer": "The 20-base stretch of genomic DNA that the guide RNA pairs with; the piece you choose when "
        "designing a guide.",
    "PAM": "Protospacer-adjacent motif: a short sequence Cas9 must find next to its target. SpCas9 needs 5'-NGG-3' "
        "immediately 3' of the protospacer, and cuts about 3 bp from it.",
    "Off-target site": "Another place in the genome similar enough to the guide that Cas9 may also cut it. Mismatches "
        "close to the PAM are tolerated much less than distant ones.",
    "MIT specificity score": "An aggregate score (0-100 %) summarising a guide's off-target risk: 100/(100 + sum of "
        "the individual off-target scores), where each site is weighted by where its mismatches fall.",
    "On-target efficiency": "How often a guide actually cuts its intended site. Trained models (Doench Rule Set 2, "
        "DeepSpCas9) predict it from sequence; the heuristic in this toolkit only encodes common design rules.",
    "Poly-T": "Four or more consecutive T bases in a guide, which can terminate transcription from the U6 promoter "
        "used to express it, so such guides are usually avoided.",
    "Allele frequency": "The proportion of all copies of a locus in a sample or population that carry a particular "
        "allele; the minor-allele frequency (MAF) refers to the rarer one.",
    "Genotype dosage": "Coding a diploid genotype as 0, 1 or 2 copies of the alternative allele, which turns a "
        "genotype table into a numeric matrix that PCA and regression can use.",
    "Hardy-Weinberg equilibrium": "The expected genotype proportions p^2 : 2p(1-p) : (1-p)^2 in a large, randomly "
        "mating population with no selection at that locus. Deviations in practice usually signal a genotyping fault.",
    "HWE exact test": "A test of those proportions that enumerates every genotype table with the same allele counts, "
        "rather than relying on a chi-squared approximation; needed for rare variants and small samples.",
    "Wahlund effect": "Pooling populations with different allele frequencies produces an apparent excess of "
        "homozygotes, so Hardy-Weinberg tests must be run within populations, not across a mixed sample.",
    "F_ST": "The fraction of genetic variation that lies between populations rather than within them. Small values "
        "(a few per cent) still correspond to clearly separable populations in a PCA.",
    "Balding-Nichols model": "A standard way to simulate structured populations: each population's allele frequency "
        "is drawn from a Beta distribution around an ancestral frequency, with spread set by F_ST.",
    "Principal component analysis": "A rotation of the data onto axes of decreasing variance. On standardised "
        "genotypes the leading components usually track ancestry; with K populations about K-1 components stand out.",
    "Linkage disequilibrium": "Correlation between nearby variants inherited together. Clusters of correlated SNPs can "
        "dominate principal components, so genotype data are usually LD-pruned first.",
    "Phylogenetic tree": "A branching diagram of inferred relationships; branch lengths usually measure evolutionary "
        "change (substitutions per site) rather than time.",
    "p-distance": "The simplest genetic distance: the fraction of aligned sites at which two sequences differ. It "
        "saturates once sites have changed more than once.",
    "Jukes-Cantor model": "The simplest substitution model (equal base frequencies, all changes equally likely). Its "
        "correction d = -3/4 ln(1 - 4p/3) converts an observed difference p into substitutions per site.",
    "Neighbour joining": "A fast distance-based tree method that repeatedly joins the pair of taxa that is closest "
        "after correcting for each one's overall divergence, so fast-evolving lineages are not misplaced.",
    "Bootstrap support": "The fraction of trees built from resampled alignment columns that contain a given branch; "
        "branches below about 70 % are usually treated as unresolved.",
    "Robinson-Foulds distance": "The number of branches (splits of the taxa) present in one tree but not in another: "
        "0 means the two topologies are identical.",
    "Newick format": "The standard parenthesised text format for trees, e.g. ((A:0.1,B:0.2):0.3,C:0.4); readable by "
        "FigTree, iTOL, ete3 and most other viewers.",
    "Split (bipartition)": "The division of taxa into two groups produced by cutting one branch of an unrooted tree; "
        "the set of splits defines the topology.",
}
