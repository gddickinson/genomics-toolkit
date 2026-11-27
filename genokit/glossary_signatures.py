"""Glossary: mutational signatures and the linear algebra behind them."""
TERMS = {
    "Mutational signature": "The characteristic pattern of mutation types left by one mutational process (UV light, "
        "tobacco smoke, APOBEC enzymes, a DNA-repair defect). Written as the probability of each of the 96 SBS types.",
    "SBS96": "The standard 96-class description of single-base substitutions: 6 substitution classes x 16 "
        "trinucleotide contexts. The input format of nearly all signature software.",
    "Trinucleotide context": "The mutated base together with its immediate 5' and 3' neighbours, e.g. A[C>T]G. Context "
        "matters because most mutational processes prefer particular neighbours.",
    "Pyrimidine convention": "Because the two DNA strands carry the same event, a substitution is always named from "
        "the C or T of the mutated base pair: G>A on one strand is written C>T.",
    "Mutational catalogue": "The table of counts of each mutation type in a sample: one column of 96 numbers per "
        "tumour, the raw material of signature analysis.",
    "Exposure": "How many mutations in a sample are attributed to a given signature (or the fraction of its "
        "mutations); also called the signature's activity or contribution.",
    "NMF": "Non-negative matrix factorisation: approximating a non-negative matrix V by a product of two non-negative "
        "matrices W H. Used to discover signatures (W) and exposures (H) without prior knowledge.",
    "NNLS": "Non-negative least squares: fitting known signatures to one catalogue by finding the non-negative "
        "exposures that minimise the squared difference. The workhorse of signature refitting.",
    "Cosine similarity": "The cosine of the angle between two vectors (1 = identical shape, 0 = unrelated). The usual "
        "way to compare mutational spectra, because it ignores the total number of mutations.",
    "Signature stability": "How reproducibly a signature comes back when the data are resampled and the "
        "factorisation repeated. Low stability usually means too many signatures were requested.",
    "De novo extraction": "Finding signatures from the data themselves (by NMF) rather than fitting a known reference "
        "set. Needs many samples but can discover new processes.",
    "Refitting": "Estimating how much each signature from a known reference set contributed to a sample. Works on "
        "single samples, but can only report signatures that are in the reference set.",
    "COSMIC signatures": "The widely used public reference set of mutational signatures (SBS, DBS, ID). This toolkit "
        "bundles none of it: the demos use clearly synthetic SYN-* signatures, and you can supply your own CSV.",
    "Kullback-Leibler divergence": "A measure of difference between two distributions; minimising it in NMF matches "
        "the Poisson nature of mutation counts better than a plain squared-error fit.",
    "Hungarian algorithm": "An exact method for the assignment problem; here it pairs extracted signatures with "
        "reference ones so that the total similarity is highest.",
    "Bootstrap (signatures)": "Resampling a sample's mutations (or an alignment's columns) and repeating the analysis, "
        "to see how much the answer depends on the particular mutations observed.",
    "Tumour mutational burden": "The number of somatic mutations per megabase of sequenced genome; a rough marker of "
        "immunotherapy response and of defects in DNA repair.",
}
