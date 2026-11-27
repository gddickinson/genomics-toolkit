"""Reads & QC: k-mer spectrum with genome size, heterozygosity and coverage estimated from a two-peak model
(a simplified GenomeScope)."""
from __future__ import annotations

from functools import cache

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import gammaln

from ..core_qc import to_matrix
from ..core_seq import canonical, kmer_matrix_codes
from ..core_util import split_truth
from ..registry import Param, Tool, register
from ..results import Result


def kmer_histogram(reads, k: int = 21, max_count: int = 1000) -> np.ndarray:
    """h[c] = number of distinct canonical k-mers seen exactly c times (c = 0..max_count; last bin = max_count+)."""
    B, _, _ = to_matrix(reads)
    if B.shape[1] < k:
        raise ValueError(f"reads are shorter than k = {k}")
    codes = kmer_matrix_codes(B, k).ravel()
    codes = codes[codes >= 0]
    if not len(codes):
        raise ValueError("no valid k-mers (reads all N?)")
    _, cnt = np.unique(canonical(codes, k), return_counts=True)
    return np.bincount(np.minimum(cnt, max_count), minlength=max_count + 1)


def _nb(c, mu, size):
    """Negative binomial pmf with mean mu and size (dispersion) parameter, as a function of count c."""
    p = size / (size + mu)
    return np.exp(gammaln(c + size) - gammaln(size) - gammaln(c + 1) + size * np.log(p) + c * np.log1p(-p))


def two_peak(c, a_het, a_hom, lam, size, a_dup):
    """Distinct k-mers seen c times: heterozygous k-mers at lambda (one haplotype), homozygous at 2 lambda, and a
    small duplicated (repeat) component at 4 lambda."""
    return a_het * _nb(c, lam, size) + a_hom * _nb(c, 2 * lam, 2 * size) + a_dup * _nb(c, 4 * lam, 4 * size)


def fit_spectrum(h: np.ndarray, k: int) -> dict:
    """Fit the two-peak model above the error trough. Returns lambda, distinct het / hom k-mers, genome size,
    heterozygosity, the error cutoff and the fitted curve."""
    c = np.arange(len(h), dtype=float)
    sm = np.convolve(h.astype(float), np.ones(3) / 3, mode="same")
    lo = 2
    while lo < len(sm) - 2 and sm[lo + 1] < sm[lo]:  # walk down the error tail to the first trough
        lo += 1
    hi = len(h) - 1
    if lo >= hi - 5:
        raise ValueError("no coverage peak found: coverage too low or k too large")
    peak = lo + int(np.argmax(sm[lo:hi]))
    total = h[lo:hi].sum()
    # the highest peak is either the homozygous (2 lambda) or the heterozygous (lambda) one: try both starts
    best = None
    for lam0 in (peak / 2, peak):
        try:
            p, _ = curve_fit(two_peak, c[lo:hi], h[lo:hi], p0=[total * 0.2, total * 0.8, lam0, 20, total * 0.01],
                             bounds=([0, 0, 1, 0.5, 0], [np.inf, np.inf, hi, 1e4, np.inf]), maxfev=20000)
        except (RuntimeError, ValueError):
            continue
        err = np.sum((two_peak(c[lo:hi], *p) - h[lo:hi]) ** 2)
        if best is None or err < best[1]:
            best = (p, err)
    if best is None:
        raise ValueError("the k-mer spectrum model did not converge")
    a_het, a_hom, lam, size, a_dup = best[0]
    het_pairs = a_het / 2  # each heterozygous site gives two distinct k-mers (one per haplotype)
    f = het_pairs / (het_pairs + a_hom + a_dup) if het_pairs + a_hom else 0.0
    return {"lambda": lam, "a_het": a_het, "a_hom": a_hom, "a_dup": a_dup, "size": size, "lo": lo, "hi": hi,
            "genome_size": het_pairs + a_hom + 2 * a_dup, "het_kmer_frac": f,
            "heterozygosity": 1 - (1 - f) ** (1 / k), "fit": two_peak(c, *best[0]),
            "simple_size": float((c[lo:] * h[lo:]).sum() / (2 * lam))}


@cache
def _demo_cached():
    from ..synth_genome import Genome, build_haplotypes, make_reference, make_variants
    from ..synth_reads import simulate
    ref, txs = make_reference(lengths=(20000, 10000), seed=7, segdup=0)
    var = make_variants(ref, rate=1 / 120, indel_frac=0.0, hom_frac=0.0, seed=8)
    g = build_haplotypes(Genome(ref, txs, var), seed=9)
    reads, _, _ = simulate(g, coverage=50, read_len=100, seed=10, bad_frac=0.0, q_end=30)
    G = sum(len(s) for s in ref.values())
    return reads, {"genome_size": G, "heterozygosity": len(var) / G, "coverage": 50}


def _demo():
    reads, truth = _demo_cached()
    return {"reads": reads, "truth": truth}


def _run(data, k, max_count):
    reads, truth = split_truth(data, "reads")
    if not len(reads):
        raise ValueError("the FASTQ file contains no reads")
    h = kmer_histogram(reads, k, max_count)
    fit = fit_spectrum(h, k)
    lam = fit["lambda"]
    mean_len = np.mean([len(s) for s in reads.seqs])
    res = Result(title=f"{k}-mer spectrum")
    res.metric("Genome size (haploid)", fit["genome_size"], "bp",
               help="Distinct genomic k-mer positions = heterozygous k-mers / 2 + homozygous k-mers (+ repeats). "
                    "Error k-mers below the trough are excluded.")
    res.metric("Heterozygosity", fit["heterozygosity"] * 100, "%",
               help="Per-base rate of differences between the two haplotypes, from the share of k-mers in the "
                    "half-coverage peak: f = 1 - (1 - r)^k, solved for r.")
    res.metric("k-mer coverage per haplotype", lam, "x",
               help="Position of the heterozygous peak (lambda); homozygous k-mers sit at 2 lambda.")
    res.metric("Base coverage (diploid)", 2 * lam * mean_len / (mean_len - k + 1), "x",
               help="k-mer coverage converted to base coverage: C = C_k x L / (L - k + 1), for both haplotypes.")
    if truth:
        res.metric("Genome size error (truth)", (fit["genome_size"] / truth["genome_size"] - 1) * 100, "%",
                   help=f"Relative to the true synthetic genome size of {truth['genome_size']} bp.")
        res.metric("True heterozygosity", truth["heterozygosity"] * 100, "%",
                   help="Heterozygous SNVs per base actually placed in the synthetic diploid genome.")
    c = np.arange(len(h))
    top = int(min(len(h) - 1, max(4 * lam * 1.6, fit["lo"] + 10)))
    res.plot("k-mer spectrum and model fit", [
        {"name": "observed distinct k-mers", "x": c[1:top], "y": h[1:top], "kind": "bar"},
        {"name": "two-peak model", "x": c[fit["lo"]:top], "y": fit["fit"][fit["lo"]:top], "kind": "line"},
        {"name": "error cutoff", "x": [fit["lo"], fit["lo"]], "y": [0, float(h[1:top].max())], "kind": "line",
         "dash": True, "width": 1}],
        "k-mer count (times seen)", "distinct k-mers",
        "Left: sequencing-error k-mers seen once or twice. Peak at lambda: k-mers covering a heterozygous site (one "
        "haplotype). Peak at 2 lambda: k-mers shared by both haplotypes.", logy=False)
    res.table("Model components", ["component", "coverage (x)", "distinct k-mers"], [
        ["errors (below cutoff)", f"< {fit['lo']}", int(h[1:fit['lo']].sum())],
        ["heterozygous", round(lam, 1), round(fit["a_het"])],
        ["homozygous", round(2 * lam, 1), round(fit["a_hom"])],
        ["duplicated (repeats)", round(4 * lam, 1), round(fit["a_dup"])]])
    res.note(f"Classical estimate for comparison: total k-mers above the cutoff / homozygous peak = "
             f"{fit['simple_size']:.0f} bp. The two-peak model separates the half-coverage heterozygous k-mers, "
             "which the classical estimate would double count.")
    return res


register(Tool(
    id="kmer_spectrum", title="k-mer spectrum: genome size and heterozygosity", area="Reads & QC", level="advanced",
    summary="Count k-mers in raw reads and fit a two-peak model to estimate genome size, heterozygosity and coverage "
            "without a reference (simplified GenomeScope).",
    help="""**What it does.** Counts every k-mer (substring of length k) in the reads, draws the histogram 'how many
distinct k-mers were seen c times', and fits a model to estimate genome size, heterozygosity and coverage, all without
a reference genome.

**When to use it.** Before de novo assembly of a new species, to check sample heterozygosity or contamination, or to
sanity-check coverage of a resequencing run.

**How it works.** With k = 21 almost every genomic k-mer is unique. A k-mer that covers no heterozygous site is
shared by both haplotypes and is seen about 2 lambda times; one covering a heterozygous SNP exists in two versions
(one per haplotype), each seen about lambda times. Sequencing errors create new, rare k-mers seen once or twice.
The tool finds the error trough, then fits negative-binomial peaks at lambda, 2 lambda (and 4 lambda for duplicated
sequence) by least squares. Genome size = a_het / 2 + a_hom; the heterozygous share f = (a_het / 2) / size satisfies
f = 1 - (1 - r)^k, so r = 1 - (1 - f)^(1/k). k-mers are canonical (a k-mer and its reverse complement count once).

**Pitfalls.** Needs about 15x or more per haplotype for separated peaks. Low heterozygosity (< 0.1 %) makes the
lambda peak vanish and the model may put the main peak at lambda instead of 2 lambda (doubling the genome size
estimate); check the plot. Repeats, contamination and polyploidy need the full GenomeScope model.

**On the demo data.** A 30 kb synthetic diploid genome with heterozygous SNVs at a true rate of 0.78 % per base,
sequenced at 50x with 100 bp reads. Both peaks are clearly separated. Measured: genome size within 1 % of the truth;
heterozygosity 0.87 %, about 12 % too high (the simplified model has no terms for nearby SNVs sharing k-mers or
for error k-mers overlapping the lambda peak, which full GenomeScope models).""",
    input_kind="fastq", run=_run, demo=_demo,
    input_help="A FASTQ file (.fastq / .fq, optionally .gz) of whole-genome reads; at least ~30x total coverage.",
    params=[
        Param("k", "k-mer length", "int", 21, "Longer k makes k-mers more unique in large genomes but more sensitive "
              "to errors; 21 is the usual choice.", 11, 31, 2, unit="bp"),
        Param("max_count", "Highest count kept", "int", 1000, "Counts above this are pooled into the last bin "
              "(very repetitive k-mers).", 50, 10000, 50),
    ],
    references=["Vurture GW et al. (2017) GenomeScope: fast reference-free genome profiling from short reads. "
                "Bioinformatics 33:2202-2204.",
                "Marcais G, Kingsford C. (2011) A fast, lock-free approach for efficient parallel counting of "
                "occurrences of k-mers. Bioinformatics 27:764-770.",
                "Li R et al. (2010) The sequence and de novo assembly of the giant panda genome. Nature 463:311-317."],
    tags=["k-mer", "GenomeScope", "genome size", "heterozygosity", "Jellyfish"],
))
