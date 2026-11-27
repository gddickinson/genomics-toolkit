"""Alignment & coverage: depth statistics, uniformity and PCR duplicate rate from a SAM file."""
from __future__ import annotations

from functools import cache

import numpy as np
from scipy.stats import poisson

from ..core_util import split_truth
from ..formats_aln import FLAG_SECONDARY, FLAG_SUPPLEMENTARY, Sam
from ..registry import Param, Tool, register
from ..results import Result


def mark_duplicates(sam: Sam) -> np.ndarray:
    """Boolean per record: a duplicate of an earlier read with the same contig, strand and unclipped 5' end
    (the single-end rule of Picard MarkDuplicates; the read with the highest base-quality sum is kept)."""
    best: dict[tuple, tuple[int, int]] = {}
    dup = np.zeros(len(sam.records), bool)
    for i, r in enumerate(sam.records):
        if not r.mapped or r.flag & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY):
            continue
        ops = r.ops()
        if r.reverse:
            five = r.pos + r.ref_len() + (ops[-1][0] if ops and ops[-1][1] == "S" else 0)
        else:
            five = r.pos - (ops[0][0] if ops and ops[0][1] == "S" else 0)
        key = (r.rname, r.reverse, five)
        score = sum(ord(c) - 33 for c in r.qual) if r.qual != "*" else 0
        if key in best:
            j, sc = best[key]
            if score > sc:
                dup[j] = True
                best[key] = (i, score)
            else:
                dup[i] = True
        else:
            best[key] = (i, score)
    return dup


def depth_arrays(sam: Sam, min_mapq: int = 0, skip: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Per-contig depth (reads spanning each base, deletions included) via a difference array."""
    diff = {c: np.zeros(L + 1, np.int64) for c, L in sam.refs.items()}
    for i, r in enumerate(sam.records):
        if not r.mapped or r.mapq < min_mapq or r.rname not in diff or (skip is not None and skip[i]):
            continue
        if r.flag & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY):
            continue
        L = len(diff[r.rname]) - 1
        diff[r.rname][min(r.pos, L)] += 1
        diff[r.rname][min(r.pos + r.ref_len(), L)] -= 1
    return {c: np.cumsum(d)[:-1] for c, d in diff.items()}


@cache
def _demo_cached():
    from ..synth_genome import demo_genome
    from ..synth_reads import simulate
    g = demo_genome()
    _, sam, tr = simulate(g, coverage=25, read_len=100, seed=31, dup_frac=0.15)
    return sam, tr


def _demo():
    sam, tr = _demo_cached()
    return {"sam": sam, "truth": {"dup_frac": tr["n_dups"] / tr["n"]}}


def _run(data, min_mapq, remove_duplicates, bin_size):
    sam, truth = split_truth(data, "sam")
    if not sam.records:
        raise ValueError("the SAM file has no alignment records")
    dup = mark_duplicates(sam)
    mapped = np.array([r.mapped for r in sam.records])
    depth = depth_arrays(sam, min_mapq, dup if remove_duplicates else None)
    allv = np.concatenate(list(depth.values())) if depth else np.zeros(0)
    if not len(allv):
        raise ValueError("no contig lengths: the SAM file needs @SQ header lines or mapped reads")
    mean = allv.mean()
    p20 = np.percentile(allv, 20)
    res = Result(title="Coverage and duplication")
    res.metric("Mean depth", mean, "x", help="Average number of reads covering a base (after MAPQ / duplicate "
                                             "filters). Lander-Waterman: depth = reads x read length / genome size.")
    res.metric("Median depth", float(np.median(allv)), "x", help="Half the genome is covered at least this deeply.")
    for t in (1, 10, 20):
        res.metric(f"Bases >= {t}x", float((allv >= t).mean() * 100), "%",
                   help=f"Share of reference bases covered by at least {t} reads; >= 20x is a common minimum for "
                        "germline calling.")
    res.metric("Fold-80 penalty", mean / p20 if p20 > 0 else float("nan"),
               help="Mean depth / depth at the 20th percentile: how much more sequencing would bring 80 % of bases "
                    "to the mean. 1.0 is perfectly even; capture panels are often 1.5-2.")
    res.metric("Duplicate rate", float(dup[mapped].mean() * 100) if mapped.any() else 0.0, "%",
               help="Mapped reads sharing contig, strand and 5' end with another read: likely PCR or optical "
                    "duplicates, which add no independent evidence.")
    if truth:
        res.metric("True duplicate rate", truth["dup_frac"] * 100, "%",
                   help="Synthetic truth: reads simulated as copies of another fragment. Marking finds slightly "
                        "more because independent reads can start at the same base by chance at high depth.")
    hist = np.bincount(allv.astype(int))
    xs = np.arange(len(hist))
    res.plot("Depth distribution", [
        {"name": "observed", "x": xs, "y": hist / hist.sum(), "kind": "bar"},
        {"name": "Poisson (ideal random sampling)", "x": xs, "y": poisson.pmf(xs, mean), "kind": "line"}],
        "depth (x)", "fraction of bases",
        "Random shotgun sequencing gives roughly Poisson depth; extra spread (overdispersion) means GC bias, "
        "capture unevenness or duplicates.")
    series, x0 = [], 0
    for c, d in depth.items():
        nb = max(1, bin_size)
        binned = d[: len(d) // nb * nb].reshape(-1, nb).mean(1) if len(d) >= nb else d
        series.append({"name": c, "x": x0 + np.arange(len(binned)) * nb, "y": binned, "kind": "line"})
        x0 += len(d)
    res.plot("Depth along the genome", series, "position (bp, contigs end to end)", "mean depth per bin",
             "Look for drops to zero (deletions, unmappable repeats) and step changes (copy-number changes).")
    rows = []
    for c, d in depth.items():
        rows.append([c, len(d), round(float(d.mean()), 2), int(np.median(d)), round(float((d >= 10).mean() * 100), 2),
                     round(float((d == 0).mean() * 100), 2)])
    res.table("Per-contig coverage", ["contig", "length", "mean depth", "median", "% >= 10x", "% zero"], rows)
    cum = [(allv >= t).mean() * 100 for t in range(0, int(allv.max()) + 1)]
    res.plot("Cumulative coverage", [{"x": list(range(len(cum))), "y": cum, "kind": "line"}], "depth (x)",
             "% of bases with at least this depth",
             "Read off the fraction of the genome usable at a required depth.")
    res.note(f"Mean depth {mean:.1f}x with {float((allv >= 10).mean() * 100):.1f} % of bases at >= 10x. "
             + ("Duplicates were excluded from depth. " if remove_duplicates else "Duplicates are included in depth. ")
             + "High duplicate rates (> 20-30 %) usually mean low library complexity: sequencing deeper adds few "
               "new molecules.")
    return res


register(Tool(
    id="coverage_stats", title="Coverage, uniformity and duplicates", area="Alignment & coverage", level="routine",
    summary="Depth of coverage per base, % of genome above 1/10/20x, fold-80 uniformity and PCR duplicate rate from a "
            "SAM file.",
    help="""**What it does.** Computes how many reads cover each reference base and summarises it: mean and median
depth, the share of bases above 1x, 10x and 20x, the fold-80 penalty (unevenness), and the PCR duplicate rate.

**When to use it.** After alignment, to check that a sample is deep and even enough for variant calling, to compare
libraries, or to spot lost regions.

**How it works.** Each mapped read adds 1 to the depth of every base it spans (a difference array, then a cumulative
sum). Duplicates are marked as in Picard MarkDuplicates for single-end reads: same contig, strand and unclipped 5' end;
the copy with the best base qualities is kept. Fold-80 = mean depth / 20th-percentile depth. Under ideal random
shotgun sampling depth is Poisson with mean C = N x L / G (Lander and Waterman 1988), drawn for comparison.

**Pitfalls.** Paired-end duplicate marking needs both mates' positions (not handled here, so single-end marking
over-calls duplicates at very high depth). Depth near contig ends is naturally lower. MAPQ filtering removes reads
in repeats, so repeats look like coverage holes.

**On the demo data.** 25x simulated reads with 15 % PCR duplicates added. Measured: 19.7 % marked, because at this
depth on a 30 kb genome many independent reads start at the same base by chance (single-end marking cannot tell them
apart); mean depth after removing duplicates is 20x.""",
    input_kind="sam", run=_run, demo=_demo,
    input_help="A text SAM file with @SQ header lines (contig lengths). For BAM: samtools view -h in.bam > in.sam.",
    params=[
        Param("min_mapq", "Minimum MAPQ", "int", 0, "Ignore reads with mapping quality below this (20 excludes "
              "most repeat-ambiguous reads).", 0, 60, 1),
        Param("remove_duplicates", "Exclude duplicates from depth", "bool", True,
              "Count only one read per duplicate set, as variant callers do."),
        Param("bin_size", "Plot bin size", "int", 100, "Bases averaged per point in the depth-along-genome plot.",
              1, 100000, 10, unit="bp"),
    ],
    references=["Lander ES, Waterman MS. (1988) Genomic mapping by fingerprinting random clones: a mathematical "
                "analysis. Genomics 2:231-239.",
                "Broad Institute. Picard MarkDuplicates and CollectHsMetrics (fold-80 base penalty) documentation.",
                "Li H et al. (2009) The Sequence Alignment/Map format and SAMtools. Bioinformatics 25:2078-2079."],
    tags=["depth", "coverage", "duplicates", "Picard", "Lander-Waterman"],
))
