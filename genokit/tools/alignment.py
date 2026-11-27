"""Alignment & coverage: pairwise alignment with affine gaps (teaching), and a seed-and-extend short-read mapper."""
from __future__ import annotations

import re
from functools import cache

import numpy as np

from ..core_align import align, midline
from ..core_mapper import map_reads, placement_accuracy
from ..core_pileup import build_pileup
from ..core_util import need, split_truth
from ..formats_aln import write_sam
from ..registry import Param, Tool, register
from ..results import Result

AREA = "Alignment & coverage"


# ---- pairwise alignment ------------------------------------------------------------------------------------------
def _pair_demo():
    rng = np.random.default_rng(4)
    a = "".join(rng.choice(list("ACGT"), 70))
    # b: two substitutions, a 4 bp deletion and a 2 bp insertion relative to a
    b = a[:12] + ("T" if a[12] != "T" else "A") + a[13:30] + a[34:50] + "GG" + a[50:61] + \
        ("C" if a[61] != "C" else "G") + a[62:]
    return {"fasta": {"seqA": a, "seqB": b}, "truth": {"edits": "2 substitutions, a 4 bp deletion (A 31-34), "
                                                                 "a 2 bp insertion (after A 50)"}}


def _pair_run(data, mode, match, mismatch, gap_open, gap_extend):
    fa, truth = split_truth(data, "fasta")
    seqs = list(fa.items()) if isinstance(fa, dict) else []
    if len(seqs) < 2:
        raise ValueError("the FASTA file needs at least two sequences (the first two are aligned)")
    (na, a), (nb, b) = seqs[:2]
    if len(a) * len(b) > 4_000_000:
        raise ValueError("sequences too long for this teaching aligner (length product limit 4 million)")
    mode_key = {"global (Needleman-Wunsch)": "global", "local (Smith-Waterman)": "local",
                "semi-global (fit A inside B)": "fit"}[mode]
    aln, H = align(a, b, mode_key, match, -abs(mismatch), gap_open, gap_extend, keep=True)
    res = Result(title=f"{mode.split(' (')[0].capitalize()} alignment of {na} and {nb}")
    res.metric("Score", aln.score, help="Sum of match/mismatch scores minus gap penalties along the best path.")
    res.metric("Identity", aln.identity * 100, "%", help="Identical columns / alignment columns (gaps included).")
    gaps = aln.cigar.count("I") + aln.cigar.count("D")
    res.metric("Gaps opened", gaps, help="Number of separate gap runs (each costs the open penalty once).")
    res.metric("Aligned length", len(aln.a_aln), "columns", help="Columns in the alignment, including gaps.")
    width = 60
    mid = midline(aln.a_aln, aln.b_aln)
    lines = []
    for i in range(0, len(aln.a_aln), width):
        lines += [f"A {aln.a_aln[i:i + width]}", f"  {mid[i:i + width]}", f"B {aln.b_aln[i:i + width]}", ""]
    res.note(f"**Alignment** (CIGAR `{aln.cigar}`; `|` match, `.` mismatch, blank gap; "
             f"A {aln.a_start + 1}-{aln.a_end}, B {aln.b_start + 1}-{aln.b_end})\n\n```\n" + "\n".join(lines) + "```")
    if truth:
        res.note(f"**Truth.** Sequence B was made from A with {truth['edits']}. An optimal alignment maximises the "
                 "score; it can place a gap differently from the true history when both cost the same (for example "
                 "inside a repeat).")
    # DP matrix with the traceback path
    if max(H.shape) <= 512:
        path_i, path_j = [aln.a_start], [aln.b_start]
        for x, y in zip(aln.a_aln, aln.b_aln):
            path_i.append(path_i[-1] + (x != "-"))
            path_j.append(path_j[-1] + (y != "-"))
        Hs = np.where(H < -10 ** 8, np.nan, H).astype(float)
        res.image("Dynamic-programming matrix H", Hs, "Rows: sequence A, columns: sequence B; colour = best score "
                  "of any alignment ending at that cell. Dots: the traceback path.", cmap="viridis",
                  overlay=[{"x": path_j, "y": path_i, "color": "#ff6b3d", "r": 0.6}])
    pen = [-(gap_open + (L - 1) * gap_extend) for L in range(1, 11)]
    res.plot("Gap cost by length (affine)", [
        {"name": "affine: open + (L-1) x extend", "x": list(range(1, 11)), "y": pen, "kind": "line"},
        {"name": "linear: L x open", "x": list(range(1, 11)), "y": [-gap_open * L for L in range(1, 11)],
         "kind": "line", "dash": True}], "gap length (bases)", "score",
        "Affine penalties make one long gap cheaper than many short ones, as for real indels.")
    res.table("CIGAR operations", ["length", "operation"],
              [[n, {"M": "match/mismatch", "I": "insertion in A", "D": "deletion from A", "S": "unaligned"}[op]]
               for n, op in re.findall(r"(\d+)([MIDS])", aln.cigar)])
    return res


register(Tool(
    id="pairwise_align", title="Pairwise alignment (Needleman-Wunsch / Smith-Waterman, affine gaps)", area=AREA,
    level="routine",
    summary="Align two DNA sequences globally, locally or semi-globally with affine gap penalties; shows the "
            "dynamic-programming matrix and traceback.",
    help="""**What it does.** Finds the highest-scoring alignment of two sequences and shows it base by base, with the
dynamic-programming (DP) matrix and the traceback path.

**When to use it.** To compare two genes or a read with a region, check a primer or edit, or learn how every read
aligner and BLAST-like tool scores alignments.

**How it works.** Each column scores +match or -mismatch; a gap of length L costs open + (L - 1) x extend (affine
gaps, Gotoh 1982). Three DP matrices hold the best score of an alignment ending in a match column (M), a gap in B (E)
or a gap in A (F). *Global* (Needleman-Wunsch 1970) aligns both sequences end to end. *Local* (Smith-Waterman 1981)
floors scores at 0, so the best-matching sub-regions are found. *Semi-global* aligns all of A but lets B overhang
(how a read is placed in a reference window). Each row is computed with vectorised numpy, using a running maximum for
the gap-in-A matrix.

**Pitfalls.** The optimal alignment is not unique: equal-scoring placements of a gap in a repeat are equally valid
(variant callers left-align indels for this reason). Scores depend on the scoring scheme; a large gap open penalty
turns short indels into mismatch clusters. Run time grows as length A x length B.

**On the demo data.** Sequence B is A with two substitutions, a 4 bp deletion and a 2 bp insertion; the alignment
should recover these edits (CIGAR shows the D and I operations).""",
    input_kind="fasta", run=_pair_run, demo=_pair_demo,
    input_help="A FASTA file with at least two sequences; the first two are aligned (DNA, up to ~2 kb each).",
    params=[
        Param("mode", "Mode", "choice", "global (Needleman-Wunsch)", "Global: end to end. Local: best sub-regions. "
              "Semi-global: all of A placed inside B.",
              choices=["global (Needleman-Wunsch)", "local (Smith-Waterman)", "semi-global (fit A inside B)"]),
        Param("match", "Match score", "int", 2, "Score added for identical bases in a column.", 1, 10, 1),
        Param("mismatch", "Mismatch penalty", "int", 3, "Score subtracted for different bases in a column.", 0, 20, 1),
        Param("gap_open", "Gap open penalty", "int", 5, "Cost of the first base of a gap (includes its extension).",
              1, 30, 1),
        Param("gap_extend", "Gap extend penalty", "int", 2, "Cost of each further base in the same gap (must not "
              "exceed the open penalty).", 0, 30, 1),
    ],
    references=["Needleman SB, Wunsch CD. (1970) A general method applicable to the search for similarities in the "
                "amino acid sequence of two proteins. J Mol Biol 48:443-453.",
                "Smith TF, Waterman MS. (1981) Identification of common molecular subsequences. J Mol Biol "
                "147:195-197.",
                "Gotoh O. (1982) An improved algorithm for matching biological sequences. J Mol Biol 162:705-708."],
    tags=["alignment", "dynamic programming", "CIGAR", "Gotoh"],
))


# ---- read mapper -------------------------------------------------------------------------------------------------
@cache
def _map_demo_cached():
    from ..synth_genome import demo_genome
    from ..synth_reads import simulate
    g = demo_genome()
    reads, true_sam, _ = simulate(g, coverage=15, read_len=100, seed=21)
    return g.ref, reads


def _map_demo():
    ref, reads = _map_demo_cached()
    return {"fasta": ref, "fastq": reads, "truth": True}


def _map_run(data, k, step, max_mismatch, band, min_identity):
    bundle, truth = split_truth(data)
    ref = need(bundle, "fasta", "a reference FASTA (.fa)")
    reads = need(bundle, "fastq", "a FASTQ file of reads (.fq)")
    sam, st = map_reads(ref, reads, k=k, step=step, band=band, max_mismatch=max_mismatch, min_identity=min_identity)
    n = len(sam.records)
    mapped = [r for r in sam.records if r.mapped]
    res = Result(title="Seed-and-extend read mapping")
    res.metric("Reads", n, help="Reads in the FASTQ file.")
    res.metric("Mapped", len(mapped) / n * 100, "%", help="Reads placed on the reference with identity above the "
                                                          "minimum.")
    res.metric("MAPQ >= 30", sum(r.mapq >= 30 for r in mapped) / n * 100, "%",
               help="Reads placed confidently. MAPQ is a Phred-scaled probability that the position is wrong; "
                    "MAPQ 0 means another locus fits as well (repeat).")
    res.metric("Gapped alignments", st["gapped"], help="Reads that needed the affine-gap aligner (indels or many "
                                                       "mismatches); the rest matched their seed diagonal directly.")
    acc = placement_accuracy(sam)
    if np.isfinite(acc):
        res.metric("Correctly placed (truth)", acc * 100, "%", help="Read names carry the true origin "
                   "(wgsim style); a read is correct within 5 bp of it.")
    pile = build_pileup(sam, ref, min_mapq=0)
    series, x0 = [], 0
    for c, dep in pile.depth.items():
        nb = max(1, len(dep) // 100)
        binned = dep[: len(dep) // nb * nb].reshape(-1, nb).mean(1)
        series.append({"name": c, "x": x0 + np.arange(len(binned)) * nb, "y": binned, "kind": "line"})
        x0 += len(dep)
    res.plot("Read depth along the genome", series, "position (bp, contigs end to end)", "depth (reads)",
             "Coverage from the mapped reads; dips are low-complexity or repeat regions and the contig ends.")
    mq = np.bincount([r.mapq for r in mapped], minlength=61)
    res.plot("Mapping quality distribution", [{"x": list(range(61)), "y": mq, "kind": "bar"}], "MAPQ", "reads",
             "Most reads map uniquely (MAPQ 60); the segmental duplications in the demo genome give low-MAPQ reads.",
             logy=False)
    res.table("First alignments (SAM)", ["QNAME", "FLAG", "RNAME", "POS", "MAPQ", "CIGAR"],
              [[r.qname, r.flag, r.rname, r.pos + 1 if r.mapped else 0, r.mapq, r.cigar] for r in sam.records[:100]],
              caption="FLAG 16 = reverse strand, 4 = unmapped. POS is 1-based. CIGAR: M aligned, I insertion, "
                      "D deletion.")
    res.attach("aligned.sam", write_sam(sam))
    res.note("The full alignment is written as `aligned.sam` (command line / Python). For real genomes use BWA-MEM, "
             "Bowtie2 or minimap2: same idea (seed, choose, extend) with an FM-index and much faster code.")
    return res


register(Tool(
    id="read_mapper", title="Short-read mapper (seed and extend)", area=AREA, level="routine",
    summary="Map reads to a reference with a k-mer index, diagonal voting and banded affine-gap extension; writes SAM "
            "and shows coverage and MAPQ.",
    help="""**What it does.** Places each read on the reference genome and writes the result as SAM (one line per
read: contig, position, strand flag, mapping quality, CIGAR).

**When to use it.** Mapping is the first step of resequencing, variant calling, ChIP-seq and many other analyses.
Use this tool on small genomes (plasmids, viruses, synthetic data) or to learn what BWA or Bowtie2 do internally.

**How it works.** *Index:* every k-mer of the reference is stored with its position (a sorted array, the simple
version of BWA's FM-index). *Seed:* k-mers from the read (every `step` bases, both strands) are looked up; each hit
votes for a diagonal = reference position - read offset. *Choose:* the diagonal with the most votes is the locus; a
second locus with nearly as many votes lowers the mapping quality (MAPQ). *Extend:* if the read matches that
diagonal with at most `max_mismatch` mismatches it is placed directly (CIGAR 100M); otherwise it is aligned with
affine gaps to the reference window +- `band` bases, which recovers indels.

**Pitfalls.** MAPQ here is a heuristic from the vote ratio, not BWA's calibrated probability. Indels near a read end
can be represented as mismatches instead (a known aligner bias that indel realignment addresses). Reads that do not
fit (adapters, contamination) stay unmapped: trim first. Pure Python: practical up to a few Mb of reference.

**On the demo data.** 4,500 simulated 100 bp reads (15x) from the diploid synthetic genome with SNVs, indels and a
segmental duplication; the true origin is in each read name, so the placement accuracy is measured exactly.""",
    input_kind="bundle", run=_map_run, demo=_map_demo,
    input_help="Two files (or one .zip): a reference FASTA (.fa/.fasta) and a FASTQ of reads (.fq/.fastq).",
    params=[
        Param("k", "Seed length k", "int", 13, "Length of the exact-match seeds. Short seeds are sensitive but hit "
              "repeats; long seeds are specific but miss reads with many differences.", 9, 25, 1, unit="bp"),
        Param("step", "Seed step", "int", 4, "Take a seed every this many bases along the read (1 = every "
              "position; slower).", 1, 20, 1, unit="bp"),
        Param("max_mismatch", "Max ungapped mismatches", "int", 6, "Reads with at most this many mismatches on the "
              "seed diagonal are placed without gapped alignment.", 0, 20, 1),
        Param("band", "Band width", "int", 12, "Extra reference bases on each side for gapped alignment: the "
              "largest indel that can be found.", 2, 60, 1, unit="bp"),
        Param("min_identity", "Minimum identity", "float", 0.85, "Reads aligning with lower identity are reported "
              "unmapped.", 0.5, 1.0, 0.01),
    ],
    references=["Li H, Durbin R. (2009) Fast and accurate short read alignment with Burrows-Wheeler transform. "
                "Bioinformatics 25:1754-1760.",
                "Langmead B, Salzberg SL. (2012) Fast gapped-read alignment with Bowtie 2. Nat Methods 9:357-359.",
                "Li H et al. (2009) The Sequence Alignment/Map format and SAMtools. Bioinformatics 25:2078-2079."],
    tags=["BWA", "SAM", "mapping", "MAPQ", "k-mer index"],
))
