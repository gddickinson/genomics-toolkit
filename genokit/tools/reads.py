"""Reads & QC: FASTQ quality control (FastQC-style report) and adapter / quality trimming (cutadapt-style)."""
from __future__ import annotations

from functools import cache

import numpy as np

from .. import core_qc
from ..core_seq import gc_fraction
from ..core_util import split_truth
from ..formats_seq import write_fastq
from ..registry import Param, Tool, register
from ..results import Result

AREA = "Reads & QC"
FASTQ_HELP = ("A FASTQ file (.fastq / .fq, optionally .gz): four lines per read (@name, bases, +, Phred+33 "
              "qualities). Single-end or one mate of a pair.")


@cache
def _demo_cached(seed=11):
    from ..synth_genome import demo_genome
    from ..synth_reads import simulate
    g = demo_genome()
    reads, _, truth = simulate(g, coverage=12, read_len=100, seed=seed, adapter_frac=0.12, dup_frac=0.05,
                               bad_frac=0.08)
    return reads, truth


def _demo():
    reads, truth = _demo_cached()
    return {"reads": reads, "truth": truth}


# ---- QC ----------------------------------------------------------------------------------------------------------
def _qc_run(data, adapter, kmer):
    reads, truth = split_truth(data, "reads")
    if not len(reads):
        raise ValueError("the FASTQ file contains no reads")
    B, Q, lens = core_qc.to_matrix(reads)
    pq = core_qc.per_position_quality(Q)
    x = list(range(1, B.shape[1] + 1))
    gc = np.array([gc_fraction(s) for s in reads.seqs]) * 100
    mean_q = np.array([q[q >= 0].mean() if (q >= 0).any() else 0 for q in Q])
    n_rate = ((B == 4) & (Q >= 0)).sum(0) / np.maximum((Q >= 0).sum(0), 1) * 100
    res = Result(title="FASTQ quality control")
    res.metric("Reads", len(reads), help="Number of records in the FASTQ file.")
    res.metric("Mean length", float(lens.mean()), "bp", help="Average read length (after any upstream trimming).")
    res.metric("Mean quality", float(mean_q.mean()), "Phred",
               help="Average base quality. Phred Q = -10 log10(error probability): Q20 = 1 % error, Q30 = 0.1 %.")
    res.metric("Bases >= Q30", float((Q >= 30).sum() / max((Q >= 0).sum(), 1) * 100), "%",
               help="Share of bases with at most a 1-in-1000 error probability; a common run-level pass metric.")
    res.metric("GC content", float(np.nanmean(gc)), "%", help="Mean fraction of G + C bases per read.")
    res.metric("Duplicate reads", core_qc.duplication_fraction(reads) * 100, "%",
               help="Reads whose first 50 bases repeat another read: PCR duplicates or very high coverage.")
    ac = {name: core_qc.adapter_content(B, seq) for name, seq in core_qc.ADAPTERS.items()}
    adapter_seq = core_qc.ADAPTERS.get(adapter, adapter)
    found = core_qc.adapter_positions(B, adapter_seq, min_overlap=8, max_error_rate=0.1)
    res.metric("Reads with adapter", float((found >= 0).mean() * 100), "%",
               help="Reads containing at least 8 bases of the chosen adapter at their 3' end (cutadapt-style search, "
                    "10 % mismatches allowed): the insert was shorter than the read.")
    if truth is not None:
        at = truth["adapter_at"]
        detectable = (at >= 0) & (at <= lens - 8)
        res.metric("Adapter recall (truth)", float(((found >= 0) & detectable).sum() / max(detectable.sum(), 1)),
                   help="Synthetic truth: fraction of reads with >= 8 adapter bases in which the adapter was found.")
        res.metric("Adapter position exact", float((found[detectable] == at[detectable]).mean()),
                   help="Synthetic truth: fraction of those reads where the adapter start was located exactly.")
    res.plot("Per-position base quality", [
        {"name": "10th percentile", "x": x, "y": pq["q10"], "kind": "line", "dash": True},
        {"name": "lower quartile", "x": x, "y": pq["q25"], "kind": "line", "width": 1},
        {"name": "mean", "x": x, "y": pq["mean"], "kind": "line"},
        {"name": "upper quartile", "x": x, "y": pq["q75"], "kind": "line", "width": 1},
        {"name": "Q20", "x": [1, x[-1]], "y": [20, 20], "kind": "line", "width": 1, "color": "#8a93a8"},
        {"name": "Q30", "x": [1, x[-1]], "y": [30, 30], "kind": "line", "width": 1, "color": "#c6d4ee"}],
        "position in read (bp)", "Phred quality",
        "Quality usually falls towards the 3' end; trim where the lower quartile drops below ~Q20.")
    h, e = np.histogram(gc[np.isfinite(gc)], bins=np.arange(0, 101, 2))
    mu, sd = np.nanmean(gc), np.nanstd(gc)
    centres = (e[:-1] + e[1:]) / 2
    normal = len(gc) * 2 * np.exp(-0.5 * ((centres - mu) / max(sd, 1e-6)) ** 2) / (max(sd, 1e-6) * np.sqrt(2 * np.pi))
    res.plot("Per-read GC content", [
        {"name": "observed", "x": centres, "y": h, "kind": "bar"},
        {"name": "normal fit", "x": centres, "y": normal, "kind": "line"}], "GC (%)", "reads",
        "A single smooth peak is expected from one genome; extra peaks suggest contamination or adapter dimers.")
    res.plot("Adapter content (FastQC style)", [
        {"name": n, "x": x, "y": v, "kind": "line"} for n, v in ac.items()], "position in read (bp)",
        "% reads with adapter so far", "Cumulative share of reads in which the adapter's first 12 bases have "
        "appeared by each position. Rising curves mean the reads need adapter trimming.")
    res.plot("N calls per position", [{"name": "% N", "x": x, "y": n_rate, "kind": "line"}],
             "position in read (bp)", "% bases called N", "No-calls cluster where quality collapses.")
    lh = np.bincount(lens)
    res.plot("Read length distribution", [{"x": list(range(len(lh))), "y": lh, "kind": "bar"}], "length (bp)",
             "reads")
    over = core_qc.overrepresented_kmers(B, kmer)
    res.table("Overrepresented k-mers", ["k-mer", "count", "observed / expected"],
              [[k, c, round(r, 1)] for k, c, r in over],
              caption="Ratio of the observed count to that expected from base composition. Adapter fragments and "
                      "poly-A runs float to the top.")
    low = int(np.argmax(pq["q25"] < 20)) + 1 if (pq["q25"] < 20).any() else None
    res.note(f"**Reading this report.** Mean quality {mean_q.mean():.1f}; "
             + (f"the lower quartile first drops below Q20 at position {low}, so 3' quality trimming is advised. "
                if low else "the lower quartile stays above Q20 along the whole read. ")
             + f"{(found >= 0).mean() * 100:.1f} % of reads contain {adapter} adapter sequence: "
             + ("trim it before alignment (fastq_trim)." if (found >= 0).mean() > 0.01
                else "no adapter trimming needed."))
    return res


register(Tool(
    id="fastq_qc", title="FASTQ quality control", area=AREA, level="routine",
    summary="FastQC-style report: per-position quality, GC, N rate, length, duplicates, adapters and "
            "overrepresented k-mers.",
    help="""**What it does.** Summarises a FASTQ file the way FastQC does: base quality along the read, the GC content
of each read, no-call (N) rate, read lengths, sequence duplication, adapter content and over-represented k-mers.

**When to use it.** First thing after receiving sequencing data, and again after trimming. It answers: is the run
good, do the reads need trimming, is there contamination or adapter read-through?

**How it works.** Every base has a Phred quality Q = -10 log10(P_error), stored as one ASCII character
(chr(Q + 33)). Q20 means a 1 in 100 chance the base is wrong, Q30 1 in 1000. Quality is summarised per read position
(mean and quartiles). Adapter read-through happens when the DNA fragment is shorter than the read: the sequencer runs
off the end of the insert into the adapter, so the read's 3' end is adapter sequence. Adapters are found by matching
the adapter's start to the read (cutadapt-style, 10 % mismatches allowed, at least 8 bases). Over-represented k-mers
are those far more frequent than expected from base composition alone.

**Pitfalls.** Duplication looks high for amplicon panels and very deep sequencing even without PCR problems.
Quality encodings other than Phred+33 (very old Illumina data) will be misread. GC 'normal fit' assumes one genome.

**On the demo data.** 3,600 simulated 100 bp reads from the 30 kb synthetic genome: quality falls along each read,
8 % of reads have a failing tail, 12 % carry TruSeq adapter read-through and 5 % are PCR duplicates. The adapter
recall tile checks the detector against the known adapter positions.""",
    input_kind="fastq", run=_qc_run, demo=_demo, input_help=FASTQ_HELP,
    params=[
        Param("adapter", "Adapter", "choice", "Illumina TruSeq",
              "Which adapter to count reads for (the plot always shows all four common adapters).",
              choices=list(core_qc.ADAPTERS)),
        Param("kmer", "k-mer length", "int", 8, "Length of the k-mers tested for over-representation (FastQC uses 7).",
              5, 12, 1, unit="bp"),
    ],
    references=["Andrews S. (2010) FastQC: a quality control tool for high throughput sequence data. Babraham "
                "Bioinformatics.",
                "Ewing B, Green P. (1998) Base-calling of automated sequencer traces using phred. II. Error "
                "probabilities. Genome Res 8:186-194.",
                "Cock PJA et al. (2010) The Sanger FASTQ file format for sequences with quality scores, and the "
                "Solexa/Illumina FASTQ variants. Nucleic Acids Res 38:1767-1771."],
    tags=["FastQC", "Phred", "quality", "adapter", "GC"],
))


# ---- trimming ----------------------------------------------------------------------------------------------------
def _trim_run(data, adapter, quality_cutoff, min_length, min_overlap, max_error_rate):
    reads, truth = split_truth(data, "reads")
    if not len(reads):
        raise ValueError("the FASTQ file contains no reads")
    seq = core_qc.ADAPTERS.get(adapter, adapter).upper()
    if adapter != "none" and not set(seq) <= set("ACGT"):
        raise ValueError("adapter must be one of the listed names, 'none', or a DNA sequence")
    out, rep = core_qc.trim_reads(reads, "" if adapter == "none" else seq, quality_cutoff, min_length,
                                  min_overlap, max_error_rate)
    B0, Q0, l0 = core_qc.to_matrix(reads)
    res = Result(title="Adapter and quality trimming")
    res.metric("Reads kept", rep["kept"], help=f"Reads at least {min_length} bp long after trimming.")
    res.metric("Reads dropped", rep["n"] - rep["kept"], help="Reads that became shorter than the minimum length.")
    res.metric("Adapter trimmed", float((rep["adapter_at"] >= 0).mean() * 100), "%",
               help="Reads in which an adapter (or its first bases at the very end) was found and removed.")
    res.metric("Bases removed", (1 - rep["bases_out"] / max(rep["bases_in"], 1)) * 100, "%",
               help="Share of all sequenced bases removed by adapter, quality and N trimming plus dropped reads.")
    if truth is not None and adapter != "none":
        at, ad = truth["adapter_at"], rep["adapter_at"]
        has = (at >= 0) & (l0 - at >= min_overlap)
        res.metric("Adapter recall (truth)", float(((ad >= 0) & has).sum() / max(has.sum(), 1)),
                   help=f"Synthetic truth: reads with >= {min_overlap} adapter bases whose adapter was found.")
        res.metric("Exact cut (truth)", float((ad[has] == at[has]).mean()) if has.any() else float("nan"),
                   help="Synthetic truth: among those reads, fraction cut at exactly the true insert end.")
        res.metric("Clean reads cut", float((ad[at < 0] >= 0).mean() * 100), "%",
                   help="Synthetic truth: adapter-free reads that were still trimmed because their last few bases "
                        "happen to match the adapter start. Raise the minimum overlap to reduce this.")
    B1, Q1, l1 = core_qc.to_matrix(out) if len(out) else (B0[:0], Q0[:0], l0[:0])
    p0, p1 = core_qc.per_position_quality(Q0), core_qc.per_position_quality(Q1)
    res.plot("Mean quality per position, before and after", [
        {"name": "before", "x": list(range(1, len(p0["mean"]) + 1)), "y": p0["mean"], "kind": "line"},
        {"name": "after", "x": list(range(1, len(p1["mean"]) + 1)), "y": p1["mean"], "kind": "line"},
        {"name": "before, lower quartile", "x": list(range(1, len(p0["q25"]) + 1)), "y": p0["q25"], "kind": "line",
         "dash": True, "width": 1},
        {"name": "after, lower quartile", "x": list(range(1, len(p1["q25"]) + 1)), "y": p1["q25"], "kind": "line",
         "dash": True, "width": 1}], "position in read (bp)", "Phred quality",
        "Trimming removes the low-quality 3' tails, lifting the lower quartile at the read ends.")
    h = np.bincount(l1, minlength=int(l0.max()) + 1) if len(l1) else np.zeros(1)
    res.plot("Read lengths after trimming", [{"x": list(range(len(h))), "y": h, "kind": "bar"}], "length (bp)",
             "reads", "Most reads stay full length; adapter read-through gives a spread of shorter inserts.")
    rows = [[n, len(s0), int(rep["adapter_at"][i]), int(rep["new_len"][i])]
            for i, (n, s0) in enumerate(zip(reads.names, reads.seqs)) if rep["adapter_at"][i] >= 0][:200]
    res.table("Reads with adapter (first 200)", ["read", "length", "adapter starts at (0-based)", "length after"],
              rows)
    res.attach("trimmed.fastq", write_fastq(out))
    res.note("Output `trimmed.fastq` is written when run from the command line or Python (`res.save(folder)`). "
             "Trim before alignment: adapter bases do not match the genome and inflate mismatches and soft-clipping.")
    return res


register(Tool(
    id="fastq_trim", title="Adapter and quality trimming", area=AREA, level="routine",
    summary="Remove 3' adapter read-through and low-quality tails (cutadapt / BWA algorithm), drop short reads.",
    help="""**What it does.** Cuts adapter sequence off the 3' end of each read, then trims low-quality bases from the
3' end, removes trailing Ns, and discards reads that end up too short.

**When to use it.** Before alignment or k-mer analysis whenever QC shows adapter content or falling quality.
Essential for short inserts (small RNA, ancient or cell-free DNA) where many reads run into the adapter.

**How it works.** *Adapter:* every read position i is tried as the adapter start; the read from i to its end must
match the adapter's first bases with at most `max_error_rate` x overlap mismatches. Partial adapters at the very end
(down to `min_overlap` bases) are accepted, as in cutadapt. *Quality:* the BWA / cutadapt rule subtracts the cutoff
from each base quality, sums from each position to the read end, and cuts where that sum is lowest, so isolated good
bases inside a bad tail do not stop the trim.

**Pitfalls.** A 3-base minimum overlap removes the last few bases of about 1 in 64 clean reads by chance (harmless,
but visible in the 'clean reads cut' tile). Very aggressive quality cutoffs (> Q30) throw away useful data; variant
callers already weight bases by quality. Paired-end reads must be trimmed together to keep mates in sync (this tool
treats one file).

**On the demo data.** The same simulated reads as the QC demo: 12 % have adapter read-through at a known position,
so the tool's cut points are scored against the truth.""",
    input_kind="fastq", run=_trim_run, demo=_demo, input_help=FASTQ_HELP,
    params=[
        Param("adapter", "Adapter", "str", "Illumina TruSeq",
              "Adapter name (Illumina TruSeq, Nextera, Small RNA 3', PolyA), a DNA sequence, or 'none'."),
        Param("quality_cutoff", "Quality cutoff", "int", 20,
              "Trim the 3' end where base qualities fall below this Phred score (0 = no quality trimming).",
              0, 40, 1, unit="Phred"),
        Param("min_length", "Minimum length", "int", 30,
              "Discard reads shorter than this after trimming (short reads map ambiguously).", 1, 500, 1, unit="bp"),
        Param("min_overlap", "Minimum adapter overlap", "int", 3,
              "Shortest partial adapter accepted at the read end. Smaller finds more read-through but also cuts "
              "random matches.", 1, 20, 1, unit="bp"),
        Param("max_error_rate", "Max adapter error rate", "float", 0.1,
              "Allowed mismatches per adapter base matched (0.1 = 1 mismatch per 10 bases).", 0, 0.3, 0.01),
    ],
    references=["Martin M. (2011) Cutadapt removes adapter sequences from high-throughput sequencing reads. "
                "EMBnet.journal 17:10-12.",
                "Li H, Durbin R. (2009) Fast and accurate short read alignment with Burrows-Wheeler transform. "
                "Bioinformatics 25:1754-1760.",
                "Bolger AM, Lohse M, Usadel B. (2014) Trimmomatic: a flexible trimmer for Illumina sequence data. "
                "Bioinformatics 30:2114-2120."],
    tags=["cutadapt", "trimming", "adapter", "quality"],
))
