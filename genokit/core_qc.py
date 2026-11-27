"""FASTQ quality control and trimming (FastQC- and cutadapt-style), vectorised with numpy.

Reads of different lengths are padded into a matrix (base code 4 = N / padding, quality -1 = padding).
"""
from __future__ import annotations

import numpy as np

from .core_seq import encode, kmer_matrix_codes, kmer_to_str
from .formats_seq import Reads

ADAPTERS = {  # public adapter sequences used by sequencing QC tools
    "Illumina TruSeq": "AGATCGGAAGAGC",
    "Nextera": "CTGTCTCTTATACACATCT",
    "Small RNA 3'": "TGGAATTCTCGG",
    "PolyA": "AAAAAAAAAAAAAAAAAAAA",
}


def to_matrix(reads: Reads) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(bases n x Lmax uint8, quals n x Lmax int16 with -1 padding, lengths)."""
    lens = np.array([len(s) for s in reads.seqs], int)
    L = int(lens.max()) if len(lens) else 0
    B = np.full((len(lens), L), 4, np.uint8)
    Q = np.full((len(lens), L), -1, np.int16)
    if not len(lens):
        return B, Q, lens
    if (lens == L).all():  # fast path: one long string
        B[:] = encode("".join(reads.seqs)).reshape(-1, L)
        Q[:] = (np.frombuffer("".join(reads.quals).encode(), np.uint8).astype(np.int16) - 33).reshape(-1, L)
    else:
        for i, (s, q) in enumerate(zip(reads.seqs, reads.quals)):
            B[i, :len(s)] = encode(s)
            Q[i, :len(q)] = np.frombuffer(q.encode(), np.uint8).astype(np.int16) - 33
    return B, Q, lens


def per_position_quality(Q: np.ndarray) -> dict:
    """Mean and quartiles of the Phred score at each read position (padding ignored)."""
    q = np.where(Q >= 0, Q, np.nan).astype(float)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return {"mean": np.nanmean(q, 0), "q25": np.nanpercentile(q, 25, 0), "median": np.nanmedian(q, 0),
                    "q75": np.nanpercentile(q, 75, 0), "q10": np.nanpercentile(q, 10, 0)}


def adapter_positions(B: np.ndarray, adapter: str, min_overlap: int = 3, max_error_rate: float = 0.1) -> np.ndarray:
    """First read position where the adapter starts (allowing mismatches; partial adapters at the 3' end down to
    `min_overlap` bases), or -1. Like cutadapt's 3' adapter search without indels."""
    n, L = B.shape
    A = encode(adapter)
    la = len(A)
    out = np.full(n, -1, int)
    todo = np.ones(n, bool)
    for i in range(0, L - min_overlap + 1):
        ov = min(la, L - i)
        seg = B[todo, i:i + ov]
        valid = seg != 4  # padding / N beyond the read end does not count as overlap
        olen = valid.sum(1)
        mm = ((seg != A[:ov]) & valid).sum(1)
        ok = (olen >= min_overlap) & (mm <= np.floor(max_error_rate * olen)) & (seg[:, 0] != 4)
        if ok.any():
            idx = np.nonzero(todo)[0][ok]
            out[idx] = i
            todo[idx] = False
        if not todo.any():
            break
    return out


def adapter_content(B: np.ndarray, adapter: str, kmer: int = 12) -> np.ndarray:
    """FastQC-style adapter content: cumulative % of reads containing the adapter's first `kmer` bases at or before
    each position (exact match)."""
    n, L = B.shape
    if n == 0 or L < kmer:
        return np.zeros(L)
    codes = kmer_matrix_codes(B, kmer)
    target = kmer_matrix_codes(encode(adapter[:kmer])[None, :], kmer)[0, 0]
    hit = codes == target
    first = np.where(hit.any(1), hit.argmax(1), L)
    cum = np.array([(first <= i).mean() * 100 for i in range(L)])
    return cum


def overrepresented_kmers(B: np.ndarray, k: int = 8, top: int = 10) -> list[tuple[str, int, float]]:
    """k-mers most enriched over the count expected from base composition: (k-mer, count, observed/expected)."""
    codes = kmer_matrix_codes(B, k)
    c = codes[codes >= 0]
    if not len(c):
        return []
    u, cnt = np.unique(c, return_counts=True)
    base = np.bincount(B[B < 4], minlength=4) / max((B < 4).sum(), 1)
    digits = (u[:, None] >> (2 * np.arange(k - 1, -1, -1))) & 3
    expected = len(c) * np.prod(base[digits], axis=1)
    ratio = cnt / np.maximum(expected, 1e-9)
    order = np.argsort(-(ratio * np.log1p(cnt)))[:top]
    return [(kmer_to_str(u[i], k), int(cnt[i]), float(ratio[i])) for i in order]


def duplication_fraction(reads: Reads, prefix: int = 50) -> float:
    """Fraction of reads whose first `prefix` bases repeat an earlier read (FastQC-style, sequence based)."""
    if not len(reads):
        return float("nan")
    keys = {s[:prefix] for s in reads.seqs}
    return 1 - len(keys) / len(reads)


def quality_trim_points(Q: np.ndarray, lens: np.ndarray, cutoff: int) -> np.ndarray:
    """3' quality trimming as in BWA / cutadapt: subtract `cutoff` from each quality, sum from every position to the
    read end, cut where that sum is minimal (only when it is negative). Returns the new length of each read."""
    n, L = Q.shape
    out = lens.copy()
    if L == 0:
        return out
    q = np.where(Q >= 0, Q.astype(int) - cutoff, 0)
    rev_cum = np.cumsum(q[:, ::-1], axis=1)[:, ::-1]  # sum from position i to the end
    mins = rev_cum.min(1)
    arg = rev_cum.argmin(1)
    trim = mins < 0
    out[trim] = arg[trim]
    return np.minimum(out, lens)


def trim_reads(reads: Reads, adapter: str = "AGATCGGAAGAGC", quality_cutoff: int = 20, min_length: int = 30,
               min_overlap: int = 3, max_error_rate: float = 0.1, trim_n: bool = True):
    """Adapter then quality trimming; drops reads shorter than `min_length`. Returns (trimmed Reads, report dict)."""
    B, Q, lens = to_matrix(reads)
    ad = adapter_positions(B, adapter, min_overlap, max_error_rate) if adapter else np.full(len(lens), -1)
    new_len = np.where(ad >= 0, ad, lens)
    Q2 = Q.copy()
    Q2[np.arange(Q.shape[1])[None, :] >= new_len[:, None]] = -1
    if quality_cutoff > 0:
        new_len = np.minimum(new_len, quality_trim_points(Q2, new_len, quality_cutoff))
    out = Reads()
    for i, (nm, s, q) in enumerate(zip(reads.names, reads.seqs, reads.quals)):
        L = int(new_len[i])
        s, q = s[:L], q[:L]
        if trim_n:
            j = len(s)
            while j and s[j - 1] == "N":
                j -= 1
            s, q = s[:j], q[:j]
        if len(s) >= min_length:
            out.append(nm, s, q)
    rep = {"adapter_at": ad, "new_len": new_len, "kept": len(out), "n": len(reads),
           "bases_in": int(lens.sum()), "bases_out": sum(len(s) for s in out.seqs)}
    return out, rep
