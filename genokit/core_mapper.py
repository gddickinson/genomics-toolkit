"""A small seed-and-extend short-read mapper (teaching scale: genomes up to a few Mb).

1. Index: every k-mer of the reference (both contigs joined, 2-bit packed) sorted with its position.
2. Seed: k-mers taken every `step` bases from each read and its reverse complement are looked up; each hit votes for
   a diagonal (reference position - read offset). Seeds with more than `max_occ` hits (repeats) are ignored.
3. Choose: the diagonal with most votes wins; a second locus with nearly as many votes lowers the MAPQ.
4. Extend: if the read matches the reference on that diagonal with few mismatches, it is placed without gaps;
   otherwise it is aligned (affine-gap, 'fit' mode) to the reference window +- `band` bases, which finds indels.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .core_align import align
from .core_qc import to_matrix
from .core_seq import encode, kmer_codes, kmer_matrix_codes, revcomp
from .formats_aln import Sam, SamRecord
from .formats_seq import Reads


@dataclass
class Index:
    k: int
    codes: np.ndarray  # sorted k-mer codes
    pos: np.ndarray  # global position of each code
    names: list[str]
    offsets: np.ndarray  # global start of each contig
    lengths: np.ndarray
    seq: str  # contigs joined


def build_index(ref: dict[str, str], k: int = 13) -> Index:
    names = list(ref)
    lengths = np.array([len(ref[n]) for n in names])
    offsets = np.concatenate([[0], np.cumsum(lengths)[:-1]])
    seq = "".join(ref[n] for n in names)
    codes, valid = kmer_codes(encode(seq), k)
    gpos = np.arange(len(codes))
    # drop k-mers that span a contig junction
    for o, L in zip(offsets[1:], lengths[1:]):
        valid[max(0, o - k + 1):o] = False
    codes, gpos = codes[valid], gpos[valid]
    order = np.argsort(codes, kind="stable")
    return Index(k, codes[order], gpos[order], names, offsets, lengths, seq)


def _locate(idx: Index, gpos: int) -> tuple[int, int]:
    ci = int(np.searchsorted(idx.offsets, gpos, side="right") - 1)
    return ci, gpos - int(idx.offsets[ci])


def seed_votes(idx: Index, B: np.ndarray, step: int, max_occ: int):
    """All seed hits as (read, strand, diagonal) arrays; strand 1 = reverse complement of the read."""
    k = idx.k
    out_r, out_s, out_d = [], [], []
    rc = np.where(B < 4, 3 - B, 4)[:, ::-1]
    for strand, M in ((0, B), (1, rc)):
        codes = kmer_matrix_codes(M, k)[:, ::step]
        offs = np.arange(0, codes.shape[1] * step, step)
        rows = np.repeat(np.arange(M.shape[0]), codes.shape[1])
        off = np.tile(offs, M.shape[0])
        c = codes.ravel()
        ok = c >= 0
        rows, off, c = rows[ok], off[ok], c[ok]
        lo = np.searchsorted(idx.codes, c, "left")
        hi = np.searchsorted(idx.codes, c, "right")
        n = hi - lo
        keep = (n > 0) & (n <= max_occ)
        rows, off, lo, n = rows[keep], off[keep], lo[keep], n[keep]
        rep = np.repeat(np.arange(len(n)), n)
        within = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        hits = idx.pos[lo[rep] + within]
        out_r.append(rows[rep])
        out_s.append(np.full(len(rep), strand))
        out_d.append(hits - off[rep])
    return np.concatenate(out_r), np.concatenate(out_s), np.concatenate(out_d)


def map_reads(ref: dict[str, str], reads: Reads, k: int = 13, step: int = 4, max_occ: int = 50, band: int = 12,
              max_mismatch: int = 6, min_identity: float = 0.85, match: int = 2, mismatch: int = -4,
              gap_open: int = 6, gap_extend: int = 1) -> tuple[Sam, dict]:
    """Map single-end reads. Returns (SAM with one primary record per read, stats dict)."""
    if not len(reads):
        raise ValueError("no reads to map")
    idx = build_index(ref, k)
    B, _, lens = to_matrix(reads)
    r, s, d = seed_votes(idx, B, step, max_occ)
    order = np.lexsort((d, s, r))
    r, s, d = r[order], s[order], d[order]
    starts = np.searchsorted(r, np.arange(len(reads)), "left")
    ends = np.searchsorted(r, np.arange(len(reads)), "right")
    stats = {"gapped": 0, "ungapped": 0, "unmapped": 0, "multi": 0}
    recs = []
    for i in range(len(reads)):
        name, seq, qual = reads.names[i], reads.seqs[i], reads.quals[i]
        rec = None
        if ends[i] > starts[i]:
            ss, ds = s[starts[i]:ends[i]], d[starts[i]:ends[i]]
            strand, diag, votes, second = _best_locus(ss, ds)
            q = revcomp(seq) if strand else seq
            ql = qual[::-1] if strand else qual
            rec = _extend(idx, name, q, ql, strand, diag, band, max_mismatch, min_identity,
                          (match, mismatch, gap_open, gap_extend), stats)
            if rec is not None:
                rec.mapq = 0 if second >= votes else int(min(60, round(60 * (1 - second / votes) ** 2)))
                stats["multi"] += rec.mapq == 0
        if rec is None:
            stats["unmapped"] += 1
            rec = SamRecord(name, 4, "*", -1, 0, "*", seq, qual)
        recs.append(rec)
    return Sam({n: len(ref[n]) for n in idx.names}, recs), stats


def _best_locus(ss: np.ndarray, ds: np.ndarray) -> tuple[int, int, int, int]:
    """Pick the locus with most seed votes. Diagonals within +-8 bp (small indels) count as one locus.
    Returns (strand, diagonal, votes, votes of the best other locus)."""
    key = ss.astype(np.int64) * (1 << 40) + ds // 8
    uk, cnt = np.unique(key, return_counts=True)
    pooled = cnt.copy()  # add the neighbouring buckets of the same strand
    same_l = np.r_[False, (uk[1:] - uk[:-1]) == 1]
    same_r = np.r_[(uk[1:] - uk[:-1]) == 1, False]
    pooled[same_l] += cnt[np.nonzero(same_l)[0] - 1]
    pooled[same_r] += cnt[np.nonzero(same_r)[0] + 1]
    j = int(np.argmax(pooled))
    other = np.abs(uk - uk[j]) > 1
    second = int(pooled[other].max()) if other.any() else 0
    strand = int((uk[j] + (1 << 39)) >> 40)
    sel = (ss == strand) & (np.abs(ds // 8 - (uk[j] - (strand << 40))) <= 1)
    vals, c = np.unique(ds[sel], return_counts=True)
    return strand, int(vals[np.argmax(c)]), int(pooled[j]), second


def _extend(idx, name, q, ql, strand, diag, band, max_mm, min_id, scoring, stats):
    L = len(q)
    lo = max(0, diag)
    ci, cpos = _locate(idx, min(max(diag, 0), len(idx.seq) - 1))
    c_start = int(idx.offsets[ci])
    c_end = c_start + int(idx.lengths[ci])
    flag = 16 if strand else 0
    if diag >= c_start and diag + L <= c_end:
        window = idx.seq[diag:diag + L]
        mm = sum(a != b for a, b in zip(q, window) if a != "N")
        if mm <= max_mm:
            stats["ungapped"] += 1
            return SamRecord(name, flag, idx.names[ci], diag - c_start, 60, f"{L}M", q, ql, [f"NM:i:{mm}"])
    lo = max(c_start, diag - band)
    hi = min(c_end, diag + L + band)
    if hi - lo < L // 2:
        return None
    m, x, go, ge = scoring
    aln = align(q, idx.seq[lo:hi], mode="fit", match=m, mismatch=x, gap_open=go, gap_extend=ge)
    if aln.identity < min_id:
        return None
    stats["gapped"] += 1
    nm = sum(a != b for a, b in zip(aln.a_aln, aln.b_aln))
    return SamRecord(name, flag, idx.names[ci], lo + aln.b_start - c_start, 60, aln.cigar, q, ql, [f"NM:i:{nm}"])


def placement_accuracy(sam: Sam, tol: int = 5) -> float:
    """Fraction of reads placed within `tol` bp of the true start encoded in wgsim-style names
    (<contig>_<1-based start>_<strand>_<n>); NaN if names do not carry positions."""
    ok = tot = 0
    for rec in sam.records:
        parts = rec.qname.rsplit("_", 3)
        if len(parts) != 4 or not parts[1].isdigit():
            continue
        tot += 1
        ok += rec.mapped and rec.rname == parts[0] and abs(rec.pos + 1 - int(parts[1])) <= tol
    return ok / tot if tot else float("nan")
