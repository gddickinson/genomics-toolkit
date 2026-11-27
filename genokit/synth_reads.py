"""Simulated Illumina-like single-end reads from a synthetic Genome, with their TRUE alignments.

Each read is drawn from one haplotype (so heterozygous variants appear in about half the reads), gets a position-
dependent Phred quality profile (high at the 5' end, falling towards the 3' end), sequencing errors drawn from those
qualities, optional adapter read-through, optional PCR duplicates and, for tumour samples, somatic mutations present in
a fraction purity x cancer-cell-fraction of the reads that carry that haplotype.
Read names follow wgsim style: <contig>_<1-based start>_<strand>_<index>, so mapping accuracy can be scored.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .core_seq import encode, revcomp
from .formats_aln import Sam, SamRecord
from .formats_seq import Reads
from .synth_genome import Genome

ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"  # Illumina TruSeq read-1 adapter start (a public, standard sequence)
_LUT = np.frombuffer(b"ACGTN", dtype=np.uint8)


@dataclass
class Somatic:
    """One somatic SNV: 0-based ref position, ALT base, the haplotype it arose on, its cancer cell fraction."""
    chrom: str
    pos: int
    ref: str
    alt: str
    hap: int
    ccf: float = 1.0


def quality_matrix(rng, n: int, L: int, q_start: float = 37, q_end: float = 26, bad_frac: float = 0.05) -> np.ndarray:
    """Phred qualities in read orientation: a quadratic decline along the read plus per-read and per-base noise;
    a fraction of reads gets a steep low-quality tail (as from a failing cluster)."""
    x = np.arange(L) / max(L - 1, 1)
    mean = q_start - (q_start - q_end) * x ** 2
    q = mean[None, :] + rng.normal(0, 2.0, (n, 1)) + rng.normal(0, 2.5, (n, L))
    bad = rng.random(n) < bad_frac
    q[bad] -= 22 * x[None, :] ** 1.5
    return np.clip(np.round(q), 2, 41).astype(np.int16)


def _cigar(m: np.ndarray) -> tuple[int, str]:
    """CIGAR and 0-based ref start for a read whose bases map to ref positions m (-1 = inserted base)."""
    ops, i, n = [], 0, len(m)
    while i < n and m[i] < 0:
        i += 1
    lead = i
    j = n
    while j > i and m[j - 1] < 0:
        j -= 1
    if lead:
        ops.append([lead, "S"])
    prev = None
    for k in range(i, j):
        if m[k] < 0:
            op = "I"
        else:
            if prev is not None and m[k] > prev + 1:
                ops.append([int(m[k] - prev - 1), "D"])
            op = "M"
            prev = m[k]
        if ops and ops[-1][1] == op:
            ops[-1][0] += 1
        else:
            ops.append([1, op])
    if n - j:
        ops.append([n - j, "S"])
    return int(m[i]) if i < n else 0, "".join(f"{a}{b}" for a, b in ops)


def simulate(g: Genome, coverage: float = 20, read_len: int = 100, seed: int = 5, adapter_frac: float = 0.0,
             dup_frac: float = 0.0, n_frac: float = 1.0, somatic: list[Somatic] | None = None, purity: float = 1.0,
             q_start: float = 37, q_end: float = 26, bad_frac: float = 0.05,
             contigs: list[str] | None = None) -> tuple[Reads, Sam, dict]:
    """Simulate reads. Returns (FASTQ reads, SAM of true alignments, truth dict with adapter starts per read)."""
    rng = np.random.default_rng(seed)
    contigs = contigs or list(g.ref)
    lens = np.array([len(g.ref[c]) for c in contigs], float)
    n = int(round(coverage * lens.sum() / read_len))
    which = rng.choice(len(contigs), size=n, p=lens / lens.sum())
    hap = rng.integers(0, 2, n)
    rev = rng.random(n) < 0.5
    qual = quality_matrix(rng, n, read_len, q_start, q_end, bad_frac)  # read orientation
    fwd = np.zeros((n, read_len), np.uint8)
    starts = np.zeros(n, np.int64)
    maps = [None] * n
    for ci, c in enumerate(contigs):
        for h in (0, 1):
            idx = np.nonzero((which == ci) & (hap == h))[0]
            if not len(idx):
                continue
            hs = encode(g.haps[c][h])
            st = rng.integers(0, len(hs) - read_len + 1, len(idx))
            starts[idx] = st
            fwd[idx] = hs[st[:, None] + np.arange(read_len)]
            hm = g.hapmap[c][h]
            for k, s in zip(idx, st):
                maps[k] = hm[s:s + read_len]
    # somatic mutations: present in a fraction purity * ccf of reads from the carrying haplotype
    for m in somatic or []:
        ci = contigs.index(m.chrom) if m.chrom in contigs else -1
        if ci < 0:
            continue
        cand = np.nonzero((which == ci) & (hap == m.hap))[0]
        for k in cand:
            hit = np.nonzero(maps[k] == m.pos)[0]
            if len(hit) and rng.random() < purity * m.ccf:
                fwd[k, hit[0]] = "ACGT".index(m.alt)
    # PCR duplicates: copy the template of earlier reads (same start, strand and haplotype), new errors
    if dup_frac > 0:
        nd = int(dup_frac * n)
        src = rng.choice(n - nd, size=nd)
        dst = np.arange(n - nd, n)
        for arr in (which, hap, rev, starts, fwd):
            arr[dst] = arr[src]
        for d, s in zip(dst, src):
            maps[d] = maps[s]
    # sequencing errors from the qualities (in read orientation), N calls at the lowest qualities
    q_fwd = np.where(rev[:, None], qual[:, ::-1], qual)
    err = rng.random((n, read_len)) < 10 ** (-q_fwd / 10)
    shift = rng.integers(1, 4, (n, read_len)).astype(np.uint8)
    fwd = np.where(err, (fwd + shift) % 4, fwd).astype(np.uint8)
    fwd[(q_fwd <= 3) & (rng.random((n, read_len)) < n_frac)] = 4
    # adapter read-through: the fragment is shorter than the read, so the 3' end of the READ is adapter
    adapter_at = np.full(n, -1)
    reads, recs = Reads(), []
    seq_rows = _LUT[fwd].tobytes().decode()
    for k in range(n):
        c = contigs[which[k]]
        s = seq_rows[k * read_len:(k + 1) * read_len]
        q = qual[k]
        pos, cig = _cigar(maps[k])
        rs = revcomp(s) if rev[k] else s
        if adapter_frac and rng.random() < adapter_frac:
            ins = int(rng.integers(read_len // 3, read_len - 8))
            tail = (ADAPTER + "".join(rng.choice(list("ACGT"), read_len)))[:read_len - ins]
            rs = rs[:ins] + tail
            adapter_at[k] = ins
        name = f"{c}_{pos + 1}_{'-' if rev[k] else '+'}_{k}"
        qs = (q + 33).astype(np.uint8).tobytes().decode()
        reads.append(name, rs, qs)
        if adapter_at[k] < 0:
            recs.append(SamRecord(name, 16 if rev[k] else 0, c, pos, 60, cig, s, qs[::-1] if rev[k] else qs))
    sam = Sam({c: len(g.ref[c]) for c in g.ref}, recs)
    return reads, sam, {"adapter_at": adapter_at, "n_dups": int(dup_frac * n), "n": n}
