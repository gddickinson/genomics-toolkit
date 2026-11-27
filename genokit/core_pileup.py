"""Pileup: stack aligned reads (SAM records) on the reference to get, at every position, the observed bases with their
qualities and strands, the read depth and the indels seen. Germline and somatic callers and coverage tools use this.

Reads are skipped if unmapped, secondary/supplementary, below `min_mapq`, or flagged duplicate (if `skip_dups`).
Bases below `min_bq` are dropped from the base observations (but still count for depth).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .core_seq import encode
from .core_variants import normalize
from .formats_aln import FLAG_DUPLICATE, FLAG_SECONDARY, FLAG_SUPPLEMENTARY, Sam


@dataclass
class Pileup:
    contigs: dict[str, int]
    obs: dict[str, dict] = field(default_factory=dict)  # chrom -> {"pos", "base", "qual", "rev"} arrays
    depth: dict[str, np.ndarray] = field(default_factory=dict)  # reads spanning each position (deletions included)
    indels: dict[tuple, list] = field(default_factory=dict)  # (chrom, pos1, ref, alt) -> [n_fwd, n_rev]
    n_reads: int = 0
    n_skipped: int = 0

    def counts(self, chrom: str) -> np.ndarray:
        """(L, 4) count of A, C, G, T observations per position."""
        o = self.obs[chrom]
        out = np.zeros((self.contigs[chrom], 4), np.int64)
        ok = o["base"] < 4
        np.add.at(out, (o["pos"][ok], o["base"][ok]), 1)
        return out

    def strand_counts(self, chrom: str) -> np.ndarray:
        """(L, 4, 2) base counts split by strand (0 = forward, 1 = reverse)."""
        o = self.obs[chrom]
        out = np.zeros((self.contigs[chrom], 4, 2), np.int64)
        ok = o["base"] < 4
        np.add.at(out, (o["pos"][ok], o["base"][ok], o["rev"][ok].astype(int)), 1)
        return out


def build_pileup(sam: Sam, ref: dict[str, str], min_mapq: int = 20, min_bq: int = 13,
                 skip_dups: bool = True) -> Pileup:
    contigs = {c: len(s) for c, s in ref.items()}
    pile = Pileup(contigs)
    parts = {c: ([], [], [], []) for c in contigs}
    diff = {c: np.zeros(L + 1, np.int64) for c, L in contigs.items()}
    bad_flags = FLAG_SECONDARY | FLAG_SUPPLEMENTARY | (FLAG_DUPLICATE if skip_dups else 0)
    for r in sam.records:
        if not r.mapped or r.flag & bad_flags or r.mapq < min_mapq or r.rname not in contigs:
            pile.n_skipped += 1
            continue
        pile.n_reads += 1
        seq = encode(r.seq)
        qual = np.frombuffer(r.qual.encode(), np.uint8).astype(np.int16) - 33 if r.qual != "*" else \
            np.full(len(seq), 30, np.int16)
        rp, qp = r.pos, 0
        rs, qs = [], []
        rseq = ref[r.rname]
        ops = r.ops()
        start = rp
        for k, (n, op) in enumerate(ops):
            if op in "M=X":
                rs.append(np.arange(rp, rp + n))
                qs.append(np.arange(qp, qp + n))
                rp += n
                qp += n
            elif op == "I":
                if 0 < k < len(ops) - 1 and rp > 0:
                    key = normalize(rseq, rp, rseq[rp - 1], rseq[rp - 1] + r.seq[qp:qp + n])
                    pile.indels.setdefault((r.rname, *key), [0, 0])[int(r.reverse)] += 1
                qp += n
            elif op in "DN":
                if op == "D" and rp > 0 and 0 < k < len(ops) - 1:
                    key = normalize(rseq, rp, rseq[rp - 1:rp + n], rseq[rp - 1])
                    pile.indels.setdefault((r.rname, *key), [0, 0])[int(r.reverse)] += 1
                rp += n
            elif op == "S":
                qp += n
        end = min(rp, contigs[r.rname])
        diff[r.rname][start] += 1
        diff[r.rname][end] -= 1
        if rs:
            rpos = np.concatenate(rs)
            qpos = np.concatenate(qs)
            keep = (qual[qpos] >= min_bq) & (rpos < contigs[r.rname])
            p = parts[r.rname]
            p[0].append(rpos[keep])
            p[1].append(seq[qpos[keep]])
            p[2].append(qual[qpos[keep]])
            p[3].append(np.full(int(keep.sum()), r.reverse))
    for c in contigs:
        p = parts[c]
        if p[0]:
            pile.obs[c] = {"pos": np.concatenate(p[0]), "base": np.concatenate(p[1]),
                           "qual": np.concatenate(p[2]), "rev": np.concatenate(p[3])}
        else:
            pile.obs[c] = {"pos": np.zeros(0, int), "base": np.zeros(0, np.uint8), "qual": np.zeros(0, np.int16),
                           "rev": np.zeros(0, bool)}
        pile.depth[c] = np.cumsum(diff[c])[:-1]
    return pile
