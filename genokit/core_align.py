"""Pairwise alignment with affine gap penalties (Gotoh 1982), in three modes:

- global (Needleman-Wunsch): both sequences end to end;
- local (Smith-Waterman): the best-scoring pair of substrings (scores floored at 0);
- fit (semi-global): the whole query inside the target, free target overhangs (read mapping).

Three score matrices: M (a_i aligned to b_j), E (a_i against a gap), F (b_j against a gap). A gap of length L costs
gap_open + (L - 1) * gap_extend. Each row is computed with numpy: M and E come from the previous row; F needs a running
maximum along the row, F[j] = max_k<j (Ht[k] - open - (j-1-k) * extend), where Ht is the best of M and E (opening a gap
from a cell that is itself an F gap never beats extending it when open >= extend).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

NEG = -10 ** 9


@dataclass
class Alignment:
    score: int
    a_aln: str  # query with '-' for gaps
    b_aln: str  # target with '-' for gaps
    a_start: int  # 0-based start of the aligned part in a
    a_end: int
    b_start: int
    b_end: int
    cigar: str  # query-centric: M (match/mismatch), I (extra base in a), D (extra base in b), S (unaligned query)

    @property
    def identity(self) -> float:
        cols = len(self.a_aln)
        return sum(x == y for x, y in zip(self.a_aln, self.b_aln)) / cols if cols else 0.0


def _score_rows(a, b, match, mismatch):
    A = np.frombuffer(a.encode(), np.uint8)
    B = np.frombuffer(b.encode(), np.uint8)
    S = np.where(A[:, None] == B[None, :], match, mismatch).astype(np.int64)
    S[(A[:, None] == ord("N")) | (B[None, :] == ord("N"))] = 0
    return S


def align(a: str, b: str, mode: str = "global", match: int = 2, mismatch: int = -3, gap_open: int = 5,
          gap_extend: int = 2, keep: bool = False):
    """Align query `a` to target `b`. Returns an Alignment (and the H matrix when keep=True, for teaching plots)."""
    if mode not in ("global", "local", "fit"):
        raise ValueError("mode must be global, local or fit")
    if gap_extend > gap_open:
        raise ValueError("gap_extend must not exceed gap_open")
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        aln = Alignment(0, "", "", 0, 0, 0, 0, f"{n}S" if n else "")
        return (aln, np.zeros((n + 1, m + 1))) if keep else aln
    S = _score_rows(a, b, match, mismatch)
    H = np.empty((n + 1, m + 1), np.int64)
    E = np.full((n + 1, m + 1), NEG, np.int64)
    F = np.full((n + 1, m + 1), NEG, np.int64)
    M = np.full((n + 1, m + 1), NEG, np.int64)
    j = np.arange(m + 1)
    gap = lambda L: -(gap_open + (L - 1) * gap_extend)  # noqa: E731
    if mode == "global":
        H[0] = np.where(j == 0, 0, gap(np.maximum(j, 1)))
        F[0, 1:] = H[0, 1:]
    else:
        H[0] = 0
    floor = 0 if mode == "local" else NEG
    for i in range(1, n + 1):
        M[i, 1:] = H[i - 1, :-1] + S[i - 1]
        E[i] = np.maximum(H[i - 1] - gap_open, E[i - 1] - gap_extend)
        if mode == "global":
            H_i0 = gap(i)
            E[i, 0] = H_i0
        else:
            H_i0 = 0 if mode == "local" else gap(i)
            E[i, 0] = H_i0 if mode == "fit" else NEG
        Ht = np.maximum(M[i], E[i])
        Ht[0] = H_i0
        Ht = np.maximum(Ht, floor)
        # F[j] = max_k<j (Ht[k] + k*ext) - open - (j-1)*ext
        cm = np.maximum.accumulate(Ht + j * gap_extend)
        F[i, 1:] = cm[:-1] - gap_open - (j[1:] - 1) * gap_extend
        H[i] = np.maximum(Ht, F[i])
        H[i, 0] = H_i0
    if mode == "global":
        ei, ej = n, m
    elif mode == "fit":
        ei, ej = n, int(np.argmax(H[n]))
    else:
        ei, ej = np.unravel_index(int(np.argmax(H)), H.shape)
    aln = _traceback(a, b, H, M, E, F, S, int(ei), int(ej), mode, gap_open, gap_extend)
    return (aln, H) if keep else aln


def _traceback(a, b, H, M, E, F, S, i, j, mode, go, ge) -> Alignment:
    score = int(H[i, j])
    ra, rb, ops = [], [], []
    state = "H"
    end_i, end_j = i, j
    while i > 0 or j > 0:
        if state == "H":
            if mode == "local" and H[i, j] == 0:
                break
            if mode == "fit" and i == 0:
                break
            if i > 0 and j > 0 and H[i, j] == M[i, j]:
                state = "M"
            elif i > 0 and H[i, j] == E[i, j]:
                state = "E"
            elif j > 0 and H[i, j] == F[i, j]:
                state = "F"
            elif j == 0:
                state = "E"
            else:
                state = "F"
        if state == "M":
            ra.append(a[i - 1])
            rb.append(b[j - 1])
            ops.append("M")
            i, j, state = i - 1, j - 1, "H"
        elif state == "E":
            ra.append(a[i - 1])
            rb.append("-")
            ops.append("I")
            stay = i > 1 and E[i, j] == E[i - 1, j] - ge and E[i, j] != H[i - 1, j] - go
            i -= 1
            state = "E" if stay else "H"
        else:
            ra.append("-")
            rb.append(b[j - 1])
            ops.append("D")
            stay = j > 1 and F[i, j] == F[i, j - 1] - ge and F[i, j] != H[i, j - 1] - go
            j -= 1
            state = "F" if stay else "H"
    ops = ops[::-1]
    cig = []
    if i > 0:
        cig.append([i, "S"])
    for op in ops:
        if cig and cig[-1][1] == op:
            cig[-1][0] += 1
        else:
            cig.append([1, op])
    if len(a) - end_i:
        cig.append([len(a) - end_i, "S"])
    return Alignment(score, "".join(ra[::-1]), "".join(rb[::-1]), i, end_i, j, end_j,
                     "".join(f"{k}{op}" for k, op in cig))


def midline(a_aln: str, b_aln: str) -> str:
    return "".join("|" if x == y and x != "-" else (" " if "-" in (x, y) else ".") for x, y in zip(a_aln, b_aln))
