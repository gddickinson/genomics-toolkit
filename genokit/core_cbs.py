"""Circular binary segmentation (CBS; Olshen et al. 2004, Venkatraman & Olshen 2007) of a log2 copy-ratio profile.

A chromosome's bins are viewed as a circle: the statistic looks for an arc (bins i..j-1) whose mean differs from the
rest. For every pair i < j (vectorised with cumulative sums):

    Z_ij = (mean(x[i:j]) - mean(rest)) / (sigma * sqrt(1/L + 1/(n - L))),  L = j - i

If max |Z| is significant (permutation test: the bins are shuffled and the maximum recomputed), the segment is cut at
i and j (one or two change points) and each piece is segmented again. Adjacent segments whose means differ by less than
`undo_sd` noise SDs are merged afterwards (like DNAcopy's undo.splits = "sdundo").
"""
from __future__ import annotations

import numpy as np


def robust_sd(x: np.ndarray) -> float:
    """Noise SD from the MAD of first differences / sqrt(2): insensitive to the step changes themselves."""
    d = np.diff(np.asarray(x, float))
    if len(d) < 2:
        return float(np.std(x)) or 1.0
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)) or float(np.std(x)) or 1.0


def max_arc_z(x: np.ndarray, sigma: float) -> tuple[float, int, int]:
    """Largest |Z| over all arcs [i, j) with 1 <= j - i <= n - 1; returns (zmax, i, j)."""
    n = len(x)
    S = np.r_[0.0, np.cumsum(x)]
    i = np.arange(n + 1)[:, None]
    j = np.arange(n + 1)[None, :]
    L = j - i
    ok = (L >= 1) & (L <= n - 1)
    Lc = np.where(ok, L, 1)
    inner = S[j] - S[i]
    Rc = np.where(ok, n - Lc, 1)  # length of the rest of the circle
    z = (inner / Lc - (S[n] - inner) / Rc) / (sigma * np.sqrt(1 / Lc + 1 / Rc))
    z = np.where(ok, np.abs(z), 0)
    k = int(np.argmax(z))
    return float(z.flat[k]), k // (n + 1), k % (n + 1)


def _significant(x, sigma, zobs, alpha, nperm, rng, sure_z):
    if zobs >= sure_z:  # far beyond any permutation maximum for these lengths: skip the test
        return True
    allowed = int(alpha * nperm)
    exceed = 0
    for _ in range(nperm):
        if max_arc_z(rng.permutation(x), sigma)[0] >= zobs:
            exceed += 1
            if exceed > allowed:
                return False
    return True


def segment(x: np.ndarray, sigma: float | None = None, alpha: float = 0.01, nperm: int = 100, min_bins: int = 3,
            undo_sd: float = 1.0, seed: int = 0, sure_z: float = 7.0) -> list[tuple[int, int]]:
    """Segment one chromosome; returns [(start, end)] bin index ranges (end exclusive) covering x."""
    x = np.asarray(x, float)
    n = len(x)
    if n == 0:
        return []
    sigma = sigma or robust_sd(x)
    rng = np.random.default_rng(seed)
    todo, done = [(0, n)], []
    while todo:
        a, b = todo.pop()
        seg = x[a:b]
        if b - a < 2 * min_bins:
            done.append((a, b))
            continue
        z, i, j = max_arc_z(seg, sigma)
        # cuts that would leave a sliver shorter than min_bins at either end are dropped (arc becomes a binary split)
        cuts = sorted({c for c in (i, j) if min_bins <= c <= len(seg) - min_bins})
        pieces = np.diff([0, *cuts, len(seg)])
        if not cuts or pieces.min() < min_bins or not _significant(seg, sigma, z, alpha, nperm, rng, sure_z):
            done.append((a, b))
            continue
        bounds = [a, *(a + c for c in cuts), b]
        todo.extend(zip(bounds[:-1], bounds[1:]))
    done.sort()
    return merge_close(x, done, sigma, undo_sd)


def merge_close(x, segs, sigma, undo_sd):
    """Merge neighbours whose means differ by < undo_sd * sigma (smallest difference first)."""
    segs = list(segs)
    while len(segs) > 1 and undo_sd > 0:
        means = [x[a:b].mean() for a, b in segs]
        d = np.abs(np.diff(means))
        k = int(np.argmin(d))
        if d[k] >= undo_sd * sigma:
            break
        segs[k] = (segs[k][0], segs[k + 1][1])
        del segs[k + 1]
    return segs


def breakpoint_scores(found: list[int], truth: list[int], tol: int = 2) -> tuple[int, int, int]:
    """One-to-one matching of change-point indices within +-tol bins: (TP, FP, FN)."""
    used, tp = set(), 0
    for f in sorted(found):
        best = min((abs(f - t), t) for t in truth if t not in used) if set(truth) - used else None
        if best and best[0] <= tol:
            used.add(best[1])
            tp += 1
    return tp, len(found) - tp, len(truth) - tp
