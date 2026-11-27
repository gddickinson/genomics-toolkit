"""Mutational signatures: the SBS96 catalogue, de novo extraction by NMF and refitting known signatures by NNLS.

SBS96: a single-base substitution is written from the pyrimidine (C or T) of the mutated base pair, so G>T on the
given strand is the same event as C>A on the other strand. With the 5' and 3' neighbouring bases this gives
6 substitution classes x 4 x 4 contexts = 96 types, labelled like A[C>T]G and listed in the conventional order.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment, nnls

from .core_seq import revcomp

CLASSES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
SBS96 = [f"{a}[{c}]{b}" for c in CLASSES for a in "ACGT" for b in "ACGT"]
INDEX = {t: i for i, t in enumerate(SBS96)}
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def sbs_type(context: str, alt: str) -> str | None:
    """SBS96 label for a trinucleotide (5' base, mutated base, 3' base) on the given strand and the ALT base, or None
    when the context holds an N or ALT equals REF."""
    context, alt = context.upper(), alt.upper()
    if len(context) != 3 or any(b not in "ACGT" for b in context + alt) or context[1] == alt:
        return None
    if context[1] in "GA":  # switch to the pyrimidine strand
        context, alt = revcomp(context), _COMP[alt]
    return f"{context[0]}[{context[1]}>{alt}]{context[2]}"


def catalogue(variants, ref: dict[str, str]) -> tuple[np.ndarray, dict]:
    """Count SBS96 types for the SNVs in `variants` (formats_aln.Variant). Returns (96 counts, bookkeeping dict with
    numbers skipped as non-SNV, REF mismatch, unknown contig or edge/N context)."""
    counts = np.zeros(96, np.int64)
    info = {"used": 0, "not_snv": 0, "ref_mismatch": 0, "no_contig": 0, "bad_context": 0}
    for v in variants:
        if not v.is_snv:
            info["not_snv"] += 1
            continue
        seq = ref.get(v.chrom)
        if seq is None:
            info["no_contig"] += 1
            continue
        p = v.pos - 1
        if p < 1 or p >= len(seq) - 1:
            info["bad_context"] += 1
            continue
        if seq[p] != v.ref:
            info["ref_mismatch"] += 1
            continue
        t = sbs_type(seq[p - 1:p + 2], v.alt)
        if t is None:
            info["bad_context"] += 1
            continue
        counts[INDEX[t]] += 1
        info["used"] += 1
    return counts, info


def context_opportunities(ref: dict[str, str]) -> dict[str, list[tuple[str, int]]]:
    """Positions of every pyrimidine-centred trinucleotide (both strands) -> [(chrom, 0-based centre)]."""
    out: dict[str, list] = {}
    for c, s in ref.items():
        for p in range(1, len(s) - 1):
            tri = s[p - 1:p + 2]
            if "N" in tri:
                continue
            if tri[1] in "GA":
                tri = revcomp(tri)
            out.setdefault(tri, []).append((c, p))
    return out


def cosine(a, b) -> float:
    a, b = np.asarray(a, float), np.asarray(b, float)
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else float("nan")


def cosine_matrix(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Cosine similarity between the columns of A (96 x k) and the columns of B (96 x m)."""
    An = A / np.maximum(np.linalg.norm(A, axis=0, keepdims=True), 1e-300)
    Bn = B / np.maximum(np.linalg.norm(B, axis=0, keepdims=True), 1e-300)
    return An.T @ Bn


def match_signatures(found: np.ndarray, truth: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Best one-to-one pairing (Hungarian algorithm on cosine). Returns (found idx, truth idx, cosines)."""
    C = cosine_matrix(found, truth)
    r, c = linear_sum_assignment(-C)
    return r, c, C[r, c]


# ---- reading catalogue / signature tables ------------------------------------------------------------------------
def table_to_matrix(df: pd.DataFrame, what: str = "catalogue") -> tuple[np.ndarray, list[str]]:
    """96-row table -> (96 x n matrix in SBS96 order, column names). The first text column (or the index) must hold
    the SBS96 labels (A[C>A]A ...); rows may be in any order."""
    if df is None or len(df) == 0:
        raise ValueError(f"{what}: the table is empty")
    df = df.copy()
    lab_col = next((c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])), None)
    labels = df[lab_col].astype(str).str.strip() if lab_col is not None else df.index.astype(str)
    num = df.drop(columns=[lab_col]) if lab_col is not None else df
    num = num.apply(pd.to_numeric, errors="coerce")
    if num.shape[1] == 0:
        raise ValueError(f"{what}: no numeric columns (one column per sample or signature is needed)")
    labels = list(labels)
    if sorted(labels) != sorted(SBS96):
        raise ValueError(f"{what}: expected 96 rows labelled like A[C>A]A (SBS96); got {len(labels)} rows")
    M = num.to_numpy(float)[[labels.index(t) for t in SBS96]]
    if np.isnan(M).any() or (M < 0).any():
        raise ValueError(f"{what}: values must be non-negative numbers")
    return M, [str(c) for c in num.columns]


def matrix_to_table(M: np.ndarray, names: list[str]) -> pd.DataFrame:
    df = pd.DataFrame(M, columns=names)
    df.insert(0, "MutationType", SBS96)
    return df


# ---- de novo extraction (NMF) -------------------------------------------------------------------------------------
def _nmf(V: np.ndarray, k: int, seed: int, max_iter: int):
    from sklearn.decomposition import NMF
    model = NMF(n_components=k, init="random", solver="mu", beta_loss="kullback-leibler", max_iter=max_iter,
                random_state=seed, tol=1e-5)
    W = model.fit_transform(V)
    H = model.components_
    s = W.sum(axis=0)
    s[s == 0] = 1
    return W / s, H * s[:, None]


def extract(V: np.ndarray, k: int, n_runs: int = 10, seed: int = 0, max_iter: int = 600) -> dict:
    """NMF V (96 x samples) ~ W (96 x k signatures, columns sum to 1) H (k x samples exposures).

    Runs `n_runs` factorisations on Poisson-resampled catalogues (bootstrap), matches each run's signatures to the
    best run by the Hungarian algorithm, and averages them. Stability = for each signature, the mean cosine of its
    matched copies to the average; a real signature comes back the same in every run, a split or spurious one does not.
    Exposures are then refitted to the original data by NNLS."""
    rng = np.random.default_rng(seed)
    runs = []
    for r in range(n_runs):
        Vb = V if r == 0 else rng.poisson(V).astype(float)
        W, H = _nmf(Vb + 1e-9, k, seed + r, max_iter)
        err = np.linalg.norm(Vb - W @ H) / max(np.linalg.norm(Vb), 1e-12)
        runs.append((W, err))
    ref = runs[0][0]
    stack = [ref]
    for W, _ in runs[1:]:
        r, c = linear_sum_assignment(-cosine_matrix(ref, W))
        stack.append(W[:, c[np.argsort(r)]])
    S = np.stack(stack)  # runs x 96 x k
    Wm = S.mean(axis=0)
    Wm /= Wm.sum(axis=0, keepdims=True)
    stab = np.array([np.mean([cosine(S[i][:, j], Wm[:, j]) for i in range(len(S))]) for j in range(k)])
    H = np.array([nnls(Wm, V[:, s])[0] for s in range(V.shape[1])]).T
    recon = Wm @ H
    cos = np.array([cosine(V[:, s], recon[:, s]) for s in range(V.shape[1])])
    return {"W": Wm, "H": H, "stability": stab, "min_stability": float(stab.min()), "recon_cosine": cos,
            "mean_cosine": float(np.nanmean(cos)), "rel_error": float(np.mean([e for _, e in runs]))}


def choose_k(V: np.ndarray, k_min: int = 2, k_max: int = 6, n_runs: int = 8, seed: int = 0,
             min_stability: float = 0.9) -> tuple[int, list[dict]]:
    """Try each k; pick the largest k whose signatures are all stable (min stability >= `min_stability`) and that
    still improves the mean reconstruction cosine by at least 0.002 over k - 1 (SigProfiler-like idea, simplified)."""
    table, best = [], k_min
    prev_cos = -1.0
    for k in range(k_min, k_max + 1):
        if k > min(V.shape):
            break
        e = extract(V, k, n_runs=n_runs, seed=seed)
        e["k"] = k
        table.append(e)
        if e["min_stability"] >= min_stability and e["mean_cosine"] - prev_cos >= 0.002:
            best = k
        prev_cos = e["mean_cosine"]
    return best, table


# ---- refitting known signatures (NNLS) ----------------------------------------------------------------------------
def refit_sample(v: np.ndarray, S: np.ndarray, threshold: float = 0.01) -> tuple[np.ndarray, list[int]]:
    """Exposures of one catalogue `v` (96) to signatures S (96 x m) by non-negative least squares, then backward
    elimination: repeatedly drop the signature whose removal lowers the reconstruction cosine least, while that loss
    is below `threshold` (0 = keep every signature NNLS used). Returns (exposures in mutations, kept indices)."""
    m = S.shape[1]
    keep = [j for j in range(m)]
    x, _ = nnls(S, v)
    keep = [j for j in keep if x[j] > 0]
    if not keep:
        return np.zeros(m), []

    def fit(idx):
        e, _ = nnls(S[:, idx], v)
        return e, cosine(v, S[:, idx] @ e)

    e, cur = fit(keep)
    while threshold > 0 and len(keep) > 1:
        trials = [(cur - fit([j for j in keep if j != d])[1], d) for d in keep]
        loss, d = min(trials)
        if loss >= threshold:
            break
        keep = [j for j in keep if j != d]
        e, cur = fit(keep)
    out = np.zeros(m)
    out[keep] = e
    return out, keep


def refit(V: np.ndarray, S: np.ndarray, threshold: float = 0.01, n_boot: int = 100, seed: int = 0) -> dict:
    """Refit every sample (column of V). Bootstrap: resample each catalogue's mutations (multinomial) `n_boot` times
    and refit, giving 2.5-97.5 % intervals for the exposures."""
    rng = np.random.default_rng(seed)
    n = V.shape[1]
    E = np.zeros((S.shape[1], n))
    lo, hi = np.zeros_like(E), np.zeros_like(E)
    cos = np.zeros(n)
    for s in range(n):
        v = V[:, s]
        E[:, s], keep = refit_sample(v, S, threshold)
        cos[s] = cosine(v, S @ E[:, s]) if v.sum() else float("nan")
        tot = int(round(v.sum()))
        if n_boot and tot > 0 and keep:
            p = v / v.sum()
            bs = np.array([nnls(S[:, keep], rng.multinomial(tot, p).astype(float))[0] for _ in range(n_boot)])
            lo[keep, s] = np.percentile(bs, 2.5, axis=0)
            hi[keep, s] = np.percentile(bs, 97.5, axis=0)
    return {"E": E, "lo": lo, "hi": hi, "cosine": cos}
