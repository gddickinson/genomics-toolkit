"""Tumour purity / ploidy grid search (ABSOLUTE-like, Carter et al. 2012) and mutation clustering by cancer cell
fraction (a simplified binomial mixture in the spirit of PyClone, Roth et al. 2014).

Copy-number model. A tumour sample is a mix of tumour cells (fraction p, the purity) and normal diploid cells. A segment
with integer total copy number n in the tumour has a copy ratio relative to the genome average (ploidy psi):

    R(n) = (p*n + 2(1-p)) / (p*psi + 2(1-p)),            log2r = log2 R(n)

and, with minor-allele copy number m, the major-allele fraction of germline heterozygous SNPs is

    b(n, m) = 1 - (p*m + (1-p)) / (p*n + 2(1-p))          (reported mirrored, >= 0.5)

Observed mirrored BAF is biased upwards by noise (|X - 0.5| folds noise to one side), so the expected observed value is
the mean of a folded normal around b with the per-SNP SD `baf_sd`.
"""
from __future__ import annotations

import numpy as np
from scipy.special import gammaln
from scipy.stats import norm


def folded_baf(b, sd):
    """E[max(X, 1-X)] for X ~ Normal(b, sd), b >= 0.5: 0.5 + mean of a folded normal centred at b - 0.5."""
    d = np.asarray(b, float) - 0.5
    if sd <= 0:
        return 0.5 + np.abs(d)
    return 0.5 + sd * np.sqrt(2 / np.pi) * np.exp(-d ** 2 / (2 * sd ** 2)) + d * (1 - 2 * norm.cdf(-d / sd))


def candidates(max_cn: int = 8):
    """All (total, minor) copy-number states with minor <= total / 2."""
    return np.array([(n, m) for n in range(max_cn + 1) for m in range(n // 2 + 1)])


def fit_purity_ploidy(log2r, baf=None, weights=None, purities=None, ploidies=None, max_cn: int = 8,
                      sd_log2: float = 0.08, sd_baf: float = 0.03, baf_sd: float = 0.05, sd_psi: float = 0.1):
    """Score every (purity, ploidy) on a grid. For each grid point, each segment takes its best (n, m) state; the score
    is the weighted mean squared standardised residual plus a self-consistency term ((psi - mean n) / sd_psi)^2
    (the ploidy must equal the average copy number it implies). Returns a dict with the grid, best point and states."""
    lr = np.asarray(log2r, float)
    S = len(lr)
    w = np.ones(S) if weights is None else np.asarray(weights, float)
    w = w / w.sum()
    use_baf = baf is not None and np.isfinite(np.asarray(baf, float)).any()
    bf = np.asarray(baf, float) if use_baf else np.full(S, np.nan)
    P = np.round(np.arange(0.10, 1.0001, 0.01), 3) if purities is None else np.asarray(purities, float)
    Y = np.round(np.arange(1.5, 5.0001, 0.02), 3) if ploidies is None else np.asarray(ploidies, float)
    C = candidates(max_cn)
    n, m = C[:, 0].astype(float), C[:, 1].astype(float)
    score = np.zeros((len(P), len(Y)))
    for a, p in enumerate(P):
        dna = np.maximum(p * n + 2 * (1 - p), 1e-9)  # (C,) tumour+normal DNA per cell, in copies
        er = np.log2(np.maximum(dna[None, :] / (p * Y[:, None] + 2 * (1 - p)), 1e-3))  # (Y, C)
        cost = ((lr[None, :, None] - er[:, None, :]) / sd_log2) ** 2  # (Y, S, C)
        if use_baf:
            eb = folded_baf(1 - (p * m + (1 - p)) / dna, baf_sd)  # (C,)
            cb = ((bf[:, None] - eb[None, :]) / sd_baf) ** 2
            cost = cost + np.where(np.isfinite(cb), cb, 0)[None]
        k = np.argmin(cost, axis=2)  # (Y, S)
        best = np.take_along_axis(cost, k[..., None], 2)[..., 0]
        mean_n = (n[k] * w[None, :]).sum(1)
        score[a] = (best * w[None, :]).sum(1) + ((Y - mean_n) / sd_psi) ** 2
    ia, iy = np.unravel_index(int(np.argmin(score)), score.shape)
    p, psi = float(P[ia]), float(Y[iy])
    states = _states(lr, bf, use_baf, p, psi, C, sd_log2, sd_baf, baf_sd)
    # best alternative solution with clearly different ploidy (a degenerate "doubled" or "halved" explanation)
    far = np.abs(Y[None, :] - psi) > 0.6
    alt = None
    if far.any():
        masked = np.where(far, score, np.inf)
        ja, jy = np.unravel_index(int(np.argmin(masked)), score.shape)
        alt = {"purity": float(P[ja]), "ploidy": float(Y[jy]), "score": float(score[ja, jy])}
    return {"purity": p, "ploidy": psi, "score": score, "purities": P, "ploidies": Y,
            "best_score": float(score[ia, iy]), "cn": states[:, 0], "minor": states[:, 1],
            "alternative": alt, "used_baf": use_baf}


def _states(lr, bf, use_baf, p, psi, C, sd_log2, sd_baf, baf_sd):
    n, m = C[:, 0].astype(float), C[:, 1].astype(float)
    dna = np.maximum(p * n + 2 * (1 - p), 1e-9)
    er = np.log2(np.maximum(dna / (p * psi + 2 * (1 - p)), 1e-3))
    cost = ((lr[:, None] - er[None, :]) / sd_log2) ** 2
    if use_baf:
        eb = folded_baf(1 - (p * m + (1 - p)) / dna, baf_sd)
        cb = ((bf[:, None] - eb[None, :]) / sd_baf) ** 2
        cost = cost + np.where(np.isfinite(cb), cb, 0)
    return C[np.argmin(cost, axis=1)]


# ---- cancer cell fraction clustering ---------------------------------------------------------------------------
def vaf_from_ccf(ccf, purity, cn, mult=1):
    """Expected VAF of a mutation present in a fraction `ccf` of tumour cells on `mult` of `cn` tumour copies."""
    return np.clip(purity * np.asarray(ccf, float) * mult / (purity * np.asarray(cn, float) + 2 * (1 - purity)),
                   1e-6, 1 - 1e-6)


def ccf_point(alt, depth, purity, cn, mult=1):
    """Point estimate CCF = VAF * (p*cn + 2(1-p)) / (p * mult)."""
    vaf = np.asarray(alt, float) / np.maximum(np.asarray(depth, float), 1)
    return vaf * (purity * np.asarray(cn, float) + 2 * (1 - purity)) / (purity * mult)


def _binom_logpmf(k, n, q):
    return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) + k * np.log(q) + (n - k) * np.log1p(-q)


def cluster_ccf(alt, depth, cn, purity, k_max: int = 6, n_iter: int = 200, seed: int = 0, grid_step: float = 0.01):
    """Binomial mixture over CCF: cluster k has a CCF phi_k; a mutation's alt count ~ Binomial(depth, vaf(phi_k)).
    EM: E-step responsibilities; M-step weights and phi_k (1-D grid maximisation on [0.01, 1.2]). K by BIC."""
    alt, depth, cn = (np.asarray(v, float) for v in (alt, depth, cn))
    N = len(alt)
    grid = np.arange(0.01, 1.2001, grid_step)
    # log-likelihood of every mutation at every grid CCF: (N, G)
    LL = _binom_logpmf(alt[:, None], depth[:, None], vaf_from_ccf(grid[None, :], purity, cn[:, None]))
    rng = np.random.default_rng(seed)
    point = np.clip(ccf_point(alt, depth, purity, cn), 0.01, 1.2)
    fits = []
    for K in range(1, min(k_max, N) + 1):
        best = None
        for _ in range(4):  # restarts from quantiles / random picks
            phi = np.sort(rng.choice(point, K, replace=False)) if _ else np.quantile(point, (np.arange(K) + 0.5) / K)
            gi = np.searchsorted(grid, phi).clip(0, len(grid) - 1)
            pi = np.full(K, 1 / K)
            prev = -np.inf
            for _it in range(n_iter):
                lj = LL[:, gi] + np.log(pi)[None, :]
                mx = lj.max(1, keepdims=True)
                ll = float((mx[:, 0] + np.log(np.exp(lj - mx).sum(1))).sum())
                r = np.exp(lj - mx)
                r /= r.sum(1, keepdims=True)
                pi = np.maximum(r.mean(0), 1e-9)
                gi = np.argmax(r.T @ LL, axis=1)
                if ll - prev < 1e-6:
                    break
                prev = ll
            if best is None or ll > best["ll"]:
                best = {"K": K, "ll": ll, "phi": grid[gi], "pi": pi, "resp": r}
        best["bic"] = -2 * best["ll"] + (2 * K - 1) * np.log(N)
        fits.append(best)
    chosen = min(fits, key=lambda f: f["bic"])
    order = np.argsort(-chosen["phi"])
    labels = np.argsort(order)[np.argmax(chosen["resp"], axis=1)]
    return {"K": chosen["K"], "phi": chosen["phi"][order], "pi": chosen["pi"][order], "labels": labels,
            "point": point, "bic": [(f["K"], f["bic"]) for f in fits]}
