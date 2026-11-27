"""Germline variant calling from a pileup with a Bayesian diploid genotype model (the core idea of GATK
UnifiedGenotyper / bcftools call, without haplotype assembly).

SNVs: at each position the most frequent non-reference base is the candidate ALT; genotype likelihoods use every base
quality (core_variants.site_log_likelihoods). Indels: reads showing the (normalised) indel vs the reads spanning the
site, with a per-read indel error rate, P(k of n | genotype) binomial with p = eps, 0.5 or 1 - eps.
QUAL = Phred P(genotype is ref/ref | data); GQ = Phred P(called genotype is wrong).
"""
from __future__ import annotations

import numpy as np
from scipy.stats import binom

from .core_pileup import Pileup
from .core_seq import BASES, encode
from .core_variants import phred, pl_values, posterior
from .formats_aln import Variant

GTS = ["0/0", "0/1", "1/1"]


def snv_candidates(pile: Pileup, ref: dict[str, str], chrom: str, min_alt: int, min_af: float):
    seq = encode(ref[chrom])
    cnt = pile.counts(chrom)
    depth = cnt.sum(1)
    r = np.minimum(seq, 3)
    masked = cnt.copy()
    masked[np.arange(len(seq)), r] = -1
    alt = masked.argmax(1)
    altc = masked.max(1)
    ok = (seq < 4) & (altc >= min_alt) & (altc >= min_af * np.maximum(depth, 1))
    return np.nonzero(ok)[0], r, alt, cnt


def snv_loglik(pile: Pileup, chrom: str, pos_idx: np.ndarray, r: np.ndarray, alt: np.ndarray) -> np.ndarray:
    """(n_sites, 3) log-likelihoods for the candidate sites, accumulated over all observations at once."""
    o = pile.obs[chrom]
    L = len(r)
    site_of = np.full(L, -1)
    site_of[pos_idx] = np.arange(len(pos_idx))
    s = site_of[o["pos"]]
    keep = (s >= 0) & (o["base"] < 4)
    s, b, q = s[keep], o["base"][keep], o["qual"][keep]
    e = np.power(10.0, -q.astype(float) / 10)
    rb, ab = r[pos_idx][s], alt[pos_idx][s]
    pr = np.where(b == rb, 1 - e, e / 3)
    pa = np.where(b == ab, 1 - e, e / 3)
    ll = np.zeros((len(pos_idx), 3))
    np.add.at(ll[:, 0], s, np.log(pr))
    np.add.at(ll[:, 1], s, np.log(0.5 * pr + 0.5 * pa))
    np.add.at(ll[:, 2], s, np.log(pa))
    return ll


def indel_loglik(k: np.ndarray, n: np.ndarray, eps: float) -> np.ndarray:
    k, n = np.asarray(k), np.maximum(np.asarray(n), np.asarray(k))
    return np.stack([binom.logpmf(k, n, eps), binom.logpmf(k, n, 0.5), binom.logpmf(k, n, 1 - eps)], -1)


def _variant(chrom, pos1, ref_a, alt_a, ll, theta, info, ad, dp):
    post = posterior(ll, theta)
    g = int(np.argmax(post))
    qual = float(phred(post[0]))
    v = Variant(chrom, pos1, ref_a, alt_a, round(min(qual, 999.0), 2), "PASS", info)
    v.fmt = {"GT": GTS[g], "AD": f"{ad[0]},{ad[1]}", "DP": int(dp), "GQ": int(min(99, phred(1 - post[g]))),
             "PL": ",".join(map(str, pl_values(ll)))}
    return v, g


def call_germline(pile: Pileup, ref: dict[str, str], theta: float = 0.001, min_qual: float = 20, min_alt: int = 2,
                  min_af: float = 0.15, indel_error: float = 0.01) -> list[Variant]:
    out = []
    for chrom in ref:
        if chrom not in pile.obs:
            continue
        idx, r, alt, cnt = snv_candidates(pile, ref, chrom, min_alt, min_af)
        if len(idx):
            ll = snv_loglik(pile, chrom, idx, r, alt)
            sc = pile.strand_counts(chrom)
            for j, p in enumerate(idx):
                ra, aa = int(r[p]), int(alt[p])
                sb = [int(sc[p, ra, 0]), int(sc[p, ra, 1]), int(sc[p, aa, 0]), int(sc[p, aa, 1])]
                dp = int(cnt[p].sum())
                info = {"DP": dp, "AF": round(cnt[p, aa] / max(dp, 1), 3), "SB": ",".join(map(str, sb))}
                v, g = _variant(chrom, int(p) + 1, BASES[ra], BASES[aa], ll[j], theta, info,
                                (int(cnt[p, ra]), int(cnt[p, aa])), dp)
                if g > 0 and v.qual >= min_qual:
                    out.append(v)
    # indels: the most supported event per position
    by_site: dict[tuple, tuple] = {}
    for (chrom, pos1, ra, aa), (f, rv) in pile.indels.items():
        k = f + rv
        if k < min_alt:
            continue
        key = (chrom, pos1)
        if key not in by_site or k > by_site[key][2]:
            by_site[key] = (ra, aa, k, f, rv)
    for (chrom, pos1), (ra, aa, k, f, rv) in by_site.items():
        d = pile.depth[chrom]
        n = int(d[min(pos1, len(d) - 1)])  # reads spanning the first changed base
        n = max(n, k)
        if k < min_af * n:
            continue
        ll = indel_loglik(k, n, indel_error)
        info = {"DP": n, "AF": round(k / n, 3), "INDEL": True}
        v, g = _variant(chrom, pos1, ra, aa, ll, theta, info, (n - k, k), n)
        if g > 0 and v.qual >= min_qual:
            out.append(v)
    out.sort(key=lambda v: (list(ref).index(v.chrom), v.pos))
    return out
