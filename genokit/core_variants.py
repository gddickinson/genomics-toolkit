"""Variant helpers: left-normalisation of indels, genotype-likelihood maths, and scoring calls against a truth set.

Normalisation (Tan et al. 2015): the same indel in a repeat can be written at several positions; the normal form trims
shared bases and shifts the event as far left as possible, so calls and truth can be compared by (chrom, pos, ref, alt).
"""
from __future__ import annotations

import math

import numpy as np

from .formats_aln import Variant


def normalize(seq: str, pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Left-align and trim a VCF allele pair on contig `seq` (pos is 1-based). Returns (pos, ref, alt)."""
    ref, alt = ref.upper(), alt.upper()
    if len(ref) == 1 and len(alt) == 1:
        return pos, ref, alt
    while True:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:  # trim a shared last base
            ref, alt = ref[:-1], alt[:-1]
            changed = True
        if not ref or not alt:  # an allele became empty: extend both one base to the left
            if pos <= 1:
                break
            pos -= 1
            b = seq[pos - 1]
            ref, alt = b + ref, b + alt
            changed = True
        if not changed:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return pos, ref, alt


def norm_key(v: Variant, ref: dict[str, str]) -> tuple:
    p, r, a = normalize(ref[v.chrom], v.pos, v.ref, v.alt)
    return (v.chrom, p, r, a)


def compare(calls: list[Variant], truth: list[Variant], ref: dict[str, str]) -> dict:
    """Precision / recall / F1 overall and for SNVs and indels separately, plus genotype concordance of the TPs."""
    tk = {norm_key(v, ref): v for v in truth}
    ck = {norm_key(v, ref): v for v in calls}
    out = {}
    for label, sel in (("all", lambda k: True), ("snv", lambda k: len(k[2]) == len(k[3]) == 1),
                       ("indel", lambda k: len(k[2]) != len(k[3]))):
        t = {k for k in tk if sel(k)}
        c = {k for k in ck if sel(k)}
        tp = len(t & c)
        p = tp / len(c) if c else float("nan")
        r = tp / len(t) if t else float("nan")
        f = 2 * p * r / (p + r) if c and t and (p + r) else float("nan")
        out[label] = {"tp": tp, "fp": len(c - t), "fn": len(t - c), "precision": p, "recall": r, "f1": f}
    both = set(tk) & set(ck)
    gt_ok = sum(_gt(tk[k]) == _gt(ck[k]) for k in both)
    out["gt_concordance"] = gt_ok / len(both) if both else float("nan")
    out["tp_keys"], out["fp_keys"], out["fn_keys"] = both, set(ck) - set(tk), set(tk) - set(ck)
    return out


def _gt(v: Variant) -> str:
    return v.fmt.get("GT", "./.").replace("|", "/").replace("1/0", "0/1")


# ---- genotype likelihoods for one biallelic site -----------------------------------------------------------------
def site_log_likelihoods(bases, quals, ref_base: int, alt_base: int) -> np.ndarray:
    """log P(data | genotype) for genotypes (ref/ref, ref/alt, alt/alt) of a diploid sample.

    Each read base b with error probability e = 10^(-Q/10) is drawn from one of the two chromosomes:
    P(b | allele x) = 1 - e if b == x else e / 3, and P(b | {x, y}) = (P(b | x) + P(b | y)) / 2.
    """
    b = np.asarray(bases)
    e = np.power(10.0, -np.asarray(quals, float) / 10)
    pr = np.where(b == ref_base, 1 - e, e / 3)
    pa = np.where(b == alt_base, 1 - e, e / 3)
    return np.array([np.log(pr).sum(), np.log(0.5 * pr + 0.5 * pa).sum(), np.log(pa).sum()])


def genotype_priors(theta: float) -> np.ndarray:
    """Prior genotype probabilities from the population heterozygosity theta (human ~ 0.001)."""
    return np.array([1 - 1.5 * theta, theta, theta / 2])


def posterior(loglik: np.ndarray, theta: float) -> np.ndarray:
    """Posterior genotype probabilities along the last axis (Bayes' rule with genotype_priors)."""
    lp = np.asarray(loglik, float) + np.log(genotype_priors(theta))
    lp = lp - lp.max(axis=-1, keepdims=True)
    p = np.exp(lp)
    return p / p.sum(axis=-1, keepdims=True)


def phred(p, cap: float = 999.0) -> np.ndarray:
    p = np.asarray(p, float)
    return np.minimum(-10 * np.log10(np.maximum(p, 1e-300)), cap)


def pl_values(loglik: np.ndarray) -> np.ndarray:
    """Phred-scaled genotype likelihoods normalised so the best genotype is 0 (the VCF PL field)."""
    ll = np.asarray(loglik, float)
    return np.round(-10 * (ll - ll.max(axis=-1, keepdims=True)) / math.log(10)).astype(int)


def ti_tv(variants: list[Variant]) -> float:
    from .core_seq import is_transition
    snv = [v for v in variants if v.is_snv]
    ti = sum(is_transition(v.ref, v.alt) for v in snv)
    tv = len(snv) - ti
    return ti / tv if tv else float("nan")
