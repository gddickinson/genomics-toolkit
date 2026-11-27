"""SpCas9 guide design: find protospacers next to NGG PAMs, score them with simple rules, scan the genome for
off-target sites with up to N mismatches, and score those with the MIT (Hsu et al. 2013) formula as used in CRISPOR.

Coordinates: 0-based starts of the 20-nt protospacer on the forward strand; strand '+' means the guide reads 5'->3'
along the forward strand with the PAM to its right, '-' means it reads along the reverse strand (PAM to its left as
CCN on the forward strand).
"""
from __future__ import annotations

import re

import numpy as np

from .core_seq import encode, gc_fraction, revcomp

# Hsu et al. 2013 position-specific mismatch weights (PAM-distal position 1 ... PAM-proximal position 20),
# as used in the MIT specificity score (values as implemented in CRISPOR).
MIT_WEIGHTS = np.array([0, 0, 0.014, 0, 0, 0.395, 0.317, 0, 0.389, 0.079, 0.445, 0.508, 0.613, 0.851, 0.732, 0.828,
                        0.615, 0.804, 0.685, 0.583])


def find_guides(seq: str, start: int, end: int, glen: int = 20) -> list[dict]:
    """All protospacers with an NGG PAM whose protospacer lies inside seq[start:end] (both strands)."""
    out = []
    for i in range(max(start, 0), min(end, len(seq)) - glen + 1):
        # + strand: protospacer seq[i:i+glen], PAM seq[i+glen:i+glen+3] = NGG
        if seq[i + glen + 1:i + glen + 3] == "GG" and i + glen + 3 <= len(seq):
            g = seq[i:i + glen]
            out.append({"pos": i, "strand": "+", "guide": g, "pam": seq[i + glen:i + glen + 3],
                        "cut": i + glen - 3})
        # - strand: forward CCN at seq[i-3:i], protospacer = revcomp(seq[i:i+glen])
        if i >= 3 and seq[i - 3:i - 1] == "CC":
            g = revcomp(seq[i:i + glen])
            out.append({"pos": i, "strand": "-", "guide": g, "pam": revcomp(seq[i - 3:i]), "cut": i + 3})
    return [g for g in out if "N" not in g["guide"]]


def heuristic_score(g: str) -> tuple[float, list[str]]:
    """Transparent rule-of-thumb on-target score (0-100) and the flags behind it.

    This is NOT a trained efficiency model (not Doench Rule Set 2 / Azimuth); it only encodes design rules that are
    widely quoted in the literature, so the number is comparable between guides but is not a predicted cutting rate.
    """
    s, flags = 60.0, []
    gc = gc_fraction(g)
    if gc < 0.3 or gc > 0.8:
        s -= 25
        flags.append("GC outside 30-80 %")
    elif 0.4 <= gc <= 0.6:
        s += 15
    if "TTTT" in g:
        s -= 30
        flags.append("poly-T (TTTT): may terminate U6 transcription")
    hp = max((len(m.group(0)) for m in re.finditer(r"(A+|C+|G+|T+)", g)), default=0)
    if hp >= 5:
        s -= 15
        flags.append(f"homopolymer run of {hp}")
    if g[-1] == "G":
        s += 8  # G at position 20 (PAM-proximal) is favourable
    if g[0] == "G":
        s += 4  # G at the 5' end helps U6 transcription start
    if g[-4:-1].count("G") + g[-4:-1].count("C") >= 3:
        s += 5
    return float(np.clip(s, 0, 100)), flags


def mit_score(mismatch_positions) -> float:
    """MIT / Hsu 2013 single off-target score in percent, as implemented in CRISPOR.

    score = 100 * prod(1 - w_i over mismatched positions) / (1 + 4 * (19 - d)/19) / n^2, where d is the mean pairwise
    distance between mismatches and n the number of mismatches (the last two terms are 1 for n < 2).
    """
    pos = sorted(int(p) for p in mismatch_positions)
    n = len(pos)
    if n == 0:
        return 100.0
    term1 = float(np.prod([1 - MIT_WEIGHTS[p] for p in pos]))
    if n > 1:
        d = (pos[-1] - pos[0]) / (n - 1)
        term2 = 1.0 / ((19 - d) / 19 * 4 + 1)
        term3 = 1.0 / (n * n)
    else:
        term2 = term3 = 1.0
    return 100.0 * term1 * term2 * term3


def specificity(off_scores) -> float:
    """CRISPOR/MIT aggregate specificity: 100 / (100 + sum of the off-target scores), in percent. The on-target site
    itself is excluded. 100 = no off-targets found, < 50 = many close matches."""
    tot = float(np.sum(off_scores))
    return 100.0 * 100.0 / (100.0 + tot)


def _windows(codes: np.ndarray, idx: np.ndarray, glen: int) -> np.ndarray:
    """(len(idx) x glen) matrix of the encoded protospacers starting at the positions in `idx`."""
    return codes[idx[:, None] + np.arange(glen)[None, :]] if len(idx) else np.zeros((0, glen), np.uint8)


def off_targets(guide: str, ref: dict[str, str], max_mm: int = 3, allow_nag: bool = True,
                glen: int = 20) -> list[dict]:
    """Every site in `ref` whose protospacer differs from `guide` in at most `max_mm` positions and that has an NGG
    (or, with allow_nag, NAG) PAM, on either strand.

    Vectorised: candidate PAM positions are found with array comparisons, all candidate protospacers are stacked into
    one matrix, and mismatches are counted in one pass. Mismatch positions are numbered 1..20 from the PAM-distal end
    (position 20 is next to the PAM), as in the MIT score.
    """
    q = encode(guide)
    if len(q) != glen or (q == 4).any():
        raise ValueError(f"the guide must be {glen} bases of A/C/G/T")
    hits = []
    for chrom, seq in ref.items():
        c = encode(seq)
        n = len(c)
        if n < glen + 3:
            continue
        for strand in ("+", "-"):
            if strand == "+":
                # protospacer at i..i+glen-1, PAM at i+glen..i+glen+2 = NGG / NAG
                i = np.arange(0, n - glen - 2)
                p2, p3 = c[i + glen + 1], c[i + glen + 2]
                ok = (p3 == 2) & ((p2 == 2) | (allow_nag & (p2 == 0)))
                idx = i[ok]
                win = _windows(c, idx, glen)
            else:
                # forward CCN / CTN at i-3..i-1, protospacer = revcomp(seq[i:i+glen])
                i = np.arange(3, n - glen + 1)
                p2, p3 = c[i - 3], c[i - 2]
                ok = (p2 == 1) & ((p3 == 1) | (allow_nag & (p3 == 3)))
                idx = i[ok]
                w = _windows(c, idx, glen)
                win = np.where(w == 4, 4, 3 - w)[:, ::-1]  # reverse complement of each window
            if not len(idx):
                continue
            mm = (win != q[None, :]).sum(axis=1)
            keep = np.nonzero((mm <= max_mm) & ~(win == 4).any(axis=1))[0]
            for k in keep:
                pos = int(idx[k])
                mmpos = np.nonzero(win[k] != q)[0]
                pam = seq[pos + glen:pos + glen + 3] if strand == "+" else revcomp(seq[pos - 3:pos])
                hits.append({"chrom": chrom, "pos": pos, "strand": strand, "pam": pam,
                             "seq": "".join("ACGTN"[b] for b in win[k]), "n_mm": int(mm[k]),
                             "mm_positions": [int(p) + 1 for p in mmpos], "score": mit_score(mmpos)})
    hits.sort(key=lambda h: (h["n_mm"], -h["score"]))
    return hits
