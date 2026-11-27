"""DNA sequence basics shared by every tool: encoding, reverse complement, GC, genetic code, Phred qualities, k-mers.

Conventions: sequences are upper-case str over ACGTN; positions are 0-based inside Python and 1-based in files
(SAM POS, VCF POS, GFF start/end), converted at the parser/writer boundary.
"""
from __future__ import annotations

import numpy as np

BASES = "ACGT"
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
# A=0 C=1 G=2 T=3, anything else (N) = 4
_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(BASES):
    _CODE[ord(_b)] = _i
    _CODE[ord(_b.lower())] = _i

CODON_TABLE = {}
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _n, _aa in enumerate(_AA):  # standard code, codons in TCAG order
    _c = "TCAG"[_n // 16] + "TCAG"[(_n // 4) % 4] + "TCAG"[_n % 4]
    CODON_TABLE[_c] = _aa
STOPS = [c for c, a in CODON_TABLE.items() if a == "*"]
AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
       "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
       "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa"}
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def encode(s: str) -> np.ndarray:
    """str -> uint8 array (A0 C1 G2 T3 N4)."""
    return _CODE[np.frombuffer(s.encode("ascii", "replace"), dtype=np.uint8)]


def decode(a: np.ndarray) -> str:
    return "".join("ACGTN"[int(x)] for x in a)


def gc_fraction(s: str) -> float:
    s = s.upper()
    acgt = sum(s.count(b) for b in BASES)
    return (s.count("G") + s.count("C")) / acgt if acgt else float("nan")


def translate(cds: str, to_stop: bool = False) -> str:
    """Translate in frame 0 (incomplete trailing codon ignored; codons with N give X)."""
    out = []
    for i in range(0, len(cds) - 2, 3):
        aa = CODON_TABLE.get(cds[i:i + 3].upper(), "X")
        if to_stop and aa == "*":
            out.append("*")
            break
        out.append(aa)
    return "".join(out)


def is_transition(ref: str, alt: str) -> bool:
    return (ref.upper(), alt.upper()) in TRANSITIONS


# ---- Phred qualities --------------------------------------------------------------------------------------------
def phred_to_prob(q) -> np.ndarray:
    """Error probability from a Phred score: p = 10^(-Q/10) (Q20 = 1 % error, Q30 = 0.1 %)."""
    return np.power(10.0, -np.asarray(q, float) / 10.0)


def prob_to_phred(p, cap: float = 99.0) -> np.ndarray:
    p = np.clip(np.asarray(p, float), 10 ** (-cap / 10), 1.0)
    return -10.0 * np.log10(p)


def qual_array(q: str, offset: int = 33) -> np.ndarray:
    """Phred+33 quality string -> int array."""
    return np.frombuffer(q.encode("ascii"), dtype=np.uint8).astype(np.int16) - offset


def qual_string(q, offset: int = 33) -> str:
    return bytes((np.clip(np.asarray(q, int), 0, 93) + offset).astype(np.uint8)).decode("ascii")


# ---- k-mers -----------------------------------------------------------------------------------------------------
def kmer_codes(codes: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """2-bit packed k-mers (k <= 31) of one encoded sequence; returns (codes, valid); k-mers spanning N are invalid."""
    n = len(codes) - k + 1
    if n <= 0:
        return np.zeros(0, np.int64), np.zeros(0, bool)
    c = codes.astype(np.int64)
    bad = (c == 4).astype(np.int32)
    c = np.where(c == 4, 0, c)
    out = np.zeros(n, np.int64)
    for j in range(k):
        out = (out << 2) | c[j:j + n]
    nbad = np.convolve(bad, np.ones(k, np.int32), mode="valid")
    return out, nbad == 0


def kmer_matrix_codes(mat: np.ndarray, k: int) -> np.ndarray:
    """k-mer codes for a 2-D array of encoded reads of equal length (rows); N-containing k-mers are -1."""
    n = mat.shape[1] - k + 1
    if n <= 0:
        return np.zeros((mat.shape[0], 0), np.int64)
    c = mat.astype(np.int64)
    bad = c == 4
    c = np.where(bad, 0, c)
    out = np.zeros((mat.shape[0], n), np.int64)
    nbad = np.zeros((mat.shape[0], n), np.int32)
    for j in range(k):
        out = (out << 2) | c[:, j:j + n]
        nbad += bad[:, j:j + n]
    out[nbad > 0] = -1
    return out


def revcomp_kmer_codes(codes: np.ndarray, k: int) -> np.ndarray:
    """Reverse complement of packed k-mers (complement of 2-bit code x is 3 - x)."""
    out = np.zeros_like(codes)
    x = codes.copy()
    for _ in range(k):
        out = (out << 2) | (3 - (x & 3))
        x >>= 2
    return out


def canonical(codes: np.ndarray, k: int) -> np.ndarray:
    """Smaller of a k-mer and its reverse complement, so both strands count as the same k-mer."""
    return np.minimum(codes, revcomp_kmer_codes(codes, k))


def kmer_to_str(code: int, k: int) -> str:
    return "".join(BASES[(int(code) >> (2 * (k - 1 - i))) & 3] for i in range(k))
