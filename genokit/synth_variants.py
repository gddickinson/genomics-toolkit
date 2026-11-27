"""Synthetic VCFs with known answers: designed coding variants of each consequence class (for annotation) and a
call set mixing true variants with typical artefacts (for filtering).

The designer works in CDS coordinates with the codon table and maps back to the genome; the annotator
(core_annotate) works from the genome and translates whole CDSs, so the two are independent code paths.
"""
from __future__ import annotations

import numpy as np

from .core_seq import BASES, CODON_TABLE
from .formats_aln import Variant
from .synth_genome import Genome

_COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _cds_to_genome(tx, i: int) -> int:
    """0-based genomic position of CDS index i (transcript direction)."""
    segs = tx.cds if tx.strand == "+" else tx.cds[::-1]
    for a, b in segs:
        n = b - a
        if i < n:
            return a + i if tx.strand == "+" else b - 1 - i
        i -= n
    raise IndexError("CDS index out of range")


def _safe(tx, i: int, width: int = 4) -> bool:
    """CDS index i lies at least `width` bases inside one CDS segment (no exon-boundary effects)."""
    g = _cds_to_genome(tx, i)
    return any(a + width <= g < b - width for a, b in tx.cds)


def _snv(tx, ref, i, new_base) -> Variant:
    g = _cds_to_genome(tx, i)
    alt = new_base if tx.strand == "+" else _COMP[new_base]
    return Variant(tx.seqid, g + 1, ref[tx.seqid][g], alt)


def design_coding_variants(g: Genome, seed: int = 4) -> tuple[list[Variant], list[str]]:
    """About two variants of each consequence class across the demo genes. Returns (variants, expected classes)."""
    rng = np.random.default_rng(seed)
    ref = g.ref
    out, cls = [], []
    for ti, tx in enumerate(g.transcripts):
        cds = tx.cds_seq(ref)
        n_cod = len(cds) // 3
        codons = [c for c in rng.permutation(np.arange(3, n_cod - 3)) if _safe(tx, 3 * c) and _safe(tx, 3 * c + 2)]
        want = ["synonymous", "missense", "stop_gained", "frameshift", "inframe_deletion"]
        if ti % 3 == 0:
            want.append("start_lost")
        for kind in want:
            v = None
            for c in codons:
                cod = cds[3 * c:3 * c + 3]
                aa = CODON_TABLE[cod]
                if kind in ("synonymous", "missense", "stop_gained"):
                    for pos in (2, 0, 1):
                        for b in BASES:
                            if b == cod[pos]:
                                continue
                            new = CODON_TABLE[cod[:pos] + b + cod[pos + 1:]]
                            ok = {"synonymous": new == aa, "missense": new not in (aa, "*"),
                                  "stop_gained": new == "*"}[kind]
                            if ok:
                                v = _snv(tx, ref, 3 * c + pos, b)
                                break
                        if v:
                            break
                elif kind in ("frameshift", "inframe_deletion"):
                    L = 1 if kind == "frameshift" else 3
                    gs = sorted(_cds_to_genome(tx, 3 * c + k) for k in range(L))
                    s = gs[0]
                    seq = ref[tx.seqid]
                    v = Variant(tx.seqid, s, seq[s - 1:s + L], seq[s - 1])
                if v:
                    codons.remove(c)
                    break
            if kind == "start_lost":
                v = _snv(tx, ref, 0, "C")
            if v:
                v.id = f"{tx.gene}:{kind}"
                out.append(v)
                cls.append(kind)
    # an intron variant in every multi-exon gene and two intergenic variants
    for tx in g.transcripts:
        if len(tx.cds) > 1:
            a = tx.cds[0][1]
            b = tx.cds[1][0]
            p = (a + b) // 2
            out.append(Variant(tx.seqid, p + 1, ref[tx.seqid][p], "A" if ref[tx.seqid][p] != "A" else "G",
                               id=f"{tx.gene}:intron"))
            cls.append("intron")
    for chrom, p in (("chr1", 150), ("chr2", 200)):
        out.append(Variant(chrom, p + 1, ref[chrom][p], "T" if ref[chrom][p] != "T" else "C", id="intergenic"))
        cls.append("intergenic")
    for v in out:
        v.qual, v.filter, v.fmt = 50.0, "PASS", {"GT": "0/1"}
    return out, cls


def filter_demo_vcf(seed: int = 6, n_true: int = 300, n_false: int = 120) -> tuple[list[Variant], np.ndarray]:
    """A call set with known labels: true SNVs / indels (Ti/Tv ~2.1, balanced strands, typical depth) plus artefacts
    (transversion-rich, strand-biased, low-quality, or in collapsed repeats with excess depth)."""
    rng = np.random.default_rng(seed)
    out, label = [], []
    lens = {"chr1": 180000, "chr2": 120000}
    ti_of = {"A": "G", "G": "A", "C": "T", "T": "C"}

    def snv(ti_prob):
        r = str(rng.choice(list(BASES)))
        a = ti_of[r] if rng.random() < ti_prob else str(rng.choice([b for b in BASES if b not in (r, ti_of[r])]))
        return r, a

    for i in range(n_true + n_false):
        true = i < n_true
        chrom = "chr1" if rng.random() < 0.6 else "chr2"
        pos = int(rng.integers(100, lens[chrom] - 100))
        if true:
            r, a = snv(0.68) if rng.random() < 0.9 else ("A", "AT")
            dp = int(rng.poisson(30))
            het = rng.random() < 0.6
            alt = int(rng.binomial(dp, 0.5 if het else 0.98))
            sb = [int(rng.binomial(dp - alt, 0.5)), 0, int(rng.binomial(alt, 0.5)), 0]
            qual = float(min(999, 12.0 * alt + rng.normal(0, 10)))
        else:
            r, a = snv(0.33)
            kind = rng.choice(["strand", "lowq", "repeat", "plausible"], p=[0.35, 0.35, 0.2, 0.1])
            dp = int(rng.poisson({"repeat": 90, "lowq": 9, "strand": 50, "plausible": 30}[kind]))
            alt = int(rng.binomial(dp, {"repeat": 0.15, "lowq": 0.25, "strand": 0.35, "plausible": 0.4}[kind]))
            af = 0.02 if kind == "strand" else 0.5  # strand artefacts: ALT reads almost all on one strand
            sb = [int(rng.binomial(dp - alt, 0.5)), 0, int(rng.binomial(alt, af)), 0]
            per_read = {"repeat": 4.0, "lowq": 0.0, "strand": 10.0, "plausible": 12.0}[kind]
            qual = float(max(1, per_read * alt + rng.normal(0, 8)) if kind != "lowq" else rng.uniform(3, 25))
        sb[1] = dp - alt - sb[0]
        sb[3] = alt - sb[2]
        v = Variant(chrom, pos, r, a, round(max(qual, 1.0), 2), "PASS",
                    {"DP": dp, "AF": round(alt / max(dp, 1), 3), "SB": ",".join(map(str, sb))})
        v.fmt = {"GT": "0/1" if alt < 0.8 * dp else "1/1", "AD": f"{dp - alt},{alt}", "DP": dp}
        out.append(v)
        label.append(true)
    order = np.lexsort(([v.pos for v in out], [v.chrom for v in out]))
    return [out[i] for i in order], np.array(label)[order]
