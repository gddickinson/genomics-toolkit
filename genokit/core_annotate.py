"""Variant consequence annotation against a GFF gene model (the core of VEP / SnpEff, for protein-coding transcripts).

For a variant inside a CDS segment the CDS is rebuilt with the ALT allele, both versions are translated and compared:
synonymous, missense, stop_gained (nonsense), stop_lost, start_lost, frameshift, inframe insertion / deletion.
Outside CDS: splice_region (within 3 bp of an exon boundary, intronic side), intron, intergenic.
"""
from __future__ import annotations

from dataclasses import dataclass

from .core_seq import AA3, revcomp, translate
from .formats_aln import Variant
from .formats_seq import Transcript

IMPACT = {"frameshift": "HIGH", "stop_gained": "HIGH", "stop_lost": "HIGH", "start_lost": "HIGH",
          "splice_region": "MODERATE", "missense": "MODERATE", "inframe_deletion": "MODERATE",
          "inframe_insertion": "MODERATE", "synonymous": "LOW", "intron": "MODIFIER", "intergenic": "MODIFIER",
          "complex": "MODERATE"}


@dataclass
class Annotation:
    gene: str
    transcript: str
    consequence: str
    hgvs_c: str = ""
    hgvs_p: str = ""

    @property
    def impact(self):
        return IMPACT.get(self.consequence, "MODIFIER")


def _cds_index(tx: Transcript, gpos: int) -> int | None:
    """0-based CDS coordinate (in transcript direction) of 0-based genomic position, or None if not coding."""
    done = 0
    segs = tx.cds if tx.strand == "+" else tx.cds[::-1]
    for a, b in segs:
        if a <= gpos < b:
            return done + (gpos - a if tx.strand == "+" else b - 1 - gpos)
        done += b - a
    return None


def _p3(aa: str) -> str:
    return "".join(AA3.get(x, "Xaa") for x in aa)


def annotate(v: Variant, txs: list[Transcript], ref: dict[str, str]) -> list[Annotation]:
    out = []
    start = v.pos - 1  # 0-based first REF base
    end = start + len(v.ref)
    for tx in txs:
        if tx.seqid != v.chrom or end <= tx.start - 3 or start >= tx.end + 3:
            continue
        out.append(_annotate_tx(v, tx, ref, start, end))
    return out or [Annotation("", "", "intergenic")]


def _annotate_tx(v, tx, ref, start, end) -> Annotation:
    # shared padding base of an indel is not changed: look at the bases actually altered
    pad = 1 if len(v.ref) != len(v.alt) and v.ref[0] == v.alt[0] else 0
    cstart = start + pad
    changed = range(cstart, max(end, cstart + 1))
    in_cds = [any(a <= p < b for a, b in tx.cds) for p in changed]
    if not any(in_cds):
        bounds = [x for a, b in tx.cds for x in (a, b)][1:-1]
        near = any(abs(p - x) <= 3 or abs(p + 1 - x) <= 3 for p in changed for x in bounds)
        return Annotation(tx.gene, tx.id, "splice_region" if near else
                          ("intron" if tx.start <= cstart < tx.end else "intergenic"))
    if not all(in_cds):
        return Annotation(tx.gene, tx.id, "complex")
    seq = ref[v.chrom]
    mutated = seq[:start] + v.alt + seq[end:]
    shift = len(v.alt) - len(v.ref)
    # rebuild the CDS from the mutated genome; segments after the variant move by `shift`
    segs = []
    for a, b in tx.cds:
        if b <= start:
            segs.append((a, b))
        elif a > end:
            segs.append((a + shift, b + shift))
        else:
            segs.append((a, b + shift))
    cds0 = tx.cds_seq(ref)
    s1 = "".join(mutated[a:b] for a, b in segs)
    cds1 = revcomp(s1) if tx.strand == "-" else s1
    ci = _cds_index(tx, cstart if tx.strand == "+" else max(changed))
    if len(v.ref) == len(v.alt) == 1:
        r, a = (v.ref, v.alt) if tx.strand == "+" else (revcomp(v.ref), revcomp(v.alt))
        hgvs_c = f"c.{ci + 1}{r}>{a}"
    elif shift < 0:
        hgvs_c = f"c.{ci + 1}_{ci - shift}del" if -shift > 1 else f"c.{ci + 1}del"
    else:
        hgvs_c = f"c.{ci}_{ci + 1}ins{v.alt[1:] if tx.strand == '+' else revcomp(v.alt[1:])}"
    p0 = translate(cds0)
    codon = ci // 3
    if shift % 3:
        p1 = translate(cds1)
        k = next((i for i, (x, y) in enumerate(zip(p0, p1)) if x != y), codon)
        return Annotation(tx.gene, tx.id, "frameshift", hgvs_c, f"p.{_p3(p0[k])}{k + 1}fs")
    p1 = translate(cds1)
    if p0[0] == "M" and p1[:1] != "M":
        return Annotation(tx.gene, tx.id, "start_lost", hgvs_c, "p.Met1?")
    stop0 = p0.find("*")
    stop1 = p1.find("*")
    if stop1 != -1 and (stop0 == -1 or stop1 < stop0) and shift == 0:
        return Annotation(tx.gene, tx.id, "stop_gained", hgvs_c, f"p.{_p3(p0[stop1])}{stop1 + 1}Ter")
    if stop0 != -1 and codon == stop0 and (len(p1) <= stop0 or p1[stop0] != "*"):
        return Annotation(tx.gene, tx.id, "stop_lost", hgvs_c, f"p.Ter{stop0 + 1}ext")
    if shift < 0:
        return Annotation(tx.gene, tx.id, "inframe_deletion", hgvs_c, f"p.{_p3(p0[codon])}{codon + 1}del")
    if shift > 0:
        return Annotation(tx.gene, tx.id, "inframe_insertion", hgvs_c, f"p.{_p3(p0[codon])}{codon + 1}ins")
    if p0 == p1:
        return Annotation(tx.gene, tx.id, "synonymous", hgvs_c, f"p.{_p3(p0[codon])}{codon + 1}=")
    k = next(i for i, (x, y) in enumerate(zip(p0, p1)) if x != y)
    if p1[k] == "*":
        return Annotation(tx.gene, tx.id, "stop_gained", hgvs_c, f"p.{_p3(p0[k])}{k + 1}Ter")
    return Annotation(tx.gene, tx.id, "missense", hgvs_c, f"p.{_p3(p0[k])}{k + 1}{_p3(p1[k])}")
