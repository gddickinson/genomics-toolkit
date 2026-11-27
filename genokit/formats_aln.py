"""Alignment and variant text formats: SAM (aligned reads) and VCF (variant calls).

SAM: header lines (@SQ gives contig lengths) + one tab-separated record per read: QNAME FLAG RNAME POS MAPQ CIGAR
RNEXT PNEXT TLEN SEQ QUAL [TAGS]. POS is 1-based; we keep 0-based `pos` in Python.
VCF 4.2: ## meta lines, a #CHROM header, then CHROM POS ID REF ALT QUAL FILTER INFO [FORMAT SAMPLE...].
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
FLAG_UNMAPPED, FLAG_REVERSE, FLAG_SECONDARY, FLAG_DUPLICATE, FLAG_SUPPLEMENTARY = 4, 16, 256, 1024, 2048


@dataclass
class SamRecord:
    qname: str
    flag: int
    rname: str
    pos: int  # 0-based leftmost aligned reference position
    mapq: int
    cigar: str
    seq: str
    qual: str
    tags: list[str] = field(default_factory=list)

    @property
    def mapped(self):
        return not self.flag & FLAG_UNMAPPED and self.rname != "*"

    @property
    def reverse(self):
        return bool(self.flag & FLAG_REVERSE)

    def ops(self) -> list[tuple[int, str]]:
        return [(int(n), op) for n, op in CIGAR_RE.findall(self.cigar)] if self.cigar != "*" else []

    def ref_len(self) -> int:
        return sum(n for n, op in self.ops() if op in "MDN=X")

    def line(self) -> str:
        return "\t".join([self.qname, str(self.flag), self.rname, str(self.pos + 1 if self.mapped else 0),
                          str(self.mapq), self.cigar, "*", "0", "0", self.seq, self.qual, *self.tags])


@dataclass
class Sam:
    refs: dict[str, int]  # contig -> length from @SQ lines
    records: list[SamRecord]
    header: list[str] = field(default_factory=list)


def read_sam(text: str) -> Sam:
    refs, recs, header = {}, [], []
    for n, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        if line.startswith("@"):
            header.append(line)
            if line.startswith("@SQ"):
                d = dict(x.split(":", 1) for x in line.split("\t")[1:] if ":" in x)
                if "SN" in d and "LN" in d:
                    refs[d["SN"]] = int(d["LN"])
            continue
        f = line.split("\t")
        if len(f) < 11:
            raise ValueError(f"SAM: line {n} has {len(f)} columns; 11 mandatory tab-separated fields expected")
        recs.append(SamRecord(f[0], int(f[1]), f[2], int(f[3]) - 1, int(f[4]), f[5], f[9], f[10], f[11:]))
    if not refs:  # no header: infer contig extents from the reads
        for r in recs:
            if r.mapped:
                refs[r.rname] = max(refs.get(r.rname, 0), r.pos + r.ref_len())
    return Sam(refs, recs, header)


def write_sam(sam: Sam, program: str = "genokit") -> str:
    out = ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{k}\tLN:{v}" for k, v in sam.refs.items()]
    out.append(f"@PG\tID:{program}\tPN:{program}")
    out.extend(r.line() for r in sam.records)
    return "\n".join(out) + "\n"


# ---- VCF --------------------------------------------------------------------------------------------------------
@dataclass
class Variant:
    chrom: str
    pos: int  # 1-based, as in the file
    ref: str
    alt: str  # first ALT allele (multi-allelic sites are split into one Variant per ALT by read_vcf)
    qual: float | None = None
    filter: str = "."
    info: dict = field(default_factory=dict)
    id: str = "."
    fmt: dict = field(default_factory=dict)  # first sample's FORMAT fields, e.g. {"GT": "0/1", "AD": "10,8"}

    @property
    def is_snv(self):
        return len(self.ref) == 1 and len(self.alt) == 1

    @property
    def key(self):
        return (self.chrom, self.pos, self.ref, self.alt)


@dataclass
class Vcf:
    variants: list[Variant]
    meta: list[str] = field(default_factory=list)
    samples: list[str] = field(default_factory=list)


def _info(col: str) -> dict:
    if col in (".", ""):
        return {}
    out = {}
    for kv in col.split(";"):
        k, _, v = kv.partition("=")
        out[k] = v if _ else True
    return out


def read_vcf(text: str) -> Vcf:
    meta, samples, vs = [], [], []
    for n, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        if line.startswith("##"):
            meta.append(line)
            continue
        if line.startswith("#"):
            samples = line.rstrip().split("\t")[9:]
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            raise ValueError(f"VCF: line {n} has {len(f)} columns; 8 mandatory tab-separated fields expected")
        fmt = {}
        if len(f) >= 10:
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        qual = None if f[5] == "." else float(f[5])
        for alt in f[4].split(","):
            vs.append(Variant(f[0], int(f[1]), f[3].upper(), alt.upper(), qual, f[6], _info(f[7]), f[2], dict(fmt)))
    return Vcf(vs, meta, samples)


def _fmt_info(info: dict) -> str:
    if not info:
        return "."
    return ";".join(k if v is True else f"{k}={v}" for k, v in info.items())


def write_vcf(variants: list[Variant], contigs: dict[str, int] | None = None, sample: str | None = None,
              meta: list[str] | None = None) -> str:
    out = ["##fileformat=VCFv4.2", "##source=genokit"]
    out += [f"##contig=<ID={k},length={v}>" for k, v in (contigs or {}).items()]
    out += list(meta or [])
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if sample:
        cols += ["FORMAT", sample]
    out.append("\t".join(cols))
    for v in variants:
        q = "." if v.qual is None else f"{v.qual:.2f}"
        row = [v.chrom, str(v.pos), v.id, v.ref, v.alt, q, v.filter, _fmt_info(v.info)]
        if sample:
            keys = list(v.fmt) or ["GT"]
            row += [":".join(keys), ":".join(str(v.fmt.get(k, ".")) for k in keys)]
        out.append("\t".join(row))
    return "\n".join(out) + "\n"
