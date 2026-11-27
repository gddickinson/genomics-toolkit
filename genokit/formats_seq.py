"""Plain-text sequence formats: FASTA, FASTQ and a GFF3 gene model (genes -> transcripts -> CDS segments).

Readers take a str and return simple Python objects; writers return a str. No external parser (Biopython, pysam) needed.
"""
from __future__ import annotations

from dataclasses import dataclass, field


# ---- FASTA ------------------------------------------------------------------------------------------------------
def read_fasta(text: str) -> dict[str, str]:
    """{name: sequence} in file order; the name is the first word after '>'. Sequences are upper-cased."""
    seqs, name, buf = {}, None, []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf).upper()
            name = line[1:].split()[0] if len(line) > 1 else f"seq{len(seqs) + 1}"
            buf = []
        else:
            if name is None:
                raise ValueError("FASTA: sequence data before the first '>' header line")
            buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    if not seqs:
        raise ValueError("FASTA: no '>' records found")
    return seqs


def write_fasta(seqs: dict[str, str], width: int = 70) -> str:
    out = []
    for name, s in seqs.items():
        out.append(f">{name}")
        out.extend(s[i:i + width] for i in range(0, len(s), width))
    return "\n".join(out) + "\n"


# ---- FASTQ ------------------------------------------------------------------------------------------------------
@dataclass
class Reads:
    """A FASTQ file: parallel lists of names, sequences and Phred+33 quality strings."""
    names: list[str] = field(default_factory=list)
    seqs: list[str] = field(default_factory=list)
    quals: list[str] = field(default_factory=list)

    def __len__(self):
        return len(self.seqs)

    def append(self, name, seq, qual):
        self.names.append(name)
        self.seqs.append(seq)
        self.quals.append(qual)


def read_fastq(text: str) -> Reads:
    lines = [ln.rstrip("\r") for ln in text.split("\n")]
    while lines and not lines[-1].strip():
        lines.pop()
    if len(lines) % 4:
        raise ValueError("FASTQ: number of lines is not a multiple of 4 (each record is @name, sequence, +, quality)")
    r = Reads()
    for i in range(0, len(lines), 4):
        h, s, p, q = lines[i:i + 4]
        if not h.startswith("@") or not p.startswith("+"):
            raise ValueError(f"FASTQ: record at line {i + 1} does not start with '@' / has no '+' line")
        if len(s) != len(q):
            raise ValueError(f"FASTQ: sequence and quality lengths differ at line {i + 1}")
        r.append(h[1:].split()[0], s.strip().upper(), q.strip())
    return r


def write_fastq(reads: Reads) -> str:
    return "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in zip(reads.names, reads.seqs, reads.quals))


# ---- GFF3 gene model --------------------------------------------------------------------------------------------
@dataclass
class Transcript:
    id: str
    gene: str
    seqid: str
    strand: str
    cds: list[tuple[int, int]]  # 0-based half-open CDS segments, sorted by genomic start

    @property
    def start(self):
        return self.cds[0][0]

    @property
    def end(self):
        return self.cds[-1][1]

    def cds_seq(self, genome: dict[str, str]) -> str:
        from .core_seq import revcomp
        s = "".join(genome[self.seqid][a:b] for a, b in self.cds)
        return revcomp(s) if self.strand == "-" else s


def _attrs(col: str) -> dict:
    out = {}
    for kv in col.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def read_gff(text: str) -> list[Transcript]:
    """Transcripts built from CDS lines (Parent = transcript id); gene name from the mRNA's Parent or Name if given."""
    cds: dict[str, list] = {}
    meta: dict[str, tuple] = {}
    gene_of: dict[str, str] = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            raise ValueError("GFF: expected 9 tab-separated columns per feature line")
        seqid, _, ftype, start, end, _, strand, _, attr = f[:9]
        a = _attrs(attr)
        if ftype in ("mRNA", "transcript"):
            gene_of[a.get("ID", "")] = a.get("Name") or a.get("Parent") or a.get("ID", "")
        elif ftype == "CDS":
            parent = a.get("Parent") or a.get("ID") or f"tx{len(cds)}"
            cds.setdefault(parent, []).append((int(start) - 1, int(end)))
            meta[parent] = (seqid, strand)
    out = []
    for tid, segs in cds.items():
        seqid, strand = meta[tid]
        out.append(Transcript(tid, gene_of.get(tid, tid), seqid, strand, sorted(segs)))
    return out


def write_gff(transcripts: list[Transcript]) -> str:
    out = ["##gff-version 3"]
    for t in transcripts:
        out.append(f"{t.seqid}\tgenokit\tgene\t{t.start + 1}\t{t.end}\t.\t{t.strand}\t.\tID={t.gene};Name={t.gene}")
        out.append(f"{t.seqid}\tgenokit\tmRNA\t{t.start + 1}\t{t.end}\t.\t{t.strand}\t.\tID={t.id};Parent={t.gene}")
        done = 0  # phase = bases to skip to reach the next codon start, counted in transcript order
        for a, b in (t.cds if t.strand == "+" else t.cds[::-1]):
            out.append(f"{t.seqid}\tgenokit\tCDS\t{a + 1}\t{b}\t.\t{t.strand}\t{(3 - done % 3) % 3}\tParent={t.id}")
            done += b - a
    return "\n".join(out) + "\n"
