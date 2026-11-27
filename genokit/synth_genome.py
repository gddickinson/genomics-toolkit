"""Synthetic diploid genome with known truth: a random reference with protein-coding genes, germline variants and the
two haplotypes they produce (with a map from every haplotype base back to the reference).

Everything is seeded, so demos and tests see the same genome. Nothing here comes from a real organism.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .core_seq import CODON_TABLE, STOPS, revcomp
from .formats_aln import Variant
from .formats_seq import Transcript

SENSE = [c for c, a in CODON_TABLE.items() if a != "*" and c != "ATG"]


@dataclass
class Genome:
    ref: dict[str, str]
    transcripts: list[Transcript] = field(default_factory=list)
    variants: list[Variant] = field(default_factory=list)  # germline truth, fmt["GT"] = "0/1" | "1/1"
    haps: dict[str, list[str]] = field(default_factory=dict)  # chrom -> [haplotype 0, haplotype 1]
    hapmap: dict[str, list[np.ndarray]] = field(default_factory=dict)  # ref position of each hap base (-1 = inserted)
    hap_of: dict[tuple, int] = field(default_factory=dict)  # het variant key -> haplotype carrying the ALT

    @property
    def contigs(self) -> dict[str, int]:
        return {k: len(v) for k, v in self.ref.items()}


def random_dna(rng, n: int, gc: float = 0.42) -> str:
    p = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(np.array(list("ACGT"))[rng.choice(4, size=n, p=p)])


def _gene(rng, n_codons: int, n_exons: int) -> tuple[str, list[tuple[int, int]]]:
    """A gene region on its own strand: exons (CDS) separated by GT...AG introns. Returns (seq, CDS segments)."""
    cds = "ATG" + "".join(rng.choice(SENSE, size=n_codons - 2)) + str(rng.choice(STOPS))
    cuts = sorted(rng.choice(np.arange(30, len(cds) - 30), size=n_exons - 1, replace=False)) if n_exons > 1 else []
    pieces = np.split(np.array(list(cds)), cuts)
    seq, segs = "", []
    for i, p in enumerate(pieces):
        segs.append((len(seq), len(seq) + len(p)))
        seq += "".join(p)
        if i < len(pieces) - 1:
            seq += "GT" + random_dna(rng, int(rng.integers(60, 140))) + "AG"
    return seq, segs


def make_reference(lengths=(18000, 12000), genes_per_contig=(4, 3), gc=0.42, seed=1,
                   segdup: int = 400) -> tuple[dict[str, str], list[Transcript]]:
    """Random contigs chr1, chr2, ... with protein-coding genes on both strands and one near-identical segmental
    duplication per contig (2 % divergence), which gives aligners and guide designers a realistic repeat."""
    rng = np.random.default_rng(seed)
    ref, txs = {}, []
    gid = 0
    for ci, (L, ng) in enumerate(zip(lengths, genes_per_contig)):
        name = f"chr{ci + 1}"
        s = list(random_dna(rng, L, gc))
        slot = L // (ng + 1)
        for g in range(ng):
            gid += 1
            gseq, segs = _gene(rng, int(rng.integers(120, 260)), int(rng.integers(1, 4)))
            strand = "+" if rng.random() < 0.5 else "-"
            start = (g + 1) * slot - len(gseq) // 2
            if strand == "-":
                gseq = revcomp(gseq)
                segs = [(len(gseq) - b, len(gseq) - a) for a, b in segs][::-1]
            s[start:start + len(gseq)] = list(gseq)
            txs.append(Transcript(f"GENE{gid}.t1", f"GENE{gid}", name, strand,
                                  [(start + a, start + b) for a, b in segs]))
        if segdup:  # copy a stretch from the first quarter into the last tenth, with a few mismatches
            src = int(rng.integers(200, L // 4))
            dst = L - segdup - 150
            piece = s[src:src + segdup]
            for j in rng.choice(segdup, size=segdup // 50, replace=False):
                piece[j] = "ACGT"[("ACGT".index(piece[j]) + 1 + int(rng.integers(3))) % 4]
            s[dst:dst + segdup] = piece
        ref[name] = "".join(s)
    return ref, txs


def _left_normalised(seq: str, p: int, dele: str | None, ins: str | None) -> bool:
    """True when an indel at 0-based p cannot be shifted left (so its VCF form is already normalised)."""
    if dele is not None:
        return seq[p - 1] != seq[p + len(dele) - 1]
    return seq[p - 1] != ins[-1]


def make_variants(ref: dict[str, str], rate: float = 1 / 400, indel_frac: float = 0.15, hom_frac: float = 0.35,
                  seed: int = 2, min_gap: int = 12) -> list[Variant]:
    """Germline SNVs (Ti/Tv about 2) and short indels (1-6 bp), left-normalised, with genotypes 0/1 or 1/1."""
    rng = np.random.default_rng(seed)
    out = []
    for chrom, seq in ref.items():
        n = rng.poisson(rate * len(seq))
        pos = np.sort(rng.choice(np.arange(60, len(seq) - 60), size=n, replace=False))
        last = -10 ** 9
        for p in pos:
            p = int(p)
            if p - last < min_gap:
                continue
            gt = "1/1" if rng.random() < hom_frac else "0/1"
            if rng.random() < indel_frac:
                L = int(rng.integers(1, 7))
                if rng.random() < 0.5:  # deletion of seq[p:p+L]
                    if not _left_normalised(seq, p, seq[p:p + L], None):
                        continue
                    v = Variant(chrom, p, seq[p - 1:p + L], seq[p - 1])
                    last = p + L
                else:
                    ins = random_dna(rng, L)
                    if not _left_normalised(seq, p, None, ins):
                        continue
                    v = Variant(chrom, p, seq[p - 1], seq[p - 1] + ins)
                    last = p
            else:
                r = seq[p]
                ti = {"A": "G", "G": "A", "C": "T", "T": "C"}[r]
                alt = ti if rng.random() < 2 / 3 else str(rng.choice([b for b in "ACGT" if b not in (r, ti)]))
                v = Variant(chrom, p + 1, r, alt)
                last = p
            v.fmt = {"GT": gt}
            out.append(v)
    return out


def apply_variants(seq: str, variants: list[Variant]) -> tuple[str, np.ndarray]:
    """Apply (sorted, non-overlapping) VCF-style variants to one contig. Returns (new sequence, ref position of each
    new base, -1 for inserted bases)."""
    parts, posmap, cur = [], [], 0
    for v in sorted(variants, key=lambda x: x.pos):
        start = v.pos - 1  # 0-based first REF base
        parts.append(seq[cur:start])
        posmap.append(np.arange(cur, start))
        # shared first base (indels) or the substituted base (SNV)
        common = 1 if len(v.ref) != len(v.alt) else 0
        if common:
            parts.append(v.ref[0])
            posmap.append(np.array([start]))
            parts.append(v.alt[1:])
            posmap.append(np.full(len(v.alt) - 1, -1))
        else:
            parts.append(v.alt)
            posmap.append(np.arange(start, start + len(v.alt)))
        cur = start + len(v.ref)
    parts.append(seq[cur:])
    posmap.append(np.arange(cur, len(seq)))
    return "".join(parts), np.concatenate(posmap).astype(np.int64)


def build_haplotypes(g: Genome, seed: int = 3) -> Genome:
    """Fill g.haps / g.hapmap: 1/1 variants on both haplotypes, 0/1 on a random one (recorded in g.hap_of)."""
    rng = np.random.default_rng(seed)
    per = {c: ([], []) for c in g.ref}
    for v in g.variants:
        if v.fmt.get("GT") == "1/1":
            per[v.chrom][0].append(v)
            per[v.chrom][1].append(v)
        else:
            h = int(rng.integers(2))
            g.hap_of[v.key] = h
            per[v.chrom][h].append(v)
    for c, seq in g.ref.items():
        hs = [apply_variants(seq, per[c][h]) for h in (0, 1)]
        g.haps[c] = [h[0] for h in hs]
        g.hapmap[c] = [h[1] for h in hs]
    return g


def demo_genome(seed: int = 1, variant_rate: float = 1 / 400, lengths=(18000, 12000)) -> Genome:
    """The standard demo genome: 30 kb on two contigs, 7 genes, about 75 germline variants."""
    ref, txs = make_reference(lengths=lengths, seed=seed)
    g = Genome(ref, txs, make_variants(ref, rate=variant_rate, seed=seed + 1))
    return build_haplotypes(g, seed=seed + 2)
