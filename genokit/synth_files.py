"""Write the synthetic demo data set to disk, for the command line, the pipelines (Snakemake / Nextflow / the
pure-Python runner) and anyone who wants real files to try the tools on.

    python -m genokit simulate data/        # reference.fa, genes.gff3, reads.fastq, truth.vcf, README.txt
"""
from __future__ import annotations

from pathlib import Path

from .formats_aln import write_vcf
from .formats_seq import write_fasta, write_fastq, write_gff
from .synth_genome import demo_genome
from .synth_reads import simulate


def write_demo_files(outdir: Path, seed: int = 1, coverage: float = 25, adapter_frac: float = 0.05) -> list[Path]:
    """Synthetic diploid genome + 100 bp reads with adapters; returns the written paths."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    g = demo_genome(seed=seed)
    reads, _, _ = simulate(g, coverage=coverage, read_len=100, seed=seed + 40, adapter_frac=adapter_frac)
    files = {
        "reference.fa": write_fasta(g.ref),
        "genes.gff3": write_gff(g.transcripts),
        "reads.fastq": write_fastq(reads),
        "truth.vcf": write_vcf(g.variants, g.contigs, sample="TRUTH"),
        "README.txt": (f"Synthetic data from genokit (seed {seed}); not from any real organism.\n"
                       f"reference.fa  {len(g.ref)} contigs, {sum(g.contigs.values())} bp\n"
                       f"genes.gff3    {len(g.transcripts)} protein-coding genes\n"
                       f"reads.fastq   {len(reads)} single-end 100 bp reads, {coverage}x, "
                       f"{adapter_frac:.0%} with adapter read-through\n"
                       f"truth.vcf     {len(g.variants)} true germline variants with genotypes\n"),
    }
    paths = []
    for name, text in files.items():
        p = outdir / name
        p.write_text(text)
        paths.append(p)
    return paths
