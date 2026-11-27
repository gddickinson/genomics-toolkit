"""Genomics & Variant Analysis Toolkit (genokit): from reads to variants and cancer genomics.

FASTQ QC, k-mer analysis, alignment, variant calling, VCF filtering, copy-number segmentation, purity, mutational
signatures and CRISPR guide design, with Snakemake, Nextflow and Docker examples. See INTERFACE.md for the full map.

Subpackages and modules:
- registry.py  Param, Tool, register(), get(), all_tools(): the tool registry everything else reads
- results.py   Result (metrics, images, tables, plots, notes; save to a folder)
- render.py    arrays -> PNG data URLs (colour maps, label colours, composites)
- io.py        input loaders by kind (fasta, fastq, sam, vcf, gff, table, bundle, ...)
- formats_*.py FASTA / FASTQ / GFF3 and SAM / VCF readers and writers
- core_*.py    the methods (alignment, mapping, pileup, calling, CBS, purity, signatures, CRISPR, popgen ...)
- synth_*.py   synthetic genomes, reads, variants and cancer data with ground truth for demos and tests
- tools/       one module per group of tools; importing it registers them
- cli.py       `python -m genokit list | help TOOL | run TOOL [FILE ...] | simulate DIR`
- web/         FastAPI app + static front end (`python run_web.py`)
"""
__version__ = "0.1.0"
