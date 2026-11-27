# Genomics & Variant Analysis Toolkit: Roadmap

## Done
- [x] Tool registry, CLI, web app (tool pages with tooltips and help), static demo site, tests
- [x] Genomics input kinds: fasta, fastq, sam (text), vcf, gff, table, bundle (several files or a .zip), gzip support
- [x] Synthetic diploid genome with genes, germline variants, haplotypes; read simulator with true alignments
- [x] 21 tools in 6 areas (13 routine, 8 advanced), each scored against synthetic truth
- [x] Germline pipeline as Snakefile, Nextflow DSL2, Dockerfile, plus a tested pure-Python DAG runner
- [x] 6 workflows, 110+ glossary terms, usage guide, methods with measured validation

## Next
- [ ] Paired-end reads: mate-aware mapping, insert-size QC, paired duplicate marking
- [ ] Local realignment / simple haplotype assembly around indels to remove the germline caller's clustered false SNVs
- [ ] Somatic indels and a panel-of-normals filter in somatic_caller
- [ ] GC-content and mappability correction of bins before cnv_segment
- [ ] Run the Snakefile and main.nf in CI with Snakemake / Nextflow installed; build and smoke-test the Docker image
- [ ] Optional pysam path for BAM/CRAM input (graceful fallback to text SAM)

## Ideas
- [ ] Interactive pileup / genotype-likelihood simulator page in the browser
- [ ] HMM copy-number caller as an alternative to CBS; allele-specific segmentation
- [ ] Indel and doublet-base signatures (ID83, DBS78); opportunity-normalised catalogues
- [ ] RNA-seq splice-aware alignment teaching tool; long-read error profiles
- [ ] Doench-style on-target model trained on public data (with clear licensing)
