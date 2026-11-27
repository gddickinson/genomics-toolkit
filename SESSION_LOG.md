# Session log

## 2026-11-27: start/stop scripts
- `Start.command` / `Stop.command`: double-click in Finder (macOS); tested through `open` (Terminal), first run built `.venv`.
- `./start.sh`, `./stop.sh` and `./app.sh start|stop|status|restart` (background server, `.run/` pid/port/log,
  first start creates `.venv` if no Python has the requirements). Checked: start, already-running, custom port,
  port held by another program (refuses, never stops it), stopping a server started outside the script, fresh `.venv`.

## 2026-11-27: project created and first full build
- Scaffolded from the shared analysis-toolkit template (registry -> CLI / web / static demo / tests); removed the
  example spot-detection tool and template synth module.
- **Foundation:** sequence utilities (`core_seq`), FASTA/FASTQ/GFF3 and SAM/VCF readers-writers (`formats_*`), new
  input kinds in `io.py` (fasta, fastq, sam, vcf, gff, bundle of several files or a .zip; gzip), `Result.attach` for
  output files (SAM, VCF, FASTQ, Newick), multi-file CLI runs and uploads, `python -m genokit simulate`.
- **Synthetic truth:** 30 kb two-contig diploid genome with 7 genes, segmental duplications and 77 germline variants;
  read simulator with quality profiles, errors, adapters, duplicates, somatic mutations at purity x CCF and true
  alignments; designed coding variants; artefact-laden VCF; cancer CN bins / segments / clones; synthetic (non-COSMIC)
  signatures; Balding-Nichols populations; JC69 trees.
- **21 tools, 6 areas** (13 routine, 8 advanced): fastq_qc, fastq_trim, kmer_spectrum, pairwise_align, read_mapper,
  coverage_stats, genotype_likelihood, germline_caller, vcf_filter, variant_annotate, somatic_caller, tmb,
  cnv_segment, purity_ploidy, clonal_ccf, sbs96_catalog, signatures_extract, signatures_refit, crispr_guides,
  popgen_pca, nj_tree. Cancer and signatures/editing/popgen areas were built in parallel by two sub-agents working
  on separate files, then merged and checked.
- **Pipelines:** `pipelines/Snakefile` (+ config.yaml), `pipelines/main.nf` (Nextflow DSL2), `Dockerfile`,
  `pipelines/README.md` (workflow managers and containers), `scripts/run_pipeline.py` (same DAG, make-like,
  tested). Snakemake / Nextflow / Docker are not installed here: those files were checked by reading only.
- **Decisions:** text SAM only (no pysam dependency; BAM gives a clear conversion message); no COSMIC data bundled
  (licence), users supply signature matrices; vcf_filter default FS cutoff 30 (GATK's 60 lets one-sided ALT
  artefacts at ~30x through); MAPQ in read_mapper is a documented heuristic; CRISPR on-target score is a transparent
  heuristic, not Doench.
- **Measured validation (demo data):** read_mapper 99.8 % correctly placed; germline_caller precision 0.94 / recall
  0.96 (pipeline PASS calls 1.00 / 0.95); vcf_filter precision 0.71 -> 0.93 at recall 1.00; variant_annotate 44/44;
  kmer genome size -0.7 %; somatic precision 1.00 / recall 0.77; TMB exact; CBS breakpoints 1.00 / 1.00; purity 0.65
  and ploidy 2.54 exact; clonal ARI 0.91; NMF k = 4, cosine 0.996; refit error 0.009; CRISPR planted off-targets 5/5;
  HWE planted 20/20; NJ RF distance 0.
- 154 tests pass in ~20 s; ruff clean; every file < 500 lines. Glossary 114 terms; 6 workflows.
- **Next:** paired-end support, indel realignment, somatic indels + panel of normals, GC correction for CN bins, run
  the Snakemake/Nextflow/Docker files in CI (see ROADMAP.md).
