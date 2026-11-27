# INTERFACE: navigation map

genokit = Genomics & Variant Analysis Toolkit. 21 tools in 6 areas; every tool = work functions (core_*.py or the tool
module) + a `_demo()` with synthetic ground truth + `_run()` building a Result + `register(Tool(...))`.

## Top level
| Path | Purpose |
|---|---|
| `README.md` | Overview, tool table, quick start, web app, CLI, pipelines, Python API, validation summary |
| `CLAUDE.md` | Collaboration notes (read this map first; files < 500 lines) |
| `ROADMAP.md`, `SESSION_LOG.md` | Plans (Done / Next / Ideas) and dated session entries |
| `docs/usage_guide.md` | Inputs per tool, parameters that matter, CLI and Python worked examples |
| `docs/methods.md` | Per tool: algorithm, assumptions, validation as measured, references |
| `docs/img/` | Screenshots used by the README |
| `run_web.py` | Start the web app on http://127.0.0.1:8274 (`--host` only for containers) |
| `app.sh`, `start.sh`, `stop.sh`, `Start.command`, `Stop.command` | Start/stop the web app in the background (`./app.sh start\|stop\|status\|restart [--port N] [--open]`; pid, port and log in `.run/`, git-ignored); first start creates `.venv` if needed; the `.command` files are the macOS double-click versions |
| `Dockerfile` | Container image (python:3.12-slim + genokit; entrypoint `python -m genokit`) |
| `pipelines/` | `Snakefile` + `config.yaml` (Snakemake), `main.nf` (Nextflow DSL2), `README.md` (workflow managers, containers) |
| `pyproject.toml`, `requirements*.txt` | Package metadata, pinned dependencies (numpy, scipy, scikit-learn, pandas, fastapi ...) |

## Package `genokit/`: framework
| Module | Contents |
|---|---|
| `registry.py` | `Param`, `Tool` (resolve, execute, describe), `register`, `get`, `all_tools`, `areas`, `LEVELS` |
| `results.py` | `Result`: `metric`, `image`, `table`, `plot`, `note`, `attach` (output files such as SAM/VCF), `to_dict`, `save` |
| `render.py` | Arrays -> PNG data URLs (colour maps) |
| `io.py` | Loaders by input kind: `load_fasta`, `load_fastq`, `load_sam` (rejects BAM), `load_vcf`, `load_gff`, `load_table`, `load_bundle_files` (several files or a .zip -> dict by kind), `kind_of`, `load`, `load_path`, `load_paths`; gzip handled |
| `formats_seq.py` | `read_fasta`/`write_fasta`, `Reads` + `read_fastq`/`write_fastq`, `Transcript` (CDS segments, `cds_seq`) + `read_gff`/`write_gff` |
| `formats_aln.py` | `SamRecord` (ops, ref_len, flags), `Sam`, `read_sam`/`write_sam`; `Variant`, `Vcf`, `read_vcf` (splits multi-allelic), `write_vcf` |
| `core_util.py` | `split_truth` (demo dict vs upload), `need` (missing-file errors), `pr_metrics`, `fmt` |
| `cli.py` / `__main__.py` | `python -m genokit list / help TOOL / run TOOL [FILE ...] [-p k=v] [-o DIR] / simulate DIR` |
| `glossary.py` | Merges `TERMS` from `glossary_core.py` (reads, alignment, variants, pipelines), `glossary_cancer.py`, `glossary_signatures.py`, `glossary_editing.py` |
| `workflows.py` | `WORKFLOWS`: 6 end-to-end tasks with roles and steps |

## Methods (`core_*.py`)
| Module | Key functions |
|---|---|
| `core_seq.py` | `revcomp`, `encode`/`decode`, `gc_fraction`, `translate`, `CODON_TABLE`, `is_transition`, Phred conversions, `kmer_codes`, `kmer_matrix_codes`, `canonical`, `kmer_to_str` |
| `core_qc.py` | `to_matrix`, `per_position_quality`, `adapter_positions` (cutadapt-style), `adapter_content` (FastQC-style), `overrepresented_kmers`, `duplication_fraction`, `quality_trim_points` (BWA rule), `trim_reads`, `ADAPTERS` |
| `core_align.py` | `align(a, b, mode=global/local/fit, ...)` Gotoh affine-gap DP, row-vectorised -> `Alignment` (score, aligned strings, CIGAR, identity); `midline` |
| `core_mapper.py` | `build_index` (sorted k-mers), `seed_votes`, `map_reads` (vote, ungapped or banded fit alignment, MAPQ) -> `Sam`; `placement_accuracy` |
| `core_pileup.py` | `build_pileup(sam, ref, min_mapq, min_bq)` -> `Pileup` (observations, depth, normalised indel counts; `counts`, `strand_counts`) |
| `core_variants.py` | `normalize` (left-align indels), `norm_key`, `compare` (precision/recall/F1 by SNV/indel, GT concordance), `site_log_likelihoods`, `genotype_priors`, `posterior`, `phred`, `pl_values`, `ti_tv` |
| `core_germline.py` | `snv_candidates`, `snv_loglik` (vectorised), `indel_loglik`, `call_germline` |
| `core_annotate.py` | `annotate(variant, transcripts, ref)` -> `Annotation` (consequence, impact, HGVS c./p.), `IMPACT` |
| `core_cbs.py` | `segment` (circular binary segmentation with permutation test), `max_arc_z`, `merge_close`, `robust_sd`, `breakpoint_scores` |
| `core_purity.py` | `fit_purity_ploidy` (grid search, integer total/minor CN), `folded_baf`, `vaf_from_ccf`, `ccf_point`, `cluster_ccf` (binomial mixture EM + BIC) |
| `core_signatures.py` | `sbs_type`, `catalogue` (SBS96), `context_opportunities`, `cosine`, `match_signatures` (Hungarian), `extract` (NMF + bootstrap), `choose_k` (stability), `refit_sample`/`refit` (NNLS + backward elimination + bootstrap), table conversions |
| `core_crispr.py` | `find_guides` (NGG both strands), `heuristic_score`, `off_targets` (vectorised mismatch scan, NGG/NAG), `mit_score`, `specificity` |
| `core_popgen.py` | `geno_counts`, `allele_freq`, `hwe_exact` (Wigginton), `hwe_table`, `fst_hudson`, `genotype_pca`, `p_distance`, `jukes_cantor`, `neighbour_joining`, `splits`, `robinson_foulds` |

## Synthetic data (`synth_*.py`, all seeded)
| Module | Contents |
|---|---|
| `synth_genome.py` | `Genome`, `make_reference` (contigs, genes on both strands, segmental duplication), `make_variants` (SNVs Ti/Tv ~2, left-normalised indels), `apply_variants`, `build_haplotypes`, `demo_genome` |
| `synth_reads.py` | `simulate` (reads from haplotypes with quality profile, errors, adapters, duplicates, somatic mutations at purity x CCF; true SAM alignments), `Somatic`, `quality_matrix`, `ADAPTER` |
| `synth_variants.py` | `design_coding_variants` (one per consequence class), `filter_demo_vcf` (real + artefact records) |
| `synth_cancer.py` | `somatic_demo` (tumour / normal SAM), `tmb_demo`, `bins_demo` (CN bins with BAF), `segments_demo`, `clonal_demo`, `expected_ratio`, `expected_baf` |
| `synth_signatures.py` | `synthetic_signatures` (SYN-A..F, not COSMIC), `synthetic_catalogues`, `plant_mutations` |
| `synth_popgen.py` | `balding_nichols` (populations + planted HWE violations), `random_tree`, `jc69_tree` |
| `synth_files.py` | `write_demo_files` (reference.fa, genes.gff3, reads.fastq, truth.vcf) for `simulate` and the pipelines |

## Tools (`genokit/tools/`, import order = page order)
| Module | Tool ids (level) | Area |
|---|---|---|
| `reads.py` | `fastq_qc` (routine), `fastq_trim` (routine) | Reads & QC |
| `kmers.py` | `kmer_spectrum` (advanced; `kmer_histogram`, `fit_spectrum`) | Reads & QC |
| `alignment.py` | `pairwise_align` (routine), `read_mapper` (routine) | Alignment & coverage |
| `coverage.py` | `coverage_stats` (routine; `mark_duplicates`, `depth_arrays`) | Alignment & coverage |
| `germline.py` | `genotype_likelihood` (routine), `germline_caller` (routine) | Germline variants |
| `vcf_tools.py` | `vcf_filter` (routine; `fisher_strand`, `apply_filters`), `variant_annotate` (routine) | Germline variants |
| `somatic.py` | `somatic_caller` (advanced; `call_somatic`, `pick_pair`), `tmb` (routine; `compute_tmb`) | Cancer genomics |
| `copynumber.py` (+ `clonal.py`) | `cnv_segment` (advanced; `log2_ratios`, `segment_bins`), `purity_ploidy` (advanced), `clonal_ccf` (advanced) | Cancer genomics |
| `signatures.py` | `sbs96_catalog`, `signatures_extract`, `signatures_refit` (all advanced) | Mutational signatures |
| `crispr.py` | `crispr_guides` (routine) | Editing, populations & phylogeny |
| `popgen.py` | `popgen_pca` (routine), `nj_tree` (routine) | Editing, populations & phylogeny |

## Web (`genokit/web/`)
| File | Contents |
|---|---|
| `app.py` | FastAPI: `/api/info`, `/api/tools`, `/api/demo/{id}` (cached), POST `/api/run/{id}` (one file, or several / a .zip for bundle tools), `/api/glossary`, `/api/workflows`, `/api/docs/{readme,usage,methods}`; `STATIC_ENDPOINTS` |
| `static/core.js`, `style.css` | Shared kit (do not edit) |
| `static/main.js`, `home.js`, `tools.js` (catalogue, tool page, multi-file upload), `result.js`, `plot.js`, `md.js`, `docs.js`, `workflows.js`, `static_api.js` | Pages and rendering |
| `static/background.js` | Faint drifting DNA double helices (off under prefers-reduced-motion) |
| `static/icon.svg`, `style_app.css` | Double-helix icon; accent colours and app styles |

## Scripts
| File | Purpose |
|---|---|
| `scripts/build_static.py` | Export the static demo site (real API responses as JSON) |
| `scripts/screenshots.py` | Playwright smoke test of routes; `--shots` writes docs/img/*.png |
| `scripts/run_pipeline.py` | Pure-Python make-like runner of the germline DAG (same steps as Snakefile / main.nf); `evaluate` vs truth.vcf |

## Tests (`tests/`)
`test_registry.py` (contract: docs, demos, params, workflows, CLI), `test_web.py` (API, static build, JS), `test_io.py`
(every input kind), `test_reads.py`, `test_alignment.py`, `test_germline.py`, `test_cancer.py`, `test_signatures.py`,
`test_editing_popgen.py` (quantitative checks vs truth + edge cases), `test_pipeline.py` (end-to-end DAG, incremental
re-run, consistency with the Snakefile and main.nf).

## Data flow
```
FASTQ --fastq_qc / fastq_trim--> trimmed FASTQ --read_mapper (core_mapper)--> SAM --coverage_stats
SAM + FASTA --core_pileup--> Pileup --germline_caller (core_germline)--> VCF --vcf_filter--> VCF
VCF + FASTA + GFF3 --variant_annotate (core_annotate)--> annotated VCF --tmb
tumour SAM + normal SAM --somatic_caller--> somatic VCF --sbs96_catalog--> SBS96 table --signatures_extract / _refit
bins table --cnv_segment (core_cbs)--> segments --purity_ploidy (core_purity)--> purity, ploidy, CN --clonal_ccf
FASTA --crispr_guides (core_crispr); genotype table --popgen_pca; aligned FASTA --nj_tree (core_popgen)
Every tool: registry -> CLI (cli.py), web API (web/app.py), static site (build_static.py), tests.
```
