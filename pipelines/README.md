# Pipelines: workflow managers and containers

The tools in genokit are single steps. Real analyses chain many steps (QC, trimming, alignment, calling,
filtering, annotation) over many samples, on laptops, clusters and clouds. Two kinds of software make that
reproducible: **workflow managers** decide what to run and in which order; **containers** fix the software
environment each step runs in. This folder runs the germline pipeline with both.

```
reads.fastq ──> fastq_qc
     └────────> fastq_trim ──> read_mapper ──> coverage_stats
reference.fa ───────────────┘       └──────> germline_caller ──> vcf_filter ──> variant_annotate
genes.gff3 ─────────────────────────────────────────────────────────────────────────┘
```

| File | What it is |
|---|---|
| `Snakefile` + `config.yaml` | The pipeline in Snakemake (Python-based, file-driven rules) |
| `main.nf` | The same pipeline in Nextflow DSL2 (channel/dataflow based) |
| `../Dockerfile` | Container image with Python and genokit installed |
| `../scripts/run_pipeline.py` | The same DAG in ~150 lines of plain Python (runs in the tests, no installs needed) |

## Workflow managers in one page

A pipeline is a **directed acyclic graph (DAG)**: each step consumes files made by earlier steps. A workflow manager:

- **Works out the order** from inputs and outputs, and runs independent steps in parallel (`fastq_qc` and
  `fastq_trim` above).
- **Re-runs only what changed.** Change the trimming cutoff and only trimming and the steps after it re-run; the
  QC result is reused. `run_pipeline.py` does the same with file timestamps (run it twice: the second run says
  "up to date").
- **Scales out.** The same pipeline runs on a laptop, a SLURM/SGE cluster or cloud batch services by changing a
  profile or executor, not the pipeline.
- **Records provenance:** logs per step, the exact command, resources used, reports.

**Snakemake** (Mölder et al. 2021) is written like Make with Python: each `rule` lists `input`, `output` and a
`shell` command; Snakemake works backwards from the requested target (`rule all`). It suits people who think in
files.

**Nextflow** (Di Tommaso et al. 2017) connects `process`es with **channels** (streams of files or values); the
`workflow` block wires them together. Each task runs in its own work directory, which makes resuming
(`-resume`) and running on clouds robust. nf-core (Ewels et al. 2020) publishes community pipelines in this style
(e.g. nf-core/sarek for germline and somatic variant calling).

## Containers in one page

"It works on my machine" fails in science when library versions differ. A **container image** packages an
operating-system layer, Python and every dependency at fixed versions; a **container** is a running copy of it.
**Docker** builds and runs images; **Apptainer/Singularity** runs the same images on HPC clusters without root
access. Workflow managers can run every step inside a container, so each step's environment is fixed and the same
everywhere.

## Running

From the repository root:

```bash
# plain Python (no workflow manager needed)
python scripts/run_pipeline.py --workdir pipeline_out          # add --subprocess to call the CLI per step

# Snakemake
snakemake -s pipelines/Snakefile --cores 2 -n                  # dry run: list the jobs
snakemake -s pipelines/Snakefile --cores 2

# Nextflow
nextflow run pipelines/main.nf                                  # results in pipeline_out/nf
nextflow run pipelines/main.nf --data my_data -resume           # your own reference.fa, genes.gff3, reads.fastq

# Containers
docker build -t genokit:0.1.0 .
docker run --rm -v "$PWD":/work genokit:0.1.0 simulate data
nextflow run pipelines/main.nf -with-docker genokit:0.1.0
```

Snakemake's `container:` directive points at `docker://genokit:0.1.0`; push the image to a registry (or build an
Apptainer `.sif` from it) before using `--sdm apptainer` on a cluster.

## Validation

The Snakefile and main.nf were written to match `scripts/run_pipeline.py` step for step; Snakemake and Nextflow are
not installed in the test environment, so they have been checked by reading, not executed. The Python runner is
executed by `tests/test_pipeline.py`; on the simulated data its PASS calls score precision 1.00, recall 0.95,
F1 0.97 against the truth VCF (73 of 77 true variants, no false positives).

## References

- Mölder F et al. (2021) Sustainable data analysis with Snakemake. F1000Research 10:33.
- Di Tommaso P et al. (2017) Nextflow enables reproducible computational workflows. Nat Biotechnol 35:316-319.
- Ewels PA et al. (2020) The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol
  38:276-278.
- Kurtzer GM, Sochat V, Bauer MW. (2017) Singularity: scientific containers for mobility of compute. PLoS ONE
  12:e0177459.
