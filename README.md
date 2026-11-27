# Genomics & Variant Analysis Toolkit (genokit)

genokit takes sequencing data from raw reads to interpreted variants: FASTQ quality control and trimming, k-mer
genome profiling, alignment and read mapping, coverage, germline variant calling, filtering and annotation, and the
core of cancer genomics (tumour-normal somatic calling, tumour mutational burden, copy-number segmentation, purity and
ploidy, clonality, mutational signatures), plus CRISPR guide design and population genetics. Every tool runs on
small synthetic data with a known answer, so its accuracy is measured, not assumed, and its help page explains the
concepts (Phred scores, coverage, genotype likelihoods, VAF, purity, ploidy, signatures) for someone new to the
field. The same germline pipeline is provided for Snakemake, Nextflow and Docker. Pure Python (numpy, scipy,
scikit-learn); no external bioinformatics binaries.

![Home page](docs/img/home.png)

## Who it is for

- **Lab tasks:** checking a sequencing run, calling and annotating variants in a small genome or panel, comparing a
  tumour with its matched normal, reading a copy-number profile, describing mutational processes, designing guides
  for a knockout, checking population structure.
- **Learning:** each method is written out in readable numpy, so the step from "what BWA / GATK / ABSOLUTE /
  SigProfiler do" to "how" is one file away.
- **Job roles:** bioinformatics scientist, computational biologist (oncology), NGS analyst, clinical genomics
  scientist, bioinformatics engineer.

## Tools

| id | area | level | what it does |
|---|---|---|---|
| `fastq_qc` | Reads & QC | routine | FastQC-style report: per-position quality, GC, N rate, length, duplicates, adapters and overrepresented k-mers. |
| `fastq_trim` | Reads & QC | routine | Remove 3' adapter read-through and low-quality tails (cutadapt / BWA algorithm), drop short reads. |
| `kmer_spectrum` | Reads & QC | advanced | Count k-mers in raw reads and fit a two-peak model to estimate genome size, heterozygosity and coverage without a reference (simplified GenomeScope). |
| `pairwise_align` | Alignment & coverage | routine | Align two DNA sequences globally, locally or semi-globally with affine gap penalties; shows the dynamic-programming matrix and traceback. |
| `read_mapper` | Alignment & coverage | routine | Map reads to a reference with a k-mer index, diagonal voting and banded affine-gap extension; writes SAM and shows coverage and MAPQ. |
| `coverage_stats` | Alignment & coverage | routine | Depth of coverage per base, % of genome above 1/10/20x, fold-80 uniformity and PCR duplicate rate from a SAM file. |
| `genotype_likelihood` | Germline variants | routine | See how depth, ALT read count and base quality turn into genotype likelihoods, PL, QUAL and GQ. |
| `germline_caller` | Germline variants | routine | Call SNVs and short indels from aligned reads with a Bayesian diploid genotype-likelihood model; writes VCF and scores precision / recall against truth. |
| `vcf_filter` | Germline variants | routine | Hard-filter a VCF on QUAL, depth, quality-by-depth and Fisher strand bias; report Ti/Tv, types and genotypes before and after. |
| `variant_annotate` | Germline variants | routine | Predict each variant's effect on protein-coding genes (synonymous, missense, nonsense, frameshift, splice region ...) from a GFF gene model. |
| `somatic_caller` | Cancer genomics | advanced | Find mutations present in the tumour but not the matched normal, with a Fisher exact test per site. |
| `tmb` | Cancer genomics | routine | Count coding somatic mutations per megabase, after removing artefacts and germline polymorphisms. |
| `cnv_segment` | Cancer genomics | advanced | Split a tumour/normal read-depth profile into segments of constant copy ratio with circular binary segmentation. |
| `purity_ploidy` | Cancer genomics | advanced | Estimate the tumour-cell fraction and average copy number by fitting integer copy numbers to segment log2 ratios and B-allele fractions. |
| `clonal_ccf` | Cancer genomics | advanced | Convert mutation VAFs to cancer cell fractions using purity and copy number, then cluster them into clones. |
| `sbs96_catalog` | Mutational signatures | advanced | Count somatic SNVs in the 96 single-base-substitution classes (substitution x 5' and 3' neighbour). |
| `signatures_extract` | Mutational signatures | advanced | Factor many samples' SBS96 catalogues into mutational signatures and their exposures with NMF. |
| `signatures_refit` | Mutational signatures | advanced | Estimate how many mutations each known signature contributed to each sample, with bootstrap intervals. |
| `crispr_guides` | Editing, populations & phylogeny | routine | Find SpCas9 guides in a target window, score them by simple rules, and scan the genome for off-targets. |
| `popgen_pca` | Editing, populations & phylogeny | routine | Summarise a genotype matrix: allele frequencies, exact Hardy-Weinberg tests, F_ST and a PCA of samples. |
| `nj_tree` | Editing, populations & phylogeny | routine | Build a phylogenetic tree from aligned sequences by neighbour joining, with bootstrap support. |

Routine = established methods every lab uses; advanced = research-grade methods (cancer genomics, signatures,
reference-free genome profiling).

![A tool page: germline variant calling](docs/img/tool_germline_caller.png)

## Quick start

```bash
git clone https://github.com/gddickinson/genomics-toolkit.git
cd genomics-toolkit
python -m venv .venv && source .venv/bin/activate
pip install -r requirements-web.txt
python -m genokit list
python -m genokit run germline_caller            # runs on the synthetic demo data, results in results/germline_caller
```

## Run the web app

```bash
./start.sh                    # starts http://127.0.0.1:8274 in the background and opens it
./stop.sh                     # stops it
./app.sh status               # also: ./app.sh start | stop | restart  [--port N] [--open]
```

On a Mac you can also double-click **Start.command** / **Stop.command** in Finder (they run the same
commands in a Terminal window). The first start uses `$PYTHON`, `./.venv` or `python3` if it has the packages in `requirements-web.txt`;
otherwise it creates `./.venv` and installs them (about a minute). The server runs in the background (log:
`.run/web.log`); `./stop.sh` also stops one the Project Hub started from this folder. In a terminal or on Windows:
`pip install -r requirements-web.txt` then `python run_web.py` (Ctrl-C stops it).

Pick a tool, read **How it works**, hover any **?** for a parameter's meaning, upload your file(s) or keep the demo
data, and press **Run**. Tools that need several files (reference + reads, tumour + normal SAM, reference + GFF3 +
VCF) take a multi-file selection or one `.zip`.

## Command line

```bash
python -m genokit list                                       # all tools by area
python -m genokit help somatic_caller                        # help, parameters (ranges, units), references
python -m genokit run fastq_trim reads.fastq -p quality_cutoff=25 -o out/trim
python -m genokit run read_mapper ref.fa out/trim/trimmed.fastq -o out/map        # several files = a bundle
python -m genokit simulate data/                             # synthetic reference.fa, genes.gff3, reads.fastq, truth.vcf
```

Outputs: `result.json`, one PNG per image, one CSV per table, and the tool's files (`trimmed.fastq`,
`aligned.sam`, `calls.vcf`, `filtered.vcf`, `annotated.vcf`, `somatic.vcf`, `tree.nwk` ...).

## Pipelines: Snakemake, Nextflow, Docker

`pipelines/` holds the germline pipeline (QC -> trim -> map -> coverage -> call -> filter -> annotate) as a
`Snakefile` and a Nextflow DSL2 `main.nf`, with a `Dockerfile` at the root and a `pipelines/README.md` that explains
workflow managers and containers. `python scripts/run_pipeline.py` runs the same DAG in plain Python (incremental,
like Make) and is part of the test suite. Snakemake, Nextflow and Docker were not installed where this was built, so
those files were checked by reading, not executed.

## Python API

```python
from genokit import io, registry
data = io.load_paths("bundle", ["ref.fa", "tumour.sam", "normal.sam"])
res = registry.get("somatic_caller").execute(data, {"min_vaf": 0.05})
res.save("out/somatic")                      # result.json, PNGs, CSVs, somatic.vcf

from genokit.core_align import align         # the methods are plain functions too
aln = align("ACGTTGCA", "ACGTGCA", mode="global", gap_open=5, gap_extend=2)
print(aln.cigar, aln.score)
```

## Static demo site

`python scripts/build_static.py --out site` exports every page and every tool's demo result (computed by the Python
tools) to static JSON + HTML for GitHub Pages. Running tools on your own files needs the local app.

![A tool page: copy-number segmentation](docs/img/tool_cnv_segment.png)

## Input formats

| Kind | Files |
|---|---|
| fasta | `.fa` / `.fasta` / `.fna` (`.gz` ok) |
| fastq | `.fq` / `.fastq` (`.gz` ok), Phred+33 |
| sam | text SAM with `@SQ` lines (convert BAM with `samtools view -h`) |
| vcf | VCF 4.x (`.gz` ok) |
| gff | GFF3 with CDS features (Parent = transcript) |
| table | CSV / TSV (column names per tool: see each tool's input help and docs/usage_guide.md) |
| bundle | several of the above, or one `.zip` |

## Validation summary

All numbers measured by running the code on its synthetic demo data (details in [docs/methods.md](docs/methods.md)).

| Tool | Demo data | Measured |
|---|---|---|
| fastq_qc / fastq_trim | 3,600 reads, 12 % with adapter read-through | adapter recall 100 %, exact cut position 100 %; 2.4 % of clean reads lose a few bases to random 3-base matches |
| kmer_spectrum | 30 kb diploid genome, 0.78 % heterozygosity, 50x | genome size -0.7 %, coverage 50.0x, heterozygosity 0.87 % (+12 %) |
| pairwise_align | random pairs vs brute-force Gotoh | identical optimal scores in all 180 test cases (3 modes) |
| read_mapper | 4,500 reads, 15x, SNVs + indels + segmental duplication | 100 % mapped, 99.8 % within 5 bp of the true origin |
| coverage_stats | 25x with 15 % PCR duplicates | 19.7 % marked (single-end marking also catches chance same-start reads), mean depth 20.1x |
| germline_caller | 25x mapped reads, 77 true variants | precision 0.94, recall 0.96, F1 0.95; indel recall 0.80; genotype concordance 0.97 |
| vcf_filter | 300 real + 120 artefact records | precision 0.71 -> 0.93 at recall 1.00; Ti/Tv 1.13 -> 1.61 |
| variant_annotate | 44 variants designed per consequence class | 44/44 correct |
| Pipeline (trim -> map -> call -> filter) | simulated 25x reads with 5 % adapters | PASS calls precision 1.00, recall 0.95, F1 0.97 |
| somatic_caller | tumour 50x (purity 0.7) vs normal 30x, 30 somatic SNVs | precision 1.00, recall 0.77 (all 18 clonal found; misses are low-VAF subclonal); 67 germline sites rejected |
| tmb | 1.5 Mb panel VCF, 18 true coding mutations + 31 decoys | 12.0 mut/Mb (truth 12.0) |
| cnv_segment | 900 bins, 13 true segments | breakpoint recall 1.00 and precision 1.00 (+-2 bins); segment error 0.013 log2 |
| purity_ploidy | purity 0.65, ploidy 2.54 | purity 0.65, ploidy 2.54, 13/13 integer copy numbers (without BAF: wrong solution 0.97 / 3.54) |
| clonal_ccf | 300 mutations in 3 clones (CCF 1.0 / 0.5 / 0.2) | 3 clusters at 0.99 / 0.49 / 0.19, ARI 0.91 |
| sbs96_catalog | 300 SNVs from 2 synthetic signatures | catalogue equals drawn counts exactly; cosine 0.95 to the expected spectrum |
| signatures_extract | 30 samples, 4 synthetic signatures | k = 4 chosen by stability; mean cosine to truth 0.996; exposure r 0.996 |
| signatures_refit | 10 samples, 6-signature synthetic matrix | exposure-share error 0.009; 0 false-positive signatures |
| crispr_guides | 5 planted 1-2 mismatch off-targets | 5/5 found by the genome-wide scan |
| popgen_pca | 3 populations (F_ST 0.10), 20 planted HWE-violating SNPs | F_ST 0.098; 20/20 HWE SNPs, 0 false positives; k-means on PCs ARI 1.00 |
| nj_tree | 8 sequences evolved on a known tree (JC69) | Robinson-Foulds distance 0; minimum bootstrap 0.73 |

Known limits, stated in the tool help: the germline caller has no local realignment (its false positives are
mismatches next to true indels); the somatic caller misses low-VAF subclonal mutations against a 30x normal; purity /
ploidy without BAF can land on a wrong solution; the k-mer model overestimates heterozygosity by about 12 % on its demo.

## Testing

```bash
python -m pytest -q                  # 154 tests, about 20 s
python -m ruff check .
python scripts/screenshots.py --static "" tools tool/germline_caller      # browser smoke test (Playwright)
```

Tests check every tool's documentation and demo (contract), the file loaders, quantitative accuracy against the
synthetic truth for every area, edge cases (empty or missing input, bad parameters), the web API and static build, and
the end-to-end pipeline.

## Project layout

```
genokit/            package: registry, results, io, formats_*, core_* (methods), synth_* (synthetic data)
genokit/tools/      tool modules by area (each registers its tools)
genokit/web/        FastAPI app + static front end
pipelines/          Snakefile, config.yaml, main.nf (Nextflow), README on workflow managers and containers
scripts/            build_static.py, screenshots.py, run_pipeline.py
tests/              pytest suite
docs/               usage_guide.md, methods.md, img/
Dockerfile          container image for the CLI and the pipelines
```

See [INTERFACE.md](INTERFACE.md) for a module-by-module map.

## Credits

Built by George Dickinson with Claude Code (Anthropic). Methods are credited on each tool page and in
docs/methods.md; key sources include Needleman & Wunsch (1970), Smith & Waterman (1981), Gotoh (1982), Li & Durbin
(2009, BWA), Li (2011, genotype likelihoods), DePristo et al. (2011, GATK), Martin (2011, cutadapt), Vurture et al.
(2017, GenomeScope), Cibulskis et al. (2013, MuTect), Olshen et al. (2004, CBS), Carter et al. (2012, ABSOLUTE),
Roth et al. (2014, PyClone), Alexandrov et al. (2013, 2020, mutational signatures), Hsu et al. (2013) and Haeussler et
al. (2016, CRISPR off-target scoring), Wigginton et al. (2005, HWE exact test), Patterson et al. (2006, PCA),
Saitou & Nei (1987, neighbour joining). No COSMIC signature data is included: demos use synthetic signatures, and you
can supply your own signature matrix.

## Licence

MIT (see LICENSE).
