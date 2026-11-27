# Usage guide

genokit runs every tool three ways: in the web app, from the command line and from Python. All three use the same
registry, so parameters, defaults and results are identical.

## Three ways to run a tool

1. **Web app**: `python run_web.py`, open http://127.0.0.1:8274, pick a tool, read its help, hover the **?** next to
   any parameter, upload your file(s) (or keep the demo data) and press **Run**. Tools that need several files
   (reference + reads, tumour + normal ...) accept a multi-file selection or one `.zip`. Tables download as CSV.
2. **Command line**:
   ```bash
   python -m genokit list                                   # tools by area
   python -m genokit help germline_caller                   # help, parameters with ranges, references
   python -m genokit run fastq_qc reads.fastq -o results/qc
   python -m genokit run read_mapper ref.fa reads.fastq -p k=15 -o results/map     # several files = a bundle
   python -m genokit run germline_caller ref.fa results/map/aligned.sam -p min_qual=30 -o results/call
   python -m genokit simulate data/                         # synthetic reference, genes, reads and truth VCF
   ```
   Each run writes `result.json` (metrics, tables, plots), one PNG per image, one CSV per table, and the tool's
   output files (`trimmed.fastq`, `aligned.sam`, `calls.vcf`, `filtered.vcf`, `annotated.vcf`, `somatic.vcf`,
   `tree.nwk` ...).
3. **Python**:
   ```python
   from genokit import io, registry
   data = io.load_paths("bundle", ["ref.fa", "aligned.sam"])        # or io.load_path("vcf", "calls.vcf")
   res = registry.get("germline_caller").execute(data, {"min_qual": 30})
   print({m["label"]: m["value"] for m in res.metrics})
   res.save("results/call")                                         # result.json + PNG + CSV + calls.vcf
   ```
   The work functions are importable on their own, e.g. `genokit.core_align.align(a, b, mode="local")`,
   `genokit.core_mapper.map_reads(ref, reads)`, `genokit.core_germline.call_germline(pileup, ref)`.

## Input files

| Kind | Files | Loaded as |
|---|---|---|
| `fasta` | `.fa`, `.fasta`, `.fna` (optionally `.gz`) | `{name: sequence}` |
| `fastq` | `.fq`, `.fastq` (`.gz`), Phred+33 | `Reads` (names, seqs, quals) |
| `sam` | text SAM with `@SQ` header lines. BAM: `samtools view -h in.bam > in.sam` | `Sam` (contig lengths, records) |
| `vcf` | VCF 4.x (`.gz` ok, not BGZF index) | `Vcf` (one `Variant` per ALT allele) |
| `gff` | GFF3 with `CDS` lines whose `Parent` is the transcript | list of `Transcript` |
| `table` | `.csv`, `.tsv`, `.txt` | pandas DataFrame |
| `bundle` | several of the above at once, or one `.zip` of them | dict: `fasta`, `fastq`, `sam` (list), `vcf`, `gff`, `tables` (list) |

The kind of each file in a bundle is taken from its extension. Which files each tool needs is shown next to its
upload control and in `python -m genokit help TOOL`.

### Reads, alignment and germline inputs
- **fastq_qc / fastq_trim / kmer_spectrum** (fastq): single-end reads or one mate file. kmer_spectrum needs
  whole-genome reads at roughly 30x or more.
- **pairwise_align** (fasta): the first two sequences are aligned (up to ~2 kb each).
- **read_mapper** (bundle): reference FASTA + FASTQ. Output `aligned.sam`.
- **coverage_stats** (sam): SAM with `@SQ` lines.
- **germline_caller** (bundle): reference FASTA + SAM aligned to it. Output `calls.vcf`.
- **vcf_filter** (vcf): uses QUAL, INFO `DP` (or FORMAT `DP`) and INFO `SB=ref_fwd,ref_rev,alt_fwd,alt_rev`.
- **variant_annotate** (bundle): reference FASTA + GFF3 + VCF. Output `annotated.vcf` with INFO
  `CSQ=consequence|impact|gene|HGVS.c|HGVS.p`.

### Cancer genomics inputs
- **somatic_caller** (bundle): reference FASTA + tumour SAM + normal SAM, as three files or one .zip. The normal is the
  SAM whose file name contains `normal` (or the second SAM if neither name says). Output `somatic.vcf` (all candidates
  with FILTER; INFO TAF/NAF/TDP/NDP/FISHER_P). Most important parameters: `min_vaf`, `max_normal_vaf`, `max_pvalue`.
  ```
  python -m genokit run somatic_caller ref.fa tumour.sam normal.sam -o results/somatic
  ```
- **tmb** (vcf): somatic VCF; VAF from INFO AF/VAF/TAF (or FORMAT AF/AD), depth from INFO DP, consequence from INFO CSQ
  (VEP) / ANN (snpEff) / CONSEQUENCE, population frequency from INFO POP_AF / gnomAD_AF / MAX_AF. Set `panel_mb` to the
  callable territory of your assay.
- **cnv_segment** (table): CSV/TSV, one row per bin in genome order: `chrom,start,end,tumor,normal[,baf]` (read counts)
  or `chrom,start,end,log2[,baf]`. `baf` = mirrored B-allele fraction (0.5-1) of heterozygous SNPs in the bin. Output
  table `chrom,start,end,n_bins,log2r,baf`.
- **purity_ploidy** (table): segments with `log2r` (genome-average-centred), optional `baf` and `n_bins` (or start/end)
  weights, e.g. cnv_segment's Segments CSV:
  ```
  python -m genokit run cnv_segment bins.csv -o cn/
  python -m genokit run purity_ploidy cn/01_segments.csv -o purity/
  ```
  (the CSV name is `<block number>_segments.csv`; check the folder.)
- **clonal_ccf** (table): one row per mutation, first column a name, then `t_alt` (or `alt`), `t_depth` (or `depth`),
  optional `cn` (total tumour copy number, default 2). Set `purity` from purity_ploidy.
  ```python
  import pandas as pd
  from genokit import registry
  res = registry.get("clonal_ccf").execute(pd.read_csv("muts.csv"), {"purity": 0.62})
  ```

## Signatures, CRISPR, populations and phylogeny

### Input formats

| Tool | input kind | What to give it |
|---|---|---|
| `sbs96_catalog` | bundle | Two files: reference FASTA (`.fa`/`.fasta`, `.gz` fine) **and** a VCF (`.vcf`) of somatic SNVs on the same build. One `.zip` containing both also works. Indels are ignored and counted as skipped. |
| `signatures_extract` | table | One CSV/TSV with 96 rows: a first text column of SBS96 labels (`A[C>A]A` … `T[T>G]T`, any row order) and one numeric column per sample. `sbs96_catalog` writes a single-sample version (`sbs96_catalogue.csv`); paste the columns of several samples together. |
| `signatures_refit` | bundle | Two CSV/TSV files, both 96 rows with the SBS96 label column: the catalogue (one column per sample) and the signature matrix (one column per signature). The signature file's **name must contain `signature`**, e.g. `my_signatures.csv`; its columns are rescaled to sum to 1. No signature set is bundled: supply your own (e.g. from COSMIC, under its licence). |
| `crispr_guides` | fasta | A reference FASTA. The target window is set by the `contig`, `start`, `end` parameters (0-based, end exclusive); off-targets are searched in every contig of the file. |
| `popgen_pca` | table | CSV/TSV, one row per individual: optional `sample` (or `id`/`iid`) and `population` (or `pop`/`group`) columns, then one column per SNP with genotypes `0`, `1`, `2` = copies of the alternative allele. Missing: empty cell or `-1`. |
| `nj_tree` | fasta | A FASTA of **aligned** sequences (all the same length, gaps as `-`), 3 or more records. Record names become tip labels. |

Output files written by `Result.save()` / downloadable from the web app: `sbs96_catalogue.csv`, `signatures.csv`
(extracted signatures), `guides.fa` (ranked guides with their specificity in the name), `tree.nwk` (Newick).

### Parameters that matter most

- `signatures_extract`: **`k`**: leave at 0 to let stability choose it; set it only when you know how many processes
  to expect. **`n_runs`** trades time for steadier signatures (8 is enough for ~30 samples). Raise `min_stability`
  towards 0.95 if you want only rock-solid signatures.
- `signatures_refit`: **`threshold`**: 0.01 gives sparse, plausible fits; 0 keeps every signature NNLS uses (more
  signatures, each less trustworthy). **`min_share`** is only a reporting cut-off (5 % by default); low exposures are
  usually noise.
- `crispr_guides`: keep the window a few hundred bp (every guide in it is scanned against the whole genome);
  **`max_mm`** 3-4 is the useful range; switch off `allow_nag` to see only canonical NGG off-targets.
- `popgen_pca`: **`use_populations`** on (test Hardy-Weinberg inside each population): switch it off to see the
  Wahlund effect; **`maf_min`** 0.02-0.05 keeps rare SNPs out of the PCA.
- `nj_tree`: **`model`** `jukes-cantor` unless the sequences are nearly identical; **`bootstrap`** 100 for a look,
  0 for speed, 500 for a figure.

### Worked examples

#### Command line

```bash
# 1. somatic SNVs -> SBS96 catalogue (demo data if you omit the files)
python -m genokit run sbs96_catalog ref.fa somatic.vcf -o results/catalogue
cat results/catalogue/sbs96_catalogue.csv        # 96 rows, ready for the next step

# 2. a cohort: extract signatures de novo (k chosen automatically)
python -m genokit run signatures_extract cohort_sbs96.csv -p k=0 -p k_max=6 -o results/extract

# 3. a single tumour: refit your own signature set
python -m genokit run signatures_refit tumour_sbs96.csv my_signatures.csv -p threshold=0.01 -o results/refit

# 4. guides for a locus, with a genome-wide off-target scan
python -m genokit run crispr_guides ref.fa -p contig=chr1 -p start=4000 -p end=4600 -p max_mm=3 -o results/guides

# 5. genotype QC and ancestry PCA
python -m genokit run popgen_pca genotypes.csv -p maf_min=0.02 -o results/popgen

# 6. a tree with bootstrap support
python -m genokit run nj_tree aligned.fa -p model=jukes-cantor -p bootstrap=100 -o results/tree
```

#### Python

```python
from genokit import core_signatures as cs
from genokit.formats_seq import read_fasta
from genokit.formats_aln import read_vcf

ref = read_fasta(open("ref.fa").read())
vcf = read_vcf(open("somatic.vcf").read())
counts, info = cs.catalogue(vcf.variants, ref)          # 96-vector + what was skipped and why
print(info["ref_mismatch"], "variants whose REF did not match the FASTA")

V, samples = cs.table_to_matrix(cohort_df)              # 96 x samples, in SBS96 order
k, scan = cs.choose_k(V, 2, 6)                          # stability-based choice of k
fit = cs.extract(V, k, n_runs=8)                        # fit["W"], fit["H"], fit["stability"]

S, names = cs.table_to_matrix(signature_df, "signature matrix")
out = cs.refit(V, S / S.sum(0), threshold=0.01)         # out["E"], out["lo"], out["hi"], out["cosine"]
```

```python
from genokit.core_crispr import find_guides, heuristic_score, off_targets, specificity

guides = find_guides(ref["chr1"], 4000, 4600)
best = max(guides, key=lambda g: heuristic_score(g["guide"])[0])
hits = [h for h in off_targets(best["guide"], ref, max_mm=3) if h["n_mm"] > 0]
print(best["guide"], specificity([h["score"] for h in hits]), "% specificity")
```

```python
import numpy as np
from genokit.core_popgen import allele_freq, hwe_table, genotype_pca, neighbour_joining, p_distance, jukes_cantor

h = hwe_table(G, labels)                      # G: samples x SNPs dosages
outliers = np.nonzero(h["p"] < 0.05 / G.shape[1])[0]
scores, var, n_snps = genotype_pca(G, n_pc=4)

tree = neighbour_joining(jukes_cantor(p_distance(list(seqs.values()))), list(seqs))
open("tree.nwk", "w").write(tree["newick"] + "\n")
```

## Parameters that matter most

| Tool | Parameter | Why it matters |
|---|---|---|
| fastq_trim | `quality_cutoff`, `min_overlap` | Too strict throws away data; overlap 3 also trims ~1/64 clean reads slightly |
| kmer_spectrum | `k` | 21 for most genomes; larger k for very repetitive genomes, smaller for low coverage |
| read_mapper | `k`, `band` | Seed length trades sensitivity against repeat hits; band = largest findable indel |
| germline_caller | `min_mapq`, `min_qual`, `theta` | MAPQ removes repeat mis-mappings; QUAL and theta set how permissive calls are |
| vcf_filter | `min_qd`, `max_fs` | QD and strand bias remove most artefacts; tune to your depth |
| somatic_caller | `min_vaf`, `max_normal_vaf` | Lower VAF finds subclones but needs depth; normal VAF guards against germline leaks |
| cnv_segment | `alpha`, `undo_sd` | Sensitivity of breakpoints vs over-segmentation |
| purity_ploidy | BAF column | Without BAF, purity / ploidy solutions are ambiguous |

## Worked example: germline variants from FASTQ

```bash
python -m genokit simulate data/                                   # or your own files
python -m genokit run fastq_qc data/reads.fastq -o out/qc
python -m genokit run fastq_trim data/reads.fastq -o out/trim
python -m genokit run read_mapper data/reference.fa out/trim/trimmed.fastq -o out/map
python -m genokit run coverage_stats out/map/aligned.sam -o out/coverage
python -m genokit run germline_caller data/reference.fa out/map/aligned.sam -o out/call
python -m genokit run vcf_filter out/call/calls.vcf -o out/filter
python -m genokit run variant_annotate data/reference.fa data/genes.gff3 out/filter/filtered.vcf -o out/annotate
```

The same chain as a pipeline: `python scripts/run_pipeline.py`, `snakemake -s pipelines/Snakefile --cores 2`, or
`nextflow run pipelines/main.nf` (see `pipelines/README.md` for workflow managers and containers).

## Worked example in Python: copy number and purity

```python
import pandas as pd
from genokit import registry

bins = pd.read_csv("bins.csv")                                     # chrom,start,end,tumor,normal,baf
seg = registry.get("cnv_segment").execute(bins)
table = next(b for b in seg.to_dict()["blocks"] if b["type"] == "table")
segments = pd.DataFrame(table["rows"], columns=table["columns"])
pp = registry.get("purity_ploidy").execute(segments)
print({m["label"]: m["value"] for m in pp.metrics})
```

## Getting help on concepts

Every tool page has a **How it works** panel (what, when, how, pitfalls, what the demo shows) and every term in bold
there is explained on the **Glossary** page. The **Workflows** page shows which tools to chain for common tasks and
which job roles do that work.
