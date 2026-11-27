# Methods and validation

For each tool: the algorithm, its assumptions, how it was checked on synthetic data with a known answer (numbers as
measured by running the code; every demo is seeded, so they reproduce), and references. Area order follows the app.

## Synthetic data

All demos and tests use seeded synthetic data (`synth_genome.py`, `synth_reads.py`, `synth_variants.py`): a random
30 kb reference on two contigs (GC 42 %) with 7 protein-coding genes (ATG ... stop, 1-3 exons with GT...AG introns,
both strands) and one segmental duplication per contig (400 bp, 2 % divergent); 77 germline variants (67 SNVs with
Ti/Tv about 2, 10 left-normalised indels of 1-6 bp; 35 % homozygous) applied to two haplotypes with a base-by-base map
back to the reference. Reads (100 bp, single end) are drawn from one haplotype each, with a quadratic decline of
Phred quality along the read, per-read and per-base quality noise, 5-8 % of reads with a failing tail, substitution
errors drawn from the qualities, N calls at Q <= 3, and optionally adapter read-through, PCR duplicates and somatic
mutations at a given purity and cancer cell fraction. The true alignment (CIGAR from the haplotype map) of every read
is kept, and read names carry the true origin (wgsim style). `python -m genokit simulate DIR` writes the set to disk.

## Reads & QC

### fastq_qc: FASTQ quality control
**Algorithm.** Reads are packed into a matrix (padding for unequal lengths). Per position: mean, quartiles and 10th
percentile of Phred quality; N rate. Per read: GC fraction (compared with a normal fit), mean quality, length.
Duplication = fraction of reads whose first 50 bases repeat another read (FastQC's rule). Adapter content: cumulative
% of reads containing the first 12 bases of each common adapter by each position (FastQC style); adapter-containing
reads: 3' adapter search as in fastq_trim with at least 8 bases. Over-represented k-mers: observed count / count
expected from base composition.
**Assumptions.** Phred+33 qualities; one genome per sample (for the GC normal fit).
**Validation (measured).** Demo: 3,600 reads, 12 % with adapter read-through at known positions: 100 % of reads with
>= 8 adapter bases detected, adapter start located exactly in 100 %. Runtime 0.5 s.
**References.** Andrews 2010 (FastQC); Ewing & Green 1998 Genome Res 8:186-194; Cock et al. 2010 Nucleic Acids Res
38:1767-1771.

### fastq_trim: adapter and quality trimming
**Algorithm.** Adapter: for each read position i, the read from i to its end is compared with the adapter prefix of
the same length (partial adapters at the 3' end down to `min_overlap`); accepted if mismatches <=
floor(`max_error_rate` x overlap); the first accepted i is the cut (cutadapt's 3' adapter rule without indels).
Quality: BWA / cutadapt algorithm: subtract the cutoff from each quality, take suffix sums, cut at their minimum if it
is negative. Trailing Ns are removed and reads shorter than `min_length` dropped. Output `trimmed.fastq`.
**Assumptions.** Single-end (or one mate at a time); adapter indels not modelled.
**Validation (measured).** Same demo reads: adapter recall 100 % and exact cut position 100 % among reads with >= 3
adapter bases; 2.4 % of adapter-free reads lose their last few bases because they happen to end in the adapter's
first 3 bases (expected about 1/64 x a few positions). Unit test: the suffix-sum rule cuts a Q30 x 6 + Q10 x 4 read at
6 and is not stopped by one Q25 base in the tail.
**References.** Martin 2011 EMBnet.journal 17:10-12; Li & Durbin 2009 Bioinformatics 25:1754-1760; Bolger et al. 2014
Bioinformatics 30:2114-2120.

### kmer_spectrum: genome size and heterozygosity from k-mers
**Algorithm.** Canonical k-mers (2-bit packed, k <= 31) are counted with numpy (`np.unique`). The histogram h(c) is
smoothed to find the error trough; above it, least squares fits h(c) = a_het NB(c; lambda) + a_hom NB(c; 2 lambda) +
a_dup NB(c; 4 lambda) (negative binomials with a shared dispersion scaled by copy number), trying the highest peak as
both lambda and 2 lambda. Genome size = a_het / 2 + a_hom + 2 a_dup; heterozygous k-mer share f = (a_het / 2) / size;
heterozygosity r = 1 - (1 - f)^(1/k). Base coverage = 2 lambda L / (L - k + 1).
**Assumptions.** Diploid; heterozygous sites rarer than 1 per k; enough coverage (>= ~15x per haplotype).
**Validation (measured).** 30 kb diploid genome, heterozygosity 0.78 % (SNVs only), 50x: genome size 29,790 bp
(-0.7 %), coverage 50.0x, heterozygosity 0.87 % (12 % high: the simplified model lacks GenomeScope's terms for
nearby SNVs sharing k-mers and for error k-mers). Unit test on a model histogram with added error k-mers: lambda and
genome size within 3 %. Runtime 1.5 s.
**References.** Vurture et al. 2017 Bioinformatics 33:2202-2204 (GenomeScope); Marcais & Kingsford 2011
Bioinformatics 27:764-770 (Jellyfish); Li et al. 2010 Nature 463:311-317.

## Alignment & coverage

### pairwise_align: Needleman-Wunsch / Smith-Waterman with affine gaps
**Algorithm.** Gotoh's three-matrix recursion (M, E, F) with gap cost open + (L - 1) x extend; global, local (floor
0) and semi-global ('fit': free reference overhangs) modes. Each DP row is vectorised: M and E from the previous row,
F by a running maximum F[j] = max_k<j (Ht[k] + k ext) - open - (j - 1) ext over Ht = max(M, E), valid because opening
a gap from an F cell never beats extending it when open >= extend. Traceback through the three states; output
alignment, CIGAR, identity, and the H matrix with the path.
**Validation (measured).** Score equality with a plain triple-loop Gotoh implementation on 60 random sequence pairs
per mode (global, local, fit), and the traced alignment reproduces the aligned substrings exactly (tests). Demo: the
2 substitutions, 4 bp deletion and 2 bp insertion are all recovered (the deletion is placed 1 bp left of the true
position inside a TTTT run, an equally scoring placement).
**References.** Needleman & Wunsch 1970 J Mol Biol 48:443-453; Smith & Waterman 1981 J Mol Biol 147:195-197; Gotoh
1982 J Mol Biol 162:705-708.

### read_mapper: seed-and-extend short-read mapping
**Algorithm.** Index = sorted array of every reference k-mer (k = 13) and its position. Seeds every `step` bases of
the read and of its reverse complement are looked up with `searchsorted` (seeds with > 50 hits ignored); each hit votes
for diagonal = reference position - read offset; diagonals pooled in 8 bp buckets with neighbours. The best bucket is
the locus; MAPQ = 60 (1 - second / best)^2 from the votes of the best other locus (0 if tied). The read is placed
ungapped if it has <= `max_mismatch` mismatches on the best diagonal, otherwise aligned in 'fit' mode (affine gaps) to
the reference window +- `band`; identity below `min_identity` = unmapped.
**Assumptions.** Single-end reads; genomes up to a few Mb (Python speed); no split / chimeric alignments.
**Validation (measured).** 4,500 simulated reads (15x) from the diploid demo genome: 100 % mapped, 99.76 % within
5 bp of the true origin, 94.5 % with MAPQ >= 30, 100 reads needed gapped alignment; 0.6 s. Of 101 reads whose true
alignment contains an indel, 12 received a different CIGAR (indel near a read end represented as mismatches, or an
equivalent shifted placement).
**References.** Li & Durbin 2009 Bioinformatics 25:1754-1760; Langmead & Salzberg 2012 Nat Methods 9:357-359; Li et al.
2009 Bioinformatics 25:2078-2079 (SAM).

### coverage_stats: depth, uniformity and duplicates
**Algorithm.** Depth by a difference array over each read's reference span (deletions included). Duplicates: same
contig, strand and unclipped 5' end (Picard's single-end rule), keeping the highest base-quality-sum copy. Fold-80 =
mean / 20th-percentile depth. Depth histogram compared with Poisson(mean) (Lander-Waterman).
**Validation (measured).** 25x simulated reads with 15 % PCR duplicates: 19.7 % marked (extra marks are independent
reads that start at the same base, which single-end marking cannot tell apart at this depth on a 30 kb genome); mean
depth after removal 20.1x, fold-80 1.18. Unit test: hand-made reads with soft clips and reverse strands give the
expected duplicate flags and depths.
**References.** Lander & Waterman 1988 Genomics 2:231-239; Broad Institute Picard documentation; Li et al. 2009.

## Germline variants

### genotype_likelihood: genotype likelihood explorer
**Algorithm.** For n reads with Phred quality Q, e = 10^(-Q/10); P(b | allele x) = 1 - e if b = x else e / 3;
P(b | {x, y}) = (P(b | x) + P(b | y)) / 2; log-likelihoods summed over reads for 0/0, 0/1, 1/1. Priors 1 - 1.5 theta,
theta, theta / 2. Reports posterior, QUAL = Phred P(0/0 | D), GQ = Phred(1 - P(call)), PL, and posterior curves over
ALT counts.
**Validation.** Unit tests: 10/20 ALT reads -> 0/1, 20/20 -> 1/1, 1/20 -> 0/0 at Q30.
**References.** Li 2011 Bioinformatics 27:2987-2993; Nielsen et al. 2011 Nat Rev Genet 12:443-451; Danecek et al. 2011
Bioinformatics 27:2156-2158 (VCF).

### germline_caller: pileup-based SNV / indel calling
**Algorithm.** Pileup (`core_pileup`): reads with MAPQ >= `min_mapq`, not secondary / supplementary / duplicate-flagged;
bases with quality >= `min_bq` (depth counts all spanning reads). SNVs: candidate ALT = most frequent non-reference
base with >= `min_alt` reads and fraction >= `min_af`; genotype likelihoods from every base quality, accumulated with
`np.add.at`; posterior with heterozygosity prior theta; QUAL = Phred P(0/0); emitted if the best genotype is not 0/0
and QUAL >= `min_qual`; INFO DP, AF, SB (strand counts); FORMAT GT:AD:DP:GQ:PL. Indels: CIGAR I/D events,
left-normalised (Tan et al. 2015), the most supported per position; binomial likelihoods k ~ Bin(n, eps | 0.5 | 1 -
eps) with eps = 0.01.
**Assumptions.** Diploid; biallelic; no local realignment or haplotype assembly.
**Validation (measured).** 25x simulated reads mapped with read_mapper (77 true variants): precision 0.937, recall
0.961, F1 0.949; indel recall 0.80 (8/10); genotype concordance 0.973. The 5 false positives are clustered mismatches
next to true indels (reads ending near an indel aligned without a gap). On the simulator's true alignments (20x):
precision and recall > 0.97 (test). End-to-end pipeline (trim, map, call, filter): precision 1.00, recall 0.948.
**References.** Li 2011; DePristo et al. 2011 Nat Genet 43:491-498; Tan, Abecasis & Kang 2015 Bioinformatics
31:2202-2204.

### vcf_filter: hard filtering and summary
**Algorithm.** Per record: LowQual (QUAL < `min_qual`), LowDP (DP < `min_dp`), HighDP (DP > `max_dp_factor` x median
DP), LowQD (QUAL / DP < `min_qd`), StrandBias (FS = -10 log10 of the two-sided Fisher exact p on INFO SB
ref_fwd, ref_rev, alt_fwd, alt_rev > `max_fs`; SNVs only). Reports Ti/Tv, types, genotypes before and after;
writes `filtered.vcf` with FILTER reasons.
**Validation (measured).** Demo: 300 real variants (Ti/Tv about 2.1) + 120 artefacts (strand-biased, low quality,
excess depth, and 10 % 'plausible' ones). Precision 0.714 -> 0.935, recall 1.00, Ti/Tv 1.13 -> 1.61. The default FS
cutoff is 30 rather than GATK's 60 because at ~30x even a completely one-sided ALT gives FS of only ~30-45; with 60 the
strand artefacts in the demo pass.
**References.** DePristo et al. 2011; Danecek et al. 2011; Wang et al. 2015 Bioinformatics 31:318-323 (Ti/Tv and
other QC measures).

### variant_annotate: consequence annotation
**Algorithm.** Transcripts from GFF3 CDS lines (grouped by Parent). For a variant whose altered bases all lie in one
transcript's CDS, the CDS is rebuilt from the mutated genome (later segments shifted by the length change), reverse-
complemented for minus-strand genes, and both proteins translated (standard code). Order of decisions: length change
not a multiple of 3 -> frameshift; start codon lost; earlier stop -> stop_gained; stop codon changed -> stop_lost;
in-frame indel; identical protein -> synonymous; else missense. Non-CDS: within 3 bp of an internal exon boundary ->
splice_region; inside the transcript -> intron; else intergenic. HGVS-like c. and p. names (indels not 3'-shifted).
**Validation (measured).** 44 variants designed in CDS space with the codon table (synonymous, missense, stop_gained,
frameshift, inframe_deletion, start_lost, intron, intergenic) on 7 genes of both strands: 44/44 classes correct.
Unit test of a minus-strand missense (p.Met2Ile).
**References.** McLaren et al. 2016 Genome Biol 17:122 (VEP); Cingolani et al. 2012 Fly 6:80-92 (SnpEff); den Dunnen
et al. 2016 Hum Mutat 37:564-569 (HGVS).

## Cancer genomics

### somatic_caller: somatic SNV calling (tumour-normal)
**Algorithm.** Both SAM files are piled up (`core_pileup.build_pileup`: MAPQ >= 20, base quality >= `min_bq`,
duplicates skipped). At each reference position the most frequent non-reference tumour base is the candidate allele.
Candidates need >= `min_alt` tumour reads and tumour VAF >= `min_vaf`. Each gets a one-sided Fisher exact test on
[[tumour alt, tumour ref], [normal alt, normal ref]] (QUAL = -10 log10 p). Filters, first failing one reported:
normal depth < `min_normal_depth`; normal VAF > `max_normal_vaf` (germline or contamination); p > `max_pvalue`
(default 0.05, as VarScan 2); >= 6 alt reads all on one strand. Purity is also estimated as 2 x the mode (Gaussian
KDE) of PASS tumour VAFs.
**Assumptions.** SNVs only; reads correctly aligned; no tumour-in-normal contamination; no panel of normals or
orientation-bias (FFPE) model.
**Validation (measured).** Synthetic 30 kb genome, 77 germline variants, tumour purity 0.7 at 50x with 30 somatic SNVs
(18 clonal, 6 at CCF 0.5, 6 at CCF 0.25), normal 30x: 23 PASS calls, precision 1.00, recall 0.77 (F1 0.87); all 18
clonal mutations found; 67 germline sites correctly rejected by the normal; purity from the VAF peak 0.675 (true 0.70).
Missed mutations are subclonal with 4-7 alt reads, where the Fisher test against a 30x normal gives p ~ 0.02-0.18.
Demo runtime ~1.5-3 s.
**References.** Cibulskis et al. 2013 Nat Biotechnol 31:213-219 (MuTect); Koboldt et al. 2012 Genome Res 22:568-576
(VarScan 2); Fisher 1922 J R Stat Soc 85:87-94.

### tmb: tumour mutational burden
**Algorithm.** Each variant is classified in order: FILTER not PASS; VAF < `min_vaf` (INFO AF/VAF/TAF, FORMAT AF or
AD); depth < `min_depth` (INFO DP); population AF (POP_AF, gnomAD_AF, MAX_AF) > `max_pop_af`; synonymous (unless
`include_synonymous`); non-coding; otherwise counted. Consequences come from INFO CSQ (VEP), ANN (snpEff),
CONSEQUENCE or EFFECT. TMB = counted / `panel_mb`; TMB-high if >= `high_cutoff` (10 mut/Mb). Without any consequence
annotation all passing variants are counted and a warning is shown.
**Assumptions.** `panel_mb` is the callable territory; variants are already somatic calls.
**Validation (measured).** Synthetic 1.5 Mb panel VCF with 18 true coding non-synonymous mutations plus 31 decoys
(synonymous, non-coding, low-VAF, low-depth, common germline): TMB 12.0 mut/Mb (truth 12.0), 18/18 counted variants
real.
**References.** Chalmers et al. 2017 Genome Med 9:34; Samstein et al. 2019 Nat Genet 51:202-206.

### cnv_segment: copy-number segmentation (CBS)
**Algorithm.** Bin log2 ratios: log2((tumour / sum tumour) / (normal / sum normal)) (`centre = total`, genome average
0) or median-centred, or a supplied log2 column. Noise sigma = 1.4826 x MAD of first differences / sqrt(2). Per
chromosome, circular binary segmentation: for every arc [i, j) the statistic
Z = (mean_in - mean_out) / (sigma sqrt(1/L + 1/(n-L))) is computed at once from cumulative sums; if max |Z| is
significant by a permutation test (`nperm` shuffles, level `alpha`, early stop; max |Z| >= 7 accepted directly) the
segment is cut at i and j (cuts that would leave fewer than `min_bins` bins at an end are dropped) and both parts are
recursed. Neighbours whose means differ by < `undo_sd` x sigma are merged. Segment value = log2 of the mean bin ratio;
segment BAF = median bin BAF.
**Assumptions.** Bins already corrected for GC and mappability; independent Gaussian-like noise.
**Validation (measured).** 900 synthetic 100 kb bins, 7 chromosomes, purity 0.65, 13 true segments (6 within-chromosome
change points), ~250 reads/bin (bin noise SD 0.12 log2): 13 segments, breakpoint recall 1.00 and precision 1.00 within
+-2 bins, mean absolute error of the fitted bin log2 ratio 0.013. Runtime < 0.1 s.
**References.** Olshen et al. 2004 Biostatistics 5:557-572; Venkatraman & Olshen 2007 Bioinformatics 23:657-663;
Talevich et al. 2016 PLoS Comput Biol 12:e1004873 (CNVkit).

### purity_ploidy: tumour purity and ploidy
**Algorithm.** For purity p and ploidy psi, a segment with total copy number n and minor copy number m has expected
log2 ratio log2((p n + 2(1-p)) / (p psi + 2(1-p))) and expected major-allele fraction
b = 1 - (p m + 1 - p) / (p n + 2(1-p)); the expected *observed* mirrored BAF is the folded-normal mean around b with
per-SNP SD `baf_sd`. Grid: p 0.10-1.00 (step 0.01) x psi 1.5-5.0 (step 0.02); states n = 0..`max_cn`, m <= n/2. At
each grid point every segment takes its lowest-cost state (squared residuals scaled by `sd_log2`, `sd_baf`), costs
are averaged with segment-length weights, and a self-consistency penalty ((psi - weighted mean n) / 0.1)^2 is added.
The minimum is reported with the best alternative whose ploidy differs by > 0.6.
**Assumptions.** Clonal integer copy numbers; log2 ratios centred on the genome average (cnv_segment `centre = total`);
BAF from germline heterozygous SNPs.
**Validation (measured).** Demo segments (true segmentation, purity 0.65, ploidy 2.539): purity 0.65, ploidy 2.54,
13/13 total and 13/13 minor copy numbers correct. From cnv_segment's own segments of the same bins: purity 0.65,
ploidy 2.54. Without the BAF column the same segments give purity 0.97, ploidy 3.54 (a wrong, degenerate solution):
log2 ratios alone do not identify purity and ploidy here.
**References.** Carter et al. 2012 Nat Biotechnol 30:413-421 (ABSOLUTE); Van Loo et al. 2010 PNAS 107:16910-16915
(ASCAT); Shen & Seshan 2016 Nucleic Acids Res 44:e131 (FACETS).

### clonal_ccf: clonal structure from cancer cell fractions
**Algorithm.** Point CCF = VAF (p n + 2(1-p)) / p (multiplicity 1). Clustering: binomial mixture, cluster k with CCF
phi_k, alt ~ Binomial(depth, p phi_k / (p n + 2(1-p))). EM with the log-likelihood pre-computed on a CCF grid
(0.01-1.20, step 0.01): E-step responsibilities, M-step weights and grid-maximised phi_k; 4 restarts per K; K = 1..
`k_max` chosen by BIC = -2 log L + (2K - 1) log N.
**Assumptions.** Purity and local copy number known; every mutation on one tumour copy; one sample.
**Validation (measured).** 300 synthetic mutations, clones at CCF 1.0 / 0.5 / 0.2 (60/25/15 %), purity 0.7, copy
numbers 1-4, depth ~120: K = 3 chosen, cluster CCFs 0.99 / 0.49 / 0.19 (max error 0.01), adjusted Rand index 0.91.
Runtime ~0.5 s.
**References.** Roth et al. 2014 Nat Methods 11:396-398 (PyClone); Dentro, Wedge & Van Loo 2017 Cold Spring Harb
Perspect Med 7:a026625; Schwarz 1978 Ann Stat 6:461-464 (BIC).

## Mutational signatures

### sbs96_catalog: SBS96 mutational catalogue (advanced)

**Algorithm.** For every SNV in the VCF, the reference base and its two neighbours are read from the FASTA. Because
both DNA strands carry the same event, the mutation is named from the pyrimidine of the base pair: if REF is G or A the
trinucleotide is reverse-complemented and the ALT base complemented, so `G>T` in context `CGA` becomes `T[C>A]G`.
Counts are returned in the conventional order (C>A, C>G, C>T, T>A, T>C, T>G; within each class 5' base A,C,G,T then
3' base A,C,G,T), giving the 96-element vector that all signature software consumes.

**Assumptions.** The VCF and FASTA are the same genome build (REF must match, or the record is skipped and counted);
variants are somatic, biallelic SNVs; counts are raw, not normalised for trinucleotide opportunity.

**Validation (measured).** Demo: 300 SNVs drawn from a 70:30 mix of two synthetic signatures (SYN-A, SYN-C) and placed
at random positions of the 30 kb synthetic reference with matching contexts. The catalogue reproduces the drawn counts
exactly (`Matches drawn counts` = 1.0, all 300 used, 0 skipped) and its cosine similarity to the expected spectrum is
0.952: the shortfall is sampling noise from 300 mutations, not a method error. Unit tests also check the strand
convention (`CGT`/`T` → `A[C>A]G`) and that non-SNVs, REF mismatches, unknown contigs and contig-edge positions are
each skipped and reported.

**References.** Alexandrov et al. (2013) *Cell Rep* 3:246-259; Alexandrov et al. (2013) *Nature* 500:415-421.

### signatures_extract: de novo signature extraction (advanced)

**Algorithm.** Non-negative matrix factorisation of the catalogue matrix V (96 × samples) into W (96 × k signatures,
columns normalised to sum to 1) and H (k × samples exposures), fitted by multiplicative updates minimising the
Kullback-Leibler divergence (`sklearn.decomposition.NMF`, `solver="mu"`, `beta_loss="kullback-leibler"`), which suits
Poisson counts. The fit is repeated on Poisson-resampled (bootstrap) catalogues; each run's signatures are paired with
the first run's by the Hungarian algorithm on cosine similarity (`scipy.optimize.linear_sum_assignment`) and averaged.
*Stability* of a signature is the mean cosine of its copies to that average. With `k = 0` the tool scans k = 2..k_max
and keeps the largest k whose signatures are all stable (min stability ≥ `min_stability`) and that still improves the
mean reconstruction cosine by ≥ 0.002: the SigProfilerExtractor idea, simplified. Exposures are finally refitted to
the unresampled data by NNLS.

**Assumptions.** Mutations are the sum of independent processes with constant profiles; enough samples and mutations
that the shared structure is visible; NMF's solution is identifiable only up to the mixing actually present in the
cohort.

**Validation (measured).** Demo: 30 synthetic samples, Poisson counts, mean burden ≈ 400 mutations, built from four
synthetic signatures each active in ~60 % of samples. The automatic search chooses k = 4 (the truth); mean cosine of
matched signatures to the truth 0.996; Pearson correlation of matched exposures with the truth 0.996; min stability
0.994; mean reconstruction cosine 0.975. Over-factorising is visible: at k = 5 the minimum stability falls to 0.64
while the reconstruction cosine barely moves (0.9755 vs 0.9751), which is exactly why the rule uses stability.
Tests additionally require min cosine > 0.9 on an independent seed (24 samples) and that `choose_k` returns the true k.

**References.** Alexandrov et al. (2013) *Cell Rep* 3:246-259; Alexandrov et al. (2020) *Nature* 578:94-101;
Lee & Seung (1999) *Nature* 401:788-791.

### signatures_refit: signature refitting (advanced)

**Algorithm.** For each sample, non-negative least squares (`scipy.optimize.nnls`; Lawson & Hanson) solves
min ‖v − S e‖ subject to e ≥ 0, where S holds the user's signatures (columns rescaled to sum to 1). Backward
elimination then repeatedly drops the signature whose removal costs the least reconstruction cosine, while that loss is
below `threshold` (the deconstructSigs / SigProfilerAssignment idea). Uncertainty: the sample's mutations are resampled
multinomially `n_boot` times and refitted with the retained signatures, giving 2.5-97.5 % percentile intervals.

**Assumptions.** Every active process is represented in the supplied signature matrix; the catalogue is large enough
that multinomial resampling reflects its uncertainty. No COSMIC data is bundled (licence): the demo uses six synthetic
SYN-* signatures generated by formulas in `synth_signatures.py`, and users supply their own signature CSV.

**Validation (measured).** Demo: 10 synthetic tumours (~500 mutations each) built from three of the six SYN signatures
and refitted against all six. Mean absolute error of exposure *shares* 0.0089; 0 false-positive assignments (no unused
signature given ≥ 5 % of a sample's mutations); mean reconstruction cosine 0.985. A unit test confirms backward
elimination recovers the single true signature exactly (1000 mutations of pure SYN-A → one signature kept, exposure
1000 ± 2 %) and that ≥ 80 % of fitted exposures lie inside their bootstrap intervals.

**References.** Alexandrov et al. (2020) *Nature* 578:94-101; Lawson & Hanson (1974) *Solving Least Squares Problems*;
Rosenthal et al. (2016) *Genome Biol* 17:31.

## Editing, populations & phylogeny

### crispr_guides: CRISPR-Cas9 guide design (routine)

**Algorithm.** *Guide finding*: SpCas9 requires 5'-NGG-3' immediately 3' of a 20-nt protospacer; forward-strand guides
are found by scanning for `NGG`, reverse-strand guides by scanning for `CCN` on the forward strand. The blunt cut falls
3 bp from the PAM. *On-target heuristic*: a transparent rule score (GC 40-60 % rewarded, outside 30-80 % penalised,
`TTTT` penalised because it can terminate U6 transcription, homopolymer runs ≥ 5 penalised, a G next to the PAM and at
the 5' end rewarded), clipped to 0-100. It is **not** a trained efficiency model (not Doench Rule Set 2 / Azimuth) and
is documented as a ranking aid only. *Off-target scan*: every NGG (optionally NAG) site in the reference is collected
by vectorised comparisons, all candidate protospacers are stacked into one matrix and mismatches counted in a single
pass; sites within `max_mm` mismatches are scored with the MIT formula (Hsu et al. 2013 position weights as implemented
in CRISPOR): score = 100 ∏(1 − w_i) / (1 + 4(19 − d)/19) / n², and the guide's aggregate specificity is
100/(100 + Σ off-target scores).

**Assumptions.** Mismatch-only similarity (no bulges), SpCas9 PAM rules, chromatin and expression ignored; the whole
reference fits in memory (fine for the 30 kb demo, not for a mammalian genome: real tools use a BWA/CRISPOR index).

**Validation (measured).** Demo: target chr1:4000-4600 of the synthetic genome; five extra copies of the best-heuristic
guide were planted elsewhere (two with 1 mismatch, three with 2, all in the PAM-distal half). Recall of planted
off-targets 1.0 (5/5); 44 candidate guides found in the window; the recommended guide reaches 100 % specificity while
the least specific guide scanned scores 45.3 %: the intended teaching point. Unit tests check PAM handling on both
strands, that a mismatch next to the PAM scores far lower than one at position 1 (whose Hsu weight is 0, so
`mit_score([0]) = 100`), that `specificity([100]) = 50`, and that poly-T and AT-rich guides are flagged.

**References.** Jinek et al. (2012) *Science* 337:816-821; Hsu et al. (2013) *Nat Biotechnol* 31:827-832;
Haeussler et al. (2016) *Genome Biol* 17:148.

### popgen_pca: allele frequencies, Hardy-Weinberg and PCA (routine)

**Algorithm.** Allele frequency p per SNP from the dosage matrix, ignoring missing calls. Hardy-Weinberg: the exact
test of Wigginton, Cutler & Abecasis (2005): conditional on the allele counts, the probability of every genotype table
is generated by the paper's recursion from the most likely heterozygote count, and the p value is the summed
probability of all tables no more likely than the observed one. With population labels each population is tested
separately and the per-SNP p value is the smallest, Bonferroni-adjusted by the number of populations. F_ST uses
Hudson's estimator as a ratio of averages over SNPs. PCA: genotypes are centred on 2p and divided by √(p(1−p))
(Patterson et al. 2006), missing values mean-imputed, then SVD; variance explained comes from the singular values.

**Assumptions.** Biallelic SNPs coded 0/1/2; samples unrelated; SNPs approximately independent (no LD pruning is done
here); missing data missing-at-random.

**Validation (measured).** Demo: 120 individuals, 3 populations, 600 SNPs simulated under the Balding-Nichols model
with F_ST = 0.10, and 20 SNPs given an excess of homozygotes (80 % of heterozygotes converted) to imitate allele
drop-out. Measured: estimated F_ST 0.098 (simulated 0.10); all 20 planted SNPs detected at p < 0.05/600 with **0**
false positives; k-means on PC1-PC2 matches the population labels exactly (adjusted Rand index 1.00); PC1 explains
7.0 % of the standardised variance. Pooling the populations instead of testing within them flags 3 further SNPs that
are in equilibrium and raises the mean −log10 p of equilibrium SNPs from 0.23 to 0.64: the Wahlund effect, quantified.
Honest limitation: at the weaker F_ST = 0.03 the pooled test flags **no** extra SNPs at this sample size (the
inflation, 0.23 → 0.39 in mean −log10 p, stays below the Bonferroni threshold), so the demo uses F_ST = 0.10 to make
the effect visible. The exact test itself was checked against a direct multinomial computation on 460 random genotype
tables: maximum absolute difference < 1e-9.

**References.** Wigginton et al. (2005) *Am J Hum Genet* 76:887-893; Patterson et al. (2006) *PLoS Genet* 2:e190;
Hudson et al. (1992) *Genetics* 132:583-589.

### nj_tree: neighbour-joining tree (routine)

**Algorithm.** Pairwise p-distances (fraction of differing columns, gaps and Ns skipped pairwise), optionally corrected
with Jukes-Cantor d = −¾ ln(1 − 4p/3) (capped near saturation). Neighbour joining (Saitou & Nei 1987) repeatedly joins
the pair minimising Q_ij = (n−2)d_ij − Σ_k d_ik − Σ_k d_jk, assigns branch lengths
l_i = ½d_ij + (Σd_i − Σd_j)/(2(n−2)), and replaces the pair with one node until two remain; the result is written as
Newick (attached as `tree.nwk`) and drawn as a rectangular tree. Bootstrap: alignment columns are resampled with
replacement, the tree rebuilt, and each branch's support is the fraction of replicates containing the same split
(splits computed by edge removal on a `networkx` graph). Topologies are compared with the Robinson-Foulds distance.

**Assumptions.** Sequences are aligned and of equal length; distances are approximately additive; Jukes-Cantor's equal
base frequencies and equal rates. The tree is unrooted: the leftmost node of the drawing is an arbitrary traversal
start, not an ancestor.

**Validation (measured).** Demo: 8 sequences of 1500 bp evolved down a random tree under Jukes-Cantor with mean branch
length 0.05 substitutions/site. Robinson-Foulds distance to the true topology 0 of a maximum 10 (every split
recovered); minimum bootstrap support 0.73 over 100 replicates; mean p-distance 0.217 against mean corrected distance
0.268, showing the saturation correction at work. Honest limitation: with faster branches (mean 0.08) at the same
alignment length the method misplaced one short internal branch in 2 of 5 random trees (RF = 2), which the bootstrap
column flags as low support; lengthening the alignment to 2500 bp removed the errors in those cases.

**References.** Saitou & Nei (1987) *Mol Biol Evol* 4:406-425; Jukes & Cantor (1969) in *Mammalian Protein Metabolism*;
Felsenstein (1985) *Evolution* 39:783-791; Robinson & Foulds (1981) *Math Biosci* 53:131-147.
