"""Tool modules. Importing this package registers every tool (see registry.py), in the order below (= page order).

- reads.py        fastq_qc, fastq_trim                      (Reads & QC)
- kmers.py        kmer_spectrum                             (Reads & QC)
- alignment.py    pairwise_align, read_mapper               (Alignment & coverage)
- coverage.py     coverage_stats                            (Alignment & coverage)
- germline.py     genotype_likelihood, germline_caller      (Germline variants)
- vcf_tools.py    vcf_filter, variant_annotate              (Germline variants)
- somatic.py      somatic_caller, tmb                       (Cancer genomics)
- copynumber.py   cnv_segment, purity_ploidy (imports clonal.py: clonal_ccf)   (Cancer genomics)
- signatures.py   sbs96_catalog, signatures_extract, signatures_refit   (Mutational signatures)
- crispr.py       crispr_guides                             (Editing, populations & phylogeny)
- popgen.py       popgen_pca, nj_tree                       (Editing, populations & phylogeny)
"""
from importlib import import_module
from pathlib import Path

ORDER = ["reads", "kmers", "alignment", "coverage", "germline", "vcf_tools", "somatic", "copynumber", "signatures",
         "crispr", "popgen"]
_HERE = Path(__file__).resolve().parent

for _m in ORDER:
    if (_HERE / f"{_m}.py").exists():  # every listed module ships with the package; the check eases development
        import_module(f"{__name__}.{_m}")
