"""Input loaders for the genomics kinds (fasta, fastq, sam, vcf, gff, table, bundle), each on a small generated file."""
import gzip
import io as _io
import zipfile

import pytest

from genokit import io
from genokit.formats_aln import Sam, SamRecord, Variant, write_sam, write_vcf
from genokit.formats_seq import Reads, Transcript, write_fasta, write_fastq, write_gff

REF = {"chr1": "ACGTACGTAC" * 10, "chr2": "TTTTGGGGCC" * 5}


def test_fasta_roundtrip_and_gzip():
    text = write_fasta(REF, width=7)
    assert io.load("fasta", text.encode(), "r.fa") == REF
    assert io.load("fasta", gzip.compress(text.encode()), "r.fa.gz") == REF
    with pytest.raises(ValueError):
        io.load("fasta", b"ACGT\n", "bad.fa")


def test_fastq_roundtrip_and_errors():
    r = Reads()
    r.append("r1", "ACGTN", "IIII#")
    r.append("r2", "GGCC", "5555")
    back = io.load("fastq", write_fastq(r).encode(), "x.fq")
    assert back.seqs == r.seqs and back.quals == r.quals and back.names == ["r1", "r2"]
    with pytest.raises(ValueError):
        io.load("fastq", b"@r1\nACGT\n+\nII\n", "x.fq")  # length mismatch
    with pytest.raises(ValueError):
        io.load("fastq", b"@r1\nACGT\n+\n", "x.fq")  # truncated record


def test_sam_roundtrip_and_bam_rejected():
    sam = Sam({"chr1": 100}, [SamRecord("q1", 16, "chr1", 9, 60, "5M1I4M2D3M", "ACGTACGTACGTA", "I" * 13),
                              SamRecord("q2", 4, "*", -1, 0, "*", "ACGT", "IIII")])
    back = io.load("sam", write_sam(sam).encode(), "a.sam")
    assert back.refs == {"chr1": 100}
    r = back.records[0]
    assert r.pos == 9 and r.reverse and r.ref_len() == 5 + 4 + 2 + 3 and not back.records[1].mapped
    with pytest.raises(ValueError, match="BAM"):
        io.load("sam", b"BAM\x01rest", "a.bam")


def test_vcf_roundtrip_multiallelic_split():
    vs = [Variant("chr1", 5, "A", "G", 50.0, "PASS", {"DP": 20, "SB": "5,5,4,6"}),
          Variant("chr1", 9, "AC", "A", None, ".", {"INDEL": True})]
    vs[0].fmt = {"GT": "0/1", "AD": "10,10"}
    vs[1].fmt = {"GT": "1/1"}
    text = write_vcf(vs, {"chr1": 100}, sample="S")
    back = io.load("vcf", text.encode(), "v.vcf").variants
    assert [v.key for v in back] == [v.key for v in vs]
    assert back[0].info["DP"] == "20" and back[1].info["INDEL"] is True and back[0].fmt["GT"] == "0/1"
    multi = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t3\t.\tG\tA,T\t9\t.\t.\n"
    assert [v.alt for v in io.load("vcf", multi.encode(), "m.vcf").variants] == ["A", "T"]


def test_gff_cds_grouping_and_minus_strand():
    tx = Transcript("T1.t1", "T1", "chr1", "-", [(10, 20), (30, 41)])
    back = io.load("gff", write_gff([tx]).encode(), "g.gff3")
    assert back[0].cds == tx.cds and back[0].strand == "-" and back[0].gene == "T1"
    assert len(back[0].cds_seq(REF)) == 21


def test_table_csv_and_tsv():
    assert list(io.load("table", b"a,b\n1,2\n", "t.csv").columns) == ["a", "b"]
    assert io.load("table", b"a\tb\n1\t2\n", "t.tsv").shape == (1, 2)


def test_bundle_from_files_and_zip():
    fa, vcf = write_fasta(REF).encode(), write_vcf([Variant("chr1", 5, "A", "G")]).encode()
    b = io.load_bundle_files([(fa, "ref.fasta"), (vcf, "calls.vcf.gz")]) if False else \
        io.load_bundle_files([(fa, "ref.fasta"), (gzip.compress(vcf), "calls.vcf.gz")])
    assert b["fasta"] == REF and len(b["vcf"].variants) == 1
    buf = _io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("data/ref.fa", fa)
        z.writestr("data/t.csv", b"x\n1\n")
        z.writestr("data/a.sam", write_sam(Sam({"chr1": 100}, [])).encode())
    b = io.load("bundle", buf.getvalue(), "all.zip")
    assert b["fasta"] == REF and len(b["tables"]) == 1 and len(b["sam"]) == 1
    with pytest.raises(ValueError, match="extension"):
        io.load_bundle_files([(b"x", "mystery.bin")])


def test_load_paths_multi(tmp_path):
    (tmp_path / "r.fa").write_text(write_fasta(REF))
    (tmp_path / "g.gff3").write_text(write_gff([Transcript("t", "g", "chr1", "+", [(0, 30)])]))
    b = io.load_paths("bundle", [tmp_path / "r.fa", tmp_path / "g.gff3"])
    assert set(b) >= {"fasta", "gff"}
    with pytest.raises(ValueError):
        io.load_paths("fasta", [tmp_path / "r.fa", tmp_path / "r.fa"])
