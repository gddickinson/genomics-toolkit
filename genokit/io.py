"""Input loaders: bytes (an upload or a file) -> the data a tool's `run` expects, chosen by the tool's `input_kind`.

Kinds:  image  -> 2-D float array (first plane / channel of a TIFF, PNG or JPEG)
        stack  -> 3-D float array (t or z, y, x) from a multi-page TIFF
        volume -> same as stack (z, y, x); tools document the voxel size parameter they need
        table  -> pandas DataFrame from CSV / TSV
        text   -> str (parsed by the tool itself)
        fasta  -> {name: sequence} (formats_seq.read_fasta)
        fastq  -> formats_seq.Reads (names, seqs, Phred+33 quality strings)
        sam    -> formats_aln.Sam (contig lengths from @SQ + records); text SAM, not BAM
        vcf    -> formats_aln.Vcf (variants, one per ALT allele)
        gff    -> list of formats_seq.Transcript (CDS segments grouped by Parent)
        bundle -> dict of several files (e.g. reference FASTA + reads): {"fasta", "fastq", "sam": [...], "vcf", "gff",
                  "tables": [(name, DataFrame)], "names": {kind: [file names]}}; from several uploads or one .zip
        none   -> no upload (the tool simulates or uses only parameters)
Text formats may be gzip-compressed (.gz). Projects add kinds here (one function each) and list them in KINDS.
"""
from __future__ import annotations

import io as _io
from pathlib import Path

import numpy as np

MAX_UPLOAD = 200 * 1024 * 1024


def _tiff(data: bytes) -> np.ndarray:
    import tifffile
    return tifffile.imread(_io.BytesIO(data)).astype(np.float32)


def _raster(data: bytes, name: str) -> np.ndarray:
    if name.lower().endswith((".tif", ".tiff")):
        return _tiff(data)
    from PIL import Image
    im = Image.open(_io.BytesIO(data))
    return np.asarray(im.convert("F") if im.mode not in ("I;16", "I") else im, dtype=np.float32)


def load_image(data: bytes, name: str = "") -> np.ndarray:
    a = _raster(data, name)
    while a.ndim > 2:  # first plane; an RGB(A) last axis becomes its first channel
        a = a[..., 0] if a.shape[-1] in (3, 4) and a.ndim == 3 and a.shape[0] > 4 else a[0]
    return a


def load_stack(data: bytes, name: str = "") -> np.ndarray:
    a = _raster(data, name)
    if a.ndim == 2:
        a = a[None]
    while a.ndim > 3:
        a = a[:, 0]
    return a


def load_table(data: bytes, name: str = ""):
    import pandas as pd
    data = _gunzip(data)
    sep = "\t" if name.lower().removesuffix(".gz").endswith((".tsv", ".txt")) else ","
    return pd.read_csv(_io.BytesIO(data), sep=sep)


def _gunzip(data: bytes) -> bytes:
    if data[:2] == b"\x1f\x8b":
        import gzip
        return gzip.decompress(data)
    return data


def load_text(data: bytes, name: str = "") -> str:
    return _gunzip(data).decode("utf-8", errors="replace")


def load_fasta(data: bytes, name: str = ""):
    from .formats_seq import read_fasta
    return read_fasta(load_text(data))


def load_fastq(data: bytes, name: str = ""):
    from .formats_seq import read_fastq
    return read_fastq(load_text(data))


def load_sam(data: bytes, name: str = ""):
    if data[:4] == b"BAM\x01" or (data[:2] == b"\x1f\x8b" and _gunzip(data)[:4] == b"BAM\x01"):
        raise ValueError("this is a binary BAM file; convert it to text first: samtools view -h file.bam > file.sam")
    from .formats_aln import read_sam
    return read_sam(load_text(data))


def load_vcf(data: bytes, name: str = ""):
    from .formats_aln import read_vcf
    return read_vcf(load_text(data))


def load_gff(data: bytes, name: str = ""):
    from .formats_seq import read_gff
    return read_gff(load_text(data))


EXT_KIND = {".fa": "fasta", ".fasta": "fasta", ".fna": "fasta", ".fq": "fastq", ".fastq": "fastq", ".sam": "sam",
            ".vcf": "vcf", ".gff": "gff", ".gff3": "gff", ".csv": "table", ".tsv": "table", ".txt": "table"}


def kind_of(name: str) -> str | None:
    """Input kind from a file name (.gz ignored), e.g. 'ref.fa.gz' -> 'fasta'."""
    n = name.lower()
    if n.endswith(".gz"):
        n = n[:-3]
    return next((k for ext, k in EXT_KIND.items() if n.endswith(ext)), None)


def load_bundle_files(files: list[tuple[bytes, str]]) -> dict:
    """Several files -> one dict keyed by kind (see the module docstring). A .zip is opened and its members used."""
    import zipfile
    items = []
    for data, name in files:
        if name.lower().endswith(".zip"):
            with zipfile.ZipFile(_io.BytesIO(data)) as z:
                for m in z.namelist():
                    if not m.endswith("/") and not Path(m).name.startswith("."):
                        items.append((z.read(m), Path(m).name))
        else:
            items.append((data, name))
    out: dict = {"sam": [], "tables": [], "names": {}}
    for data, name in items:
        k = kind_of(name)
        if k is None:
            raise ValueError(f"cannot tell the format of {name!r} from its extension "
                             f"(use one of {sorted(EXT_KIND)}, optionally .gz)")
        out["names"].setdefault(k, []).append(name)
        v = KINDS[k](data, name)
        if k == "sam":
            out["sam"].append(v)
        elif k == "table":
            out["tables"].append((name, v))
        else:
            out[k] = v
    return out


def load_bundle(data: bytes, name: str = "") -> dict:
    return load_bundle_files([(data, name)])


KINDS = {"image": load_image, "stack": load_stack, "volume": load_stack, "table": load_table, "text": load_text,
         "fasta": load_fasta, "fastq": load_fastq, "sam": load_sam, "vcf": load_vcf, "gff": load_gff,
         "bundle": load_bundle}


def load(kind: str, data: bytes, name: str = ""):
    if kind == "none":
        raise ValueError("this tool takes no input file")
    if kind not in KINDS:
        raise ValueError(f"no loader for input kind {kind!r}")
    if len(data) > MAX_UPLOAD:
        raise ValueError("file too large (limit 200 MB)")
    return KINDS[kind](data, name)


def load_path(kind: str, path: str | Path):
    p = Path(path)
    return load(kind, p.read_bytes(), p.name)


def load_paths(kind: str, paths: list) -> object:
    """One file -> load_path; several files (only for kind 'bundle') -> one bundle dict."""
    paths = [Path(p) for p in paths]
    if kind == "bundle":
        return load_bundle_files([(p.read_bytes(), p.name) for p in paths])
    if len(paths) != 1:
        raise ValueError(f"this tool takes one {kind} file, got {len(paths)}")
    return load_path(kind, paths[0])
