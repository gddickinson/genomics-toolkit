"""FastAPI web app for Genomics & Variant Analysis Toolkit: serves the front end in static/ and the JSON API under /api.

Run with `python run_web.py` (http://127.0.0.1:8274, local only). `scripts/build_static.py` exports every path in
STATIC_ENDPOINTS to JSON for the static demo site, so the demo results there are exactly what this server returns.
"""
import json
from functools import cache
from pathlib import Path

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from .. import __version__, io, registry
from ..glossary import GLOSSARY
from ..workflows import WORKFLOWS

STATIC = Path(__file__).resolve().parent / "static"
ROOT = Path(__file__).resolve().parents[2]
TITLE = "Genomics & Variant Analysis Toolkit"
TAGLINE = ("From reads to variants and cancer genomics: FASTQ QC, k-mer analysis, alignment, variant calling, VCF "
           "filtering, copy-number segmentation, purity, mutational signatures and CRISPR guide design, with "
           "Snakemake, Nextflow and Docker examples.")
REPO = "https://github.com/gddickinson/genomics-toolkit"
DOCS = {"readme": ("README", "README.md"), "usage": ("Usage guide", "docs/usage_guide.md"),
        "methods": ("Methods and validation", "docs/methods.md")}

app = FastAPI(title=TITLE)
app.mount("/static", StaticFiles(directory=STATIC), name="static")


@app.get("/", include_in_schema=False)
def index():
    return FileResponse(STATIC / "index.html")


@app.get("/api/info")
def info():
    tools = registry.all_tools()
    return {"title": TITLE, "tagline": TAGLINE, "version": __version__, "repo": REPO,
            "areas": registry.areas(), "levels": registry.LEVELS, "n_tools": len(tools),
            "n_routine": sum(t.level == "routine" for t in tools),
            "n_advanced": sum(t.level == "advanced" for t in tools),
            "docs": [{"id": k, "title": v[0], "file": v[1]} for k, v in DOCS.items()],
            "max_upload_mb": io.MAX_UPLOAD // 2**20}


@app.get("/api/tools")
def tools():
    return [t.describe() for t in registry.all_tools()]


@cache
def _demo(tool_id: str) -> dict:
    return registry.get(tool_id).execute().to_dict()


@app.get("/api/demo/{tool_id}")
async def demo(tool_id: str):
    """The tool run on its synthetic demo data with default parameters (cached)."""
    try:
        registry.get(tool_id)
    except KeyError as e:
        raise HTTPException(404, str(e))
    return await run_in_threadpool(_demo, tool_id)


@app.post("/api/run/{tool_id}")
async def run(tool_id: str, params: str = Form("{}"), file: list[UploadFile] | None = File(None)):
    """Run a tool with parameters (JSON object) on uploaded file(s), or on its demo data when no file is sent.
    'bundle' tools take several files (e.g. reference FASTA + reads) or one .zip; other tools take one file."""
    try:
        tool = registry.get(tool_id)
    except KeyError as e:
        raise HTTPException(404, str(e))
    uploads = [f for f in (file or []) if f is not None and f.filename]
    try:
        p = json.loads(params or "{}")
        data = None
        if uploads:
            raws = []
            for f in uploads:
                raw = await f.read(io.MAX_UPLOAD + 1)
                if len(raw) > io.MAX_UPLOAD:
                    raise ValueError("file too large (limit 200 MB)")
                raws.append((raw, f.filename))
            if tool.input_kind == "bundle":
                data = await run_in_threadpool(io.load_bundle_files, raws)
            elif len(raws) > 1:
                raise ValueError(f"this tool takes one {tool.input_kind} file")
            else:
                data = await run_in_threadpool(io.load, tool.input_kind, *raws[0])
        res = await run_in_threadpool(tool.execute, data, p)
    except (ValueError, TypeError, KeyError) as e:
        raise HTTPException(400, str(e))
    out = res.to_dict()
    if uploads:
        out["meta"]["filename"] = ", ".join(f.filename for f in uploads)
    return out


@app.get("/api/glossary")
def glossary():
    return [{"term": k, "text": v} for k, v in sorted(GLOSSARY.items(), key=lambda kv: kv[0].lower())]


@app.get("/api/workflows")
def workflows():
    return WORKFLOWS


@app.get("/api/docs/{name}")
def docs(name: str):
    if name not in DOCS:
        raise HTTPException(404, "unknown document")
    title, file = DOCS[name]
    return {"id": name, "title": title, "file": file, "markdown": (ROOT / file).read_text(encoding="utf-8")}


def static_endpoints() -> list[str]:
    """GET paths (without /api) written to the static site as api/<path>.json."""
    return (["/info", "/tools", "/glossary", "/workflows"] + [f"/demo/{t.id}" for t in registry.all_tools()]
            + [f"/docs/{d}" for d in DOCS])


STATIC_ENDPOINTS = static_endpoints()
