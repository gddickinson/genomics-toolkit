"""Germline pipeline (simulate -> QC -> trim -> map -> call -> filter -> annotate) as a tiny make-like runner.

The same DAG as pipelines/Snakefile and pipelines/main.nf, in plain Python, so it runs (and is tested) without
Snakemake or Nextflow installed. Like a workflow manager, it runs a rule only when an output is missing or older than
an input, in dependency order, and stops at the first failing step.

    python scripts/run_pipeline.py [--workdir pipeline_out] [--force] [--subprocess]
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def rules(d: Path) -> list[dict]:
    """Each rule: name, inputs, outputs, and the genokit CLI arguments that make the outputs."""
    data, res = d / "data", d / "results"
    ref, gff, fq = data / "reference.fa", data / "genes.gff3", data / "reads.fastq"
    return [
        {"name": "simulate", "inputs": [], "outputs": [ref, gff, fq, data / "truth.vcf"],
         "args": ["simulate", str(data)]},
        {"name": "qc", "inputs": [fq], "outputs": [res / "qc" / "result.json"],
         "args": ["run", "fastq_qc", str(fq), "-o", str(res / "qc")]},
        {"name": "trim", "inputs": [fq], "outputs": [res / "trim" / "trimmed.fastq"],
         "args": ["run", "fastq_trim", str(fq), "-o", str(res / "trim")]},
        {"name": "map", "inputs": [ref, res / "trim" / "trimmed.fastq"], "outputs": [res / "map" / "aligned.sam"],
         "args": ["run", "read_mapper", str(ref), str(res / "trim" / "trimmed.fastq"), "-o", str(res / "map")]},
        {"name": "coverage", "inputs": [res / "map" / "aligned.sam"], "outputs": [res / "coverage" / "result.json"],
         "args": ["run", "coverage_stats", str(res / "map" / "aligned.sam"), "-o", str(res / "coverage")]},
        {"name": "call", "inputs": [ref, res / "map" / "aligned.sam"], "outputs": [res / "call" / "calls.vcf"],
         "args": ["run", "germline_caller", str(ref), str(res / "map" / "aligned.sam"), "-o", str(res / "call")]},
        {"name": "filter", "inputs": [res / "call" / "calls.vcf"], "outputs": [res / "filter" / "filtered.vcf"],
         "args": ["run", "vcf_filter", str(res / "call" / "calls.vcf"), "-o", str(res / "filter")]},
        {"name": "annotate", "inputs": [ref, gff, res / "filter" / "filtered.vcf"],
         "outputs": [res / "annotate" / "annotated.vcf"],
         "args": ["run", "variant_annotate", str(ref), str(gff), str(res / "filter" / "filtered.vcf"), "-o",
                  str(res / "annotate")]},
    ]


def order(rs: list[dict]) -> list[dict]:
    """Topological order: a rule runs after every rule producing one of its inputs."""
    producer = {str(o): r["name"] for r in rs for o in r["outputs"]}
    deps = {r["name"]: {producer[str(i)] for i in r["inputs"] if str(i) in producer} for r in rs}
    done, out = set(), []
    while len(out) < len(rs):
        ready = [r for r in rs if r["name"] not in done and deps[r["name"]] <= done]
        if not ready:
            raise RuntimeError("cycle in the pipeline graph")
        for r in ready:
            out.append(r)
            done.add(r["name"])
    return out


def stale(rule: dict, force: bool) -> bool:
    if force or not all(o.exists() for o in rule["outputs"]):
        return True
    newest_in = max((i.stat().st_mtime for i in rule["inputs"]), default=0)
    return min(o.stat().st_mtime for o in rule["outputs"]) < newest_in


def run(workdir: Path, force: bool = False, use_subprocess: bool = False, quiet: bool = False) -> dict:
    """Run the pipeline; returns {rule name: 'ran' | 'up to date'} plus a truth comparison of the final calls."""
    from genokit.cli import main as cli
    status = {}
    for r in order(rules(Path(workdir))):
        if not stale(r, force):
            status[r["name"]] = "up to date"
            continue
        t = time.time()
        if use_subprocess:
            code = subprocess.run([sys.executable, "-m", "genokit", *r["args"]], cwd=ROOT,
                                  capture_output=quiet).returncode
        else:
            code = cli(r["args"]) if not quiet else _quiet(cli, r["args"])
        if code != 0:
            raise RuntimeError(f"rule {r['name']} failed (exit code {code})")
        missing = [str(o) for o in r["outputs"] if not o.exists()]
        if missing:
            raise RuntimeError(f"rule {r['name']} did not create {missing}")
        status[r["name"]] = f"ran in {time.time() - t:.1f} s"
        if not quiet:
            print(f"[{r['name']}] {status[r['name']]}")
    status["evaluation"] = evaluate(Path(workdir))
    return status


def _quiet(fn, args):
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(args)


def evaluate(workdir: Path) -> dict:
    """Compare the PASS calls with truth.vcf (the synthetic truth written by `simulate`)."""
    from genokit.core_variants import compare
    from genokit.formats_aln import read_vcf
    from genokit.formats_seq import read_fasta
    d = Path(workdir)
    ref = read_fasta((d / "data" / "reference.fa").read_text())
    truth = read_vcf((d / "data" / "truth.vcf").read_text()).variants
    calls = [v for v in read_vcf((d / "results" / "filter" / "filtered.vcf").read_text()).variants
             if v.filter == "PASS"]
    c = compare(calls, truth, ref)["all"]
    return {k: c[k] for k in ("tp", "fp", "fn", "precision", "recall", "f1")}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workdir", default=str(ROOT / "pipeline_out"))
    ap.add_argument("--force", action="store_true", help="re-run every rule")
    ap.add_argument("--subprocess", action="store_true", help="run each step as `python -m genokit` (like a "
                                                              "workflow manager would)")
    a = ap.parse_args()
    st = run(Path(a.workdir), a.force, a.subprocess)
    ev = st.pop("evaluation")
    print("PASS calls vs truth: " + ", ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}"
                                              for k, v in ev.items()))


if __name__ == "__main__":
    main()
