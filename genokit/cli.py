"""Command line: list tools, show a tool's help, run a tool on a file or on its demo data.

    python -m genokit list                          # every tool, grouped by area
    python -m genokit help TOOL                     # what it does, parameters (with ranges), references
    python -m genokit run TOOL [FILE ...] [-p name=value ...] [-o OUTDIR]
                                                    # no FILE: runs on the tool's synthetic demo data;
                                                    # several files only for 'bundle' tools (e.g. ref.fa reads.fq)
    python -m genokit simulate OUTDIR [--seed N]   # write the synthetic reference, genes, reads and truth files
Results go to OUTDIR (default ./results/TOOL): result.json, PNG images, CSV tables and output files (SAM, VCF ...).
"""
from __future__ import annotations

import argparse
import sys
import textwrap
from pathlib import Path

from . import io, registry


def cmd_list(_a) -> int:
    for area in registry.areas():
        print(f"\n{area}")
        for t in registry.all_tools():
            if t.area == area:
                print(f"  {t.id:<24} [{t.level}] {t.summary}")
    return 0


def cmd_help(a) -> int:
    t = registry.get(a.tool)
    print(f"{t.title}  ({t.id}, {t.level}, input: {t.input_kind})\n")
    print(textwrap.fill(t.summary, 100), "\n")
    print(t.help.strip(), "\n")
    if t.params:
        print("Parameters (-p name=value):")
        for p in t.params:
            rng = f" [{p.min}..{p.max}]" if p.min is not None or p.max is not None else ""
            ch = f" one of {p.choices}" if p.choices else ""
            print(f"  {p.name:<18} default {p.default!r}{rng}{ch} {p.unit}")
            print(textwrap.indent(textwrap.fill(p.help, 90), " " * 22))
    if t.references:
        print("\nReferences:")
        for r in t.references:
            print("  -", r)
    return 0


def cmd_run(a) -> int:
    t = registry.get(a.tool)
    params = {}
    for kv in a.param or []:
        if "=" not in kv:
            raise SystemExit(f"-p expects name=value, got {kv!r}")
        k, v = kv.split("=", 1)
        params[k] = v
    data = io.load_paths(t.input_kind, a.file) if a.file else None
    res = t.execute(data, params)
    out = Path(a.out or Path("results") / t.id)
    files = res.save(out)
    for m in res.metrics:
        print(f"  {m['label']}: {m['value']} {m['unit']}")
    print(f"{len(files)} file(s) written to {out}")
    return 0


def cmd_simulate(a) -> int:
    from .synth_files import write_demo_files
    for p in write_demo_files(Path(a.outdir), seed=a.seed):
        print(" ", p)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m genokit", description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list", help="list the tools")
    h = sub.add_parser("help", help="explain one tool")
    h.add_argument("tool")
    r = sub.add_parser("run", help="run a tool")
    r.add_argument("tool")
    r.add_argument("file", nargs="*", help="input file(s) (omit to use the synthetic demo data)")
    r.add_argument("-p", "--param", action="append", help="parameter name=value (repeatable)")
    r.add_argument("-o", "--out", help="output folder")
    s = sub.add_parser("simulate", help="write synthetic test files (reference, genes, reads, truth VCF)")
    s.add_argument("outdir")
    s.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    try:
        return {"list": cmd_list, "help": cmd_help, "run": cmd_run, "simulate": cmd_simulate}[a.cmd](a)
    except (KeyError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
