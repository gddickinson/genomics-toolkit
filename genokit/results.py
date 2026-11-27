"""Result: what every tool returns. One format for the CLI (saved to a folder), the web app and the static site.

A result is a list of display blocks plus headline numbers:
- `metric(label, value, unit, help)`: a headline tile (help = tooltip).
- `image(title, array_or_rgb, caption, cmap)`: a picture (2-D arrays are colour-mapped; see render.py).
- `table(title, columns, rows)`: a table (also saved as CSV).
- `plot(title, series, xlabel, ylabel)`: line / scatter / bar series drawn by the browser (plot.js).
- `note(text)`: a markdown paragraph (interpretation, warnings).
- `attach(name, text)`: an output file (SAM, VCF, FASTQ ...) written by `save()`; the JSON lists only its name and size,
  so pipelines (Snakemake / Nextflow) can chain tools through these files.
"""
from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import render


def _clean(v):
    """JSON-safe value: numpy scalars to Python, NaN/inf to None, arrays to lists."""
    if isinstance(v, np.ndarray):
        return [_clean(x) for x in v.tolist()]
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, dict):
        return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


@dataclass
class Result:
    title: str = ""
    metrics: list = field(default_factory=list)
    blocks: list = field(default_factory=list)
    meta: dict = field(default_factory=dict)
    files: dict = field(default_factory=dict)

    def metric(self, label, value, unit="", help="", digits=4):
        if isinstance(value, (float, np.floating)):
            value = float(f"{float(value):.{digits}g}") if math.isfinite(value) else None
        self.metrics.append({"label": label, "value": _clean(value), "unit": unit, "help": help})
        return self

    def image(self, title, arr, caption="", cmap="gray", vmin=None, vmax=None, overlay=None):
        """`overlay`: optional list of {"x": [...], "y": [...], "color": "#hex", "r": px} point sets drawn on top."""
        png = render.to_png_data_url(np.asarray(arr), cmap=cmap, vmin=vmin, vmax=vmax)
        h, w = np.asarray(arr).shape[:2]
        self.blocks.append({"type": "image", "title": title, "src": png, "caption": caption, "w": w, "h": h,
                            "overlay": _clean(overlay or [])})
        return self

    def table(self, title, columns, rows, caption="", max_rows=500):
        rows = [list(r) for r in rows]
        self.blocks.append({"type": "table", "title": title, "columns": list(columns), "rows": _clean(rows[:max_rows]),
                            "n_rows": len(rows), "caption": caption})
        return self

    def plot(self, title, series, xlabel="", ylabel="", caption="", logx=False, logy=False):
        """series: [{"name", "x", "y", "kind": line|scatter|bar|step, optional "err", "color"}]."""
        self.blocks.append({"type": "plot", "title": title, "series": _clean(series), "xlabel": xlabel,
                            "ylabel": ylabel, "caption": caption, "logx": logx, "logy": logy})
        return self

    def note(self, text):
        self.blocks.append({"type": "note", "text": text})
        return self

    def attach(self, name: str, text: str):
        self.files[name] = text
        return self

    def to_dict(self) -> dict:
        files = [{"name": k, "bytes": len(v.encode())} for k, v in self.files.items()]
        return _clean({"title": self.title, "metrics": self.metrics, "blocks": self.blocks, "meta": self.meta,
                       "files": files})

    def save(self, folder: Path) -> list[Path]:
        """Write result.json, one PNG per image and one CSV per table into `folder`; returns the paths."""
        import base64
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        out = [folder / "result.json"]
        out[0].write_text(json.dumps(self.to_dict(), indent=1))
        for i, b in enumerate(self.blocks):
            stem = f"{i:02d}_{render.slug(b.get('title', b['type']))}"
            if b["type"] == "image":
                p = folder / f"{stem}.png"
                p.write_bytes(base64.b64decode(b["src"].split(",", 1)[1]))
                out.append(p)
            elif b["type"] == "table":
                p = folder / f"{stem}.csv"
                with p.open("w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(b["columns"])
                    w.writerows(b["rows"])
                out.append(p)
        for name, text in self.files.items():
            p = folder / name
            p.write_text(text)
            out.append(p)
        return out
