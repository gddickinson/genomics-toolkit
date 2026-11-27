"""Turn arrays into PNG data URLs for the web and saved results (Pillow only, no matplotlib).

Colour maps are small lookup tables so the output is the same everywhere: gray, magma, viridis, green, magenta,
cyan, fire, and `labels` (random but repeatable colours for segmentation labels, 0 = black).
"""
from __future__ import annotations

import base64
import io
import re

import numpy as np
from PIL import Image

_ANCHORS = {
    "gray": [(0, 0, 0), (255, 255, 255)],
    "magma": [(0, 0, 4), (81, 18, 124), (183, 55, 121), (252, 137, 97), (252, 253, 191)],
    "viridis": [(68, 1, 84), (59, 82, 139), (33, 145, 140), (94, 201, 98), (253, 231, 37)],
    "fire": [(0, 0, 0), (128, 0, 0), (255, 80, 0), (255, 200, 0), (255, 255, 255)],
    "green": [(0, 0, 0), (0, 255, 70)],
    "magenta": [(0, 0, 0), (255, 0, 255)],
    "cyan": [(0, 0, 0), (0, 230, 255)],
    "diverging": [(33, 102, 172), (247, 247, 247), (178, 24, 43)],
}


def lut(name: str) -> np.ndarray:
    pts = np.array(_ANCHORS[name], float)
    x = np.linspace(0, 1, len(pts))
    t = np.linspace(0, 1, 256)
    return np.stack([np.interp(t, x, pts[:, c]) for c in range(3)], 1).astype(np.uint8)


def label_colours(n: int, seed: int = 7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    c = rng.integers(60, 256, size=(max(n, 1) + 1, 3)).astype(np.uint8)
    c[0] = 0
    return c


def to_rgb(arr: np.ndarray, cmap: str = "gray", vmin=None, vmax=None) -> np.ndarray:
    """2-D array -> uint8 RGB via a colour map (robust 0.5-99.5 percentile scaling by default); RGB passes through."""
    a = np.asarray(arr)
    if a.ndim == 3 and a.shape[2] in (3, 4):
        if a.dtype != np.uint8:
            a = np.clip(a * (255 if a.max() <= 1.0 else 1), 0, 255).astype(np.uint8)
        return a[..., :3]
    if a.ndim != 2:
        raise ValueError(f"expected a 2-D or RGB image, got shape {a.shape}")
    if cmap == "labels":
        lab = a.astype(np.int64)
        cols = label_colours(int(lab.max()) if lab.size else 0)
        return cols[np.clip(lab, 0, len(cols) - 1)]
    a = a.astype(float)
    finite = a[np.isfinite(a)]
    lo = vmin if vmin is not None else (np.percentile(finite, 0.5) if finite.size else 0)
    hi = vmax if vmax is not None else (np.percentile(finite, 99.5) if finite.size else 1)
    if hi <= lo:
        hi = lo + 1
    idx = np.clip((np.nan_to_num(a, nan=lo) - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
    return lut(cmap)[idx]


def composite(channels: list[np.ndarray], cmaps: list[str]) -> np.ndarray:
    """Additive colour overlay of several channels (e.g. green + magenta for colocalisation)."""
    acc = np.zeros(channels[0].shape + (3,), float)
    for ch, cm in zip(channels, cmaps):
        acc += to_rgb(ch, cm).astype(float)
    return np.clip(acc, 0, 255).astype(np.uint8)


def to_png_data_url(arr: np.ndarray, cmap="gray", vmin=None, vmax=None, max_side=768) -> str:
    rgb = to_rgb(arr, cmap, vmin, vmax)
    im = Image.fromarray(rgb)
    if max(im.size) > max_side:  # keep the JSON small; nearest keeps labels and pixels honest
        s = max_side / max(im.size)
        im = im.resize((max(1, round(im.width * s)), max(1, round(im.height * s))), Image.NEAREST)
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(s).lower()).strip("_")[:40] or "block"
