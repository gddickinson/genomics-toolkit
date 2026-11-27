"""Small helpers shared by tool modules: separate demo truth from input, check bundles, report accuracy metrics."""
from __future__ import annotations

import math


def split_truth(data, key: str | None = None):
    """Demo inputs are dicts with a "truth" entry; uploads are the loaded object. Returns (payload, truth or None).
    With `key`, a dict payload's `key` entry is returned (e.g. "reads" from a demo dict)."""
    truth = None
    if isinstance(data, dict) and "truth" in data:
        truth = data["truth"]
        if key is not None and key in data:
            return data[key], truth
        data = {k: v for k, v in data.items() if k != "truth"}
    elif isinstance(data, dict) and key is not None and key in data:
        return data[key], None
    return data, truth


def need(bundle: dict, key: str, what: str):
    """Fetch bundle[key] or raise a ValueError that tells the user which file is missing."""
    v = bundle.get(key) if isinstance(bundle, dict) else None
    if v is None or (isinstance(v, list) and not v):
        raise ValueError(f"missing input: {what}")
    return v


def fmt(x, digits=3):
    return "n/a" if x is None or (isinstance(x, float) and not math.isfinite(x)) else f"{x:.{digits}g}"


def pr_metrics(res, c: dict, what: str = "variants"):
    """Add precision / recall / F1 tiles from a compare() dict entry {"tp","fp","fn","precision","recall","f1"}."""
    res.metric("Recall", c["recall"], help=f"Fraction of the true {what} that were found (TP / (TP + FN)).")
    res.metric("Precision", c["precision"], help=f"Fraction of reported {what} that are real (TP / (TP + FP)).")
    res.metric("F1", c["f1"], help="Harmonic mean of precision and recall: one number for overall accuracy.")
