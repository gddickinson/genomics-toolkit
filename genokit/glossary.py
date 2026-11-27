"""Glossary shown on the Glossary page and used for tooltips on terms (keep entries one or two sentences).

Terms are grouped by topic in glossary_*.py modules; this module merges them into GLOSSARY.
"""
from importlib import import_module
from pathlib import Path

GLOSSARY: dict[str, str] = {}
for _p in sorted(Path(__file__).resolve().parent.glob("glossary_*.py")):
    GLOSSARY.update(import_module(f"{__package__}.{_p.stem}").TERMS)
