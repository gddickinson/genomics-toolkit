"""Tool registry: every analysis tool declares its parameters, help text, demo data and references here.

The CLI, the web app, the static demo site and the tests are all driven by this registry, so a tool is added in one
place (a module in `tools/` that calls `register(Tool(...))`) and appears everywhere with its tooltips and help.

A tool's `run(data, **params)` takes the loaded input (whatever `input_kind` describes) and returns a `Result`
(results.py). `demo()` returns synthetic input with known ground truth, so every tool can be shown and tested without
anyone's data.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from collections.abc import Callable
from typing import Any

LEVELS = {
    "routine": "Routine: established, widely used method every lab needs.",
    "advanced": "Advanced: newer or research-grade method (cutting edge in the field).",
}


@dataclass
class Param:
    """One user-settable parameter. `help` becomes the tooltip; `kind` picks the form control."""
    name: str
    label: str
    kind: str  # float | int | choice | bool | str
    default: Any
    help: str
    min: float | None = None
    max: float | None = None
    step: float | None = None
    choices: list | None = None
    unit: str = ""

    def coerce(self, value: Any) -> Any:
        """Convert a value from the CLI / JSON to this parameter's type and check its range."""
        if value is None:
            return self.default
        if self.kind == "bool":
            v = value if isinstance(value, bool) else str(value).lower() in ("1", "true", "yes", "on")
        elif self.kind == "int":
            v = int(float(value))
        elif self.kind == "float":
            v = float(value)
        elif self.kind == "choice":
            v = str(value)
            if self.choices and v not in [str(c) for c in self.choices]:
                raise ValueError(f"{self.name}: {v!r} is not one of {self.choices}")
        else:
            v = str(value)
        if self.kind in ("int", "float"):
            if self.min is not None and v < self.min:
                raise ValueError(f"{self.name}: {v} is below the minimum {self.min}")
            if self.max is not None and v > self.max:
                raise ValueError(f"{self.name}: {v} is above the maximum {self.max}")
        return v


@dataclass
class Tool:
    id: str
    title: str
    area: str  # sub-field shown as a group, e.g. "Colocalisation"
    level: str  # key of LEVELS
    summary: str  # one sentence (card text)
    help: str  # markdown: what it does, when to use it, how it works, pitfalls
    input_kind: str  # e.g. image | stack | volume | table | text | none (documented in io.py)
    run: Callable[..., Any]
    demo: Callable[[], Any]
    params: list[Param] = field(default_factory=list)
    references: list[str] = field(default_factory=list)
    input_help: str = ""  # what file the user can upload, shown next to the upload control
    tags: list[str] = field(default_factory=list)

    def resolve(self, given: dict | None = None) -> dict:
        """Defaults overridden by `given` (unknown names are an error), each coerced and range-checked."""
        given = dict(given or {})
        names = {p.name for p in self.params}
        extra = set(given) - names
        if extra:
            raise ValueError(f"unknown parameter(s) for {self.id}: {sorted(extra)}")
        return {p.name: p.coerce(given.get(p.name)) for p in self.params}

    def execute(self, data: Any = None, params: dict | None = None):
        """Run on `data` (or the demo input when None) with resolved parameters; returns a Result."""
        args = self.resolve(params)
        res = self.run(self.demo() if data is None else data, **args)
        res.meta.update({"tool": self.id, "params": args, "input": "demo" if data is None else "uploaded"})
        return res

    def describe(self) -> dict:
        d = asdict(self)
        for k in ("run", "demo"):
            d.pop(k)
        d["level_help"] = LEVELS[self.level]
        return d


TOOLS: dict[str, Tool] = {}


def register(tool: Tool) -> Tool:
    if tool.id in TOOLS:
        raise ValueError(f"duplicate tool id {tool.id}")
    if tool.level not in LEVELS:
        raise ValueError(f"{tool.id}: level must be one of {list(LEVELS)}")
    TOOLS[tool.id] = tool
    return tool


def get(tool_id: str) -> Tool:
    _load()
    if tool_id not in TOOLS:
        raise KeyError(f"unknown tool {tool_id!r}; see `list`")
    return TOOLS[tool_id]


def all_tools() -> list[Tool]:
    _load()
    return list(TOOLS.values())


def areas() -> list[str]:
    seen = []
    for t in all_tools():
        if t.area not in seen:
            seen.append(t.area)
    return seen


def _load():
    from . import tools  # noqa: F401  (importing the package registers every tool module)
