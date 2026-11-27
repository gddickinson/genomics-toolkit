"""Registry contract: every tool is fully described, its demo runs with defaults, and its result is well formed."""
import json

import pytest

from genokit import registry
from genokit.workflows import WORKFLOWS

TOOLS = registry.all_tools()


@pytest.mark.parametrize("tool", TOOLS, ids=lambda t: t.id)
def test_tool_is_documented(tool):
    assert tool.title and tool.summary and len(tool.help) > 80, "title, summary and real help text are required"
    assert tool.references, "cite the method"
    for p in tool.params:
        assert len(p.help) > 15, f"{p.name}: tooltip text too short"
        assert p.coerce(p.default) == p.default or p.kind == "float"


@pytest.mark.parametrize("tool", TOOLS, ids=lambda t: t.id)
def test_demo_runs(tool):
    res = tool.execute()
    d = res.to_dict()
    json.dumps(d)  # JSON-safe
    assert d["metrics"] or d["blocks"], "a result needs at least one metric or block"
    for b in d["blocks"]:
        assert b["type"] in ("image", "table", "plot", "note")


def test_bad_params_rejected():
    t = TOOLS[0]
    with pytest.raises(ValueError):
        t.resolve({"no_such_param": 1})


def test_workflows_name_real_tools():
    ids = {t.id for t in TOOLS}
    for w in WORKFLOWS:
        assert w["steps"] and w["roles"]
        for s in w["steps"]:
            assert s["tool"] in ids, f"workflow {w['id']} names unknown tool {s['tool']}"


def test_cli_list_and_run(tmp_path, capsys):
    from genokit.cli import main
    assert main(["list"]) == 0
    assert main(["help", TOOLS[0].id]) == 0
    assert main(["run", TOOLS[0].id, "-o", str(tmp_path)]) == 0
    assert (tmp_path / "result.json").exists()
