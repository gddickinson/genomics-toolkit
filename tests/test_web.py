"""Web interface: every exported endpoint answers, runs work through POST, the static build is complete, JS tests pass.

Run: python -m pytest -q tests/test_web.py
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from genokit import registry  # noqa: E402
from genokit.web.app import STATIC, STATIC_ENDPOINTS, app  # noqa: E402

client = TestClient(app)


def test_index_served():
    r = client.get("/")
    assert r.status_code == 200 and "static/main.js" in r.text


@pytest.mark.parametrize("path", STATIC_ENDPOINTS)
def test_endpoint(path):
    r = client.get("/api" + path)
    assert r.status_code == 200, r.text
    assert r.json() is not None


def test_run_with_params_and_errors():
    t = registry.all_tools()[0]
    r = client.post(f"/api/run/{t.id}", data={"params": json.dumps({p.name: p.default for p in t.params})})
    assert r.status_code == 200, r.text
    assert client.post(f"/api/run/{t.id}", data={"params": '{"nope": 1}'}).status_code == 400
    assert client.post("/api/run/no_such_tool", data={"params": "{}"}).status_code == 404


def test_static_build(tmp_path):
    sys.path.insert(0, str(ROOT / "scripts"))
    import build_static
    build_static.build(tmp_path / "site")
    assert (tmp_path / "site" / "index.html").read_text().count("APP_STATIC") == 1
    for path in STATIC_ENDPOINTS:
        assert (tmp_path / "site" / "api" / (path.strip("/") + ".json")).exists()


def test_static_assets_referenced_exist():
    html = (STATIC / "index.html").read_text()
    for name in ("style.css", "style_app.css", "main.js", "icon.svg"):
        assert f"static/{name}" in html and (STATIC / name).exists()


@pytest.mark.skipif(not shutil.which("node"), reason="node not installed")
def test_js():
    for t in sorted(STATIC.glob("*.test.mjs")):
        r = subprocess.run(["node", str(t)], capture_output=True, text=True, cwd=STATIC)
        assert r.returncode == 0, r.stdout + r.stderr
