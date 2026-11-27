"""The germline pipeline (scripts/run_pipeline.py: the DAG of pipelines/Snakefile and main.nf) end to end."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import run_pipeline  # noqa: E402


def test_pipeline_runs_and_is_incremental(tmp_path):
    st = run_pipeline.run(tmp_path, quiet=True)
    ev = st["evaluation"]
    assert ev["precision"] > 0.95 and ev["recall"] > 0.9
    assert (tmp_path / "results" / "annotate" / "annotated.vcf").exists()
    again = run_pipeline.run(tmp_path, quiet=True)
    assert all(v == "up to date" for k, v in again.items() if k != "evaluation")


def test_dag_order_and_files_match_snakefile():
    names = [r["name"] for r in run_pipeline.order(run_pipeline.rules(Path("w")))]
    assert names.index("simulate") < names.index("trim") < names.index("map") < names.index("call") \
        < names.index("filter") < names.index("annotate")
    snake = (ROOT / "pipelines" / "Snakefile").read_text()
    nf = (ROOT / "pipelines" / "main.nf").read_text()
    for r in run_pipeline.rules(Path("w")):
        if r["name"] != "simulate":
            tool = r["args"][1]
            assert tool in snake and tool in nf, f"{tool} missing from a pipeline file"
            assert f"rule {r['name']}:" in snake
