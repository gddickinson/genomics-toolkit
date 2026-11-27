# Claude collaboration notes for `genomics-toolkit`

Built with substantial assistance from **Claude (Anthropic)** via **Claude Code**, as one of a set of analysis toolkits
that share the same structure (tool registry -> CLI, web app, static demo site, tests).

@INTERFACE.md

- Read `INTERFACE.md` first; keep every file under 500 lines; update `INTERFACE.md`, `SESSION_LOG.md` and `ROADMAP.md`
  when structure or plans change.
- Add a tool = one function that does the work + `register(Tool(...))` in a module under `genokit/tools/` (import it in
  `tools/__init__.py`). Every parameter needs tooltip text, every tool help text, a demo on synthetic data with known
  ground truth and at least one reference. `tests/test_registry.py` enforces this.
- Honesty: report what a method measures on the demo data (recall, error vs truth) as computed; never claim validation
  that was not run. Synthetic data only in the repo (no third-party images or personal data).
- Tests: `python -m pytest -q`; lint: `python -m ruff check .`; smoke: `python scripts/screenshots.py --static`.
- Web: `python run_web.py` (port 8274); static demo: `python scripts/build_static.py --out site`.
