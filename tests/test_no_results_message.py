"""Tests for the Results page's explanation of a design run with no final CSV.

A run that "succeeded" without producing output used to show only
"No CSV results for this run yet.", which users reported as a bug.
"""

import json
import sys
from pathlib import Path

# gui/ lives at the repo root (not under src/), so make it importable.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gui.app import _build_command, _no_results_message  # noqa: E402
from primercast.utils.diagnostics import SUFFIX  # noqa: E402


def _write_status(run_dir: Path, status: str):
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "run_config.json").write_text(json.dumps({"status": status}))


def test_missing_run_dir(tmp_path):
    assert _no_results_message(None)[0] == "info"
    assert _no_results_message(tmp_path / "nope")[0] == "info"


def test_running(tmp_path):
    _write_status(tmp_path, "running")
    kind, msg = _no_results_message(tmp_path)
    assert kind == "info" and "in progress" in msg


def test_failed_run_shows_status(tmp_path):
    _write_status(tmp_path, "failed (exit code 1)")
    kind, msg = _no_results_message(tmp_path)
    assert kind == "error" and "failed (exit code 1)" in msg


def test_time_limit_counts_as_failure(tmp_path):
    _write_status(tmp_path, "stopped at the 60-minute time limit")
    kind, msg = _no_results_message(tmp_path)
    assert kind == "error" and "time limit" in msg


def test_succeeded_with_empty_filter_step(tmp_path):
    _write_status(tmp_path, "succeeded")
    (tmp_path / f"flu_filt{SUFFIX}").write_text(json.dumps({
        "stage": "filter", "stage_label": "Primer filtering", "target": "flu",
        "empty": True, "fatal": True,
        "steps": [{"filter": "input", "remaining": 10},
                  {"filter": "Tm range", "remaining": 0}],
    }))
    kind, msg = _no_results_message(tmp_path)
    assert kind == "warning" and "Tm range" in msg


def test_succeeded_without_output_or_diagnosis(tmp_path):
    _write_status(tmp_path, "succeeded")
    kind, msg = _no_results_message(tmp_path)
    assert kind == "warning" and "no primer pairs" in msg


def test_unreadable_config(tmp_path):
    (tmp_path / "run_config.json").write_text("{not json")
    assert _no_results_message(tmp_path)[0] == "info"


def test_build_command_never_dry_runs(monkeypatch):
    """The dry-run option was removed from the web app; stale state is ignored."""
    import gui.app as gui_app

    class _St:
        session_state = {"dry_run": True, "mode": "Singleplex"}

    monkeypatch.setattr(gui_app, "st", _St)
    assert "--dry-run" not in _build_command()
