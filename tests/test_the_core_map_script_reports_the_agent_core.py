#!/usr/bin/env python3
"""The core mapper measures the agent core through its real CLI entry point.

Part of the core-decomposition mapping (PACKAGE c1): before anything is
extracted out of the giant agent-core modules, the measurement script must
be shown to work when invoked the way a person invokes it - as a
subprocess ``python scripts/dev/map_agent_core.py ...``. On a tree without
the script these tests are red because the entry point does not exist.

The fixture control (tmp repo with a synthetic module) proves the report
content is actually parsed, not echoed: remove a mutable literal from the
fixture and its row disappears; shorten the long function below the
threshold and it leaves ``big_functions``.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "dev" / "map_agent_core.py"


def _run(args, cwd=REPO):
    return subprocess.run([sys.executable, str(SCRIPT), *args],
                          cwd=str(cwd), capture_output=True, text=True,
                          timeout=1200)


def test_the_script_exists_and_its_cli_help_runs():
    """Red on a tree without the script: the entry point is absent."""
    res = _run(["--help"])
    assert res.returncode == 0, res.stderr
    assert "--big-threshold" in res.stdout


def _fixture_repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    pkg = repo / "pkg"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    body = "\n".join("    x = %d" % i for i in range(340))
    (pkg / "mod.py").write_text(
        "import os\n"
        "_CACHE = {}\n"
        "_DERIVED = {k: k for k in range(3)}\n"
        "_CONST = 42\n"
        "\n"
        "class Thing:\n"
        "    def method(self):\n"
        "        return 1\n"
        "\n"
        "def short():\n"
        "    return os\n"
        "\n"
        "def long_fn():\n"
        + body + "\n"
    )
    return repo


def test_the_script_reports_symbols_mutables_and_big_functions(tmp_path):
    repo = _fixture_repo(tmp_path)
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--repo", str(repo),
         "--files", "pkg/mod.py", "--no-git", "--scan-dirs",
         "--json", "-"],
        capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr
    rep = json.loads(res.stdout)
    assert rep["schema"] == "delfin-core-map/1"
    (rec,) = rep["files"]
    names = {s["name"] for s in rec["symbols"]}
    assert {"_CACHE", "_DERIVED", "_CONST", "Thing", "short",
            "long_fn"} <= names
    mut = {m["name"] for m in rec["mutable_state"]}
    # the dict literal and the dict comprehension count; the int does not
    assert {"_CACHE", "_DERIVED"} <= mut and "_CONST" not in mut
    big = {b["name"]: b["lines"] for b in rec["big_functions"]}
    assert "long_fn" in big and big["long_fn"] > 300
    assert "short" not in big
    assert rec["n_lines"] > 340


def test_markdown_carries_one_row_per_json_symbol(tmp_path):
    """The 'no truncation' promise: every symbol row is printed."""
    repo = _fixture_repo(tmp_path)
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--repo", str(repo),
         "--files", "pkg/mod.py", "--no-git", "--scan-dirs",
         "--json", "-", "--markdown", "-"],
        capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr
    js, md = res.stdout.split("# Agent core map", 1)
    rep = json.loads(js)
    (rec,) = rep["files"]
    for s in rec["symbols"]:
        assert "| %s |" % s["name"] in md, s["name"]


def test_the_agent_core_files_measure_through_the_script():
    """The five named files map on this tree (no git, no scan: fast)."""
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--repo", str(REPO),
         "--no-git", "--scan-dirs", "--json", "-"],
        capture_output=True, text=True, timeout=1200)
    assert res.returncode == 0, res.stderr
    rep = json.loads(res.stdout)
    paths = [f["path"] for f in rep["files"]]
    assert paths == [
        "delfin/agent/api_client.py", "delfin/agent/engine.py",
        "delfin/agent/cli.py", "delfin/agent/repl.py",
        "delfin/agent/subagents.py"]
    api = rep["files"][0]
    assert api["n_lines"] > 10_000
    assert api["n_symbols"] > 100
    assert any(b["lines"] > 300 for b in api["big_functions"])
