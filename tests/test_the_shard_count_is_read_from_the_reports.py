"""The shard count is read from the reports, and refused when they disagree.

Input: `.github/ci/ci_shards.py` loaded the way the suite loads it elsewhere
(by file path, so the module CI runs on the runner is the module under test),
driven through its command line.

Output: ``ci_shards.py shards ROOT`` prints the one split count the shard
reports declare, and exits 1 when the reports hold no single count.

Why this exists: the nightly coverage summary printed

    ### Coverage (${#data[@]} of 4 shards, statements and branches)

while the matrix ran six -- a typed number that had been right once. A job
that has the reports in hand must ask them rather than repeat a literal, and
``_declared_shards`` is the reader ``durations`` already relies on for exactly
this. The command is a thin front for it, not a second rule: what is tested
here is that the reports decide, and that a partial or inconsistent download
is refused instead of rounded to "some number".

RED on the base: the subcommand does not exist there, so every case exits 2
with argparse's "invalid choice".
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"
SCRIPT = CI_DIR / "ci_shards.py"


def _load():
    spec = importlib.util.spec_from_file_location(
        "ci_shards_for_count", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cs = _load()


def _reports(root: Path, counts, declared=None) -> Path:
    """One report directory per entry of *counts*; *declared* overrides all."""
    for k, n in enumerate(counts, 1):
        d = root / f"tests-shard-{k}"
        d.mkdir(parents=True)
        (d / "meta.json").write_text(
            json.dumps({"shard": k, "shards": n if declared is None else declared}))
    return root


def _run(*args) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args],
                          capture_output=True, text=True, timeout=120)


def test_the_reports_declare_the_split(tmp_path):
    root = _reports(tmp_path / "r", [6] * 6)
    done = _run("shards", str(root))
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "6", done.stdout


def test_another_split_is_reported_as_that_split(tmp_path):
    """The command echoes the reports; it does not assume the count it knows."""
    root = _reports(tmp_path / "r", [3] * 3)
    done = _run("shards", str(root))
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "3", done.stdout


def test_reports_that_disagree_are_refused(tmp_path):
    """A partial download must not be rounded to a number."""
    root = tmp_path / "r"
    _reports(root, [6, 6])
    (root / "tests-shard-3").mkdir()
    (root / "tests-shard-3" / "meta.json").write_text(
        json.dumps({"shard": 3, "shards": 4}))
    done = _run("shards", str(root))
    assert done.returncode == 1, (done.returncode, done.stdout)
    assert done.stdout.strip() == "", done.stdout
    assert "no single shard count" in done.stderr, done.stderr
    assert "6" not in done.stdout


def test_no_reports_at_all_is_refused_not_zero(tmp_path):
    """The failure this replaces: an empty answer that reads as a count."""
    empty = tmp_path / "empty"
    empty.mkdir()
    done = _run("shards", str(empty))
    assert done.returncode == 1, (done.returncode, done.stdout)
    assert done.stdout.strip() == "", done.stdout
    assert "no single shard count" in done.stderr, done.stderr


def test_a_missing_directory_is_refused(tmp_path):
    done = _run("shards", str(tmp_path / "does-not-exist"))
    assert done.returncode == 1, (done.returncode, done.stdout)
    assert done.stdout.strip() == "", done.stdout


def test_a_report_without_a_readable_meta_is_refused(tmp_path):
    root = _reports(tmp_path / "r", [6, 6])
    (root / "tests-shard-2" / "meta.json").unlink()
    done = _run("shards", str(root))
    assert done.returncode == 1, (done.returncode, done.stdout)
    assert "without a readable shard count" in done.stderr, done.stderr


def test_the_command_reuses_the_reader_verify_uses():
    """Not a second rule for "how many shards was that"."""
    source = SCRIPT.read_text(encoding="utf-8")
    body = source.split('if a.cmd == "shards":', 1)[1].split("if a.cmd ==", 1)[0]
    assert "_declared_shards(" in body, body
    # And the reader it delegates to is the one the other commands use.
    assert source.count("def _declared_shards(") == 1
    assert cs._declared_shards  # the module under test exposes it
