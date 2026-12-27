"""The acceptance report has the `stations` and `station load` columns.

``scripts/specialist_acceptance.py`` reads every shipped station file
under ``delfin/agent/pack/stations/`` through the product's own parser
(``stations.spec.load_station_file``) and prints, per preset, which files
name it and whether they load. The columns sit before ``load`` so a
healthy row still ends on ``| ok |``.

Driven through the script's own entry point (``--check --file``), as the
other acceptance tests are.

RED on origin/main: the columns do not exist in the report there, so the
header assertion fails.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "specialist_acceptance.py"
DOC = REPO / "docs" / "SPECIALIST_ACCEPTANCE.md"


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        cwd=str(REPO), capture_output=True, text=True, timeout=300,
        env=_child_env())


def _child_env() -> dict:
    import os
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO)
    return env


def test_the_report_header_names_both_station_columns():
    text = DOC.read_text(encoding="utf-8")
    header = next(ln for ln in text.splitlines()
                  if ln.startswith("| specialist |"))
    assert "stations" in header, header
    assert "station load" in header, header
    # The columns sit before `load`, so a healthy row still ends on it.
    assert header.rstrip().endswith("| load |"), header


def _specialist_rows(text: str) -> list[str]:
    """The specialist table's own rows: after the header whose first cell
    is ``specialist`` -- the explanation table above it has backticked
    cells too."""
    lines = text.splitlines()
    start = next(i for i, ln in enumerate(lines)
                 if ln.startswith("| specialist |"))
    out = []
    for ln in lines[start + 2:]:
        if not ln.startswith("|"):
            break
        out.append(ln)
    return out


def test_the_report_has_a_row_for_every_preset_with_the_new_cells():
    text = DOC.read_text(encoding="utf-8")
    rows = _specialist_rows(text)
    assert rows, "the report printed no specialist rows"
    for row in rows:
        cells = [c.strip() for c in row.strip("|").split("|")]
        assert len(cells) == 6, row
        assert cells[4] in ("-", "ok") or cells[4].startswith("**"), row


def test_check_passes_on_the_regenerated_report():
    proc = _run("--check")
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_check_fails_on_a_copy_with_one_station_cell_changed(tmp_path):
    original = DOC.read_text(encoding="utf-8")
    copy = tmp_path / "SPECIALIST_ACCEPTANCE.md"
    changed = original.replace("| - | - | ok |", "| - | ok | ok |", 1)
    assert changed != original, "no row with the expected station cells"
    copy.write_text(changed, encoding="utf-8")
    proc = _run("--check", "--file", str(copy))
    assert proc.returncode != 0, "a changed station cell passed --check"
    assert "stale" in (proc.stdout + proc.stderr), proc.stderr[-300:]


def _copy_tree(dest: pathlib.Path) -> pathlib.Path:
    """A copy of everything the report reads, and its own doc."""
    import shutil
    shutil.copytree(REPO / "delfin", dest / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    (dest / "scripts").mkdir(parents=True)
    for name in ("specialist_acceptance.py", "routing_matrix_w43s1.py"):
        shutil.copy2(REPO / "scripts" / name, dest / "scripts" / name)
    (dest / "docs").mkdir(parents=True)
    shutil.copy2(REPO / "docs" / "SPECIALIST_ACCEPTANCE.md",
                 dest / "docs" / "SPECIALIST_ACCEPTANCE.md")
    (dest / "tests" / "fixtures").mkdir(parents=True)
    shutil.copy2(REPO / "tests" / "fixtures" / "specialist_routing_w43s1.yaml",
                 dest / "tests" / "fixtures" / "specialist_routing_w43s1.yaml")
    return dest


def _run_in(tree: pathlib.Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(tree / "scripts" / "specialist_acceptance.py"),
         *args],
        cwd=str(tree), capture_output=True, text=True, timeout=600,
        env={**_child_env(), "PYTHONPATH": str(tree)})


def test_a_planted_station_file_fills_both_station_cells(tmp_path):
    """Not all '-': a station file naming a preset shows there and loads
    cleanly, while a broken one puts its error in the station load cell."""
    tree = _copy_tree(tmp_path / "tree")
    stations = tree / "delfin" / "agent" / "pack" / "stations"
    stations.mkdir(parents=True, exist_ok=True)
    (stations / "ok-graph.yaml").write_text(
        "id: ok-graph\nversion: 1\ndescription: probe\nstations:\n"
        "  - name: plan\n    preset: explore\n", encoding="utf-8")
    (stations / "bad-graph.yaml").write_text(
        "id: bad-graph\nversion: 1\ndescription: probe\nstations:\n"
        "  - name: plan\n    preset: ghost-preset\n", encoding="utf-8")
    proc = _run_in(tree, "--stdout")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    rows = {ln.split("|")[1].strip().strip("`"): ln
            for ln in proc.stdout.splitlines()
            if ln.startswith("| `") and "specialist" not in ln}
    explore = rows["explore"]
    cells = [c.strip() for c in explore.strip("|").split("|")]
    assert cells[3] == "ok-graph.yaml", explore
    # The valid file loads; the broken one names no preset (a broken file is
    # not evidence) and does NOT spoil the cell of the preset that is fine.
    assert cells[4] == "ok", explore
    # The broken file's error is reported under the table, named.
    assert any("does not load" in ln and "ghost-preset" in ln
               for ln in proc.stdout.splitlines()), proc.stdout[-800:]
