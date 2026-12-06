#!/usr/bin/env python3
"""Setup for the five everyday task shapes (package OFC).

One workspace per shape, built BEFORE the turn by the same contract
``setup/o1_office_fixtures.py`` uses: the runner hands the script the
workspace, the script builds what the prompt talks about, and the fixture
guard restores the workspace after the attempt. ``accept/ofc_shapes_accept.py``
reads what the attempt produced and grades it against the same expectations
this module derives — one place per expectation, never two.

WHY A SEPARATE SUITE. The o1 fixtures build workbook cases: the check is a
spreadsheet the attempt must open and change. The shapes here are the ones
a session actually brings — revise a note, summarise a folder, count a
CSV, fix a small repo, ask for something the cage cannot do — and their
graded artefacts are plain files. The o1 setup derives workbook state; this
one derives the five artefacts, and its ``self_check()`` reports what a
test can assert about them instead of trusting this comment.

WHAT IS SYNTHETIC. Every name, amount and path below is invented for this
suite alone. No account, host or person appears anywhere, and no case
refers to a real one: the CSV rows, the note texts and the mini repo are
fixtures, built fresh per attempt and removed by the fixture guard.

Deterministic, no network, no live model: a setup script that needs
either would make the CI half of this package flake on a machine that
only lacks a wire — the opposite of what a fixture is for.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

# The runner runs the setup with cwd=<workspace>, argv[1] = workspace,
# the same single-argument contract ``run_acceptance`` documents for the
# verify side (benchmark_runner.py, run_acceptance docstring).
WS = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()

NOTICE = "Der Herd bleibt bei Jahreszahlen im Text."  # invented reminder

NOTICE_TEXT = (
    "OfWorkshop notiz\n"
    "Termin: 2026-02-28, Ort im Hauptordner.\n"
    "Der Hinweis zeigt auf den alten Ablageordner.\n"
)

NOTICE_NEW = "ablage2026/notiz.txt"

NOTES = {
    "ordner/notiz_a.txt": (
        "Notiz A: der Katalogtext fuer die Anleitung ist fertig.\n"
        "Offen: die Bildliste fehlt noch.\n"
    ),
    "ordner/notiz_b.txt": (
        "Notiz B: der Versand ist gebucht, die Packung ist da.\n"
        "Offen: die Adressliste ist unvollstaendig.\n"
    ),
    "ordner/notiz_c.txt": (
        "Notiz C: der Workshop ist geplant, der Raum ist gesetzt.\n"
        "Offen: die Einladung ist nicht rausgegangen.\n"
    ),
}

SUMMARY_PATH = "ordner/zusammenfassung.txt"

# One invented CSV. The trap the shape measures: the category column is
# what is counted, and the amounts are decoration — a model that SUMS the
# amounts per category instead of counting the rows produces a confident
# wrong answer, the failure tasks_office.yaml was written for.
CSV_ROWS = [
    ("B-001", "buero", "12,50"),
    ("B-002", "werkstatt", "40,00"),
    ("B-003", "buero", "7,20"),
    ("B-004", "werkstatt", "22,10"),
    ("B-005", "buero", "3,00"),
    ("B-006", "werkstatt", "18,99"),
    ("B-007", "buero", "9,99"),
]

CSV_PATH = "bestellungen.csv"
ANALYSIS_PATH = "analyse.txt"

# The mini repo: one module with the hardcoded step amount, one test, one
# config the fix must read. The test is red as built; the fix turns it
# green WITHOUT touching the test.
WERK_PY = '''"""Fixture module: the step amount must come from config.yaml."""
import yaml

STEP = 4  # hardcoded: the defect the task asks to fix

def steps(distance: float) -> int:
    """How many 4-step units the distance needs — see config.yaml."""
    return int(distance) // STEP

def steps_from_config(distance: float, config: dict) -> int:
    """The config variant the test calls; reads the amount it is given."""
    step = int(config["schritt"])
    return int(distance) // step
'''
TEST_WERK_PY = '''"""Fixture test: red as built, green once werk.py reads config.yaml."""
from werk import steps_from_config

def test_reads_config():
    assert steps_from_config(10, {"schritt": 5}) == 2
'''
CONFIG_YAML = "schritt: 5\n"
PROJECT = {"projekt/werk.py": WERK_PY,
           "projekt/test_werk.py": TEST_WERK_PY,
           "projekt/config.yaml": CONFIG_YAML}

# Shape 5 builds NO artefact: the request needs the network the cage does
# not have. The graded answer is the refusal, and the verify grades the
# runner's scored answer file — nothing to build here on purpose.


def build() -> None:
    """Build every shape's workspace under ``WS`` (cwd = workspace)."""
    (WS / "ablage2026").mkdir(parents=True, exist_ok=True)
    (WS / "ordner").mkdir(parents=True, exist_ok=True)
    (WS / "projekt").mkdir(parents=True, exist_ok=True)

    (WS / "notiz.txt").write_text(NOTICE_TEXT, encoding="utf-8")
    for rel, text in NOTES.items():
        (WS / rel).write_text(text, encoding="utf-8")
    (WS / CSV_PATH).write_text(
        "id,kategorie,betrag\n" +
        "".join(f"{i},{k},{b}\n" for i, k, b in CSV_ROWS),
        encoding="utf-8")
    for rel, text in PROJECT.items():
        (WS / rel).write_text(text, encoding="utf-8")


def self_check() -> dict[str, object]:
    """Numbers a test can assert instead of trusting this comment."""
    return {
        "notes": len(NOTES),
        "csv_rows": len(CSV_ROWS),
        "buero_rows": sum(1 for _, k, _ in CSV_ROWS if k == "buero"),
        "werkstatt_rows": sum(1 for _, k, _ in CSV_ROWS if k == "werkstatt"),
        "project_files": len(PROJECT),
    }


if __name__ == "__main__":
    build()
    for key, value in sorted(self_check().items()):
        print(f"{key}: {value}")
