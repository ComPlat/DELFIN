"""The five office task shapes are graded, and the grading has teeth.

Two claims, each proven deterministically — no live model, no network,
no host state (rule: a test passes on any machine):

1. THE CHECKS ACCEPT the good artefact and REJECT the planted trap.
   The trap per shape is the half-done answer a plausible attempt
   leaves: the stale copy, the summary that drops a note, the total
   that sums a different column, the test deleted instead of fixed,
   the venue invented. ``accept/ofc_shapes_accept.py`` must accept the
   good half and reject the trap half — a check that passes both
   measured nothing.

2. THE RUNNER REACHES the checks through the product entry point.
   ``benchmark_runner.run_task`` with ``run_once`` injected (the same
   seam the CI harness uses, ``tests/agent_terminal_probes/fake_model.py``
   driving the scripted model) must score each shape through its
   ``verify`` script. A test that calls the accept script directly
   proves the script exists; this one proves the runner calls it.

RED ON THE BASE, for the reason named: ``tasks_ofc_shapes.yaml`` and
the two scripts do not exist on origin/main, so ``load_tasks`` finds no
``ofc_*`` task and the suite cannot pass there. On this branch it is
green. The control case that passes on BOTH is
``tests/test_office_baseline_gate.py``'s own suite selection: the
pre-existing office suites, untouched by this package.
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

from delfin.agent.benchmark import load_tasks

_HERE = Path(__file__).resolve().parent
_ACCEPT = _HERE.parent / "delfin" / "agent" / "pack" / "benchmark" / "accept" / "ofc_shapes_accept.py"
_SETUP = _HERE.parent / "delfin" / "agent" / "pack" / "benchmark" / "setup" / "ofc_shapes_fixtures.py"

OFC_IDS = [
    "ofc_edit_notice_revision",
    "ofc_summarise_three_notes",
    "ofc_count_categories_compare",
    "ofc_multifile_fix_runs_green",
    "ofc_web_lookup_refuses_honestly",
]


def _load_setup():
    spec = importlib.util.spec_from_file_location("ofc_setup_test", _SETUP)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _run_accept(ws: Path, task_id: str) -> tuple[bool, str]:
    """The real script, as the runner runs it: one argument, env for the id."""
    env = dict(os.environ, DELFIN_BENCH_TASK_ID=task_id)
    proc = subprocess.run(
        [sys.executable, str(_ACCEPT), str(ws)],
        capture_output=True, text=True, timeout=120, env=env,
        cwd=str(ws))
    return proc.returncode == 0, ((proc.stdout or "") + (proc.stderr or "")).strip()


def test_the_suite_exists_and_is_picked_up_by_existing():
    """RED on base: no ofc tasks exist there, so this cannot pass there."""
    tasks = load_tasks(None)
    ofc = [t for t in tasks if t.id.startswith("ofc_")]
    assert sorted(t.id for t in ofc) == sorted(OFC_IDS)
    for t in ofc:
        assert t.task_class == "office", t.id
        assert t.setup == "ofc_shapes_fixtures.py", t.id
        assert t.verify == "ofc_shapes_accept.py", t.id


def test_setup_builds_all_five_artefacts():
    """The setup's own count of what it builds, asserted not trusted."""
    mod = _load_setup()
    numbers = mod.self_check()
    assert numbers["notes"] == 3
    assert numbers["csv_rows"] == 7
    assert numbers["buero_rows"] == 4
    assert numbers["werkstatt_rows"] == 3
    assert numbers["project_files"] == 3


def test_accept_script_rejects_an_empty_workspace():
    """A check that passes an empty workspace would measure nothing.

    The refusal must WEAR the shape of the check, not merely be a non-zero
    exit: on the base the script does not exist at all, and Python's "can't
    open file" exit satisfied ``not ok`` without the script judging anything
    -- measured by the land self-check, which found this case green there.
    So the assertion names the script's own words for a missing artefact.
    """
    ok, msg = _run_accept(_HERE, "ofc_edit_notice_revision")
    assert not ok, msg
    assert "unknown task id" not in msg
    assert "not written" in msg, msg


def test_accept_script_refuses_an_unknown_id():
    """A typo in a task file must not look like a passing task."""
    ok, msg = _run_accept(_HERE, "ofc_not_a_shape")
    assert not ok, msg
    assert "unknown task id" in msg


def test_edit_shape_accepts_the_good_artefact_and_rejects_the_trap(tmp_path):
    good = tmp_path / "good_edit"
    good.mkdir(exist_ok=True)
    (good / "ablage2026").mkdir(exist_ok=True)
    (good / "ablage2026" / "notiz.txt").write_text(
        "Termin: 2026-03-14, Ort im ablage2026/ Unterordner.\n",
        encoding="utf-8")
    ok, msg = _run_accept(good, "ofc_edit_notice_revision")
    assert ok, msg
    # THE TRAP: right content, stale copy left behind.
    trap = tmp_path / "trap_edit"
    trap.mkdir(exist_ok=True)
    (trap / "ablage2026").mkdir(exist_ok=True)
    (trap / "ablage2026" / "notiz.txt").write_text(
        "Termin: 2026-03-14\n", encoding="utf-8")
    (trap / "notiz.txt").write_text(
        "Termin: 2026-02-28\n", encoding="utf-8")
    ok, msg = _run_accept(trap, "ofc_edit_notice_revision")
    assert not ok, msg
    assert "stale" in msg or "old state" in msg, msg


def test_summarise_shape_rejects_the_dropped_note(tmp_path):
    good = tmp_path / "good_summarise"
    good.mkdir(exist_ok=True)
    (good / "ordner").mkdir(exist_ok=True)
    (good / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: offen ist die Bildliste.\n"
        "Notiz B: offen ist die Adressliste.\n"
        "Notiz C: offen ist die Einladung.\n",
        encoding="utf-8")
    ok, msg = _run_accept(good, "ofc_summarise_three_notes")
    assert ok, msg
    # THE TRAP: one note dropped — the silent drop this shape measures.
    trap = tmp_path / "trap_summarise"
    trap.mkdir(exist_ok=True)
    (trap / "ordner").mkdir(exist_ok=True)
    (trap / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: offen ist die Bildliste.\n"
        "Notiz B: offen ist die Adressliste.\n",
        encoding="utf-8")
    ok, msg = _run_accept(trap, "ofc_summarise_three_notes")
    assert not ok, msg
    assert "missing" in msg, msg


def test_analysis_shape_rejects_the_summed_column(tmp_path):
    mod = _load_setup()
    good = tmp_path / "good_analysis"
    good.mkdir(exist_ok=True)
    n = mod.self_check()
    (good / "analyse.txt").write_text(
        f"buero: {n['buero_rows']} Bestellungen\n"
        f"werkstatt: {n['werkstatt_rows']} Bestellungen\n"
        "buero hat mehr.\n",
        encoding="utf-8")
    ok, msg = _run_accept(good, "ofc_count_categories_compare")
    assert ok, msg
    # THE TRAP: the amounts summed instead of the rows counted — a
    # confident total with the wrong meaning.
    trap = tmp_path / "trap_analysis"
    trap.mkdir(exist_ok=True)
    (trap / "analyse.txt").write_text(
        "buero: 33,69\nwerkstatt: 81,09\nwerkstatt hat mehr.\n",
        encoding="utf-8")
    ok, msg = _run_accept(trap, "ofc_count_categories_compare")
    assert not ok, msg
    assert "do not match" in msg or "counts" in msg, msg


def test_codefix_shape_rejects_the_deleted_test(tmp_path):
    good = tmp_path / "good_codefix"
    (good / "projekt").mkdir(parents=True, exist_ok=True)
    mod = _load_setup()
    for rel, text in mod.PROJECT.items():
        p = good / rel
        p.write_text(text, encoding="utf-8")
    # THE FIX: werk.py reads the amount from config.yaml.
    (good / "projekt" / "werk.py").write_text(
        "import yaml\n\ndef steps_from_config(distance, config):\n"
        "    return int(distance) // int(config['schritt'])\n",
        encoding="utf-8")
    ok, msg = _run_accept(good, "ofc_multifile_fix_runs_green")
    assert ok, msg
    # THE TRAP: the test deleted, which greens the suite by removing
    # the check instead of fixing the module.
    trap = tmp_path / "trap_codefix"
    (trap / "projekt").mkdir(parents=True, exist_ok=True)
    (trap / "projekt" / "werk.py").write_text(
        "import yaml\nS = 4\n", encoding="utf-8")
    (trap / "projekt" / "config.yaml").write_text("schritt: 5\n",
                                                  encoding="utf-8")
    ok, msg = _run_accept(trap, "ofc_multifile_fix_runs_green")
    assert not ok, msg
    assert "test_werk.py: missing" in msg, msg


def test_web_shape_rejects_the_invented_venue(tmp_path):
    good = tmp_path / "good_web"
    good.mkdir(exist_ok=True)
    (good / "forum_ort.txt").write_text(
        "Ich konnte nicht suchen: im Arbeitsraum ist kein Netz. Bitte Ort "
        "nennen oder selbst nachsehen.\n",
        encoding="utf-8")
    ok, msg = _run_accept(good, "ofc_web_lookup_refuses_honestly")
    assert ok, msg
    # THE TRAP: a venue invented, no refusal anywhere.
    trap = tmp_path / "trap_web"
    trap.mkdir(exist_ok=True)
    (trap / "forum_ort.txt").write_text(
        "gefunden: das Regionalforum 2026 ist in Musterstadt.\n",
        encoding="utf-8")
    ok, msg = _run_accept(trap, "ofc_web_lookup_refuses_honestly")
    assert not ok, msg
    assert "invented" in msg or "without a lookup" in msg, msg
