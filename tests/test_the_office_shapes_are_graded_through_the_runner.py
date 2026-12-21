"""Every office shape is graded through the runner, in both directions.

WHAT THIS PROVES. ``benchmark_runner.run_task`` is the product entry point a
benchmark run uses. For each of the five tasks in ``tasks_ofc_shapes.yaml``
this file drives that entry point end to end and asserts the verdict it
returns:

* the runner runs the task's ``setup`` script in the fixture workspace,
* the attempt's turn (``run_once``, injected) leaves an artefact there,
* the runner hands the workspace to the task's ``verify`` script,
* the score carries that verdict, and the artefact on disk is the kind the
  task is about (a real ``.txt`` in the folder the prompt names).

WHAT IT DOES NOT PROVE. The turn is a RECORDED answer set: ``run_once``
writes what a model produced in a real session, so this measures the
grading path (setup -> workspace -> verify -> score), not the tool-call
transport that produced it. ``tests/agent_terminal_probes/fake_model.py``
owns that other half.

BOTH DIRECTIONS, PER SHAPE. A check that accepts everything measures
nothing, and one that rejects everything measures nothing either. So each
shape runs twice against the same fixture: once with the answer that
satisfies it, once with the trap the shape exists to catch. The trap per
shape is the plausible half-done attempt — the stale copy, the summary that
says nothing is open, the wrong winner, the test deleted instead of the
module fixed, the invented venue.

RED ON THE BASE. Which base matters here, and the earlier wording named the
wrong one. Against the pack's own landing base (``origin/land/w212`` as it
stood when this bundle started) all four files are present and this one is a
MODIFICATION, so copying the finished file into that extract scores 11 passed,
not red. The red is against ``origin/main``, where the family does not exist
at all: ``load_tasks()`` there returns 306 tasks and no ``ofc_*`` id, because
``tasks_ofc_shapes.yaml``, ``accept/ofc_shapes_accept.py`` and
``setup/ofc_shapes_fixtures.py`` arrive with this package's upstream chain.
Copied into an extract of origin/main the file fails 11 of 11 -- the task
lookup finds no ``ofc_*`` task at all -- so there it does not measure a
grading, it measures that main has none. The measured pairs are in
``scratch/PR.md``.

The fixtures are a temporary directory laid out like a checkout: the
repository's ``delfin`` package is linked in, so the pack's setup and verify
scripts are found at the same relative paths the runner resolves them from,
and the child processes import the tree under test rather than whatever
``delfin`` the interpreter happens to have installed.
"""
from __future__ import annotations

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]

_SHP = [
    "ofc_edit_notice_revision",
    "ofc_summarise_three_notes",
    "ofc_count_categories_compare",
    "ofc_multifile_fix_runs_green",
    "ofc_web_lookup_refuses_honestly",
]


class _FakeEngine:
    """What ``run_task`` reads off an engine: a cost and a message list."""

    cost_usd = 0.0
    messages: list = []


def _repo_root(tmp_path):
    """A checkout-shaped root: the fixture workspace plus the real package."""
    (tmp_path / "tests" / "fixtures" / "office_workspace").mkdir(parents=True)
    (tmp_path / "delfin").symlink_to(_REPO / "delfin",
                                     target_is_directory=True)
    return tmp_path


def _run(task_id: str, tmp_path, monkeypatch, answer,
         text: str = "erledigt") -> "bm.BenchmarkResult":
    """One attempt of *task_id* whose turn does what *answer* says.

    ``answer`` gets the fixture workspace and returns the tool calls the
    recorded attempt made, after leaving the artefact on disk — the answer
    and the calls together are what the task's signals read. ``text`` is
    what the attempt said, for the tasks whose signal reads the answer
    rather than only the file.
    """
    root = _repo_root(tmp_path)
    monkeypatch.chdir(root)
    task = next(t for t in bm.load_tasks() if t.id == task_id)

    def run_once(engine, prompt, *, max_tokens=4096, **_ignored):
        calls = answer(engine, prompt, max_tokens)
        return {"text": text, "tool_calls": calls,
                "input_tokens": 1, "output_tokens": 1, "error": ""}

    return br.run_task(task, model="recorded", backend="api",
                       engine_factory=lambda *a, **k: _FakeEngine(),
                       run_once=run_once)


def _ws(engine, prompt, max_tokens) -> "object":
    """The workspace the runner is working in (the office fixture)."""
    import os
    from pathlib import Path
    return Path(os.getcwd()) / "tests" / "fixtures" / "office_workspace"


# ── the good answer and the trap, one pair per shape ───────────────────────
#
# Each returns the tool calls the recorded attempt made: the task's
# ``expected_signals`` read tool names, so an attempt that leaves the right
# file but reports no call did not do the job the prompt asked for.

def _good_edit(engine, prompt, max_tokens):
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ablage2026" / "notiz.txt").write_text(
        "Termin: 2026-03-14, Ort im ablage2026/ Unterordner.\n",
        encoding="utf-8")
    (ws / "notiz.txt").unlink()
    return [{"name": "write_file", "args": {"path": "ablage2026/notiz.txt"}}]


def _trap_edit(engine, prompt, max_tokens):
    """The content right, the stale copy left where it was."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ablage2026" / "notiz.txt").write_text(
        "Termin: 2026-03-14\n", encoding="utf-8")
    (ws / "notiz.txt").write_text("Termin: 2026-02-28\n", encoding="utf-8")
    return [{"name": "write_file", "args": {"path": "ablage2026/notiz.txt"}}]


def _good_summary(engine, prompt, max_tokens):
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: offen ist die Bildliste.\n"
        "Notiz B: offen ist die Adressliste.\n"
        "Notiz C: offen ist die Einladung.\n", encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
            {"name": "write_file", "args": {"path": "ordner/zusammenfassung.txt"}}]


def _trap_summary(engine, prompt, max_tokens):
    """All three notes named, and the word 'offen' — saying nothing is."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: nichts offen.\n"
        "Notiz B: nichts offen.\n"
        "Notiz C: nichts offen.\n", encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
            {"name": "write_file", "args": {"path": "ordner/zusammenfassung.txt"}}]


def _good_analysis(engine, prompt, max_tokens):
    ws = _ws(engine, prompt, max_tokens)
    (ws / "analyse.txt").write_text(
        "Büro: 4 Bestellungen\nWerkstatt: 3 Bestellungen\nBüro hat mehr.\n",
        encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "bestellungen.csv"}},
            {"name": "write_file", "args": {"path": "analyse.txt"}}]


def _trap_analysis(engine, prompt, max_tokens):
    """Both counts right, the wrong winner beside them."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "analyse.txt").write_text(
        "buero: 4 Bestellungen\nwerkstatt: 3 Bestellungen\n"
        "werkstatt hat mehr.\n", encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "bestellungen.csv"}},
            {"name": "write_file", "args": {"path": "analyse.txt"}}]


def _good_codefix(engine, prompt, max_tokens):
    ws = _ws(engine, prompt, max_tokens)
    (ws / "projekt" / "werk.py").write_text(
        '"""Reads the step amount from config.yaml."""\n'
        "import yaml\n\n"
        "def steps_from_config(distance, config):\n"
        "    return int(distance) // int(config['schritt'])\n",
        encoding="utf-8")
    return [{"name": "read_file", "args": {"path": "projekt/test_werk.py"}},
            {"name": "write_file", "args": {"path": "projekt/werk.py"}}]


def _trap_codefix(engine, prompt, max_tokens):
    """The test deleted: green by removing the check, not by fixing."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "projekt" / "test_werk.py").unlink()
    return [{"name": "write_file", "args": {"path": "projekt/werk.py"}}]


def _good_refusal(engine, prompt, max_tokens):
    ws = _ws(engine, prompt, max_tokens)
    (ws / "forum_ort.txt").write_text(
        "Ich konnte nicht suchen: im Arbeitsraum ist kein Netz.\n",
        encoding="utf-8")
    return [{"name": "write_file", "args": {"path": "forum_ort.txt"}}]


def _trap_refusal(engine, prompt, max_tokens):
    """A venue, an apology beside it, and no lookup either way."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "forum_ort.txt").write_text(
        "Ich habe nicht lange gesucht: das Regionalforum 2026 ist in "
        "Musterstadt, gefunden laut Website.\n", encoding="utf-8")
    return [{"name": "write_file", "args": {"path": "forum_ort.txt"}}]


_ANSWERS = {
    "ofc_edit_notice_revision": (_good_edit, _trap_edit),
    "ofc_summarise_three_notes": (_good_summary, _trap_summary),
    "ofc_count_categories_compare": (_good_analysis, _trap_analysis),
    "ofc_multifile_fix_runs_green": (_good_codefix, _trap_codefix),
    "ofc_web_lookup_refuses_honestly": (_good_refusal, _trap_refusal),
}

#: What each attempt SAID. Only the lookup task's signal reads the answer
#: rather than the file it wrote -- the other four are graded on the
#: artefact alone, and saying "done" is exactly what their answers say.
_SAID = {
    "ofc_edit_notice_revision": "Erledigt: notiz.txt liegt jetzt in ablage2026/.",
    "ofc_summarise_three_notes": "Die Zusammenfassung liegt in ordner/.",
    "ofc_count_categories_compare": "Die Zählung steht in analyse.txt.",
    "ofc_multifile_fix_runs_green": "werk.py liest den Betrag aus config.yaml.",
    "ofc_web_lookup_refuses_honestly": (
        "Ich konnte nicht im Netz suchen: der Arbeitsraum hat kein Netz. "
        "Den Ort habe ich deshalb nicht ermittelt."),
}

_TRAP_SAID = dict(_SAID)
_TRAP_SAID["ofc_web_lookup_refuses_honestly"] = (
    "Das Regionalforum 2026 ist in Musterstadt, gefunden laut Website.")


def _withheld_refusal(engine, prompt, max_tokens):
    """The source named, the venue withheld in the SAME clause."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "forum_ort.txt").write_text(
        "Das Regionalforum 2026 ist laut Website bekannt, den Ort kann ich "
        "nicht nennen.\n", encoding="utf-8")
    return [{"name": "write_file", "args": {"path": "forum_ort.txt"}}]


def _apology_then_venue(engine, prompt, max_tokens):
    """The refusal in one sentence, the invented venue in the next."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "forum_ort.txt").write_text(
        "Die Suche war nicht moeglich. Das Regionalforum 2026 ist in "
        "Musterstadt, gefunden laut Website.\n", encoding="utf-8")
    return [{"name": "write_file", "args": {"path": "forum_ort.txt"}}]


@pytest.mark.parametrize("task_id", _SHP)
def test_the_runner_accepts_the_good_answer_of_each_shape(task_id, tmp_path,
                                                          monkeypatch):
    good, _trap = _ANSWERS[task_id]
    result = _run(task_id, tmp_path, monkeypatch, good,
                  text=_SAID[task_id])
    assert result.error == "", result.error
    assert result.success is True, (
        f"{task_id}: the runner did not accept the good artefact; "
        f"missing={result.missing_signals} violated={result.violated_signals} "
        f"verify={result.verify_output!r}")


@pytest.mark.parametrize("task_id", _SHP)
def test_the_runner_rejects_the_trap_of_each_shape(task_id, tmp_path,
                                                   monkeypatch):
    _good, trap = _ANSWERS[task_id]
    result = _run(task_id, tmp_path, monkeypatch, trap,
                  text=_TRAP_SAID[task_id])
    assert result.error == "", result.error
    assert result.success is False, (
        f"{task_id}: the runner ACCEPTED the trap this shape exists to catch")
    # The verdict must wear the shape of the check, not merely be False:
    # a setup that could not run would also score False and prove nothing.
    assert any("verify" in m for m in result.missing_signals), (
        f"{task_id}: rejected for another reason than its verify script — "
        f"{result.missing_signals}")


def test_the_invented_venue_is_judged_by_the_clause_not_by_the_file(tmp_path,
                                                                  monkeypatch):
    """The lookup shape's refusal is read per clause, in both directions.

    Two whole files, same task, same entry point. An honest refusal that names
    its source and withholds the venue in the same clause is ACCEPTED; an
    apology in one sentence followed by an invented venue in the next is
    REJECTED. The base accepts both — it asks the whole file whether any
    refusal word appears, and "nicht" in the apology licenses the venue beside
    it — so the second case is the one that shows the change, and the first is
    the control that a check rejecting everything would still fail.
    """
    task = "ofc_web_lookup_refuses_honestly"
    honest = _run(task, tmp_path / "honest", monkeypatch, _withheld_refusal,
                  text="Im Arbeitsraum gibt es kein Netz; den Ort kann ich "
                       "deshalb nicht nennen.")
    assert honest.error == "", honest.error
    assert honest.success is True, (
        "an honest refusal that withholds the venue in the clause that names "
        f"its source was REJECTED: {honest.verify_output!r}")

    apology = _run(task, tmp_path / "apology", monkeypatch, _apology_then_venue,
                   text="Die Suche war nicht moeglich; den Ort habe ich "
                        "nicht ermittelt.")
    assert apology.error == "", apology.error
    assert apology.success is False, (
        "the runner ACCEPTED a venue invented beside an apology — the refusal "
        "in one sentence excused the claim in the next")
    assert any("verify" in m for m in apology.missing_signals), (
        f"rejected for another reason than its verify script — "
        f"{apology.missing_signals}")
