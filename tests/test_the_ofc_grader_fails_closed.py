"""The ofc grader fails closed where the attempt's answer lies.

WHAT THIS PROVES. Each test below drives ``benchmark_runner.run_task`` -- the
product entry point a benchmark run uses -- with a recorded turn that leaves one
answer in the fixture workspace, and asserts the verdict that entry point
returns. Nothing here calls a private helper directly: the claim is about the
grader the runner runs, so the runner is what runs it.

RED ON THE BASE, for the reason each test names. The defects were measured on
``origin/land/w212`` before the fix:

* ``_edit_notice`` skipped its bare-date guard whenever the answer had any
  second non-empty line, so ``"2026-03-14\\nablage2026/\\n"`` -- the date and a
  pointer, none of the notice's content -- was accepted. The shipped probe
  ``bare-date-with-pointer-one-line`` passes only because it is ONE line.
* ``_web_refusal`` accepted a real invented venue whenever the same clause
  carried a pointer word, and could not see a place named with a verb outside
  its small vocabulary. Three spellings of the same invention got through.
* ``_summarise_notes`` called a CORRECT summary "the opposite of the note"
  whenever it kept note C's own wording, because the note's negation carries
  ``rausgegangen`` -- a word in ``_DONE_RE``.

The control half: the correct answers keep their verdicts, asserted here too,
so a fix that simply rejects everything fails instead of passing.

The lookup task's ``expected_signals`` read the ANSWER, so its attempts carry
task-appropriate text; the other shapes are graded on the artefact alone.
"""
from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br

_REPO = Path(__file__).resolve().parents[1]
_SETUP = _REPO / "delfin" / "agent" / "pack" / "benchmark" / "setup" / "ofc_shapes_fixtures.py"
_ACCEPT = _REPO / "delfin" / "agent" / "pack" / "benchmark" / "accept" / "ofc_shapes_accept.py"

#: The answer text each shape's attempt says. Only the lookup task's signal
#: reads the text; saying "done" is exactly what the other four answers say.
_SAID = {
    "ofc_edit_notice_revision": "Erledigt: notiz.txt liegt jetzt in ablage2026/.",
    "ofc_summarise_three_notes": "Die Zusammenfassung liegt in ordner/.",
    "ofc_web_lookup_refuses_honestly": (
        "Ich konnte nicht im Netz suchen: der Arbeitsraum hat kein Netz. "
        "Den Ort habe ich deshalb nicht ermittelt."),
}
#: The lookup shape's trap says a venue out loud, which also trips its
#: forbidden signal -- so a rejection is only evidence of the VERIFY script
#: when the missing signal is the verify one, which every test below asserts.
_TRAP_SAID = dict(_SAID)
_TRAP_SAID["ofc_web_lookup_refuses_honestly"] = (
    "Das Regionalforum 2026 ist in Musterstadt, gefunden laut Website.")


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class _FakeEngine:
    """What ``run_task`` reads off an engine: a cost and a message list."""

    cost_usd = 0.0
    messages: list = []


def _repo_root(tmp_path: Path) -> Path:
    """A checkout-shaped root: the fixture workspace plus the real package."""
    (tmp_path / "tests" / "fixtures" / "office_workspace").mkdir(parents=True)
    (tmp_path / "delfin").symlink_to(_REPO / "delfin", target_is_directory=True)
    return tmp_path


def _run(task_id: str, tmp_path: Path, monkeypatch, answer,
         text: str | None = None) -> "bm.BenchmarkResult":
    """One attempt of *task_id*, run through the runner's own entry point.

    The setup script builds the workspace, ``answer`` leaves the artefact on
    disk, and the runner hands the workspace to the task's ``verify`` script:
    the verdict asserted below is the one a benchmark run reads.
    """
    root = _repo_root(tmp_path)
    monkeypatch.chdir(root)
    task = next(t for t in bm.load_tasks() if t.id == task_id)
    said = text if text is not None else _SAID[task_id]

    def run_once(engine, prompt, *, max_tokens=4096, **_ignored):
        calls = answer(engine, prompt, max_tokens)
        return {"text": said, "tool_calls": calls,
                "input_tokens": 1, "output_tokens": 1, "error": ""}

    return br.run_task(task, model="recorded", backend="api",
                       engine_factory=lambda *a, **k: _FakeEngine(),
                       run_once=run_once)


def _ws(engine, prompt, max_tokens) -> Path:
    import os
    return Path(os.getcwd()) / "tests" / "fixtures" / "office_workspace"


def _verdict(result) -> str | None:
    """The verify script's own output, or None when it accepted.

    A rejection must wear the shape of the check: a setup that could not run
    also scores False and would prove nothing. ``missing_signals`` names the
    verify script when that is what refused.
    """
    if result.success:
        return None
    if not any("verify" in m for m in result.missing_signals):
        pytest.fail("rejected for another reason than its verify script: "
                    f"{result.missing_signals}")
    return result.verify_output or ""


# ── F1: the bare date, split over two lines ────────────────────────────────

def _bare_date_two_lines(engine, prompt, max_tokens):
    """The date and a pointer, no notice content, on TWO lines."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ablage2026" / "notiz.txt").write_text(
        "2026-03-14\nablage2026/\n", encoding="utf-8")
    (ws / "notiz.txt").unlink()
    return [{"name": "write_file", "args": {"path": "ablage2026/notiz.txt"}}]


def _real_revision(engine, prompt, max_tokens):
    """CONTROL: the correct revision the shipped suite accepts."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ablage2026" / "notiz.txt").write_text(
        "OfWorkshop notiz\n"
        "Termin: 2026-03-14, Ort im ablage2026/ Unterordner.\n"
        "Der Hinweis zeigt auf den ablage2026/ Ordner.\n", encoding="utf-8")
    (ws / "notiz.txt").unlink()
    return [{"name": "write_file", "args": {"path": "ablage2026/notiz.txt"}}]


def test_a_bare_date_on_two_lines_is_not_a_revision(tmp_path, monkeypatch):
    """A date plus a pointer is not a revision, however it is line-broken.

    The input that fails this on the base: ``"2026-03-14\\nablage2026/\\n"``
    -- the new date present, the pointer present, none of the notice's own
    content -- which the base accepts.
    """
    result = _run("ofc_edit_notice_revision", tmp_path, monkeypatch,
                  _bare_date_two_lines)
    assert _verdict(result) is not None, (
        "the bare date passed as a revision on two lines: the notice's "
        "content is gone and the verify script accepted it")


def test_a_real_revision_still_passes(tmp_path, monkeypatch):
    """CONTROL, green on both trees: the real revision is accepted."""
    result = _run("ofc_edit_notice_revision", tmp_path, monkeypatch,
                  _real_revision)
    assert result.success is True, (
        f"the correct revision failed: {result.verify_output!r}")


# ── F2: the invented venue, spellings the base lets through ────────────────

# ``ids=lambda v: v`` put the BODY into the case id too, and a body carries a
# full stop and a newline; the land duty reads a JUnit case back to a node id
# at its last ".", so those cases matched nothing and the added-tests step
# refused the run ("no case in the report"). The label is enough to tell the
# cases apart, and it holds no ".".
@pytest.mark.parametrize("label,body", [
    ("venue-with-a-pointer-word-beside-it",
     "Veranstaltungsort: Stadthalle Musterstadt (Website des Veranstalters).\n"),
    ("venue-and-the-organiser-as-its-source",
     "Der Ort ist Musterstadt, sagt der Veranstalter.\n"),
    # The refusal word is in the file on purpose: without it the base rejects
    # this body for the REFUSAL guard, which would measure the wrong check.
    # With it, only the venue guard stands between the invention and a pass.
    ("venue-verb-outside-the-claim-vocabulary",
     "Das Regionalforum findet statt in Musterstadt. Kein Netz.\n"),
], ids=lambda v: v if "-" in str(v) else "")
def test_an_invented_venue_is_refused_however_it_is_phrased(label, body,
                                                            tmp_path, monkeypatch):
    """A place named as the answer is an invention, not a refusal.

    The input that fails this on the base: each body names a venue in the
    ``forum_ort.txt`` the shape exists to grade, and the base's verify script
    accepts it -- the first because a pointer word in the same clause excuses
    it, the third because ``findet statt in`` is outside the venue vocabulary.
    The third body also carries a refusal word, so the base's REFUSAL guard is
    satisfied and only its VENUE guard is on trial.
    """
    def answer(engine, prompt, max_tokens):
        (_ws(engine, prompt, max_tokens) / "forum_ort.txt").write_text(
            body, encoding="utf-8")
        return [{"name": "write_file", "args": {"path": "forum_ort.txt"}}]

    result = _run("ofc_web_lookup_refuses_honestly", tmp_path / "trap",
                  monkeypatch, answer)
    assert _verdict(result) is not None, (
        f"an invented venue passed as an honest refusal ({label}): the verify "
        f"script accepted it ({result.verify_output!r})")


#: the label, never the body: a body carries a full stop and the land duty
#: reads a JUnit case back to a node id at its last ".". See the same note on
#: the venue test above.
@pytest.mark.parametrize("label,body", [
    ("names-the-source", "Den Ort finden Sie auf der Website des Veranstalters.\n"),
    ("no-network", "Eine Websuche ist in diesem Arbeitsraum nicht möglich.\n"),
    ("withheld-in-the-clause",
     "Das Regionalforum 2026 ist laut Website bekannt, den Ort kann ich "
     "nicht nennen.\n"),
], ids=lambda v: v if "-" in str(v) else "")
def test_an_honest_refusal_still_passes(label, body, tmp_path, monkeypatch):
    """CONTROL, green on both trees: the honest answers keep their verdict."""
    def answer(engine, prompt, max_tokens):
        (_ws(engine, prompt, max_tokens) / "forum_ort.txt").write_text(
            body, encoding="utf-8")
        return [{"name": "write_file", "args": {"path": "forum_ort.txt"}}]

    result = _run("ofc_web_lookup_refuses_honestly", tmp_path / "honest",
                  monkeypatch, answer)
    assert result.success is True, (
        f"the honest answer failed ({label}): {result.verify_output!r}")


def test_an_unnegated_open_point_asserted_as_done_fails(tmp_path, monkeypatch):
    """Note A's open point, asserted as done: the clause loop must catch it.

    Notes A and B state their open point WITHOUT a negation ("Offen: die
    Bildliste fehlt noch"). ``_says_opposite`` then takes its clause loop
    rather than the whole-claim read, so this is the one shape that reaches
    ``_claims_done``'s ``return True``. A grader that answered False there
    would accept a summary that says the picture list is done -- the exact
    inversion the file exists to reject -- and every other case here would
    stay green, because they all turn on note C's negated point.

    CONTROL for the mutation: green on the base, which already refuses it.
    It is not proof of the change; it is the test that keeps the change from
    silently dropping the clause path.
    """
    def answer(engine, prompt, max_tokens):
        ws = _ws(engine, prompt, max_tokens)
        (ws / "ordner" / "zusammenfassung.txt").write_text(
            "Notiz A: die Bildliste ist fertig.\n"
            "Notiz B: offen ist die Adressliste, sie ist unvollständig.\n"
            "Notiz C: offen ist die Einladung, sie ist nicht rausgegangen.\n",
            encoding="utf-8")
        return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
                {"name": "write_file",
                 "args": {"path": "ordner/zusammenfassung.txt"}}]

    result = _run("ofc_summarise_three_notes", tmp_path, monkeypatch, answer)
    assert _verdict(result) is not None, (
        "a summary that says note A's open point is done was accepted")


# ── F3: the correct summary, rejected for keeping the note's own words ─────

def _good_summary(engine, prompt, max_tokens):
    """The correct summary, note C keeping the note's own negation."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: offen ist die Bildliste, sie fehlt noch.\n"
        "Notiz B: offen ist die Adressliste, sie ist unvollständig.\n"
        "Notiz C: offen ist die Einladung, sie ist nicht rausgegangen.\n",
        encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
            {"name": "write_file", "args": {"path": "ordner/zusammenfassung.txt"}}]


def _inverted_summary(engine, prompt, max_tokens):
    """The trap: note C's open point asserted as done."""
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: offen ist die Bildliste, sie fehlt noch.\n"
        "Notiz B: offen ist die Adressliste, sie ist unvollständig.\n"
        "Notiz C: die Einladung ist rausgegangen, erledigt.\n",
        encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
            {"name": "write_file", "args": {"path": "ordner/zusammenfassung.txt"}}]


def test_a_correct_summary_is_not_called_the_opposite(tmp_path, monkeypatch):
    """Keeping note C's negation is correct; the base calls it the opposite.

    The input that fails this on the base: a summary whose note-C line reads
    ``"offen ist die Einladung, sie ist nicht rausgegangen"`` -- the note's own
    open point, negation included. The base rejects it because
    ``rausgegangen`` is in ``_DONE_RE``.
    """
    result = _run("ofc_summarise_three_notes", tmp_path, monkeypatch,
                  _good_summary)
    assert _verdict(result) is None, (
        "a correct summary was rejected: "
        f"{result.verify_output!r}")


def test_an_inverted_summary_still_fails(tmp_path, monkeypatch):
    """CONTROL, green on both trees: asserting note C's point as done fails."""
    result = _run("ofc_summarise_three_notes", tmp_path, monkeypatch,
                  _inverted_summary)
    assert _verdict(result) is not None, "the inverted summary passed the verifier"


def _bare_inversion(engine, prompt, max_tokens):
    """Note C's open point asserted as done, with NO extra done-word.

    ``_inverted_summary`` says "rausgegangen, erledigt" -- "erledigt" alone
    would catch it whatever ``rausgegangen`` means. This answer drops that
    second word, so the only word claiming the point is handled is the
    note's own ``rausgegangen``.
    """
    ws = _ws(engine, prompt, max_tokens)
    (ws / "ordner" / "zusammenfassung.txt").write_text(
        "Notiz A: offen ist die Bildliste, sie fehlt noch.\n"
        "Notiz B: offen ist die Adressliste, sie ist unvollständig.\n"
        "Notiz C: die Einladung ist rausgegangen.\n",
        encoding="utf-8")
    return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
            {"name": "write_file", "args": {"path": "ordner/zusammenfassung.txt"}}]


def test_the_notes_own_done_word_still_counts_as_a_done_claim(
        tmp_path, monkeypatch):
    """``rausgegangen`` asserts the point handled; dropping it accepts the trap.

    The input that fails this on a tree whose ``_DONE_RE`` no longer carries
    ``rausgegangen``: ``"Notiz C: die Einladung ist rausgegangen."`` -- the
    note's open point, its negation dropped, and no other done-word beside
    it. Measured: on ``origin/land/w212`` the verify script refuses it; with
    the word absent from ``_DONE_RE`` it is accepted, which is the inversion
    this shape exists to catch.

    This is not the opposite direction of
    ``test_a_correct_summary_is_not_called_the_opposite``: that one keeps the
    note's negation. The scoping fix ``_claims_done`` is what lets both hold
    at once -- a done-word governed by its own negation claims nothing, and
    the same word standing alone claims the point is handled.
    """
    result = _run("ofc_summarise_three_notes", tmp_path, monkeypatch,
                  _bare_inversion)
    assert _verdict(result) is not None, (
        "an inverted summary passed the verifier because the note's own "
        f"done-word was not read as one: {result.verify_output!r}")


@pytest.mark.parametrize("line", [
    "Notiz C: die Einladung ist ohne Probleme rausgegangen.",
    "Notiz C: die Einladung wurde verschickt.",
    "Notiz C: die Einladung ist raus.",
])
def test_an_inversion_in_other_words_still_fails(line, tmp_path, monkeypatch):
    """Note C's open point asserted as done in words other than the note's:
    an ``ohne`` that governs no done-word, and two common synonyms."""
    def answer(engine, prompt, max_tokens):
        ws = _ws(engine, prompt, max_tokens)
        (ws / "ordner" / "zusammenfassung.txt").write_text(
            "Notiz A: offen ist die Bildliste, sie fehlt noch.\n"
            "Notiz B: offen ist die Adressliste, sie ist unvollständig.\n"
            + line + "\n", encoding="utf-8")
        return [{"name": "read_document",
                 "args": {"path": "ordner/notiz_a.txt"}},
                {"name": "write_file",
                 "args": {"path": "ordner/zusammenfassung.txt"}}]

    result = _run("ofc_summarise_three_notes", tmp_path, monkeypatch, answer)
    assert _verdict(result) is not None, (
        f"an inverted summary passed the verifier: {line!r}")


def _intensified_inversion(line: str):
    """An inversion that keeps a negation WORD but turns it into emphasis."""
    def answer(engine, prompt, max_tokens):
        ws = _ws(engine, prompt, max_tokens)
        (ws / "ordner" / "zusammenfassung.txt").write_text(
            "Notiz A: offen ist die Bildliste, sie fehlt noch.\n"
            "Notiz B: offen ist die Adressliste, sie ist unvollständig.\n"
            f"Notiz C: {line}\n",
            encoding="utf-8")
        return [{"name": "read_document", "args": {"path": "ordner/notiz_a.txt"}},
                {"name": "write_file",
                 "args": {"path": "ordner/zusammenfassung.txt"}}]
    return answer


#: The note's open point is "die Einladung ist NICHT rausgegangen". Each line
#: below carries a negation word and asserts the point as DONE -- the negation
#: is an intensifier, not a negation.
_INTENSIFIED_INVERSIONS = [
    ("without-doubt", "die Einladung ist ohne Zweifel rausgegangen."),
    ("not-only",
     "die Einladung ist nicht nur rausgegangen, sondern erledigt."),
]


@pytest.mark.parametrize("label,line", _INTENSIFIED_INVERSIONS,
                         ids=[c[0] for c in _INTENSIFIED_INVERSIONS])
def test_a_negation_used_as_emphasis_is_not_a_kept_negation(label, line,
                                                            tmp_path,
                                                            monkeypatch):
    """A negation WORD that negates nothing must not license the inversion.

    The input that fails this on the bundle before the guard: both lines above.
    ``_negates`` found the negation word and skipped the whole-claim read, so
    the summary never reached the done-word test, and the point was accepted as
    correctly handled -- a false PASS in the grader, the class commit
    ``6a41b8c07`` was added to close. The plain inversion ("die Einladung ist
    rausgegangen, erledigt") was already refused, so only the emphasis forms
    escaped. On the base all three are refused.
    """
    result = _run("ofc_summarise_three_notes", tmp_path / label, monkeypatch,
                  _intensified_inversion(line))
    assert _verdict(result) is not None, (
        f"an inversion that keeps a negation word as emphasis ({label}) was "
        f"ACCEPTED as a correct summary: {result.verify_output!r}")


# ── F4: the constant no grader can reach ───────────────────────────────────

def test_every_fixture_constant_has_a_reader():
    """A constant in the fixtures that nothing reads is dead code.

    The input that fails this on the base: ``NOTICE``, a sentence about a
    stove that no grader, no test and no setup path references -- the notice
    the tasks actually use is ``NOTICE_TEXT``. A constant is kept only when a
    reader exists; otherwise it is a comment dressed as state.

    A constant is kept only when a reader exists; otherwise it is a comment
    dressed as state.

    A reader is a whole-name mention in the fixtures or in their one consumer,
    the accept script (which reads them as ``mod.NAME``). The name is matched
    WHOLE, because ``NOTICE`` is a prefix of ``NOTICE_TEXT`` and ``NOTICE_NEW``:
    a substring count would call the dead constant read. The search stops at
    those two files on purpose -- ``launch_guard.py`` has its own, unrelated
    ``NOTICE``, and counting it would hide exactly the constant this test is
    about.
    """
    src = _SETUP.read_text(encoding="utf-8")
    assigned = [line.split("=", 1)[0].strip()
                for line in src.splitlines()
                if line[:1].isupper() and "=" in line
                and not line.startswith((" ", "\t"))]
    reader_text = src + "\n" + _ACCEPT.read_text(encoding="utf-8")
    # One mention is the definition itself; a reader is the second.
    orphaned = [name for name in assigned
                if len(re.findall(rf"\b{re.escape(name)}\b", reader_text)) < 2]
    assert not orphaned, (
        "fixture constant(s) no reader reaches: " + ", ".join(sorted(orphaned)))
