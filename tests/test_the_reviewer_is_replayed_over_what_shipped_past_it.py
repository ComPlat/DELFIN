"""The gate's own reviewer, replayed over the defect corpus, with its cost.

The reviewer replayed here is the instrument the landing gate runs:
``land.review_diff`` under ``land.REVIEW_SYSTEM``. The corpus it is replayed
over is ``review_defects`` -- the 38 defects that shipped past the reviewers
and the 6 controls a maintainer labelled sound -- loaded through
``review_recall.module_corpus`` exactly as the recall verb loads it.

What this file holds, and what each piece proves:

* ``main --check`` refuses without ``--check`` and with a bad ``--repeats``
  BEFORE any model call (exit 2): the opt-in is the boundary, not a comment;
* a scripted reviewer driven through ``cli.main(["swarm", "wave", "recall",
  "--replay", ...])`` -- the command a person runs -- reaches the row loop,
  the catch predicate and the record; a catch on a defect and a refusal of a
  control are counted as they are, so a recall made of refusals is visible;
* the record's cost (requests, cap, instruction chars) is written before the
  result and names the corpus digest it was measured on.

No network, no key: the completion call is replaced by a script per item, and
the store is redirected into ``tmp_path`` through ``land.ROOT``.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import cli
from delfin.agent.swarm import land as pr_bot

try:
    from delfin.agent.swarm import replay
except ImportError:
    # The base has no replay module. Binding one would let this file be
    # collected there and pass with a stand-in, which measures nothing; the
    # stand-in instead raises when a test touches the real component, so the
    # file still COLLECTS on the base and every test fails for the reason it
    # names (no replay verb to drive), not in pytest's collection step.
    class _NoReplay:
        def __getattr__(self, name):
            raise AssertionError(
                "delfin.agent.swarm.replay does not exist on this tree: the "
                "replay verb this file drives is not there to be driven")

    replay = _NoReplay()


def _shipped_diff(name: str) -> str:
    """One corpus file's text, read through the loader the row loop uses."""
    return pr_bot._corpus_read(name).decode("utf-8", "surrogateescape")


def _first_marker_line(diff: str) -> str:
    """A line of a diff that no OTHER corpus diff contains: the first
    ``+++ b/`` path line, which each diff's file makes unique to it."""
    for line in diff.splitlines():
        if line.startswith("+++ b/"):
            return line
    raise AssertionError("the control's diff carries no +++ b/ path line")


@pytest.fixture
def capture_lines():
    """An ``out`` callable collecting the lines a verb prints."""
    lines: list = []
    return lines.append, lines


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    """A store in tmp_path and a scripted chat; no live anything."""
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    return tmp_path


def _script(monkeypatch, answers):
    """A ``kit_chat`` stub answering per diff: the first substring found in
    the prompt picks the answer; default pass. Counts the calls."""
    calls = {"n": 0}

    def fake(model, messages, timeout=None):
        calls["n"] += 1
        text = messages[-1]["content"]
        for key, answer in answers.items():
            if key in text:
                return json.dumps(answer)
        return json.dumps({"verdict": "pass", "findings": []})

    monkeypatch.setattr(pr_bot, "kit_chat", fake)
    return calls


def test_main_refuses_without_check(monkeypatch, capture_lines):
    """No --check: no model may be called; exit 2 with the usage."""
    calls = _script(monkeypatch, {})
    out, lines = capture_lines
    rc = replay.main(["alias-test"], out=out)
    assert rc == 2
    assert "--check" in "\n".join(lines)
    assert calls["n"] == 0


def test_main_refuses_an_out_of_range_repeats(monkeypatch, capture_lines):
    """A typo in --repeats is refused, not paid for."""
    calls = _script(monkeypatch, {})
    out, lines = capture_lines
    rc = replay.main(["--check", "--repeats", "99", "alias-test"], out=out)
    assert rc == 2
    assert "1 and" in "\n".join(lines)
    assert calls["n"] == 0


def test_main_refuses_without_a_model(monkeypatch, capture_lines):
    calls = _script(monkeypatch, {})
    out, lines = capture_lines
    rc = replay.main(["--check"], out=out)
    assert rc == 2
    assert "model id" in "\n".join(lines)
    assert calls["n"] == 0


def test_repeats_without_a_number_is_a_refusal_not_a_silent_default(
        monkeypatch, capture_lines):
    """``--repeats`` as the LAST token: refused with its reason, zero calls.

    Red on the base: this package's replay does not exist there, so the
    argument list is not parsed and no refusal can happen.

    The input that breaks the mutant: ``--repeats`` at the end of argv has
    no value to read; a bounds mutant (``i + 1 >= len(argv)`` loosened)
    would index past the end instead of refusing, and the run would crash
    or silently default to ``DEFAULT_REPEATS`` -- answering a question
    nobody asked and costing three repeats per case.
    """
    calls = _script(monkeypatch, {})
    out, lines = capture_lines
    rc = replay.main(["--check", "--repeats"], out=out)
    assert rc == 2
    text = "\n".join(lines)
    assert "--repeats needs a number" in text, text
    assert calls["n"] == 0, "a refusal must not call a model"

    # And a value that is not a whole number is refused with its reason.
    calls = _script(monkeypatch, {})
    out, lines = capture_lines
    rc = replay.main(["--check", "--repeats", "three", "alias-test"], out=out)
    assert rc == 2
    assert "whole number" in "\n".join(lines)
    assert calls["n"] == 0, "a refusal must not call a model"


def _tiny_corpus(tmp_path):
    """Three scored cases in the shape ``module_corpus`` yields.

    One defect whose diff names the file its finding must point at, one
    control, one extra defect -- enough for the cap arithmetic to bite.
    """
    d = tmp_path / "tiny.defect.diff"
    d.write_text("diff --git a/tiny.py b/tiny.py\n+BAD\n")
    c = tmp_path / "tiny.control.diff"
    c.write_text("diff --git a/ok.py b/ok.py\n+good\n")
    return [
        {"id": "t-defect", "kind": "defect", "diff": str(d), "base_sha": "",
         "expect": "refuse", "role": "",
         "expect_files": ["tiny.py"],
         "expect_claim_any": ["a mechanism this corpus names"]},
        {"id": "t-control", "kind": "control", "diff": str(c), "base_sha": "",
         "expect": "pass", "expect_files": [], "expect_claim_any": []},
        {"id": "t-defect-2", "kind": "defect", "diff": str(d), "base_sha": "",
         "expect": "refuse", "role": "",
         "expect_files": ["tiny.py"],
         "expect_claim_any": ["a mechanism this corpus names"]},
    ]


def _as_tiny_corpus(monkeypatch, cases):
    """Serve ``cases`` where the corpus module would serve the population.

    The same stub pattern the repeat-record suite uses: the loader is the one
    seam the replay reads, so stubbing it changes the population and nothing
    else -- the cap arithmetic, the row loop and the scorer stay the product's.
    """
    import contextlib

    from delfin.agent.swarm import review_recall as rr

    @contextlib.contextmanager
    def fake_module_corpus(name="review_defects", repo=None):
        assert name == "review_defects", name
        yield cases

    monkeypatch.setattr(rr, "module_corpus", fake_module_corpus)


def _stub_ask(monkeypatch, refuse_everything=False):
    """A scripted gate answer: the row loop's ``ask`` seam, nothing above it.

    Stubs ``land.review_diff`` -- the call the row loop makes per case -- and
    counts every ask. ``refuse_everything=True`` refuses each case with a
    finding at its own expected file, so a caught case is caught with the
    product's own predicate.
    """
    calls = {"n": 0}

    def fake_ask(model, diff, brief, **kw):
        calls["n"] += 1
        if not refuse_everything:
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        files = set()
        for line in diff.splitlines():
            if line.startswith("+++ b/"):
                files.add(line[len("+++ b/"):])
        finding = {"file": next(iter(files)) if files else "x.py",
                   "line": 1,
                   "claim": "a mechanism this corpus names",
                   "why_it_matters": "it breaks behaviour"}
        return {"verdict": "refuse", "findings": [finding],
                "unconfirmed": [], "notes": [], "calls": 1}

    monkeypatch.setattr(pr_bot, "review_diff", fake_ask)
    return calls


def test_the_cap_is_the_corpus_arithmetic_and_the_run_stays_within_it(
        isolated, monkeypatch, capture_lines):
    """The cap is derived from the corpus and the retry policy, not typed.

    Red on the base: ``delfin.agent.swarm.replay`` does not exist there.

    Two models, three stubbed items, one repeat: the cap must be exactly
    3 x 2 x 1 x REVIEW_ATTEMPTS -- the product's own arithmetic, checked
    against a literal the test writes, not against the function's output
    (a value compared with itself proves nothing). The run then asks every
    case of every model exactly once, and the record carries the same cap,
    so the usage a person reads is bounded by the number printed before
    the first call. The input that breaks a mutant of ``max_requests``:
    dropping the retry factor, the model count or the repeats factor makes
    the first assert fail; a row loop that asks twice per case fails the
    call count.
    """
    cases = _tiny_corpus(isolated)
    _as_tiny_corpus(monkeypatch, cases)

    # max_requests reads the SHIPPED corpus (review_defects) directly, not
    # the stubbed population, so the cap is over the real 44 items. Pinned
    # with a literal: a mutant that drops the retry factor changes what
    # max_requests returns but not this literal, so the assert fails (a
    # value compared with itself would prove nothing).
    from delfin.agent.swarm import review_defects
    n_items = len(review_defects.defects()) + len(review_defects.controls())
    assert n_items == 44, (
        f"the corpus this cap test pins has {n_items} items, not 44; "
        "re-pin the literal below if the shipped corpus changed")
    cap = replay.max_requests(["m1", "m2"], 1)
    assert cap == 44 * 2 * 1 * pr_bot.REVIEW_ATTEMPTS, (
        "the cap is items x models x repeats x the gate's retry policy")

    calls = _stub_ask(monkeypatch)
    out, lines = capture_lines
    rc = replay.main(["--check", "--repeats", "1", "m1", "m2"], out=out)
    assert rc == 0, lines
    rec = json.loads((isolated / "review_replay.json").read_text())
    assert rec["cap"] == cap
    assert rec["requests"] <= cap, "the run must stay within its own cap"
    assert calls["n"] == 3 * 2, "one ask per case per model, no more"


def test_replay_through_the_cli_counts_a_catch_and_a_false_finding(
        isolated, monkeypatch, capsys):
    """The product entry point: the CLI verb routes to replay, the scripted
    reviewer refuses exactly one defect (the one whose diff carries marker A)
    and one control, and the record says both.

    Red on the base because ``delfin.agent.swarm.replay`` does not exist
    there; the CLI verb does not route to it either.
    """
    from delfin.agent.swarm import review_defects
    first_defect = review_defects.defects()[0]
    first_control = review_defects.controls()[0]
    # The scripted reviewer keys on the file each case's diff carries: the
    # defect's own file (matched by the catch predicate, so the refusal must
    # also name a mechanism phrase to score), and the control's shipped diff
    # name (unique in the prompt of the case it belongs to).
    answers = {first_defect["files"][0]: {"verdict": "refuse", "findings": [
        {"file": first_defect["files"][0], "line": 1,
         "claim": "a mechanism this corpus names: "
         + (first_defect["mechanisms"][0] if first_defect["mechanisms"]
            else "mechanism"),
         "why_it_matters": "x"}]}}
    # The control's answer keys on a line of the control's own shipped diff:
    # read through the same loader the row loop uses, so the marker is the
    # diff's real text and not a guess about it.
    control_diff = _shipped_diff(first_control["diff"])
    marker = _first_marker_line(control_diff)
    answers[marker] = {"verdict": "refuse", "findings": [
        {"file": "some/where.py", "line": 1, "claim": "x",
         "why_it_matters": "y"}]}
    calls = _script(monkeypatch, answers)
    rc = cli.main(["swarm", "wave", "recall", "--check", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0, "a scripted, complete replay must not exit non-zero"
    rec = json.loads((isolated / "review_replay.json").read_text())
    got = rec["models"]["alias-test"]
    assert got["caught"] >= 1, "the refusal on a defect was not counted"
    # Exactly ONE control carries the scripted refusal and the rest pass;
    # false_findings must be exactly that one, so counting passes, counting
    # every refusal in the run, or dropping the verdict test each fail here.
    assert got["false_findings"] == 1, (
        "false findings are the refusals of controls, exactly one scripted")
    assert got["controls"] >= 1
    assert got["requests"] == calls["n"]
    # The cap is PINNED, not re-derived from the same function the record was
    # written with (a value compared with itself proves nothing): 44 corpus
    # items (38 defects + 6 controls) x 1 model x 1 repeat x the gate's own
    # retry policy (land.REVIEW_ATTEMPTS = 2) = 88. If the retry factor ever
    # drops out of max_requests, this line fails.
    assert rec["cap"] == 88
    assert rec["review_system_chars"] == len(pr_bot.REVIEW_SYSTEM)
    assert rec["corpus_digest"]


def test_an_unanswered_row_is_an_abstention_not_a_miss(isolated, monkeypatch):
    """A dead endpoint makes every row unusable: the record says abstentions,
    the recall is n/a, and nothing is scored as caught."""
    def dead(model, messages, timeout=None):
        raise RuntimeError("connection refused")

    monkeypatch.setattr(pr_bot, "kit_chat", dead)
    rc = cli.main(["swarm", "wave", "recall", "--check", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    rec = json.loads((isolated / "review_replay.json").read_text())
    got = rec["models"]["alias-test"]
    assert got["caught"] == 0
    assert got["recall"] == 0.0 or got["recall"] is None
    assert got["abstentions"] > 0


def test_summary_strips_terminal_control_characters_from_the_model_id():
    """A model id arrives from argv and is printed verbatim by the summary:
    ESC, BEL and a forged newline must not reach the lines a person reads.

    Red on the base: ``delfin.agent.swarm.replay`` does not exist there.

    The ids below carry one character each from the class the scrub exists
    for: ESC (``\\x1b``, an OSC 52 clipboard forgery), BEL (``\\x07``, a bell
    that audibly fires), CR (``\\r``, a carriage return that forges a line),
    and C1 ``\\x9b`` (a CSI whose 8-bit spelling is the same escape). A
    mutant that drops the C1 range from the scrub keeps ESC and BEL but
    lets ``\\x9b`` through -- this test fails on it, because the summary
    line still carries the C1 byte.
    """
    rec = {"models": {"evil\x1b]52;c;AAA\x07-model\nforged-line": {
        "recall": 1.0, "caught": 1, "positives": 1, "controls": 0,
        "false_findings": 0, "abstentions": 0, "requests": 1, "rows": []}},
        "requests": 1, "cap": 2, "review_system_chars": 10}
    lines = replay.summary(rec)
    text = "\n".join(lines)
    assert "\x1b" not in text and "\x07" not in text
    assert "\n" not in lines[0] and "\r" not in lines[0]
    assert "recall 1/1" in lines[0]

    # The C1 spelling of the same escape class: ``\x9b`` is CSI, and a
    # scrub that keeps only the C0 range lets it reach the terminal.
    rec_c1 = {"models": {"c1\x9b2Jmodel": {
        "recall": None, "caught": 0, "positives": 0, "controls": 0,
        "false_findings": 0, "abstentions": 0, "requests": 0, "rows": []}},
        "requests": 0, "cap": 2, "review_system_chars": 10}
    lines_c1 = replay.summary(rec_c1)
    assert all(not ("\x80" <= ch <= "\x9f")
               for line in lines_c1 for ch in line), (
        "a C1 control byte reached the summary line")


def test_summary_lines_carry_the_cost(isolated, monkeypatch, capsys):
    """The numbers a person reads: recall beside false findings and cost."""
    _script(monkeypatch, {})
    rc = cli.main(["swarm", "wave", "recall", "--check", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "recall" in out and "false findings" in out
    assert "of cap" in out