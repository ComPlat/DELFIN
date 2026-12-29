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
from delfin.agent.swarm import replay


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
    ESC, BEL and a forged newline must not reach the lines a person reads."""
    rec = {"models": {"evil\x1b]52;c;AAA\x07-model\nforged-line": {
        "recall": 1.0, "caught": 1, "positives": 1, "controls": 0,
        "false_findings": 0, "abstentions": 0, "requests": 1, "rows": []}},
        "requests": 1, "cap": 2, "review_system_chars": 10}
    lines = replay.summary(rec)
    text = "\n".join(lines)
    assert "\x1b" not in text and "\x07" not in text
    assert "\n" not in lines[0]
    assert "recall 1/1" in lines[0]


def test_summary_lines_carry_the_cost(isolated, monkeypatch, capsys):
    """The numbers a person reads: recall beside false findings and cost."""
    _script(monkeypatch, {})
    rc = cli.main(["swarm", "wave", "recall", "--check", "--replay", "alias-test",
                   "--repeats", "1"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "recall" in out and "false findings" in out
    assert "of cap" in out