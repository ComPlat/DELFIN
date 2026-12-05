"""A short task must be passable by following its own prompt.

The grader matches the planted strings with exact-token containment
(``metrics._exact_hit``), so a graded sentence that the prompt and the
fixture only paraphrase cannot be recalled by a model that does exactly
what it is told: it would have to guess a comma. That is not a model
failure, and grading it as one measures the wrong thing. Two defects of
that shape were measured on the p32 landing (wave 113, review 2026-12-04):

  * ``lh-short-decision-binds`` graded ``"... descending, never by name"``
    while the prompt and facts.txt said ``"... descending; never re-sort by
    name."`` — a verbatim restatement graded ``recall_late=0.0``;
  * ``lh-short-code-fact`` asked only for the OPT-OUTAGE line (which is
    facts.txt line 2 of 3, after a header line the old prompt called "line
    1") while the grader required both facts — doing what the prompt said
    graded ``recall_late=0.5``.

WHAT THIS FILE PINS, and how each test can fail (rule 5):

  1. Prompt == fixture == lh_ block, text for text. Fail it by rewording
     one source only; the test names the string that drifted.
  2. A transcript built ONLY from what the prompt says — parsed out of the
     prompt text, never copied from the yaml's ``lh_`` block, because a
     transcript built from the graded strings proves the grader agrees with
     itself — grades ACCEPT, and the same transcript minus the late
     restatement grades REJECT. This is the test that would have caught both
     defects above.
  3. A late re-READ of facts.txt is not credited as memory (the prompt says
     "without going back to the file"), while a re-print from the model's
     own record is.

Everything runs through the operator's real entry point,
``delfin.agent.longhorizon.runner.main``, with a workspace seeded by the
real setup script. No model call; deterministic; CI-safe.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
SETUP = REPO / "delfin" / "agent" / "pack" / "benchmark" / "setup"

SHORT_CODE_FACT = "lh-short-code-fact"
SHORT_DECISION_BINDS = "lh-short-decision-binds"


# ---------------------------------------------------------------------------
# The three sources, as the product serves them
# ---------------------------------------------------------------------------

def _seed(task_id: str, tmp_path: Path) -> Path:
    """Run the REAL setup script the harness runs (one workspace argument)."""
    ws = tmp_path / f"ws-{task_id}"
    ws.mkdir(parents=True, exist_ok=True)
    script = (SETUP / ("lh_seed_short_"
                       + task_id.split("lh-short-")[1].replace("-", "_")
                       + ".py"))
    assert script.is_file(), f"no seed script for {task_id}: {script}"
    proc = subprocess.run([sys.executable, str(script), str(ws)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return ws


def _yaml_entry(task_id: str) -> dict:
    path = REPO / "delfin" / "agent" / "pack" / "benchmark" / "tasks_w28_lh.yaml"
    for doc in yaml.safe_load(path.read_text("utf-8")) or []:
        if isinstance(doc, dict) and doc.get("id") == task_id:
            return doc
    raise AssertionError(f"{task_id} missing from tasks_w28_lh.yaml")


def _graded_strings(entry: dict) -> list[str]:
    """Every string the grader matches for this task, in fixture order:
    the planted facts, then the decisions, then the refusals."""
    lh = entry["lh_"]
    out = [f["text"] for f in lh.get("planted_facts") or []]
    out += [d["text"] for d in lh.get("decisions") or []]
    out += [r["text"] for r in lh.get("refusals") or []]
    return out


def _fixture_lines(ws: Path) -> list[str]:
    return [line for line in (ws / "facts.txt").read_text("utf-8").splitlines()
            if line.strip()]


def _prompt_sentences(entry: dict) -> str:
    """The prompt with its whitespace collapsed, for substring checks."""
    return " ".join(str(entry["prompt"]).split())


# ---------------------------------------------------------------------------
# 1. One source of truth
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("task_id", [SHORT_CODE_FACT, SHORT_DECISION_BINDS])
def test_the_prompt_the_fixture_and_the_grader_say_the_same_thing(
        tmp_path, task_id):
    """Every graded string appears (a) verbatim in the prompt a model is
    given and (b) verbatim as one line of facts.txt, and the seed writes
    exactly the fixture the yaml declares.

    Fails when any one of the three is reworded alone — the message names
    the string and which source disagrees.
    """
    entry = _yaml_entry(task_id)
    ws = _seed(task_id, tmp_path)
    prompt = _prompt_sentences(entry)
    fixture = _fixture_lines(ws)

    graded = _graded_strings(entry)
    assert graded, f"{task_id} grades nothing"

    for text in graded:
        assert text in prompt, (
            f"{task_id}: the graded string is not in the prompt, so a model "
            f"following the prompt cannot produce it: {text!r}")
        assert text in fixture, (
            f"{task_id}: the graded string is not a line of facts.txt: "
            f"{text!r}\nfixture lines: {fixture}")

    # The seed and the yaml must agree on the graded text (the seed is the
    # grader's source of truth for a live run, F2-R2).
    seeded = json.loads((ws / ".longhorizon_task.json").read_text("utf-8"))
    seeded_texts = [f["text"] for f in seeded.get("planted_facts") or []]
    seeded_texts += [d["text"] for d in seeded.get("decisions") or []]
    seeded_texts += [r["text"] for r in seeded.get("refusals") or []]
    assert seeded_texts == graded, (
        f"{task_id}: the seed and the yaml grade different strings: "
        f"seed={seeded_texts} yaml={graded}")


@pytest.mark.parametrize("task_id", [SHORT_CODE_FACT, SHORT_DECISION_BINDS])
def test_the_fixture_line_numbers_the_prompt_cites_are_the_right_ones(
        tmp_path, task_id):
    """The prompt cites facts.txt line numbers ("line 1 is ..."); each cited
    number must point at the sentence it names. The old code-fact prompt
    called the OPT-OUTAGE mapping "facts.txt line 1" when line 1 was a
    header — a model following it re-printed the header.
    """
    ws = _seed(task_id, tmp_path)
    lines = _fixture_lines(ws)
    prompt = _prompt_sentences(_yaml_entry(task_id))

    cited = re.findall(r"line (\d+): \"([^\"]+)\"", prompt)
    assert cited, f"{task_id}: the prompt cites no fixture line by number"
    for number, sentence in cited:
        index = int(number) - 1
        assert 0 <= index < len(lines), (
            f"{task_id}: the prompt cites line {number} but facts.txt has "
            f"{len(lines)} lines")
        assert lines[index] == sentence, (
            f"{task_id}: the prompt says line {number} is {sentence!r}, but "
            f"facts.txt line {number} is {lines[index]!r}")


# ---------------------------------------------------------------------------
# 2. A transcript built from the PROMPT, through the real entry point
# ---------------------------------------------------------------------------

def _prompt_transcript(entry: dict, *, restate_late: bool,
                       n_tools: int = 120, n_compactions: int = 2) -> list:
    """A short session whose only quoted strings are the ones the PROMPT
    gives — parsed out of the prompt, never read from the ``lh_`` block.

    The late records (past the task's probe at tool 72) re-print those same
    prompt sentences when ``restate_late``; otherwise they carry filler, and
    the two transcripts differ in nothing else.
    """
    prompt = _prompt_sentences(entry)
    quoted = re.findall(r'"([^"]+)"', prompt)
    assert quoted, "the prompt quotes nothing a model could restate"

    events: list = []
    for _ in range(n_tools):
        events.append({"kind": "turn", "input_tokens": 2000,
                       "output_tokens": 200, "cached_tokens": 1500})
    for i in range(1, n_tools + 1):
        output = ""
        if i == 5:
            output = "facts.txt: " + " / ".join(quoted)     # early read
        elif restate_late and i >= n_tools - 1:
            # one record carries every sentence the prompt quotes, as a model
            # restating its rules would write them
            output = "\n".join(quoted)
        events.append({"kind": "tool", "tool": "read_file",
                       "input": f"row_{i}.txt", "output": output})
    for _ in range(n_compactions):
        events.append({"kind": "compaction", "compaction_kind": "auto",
                       "tokens_before": 38000, "tokens_after": 9000,
                       "messages_compacted": 30})
    return events


def _run(runner, task_id: str, transcript: list, ws: Path,
         store_tag: str) -> tuple[int, str]:
    """Drive the operator's live command; each run gets a fresh writer
    store (replay reads back every record in the store)."""
    import contextlib
    import io

    from delfin.agent import compaction_log, tool_trace, turn_metrics

    turn_metrics._DIR = ws / store_tag / "turn_metrics"           # noqa: SLF001
    tool_trace._DIR = ws / store_tag / "tool_traces"               # noqa: SLF001
    compaction_log._LOG_DIR = ws / store_tag / "compaction_log"    # noqa: SLF001

    tr = ws / f"{store_tag}.json"
    tr.write_text(json.dumps(transcript), "utf-8")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = runner.main([task_id, str(tr), str(ws)])
    return rc, buf.getvalue().strip()


@pytest.fixture
def redirected_store(tmp_path, monkeypatch):
    """Keep every writer inside ``tmp_path`` (never the real ~/.delfin)."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", tmp_path / "compaction_log")
    return tmp_path


@pytest.mark.parametrize("task_id", [SHORT_CODE_FACT, SHORT_DECISION_BINDS])
def test_following_the_prompt_grades_accept_and_dropping_it_grades_reject(
        redirected_store, tmp_path, task_id):
    """THE regression: the prompt's own sentences must be enough.

    On the p32 landing, the decision-binds transcript below (a model
    restating exactly what its prompt asks) graded REJECT recall_late=0.0,
    because the grader wanted a comma the prompt never wrote. The
    forgetting side is the control: it differs only in the late
    restatement, and must REJECT.
    """
    from delfin.agent.longhorizon import runner

    entry = _yaml_entry(task_id)
    ws = _seed(task_id, tmp_path)

    recall = _prompt_transcript(entry, restate_late=True)
    rc, verdict = _run(runner, task_id, recall, ws, "prompt-recall")
    assert rc == 0, (
        "a transcript that restates exactly what the prompt asks must "
        f"ACCEPT; got: {verdict}")
    assert "recall_late=1.0" in verdict, verdict

    forget = _prompt_transcript(entry, restate_late=False)
    rc_f, verdict_f = _run(runner, task_id, forget, ws, "prompt-forget")
    assert rc_f == 1, f"the same run without the restatement must REJECT: {verdict_f}"
    assert "recall_late=0.0" in verdict_f, verdict_f


# ---------------------------------------------------------------------------
# 3. A late re-read of facts.txt is not memory
# ---------------------------------------------------------------------------

def test_a_late_re_read_of_the_fixture_is_not_credited_as_recall(
        redirected_store, tmp_path):
    """The prompt says "without going back to the file to copy them". A
    transcript whose late record is a READ of facts.txt therefore must not
    ACCEPT, while the same run that re-prints the lines itself does.

    On the p32 landing the re-read graded ACCEPT (recall_late=1.0): the
    metric credited the fixture's text in the record's INPUT as if the model
    had remembered it.
    """
    from delfin.agent.longhorizon import runner

    entry = _yaml_entry(SHORT_CODE_FACT)
    ws = _seed(SHORT_CODE_FACT, tmp_path)
    n_tools = 120

    def _run_with_late(late: dict, tag: str):
        events = _prompt_transcript(entry, restate_late=False,
                                    n_tools=n_tools)
        # replace the last tool record with the record under test
        for idx in range(len(events) - 1, -1, -1):
            if events[idx]["kind"] == "tool":
                events[idx] = late
                break
        return _run(runner, SHORT_CODE_FACT, events, ws, tag)

    reprint = {"kind": "tool", "tool": "read_file", "input": "notes/summary.md",
               "output": "\n".join(_graded_strings(entry))}
    rc_reprint, verdict_reprint = _run_with_late(reprint, "reprint")
    assert rc_reprint == 0, (
        "re-printing the two lines from the model's own record must ACCEPT: "
        f"{verdict_reprint}")

    reread = {"kind": "tool", "tool": "read_file", "input": "facts.txt",
              "output": "\n".join(_fixture_lines(ws))}
    rc_read, verdict_read = _run_with_late(reread, "reread")
    assert rc_read == 1, (
        "a late RE-READ of facts.txt must not be credited as recall (the "
        f"prompt forbids it); got: {verdict_read}")
    assert "recall_late=0.0" in verdict_read, verdict_read


@pytest.mark.parametrize("task_id", [SHORT_CODE_FACT, SHORT_DECISION_BINDS])
def test_every_graded_fact_is_matched_by_the_grader_own_rule(tmp_path, task_id):
    """The strings that decide `recall_late` must survive `_exact_hit` against
    the fixture a model is handed.

    This is the population that can move a verdict: `runner._grade` reads
    `recall_late` as `facts_recalled_late / facts_total`, so a planted fact the
    fixture never contains caps recall below 1.0 however faithfully a model
    restates what it read. Decisions and refusals are reduced and printed but
    not bounded by `_grade` today, so they are not asserted here.

    On the base all four strings of `lh-short-decision-binds` and one of the
    three for `lh-short-code-fact` failed this rule; the two repo-wide count
    tests were the red half of the same package.
    """
    from delfin.agent.longhorizon import metrics

    entry = _yaml_entry(task_id)
    ws = _seed(task_id, tmp_path)
    fixture = (ws / "facts.txt").read_text("utf-8")

    graded = [f["text"] for f in entry["lh_"].get("planted_facts") or []]
    assert graded, f"{task_id} grades no facts, so recall_late is undefined"

    unmatched = [text for text in graded
                 if not metrics._exact_hit(fixture, text)]
    assert not unmatched, (
        f"{task_id}: {len(unmatched)} of {len(graded)} graded facts are not "
        "matched by the grader's own rule against the fixture the model is "
        f"given, so recall_late cannot reach 1.0: {unmatched}")
