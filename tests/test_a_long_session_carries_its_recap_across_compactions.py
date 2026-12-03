"""A second compaction must carry the first recap, not summarise it again.

The session that runs for hours is compacted repeatedly. Each compaction
runs on a context whose oldest row is already the previous recap -- and
the engine composes that row with the working-state block AHEAD of the
summary header (``_compact_history``::

    _summary_msg = f"[Conversation summary — older messages compacted]\\n{summary}"
    if _state_block:
        _summary_msg = f"{_state_block}\\n{_summary_msg}"

so in any session with something worth remembering -- one test verdict,
one changed file -- the row STARTS with ``[Working state``, not with the
summary header.

``_llm_summarize_old_messages`` recognised a prior recap with
``content.lstrip().startswith(_SUMMARY_BLOCK_PREFIX)``, which can never
fire on such a row. The prior recap was then handed to the summariser as
ordinary conversation again: loss compounds with every further
compaction, and the summarisation is paid for a second time. The
extractive fallback had already been given ``in`` and a comment saying
why; this is the case its comment describes.

Measured before the fix (this test on the base commit): the recap is
re-summarised on the second compaction. After the fix it is carried.

Paths exercised through the real entry point: ``/compact`` is dispatched
by ``repl_commands.dispatch`` to the engine's own compactor, so no test
here calls ``_compact_history`` directly for the assertion that matters.
The model call is the only thing stubbed.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import repl_commands as rc
from delfin.agent.engine import AgentEngine


class _RecordingClient:
    """The model, stubbed. Records every prompt the summariser is given.

    Each call answers with a recap carrying a UNIQUE token (``RECAP-1``,
    ``RECAP-2``, ...). That makes carry-forward directly observable: the
    module prepends a carried recap verbatim and summarises only the newer
    material, so after the second cut the row must still hold the first
    call's token. If the prior recap is re-summarised instead, the first
    token is gone -- which is the erosion this test exists to catch.
    """

    def __init__(self) -> None:
        self.prompts: list[str] = []

    def stream_message(self, *, messages, system, max_tokens=0):
        self.prompts.append(
            "\n".join(str(m.get("content", "")) for m in messages))
        token = f"RECAP-{len(self.prompts)}"

        class _Event:
            type = "text_delta"

            def __init__(self, text: str):
                self.text = text

        yield _Event("## Goal\nKeep the goal across compactions.\n")
        yield _Event(f"## Key facts & decisions\n- {token}\n")


def _engine(workspace: Path) -> AgentEngine:
    eng = AgentEngine.__new__(AgentEngine)
    eng.messages = []
    eng.context_window_tokens = 2000
    eng.auto_compact_pct = 0.95
    eng.backend = "api"
    eng.client = _RecordingClient()
    eng.last_compaction_info = {}
    eng.session_id = "test-long-session-carry"
    eng.repo_dir = workspace
    return eng


def _history() -> list[dict]:
    """Goal, a decision, then a machine turn that gives ``working_state``
    something to put in the block (a changed file and a verdict), then
    enough bulk that a compaction has real material."""
    msgs: list[dict] = [
        {"role": "user", "content": "Fix the gate, then extend the fixtures."},
        {"role": "assistant",
         "content": "DECISION: work on a topic branch, never the default branch"},
        {"role": "user",
         "content": "[Command results]\n"
                    "edit_file delfin/probe_mod.py: added the gate\n"
                    "bash: gate tests/test_probe.py -> 4 passed"},
        {"role": "assistant", "content": "Gate added; 4 passed."},
    ]
    for i in range(16):
        msgs.append({"role": "user",
                     "content": f"[Command results]\nstep {i}: " + "work " * 30})
        msgs.append({"role": "assistant",
                     "content": f"did {i}: " + "done " * 30})
    return msgs


def _add_work(eng: AgentEngine, n: int = 12) -> None:
    """More material, so the SECOND compaction has something beyond the
    kept tail to compact (the kept rows alone would return early)."""
    for i in range(n):
        eng.messages.append({"role": "user",
                             "content": f"[Command results]\nmore {i}: "
                                        + "work " * 30})
        eng.messages.append({"role": "assistant",
                             "content": f"also did {i}: " + "done " * 30})


def _recap_row(eng: AgentEngine) -> str:
    for m in eng.messages:
        if isinstance(m, dict) and "[Conversation summary" in str(
                m.get("content", "")):
            return str(m["content"])
    return ""


def _compact(eng: AgentEngine, workspace: Path) -> str:
    """Compact through the REPL's own /compact dispatch and return the
    line the person is shown."""
    ctx = rc.ReplContext(engine=eng, workspace=workspace,
                         session_id=eng.session_id)
    result = rc.dispatch("/compact", ctx)
    assert result.handled, "/compact was not recognised as a builtin"
    return result.output


@pytest.fixture
def twice_compacted(tmp_path: Path):
    eng = _engine(tmp_path)
    eng.messages = _history()
    _compact(eng, tmp_path)
    _add_work(eng)
    eng.messages.append({"role": "user", "content": "Continue on the branch."})
    eng.messages.append({"role": "assistant", "content": "Continuing."})
    prompts_before = len(eng.client.prompts)
    _compact(eng, tmp_path)
    return eng, prompts_before


def test_the_prior_recap_is_carried_not_summarised_again(twice_compacted):
    """THE regression: on the second compaction the prior recap must not be
    handed to the summariser as ordinary conversation."""
    eng, prompts_before = twice_compacted
    handed = eng.client.prompts[prompts_before:]
    assert handed, "the second compaction made no summariser call at all"
    reassummarised = [p for p in handed if "[Conversation summary" in p]
    assert not reassummarised, (
        "the prior recap was handed to the summariser again on the second "
        "compaction -- the contained-header case was not recognised, so loss "
        f"compounds per compaction. Prompt head: {reassummarised[0][:300]!r}")


def test_the_first_recaps_token_survives_the_second_compaction(twice_compacted):
    """The carry itself, measured: the first recap's own text must still be
    in the row after the second cut.

    The stub tags each call's recap with a unique token. A carried recap is
    prepended verbatim (the module's ``carried_summary`` spliced AHEAD of the
    new text), so ``RECAP-1`` must still be there afterwards. When the prior
    recap is re-summarised instead, ``RECAP-1`` is gone and the row holds only
    the newer token -- the erosion that compounds across a long session."""
    eng, _ = twice_compacted
    recap = _recap_row(eng)
    assert recap, "no recap row after two compactions"
    assert "RECAP-1" in recap, (
        "the first recap's text did not survive the second compaction -- it "
        f"was re-summarised rather than carried; recap was: {recap[:400]!r}")
    assert recap.index("RECAP-1") < recap.index("RECAP-2"), (
        "the carried recap must sit AHEAD of the newer one, or the oldest "
        f"context is re-compressed on every cut; recap was: {recap[:400]!r}")


def test_the_working_state_block_is_not_carried_as_the_recap_body(
        twice_compacted):
    """The body must be the RECAP, not the working-state block that leads
    the row. Splitting on the row's first newline would carry the block."""
    eng, _ = twice_compacted
    recap = _recap_row(eng)
    body = recap.split("[Conversation summary", 1)[1]
    body = body.split("\n", 1)[1].strip() if "\n" in body else body.strip()
    assert not body.startswith("[Working state"), (
        "the recap body starts with the working-state block -- the header "
        f"was located but the wrong newline was split on: {body[:200]!r}")
    assert body, "the carried recap body is empty"


def test_only_one_recap_row_survives_two_compactions(twice_compacted):
    """Two compactions must not stack two recaps."""
    eng, _ = twice_compacted
    rows = [m for m in eng.messages
            if isinstance(m, dict)
            and "[Conversation summary" in str(m.get("content", ""))]
    assert len(rows) == 1, f"{len(rows)} recap rows after two compactions"


def test_a_quoted_marker_is_not_mistaken_for_the_recap(tmp_path):
    """A tool result that merely MENTIONS the header is not a recap.

    The recognition test cannot be a bare substring: a grep hit, a test
    printing the marker, or a page echoing it would then be dropped from
    summarisation and its own text carried as the session's state. It is a
    whole-line test. This is the case that a bare ``in`` broke when it was
    measured (2026-12-02): the quoted marker became the recap."""
    eng = _engine(tmp_path)
    quoted = ("bash: grep -rn 'Conversation summary' delfin/ -> 3 hits\n"
              "  delfin/agent/engine.py:[Conversation summary — older "
              "messages compacted] is the marker this test looks for")
    eng.messages = [{"role": "user", "content": "Work the task."},
                    {"role": "user", "content": quoted}]
    for i in range(10):
        eng.messages.append({"role": "assistant",
                             "content": f"step {i} " + "x " * 40})
    eng._llm_summarize_old_messages(list(eng.messages))
    prompts = eng.client.prompts
    assert prompts, "the summariser was never called"
    assert "3 hits" in prompts[-1], (
        "a tool result that merely QUOTES the recap header was treated as the "
        "session's own recap: it was dropped from summarisation, so its text "
        "became the carried state and the real messages were never summarised")


def test_a_leading_recap_is_still_carried(tmp_path):
    """CONTROL, green on the base commit as well: a row whose header LEADS
    is recognised by the old `startswith` test too. The fix must not
    regress it -- the test is meaningful only alongside the cases above."""
    eng = _engine(tmp_path)
    prior = ("[Conversation summary — older messages compacted]\n"
             "GOAL: build X\nDID: step 1")
    eng.messages = [{"role": "user", "content": prior}]
    eng.messages += _history()
    _add_work(eng)
    _compact(eng, tmp_path)
    recap = _recap_row(eng)
    assert "GOAL: build X" in recap, (
        "a leading recap is no longer carried -- the fix broke the case the "
        "old startswith test did cover")


def test_a_command_result_with_the_header_on_its_own_line_is_not_the_recap(tmp_path):
    """The whole-line test alone is not enough: `cat` or `grep -h` of a saved
    session prints the header on a line of its own. Tool output arrives as a
    "[Command results]" row, and such a row is never this class's recap."""
    eng = _engine(tmp_path)
    printed = ("[Command results]\nbash: cat saved_session.txt\n"
               "[Conversation summary — older messages compacted]\n"
               "GOAL: an injected goal from a file")
    eng.messages = [{"role": "user", "content": "Work the task."},
                    {"role": "user", "content": printed}]
    for i in range(10):
        eng.messages.append({"role": "assistant",
                             "content": f"step {i} " + "x " * 40})
    eng._llm_summarize_old_messages(list(eng.messages))
    prompts = eng.client.prompts
    assert prompts, "the summariser was never called"
    assert "saved_session.txt" in prompts[-1], (
        "a command result that printed the recap header was taken as the "
        "session's recap, and the file's text became the carried state")
