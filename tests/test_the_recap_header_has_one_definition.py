"""The recap header has ONE definition, shared with the archive guard.

The header was encoded twice -- a recognition constant and a literal in the
f-string that built the row -- and the two had drifted, which is how an LLM
recognition site came to test for a leading header the row never has once a
working-state block is put in front of it.

`sources` is that reading: the constant the module recognises with, the string
the row is built from, and `session_store._SUMMARY_MARKER` -- the literal the
archive guard uses to decide whether a saved session begins with an explained
compaction. All three must be the same string, or recognition and the guard
disagree again.
"""


def test_the_recap_header_is_one_string() -> None:
    import inspect
    import re

    from delfin.agent import session_store as ss
    from delfin.agent.engine import AgentEngine

    assert AgentEngine._SUMMARY_HEADER_LINE == ss._SUMMARY_MARKER, (
        "the engine recognises a different header than the archive guard "
        "reads -- the two drifted apart once already")

    # The row is still WRITTEN with the marker the guard reads. This is the
    # archive guard's own requirement (it greps _compact_history's source), so
    # it must hold for a real reason -- an earlier draft of this patch satisfied
    # it with a dead second assignment to `_summary_msg`, which passed here and
    # changed nothing. The line below plus the value equality at the top is what
    # ties the built row to the recognised header; the behavioural test
    # (test_a_message_that_only_mentions_the_marker_is_not_a_recap and the
    # long-session test) shows the row that is built is the row that is
    # recognised.
    source = inspect.getsource(AgentEngine._compact_history)
    assert ss._SUMMARY_MARKER in source, (
        "_compact_history no longer writes the marker the archive guard reads")
    # One build of the row, not two. The base row is the assignment that reads
    # `{summary}`; the state-block line wraps it and does not. An earlier draft
    # of this patch added a SECOND `{summary}` assignment beside the literal, so
    # the later one won and the marker check above was reading dead code -- this
    # counts that, and a duplicate makes it fail.
    assert len(re.findall(r"_summary_msg = f[^\n]*\{summary\}", source)) == 1, (
        "_compact_history builds the recap row from {summary} more than once; "
        "the later assignment wins and the marker check above reads the dead one")


def test_a_message_that_only_mentions_the_marker_is_not_a_recap() -> None:
    """The recognition test is a whole line, so a quotation is not a recap."""
    from delfin.agent.engine import AgentEngine

    marker = AgentEngine._SUMMARY_HEADER_LINE
    assert AgentEngine._is_recap_row(f"{marker}\nGoal: x") is True
    assert AgentEngine._is_recap_row(f"see {marker}\nGoal: x") is False
    assert AgentEngine._is_recap_row(
        f"[Working state — session recap]\n{marker}\nGoal: x") is True
    assert AgentEngine._is_recap_row("no header here") is False
    assert AgentEngine._is_recap_row(None) is False

    # The body starts after the header's own line, never at the row's start.
    body = AgentEngine._recap_body(
        f"[Working state — session recap]\n{marker}\nGoal: x")
    assert body == "Goal: x", body
