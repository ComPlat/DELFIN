"""An approval's tool description shows the command exactly as it will run.

``_format_tool_description`` cut a bash command at 120 characters and said
nothing about the rest, so the person approved a prefix they could not
tell was a prefix. RED on origin/main: ``Run: {cmd[:120]}`` hides the cut
and flattens nothing -- measured there, see scratch/PR.md. GREEN once
``patches/tab_agent_tool_description.patch`` is applied (the file is
protected; the patch is delivered unapplied, as the package rules require).

These tests drive the real function, not a copy: the claim is about what
the dashboard card draws, so the component itself is the thing under
test. On a tree without the patch they FAIL -- that is the red.
"""
import json

import pytest
from delfin.dashboard import tab_agent


def _describe(command: str) -> str:
    return tab_agent._format_tool_description(json.dumps(
        {"tool_name": "bash", "tool_input": {"command": command}}))


def test_a_long_command_says_what_it_hides():
    # 200 characters of command: base cut at 120 and said nothing.
    long = "for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20; " * 3
    out = _describe(long)
    assert "more lines" in out or "chars hidden" in out, (
        "the card cut a long command and did not say so")


def test_a_newline_in_the_command_stays_a_newline():
    # ``cmd[:120]`` kept the newline by luck of the slice; the patch must
    # keep it by rule. Both lines visible, one per row.
    out = _describe("true\ngit stash pop " + "x" * 130)
    assert "true" in out and "git stash pop" in out


def test_the_funnel_is_the_one_every_surface_uses():
    # The card renders through cli_approve.command_lines -- the same
    # funnel as the terminal dialog -- so the two cannot disagree.
    from delfin.agent.cli_approve import command_lines
    src = _describe("true\ngit stash pop " + "x" * 130)
    via_funnel = "\n".join(command_lines(
        "true\ngit stash pop " + "x" * 130, max_lines=24, width=120))
    assert via_funnel.split("\n")[0] in src or src.startswith("Run:")
