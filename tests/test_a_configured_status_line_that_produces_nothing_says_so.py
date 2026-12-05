"""A configured status line that produces nothing must say so, not blank.

The dashboard footer fix (render_footer_line) named every failure that
RAISED. But the realistic failure of a user-configured status line does
not raise: `render_status_line` contracts to return "" when the user's
statusLine command fails or its workspace vanished (pinned by
tests/test_phase4e_polish.py — a contract the TUI depends on too), and
the footer helper passed that "" straight through as "nothing to show".
So on the most common broken path the footer still went blank: the same
lie by omission the first fix set out to end, reached by a different
door.

The distinction the footer must make — and these tests pin — is not
"empty" vs "not empty" but "nothing configured" vs "configured, produced
nothing":

  red 1: user settings configure a statusLine command that exits 1 and
         prints nothing -> the footer must name it, not blank. If the
         footer still returned "", this fails. RED on the commit before
         this fix, where render_footer_line returned `line or ""`.
  red 2: a configured command whose workspace has since vanished (the
         FileNotFoundError path) -> same, must name it.
  green control: NO statusLine configured and the seam returns "" ->
         the footer stays empty, before and after. This is the input
         that keeps the fix from over-reaching: if the helper named
         EVERY empty line, this control would fail.
  green control: engine None -> empty, unchanged.
"""

from __future__ import annotations

import json
import tempfile
import unittest.mock as m
from pathlib import Path
from types import SimpleNamespace

from delfin.agent import status_line as SL


class _Engine:
    kit_permissions = None
    token_usage = {"input": 1, "output": 1}
    cost_usd = 0.0

    def __init__(self):
        self.client = SimpleNamespace(model="m")


def _home_with_statusline(d: str, spec) -> Path:
    home = Path(d) / "home"
    (home / ".delfin").mkdir(parents=True)
    (home / ".delfin" / "settings.json").write_text(
        json.dumps({"statusLine": spec}))
    return home


def test_a_failing_configured_command_names_itself():
    """RED before the fix: render_status_line correctly returns "" for a
    failing user command (its pinned contract), and the footer passed the
    blank through. A status line IS configured, so the blank is a
    display of a failure, and the footer must say so."""
    with tempfile.TemporaryDirectory() as d:
        home = _home_with_statusline(d, {"command": "exit 1"})
        with m.patch.object(SL.Path, "home", classmethod(lambda cls: home)):
            out = SL.render_footer_line(_Engine())
        assert "status line unavailable" in out, (
            f"a configured status line that produced nothing rendered as "
            f"{out!r} — the silent blank the footer must never show")
        assert "configured statusLine produced no output" in out


def test_a_configured_command_with_a_vanished_workspace_names_itself():
    """The phase4e test pins render_status_line itself not to raise here;
    the footer still must not blank — the workspace the line was meant
    to describe is gone, which is exactly what a reader needs to know.
    The engine's workspace must be the vanished directory: with no
    workspace the command runs fine and a line is genuinely produced."""
    with tempfile.TemporaryDirectory() as d:
        home = _home_with_statusline(d, {"command": "echo CUSTOM"})
        with m.patch.object(SL.Path, "home", classmethod(lambda cls: home)):
            eng = _Engine()
            eng.kit_permissions = SimpleNamespace(
                mode="default", workspace=Path(d) / "gone")
            out = SL.render_footer_line(eng)
        assert "status line unavailable" in out, (
            f"{out!r} — a configured line whose run failed rendered blank")


def test_no_configured_line_still_renders_as_nothing():
    """CONTROL, green before and after: with nothing configured and the
    render seam returning "", there genuinely is nothing to show — the
    footer stays empty. If the fix named every empty line, this fails."""
    with tempfile.TemporaryDirectory() as d:
        home = Path(d) / "home"
        (home / ".delfin").mkdir(parents=True)   # no statusLine key
        with m.patch.object(SL.Path, "home", classmethod(lambda cls: home)):
            out = SL.render_footer_line(_Engine(), render=lambda c: "")
        assert out == ""


def test_no_engine_renders_as_nothing():
    """CONTROL, green before and after: engine None is nothing to show."""
    assert SL.render_footer_line(None, render=lambda c: "") == ""
