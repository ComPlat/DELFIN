"""A broken status line's diagnostic stays small, honest, and never raises.

``render_footer_line`` names every failure it catches -- but measured on
the base through the function itself:

* an exception whose ``__str__`` raises escapes the f-string in the
  handler: the footer call itself raises TypeError("exceptions must be
  classes or instances...") -- the helper written to never raise DOES
  raise, and it names the wrong error (the TypeError from str(), not
  the original).
* a 5 kB multi-line message is interpolated whole: the "short one-line
  diagnostic" the docstring promises arrives as 5053 characters with
  embedded newlines, which the footer div renders across the tab.
* a configured TEMPLATE that legitimately expands to nothing --
  ``{branch}`` outside a git repository -- is reported as "the
  configured statusLine produced no output". Nothing failed; the
  template simply has nothing to show. The diagnostic is a lie, and it
  trains the user to ignore the one the footer tells the truth about.

The fix: str() the exception inside its own try (falling back to the
type name), collapse whitespace and cap the line at 240 characters, and
treat an empty TEMPLATE render as a legitimate empty (a configured
COMMAND that produced nothing still names itself -- that sibling
contract is pinned by test_a_configured_status_line_that_produces_
nothing_says_so.py and stays untouched). The docstring is corrected to
what the code does.

The seam argument (``render``) is the tab's own test seam: the real tab
calls through it via the shipped wiring patch; the helper contract is
what both the tab and the tests consume.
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


class _NastyExc(Exception):
    """An exception whose __str__ raises -- a real hazard: __str__ runs
    arbitrary code (a lazy attribute read, a formatting bug)."""

    def __str__(self):  # pragma: no cover - raises on purpose
        raise RuntimeError("str() exploded")


def _home_with_statusline(d: str, spec) -> Path:
    home = Path(d) / "home"
    (home / ".delfin").mkdir(parents=True)
    (home / ".delfin" / "settings.json").write_text(
        json.dumps({"statusLine": spec}))
    return home


def test_an_exception_with_a_broken_str_is_still_reported():
    """RED on the base: render_footer_line RAISES TypeError from the
    f-string in its own handler -- the never-raise contract breaks, and
    the original failure is lost. Green after: a one-line diagnostic
    naming the original type."""
    def _boom(ctx):
        raise _NastyExc()

    out = SL.render_footer_line(_Engine(), render=_boom)
    assert "status line unavailable" in out, out
    assert "_NastyExc" in out, (
        f"the diagnostic lost the original error type: {out!r}")


def test_a_giant_diagnostic_is_capped_and_single_line():
    """RED on the base: 5053 characters with newlines. Green after: at
    most 240, one line. The input that falsifies it: any returned
    diagnostic longer than 240 chars or containing a newline."""
    def _huge(ctx):
        raise ValueError(("E" * 5000) + "\nsecond line")

    out = SL.render_footer_line(_Engine(), render=_huge)
    assert "status line unavailable" in out, out
    assert len(out) <= 240, f"diagnostic is {len(out)} chars"
    assert "\n" not in out, "diagnostic spans lines"


def test_a_template_that_legitimately_renders_empty_is_not_a_failure():
    """RED on the base: ``{branch}`` outside a git repository expands to
    nothing -- nothing failed -- yet the footer claims the configured
    statusLine 'produced no output', which is the wording reserved for
    a real failure. Green after: an empty template render is a
    legitimate empty line. A configured COMMAND that produces nothing
    must STILL name itself (the sibling file pins that)."""
    with tempfile.TemporaryDirectory() as d:
        home = _home_with_statusline(d, {"template": "{branch}"})
        ws = Path(d) / "not-a-repo"
        ws.mkdir()
        with m.patch.object(SL.Path, "home", classmethod(lambda cls: home)):
            eng = _Engine()
            eng.kit_permissions = SimpleNamespace(mode="default",
                                                  workspace=ws)
            out = SL.render_footer_line(eng)
        assert "produced no output" not in out, (
            f"a legitimately-empty template reported a failure: {out!r}")
        assert out == "", f"empty template should render empty: {out!r}"


def test_a_configured_command_that_prints_nothing_still_names_itself():
    """CONTROL, green on the base and after (the sibling file's pinned
    contract): a configured COMMAND that produces nothing IS a failure
    display and keeps its diagnostic. If the template fix over-reached
    and silenced commands too, this fails."""
    with tempfile.TemporaryDirectory() as d:
        home = _home_with_statusline(d, {"command": "exit 1"})
        with m.patch.object(SL.Path, "home", classmethod(lambda cls: home)):
            out = SL.render_footer_line(_Engine())
        assert "status line unavailable" in out, out
        assert "configured statusLine produced no output" in out


def test_the_default_render_still_produces_a_line():
    """CONTROL, green on the base and after: nothing configured, no
    engine failure -- the built-in line renders. The footer is not a
    blank-everything machine."""
    with tempfile.TemporaryDirectory() as d:
        home = Path(d) / "home"
        (home / ".delfin").mkdir(parents=True)   # no statusLine key
        with m.patch.object(SL.Path, "home", classmethod(lambda cls: home)):
            out = SL.render_footer_line(_Engine())
        assert "tokens" in out and "mode=" in out, out
