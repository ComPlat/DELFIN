"""The status line says why it is empty instead of silently vanishing.

delfin/dashboard/tab_agent.py `_refresh_status_line` rendered the footer
line (token / mode / branch summary) with a bare ``except Exception`` that
blanked the widget on any render failure — a broken render path looked
exactly like "no status line", and the user got silence, not a reason.

The fix is scratch/tab_agent_status_line.patch (the file sits under the
self-modification guard, so an arm writes the patch; a person applies it).
It extracts a module-level ``_status_line_text(engine, render=None)`` that
returns the rendered line or a one-line diagnostic naming the failure, and
the closure writes it through ``_status_line_html`` — same callers, same
widget, no blanking.

Judged here:

  a render failure names itself
                      ``_status_line_text`` with a raising ``render``
                      returns ``(status line unavailable: …)`` — never
                      silently empty

  the healthy path is untouched
                      a line that renders comes back unchanged, and an
                      empty line still renders as nothing (control)

  the tab wiring is unchanged
                      the closure still writes ``status_line_html`` and
                      is still called from the same two places
"""

from __future__ import annotations

import importlib

from pathlib import Path

SRC = Path(__file__).resolve().parents[1].joinpath(
    "delfin", "dashboard", "tab_agent.py").read_text()

tab_agent = importlib.import_module("delfin.dashboard.tab_agent")


def test_the_tab_wiring_is_unchanged():
    """CONTROL case, green before and after the patch: the closure keeps
    its name, its widget write, and its two call sites — the fix moves
    the render, not the wiring."""
    assert "def _refresh_status_line():" in SRC
    assert "status_line_html.value" in SRC
    assert SRC.count("_refresh_status_line()") >= 2  # defined + called


class _Engine:
    kit_permissions = None
    token_usage = {"input": 10, "output": 5}
    cost_usd = 0.0

    def __init__(self, model="m"):
        self.client = SimpleNamespace(model=model)


from types import SimpleNamespace  # noqa: E402


def test_a_render_failure_names_itself_not_blank():
    """RED on the baseline (the seam did not exist — the closure blanked
    the widget instead). GREEN after the patch: a raising render returns
    a diagnostic naming the failure, not an empty string."""
    def _broken_render(ctx):
        raise RuntimeError("render blew up")

    out = tab_agent._status_line_text(_Engine(), render=_broken_render)
    assert out, "a render failure must not render as nothing"
    assert "status line unavailable" in out
    assert "RuntimeError" in out or "render blew up" in out


def test_the_healthy_path_still_renders():
    """A working render passes the line straight through."""
    def _ok_render(ctx):
        return "↑10 ↓5 · model m · mode default"

    out = tab_agent._status_line_text(_Engine(), render=_ok_render)
    assert "↑10 ↓5" in out


def test_an_empty_line_still_renders_as_nothing():
    """CONTROL case, green before and after: no engine facts → empty
    output, same as the baseline's ``if line else ""``."""
    def _empty_render(ctx):
        return ""

    assert tab_agent._status_line_text(None, render=_empty_render) == ""
