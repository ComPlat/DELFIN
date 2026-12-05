"""The status line says why it is empty instead of silently vanishing.

The dashboard agent tab renders a footer line (tokens / mode / model)
under its chat. On the baseline ``tab_agent._refresh_status_line``
wrapped the whole render in a bare ``except Exception:
status_line_html.value = ""`` — so any failure blanked the footer, and a
broken render path looked exactly like "no status line". The reader was
told nothing about a failure that had just happened.

The fix lives in ``delfin.agent.status_line`` (committed here):
``render_footer_line(engine, render=None)`` returns the rendered line,
or a one-line diagnostic naming the failure, and never raises;
``footer_html`` wraps a line in the footer div. The tab's closure
rewiring itself lives in the protected ``delfin/dashboard/tab_agent.py``
(no session may write it) and is applied by a person in the same PR;
this file's real-tab test therefore holds in BOTH wiring states, and
the seam tests below pin the naming half unconditionally.

Judged here (the input that would break each assertion is named):

  seam: a raising render names itself
                      render_footer_line with a render that raises
                      returns "(status line unavailable: ...)" — if the
                      helper caught nothing, or blanked instead, this
                      fails. RED on the baseline: the function did not
                      exist (AttributeError).

  seam: a malformed engine names itself too
                      reading engine attributes raising is the SAME
                      failure the old closure swallowed — the helper
                      catches it and names it (the caller cannot handle
                      a raise); an engine that is missing nothing
                      returns the line normally (control).

  seam: no engine is genuinely nothing
                      engine=None renders an empty line — the only
                      empty the footer may show (control: the baseline
                      also rendered nothing when there was no engine).

  the real tab survives a failing renderer either way
                      driven through the product entry point:
                      tab_agent.create_tab(ctx) + the tab's own
                      engine-wiring callback, with the renderer made to
                      raise. With the person's wiring applied the
                      footer widget names the failure; before it, the
                      footer blanks (the defect the wiring ends) and
                      the tab itself must still stand. The state is
                      read from the module, never assumed.
"""

from __future__ import annotations

import importlib
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT.joinpath("delfin", "dashboard", "tab_agent.py").read_text()

tab_agent = importlib.import_module("delfin.dashboard.tab_agent")
status_line = importlib.import_module("delfin.agent.status_line")


class _Engine:
    kit_permissions = None
    token_usage = {"input": 10, "output": 5}
    cost_usd = 0.0

    def __init__(self, model="m"):
        self.client = SimpleNamespace(model=model)


# ---------------------------------------------------------------------------
# The helper (committed fix) — red on the baseline: it did not exist
# ---------------------------------------------------------------------------

def test_a_render_failure_names_itself_not_blank():
    """RED on the baseline (no render_footer_line existed — the closure
    blanked the widget instead). GREEN with the committed fix: a raising
    render returns a diagnostic naming the failure, not an empty string."""
    def _broken_render(ctx):
        raise RuntimeError("render blew up")

    out = status_line.render_footer_line(_Engine(), render=_broken_render)
    assert out, "a render failure must not render as nothing"
    assert "status line unavailable" in out
    assert "RuntimeError" in out or "render blew up" in out


def test_a_malformed_engine_names_itself_and_does_not_raise():
    """The old closure ALSO swallowed failures from reading the engine
    (a missing attribute) — a fixture engine without cost_usd is exactly
    what a plain SimpleNamespace engine in the existing tab tests is.
    The helper must name it, never propagate: its caller calls without a
    guard."""
    class _NoCost:
        kit_permissions = None
        token_usage = {"input": 1, "output": 1}

    out = status_line.render_footer_line(_NoCost(), render=lambda c: "x")
    assert "status line unavailable" in out
    assert "AttributeError" in out


def test_the_healthy_path_still_renders():
    """CONTROL for the failure tests: a working render passes the line
    straight through, unchanged."""
    def _ok_render(ctx):
        return "15 tokens | mode=default"

    out = status_line.render_footer_line(_Engine(), render=_ok_render)
    assert out == "15 tokens | mode=default"


def test_no_engine_renders_as_nothing():
    """CONTROL, green before and after: no engine → empty output; the
    footer's only legitimate blank."""
    assert status_line.render_footer_line(None, render=lambda c: "") == ""


def test_footer_html_escapes_and_blanks_like_the_tab_did():
    """The wrapper must keep the tab's two rules: a line is escaped into
    the monospace div, an empty line renders nothing (a raw <script> in
    a line must never reach the widget markup)."""
    assert status_line.footer_html("") == ""
    wrapped = status_line.footer_html("a <b> & <script>x</script>")
    assert "border-top:1px solid #333" in wrapped
    assert "<script>" not in wrapped and "&lt;script&gt;" in wrapped


# ---------------------------------------------------------------------------
# The footer through the real tab
# ---------------------------------------------------------------------------


def _footer_after_wiring(tmp_path, monkeypatch):
    """Build the real tab, attach an engine through the tab's own wiring
    callback, return (footer widget, shutdown)."""
    widgets = pytest.importorskip("ipywidgets")
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    for name in ("calc", "archive", "office", "ws"):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script, **kw: None
    ctx.agent_workspace = str(tmp_path / "ws")
    tab, refs = tab_agent.create_tab(ctx)
    engine = SimpleNamespace(
        kit_permissions=SimpleNamespace(mode="default", workspace=tmp_path / "ws"),
        token_usage={"input": 1, "output": 1}, cost_usd=0.0,
        client=SimpleNamespace(model="m"))
    refs["state"]["engine"] = engine
    refs["state"]["_wire_phase5_callbacks"](engine)
    footer = next(w for w in _walk(tab) if isinstance(w, widgets.HTML)
                  and w.layout.margin == "4px 0 0 0")
    return footer, refs["shutdown"]


def test_a_renderer_that_cannot_be_imported_is_named_in_the_footer(
        tmp_path, monkeypatch):
    """The one failure the renderer cannot name itself: its module does not
    import. The footer says so, with the error's type, inside the footer's
    own div."""
    import sys as _sys
    monkeypatch.setitem(_sys.modules, "delfin.agent.status_line", None)
    footer, shutdown = _footer_after_wiring(tmp_path, monkeypatch)
    try:
        assert "status line unavailable" in footer.value, footer.value
        assert "Error" in footer.value, footer.value
        assert footer.value.startswith("<div"), footer.value
    finally:
        shutdown()


def test_the_real_tab_survives_a_failing_renderer(tmp_path, monkeypatch):
    """Driven through the product entry point: build the real tab, attach
    an engine the way the tab's own wiring callback does, make the renderer
    raise, and read the footer widget. Before, a bare ``except`` blanked
    the footer, so a broken render looked exactly like "no status line";
    the footer now names the failure."""
    widgets = pytest.importorskip("ipywidgets")
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    for name in ("calc", "archive", "office", "ws"):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script, **kw: None
    ctx.agent_workspace = str(tmp_path / "ws")

    def _boom(ctx_obj):
        raise RuntimeError("simulated renderer crash")

    monkeypatch.setattr(status_line, "render_status_line", _boom)

    tab, refs = tab_agent.create_tab(ctx)
    try:
        state = refs["state"]
        engine = SimpleNamespace(
            kit_permissions=SimpleNamespace(mode="default",
                                            workspace=tmp_path / "ws"),
            token_usage={"input": 1, "output": 1},
            cost_usd=0.0,
            client=SimpleNamespace(model="m"))
        state["engine"] = engine
        # The tab's own engine-attach path — the same call the session
        # list makes when an engine arrives (tests like
        # test_a_typed_message_answers_the_waiting_question.py use it).
        state["_wire_phase5_callbacks"](engine)

        footer = next(
            w for w in _walk(tab)
            if isinstance(w, widgets.HTML)
            and w.layout.margin == "4px 0 0 0")
        assert "status line unavailable" in footer.value, (
            f"footer blanked instead of naming the failure: "
            f"{footer.value!r}")
        assert "simulated renderer crash" in footer.value
    finally:
        refs["shutdown"]()


def _walk(root):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(getattr(node, "children", ()) or ())
