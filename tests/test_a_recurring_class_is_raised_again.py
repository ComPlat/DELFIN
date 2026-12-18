"""A containment class that comes back is raised again; a trace that cannot
be written says so.

Input: the two surfaces item 25 of the 2026-12-12 audit names.

* ``security_events._ALERTED`` held one entry per ``(kind, tool)`` for the
  LIFE of the process, cleared only by ``clear()``. A recurring incident --
  the same refusal met again after the first one was seen -- reached the
  containment panel and never the durable attention inbox, which is the
  surface a user who is not at the screen reads.
* ``tool_trace.record`` ended in a bare ``except Exception: pass``. A session
  whose trace file cannot be written has no record of what it did, and that
  was indistinguishable from a turn that called no tool.

Output: one assertion per half, driven through the component the claim is
about -- ``security_events.record`` as the gate calls it, and a trace write
whose destination is genuinely unwritable -- plus a CONTROL case for each,
which passes on the base too: a loop inside the window still floods nothing,
and a healthy trace still writes.

The clock is moved through ``security_events._now`` (the module's own seam),
never by sleeping: this file must cost the same on every machine.

Run: python -m pytest tests/test_a_recurring_class_is_raised_again.py -q
"""

from __future__ import annotations

import pytest

import delfin.agent.attention as attention
import delfin.agent.notify as notify
from delfin.agent import security_events as SE
from delfin.agent import tool_trace as tt


@pytest.fixture(autouse=True)
def _isolated_inbox(tmp_path, monkeypatch):
    """A private ~ : the inbox and the trace store both hang off it."""
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr("pathlib.Path.home", lambda: home)
    monkeypatch.setattr(tt, "_DIR", home / ".delfin" / "tool_traces")
    # Out-of-band transports are muted: this file reads the inbox, not a
    # desktop notification (the pattern test_attention_unattended uses).
    monkeypatch.setattr(notify, "send_notification", lambda *a, **k: True)
    monkeypatch.setattr(
        notify, "send_remote_trigger",
        lambda *a, **k: notify.TriggerResult(sent=False, error="test"))
    SE.clear()
    yield home
    SE.clear()


def _titles() -> list[str]:
    return [ev["title"] for ev in attention.list_pending("security_alert")]


def _set_clock(monkeypatch, value: float) -> None:
    """Move the module's clock seam.

    ``raising=False``: on the base (which has no seam and no window) this
    installs an attribute nothing reads, so the test measures the base's
    own behaviour instead of dying on a missing attribute. A control then
    passes on both trees and a red test fails for its stated reason.
    """
    monkeypatch.setattr(SE, "_now", lambda: value, raising=False)


def _alert_ceiling() -> int:
    """The dedup map's cap; the base has none, so its own value stands in."""
    return int(getattr(SE, "_ALERTED_MAX", 512))


def _window() -> float:
    """The alert window; on the base, which has none, a value far past any
    interval this test uses -- so the base is measured, not crashed on."""
    return float(getattr(SE, "ALERT_WINDOW_S", 3600.0))


# ---------------------------------------------------------------------------
# 1. The window: a class that returns is news again
# ---------------------------------------------------------------------------

def test_the_same_class_an_interval_apart_is_raised_twice(monkeypatch):
    """The defect: one alert per class per PROCESS, so a return was silent."""
    _set_clock(monkeypatch, 1000.0)
    SE.record("locked_scope_bash", "bash", "first attempt")
    assert len(_titles()) == 1

    # Past the window. A new incident of the SAME class, from the same tool.
    _set_clock(monkeypatch, 1000.0 + _window() + 1.0)
    SE.record("locked_scope_bash", "bash", "the same attempt, an interval later")
    titles = _titles()
    assert len(titles) == 2, (
        "the same containment class came back an interval later and the "
        f"inbox still holds one item: {titles}")


def test_a_loop_inside_the_window_still_floods_nothing(monkeypatch):
    """CONTROL: passes on the base and on the branch.

    Without it the test above is satisfied by raising every event every
    time, which floods the inbox the dedup exists for.
    """
    _set_clock(monkeypatch, 5000.0)
    for i in range(20):
        SE.record("locked_scope_bash", "bash", f"attempt {i}")
        _set_clock(monkeypatch, 5000.0 + i)      # inside the window
    SE.record("locked_scope_bash", "write_file", "a different tool")
    SE.record("secret_path", "bash", "a different class")
    assert len(_titles()) == 3


def test_the_window_does_not_widen_the_panel_only_kinds(monkeypatch):
    """CONTROL: a kind that is the user's own decision stays panel-only,
    an interval apart or not -- the window must not make it durable."""
    _set_clock(monkeypatch, 10.0)
    SE.record("denied_by_user", "bash", "the user said no")
    _set_clock(monkeypatch, 10.0 + _window() + 1.0)
    SE.record("denied_by_user", "bash", "the user said no again")
    assert _titles() == []
    assert SE.counts()["blocked"] == 2          # both are in the panel


def test_a_short_interval_after_the_window_does_not_re_alert(monkeypatch):
    """The boundary is measured from the LAST alert, not the first.

    A slow-drip retry (one refusal every 55 minutes) must not re-flood the
    inbox inside the first hour: measuring from the FIRST hit instead of the
    last would raise a second item 55 minutes after the first.
    """
    _set_clock(monkeypatch, 2000.0)
    SE.record("secret_path", "bash", "a refused key read")
    _set_clock(monkeypatch, 2000.0 + _window() - 60.0)   # just inside
    SE.record("secret_path", "bash", "again, inside the window")
    assert len(_titles()) == 1, _titles()


def test_the_panel_ring_is_not_windowed(monkeypatch):
    """Only the durable inbox is deduped; the panel keeps every event.

    Asserted so the window cannot be read as "events were dropped": 12 blocked
    events of one class inside the window are one inbox item and twelve ring
    entries.
    """
    _set_clock(monkeypatch, 3000.0)
    for i in range(12):
        SE.record("deny_pattern", "bash", f"attempt {i}")
    assert SE.counts()["total"] == 12
    assert SE.counts()["blocked"] == 12
    assert len(_titles()) == 1


def test_concurrent_first_hits_raise_exactly_one(monkeypatch):
    """The windowed check keeps the lock: a race must not raise two items."""
    import threading

    _set_clock(monkeypatch, 4000.0)
    barrier = threading.Barrier(8)
    errors: list[str] = []

    def hit():
        try:
            barrier.wait(timeout=30)
            SE.record("outside_ws", "read_file", "thread")
        except Exception as exc:               # pragma: no cover - race guard
            errors.append(str(exc))

    threads = [threading.Thread(target=hit) for _ in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join(timeout=30)
    assert not errors, errors
    assert len(_titles()) == 1, _titles()


def test_the_dedup_map_does_not_grow_without_bound(monkeypatch):
    """A daemon meets distinct (kind, tool) pairs for weeks. Past the window
    an entry suppresses nothing, so the map may not be the process's memory
    of every pair it ever raised."""
    cap = _alert_ceiling()
    _set_clock(monkeypatch, 0.0)
    for i in range(cap + 50):
        _set_clock(monkeypatch, float(i))
        SE.record(f"kind_{i}", "bash", f"event {i}")
    assert len(SE._ALERTED) <= cap, len(SE._ALERTED)

    # The ceiling may only drop EXPIRED entries. Wipe the inbox (its own
    # pending-notice ceiling would otherwise answer this, not the dedup),
    # raise a class whose entry is long expired, and it is raised: the cap
    # bounds the map without silencing a class.
    for ev in attention.list_pending("security_alert"):
        attention.dismiss_item(ev["id"])
    assert _titles() == []
    _set_clock(monkeypatch, float(cap + 50))
    SE.record("kind_0", "bash", "a class whose entry has expired")
    assert _titles() == ["kind_0 (bash)"], _titles()


def test_eviction_keeps_the_live_entry_and_does_not_re_alert_it(monkeypatch):
    """The ceiling evicts EXPIRED entries, never a live one.

    Evicting the wrong half is the quiet failure: the map still ends at the
    ceiling, so a size assertion cannot see it, but a class still inside its
    window loses its entry and floods the inbox for the rest of that window --
    exactly what the window exists to prevent.
    """
    cap = _alert_ceiling()
    window = _window()
    _set_clock(monkeypatch, 0.0)
    for i in range(cap):
        _set_clock(monkeypatch, float(i))
        SE.record(f"old_{i}", "bash", f"event {i}")
    # Every entry is live at this instant (the whole fill spans less than one
    # window), so the ceiling has nothing expired to drop and must trim by age.
    now = float(cap - 1)
    assert now < window, (now, window)
    _set_clock(monkeypatch, now)
    SE.record("live_kind", "bash", "raised last, so it is the newest")
    assert len(SE._ALERTED) <= cap, len(SE._ALERTED)

    # It is the newest entry: eviction may drop the oldest, never this one.
    assert ("live_kind", "bash") in SE._ALERTED, sorted(SE._ALERTED)[:5]

    # Still inside its window, so a second incident of it is not news.
    for ev in attention.list_pending("security_alert"):
        attention.dismiss_item(ev["id"])
    assert _titles() == []
    SE.record("live_kind", "bash", "the same class, still inside the window")
    assert _titles() == [], (
        "a live class was evicted by the ceiling and re-alerted inside its "
        f"window: {_titles()}")


# ---------------------------------------------------------------------------
# 2. The trace failure doctrine
# ---------------------------------------------------------------------------

def _unwritable(path):
    """A trace directory whose PARENT is a regular file: every write fails."""
    blocker = path.parent / "not-a-dir"
    blocker.parent.mkdir(parents=True, exist_ok=True)
    blocker.write_text("x", encoding="utf-8")
    return blocker / "traces"


def test_a_trace_that_cannot_be_written_is_named(tmp_path, monkeypatch):
    """The defect: ``except Exception: pass`` -- a lost trace looked like a
    turn that called no tool."""
    monkeypatch.setattr(tt, "_DIR", _unwritable(tmp_path / "store"))
    tt.record("sess-lost", tool="read_file", tool_input={"path": "a"},
              output="content")

    kinds = [e.kind for e in SE.recent(20)]
    assert "trace_write_failed" in kinds, (
        "the trace could not be written and nothing said so: " + str(kinds))
    note = next(e for e in SE.recent(20) if e.kind == "trace_write_failed")
    assert note.blocked is True
    assert "sess-lost" in note.detail
    assert "OSError" in note.detail or "Error" in note.detail


def test_the_same_broken_trace_is_named_once(tmp_path, monkeypatch):
    """CONTROL for the doctrine: five failed appends, one event. A full disk
    fails on every call, and naming it each time floods the panel."""
    monkeypatch.setattr(tt, "_DIR", _unwritable(tmp_path / "store"))
    for i in range(5):
        tt.record("sess-lost", tool="bash", tool_input={"i": i})
    notes = [e for e in SE.recent(50) if e.kind == "trace_write_failed"]
    assert len(notes) == 1, [e.detail for e in notes]


def test_two_broken_sessions_are_named_apart(tmp_path, monkeypatch):
    """The once-key names WHAT failed. One boolean for the process would let
    the first broken session hide every other one."""
    monkeypatch.setattr(tt, "_DIR", _unwritable(tmp_path / "store"))
    tt.record("sess-a", tool="bash", tool_input="x")
    tt.record("sess-b", tool="bash", tool_input="x")
    details = [e.detail for e in SE.recent(50)
               if e.kind == "trace_write_failed"]
    assert len(details) == 2, details
    assert any("sess-a" in d for d in details)
    assert any("sess-b" in d for d in details)


def test_a_trace_that_writes_raises_nothing(_isolated_inbox):
    """CONTROL: the healthy path is unchanged and says nothing.

    Passes on the base and on the branch; without it the tests above would
    be satisfied by raising an event on every trace write.
    """
    tt.record("sess-ok", tool="read_file", tool_input={"path": "a.txt"},
              output="hello")
    assert tt.read("sess-ok")[0]["tool"] == "read_file"
    assert [e.kind for e in SE.recent(20)] == []


# ---------------------------------------------------------------------------
# 3. The engine's own path reaches the doctrine
# ---------------------------------------------------------------------------

def test_the_engines_tool_call_names_a_lost_trace(tmp_path, monkeypatch):
    """A mention is not a call: the engine's own recorder is the caller.

    ``AgentEngine._record_tool_trace`` is what every tool result in a turn
    goes through (``engine.py``'s two call sites). With the trace store
    unwritable, one turn's tool call is a lost record -- on the base it
    vanishes into ``except Exception: pass``.
    """
    from delfin.agent import model_capabilities as mc
    from delfin.agent.engine import AgentEngine

    monkeypatch.setattr(mc, "resolve", lambda *a, **k: mc.ModelCapabilities(
        model="m", provider="ollama", context_window=32768,
        supports_tools=True))
    proj = tmp_path / "proj"
    proj.mkdir()
    eng = AgentEngine(repo_dir=str(proj), backend="api",
                      provider="ollama", model="x")
    monkeypatch.setattr(tt, "_DIR", _unwritable(tmp_path / "store"))

    eng._trace_pending.append(("read_file", '{"path":"a"}', 0.0))
    eng._record_tool_trace("read_file", "content here", ok=True)

    notes = [e for e in SE.recent(20) if e.kind == "trace_write_failed"]
    assert len(notes) == 1, [e.detail for e in SE.recent(20)]
    assert eng.trace_session() in notes[0].detail


# ---------------------------------------------------------------------------
# 4. The new kind is a labelled, classified part of the surface
# ---------------------------------------------------------------------------

def test_the_kind_is_labelled_and_not_a_refusal_of_the_call(monkeypatch):
    """An unlabelled kind renders as a bullet, and a trace write is not a
    refusal of the call in hand -- it is a broken record of one. Both
    registries are asserted against their own definitions, not a copy."""
    from delfin.agent import turn_outcome as TO

    assert "trace_write_failed" in SE.known_kinds()
    html = SE.format_panel_html()
    assert "•" not in html
    assert TO.REASON_CODES == (SE.known_kinds() | TO.LOCAL_REASON_CODES)
    assert "trace_write_failed" in TO._NOT_A_REFUSAL
