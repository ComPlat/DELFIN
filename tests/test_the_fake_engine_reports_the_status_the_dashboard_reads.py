"""The scripted agent engine reports the status keys the dashboard reads.

``FakeEngine`` stands where ``AgentEngine`` stands in the agent service and
the dashboard's agent tab (``tab_agent.create_tab._update_status``).  Its
``get_status`` returned a thin dict without ``backend``, ``role``,
``role_index`` or ``role_total``; the tab subscripts those keys (``s[...]``),
so the status refresh thread raised ``KeyError: 'backend'`` and the session's
row never drew.  The reader and the writer must agree on ONE schema.

The keys are read from the real reader's source (``_update_status`` in
``delfin/dashboard/tab_agent.py``), not restated here: a new subscript the
tab adds is a key the fake engine has to answer too.
"""
from __future__ import annotations

import re
from pathlib import Path

from delfin.agent.service.fake_engine import FakeEngine

_TAB = Path(__file__).resolve().parents[1] / "delfin" / "dashboard" / "tab_agent.py"


def _keys_the_status_reader_subscripts() -> set[str]:
    """Every ``s["key"]`` subscript inside ``_update_status``."""
    src = _TAB.read_text(encoding="utf-8")
    start = src.index("    def _update_status():")
    end = src.index("\n    def ", start + 10)
    body = src[start:end]
    keys = set(re.findall(r'\bs\["([a-z_]+)"\]', body))
    assert keys >= {"mode", "backend", "role", "role_index", "role_total"}, (
        f"the reader's subscripts changed shape: {sorted(keys)}")
    return keys


def test_the_fake_engine_status_carries_every_key_the_status_line_subscripts():
    """``FakeEngine.get_status()`` answers every key the tab subscripts."""
    status = FakeEngine("/tmp/ws").get_status()
    needed = _keys_the_status_reader_subscripts()
    missing = sorted(k for k in needed if k not in status)
    assert missing == [], (
        f"FakeEngine.get_status() lacks {missing}, which tab_agent's "
        "_update_status subscripts -- KeyError: 'backend' in the refresh "
        f"thread.  Present: {sorted(status)}")


def test_the_reader_renders_the_fake_engine_status():
    """Through the real renderer, the fake engine's status draws a row."""
    from delfin.dashboard.tab_agent import _render_status

    s = FakeEngine("/tmp/ws").get_status()
    html = _render_status(
        s["mode"], s["backend"], s["role"], s["role_index"], s["role_total"],
        s["input_tokens"], s["output_tokens"], s["cost_usd"],
        provider=s.get("provider", "fake"),
    )
    assert "delfin-agent-status" in html, html[:200]
    assert "tokens-info" in html, html[:200]
