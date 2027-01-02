"""A delfin-swarm MCP server running code the disk no longer holds refuses
to act, still reads, and its emergency stop always works.

Measured 2027-01-01: the servers had started 2026-12-21 and imported
``wave`` once. Their ``_launch``/``resume`` recorded flat branch names for
members whose worktree was on ``<tid>/head``, and set no
``DELFIN_MEMBER_REF``; every member commit then failed in its cage. The
server fingerprints its package at start (``code_identity``) and compares
before every acting verb. No real verb runs here: the handlers' targets are
fakes, so nothing reaches a live swarm.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import capacity, code_identity, guard, mcp_server, wave


def test_the_fingerprint_moves_with_a_package_file(tmp_path):
    (tmp_path / "a.py").write_text("x = 1\n")
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "b.py").write_text("y = 2\n")
    before = code_identity.fingerprint(tmp_path)
    assert not code_identity.changed_since(before, tmp_path)
    (tmp_path / "sub" / "b.py").write_text("y = 3\n")
    assert code_identity.changed_since(before, tmp_path)


def test_the_server_fingerprints_its_own_package():
    assert mcp_server.STARTED_ON == code_identity.fingerprint()
    assert code_identity.PACKAGE_DIR.name == "swarm"
    assert not mcp_server._stale()


ACTING = [
    ("wave_start", lambda: mcp_server.h_start("r1", [], "/nonexistent")),
    ("wave_priority", lambda: mcp_server.h_priority("r1", 1)),
    ("wave_add_tasks", lambda: mcp_server.h_add_tasks("r1", [])),
    ("wave_resume", lambda: mcp_server.h_resume("r1", "t1", "note")),
    ("wave_stop", lambda: mcp_server.h_stop("r1", "t1")),
    ("wave_tick", lambda: mcp_server.h_tick()),
    ("wave_clear_stop", lambda: mcp_server.h_clear_stop()),
    ("wave_release_hold", lambda: mcp_server.h_release_hold("m", "why")),
    ("wave_land", lambda: mcp_server.h_land(["r1"], push=True)),
    ("wave_land_test", lambda: mcp_server.h_land_test("r1", "t1")),
    ("wave_guard_install", lambda: mcp_server.h_guard_install(1)),
    ("wave_guard_remove", lambda: mcp_server.h_guard_remove()),
]


@pytest.fixture
def stale(monkeypatch):
    """The server started on other code; nothing it would run is real."""
    monkeypatch.setattr(mcp_server, "STARTED_ON", "0" * 64)
    ran = []

    def never(*a, **kw):
        ran.append((a, kw))
        return json.dumps({"ran": True})
    monkeypatch.setattr(mcp_server, "_answer", never)
    return ran


@pytest.mark.parametrize("verb,call", ACTING, ids=[v for v, _ in ACTING])
def test_an_acting_verb_refuses_on_stale_code(stale, verb, call):
    got = json.loads(call())
    assert stale == [], f"{verb} ran on stale code"
    assert got["stale_code"] is True
    assert verb in got["error"] and "Restart" in got["error"]
    assert "wave_emergency_stop always works" in got["error"]


def test_an_acting_verb_acts_on_current_code(monkeypatch):
    ticks = []
    monkeypatch.setattr(guard, "tick", lambda: ticks.append(1) or {"ticked": True})
    got = json.loads(mcp_server.h_tick())
    assert ticks == [1] and got == {"ticked": True}


def _reading(monkeypatch, tmp_path):
    monkeypatch.setattr(capacity, "view", lambda: {"models": []})
    monkeypatch.setattr(wave, "runs", lambda: [])
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(guard, "_flag", lambda: tmp_path / "EMERGENCY_STOPPED")


def test_reading_verbs_still_answer_and_say_stale(monkeypatch, tmp_path):
    _reading(monkeypatch, tmp_path)
    monkeypatch.setattr(mcp_server, "STARTED_ON", "0" * 64)
    runs = json.loads(mcp_server.h_runs())
    cap = json.loads(mcp_server.h_capacity())
    assert runs["runs"] == [] and runs["stale_code"] is True
    assert cap["shown"] == [] and cap["stale_code"] is True


def test_reading_verbs_on_current_code_carry_no_stale_field(monkeypatch, tmp_path):
    _reading(monkeypatch, tmp_path)
    assert "stale_code" not in json.loads(mcp_server.h_runs())
    assert "stale_code" not in json.loads(mcp_server.h_capacity())


@pytest.mark.parametrize("why", ["stale", "unreadable"])
def test_the_emergency_stop_always_works(monkeypatch, why):
    """Stale code, and code that cannot even be read: the brake still
    reaches ``guard.emergency_stop`` (a fake here, never the live one)."""
    monkeypatch.setattr(mcp_server, "STARTED_ON", "0" * 64)
    if why == "unreadable":
        def broken(*a, **kw):
            raise OSError("package unreadable")
        monkeypatch.setattr(code_identity, "fingerprint", broken)
    stops = []
    monkeypatch.setattr(guard, "emergency_stop",
                        lambda reason: stops.append(reason) or {"stopped": True})
    got = json.loads(mcp_server.h_emergency_stop("leak"))
    assert stops == ["leak"]
    assert got["stopped"] is True and got["stale_code"] is True
    assert "error" not in got


def test_a_file_name_that_is_not_utf8_is_fingerprinted(tmp_path):
    """A ``*.py`` whose name is not UTF-8 raised UnicodeEncodeError, which
    no caller catches at the server's import: the server (and with it the
    emergency stop) could not start."""
    import os
    (tmp_path / "a.py").write_text("x = 1\n")
    before = code_identity.fingerprint(tmp_path)
    with open(os.path.join(os.fsencode(tmp_path), b"bad\xff.py"), "w") as fh:
        fh.write("y = 2\n")
    after = code_identity.fingerprint(tmp_path)
    assert len(after) == 64 and after != before
    assert code_identity.changed_since(before, tmp_path)


def test_the_server_starts_when_the_fingerprint_fails_in_any_way(tmp_path):
    """Any failure at the start leaves ``STARTED_ON`` empty (never acts) and
    the server importable, so its emergency stop is there."""
    import subprocess
    import sys
    from conftest import child_env
    code = ("from delfin.agent.swarm import code_identity as c\n"
            "def boom(*a, **kw):\n    raise ValueError('not a path')\n"
            "c.fingerprint = boom\n"
            "from delfin.agent.swarm import mcp_server as m\n"
            "print(repr(m.STARTED_ON), m._stale())\n")
    got = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, timeout=120, env=child_env(tmp_path))
    assert got.returncode == 0, got.stderr[-800:]
    assert got.stdout.strip() == "'' True"
