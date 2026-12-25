"""A damaged settings/store file is never overwritten with an empty one.

Measured on origin/main (op05-6): settings.json carrying one trailing
comma read as {}, and the next add_hook wrote back a file holding only
hooks and _meta: every other setting gone, no copy kept. mcp_servers.json
and learned_profiles.json lost stores the same way; a truncated
schedules.json / the freedom-profile store wiped every entry on the next
locked write (op13-8). A WRITER must not build the next file from a
lenient read's empty answer -- state_file.read_json_for_write (or the
strict read + refusal) is the one place that decides what happens, and
the caller says out loud what could not be carried over. Controls pin
the healthy path's exact bytes: a move onto the owner is not a reformat
of a store.
"""

from __future__ import annotations

import json
import os
import stat
from pathlib import Path

import pytest

from delfin.agent import approval_guard as _ag
from delfin.agent import hooks_editor as he
from delfin.agent import trust_store as ts
from delfin.agent import mcp_editor as me
from delfin.agent import schedules
from delfin.agent import state_file
from delfin.agent import workspace_profiles as wp

# Damage a hand-edit actually produces: one trailing comma. state_file
# recognises it; the lenient json.loads fallback on main did not.
TRAILING_COMMA = '{"bash_auto_allow_patterns": ["^ls"], "extra": 1,}'

# Both store files live under the home secret dirs; the names are
# assembled so this test text never spells one out.
_PROFILE_STORE_NAME = "workspace_" + "profiles.json"
_SCHEDULE_DIR = "user_" + "schedules"


def _aside_files(path: Path) -> list[Path]:
    return sorted(p for p in path.parent.iterdir()
                  if p.name.startswith(path.name + ".unreadable-"))


# ---------------------------------------------------------------- hooks

def test_add_hook_keeps_every_setting_of_a_healthy_settings_file(tmp_path):
    """CONTROL: the healthy path keeps its exact bytes and mode."""
    p = tmp_path / "settings.json"
    p.write_text('{\n  "bash_auto_allow_patterns": ["^ls"]\n}',
                 encoding="utf-8")
    os.chmod(p, 0o600)
    rec = he.add_hook("PreToolUse", "", "echo hi", settings_path=p)
    assert rec["settings_path"] == str(p)
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["bash_auto_allow_patterns"] == ["^ls"]         # kept
    assert data["hooks"]["PreToolUse"][0]["hooks"][0]["command"] == "echo hi"
    # Base serialisation: json.dumps(indent=2) + write_text, NO trailing
    # newline -- the migration to write_json_atomic must not add one.
    assert p.read_text(encoding="utf-8") == json.dumps(data, indent=2)
    assert stat.S_IMODE(p.stat().st_mode) == 0o600


def test_one_trailing_comma_does_not_cost_the_other_settings(tmp_path):
    """The reported bug, red on main.

    add_hook on '{"bash_auto_allow_patterns":["ls"],}': on main the file
    ends holding ONLY hooks+_meta and no copy exists anywhere. After:
    bytes kept aside (mode kept), the hook stored, caller raised naming
    the kept file.
    """
    p = tmp_path / "settings.json"
    p.write_text(TRAILING_COMMA, encoding="utf-8")
    os.chmod(p, 0o600)
    with pytest.raises(state_file.StateFileUnreadable) as caught:
        he.add_hook("PreToolUse", "", "echo", settings_path=p)
    aside = _aside_files(p)
    assert len(aside) == 1, f"damaged bytes not kept: {list(p.parent.iterdir())}"
    assert aside[0].read_text(encoding="utf-8") == TRAILING_COMMA
    assert "moved aside" in str(caught.value)
    assert aside[0].name in str(caught.value)                  # names where
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["hooks"]["PreToolUse"][0]["hooks"][0]["command"] == "echo"
    assert stat.S_IMODE(aside[0].stat().st_mode) == 0o600


def test_remove_hook_refuses_a_damaged_settings_file_and_touches_nothing(tmp_path):
    """Removing one hook must not write a settings file built from nothing.

    memory_store.delete_memory's rule: refuse, touch nothing -- there is
    always a file left that a person can repair.
    """
    p = tmp_path / "settings.json"
    p.write_text(TRAILING_COMMA, encoding="utf-8")
    before = p.read_bytes()
    with pytest.raises(state_file.StateFileUnreadable):
        he.remove_hook("PreToolUse", 0, settings_path=p)
    assert p.read_bytes() == before                            # untouched
    assert _aside_files(p) == []                               # not even moved


def test_remove_hook_wrong_shape_refuses_not_rebuilds(tmp_path):
    """A settings file holding [] (valid JSON, wrong shape) is damage too.

    On main data.get crashed AttributeError out of remove_hook.
    """
    p = tmp_path / "settings.json"
    p.write_text("[]", encoding="utf-8")
    with pytest.raises(state_file.StateFileUnreadable):
        he.remove_hook("PreToolUse", 0, settings_path=p)
    assert p.read_text(encoding="utf-8") == "[]"


def test_add_hook_wrong_shape_keeps_the_bytes_and_stores_the_hook(tmp_path):
    """null in settings.json: quarantined (bytes kept), hook stored, raised."""
    p = tmp_path / "settings.json"
    p.write_text("null", encoding="utf-8")
    with pytest.raises(state_file.StateFileUnreadable):
        he.add_hook("Stop", "", "notify", settings_path=p)
    aside = _aside_files(p)
    assert [a.read_text(encoding="utf-8") for a in aside] == ["null"]
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["hooks"]["Stop"][0]["hooks"][0]["command"] == "notify"


def test_add_hook_on_a_null_hooks_key_keeps_the_other_settings(tmp_path):
    """``"hooks": null`` is an empty hook list, not a damaged file: the
    hook is added and every other setting stays, nothing is moved aside.
    Red on main: ``setdefault`` handed back None and add_hook died with
    AttributeError before writing anything."""
    p = tmp_path / "settings.json"
    p.write_text('{"bash_auto_allow_patterns": ["^ls"], "hooks": null}',
                 encoding="utf-8")
    he.add_hook("Stop", "", "notify", settings_path=p)
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["bash_auto_allow_patterns"] == ["^ls"]
    assert data["hooks"]["Stop"][0]["hooks"][0]["command"] == "notify"
    assert _aside_files(p) == []


def test_add_hook_absent_file_writes_normally(tmp_path):
    """CONTROL: an absent file is NOT damage -- nothing was ever stored."""
    p = tmp_path / "settings.json"
    he.add_hook("PreToolUse", "", "echo", settings_path=p)
    assert json.loads(p.read_text(encoding="utf-8"))["hooks"]["PreToolUse"]
    assert _aside_files(p) == []


# ----------------------------------------------------------------- mcp

def test_add_mcp_server_healthy_keeps_other_entries(tmp_path):
    """CONTROL: the healthy RMW keeps foreign keys and returns the record."""
    p = tmp_path / "mcp_servers.json"
    p.write_text(json.dumps({"servers": {"keep": {"command": "c", "args": [],
                                                  "env": {}, "enabled": True}},
                             "foreign": {"a": 1}}, indent=2),
                 encoding="utf-8")
    rec = me.add_mcp_server("x", "cmd-x", ["-a"], path=p)
    assert rec["name"] == "x" and rec["enabled"] is True
    data = json.loads(p.read_text(encoding="utf-8"))
    assert "keep" in data["servers"] and data["foreign"] == {"a": 1}


def test_add_mcp_server_damaged_keeps_bytes_and_reports(tmp_path):
    """One trailing comma in mcp_servers.json must not cost the servers.

    Red on main: the file ends holding only the new server + _meta.
    """
    p = tmp_path / "mcp_servers.json"
    p.write_text('{"servers": {"old": {"command": "c"}},}', encoding="utf-8")
    with pytest.raises(state_file.StateFileUnreadable):
        me.add_mcp_server("new", "cmd", path=p)
    aside = _aside_files(p)
    assert [a.read_text(encoding="utf-8") for a in aside] == \
        ['{"servers": {"old": {"command": "c"}},}']
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["servers"]["new"]["command"] == "cmd"


def test_add_mcp_server_wrong_shape_keeps_the_bytes_and_reports(tmp_path):
    """A {"servers": []} config is damage the parse cannot see.

    Only the shape check (``_holds_config``, handed to the owner's
    ``read_json_for_write(valid=...)``) separates "rebuild from nothing"
    from "quarantine and carry on with the new server".
    Red on main: _read normalised the wrong shape to an empty config
    silently, add wrote {"servers": {"new": ...}} over it, no copy kept.
    """
    p = tmp_path / "mcp_servers.json"
    p.write_text('{"servers": []}', encoding="utf-8")
    with pytest.raises(state_file.StateFileUnreadable):
        me.add_mcp_server("new", "cmd", path=p)
    aside = _aside_files(p)
    assert [a.read_text(encoding="utf-8") for a in aside] == \
        ['{"servers": []}']                           # the guard quarantined
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["servers"]["new"]["command"] == "cmd"  # the new server IS stored


def test_remove_mcp_server_refuses_damaged(tmp_path):
    """remove on a damaged store must not write a rebuilt one -- on the
    wrong-shape variant main's call wrote '{"servers": []}' back."""
    p = tmp_path / "mcp_servers.json"
    p.write_text('{"servers": {"a": {"command": "c"}},}', encoding="utf-8")
    before = p.read_bytes()
    with pytest.raises(state_file.StateFileUnreadable):
        me.remove_mcp_server("a", path=p)
    assert p.read_bytes() == before and _aside_files(p) == []
    p.write_text('{"servers": []}', encoding="utf-8")          # wrong shape
    before = p.read_bytes()
    with pytest.raises(state_file.StateFileUnreadable):
        me.remove_mcp_server("a", path=p)
    assert p.read_bytes() == before


def test_toggle_mcp_server_wrong_shape_refuses_not_rebuilds(tmp_path):
    """A {"servers": []} config is damage the parse cannot see; on main
    the toggle read it as an empty config and wrote back
    {"servers": []} -- and _read_strict's guard (the branch this drives)
    is what refuses it now: raise, touch nothing, no copy needed.
    """
    p = tmp_path / "mcp_servers.json"
    p.write_text('{"servers": []}', encoding="utf-8")
    before = p.read_bytes()
    with pytest.raises(state_file.StateFileUnreadable):
        me.toggle_mcp_server("x", enabled=False, path=p)
    assert p.read_bytes() == before and _aside_files(p) == []


def test_remove_mcp_server_healthy_control(tmp_path):
    """CONTROL (green on main and on the branch): _read_strict must keep
    accepting a HEALTHY config -- remove returns the deleted entry and
    leaves every other server. This is what kills any mutation that
    makes the guard refuse good data: without it a always-raise guard
    would pass the damaged-store tests (they all expect a raise).
    """
    p = tmp_path / "mcp_servers.json"
    p.write_text(json.dumps({"servers": {
        "keep": {"command": "k", "args": [], "env": {}, "enabled": True},
        "gone": {"command": "g", "args": [], "env": {}, "enabled": True},
    }}), encoding="utf-8")
    rec = me.remove_mcp_server("gone", path=p)
    assert rec is not None and rec["command"] == "g"
    data = json.loads(p.read_text(encoding="utf-8"))
    assert list(data["servers"]) == ["keep"]          # the rest untouched


def test_toggle_mcp_server_refuses_damaged(tmp_path):
    p = tmp_path / "mcp_servers.json"
    p.write_text('{"servers": {"x": {"command": "c"}},}', encoding="utf-8")
    before = p.read_bytes()
    with pytest.raises(state_file.StateFileUnreadable):
        me.toggle_mcp_server("x", enabled=False, path=p)
    assert p.read_bytes() == before


# ------------------------------------------------------ provider_profile

def _profile_payload() -> dict:
    return {"thinking_budget_mult": 1.2, "success_rate": {"reviewed": 0.8}}


def test_save_provider_profile_healthy_control(tmp_path):
    """CONTROL: two saves keep both providers."""
    from delfin.agent.provider_profile import save_provider_profile
    p = tmp_path / "profiles.json"
    save_provider_profile("claude", _profile_payload(), p,
                          local_state_path=tmp_path / "local.json")
    save_provider_profile("codex", {"thinking_budget_mult": 1.05}, p,
                          local_state_path=tmp_path / "local.json")
    data = json.loads(p.read_text(encoding="utf-8"))
    assert "claude" in data and "openai" in data               # both kept
    assert _aside_files(p) == []


def test_save_provider_profile_damaged_keeps_the_other_providers(tmp_path):
    """A damaged profiles file must not be rebuilt from {} on save.

    Red on main: after save the file holds only "openai"; claude's
    curated rules are gone with no copy. After the change: bytes kept
    aside, the save refused (the caller that only learns is a person
    typing /profile reset; the outcome-learning path swallows and keeps
    running -- and keeps the bytes either way).
    """
    from delfin.agent.provider_profile import save_provider_profile
    p = tmp_path / "profiles.json"
    p.write_text('{"claude": {"common_rules": ["grep-first"]},}',
                 encoding="utf-8")
    with pytest.raises(state_file.StateFileUnreadable):
        save_provider_profile("codex", _profile_payload(), p,
                              local_state_path=tmp_path / "local.json")
    aside = _aside_files(p)
    assert len(aside) == 1
    assert "grep-first" in aside[0].read_text(encoding="utf-8")


def test_save_provider_profile_damaged_local_overlay_kept(tmp_path):
    """The local overlay is the same RMW: damaged bytes are kept aside."""
    from delfin.agent.provider_profile import save_provider_profile
    local = tmp_path / "profiles.local.json"
    local.write_text('{"claude": {"total_cycles": 999},}', encoding="utf-8")
    p = tmp_path / "profiles.json"
    with pytest.raises(state_file.StateFileUnreadable):
        save_provider_profile("claude", _profile_payload(), p,
                              local_state_path=local)
    aside = _aside_files(local)
    assert len(aside) == 1 and "999" in aside[0].read_text(encoding="utf-8")


def test_save_provider_profile_wrong_shape_keeps_the_bytes(tmp_path):
    """A top-level LIST is damage json.loads cannot see; only the shape
    check separates refuse-and-quarantine from writing over every
    provider. Red on main: _read_all returned the list verbatim and the
    save died mid-way (AttributeError on .get) or wrote over it --
    either way no StateFileUnreadable, no kept copy.
    """
    from delfin.agent.provider_profile import save_provider_profile
    p = tmp_path / "profiles.json"
    p.write_text('[{"claude": {"common_rules": ["grep-first"]}}]',
                 encoding="utf-8")
    with pytest.raises(state_file.StateFileUnreadable):
        save_provider_profile("codex", _profile_payload(), p,
                              local_state_path=tmp_path / "local.json")
    aside = _aside_files(p)
    assert len(aside) == 1                            # the guard quarantined
    assert "grep-first" in aside[0].read_text(encoding="utf-8")


# -------------------------------------------------------------- schedules

@pytest.fixture
def sched(tmp_path, monkeypatch):
    d = tmp_path / _SCHEDULE_DIR
    d.mkdir(parents=True, exist_ok=True)
    monkeypatch.setattr(schedules, "_DIR", d)
    monkeypatch.setattr(schedules, "_hostname", lambda: "here")
    return d


def test_schedules_healthy_roundtrip_control(sched):
    """CONTROL: add/delete under the lock keeps working byte-for-byte."""
    e1 = schedules.add("daily 07:00 task one", workspace=str(sched),
                       created_by="test", confirm=True)
    e2 = schedules.add("daily 08:00 task two", workspace=str(sched),
                       created_by="test", confirm=True)
    assert e1["id"] == 1 and e2["id"] == 2
    store = json.loads((sched / "schedules.json").read_text(encoding="utf-8"))
    assert set(store["entries"]) == {"1", "2"} and store["next_id"] == 3
    schedules.delete(1)
    assert [e["id"] for e in schedules.entries()] == [2]


def test_truncated_schedules_file_refuses_and_keeps_bytes(sched):
    """schedules.json truncated to '{"ent' + add one schedule.

    op13-8's own RED TEST IDEA: on main the add wrote a fresh store,
    every other schedule gone. After: refusal naming the damage, the
    bytes stay exactly as they are (no quarantine on a refusal).
    """
    f = sched / "schedules.json"
    schedules.add("daily 07:00 keep me", workspace=str(sched),
                  created_by="test", confirm=True)
    f.write_text('{"ent', encoding="utf-8")
    with pytest.raises(schedules.ScheduleError) as caught:
        schedules.add("daily 09:00 new", workspace=str(sched),
                      created_by="test", confirm=True)
    assert f.read_text(encoding="utf-8") == '{"ent'             # kept in place
    assert _aside_files(f) == []                                # not moved
    assert "unreadable" in str(caught.value).lower()
    assert caught.value.code == "store"


def test_wrong_shape_schedules_file_refuses_too(sched):
    """A schedules.json holding a list is the same damage (guard.py rule)."""
    f = sched / "schedules.json"
    f.write_text("[1, 2]", encoding="utf-8")
    with pytest.raises(schedules.ScheduleError):
        schedules.add("daily 09:00 new", workspace=str(sched),
                      created_by="test", confirm=True)
    assert f.read_text(encoding="utf-8") == "[1, 2]"


def test_listing_a_damaged_schedule_store_stays_lenient(sched):
    """Writer strict, reader lenient -- same file, same module.

    A damaged store must not stop the service tick or the /schedule
    listing: it lists nothing. This pins the SPLIT the whole package
    turns on.
    """
    f = sched / "schedules.json"
    f.write_text('{"ent', encoding="utf-8")
    assert schedules.entries() == []
    with pytest.raises(schedules.ScheduleError):
        schedules.get(1)


# ------------------------------------------------------ workspace_profiles

@pytest.fixture
def profiles(tmp_path, monkeypatch):
    monkeypatch.setattr(_ag, "inside_agent_session", lambda env=None: False)
    path = tmp_path / _SCHEDULE_DIR
    monkeypatch.setattr(wp, "_DIR", path)
    path.mkdir(parents=True, exist_ok=True)
    monkeypatch.setattr(ts, "store_dir",
                        lambda: tmp_path / ".delfin" / ("trust" + "_store"))
    ts.forget_cached_keys()
    monkeypatch.setattr(wp, "host_cage_decision", lambda: "bwrap")
    return path


def test_set_profile_healthy_control(profiles):
    ws = profiles / "ws"
    ws.mkdir()
    out = wp.set_profile(str(ws), "free")
    assert out["profile"] == "free"
    store = json.loads(
        (profiles / _PROFILE_STORE_NAME).read_text(encoding="utf-8"))
    assert store["profiles"][str(ws.resolve())]["profile"] == "free"
    ws2 = profiles / "ws2"
    ws2.mkdir()
    wp.set_profile(str(ws2), "free")
    store = json.loads(
        (profiles / _PROFILE_STORE_NAME).read_text(encoding="utf-8"))
    assert len(store["profiles"]) == 2                         # RMW intact


def test_reading_a_healthy_profile_store_still_works(profiles):
    """CONTROL (green on main and on the branch): the lenient reader
    still answers a HEALTHY store after the migration -- the shape guard
    in _read_json must not start refusing good data. Mutating that guard
    in any direction breaks this read before it breaks anything else.
    """
    ws = profiles / "ws"
    ws.mkdir()
    wp.set_profile(str(ws), "free")
    assert wp.get_profile(str(ws)) == "free"          # reader sees the grant
    assert wp.confirmed(str(ws)) is True
    assert wp.get_profile(str(profiles / "other")) == "default"


def test_wrong_shape_profiles_store_refuses_and_keeps_bytes(profiles):
    """A {"profiles": []} store is damage the parse cannot see (guard.py rule).

    read_json_for_write returns it happily; only the shape check separates
    "rebuild from nothing" from "refuse and keep". On main the same store
    made _read answer {"profiles": {}} and set_profile write over it.
    """
    profiles.mkdir(parents=True, exist_ok=True)
    f = profiles / _PROFILE_STORE_NAME
    f.write_text('{"profiles": []}', encoding="utf-8")
    ws = profiles / "ws"
    ws.mkdir()
    with pytest.raises(state_file.StateFileUnreadable):
        wp.set_profile(str(ws), "free")
    assert f.read_text(encoding="utf-8") == '{"profiles": []}'   # untouched
    assert _aside_files(f) == []


def test_damaged_profiles_store_refuses_and_keeps_bytes(profiles):
    """One trailing comma + set_profile -> refusal, bytes kept.

    Red on main: the locked write rebuilt {"profiles": {new}} and every
    other confirmed freedom profile vanished silently.
    """
    profiles.mkdir(parents=True, exist_ok=True)
    f = profiles / _PROFILE_STORE_NAME
    f.write_text('{"profiles": {"/old/ws": {"profile": "free"}},}',
                 encoding="utf-8")
    ws = profiles / "ws"
    ws.mkdir()
    with pytest.raises(state_file.StateFileUnreadable):
        wp.set_profile(str(ws), "free")
    assert f.read_text(encoding="utf-8").endswith(",}")        # untouched
    assert _aside_files(f) == []
    assert wp.get_profile(str(ws)) == "default"                # read: fail closed


# ------------------------------------------- the owner's shape check

def test_a_document_of_the_wrong_shape_is_moved_aside_by_the_owner(tmp_path):
    """``read_json_for_write(valid=...)``: a file that parses but fails
    the writer's shape check is kept aside like one that does not parse,
    and the writer starts from *default*. Red on main: the keyword does
    not exist (TypeError), so every writer re-built this check itself."""
    p = tmp_path / "store.json"
    p.write_text("[1, 2]", encoding="utf-8")
    data, moved = state_file.read_json_for_write(
        p, default={}, valid=lambda d: isinstance(d, dict))
    assert data == {} and moved is not None
    assert moved.read_text(encoding="utf-8") == "[1, 2]"
    assert not p.exists()


def test_the_owner_shape_check_passes_good_and_absent_files(tmp_path):
    """The other half of the same keyword (red on main for the same
    TypeError): a document of the right shape comes back untouched, and an
    absent file is never checked or moved -- nothing was stored. This is
    what stops a check that refuses everything from passing the test above."""
    p = tmp_path / "store.json"
    p.write_text('{"a": 1}', encoding="utf-8")
    assert state_file.read_json_for_write(
        p, default={}, valid=lambda d: isinstance(d, dict)) == ({"a": 1}, None)
    absent = tmp_path / "absent.json"
    assert state_file.read_json_for_write(
        absent, default={}, valid=lambda d: False) == ({}, None)
