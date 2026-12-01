"""A specialist added as one spec file is CHOOSEABLE, not only selectable.

The role-spec foundation made ``--mode records_clerk`` work: a spec with a
body is a one-role mode (``prompt_loader.load_mode`` -> ``_spec_mode``). What
it did not do is show up where a person chooses. ``available_modes()`` read
only ``pack_lite/manifest.yaml``, so every list built on it -- the service's
mode picker, the live tab's dropdown, the CLI's ``--mode`` help, the REPL's
``/mode`` -- named six modes while a seventh existed. The person cannot see
the specialist they were told about, cannot tell whether it came from the
shipped pack or from their own state root, and cannot see that choosing it
locks the session to one folder.

Input: spec files in a fake state root (``DELFIN_STATE``), no pack edit.
Output: the id appears in each place modes are enumerated, with its source
and its lock:

* ``cli.main`` -- ``chat --help`` and ``run --help`` name it under ``--mode``;
* the service's mode list, ``service.choices.choices(engine, "mode")``, which
  ``dashboard/live_tab.py`` fills its Mode picker from -- its ``detail`` says
  ``user``/``pack`` and says ``locked``;
* the live tab's own label for that entry -- the words a person reads;
* the REPL builtin ``/mode`` with no argument, which used to print only the
  current mode and no list at all;
* the REPL builtin ``/roles``, which listed a spec's guarantees without
  saying the role is a mode a session can run;
* the dashboard tab's Mode dropdown (``tab_agent.py``), the in-kernel picker,
  which listed five literal options;
* and the shipped list is unchanged when no user spec exists, so nothing
  changes for anyone who never wrote one.

A spec without a body is NOT listed. It has no prompt, so ``load_mode``
refuses it; offering it would offer a choice that cannot be taken.
"""
from __future__ import annotations

import argparse
import io
import pathlib
import types

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import role_specs as RS

_ROOT = pathlib.Path(__file__).resolve().parents[1]

LOCKED = """---
id: records_clerk
description: Keeps the records of one folder.
scope_lock: true
---
You keep the records in this folder. Work only on files in it.
"""

OPEN = """---
id: letter_writer
description: Writes letters in one folder.
---
You draft letters.
"""

#: A body is what makes a spec a mode; this one declares guarantees only, so
#: ``load_mode`` refuses it and it must not be offered anywhere.
NO_BODY = """---
id: guarantee_only
description: Declares a lock and nothing to say.
scope_lock: true
---
"""

#: More specs than any display cap, so the "N more" line a person reads is
#: measured against the real remainder instead of assumed.
OVER_CAP = 15

#: The shipped modes, sorted (what an assertion over a set compares).
SHIPPED = ["dashboard", "lab", "office", "research", "solo", "workflow"]
#: The same modes in the order ``pack_lite/manifest.yaml`` declares them,
#: which is the order every listing shows them in.
MANIFEST_ORDER = ["dashboard", "solo", "office", "research", "workflow",
                  "lab"]


def _ns(**kw):
    return types.SimpleNamespace(**kw)


def _chunk(delta, finish=None, usage=None):
    return _ns(choices=[_ns(index=0, delta=delta, finish_reason=finish)],
               usage=usage)


def _usage(prompt=37, completion=11):
    """A usage block, as an OpenAI-compatible stream ends with one.

    The CLI refuses a bare text answer that spent no tokens on a provider that
    reports usage (``cli._answer_no_model_ran``) -- a gateway that answers
    without running the model must not read as a finished turn. A stand-in that
    reports none would be refused for that reason and not for the one this
    file is measuring, so the stand-in reports what a real answer reports.
    """
    return _ns(prompt_tokens=prompt, completion_tokens=completion,
               total_tokens=prompt + completion,
               prompt_tokens_details=_ns(cached_tokens=0))


class _Stream:
    def __init__(self, chunks):
        self._chunks = chunks

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        pass


def _text_round(text):
    return _Stream([_chunk(_ns(content=text, tool_calls=None,
                               reasoning_content=None), "stop", _usage())])


@pytest.fixture
def specs(monkeypatch, tmp_path):
    """A fake state root with one locked user spec, one open one and one
    spec with no body; the shipped pack untouched."""
    from delfin.agent import (episodes, eval_loop, isolation_posture,
                              kit_settings, session_end, session_report)
    from delfin.agent import api_client as AC
    from delfin.agent import engine as E
    from delfin.agent import mcp_client as MCP
    from delfin.agent import model_capabilities as MC

    home = tmp_path / "home"
    home.mkdir()
    state = home / ".delfin"
    (state / "role_specs").mkdir(parents=True)
    (state / "role_specs" / "records_clerk.md").write_text(LOCKED)
    (state / "role_specs" / "letter_writer.md").write_text(OPEN)
    (state / "role_specs" / "guarantee_only.md").write_text(NO_BODY)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "test-key")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setattr(pathlib.Path, "home",
                        classmethod(lambda cls: home))
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH",
                        state / "settings.json")
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "bwrap")
    monkeypatch.setattr(AC, "_BASH_ISOLATION_OVERRIDE", "")
    RS._CACHE.clear()

    class _Registry:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    caps = MC.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(MC, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(MCP, "get_registry", lambda *a, **k: _Registry())

    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda e, r, **kw: "sid-saved")
    monkeypatch.setattr(session_report, "write_session_report",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "learn_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "index_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(episodes, "save_episode", lambda *a, **k: None)
    monkeypatch.setattr(episodes, "build_episode_from_state",
                        lambda *a, **k: {})
    monkeypatch.setattr(eval_loop, "maybe_run_scheduled",
                        lambda *a, **k: None)
    stdin = io.StringIO("")
    stdin.isatty = lambda: False          # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)

    folder = home / "records"
    folder.mkdir()

    engines: list = []
    real_init = E.AgentEngine.__init__

    def _init(self, *a, **kw):
        real_init(self, *a, **kw)
        engines.append(self)
        self.client.client.chat.completions.create = (
            lambda **kw: _text_round("done"))

    monkeypatch.setattr(E.AgentEngine, "__init__", _init)
    monkeypatch.chdir(folder)
    return types.SimpleNamespace(state=state, folder=folder, home=home,
                                 engines=engines)


def _loader():
    from delfin.agent.prompt_loader import PromptLoader
    return PromptLoader(repo_dir=_ROOT / "delfin" / "agent")


class _Engine:
    """The surface the mode list and the REPL read off a live engine.

    The engine class is not the subject of these cases -- its loader is the
    real one, and ``_load_mode`` mirrors what ``AgentEngine._load_mode`` does
    with it, so ``/mode <name>`` here goes through the same ``load_mode`` a
    real switch does.
    """

    def __init__(self, mode="solo"):
        self.mode = mode
        self.workspace = pathlib.Path.cwd()
        self.loader = _loader()

    def available_modes(self):
        return self.loader.available_modes()

    def mode_rows(self):
        return self.loader.mode_rows()

    def _load_mode(self, name):
        data = self.loader.load_mode(name)
        self.route = data["route"]
        self.mode = name


def _repl(engine, line: str) -> str:
    """Run a builtin through the REPL's own route (``dispatch``)."""
    from delfin.agent import repl_commands as RC
    ctx = RC.ReplContext(engine=engine, workspace=engine.workspace)
    return RC.dispatch(line, ctx).output


def _mode_help(sub: str) -> str:
    """What ``delfin-agent <sub> --help`` prints."""
    parser = agent_cli.build_parser()
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            return action.choices[sub].format_help()
    raise AssertionError("no subcommand parser found")


def _picker(engine):
    from delfin.agent.service import choices as CH
    return CH.choices(engine, "mode")


# ---------------------------------------------------------------------------
# the CLI's help: the list a person reads before choosing
# ---------------------------------------------------------------------------

def test_chat_help_names_the_spec_mode(specs):
    """RED on main: the help names six modes while a seventh is selectable.

    Falsifier: a help built from the manifest alone (what main does) misses
    the id, which is exactly what this asserts.
    """
    assert "records_clerk" in _mode_help("chat")


def test_run_help_names_the_spec_mode_too(specs):
    """chat and run share ``_add_agent_flags`` on purpose: one definition,
    so the two front doors cannot offer different lists."""
    assert "letter_writer" in _mode_help("run")


def test_the_help_still_names_every_shipped_mode(specs):
    """The control: the shipped six stay named. A spec list that replaced
    them would be a new way to lose a mode."""
    text = _mode_help("chat")
    for mode in SHIPPED:
        assert mode in text, f"{mode} left the help"


def test_a_spec_without_a_body_is_not_in_the_help(specs):
    """``load_mode`` refuses a bodyless spec, so no view may offer it.

    The falsifier for the whole file: an implementation that listed every
    spec file instead of only the selectable ones puts ``guarantee_only``
    here, and the run through ``cli.main`` below would then be choosing a
    mode that raises.
    """
    assert "guarantee_only" not in _mode_help("chat")


def test_a_locked_spec_says_so_in_the_help(specs):
    line = next((ln for ln in _mode_help("chat").splitlines()
                 if "records_clerk" in ln), "")
    assert "locked" in line, "the help hides that the mode locks the folder"


# ---------------------------------------------------------------------------
# the service's mode list -- what the dashboard's picker is filled from
# ---------------------------------------------------------------------------

def test_the_mode_picker_offers_the_spec_mode(specs):
    values = [c["value"] for c in _picker(_Engine())["choices"]]
    assert "records_clerk" in values, "the picker does not offer the spec"
    assert "letter_writer" in values


def test_the_mode_picker_says_where_it_came_from_and_if_it_locks(specs):
    """The detail is what a picker shows beside the name. The source matters
    because a user spec is editable by that user and a pack spec is not; the
    lock matters because choosing it ends the session's reach."""
    by_value = {c["value"]: c for c in _picker(_Engine())["choices"]}
    locked = by_value["records_clerk"].get("detail") or ""
    assert "user" in locked and "locked" in locked, locked
    assert "Keeps the records" in locked, locked
    open_row = by_value["letter_writer"].get("detail") or ""
    assert "user" in open_row and "locked" not in open_row, open_row
    shipped = by_value["solo"].get("detail") or ""
    assert shipped == "", f"a shipped mode was given a source to show: {shipped}"


def test_a_pack_spec_carries_the_pack_as_its_source(tmp_path, monkeypatch):
    """The other source, measured through the same entry point.

    The shipped pack's own spec (``office_agent``) declares no body, so it is
    not a mode and cannot show the ``pack`` source; a spec with a body is
    therefore placed in a temporary pack directory (monkeypatched, so the
    shipped tree is untouched) and an empty state root rules out ``user``.
    """
    pack_specs = tmp_path / "pack_specs"
    pack_specs.mkdir()
    (pack_specs / "shipped_clerk.md").write_text(
        "---\nid: shipped_clerk\ndescription: Shipped specialist.\n---\n"
        "You are a shipped specialist.\n")
    monkeypatch.setattr(RS, "_PACK_SPEC_DIR", pack_specs)
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "nothing_here"))
    RS._CACHE.clear()
    values = {c["value"]: (c.get("detail") or "")
              for c in _picker(_Engine())["choices"]}
    assert "shipped_clerk" in values, values
    assert "pack" in values["shipped_clerk"], values["shipped_clerk"]
    assert "user" not in values["shipped_clerk"], values["shipped_clerk"]


def test_the_live_tab_labels_a_locked_spec_as_locked(specs):
    """The dashboard's own words beside the value, which is what a person
    reads: ``live_tab._label`` is how that picker renders every entry."""
    from delfin.dashboard import live_tab

    one = next(c for c in _picker(_Engine())["choices"]
               if c["value"] == "records_clerk")
    label = live_tab._label("mode", "records_clerk", one.get("detail") or "")
    assert "ocked" in label, label
    plain = live_tab._label("mode", "solo", "")
    assert plain == "Code", "a shipped mode's label must not change"


def test_the_bodyless_spec_is_not_in_the_picker(specs):
    values = [c["value"] for c in _picker(_Engine())["choices"]]
    assert "guarantee_only" not in values


def test_a_real_session_can_still_be_started_in_the_listed_mode(specs):
    """The list is worth nothing unless choosing what it lists works: the run
    through ``cli.main`` that the picker's choice would make."""
    rc = agent_cli.main([
        "chat", "--mode", "records_clerk", "--cwd", str(specs.folder),
        "--provider", "kit", "--model", "test-model", "-p", "read the ledger"])
    assert rc == 0
    assert specs.engines, "the session never started"
    assert specs.engines[-1].mode == "records_clerk"
    assert specs.engines[-1].kit_permissions.scope_locked


# ---------------------------------------------------------------------------
# the REPL's /mode: the list a person gets when they ask what is there
# ---------------------------------------------------------------------------

def test_slash_mode_lists_the_spec_mode_with_its_source_and_lock(specs):
    """``/mode`` with no argument answered ``mode is solo`` and nothing else,
    so at the prompt there was no list to choose from at all."""
    out = _repl(_Engine(), "/mode")
    assert "records_clerk" in out, out
    assert "user" in out and "locked" in out, out
    assert "solo" in out, "the shipped modes left the list"
    assert "guarantee_only" not in out


def test_slash_mode_still_switches_to_the_spec_mode(specs):
    """The control on the other half of the command: switching worked, and
    still must."""
    engine = _Engine()
    assert "records_clerk" in _repl(engine, "/mode records_clerk")


def test_slash_mode_counts_more_rows_than_its_cap_shows(specs):
    """A count shown to a person, measured with more specs than fit.

    Fifteen further specs are placed, so the spec-defined rows outnumber
    ``RS.MODE_LIST_MAX``: the line about the rest must state the true
    remainder. A view that said "+1 more" over a dozen hidden rows would
    mislead exactly the way a truncated table does.
    """
    for i in range(OVER_CAP):
        (specs.state / "role_specs" / f"extra_mode_{i}.md").write_text(
            f"---\nid: extra_mode_{i}\ndescription: Extra {i}.\n---\n"
            f"You are specialist {i}.\n")
    RS._CACHE.clear()
    out = _repl(_Engine(), "/mode")
    shown = [ln for ln in out.splitlines() if "extra_mode_" in ln]
    assert shown, "no spec mode was listed"
    assert len(shown) <= RS.MODE_LIST_MAX, (
        f"listed {len(shown)} rows over a cap of {RS.MODE_LIST_MAX}")
    spec_rows = _loader().mode_rows()
    hidden = sum(1 for r in spec_rows if getattr(r, "from_spec", True)) \
        - len(shown)
    assert f"+{hidden} more" in out, (
        f"the remainder line is wrong for {hidden} hidden rows: {out}")
    assert "extra_mode_0" in out


# ---------------------------------------------------------------------------
# /roles: the spec's own view says whether it can be run
# ---------------------------------------------------------------------------

def test_roles_marks_the_spec_as_a_selectable_mode(specs):
    """``/roles`` listed id, lock, tools and source but never said the role
    is something a session can run, while the CLI help listed modes it did
    not name here."""
    out = _repl(_Engine(), "/roles")
    assert "records_clerk" in out, out
    line = next(ln for ln in out.splitlines()
                if ln.strip().startswith("records_clerk"))
    assert "mode" in line, line
    assert "not a mode" not in line, line


def test_roles_says_a_bodyless_spec_is_not_a_mode(specs):
    """"/roles lists it (its guarantees are real) but a person must not read
    it as a choice: ``load_mode`` refuses it."""
    out = _repl(_Engine(), "/roles")
    assert "guarantee_only" in out, out
    line = next(ln for ln in out.splitlines()
                if ln.strip().startswith("guarantee_only"))
    assert "not a mode" in line, line


# ---------------------------------------------------------------------------
# the dashboard's picker rows
# ---------------------------------------------------------------------------

def test_the_dashboard_picker_rows_carry_the_spec_mode(specs):
    """The live tab's Mode picker, through the function that builds its rows.

    RED on main: ``choices`` returned bare ``{value}`` for a mode and
    ``live_tab`` built its options from ``value`` alone, so a spec-defined
    specialist either stayed out of the picker or appeared as an unexplained
    id. Falsifier: a picker that reads only ``value`` loses the source and the
    lock, which is what the second assertion below refuses.
    """
    from delfin.dashboard import live_tab
    rows = live_tab.picker_options(_picker(_Engine()), "mode")
    values = [v for _label, v in rows]
    assert "records_clerk" in values, values
    assert "guarantee_only" not in values, "a choiceless mode was offered"
    one = next(lab for lab, v in rows if v == "records_clerk")
    assert "user" in one and "ocked" in one, one


def test_the_dashboard_picker_keeps_the_shipped_labels(specs):
    """The control: the shipped modes keep their words. A change that listed
    specs by also renaming what already worked would break the badge tests
    that pin `solo` reading `Code`."""
    from delfin.dashboard import live_tab
    rows = dict((v, lab) for lab, v in
                live_tab.picker_options(_picker(_Engine()), "mode"))
    assert rows["solo"] == "Code", rows["solo"]
    assert rows["dashboard"] == "Dashboard", rows["dashboard"]
    assert "ocked" not in rows["solo"], rows["solo"]


def test_the_in_kernel_dropdown_uses_the_same_rows(specs):
    """``tab_agent.py`` holds the dashboard tab's Mode dropdown and is in the
    self-modification guard's protected set, so its edit ships as
    ``scratch/spec-mode-picker-tab_agent.patch``. What is asserted here is the
    part this branch does change: the rows that patch appends, from the one
    enumeration, are the spec modes with their detail -- so applying it makes
    the dropdown offer exactly these, and nothing else has to be written.

    Stated plainly: until the patch is applied the in-kernel dropdown still
    lists its five literal options. The CLI, the REPL and the service picker
    are already live on this branch.
    """
    from delfin.agent import role_specs as RS
    rows, hidden = RS.cap_mode_rows(RS.all_mode_rows())
    spec_rows = [r for r in rows if r.from_spec]
    assert [r.id for r in spec_rows] == ["letter_writer", "records_clerk"], \
        [r.id for r in spec_rows]
    assert hidden == 0
    assert all(r.detail for r in spec_rows), [r.detail for r in spec_rows]
    # The shipped head is never capped away by the spec rows beside it.
    assert [r.id for r in rows if not r.from_spec] == MANIFEST_ORDER, rows


# ---------------------------------------------------------------------------
# nothing changes for an installation without specs
# ---------------------------------------------------------------------------

def test_the_shipped_list_is_the_six_when_no_user_spec_exists(tmp_path,
                                                             monkeypatch):
    from delfin.agent.prompt_loader import PromptLoader
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "empty_state"))
    monkeypatch.setattr(pathlib.Path, "home",
                        classmethod(lambda cls: tmp_path))
    RS._CACHE.clear()
    modes = PromptLoader(repo_dir=_ROOT / "delfin" / "agent").available_modes()
    assert sorted(modes) == SHIPPED


def test_a_spec_of_a_shipped_mode_name_is_not_listed_twice(specs):
    """A user spec cannot invent a second ``solo``: the manifest owns that
    name, and two rows for one choice in a picker is a new bug."""
    (specs.state / "role_specs" / "solo.md").write_text(
        "---\nid: solo\ndescription: A user's solo.\n---\nBody.\n")
    RS._CACHE.clear()
    modes = _loader().available_modes()
    assert modes.count("solo") == 1, modes
    rows = _loader().mode_rows()
    assert [r.id for r in rows].count("solo") == 1, rows
