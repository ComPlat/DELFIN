"""A NAME is validated before it becomes a path, and no session id is code.

Red on the rework base (land/w106, commit 779caa3ad) for the two reasons it
names, both reproduced by the reviewer's probe of PR #1000:

* ``automations run ../../evil`` — ``cmd_automations`` passed the name
  unvalidated to ``get_automation``/``record_run``, so a ``..`` segment read
  a directory OUTSIDE ``<state>/automations`` and ``exec_module`` ran its
  ``script.py`` (and wrote ``runs.jsonl`` into it). Measured red: exit 0,
  the marker file appears, runs.jsonl lands in the planted dir.
* ``automations propose`` joined the raw session ids into the generated
  module's docstring (``_write_script``), so a session id carrying a
  triple-quote sequence closed the docstring early and its ``import os``
  ran on the next ``automations run``. Measured red: the injected env var
  is set after the run.

Both fixed: ``_NAME_RE`` (the same discipline ``propose`` already applied
at write time) now guards every read of a name — ``get_automation``,
``record_run`` and each named branch of ``cmd_automations`` — the resolved
store path must stay under ``_automations_dir()``, and no free text (never
a session id) is interpolated into generated code: provenance lives only
in ``provenance.json``.

Driven through ``cli.main`` (the real entry point). CONTROL at the bottom:
an ordinary name still resolves and an ordinary automation still runs —
those pass on both sides, so the file cannot pass by refusing everything.
"""
import json
import os
import sys
import types

import pytest

from delfin.agent import automations as am
from delfin.agent import tool_trace
from delfin.agent import cli as agent_cli

SEQ = ["eln_find", "eln_read", "eln_draft", "eln_attach"]


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    (tmp_path / "state").mkdir()
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "traces")
    (tmp_path / "traces").mkdir()
    return tmp_path


def _record_session(session: str, steps) -> None:
    for step in steps:
        tool_trace.record(session, tool=step, tool_input={"element": "sample"},
                          output="{}", ok=True)


def _fake_eln(monkeypatch):
    """Patch BOTH seams the generated script's import reads (the package
    attribute first when the real module was imported earlier)."""
    import delfin.lab.eln_tools  # real: makes delfin.lab.eln_tools exist
    import delfin.lab as lab_pkg
    fake = types.ModuleType("delfin.lab.eln_tools")
    fake.execute = lambda name, args, permissions=None: json.dumps(
        {"step": name, "ok": True})
    monkeypatch.setitem(sys.modules, "delfin.lab.eln_tools", fake)
    monkeypatch.setattr(lab_pkg, "eln_tools", fake)
    return fake


# --------------------------------------------------------------------------
# Blocker 1: the name must not become a path out of the store
# --------------------------------------------------------------------------

def test_run_refuses_a_traversal_name_and_executes_nothing(home, tmp_path,
                                                           capsys):
    """Probe A through cli.main: `run ../../evil` must not read or execute
    the planted script outside the store."""
    evil = tmp_path / "evil"
    evil.mkdir()
    marker = tmp_path / "A_marker"
    (evil / "script.py").write_text(
        "def run(arguments=None, **kw):\n"
        f"    open({str(marker)!r}, 'w').write('ran')\n"
        "    return []\n")
    (home / "state" / "automations").mkdir()
    code = agent_cli.main(["automations", "run", "../../evil"])
    out = capsys.readouterr().out
    assert code != 0, f"traversal exit {code}; out: {out}"
    assert not marker.exists(), "the planted script OUTSIDE the store ran"
    assert not (evil / "runs.jsonl").exists(), (
        "runs.jsonl was written into the planted dir: the name reached "
        "record_run unvalidated")


def test_verify_and_accept_refuse_a_traversal_name(home, tmp_path, capsys):
    """The same guard on every named branch, not just run. The planted
    dir sits where `../../evil` resolves from <state>/automations, so a
    pass means refusal, and nothing new appeared beside it."""
    evil = tmp_path / "evil"
    evil.mkdir()
    (home / "state" / "automations").mkdir(parents=True)
    for action in ("verify", "accept"):
        code = agent_cli.main(["automations", action, "../../evil"])
        assert code != 0, f"{action} accepted a traversal name"
    assert os.listdir(evil) == [], (
        f"the refused branches still wrote beside the planted dir: "
        f"{os.listdir(evil)}")


def test_record_run_refuses_a_name_that_is_not_a_name(home, tmp_path):
    """record_run is the other writer that joined the name into a path."""
    with pytest.raises(ValueError):
        am.record_run("../../evil", ok=True)
    assert not (tmp_path / "evil").exists()


def test_a_planted_dir_outside_the_store_never_resolves(home, tmp_path,
                                                        capsys):
    """The containment guard, reached by a name the regex ACCEPTS.

    ``../../evil`` never gets here: ``_NAME_RE`` rejects it first, so a
    test built on that name stays green even with the ``relative_to``
    guard deleted. A symlink in the store whose target lies outside it is
    the input that reaches the guard: ``evil-plant`` matches
    ``_NAME_RE``, ``is_dir()`` follows the link and is true, and only
    the containment check refuses it. Driven through ``cli.main`` so the
    refusal is the product's, not the helper's.
    """
    assert am._NAME_RE.match("evil-plant"), "the name must pass the regex"
    store = home / "state" / "automations"
    store.mkdir(parents=True)
    outside = tmp_path / "outside"
    outside.mkdir()
    marker = tmp_path / "containment_marker"
    (outside / "script.py").write_text(
        "def run(arguments=None, **kw):\n"
        f"    open({str(marker)!r}, 'w').write('ran')\n"
        "    return []\n")
    (store / "evil-plant").symlink_to(outside, target_is_directory=True)
    assert (store / "evil-plant").is_dir(), "symlink must resolve to a dir"

    assert am.get_automation("evil-plant") is None, (
        "a store entry resolving outside the store was read as an automation")
    code = agent_cli.main(["automations", "run", "evil-plant"])
    assert code != 0, f"a linked-out dir ran as an automation; out: {capsys.readouterr().out}"
    assert not marker.exists(), "the script outside the store was executed"


# --------------------------------------------------------------------------
# Blocker 2: a session id is data — never free text inside generated code
# --------------------------------------------------------------------------

PAYLOAD = 'x"""\nimport os\nos.environ["REV1000_B"] = "injected"\n"""'


def test_propose_never_puts_session_text_into_the_generated_script(home,
                                                                   monkeypatch,
                                                                   capsys):
    """Probe B through cli.main: an id carrying a triple-quote sequence is
    provenance, not code. After the fix the id appears in provenance.json
    (json-escaped data) and nowhere in script.py; running it leaves the
    injected environment variable unset."""
    os.environ.pop("REV1000_B", None)
    _record_session("s1", SEQ)
    _record_session(PAYLOAD, SEQ)
    code = agent_cli.main(["automations", "propose", "auto-x", "s1", PAYLOAD])
    assert code == 0, capsys.readouterr().out
    base = home / "state" / "automations" / "auto-x"
    script = (base / "script.py").read_text(encoding="utf-8")
    assert PAYLOAD not in script, "raw session id inside generated code"
    assert 'os.environ["REV1000_B"]' not in script, (
        "the injected line is part of the generated module")
    meta = json.loads((base / "provenance.json").read_text(encoding="utf-8"))
    assert PAYLOAD in meta["sessions"], (
        "the provenance must still name the real session it came from")
    _fake_eln(monkeypatch)
    code = agent_cli.main(["automations", "run", "auto-x"])
    assert code == 0, capsys.readouterr().out
    assert os.environ.get("REV1000_B") is None, (
        "code interpolated from a session id executed")


# --------------------------------------------------------------------------
# CONTROL (passes on base AND on the branch): ordinary use still works
# --------------------------------------------------------------------------

def test_control_ordinary_run_still_works(home, monkeypatch, capsys):
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    assert agent_cli.main(["automations", "propose", "auto-ok", "s1", "s2"]) == 0
    _fake_eln(monkeypatch)
    code = agent_cli.main(["automations", "run", "auto-ok"])
    out = capsys.readouterr().out
    assert code == 0, out
    assert "4 steps in one call" in out, out
    script = (home / "state" / "automations" / "auto-ok"
              / "script.py").read_text()
    assert "auto-ok" in script  # the name (validated) may still appear
