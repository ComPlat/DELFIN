"""A failing automation is an answer, not a traceback, and KEY=VALUE args reach it.

Red on the rework base (land/w106, commit 779caa3ad) for the two reasons it
names:

* SHOULD-FIX 5: ``cmd_automations`` ran ``spec_from_file_location`` /
  ``exec_module`` OUTSIDE the try that records the fallback, so a
  ``script.py`` failing at import time raised out of ``cli.main`` — no
  exit code, no fallback row, a traceback where the manual way was
  supposed to stand. Measured red on the base: the exception escapes.
* SHOULD-FIX 4: ``run`` accepted exactly one argument (``len(rest) != 2``
  answered usage exit 2) and read ``automation_arguments``, which NO
  parser ever sets (probe C: False) — the stored process could never
  receive its parameters. Measured red on the base:
  ``run NAME element=samples`` exits 2 with the usage line.

Fixed: the exec block moved inside the try, and ``run NAME K=V ...``
parses KEY=VALUE pairs (plain split on the first ``=``, no shell) into
the dict handed to ``module.run``. The arguments case drives the REAL
``delfin.lab.eln_tools.execute`` with ``tests/_eln_fake.FakeELN`` as the
transport — the same fake the ELN wiring suites use — so the value must
reach the wire, and the process must end at eln_draft with
``needs_approval``: the person's approval decides the write, never the
automation.

CONTROL: a bare ``run NAME`` (no parameters) still behaves exactly as
the existing suites pin.
"""
import json
import sys
import types

import pytest

from _eln_fake import FAKE_URL, FakeELN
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


def _propose(home, name="auto-el") -> None:
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    assert agent_cli.main(["automations", "propose", name, "s1", "s2"]) == 0


def _use_real_eln(monkeypatch, tmp_path):
    """The REAL eln_tools with the in-process fake as transport, injected
    through the _transport argument the tool reads only for a callable."""
    home = tmp_path / "elnhome"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "tester")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store, credentials
    trust_store.forget_cached_keys()
    credentials.set_credential("CHEMOTION_API_TOKEN", "chemtoken_secret_XYZ",
                               store="file")
    # This test measures the KEY=VALUE parameters reaching the tool, not the
    # shape gate: a create is sent only for a captured shape
    # (delfin.lab.eln_probe), so the precondition is established the way an
    # operator establishes it.
    from _eln_fake import seed_captures
    monkeypatch.setenv("DELFIN_ELN_CAPTURE",
                       seed_captures(tmp_path / "captures"))
    fake = FakeELN()
    real = sys.modules.get("delfin.lab.eln_tools") \
        or __import__("delfin.lab.eln_tools", fromlist=["execute"])
    inner = real.execute

    def execute(name, arguments, permissions=None):
        args = dict(arguments or {})
        args["_transport"] = fake.send
        return inner(name, args, permissions)

    wrapper = types.ModuleType("delfin.lab.eln_tools")
    wrapper.execute = execute
    import delfin.lab as lab_pkg
    monkeypatch.setitem(sys.modules, "delfin.lab.eln_tools", wrapper)
    monkeypatch.setattr(lab_pkg, "eln_tools", wrapper)
    return fake


# --------------------------------------------------------------------------
# SHOULD-FIX 5: exec_module failing must be handled like any other failure
# --------------------------------------------------------------------------

def test_a_script_failing_at_import_records_the_fallback(home, capsys):
    """Base: the exception escapes cli.main (pytest.raises fires -> red).
    Branch: exit 1, the fallback row names the import error."""
    _propose(home)
    script = home / "state" / "automations" / "auto-el" / "script.py"
    script.write_text("import delfin_no_such_module_xyz\n", encoding="utf-8")
    # A script that is broken as generated: re-pinned, so the digest check
    # (which refuses a script changed after propose) lets it reach the load.
    am._pin_code(script.parent)
    try:
        code = agent_cli.main(["automations", "run", "auto-el"])
    except Exception as exc:                       # the base behaviour
        pytest.fail(f"exec_module failure escaped cli.main: {exc!r}")
    out = capsys.readouterr().out
    assert code == 1, out
    assert "manual way stands" in out, out
    runs = am.get_automation("auto-el").runs()
    assert len(runs) == 1 and runs[0]["used"] is False, runs
    assert "delfin_no_such_module_xyz" in runs[0]["why"], runs


# --------------------------------------------------------------------------
# SHOULD-FIX 4: KEY=VALUE parameters reach the process, through the real tool
# --------------------------------------------------------------------------

def test_run_passes_key_value_arguments_to_the_real_eln_tool(home,
                                                              monkeypatch,
                                                              capsys):
    """Base: exit 2 with the usage line (red for the named reason).
    Branch: eln_find searches for the collection the person typed, the
    process stops at eln_draft with needs_approval, and the run records
    why — the write still needs the person's own approval."""
    _propose(home)
    fake = _use_real_eln(monkeypatch, home)
    code = agent_cli.main([
        "automations", "run", "auto-el",
        "collection=Synthesis 2026", "element=sample", "id=11",
        "name=automation draft"])
    out = capsys.readouterr().out
    assert code == 1, f"expected the draft to need approval, exit {code}: {out}"
    sent = [c for c in fake.calls
            if c["method"] == "POST" and c["path"].startswith("/api/v1/search/")]
    assert sent, f"no search reached the wire: {[c['path'] for c in fake.calls]}"
    body = sent[0]["body"]
    # The parameter's route: eln_find resolved the typed collection LABEL
    # to the fake's collection, so the search body carries that collection's
    # id. Without the KEY=VALUE parameter the body has no collection_id.
    assert body.get("collection_id") == fake.own[0]["id"], (
        f"the KEY=VALUE collection did not reach the request: {body}")
    runs = am.get_automation("auto-el").runs()
    assert len(runs) == 1 and runs[0]["used"] is False, runs
    assert "needs_approval" in json.dumps(runs[0]["why"]) or \
        "approve" in runs[0]["why"].lower(), runs


def test_control_run_without_arguments_still_works(home, monkeypatch, capsys):
    """The bare `run NAME` keeps its pinned behaviour (passes on base)."""
    _propose(home)
    import delfin.lab.eln_tools  # real: makes delfin.lab.eln_tools exist
    import delfin.lab as lab_pkg
    fake = types.ModuleType("delfin.lab.eln_tools")
    fake.execute = lambda name, args, permissions=None: json.dumps(
        {"step": name, "ok": True})
    monkeypatch.setitem(sys.modules, "delfin.lab.eln_tools", fake)
    monkeypatch.setattr(lab_pkg, "eln_tools", fake)
    code = agent_cli.main(["automations", "run", "auto-el"])
    out = capsys.readouterr().out
    assert code == 0, out
    assert "4 steps in one call" in out, out
