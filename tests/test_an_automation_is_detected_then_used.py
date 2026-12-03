"""An automation is detected, stored, and then USED (package a1).

Red on origin/main, for the reason it names: ``delfin.agent.automations``
does not exist there and ``delfin-agent automations`` is not a
subcommand of ``delfin.agent.cli.main``, so collection of the module
under test fails on the base and every case here errors — that is the
red. The CONTROL lives in its own file
(``tests/test_a_repeated_process_control_refuses_a_retry.py``): a control
inside THIS file could never pass on the base, because the file's own
import fails collection there.

Everything runs through ``cli.main`` (the real entry point), never by
importing a helper and calling it as if the product reached it. The ELN
far end is ``tests/_eln_fake.py``: an in-process transport, no socket,
the same fixture the ELN wiring tests drive.
"""
import json
import sys
import types
from pathlib import Path

import pytest

from delfin.agent import automations as am
from delfin.agent import tool_trace
from delfin.agent import cli as agent_cli

#: The two real cases: the same 4-step ELN process, recorded twice by
#: ``tool_trace.record`` — the same writer the agent's real turns use.
SEQ = ["eln_find", "eln_read", "eln_draft", "eln_attach"]


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    # The CLI reads state_root() at call time, so the environment decides
    # where automations live; nothing here touches a real home directory.
    (tmp_path / "state").mkdir()
    # The recorder writes to tool_trace._DIR at call time; pointing the
    # module's own store at the test's traces dir keeps the REAL recorder
    # and the REAL reader on the path, without touching this machine.
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "traces")
    (tmp_path / "traces").mkdir()
    return tmp_path


def _record_session(session: str, steps, *, ok=True) -> None:
    """One session trace, written through the real recorder."""
    for step in steps:
        tool_trace.record(session, tool=step, tool_input={"element": "sample"},
                          output="{}", ok=ok)


def test_detection_of_two_real_sessions(home):
    """Two sessions with the same 4-step shape -> exactly one proposal."""
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    sequence = am.detect_automation("s1", "s2")
    assert sequence == "-".join(SEQ), (
        f"the shared process shape must be {'-'.join(SEQ)}, got {sequence!r}")


def test_detection_refuses_two_different_shapes(home):
    """Two DIFFERENT processes are not an automation: 0 proposals."""
    _record_session("s1", SEQ)
    _record_session("s2", ["eln_find", "eln_read", "eln_pending",
                                 "eln_attach"])
    assert am.detect_automation("s1", "s2") is None


def test_cli_propose_writes_script_skill_test_provenance(home):
    """cli.main propose -> the four files, version 1, real provenance."""
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    state = home / "state"
    code = agent_cli.main([
        "automations", "propose", "auto-eln-review", "s1", "s2"])
    assert code == 0
    base = state / "automations" / "auto-eln-review"
    for name in ("script.py", "SKILL.md", "test_replay.py",
                 "provenance.json", "runs.jsonl", "version"):
        assert (base / name).is_file(), f"missing {name} in the proposal"
    assert (base / "version").read_text().strip() == "1"
    provenance = json.loads((base / "provenance.json").read_text())
    assert provenance["sessions"] == ["s1", "s2"], (
        "the provenance must name the two real sessions the process "
        "was learned from")
    # version 2 on re-propose: never overwrite, bump.
    code = agent_cli.main([
        "automations", "propose", "auto-eln-review", "s1", "s2"])
    assert code == 0
    assert (base / "version").read_text().strip() == "2"


def test_cli_propose_refuses_two_different_shapes(home):
    """cli.main propose with no shared process: exit 1, nothing stored."""
    _record_session("s1", SEQ)
    _record_session("s2", ["eln_find", "eln_read", "eln_pending",
                                 "eln_attach"])
    code = agent_cli.main([
        "automations", "propose", "auto-eln-review", "s1", "s2"])
    assert code == 1
    assert not (home / "state" / "automations" / "auto-eln-review").exists()


def test_cli_run_runs_whole_process_in_one_call(home, monkeypatch, capsys):
    """cli.main run NAME: the whole process, one call, one run row."""
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    # The script runs the real ELN tools, with the fake transport as the
    # far end: the run record must show a GREEN four-step process.
    # The script does `from delfin.lab import eln_tools`, which reads the
    # PACKAGE ATTRIBUTE first when the real module was already imported
    # earlier in this process (conftest, the ELN wiring suites). Import the
    # real one so the attribute exists, then patch BOTH seams.
    import delfin.lab.eln_tools  # real: makes delfin.lab.eln_tools exist
    import delfin.lab as lab_pkg
    fake = types.ModuleType("delfin.lab.eln_tools")
    fake.execute = lambda name, args, permissions=None: json.dumps(
        {"step": name, "ok": True})
    monkeypatch.setitem(sys.modules, "delfin.lab.eln_tools", fake)
    monkeypatch.setattr(lab_pkg, "eln_tools", fake)
    code = agent_cli.main(["automations", "run", "auto-eln-review"])
    assert code == 0
    out = capsys.readouterr().out
    assert "4 steps in one call" in out, out
    runs = am.get_automation("auto-eln-review").runs()
    assert len(runs) == 1
    assert runs[0]["used"] is True
    assert runs[0]["ok"] is True


def test_cli_run_falls_back_and_records_why(home, monkeypatch, capsys):
    """cli.main run NAME with the process failing: fallback row, exit 1."""
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    # The script does `from delfin.lab import eln_tools`, which reads the
    # PACKAGE ATTRIBUTE first when the real module was already imported
    # earlier in this process. Import the real one, then patch BOTH seams —
    # the package attribute and sys.modules — the same as the green test.
    import delfin.lab.eln_tools  # real: makes delfin.lab.eln_tools exist
    import delfin.lab as lab_pkg
    fake = types.ModuleType("delfin.lab.eln_tools")
    def broken(name, args, permissions=None):
        raise RuntimeError("no ELN address configured")
    fake.execute = broken
    monkeypatch.setitem(sys.modules, "delfin.lab.eln_tools", fake)
    monkeypatch.setattr(lab_pkg, "eln_tools", fake)
    code = agent_cli.main(["automations", "run", "auto-eln-review"])
    assert code == 1
    out = capsys.readouterr().out
    assert "manual way stands" in out, out
    runs = am.get_automation("auto-eln-review").runs()
    assert len(runs) == 1
    assert runs[0]["used"] is False
    assert "no ELN address configured" in runs[0]["why"]


def test_dashboard_rows_more_rows_than_the_display_cap(home, monkeypatch):
    """The listing is capped: the test drives MORE rows than the cap,
    so the cap is measured, not assumed (a count shown to a person
    needs a test with more rows than any display cap)."""
    from delfin.dashboard import automations_panel
    state = home / "state"
    made = automations_panel.DISPLAY_CAP + 5
    for i in range(made):
        _record_session(f"a{i}", SEQ)
        _record_session(f"b{i}", SEQ)
        agent_cli.main([
            "automations", "propose", f"auto-{i:03d}", f"a{i}", f"b{i}"])
        am.record_run(f"auto-{i:03d}", ok=True, version=1)
    rows = automations_panel.collect_rows()
    assert len(rows) == automations_panel.DISPLAY_CAP, (
        f"the display cap must hold: {len(rows)} rows shown of {made}")
    one = rows[0]
    assert one["name"] == "auto-000"
    assert one["version"] == 1
    assert one["provenance"] == ["a0", "b0"]
    assert one["runs"] == 1


def test_dashboard_rows_agree_with_the_stored_version(home):
    """A row that disagrees with version.json is the defect, not the row."""
    from delfin.dashboard import automations_panel
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    rows = automations_panel.collect_rows()
    assert len(rows) == 1
    stored = (home / "state" / "automations" / "auto-eln-review"
              / "version").read_text().strip()
    assert rows[0]["version"] == int(stored)


def test_panel_html_lists_the_automation_and_caps_its_count(home, monkeypatch):
    """format_panel_html is what the Agent tab renders (the tab wiring in
    tab_agent.py calls exactly this function). It must show a real row —
    name, version, the sessions it came from — and when more automations
    exist than the cap, say how many it left out instead of pretending.
    """
    from delfin.dashboard import automations_panel
    made = automations_panel.DISPLAY_CAP + 5
    for i in range(made):
        _record_session(f"a{i}", SEQ)
        _record_session(f"b{i}", SEQ)
        agent_cli.main([
            "automations", "propose", f"auto-{i:03d}", f"a{i}", f"b{i}"])
    html = automations_panel.format_panel_html()
    assert "auto-000" in html, html[:200]
    assert "v1" in html
    assert "a0, b0" in html, "the row must name the sessions it learned from"
    # At most DISPLAY_CAP automation rows in the HTML; the overflow is
    # stated, not silent.
    assert html.count("<b>auto-") == automations_panel.DISPLAY_CAP, (
        html.count("<b>auto-"))
    assert f"{made - automations_panel.DISPLAY_CAP} more not shown" in html


# ---------------------------------------------------------------------------
# The detector's own refusal cases. (The passes-on-both CONTROL is in
# tests/test_a_repeated_process_control_refuses_a_retry.py — it cannot
# live here, where the module-level import is the red.)
# ---------------------------------------------------------------------------
def test_one_step_sequence_is_refused():
    assert am.match_sequences(
        [{"tool": "eln_find"}],
        [{"tool": "eln_find"}]) is None


def test_two_step_sequence_is_a_retry_not_a_process():
    assert am.match_sequences(
        [{"tool": "eln_find"}, {"tool": "eln_read"}],
        [{"tool": "eln_find"}, {"tool": "eln_read"}]) is None


# ---------------------------------------------------------------------------
# verify: the stored replay test runs FOR REAL. A verify that only
# printed "steps replayed" without executing the test's assertions was
# the defect; these two cases are what tells the two apart.
# ---------------------------------------------------------------------------
def test_cli_verify_replays_both_real_sessions(home, capsys):
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    code = agent_cli.main(["automations", "verify", "auto-eln-review"])
    assert code == 0
    out = capsys.readouterr().out
    assert "verified against 2 real sessions" in out, out


def test_cli_verify_refuses_when_a_provenance_session_changed(home, capsys):
    """A trace that no longer shows the process must REFUSE the replay.

    This is the case that separates a real replay from a print: rewrite
    s2's trace to a different shape and the stored test's assertion
    fires — exit 1, no 'verified' line.
    """
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    (home / "traces" / "s2.jsonl").write_text("", encoding="utf-8")
    code = agent_cli.main(["automations", "verify", "auto-eln-review"])
    assert code == 1
    out = capsys.readouterr().out
    assert "replay refused" in out, out
    assert "verified" not in out, out


# ---------------------------------------------------------------------------
# accept: the proposed skill becomes discoverable ONLY after a person
# accepts it — the repo's own rule for learned skills, kept for learned
# automations.
# ---------------------------------------------------------------------------
def test_automation_skill_is_invisible_until_accepted_then_discoverable(
        home):
    from delfin.agent import skills
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    agent_cli.main(["automations", "propose", "auto-eln-review", "s1", "s2"])
    # Proposed is not live: routing must not see the skill yet.
    names = [sk.name for sk in skills.discover_skills()]
    assert "auto-eln-review" not in names, (
        "a proposed automation became live without a person accepting it")
    code = agent_cli.main(["automations", "accept", "auto-eln-review"])
    assert code == 0
    # After accept, the skill joins the EXISTING discovery roots — no
    # second registry: discover_skills finds it like any user skill.
    names = [sk.name for sk in skills.discover_skills()]
    assert "auto-eln-review" in names, (
        "accept installed the skill somewhere discovery never looks")


def test_list_on_a_fresh_state_root_says_none_are_stored(home, capsys):
    """A first-ever ``automations list`` is an answer, not a traceback.

    The state root exists but no automation was ever proposed, so the
    store directory does not exist yet. ``list`` is the first command a
    person runs on a fresh install; it must report that it holds nothing
    and exit 0, the way ``cli.main`` already words that branch.
    """
    assert not (home / "state" / "automations").exists()
    code = agent_cli.main(["automations", "list"])
    assert code == 0, f"listing an empty store must succeed, got {code}"
    assert "no automations stored" in capsys.readouterr().out


def test_a_re_propose_keeps_the_sessions_it_was_learned_from(home, capsys):
    """Re-proposing appends provenance; it does not replace it.

    ``propose``'s own docstring promises that a re-propose of the same name
    "bumps the version and appends to the provenance, never overwriting".
    A person re-proposing a refined process would otherwise lose the
    session ids the automation was first learned from — the record a later
    reader follows to go and read the real runs.
    """
    _record_session("s1", SEQ)
    _record_session("s2", SEQ)
    assert agent_cli.main(
        ["automations", "propose", "auto-eln-review", "s1", "s2"]) == 0
    first = am.get_automation("auto-eln-review")
    assert first is not None
    assert first.provenance == ["s1", "s2"], first.provenance

    # A second, refined proposal of the SAME name, detected from a later
    # pair of sessions that shares one id with the first (the CLI requires
    # two). The first session must not be lost to the re-propose.
    _record_session("s3", SEQ)
    assert agent_cli.main(
        ["automations", "propose", "auto-eln-review", "s2", "s3"]) == 0
    again = am.get_automation("auto-eln-review")
    assert again is not None
    assert again.version == 2, f"the version did not bump: {again.version}"
    assert again.provenance == ["s1", "s2", "s3"], (
        "the re-propose dropped the sessions it was first learned from: "
        f"{again.provenance}")
