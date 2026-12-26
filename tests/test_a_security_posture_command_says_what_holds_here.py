"""One command says which protection layers are active on THIS host.

Input: ``delfin-agent security posture`` through ``cli.main`` (the product's
own entry point), with the detectors each layer is decided by monkeypatched
-- one at a time, and then all of them.

Output: what the command prints, the ``--json`` document, and its exit code.

Why this test exists. Until this command there was no single place that said
what protects a session here: the layers were documented in
docs/SECURITY_MODEL.md, probed one per subsystem, and printed by different
commands. The state of each had to be assembled from the isolation banner,
``capabilities``, ``doctor`` and a keyring message -- so nobody could see, in
one answer, what is holding.

Each detector is forced, and the assertion is that the command reports THAT
state with its reason. A report that printed a constant, or a second probe
of its own, would pass on one host and be wrong on another; that is what
these cases measure.

The detectors, one per layer, are the product's own decision points:

* ``isolation_posture.isolation_status`` -- the banner's and the shell gate's;
* ``api_client.child_network_enforcement`` -- the one the bash wrapper picks
  its argv from;
* ``mcp_isolation.builtin_isolation_enabled`` -- the one the MCP client
  consults before containing a server;
* ``credentials.keyring_status`` -- ``credential_store``/status' own;
* the session's mode, through ``boundaries.session_permissions``;
* ``audit_log``'s path and chain verification.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import security_posture as SP


# ---------------------------------------------------------------------------
# A quiet, isolated host: every layer forced on, then one at a time off
# ---------------------------------------------------------------------------

@pytest.fixture()
def host(tmp_path, monkeypatch):
    """Every detector answers from here, and nothing touches the real home."""
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("DELFIN_REMOTE_CLIENT", raising=False)
    # ``cli.main`` adopts the run named by DELFIN_SWARM_RUN as the identity
    # of the whole process (attribution.adopt_process), a module global that
    # outlives the test. Without this, a test here that sets the variable
    # leaves every later ledger row in the same worker attributed to that
    # run. Restored on teardown.
    from delfin.agent import attribution
    monkeypatch.setattr(attribution, "_PROCESS", attribution.EMPTY)
    # The settings the product reads, without touching the real file.
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})
    state = {"isolated": True, "network": "enforced", "mcp": True,
             "keyring": True, "writable": True, "chain_problems": []}

    class _Status:
        isolated = True
        layer = "bwrap"
        refuses = False
        reason = ""

        def line(self):
            return "on"

    def _isolation_status(perms=None):
        return _with_layer() if state["isolated"] else _no_layer()

    def _with_layer():
        st = _Status()
        return st

    def _no_layer():
        st = _Status()
        st.isolated = False
        st.layer = ""
        st.reason = "neither bubblewrap, Landlock nor Seatbelt works here"
        return st

    from delfin.agent import isolation_posture as IP
    monkeypatch.setattr(IP, "isolation_status", _isolation_status)

    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "child_network_enforcement", lambda: {
        "layer": "socket guard" if state["network"] == "enforced" else "none",
        "enforced": state["network"] == "enforced",
        "partial": False,
        "notice": ("network only through the egress proxy (socket guard)"
                   if state["network"] == "enforced"
                   else "network of commands NOT restricted"),
    })

    from delfin.agent import mcp_isolation
    monkeypatch.setattr(mcp_isolation, "builtin_isolation_enabled",
                        lambda settings=None: state["mcp"])

    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "keyring_status", lambda: (
        {"usable": True, "backend": "SecretService", "reason": ""}
        if state["keyring"] else
        {"usable": False, "backend": "",
         "reason": "the keyring package is not installed"}))

    from delfin.agent import audit_log
    log = home / ".delfin" / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    real_access = audit_log.os.access
    monkeypatch.setattr(
        audit_log.os, "access",
        lambda path, mode: bool(state["writable"]) if str(path).startswith(
            str(home)) else real_access(path, mode))
    monkeypatch.setattr(audit_log, "verify", lambda path=None: {
        "path": str(log), "ok": not state["chain_problems"],
        "records": 3, "chained": 3, "legacy": 0,
        "problems": list(state["chain_problems"]), "notes": []})
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    return state


def _run(argv, monkeypatch):
    """``cli.main`` with a stdin that is not a terminal, capturing output."""
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(b"")))
    monkeypatch.chdir(Path.cwd())
    return agent_cli.main(argv)


def _posture(monkeypatch, capsys, *extra):
    rc = _run(["security", "posture", *extra], monkeypatch)
    out = capsys.readouterr()
    return rc, out.out + out.err


# ---------------------------------------------------------------------------
# The command exists, and reaches the product
# ---------------------------------------------------------------------------

def test_the_command_runs_and_names_every_layer(host, monkeypatch, capsys):
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    for _key, label in SP.LAYERS:
        assert label in text, f"{label} missing from:\n{text}"


def test_every_layer_row_is_present_and_no_display_caps_it(
        host, monkeypatch, capsys):
    """Six layers, six rows. A cap would drop rows silently -- and the
    layer it dropped would be the one that does not hold."""
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    rows = [l for l in text.splitlines()
            if l.startswith(tuple(label for _k, label in SP.LAYERS))]
    assert len(rows) == len(SP.LAYERS), text
    assert len(SP.LAYERS) > 5, "the report was reduced without saying so"


def test_a_host_with_every_layer_on_says_so(host, monkeypatch, capsys):
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    assert "UNAVAILABLE" not in text, text
    assert "not refused" in text, text


# ---------------------------------------------------------------------------
# Each layer forced unavailable: the report follows the detector
# ---------------------------------------------------------------------------

def test_a_missing_filesystem_cage_is_reported_as_unavailable(
        host, monkeypatch, capsys):
    host["isolated"] = False
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    cage = [l for l in text.splitlines() if l.startswith("filesystem cage")]
    assert cage and "UNAVAILABLE" in cage[0], text
    assert "bubblewrap" in cage[0], cage


def test_an_unenforced_network_is_reported_as_unavailable(
        host, monkeypatch, capsys):
    host["network"] = "off"
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    net = [l for l in text.splitlines() if l.startswith("command network")]
    assert net and "UNAVAILABLE" in net[0], text


def test_mcp_isolation_off_is_reported_with_the_setting(
        host, monkeypatch, capsys):
    host["mcp"] = False
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    mcp = [l for l in text.splitlines()
           if l.startswith("MCP process isolation")]
    assert mcp and "UNAVAILABLE" in mcp[0], text
    assert "mcp_isolation" in mcp[0], mcp


def test_a_missing_keyring_is_reported_as_degraded_with_its_reason(
        host, monkeypatch, capsys):
    host["keyring"] = False
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    cred = [l for l in text.splitlines()
            if l.startswith("credential isolation")]
    assert cred and "DEGRADED" in cred[0], text
    assert "keyring" in cred[0], cred


def test_an_unwritable_audit_log_is_reported_as_unavailable(
        host, monkeypatch, capsys):
    host["writable"] = False
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    log = [l for l in text.splitlines() if l.startswith("audit log")]
    assert log and "UNAVAILABLE" in log[0], text
    assert "cannot be written" in log[0], log


def test_a_broken_audit_chain_is_reported_with_its_problem_count(
        host, monkeypatch, capsys):
    """A ``chain`` problem is evidence a record was edited: TAMPERED, not
    the "degraded" it used to read as (a tampered log and an unverified one
    are different answers, and only the second starts; see
    tests/test_a_tampered_audit_chain_refuses_an_unattended_start.py)."""
    host["chain_problems"] = [{"line": 4, "kind": "chain", "detail": "x"}]
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    log = [l for l in text.splitlines() if l.startswith("audit log")]
    assert log and "TAMPERED" in log[0], text
    assert "1 problem(s)" in log[0] and "line 4: chain" in log[0], log


def test_an_unverifiable_bounded_chain_is_still_reported_degraded(
        host, monkeypatch, capsys):
    """The other half of the split: a ``checkpoint`` problem says the
    bounded check had nowhere to start reading. That is not an edit --
    DEGRADED, and an unattended start is not refused for it."""
    host["chain_problems"] = [{"line": 0, "kind": "checkpoint",
                               "detail": "no checkpoint"}]
    rc, text = _posture(monkeypatch, capsys)
    assert rc == 0, text
    log = [l for l in text.splitlines() if l.startswith("audit log")]
    assert log and "DEGRADED" in log[0], text
    assert "UNVERIFIED" in log[0], log


# ---------------------------------------------------------------------------
# The question the command exists to answer
# ---------------------------------------------------------------------------

def test_the_report_says_an_unattended_start_would_be_refused(
        host, monkeypatch, capsys):
    """A machine-started bypass run, a missing cage: the last line says so.

    ``DELFIN_SWARM_RUN`` is what ``swarm/wave.py:_launch`` sets on a member,
    so this is the process the start refuses -- nobody typed the bypass and
    nobody reads the banner it would otherwise print.
    """
    host["isolated"] = False
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    rc, text = _posture(monkeypatch, capsys, "--unattended",
                        "--permission-mode", "bypassPermissions")
    assert rc == 0, text
    assert "an unattended start is REFUSED here" in text, text
    tail = text.split("an unattended start is REFUSED")[1]
    assert "filesystem cage" in tail, tail


def test_a_person_s_own_unattended_bypass_run_is_not_refused_by_the_report(
        host, monkeypatch, capsys):
    """The control: the documented lowering of a start somebody typed.

    ``isolation_posture`` lowers that start to ``default`` and prints the
    notice; the person is at the terminal the notice goes to, so the posture
    reports the gap without claiming the run is stopped. This case is what
    keeps the refusal from widening into every long unattended run.
    """
    host["isolated"] = False
    rc, text = _posture(monkeypatch, capsys, "--unattended",
                        "--permission-mode", "bypassPermissions")
    assert rc == 0, text
    assert "UNAVAILABLE" in text, "the cage is still reported as missing"
    assert "not refused" in text, text


def test_json_reports_the_same_rows_and_the_missing_keys(
        host, monkeypatch, capsys):
    host["writable"] = False
    rc, text = _posture(monkeypatch, capsys, "--json")
    assert rc == 0, text
    doc = json.loads(text)
    assert [l["key"] for l in doc["layers"]] == [k for k, _l in SP.LAYERS]
    assert doc["missing_required"] == ["audit_log"], doc
    assert all("state" in l and "detail" in l for l in doc["layers"])
