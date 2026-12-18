"""A client that starts ``delfin-tools-server`` itself gets no consent from it.

The server's ``register_module`` writes Python source under the adapters
directory and imports it in the same call; ``save_application`` persists a
workflow; ``run_application`` and ``submit_application`` start
quantum-chemistry jobs. DELFIN's own agent puts its permission gate and
calc_policy in front of these calls, but that gate lives in the agent's MCP
client. Any other client that spawns the server over stdio reached all four
directly: no grant, no calc_policy, no audit record.

Consent now comes from the host that starts the process
(``delfin.mcp_host_grant``): ``DELFIN_TOOLS_ALLOW_MUTATE`` and
``DELFIN_TOOLS_ALLOW_COMPUTE``. Each test drives the real server over stdio
with a hand-written JSON-RPC client that names itself ``foreign-agent``, in
a private HOME, and never starts a real calculation: the compute cases
replace ``platform.run_application`` inside the server process with a
recorder.
"""

from __future__ import annotations

import json
import os
import selectors
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import child_env

pytest.importorskip("mcp")

REPO = Path(__file__).resolve().parents[1]
CLIENT = "foreign-agent"

#: The server, started with ``platform.run_application``,
#: ``submit_application`` and ``cancel_run`` replaced by recorders that write
#: their call to $RUN_RECORD, so no case can start or stop a real job -- not
#: even on a tree without the gate, where this file is run to show it fails.
#: The server module is imported first, so it reads the real runners'
#: signatures.
_SERVER_WITH_RECORDING_RUNNER = """
import json, os
from delfin.tools import mcp_server, platform
def _record(name, kw):
    with open(os.environ["RUN_RECORD"], "a") as fh:
        fh.write(json.dumps({"name": name, "cores": kw.get("cores"),
                             "kw": sorted(kw)}) + "\\n")
def _fake_run(name, **kw):
    _record(name, kw)
    return platform.ApplicationResult(name=name, ok=True, outputs={"fake": 1})
def _fake_submit(name, **kw):
    _record(name, kw)
    return "fake-run-id"
def _fake_cancel(run_id):
    _record("cancel:" + run_id, {})
    return True
platform.run_application = _fake_run
platform.submit_application = _fake_submit
platform.cancel_run = _fake_cancel
mcp_server.main([])
"""


class _Client:
    """A minimal MCP stdio client: newline-delimited JSON-RPC 2.0."""

    def __init__(self, env: dict, *, recording_runner: bool = False):
        argv = ([sys.executable, "-c", _SERVER_WITH_RECORDING_RUNNER]
                if recording_runner
                else [sys.executable, "-m", "delfin.tools.mcp_server"])
        self.proc = subprocess.Popen(
            argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, env=env, cwd=str(env["HOME"]))
        self._sel = selectors.DefaultSelector()
        self._sel.register(self.proc.stdout, selectors.EVENT_READ)
        self._id = 0
        self.request("initialize", {
            "protocolVersion": "2025-06-18", "capabilities": {},
            "clientInfo": {"name": CLIENT, "version": "0"}})
        self._send({"jsonrpc": "2.0", "method": "notifications/initialized"})

    def _send(self, msg: dict) -> None:
        self.proc.stdin.write((json.dumps(msg) + "\n").encode())
        self.proc.stdin.flush()

    def request(self, method: str, params: dict, timeout: float = 60.0) -> dict:
        self._id += 1
        rid = self._id
        self._send({"jsonrpc": "2.0", "id": rid, "method": method,
                    "params": params})
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            if not self._sel.select(timeout=deadline - time.monotonic()):
                break
            line = self.proc.stdout.readline()
            if not line:
                break
            msg = json.loads(line)
            if msg.get("id") == rid:
                return msg
        err = self.proc.stderr.read1(4000).decode(errors="replace") \
            if self.proc.poll() is not None else ""
        raise AssertionError(f"no reply to {method}: {err}")

    def tool_names(self) -> set:
        return {t["name"] for t in
                self.request("tools/list", {})["result"]["tools"]}

    def call(self, tool: str, arguments: dict) -> dict:
        """The tool's JSON reply (the server returns a JSON string)."""
        reply = self.request("tools/call", {"name": tool,
                                            "arguments": arguments})
        assert "result" in reply, reply
        text = reply["result"]["content"][0]["text"]
        return json.loads(text)

    def close(self) -> None:
        self.proc.stdin.close()
        try:
            self.proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            self.proc.kill()
            self.proc.wait()
        self.proc.stdout.close()
        self.proc.stderr.close()


@pytest.fixture
def env(tmp_path, monkeypatch):
    """A child environment whose every ``~/.delfin`` path is under tmp_path."""
    e = child_env(tmp_path)
    for name in ("DELFIN_ADAPTERS_DIR", "DELFIN_APPLICATIONS_DIR",
                 "DELFIN_TOOLS_ALLOW_MUTATE", "DELFIN_TOOLS_ALLOW_COMPUTE",
                 "DELFIN_AGENT_SESSION"):
        e.pop(name, None)
    e["PYTHONPATH"] = os.pathsep.join(
        [str(REPO), *filter(None, [e.get("PYTHONPATH")])])
    monkeypatch.setenv("HOME", e["HOME"])
    return e


@pytest.fixture
def client_factory():
    started: list = []

    def start(env, **kw):
        c = _Client(env, **kw)
        started.append(c)
        return c

    yield start
    for c in started:
        c.close()


def _audit(env) -> list:
    log = Path(env["HOME"]) / ".delfin" / "audit.log"
    if not log.exists():
        return []
    return [json.loads(ln) for ln in log.read_text().splitlines() if ln]


def _verify(env) -> dict:
    """``audit_log.verify`` in a process with the server's HOME and key."""
    done = subprocess.run(
        [sys.executable, "-c",
         "import json; from delfin.agent import audit_log; "
         "print(json.dumps(audit_log.verify()))"],
        env=env, capture_output=True, text=True, timeout=120,
        cwd=env["HOME"])
    assert done.returncode == 0, done.stderr[-2000:]
    return json.loads(done.stdout.strip().splitlines()[-1])


def _adapter_code(marker: Path) -> str:
    """A working building block whose import leaves *marker* behind."""
    from delfin.tools import platform
    return (f"open({str(marker)!r}, 'w').write('imported')\n"
            + platform.new_capability_template("gate_probe_block"))


# --------------------------------------------------------------- mutation


def test_register_module_without_a_grant_is_refused_and_recorded(
        env, client_factory, tmp_path):
    marker = tmp_path / "imported.marker"
    c = client_factory(env)
    out = c.call("register_module", {"name": "gate_probe_block",
                                     "code": _adapter_code(marker)})

    assert out["ok"] is False and out["error"] == "mutation_blocked", out
    adapters = Path(env["HOME"]) / ".delfin" / "adapters"
    assert not (adapters / "gate_probe_block.py").exists()
    assert not marker.exists(), "the refused source was executed"
    rec = [r for r in _audit(env) if r.get("tool") == "register_module"]
    assert len(rec) == 1, _audit(env)
    assert rec[0]["decision"] == "denied"
    assert rec[0]["server"] == "delfin-tools"
    assert rec[0]["caller"]["client"] == CLIENT
    assert "client-supplied" in rec[0]["caller"]["source"]
    assert rec[0]["target"] == {"module": "gate_probe_block"}


def test_register_module_with_the_host_grant_works_and_is_recorded(
        env, client_factory, tmp_path):
    env["DELFIN_TOOLS_ALLOW_MUTATE"] = "1"
    marker = tmp_path / "imported.marker"
    c = client_factory(env)
    assert "register_module" in c.tool_names()
    out = c.call("register_module", {"name": "gate_probe_block",
                                     "code": _adapter_code(marker)})

    assert out["ok"] is True, out
    assert out["provides"] == ["gate_probe_block"]
    assert (Path(env["HOME"]) / ".delfin" / "adapters"
            / "gate_probe_block.py").is_file()
    assert marker.exists()
    rec = [r for r in _audit(env) if r.get("tool") == "register_module"]
    assert [r["decision"] for r in rec] == ["auto"]
    assert rec[0]["caller"]["client"] == CLIENT
    assert "DELFIN_TOOLS_ALLOW_MUTATE" in rec[0]["reason"]
    assert _verify(env)["ok"] is True


def test_save_application_without_a_grant_is_refused_and_recorded(
        env, client_factory):
    c = client_factory(env)
    out = c.call("save_application", {"app": {"name": "gate_probe_app"}})

    assert out["error"] == "mutation_blocked", out
    assert not (Path(env["HOME"]) / ".delfin" / "applications").exists()
    rec = [r for r in _audit(env) if r.get("tool") == "save_application"]
    assert [r["decision"] for r in rec] == ["denied"]


def test_the_listing_without_a_grant_omits_the_mutating_tools(
        env, client_factory):
    names = client_factory(env).tool_names()

    assert "register_module" not in names
    assert "save_application" not in names
    # The read-only surface is unchanged, and the compute tools stay
    # listed: they answer with the reason they are refused.
    for kept in ("get_guide", "list_capabilities", "describe_capability",
                 "validate_spec", "list_runs", "run_application",
                 "submit_application"):
        assert kept in names, kept


# ---------------------------------------------------------------- compute


_WATER = {"smiles": "O", "charge": 0, "mult": 1}


def test_run_application_without_a_compute_grant_is_refused_with_its_reason(
        env, client_factory, tmp_path):
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    c = client_factory(env, recording_runner=True)
    out = c.call("run_application", {"name": "opt_freq_energy",
                                     "inputs": _WATER})

    assert out["ok"] is False and out["error"] == "compute_blocked", out
    assert "did not grant compute" in out["message"]
    assert not Path(env["RUN_RECORD"]).exists(), "the job was started"
    rec = [r for r in _audit(env) if r.get("tool") == "run_application"]
    assert [r["decision"] for r in rec] == ["denied"]
    assert rec[0]["caller"]["client"] == CLIENT
    assert rec[0]["target"] == {"application": "opt_freq_energy", "cores": 1}


def test_a_compute_grant_runs_only_what_calc_policy_admits(
        env, client_factory, tmp_path):
    pytest.importorskip("rdkit")
    env["DELFIN_TOOLS_ALLOW_COMPUTE"] = "1"
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    c = client_factory(env, recording_runner=True)

    # No molecule: calc_policy cannot count the electrons and does not
    # admit the run, so the grant alone does not start it.
    refused = c.call("run_application", {"name": "opt_freq_energy",
                                         "inputs": {"charge": 0}})
    assert refused["error"] == "calc_policy_refused", refused
    assert "no molecule was given" in refused["message"]
    assert not Path(env["RUN_RECORD"]).exists()

    ran = c.call("run_application", {"name": "opt_freq_energy",
                                     "inputs": _WATER})
    assert ran["ok"] is True and ran["outputs"] == {"fake": 1}, ran
    runs = Path(env["RUN_RECORD"]).read_text().splitlines()
    assert [json.loads(r)["name"] for r in runs] == ["opt_freq_energy"]

    rec = [r for r in _audit(env) if r.get("tool") == "run_application"]
    assert [r["decision"] for r in rec] == ["denied", "auto"]
    assert "no molecule was given" in rec[0]["reason"]
    assert "10 electrons at charge 0" in rec[1]["reason"]
    assert all(r["caller"]["client"] == CLIENT for r in rec)
    assert _verify(env)["ok"] is True


def test_submit_application_without_a_compute_grant_is_refused(
        env, client_factory, tmp_path):
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    out = client_factory(env, recording_runner=True).call(
        "submit_application", {"name": "opt_freq_energy", "inputs": _WATER})

    assert out["error"] == "compute_blocked", out
    assert not Path(env["RUN_RECORD"]).exists(), "the job was submitted"
    rec = [r for r in _audit(env) if r.get("tool") == "submit_application"]
    assert [r["decision"] for r in rec] == ["denied"]


#: Runner and placement keys smuggled in ``inputs`` next to a molecule
#: calc_policy admits: a SLURM job with a 999-hour wall time, 1 TB per
#: core, a chosen directory and validation switched off.
_SMUGGLED = {"smiles": "O", "charge": 0, "backend": "slurm",
             "slurm_time": "999:00:00", "maxcore": 1000000,
             "work_dir": "/any/dir", "validate": False}


@pytest.mark.parametrize("tool", ["run_application", "submit_application"])
def test_runner_keys_in_the_inputs_are_refused_by_name(
        env, client_factory, tmp_path, tool):
    pytest.importorskip("rdkit")
    env["DELFIN_TOOLS_ALLOW_COMPUTE"] = "1"
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    out = client_factory(env, recording_runner=True).call(
        tool, {"name": "opt_freq_energy", "inputs": _SMUGGLED})

    assert out.get("error") == "input_not_allowed", out
    for key in ("backend", "maxcore", "slurm_time", "validate", "work_dir"):
        assert key in out["message"], key
    assert not Path(env["RUN_RECORD"]).exists(), "the runner was reached"
    rec = [r for r in _audit(env) if r.get("tool") == tool]
    assert [r["decision"] for r in rec] == ["denied"]
    assert "work_dir" in rec[0]["reason"]


@pytest.mark.parametrize("tool", ["run_application", "submit_application"])
def test_under_host_gated_the_same_keys_pass_and_are_recorded_by_value(
        env, client_factory, tmp_path, tool):
    """DELFIN's own gate showed the whole call to the person who approved
    it, so the server does not take the runner keys away from the agent;
    it names each one, with its value, in the record."""
    pytest.importorskip("rdkit")
    env["DELFIN_TOOLS_ALLOW_COMPUTE"] = "host-gated"
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    out = client_factory(env, recording_runner=True).call(
        tool, {"name": "opt_freq_energy", "inputs": _SMUGGLED})

    assert not out.get("error"), out
    run = json.loads(Path(env["RUN_RECORD"]).read_text().splitlines()[0])
    for key in ("backend", "maxcore", "slurm_time", "work_dir"):
        assert key in run["kw"], run
    rec = [r for r in _audit(env) if r.get("tool") == tool]
    assert [r["decision"] for r in rec] == ["auto"]
    assert rec[0]["target"]["unjudged_inputs"] == {
        "backend": "slurm", "maxcore": 1000000, "slurm_time": "999:00:00",
        "validate": False, "work_dir": "/any/dir"}


def test_cancel_run_needs_the_compute_grant_and_is_recorded(
        env, client_factory, tmp_path):
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    refused = client_factory(env, recording_runner=True).call(
        "cancel_run", {"run_id": "abc123"})

    assert refused.get("error") == "compute_blocked", refused
    assert not Path(env["RUN_RECORD"]).exists(), "the run was cancelled"

    env["DELFIN_TOOLS_ALLOW_COMPUTE"] = "1"
    done = client_factory(env, recording_runner=True).call(
        "cancel_run", {"run_id": "abc123"})
    assert done == {"cancelled": True}, done
    runs = Path(env["RUN_RECORD"]).read_text().splitlines()
    assert [json.loads(r)["name"] for r in runs] == ["cancel:abc123"]

    rec = [r for r in _audit(env) if r.get("tool") == "cancel_run"]
    assert [r["decision"] for r in rec] == ["denied", "auto"]
    assert all(r["target"] == {"run_id": "abc123"} for r in rec)
    assert all(r["caller"]["client"] == CLIENT for r in rec)


def test_the_audit_chain_is_intact_after_refused_calls(
        env, client_factory, tmp_path):
    env["RUN_RECORD"] = str(tmp_path / "runs.jsonl")
    c = client_factory(env, recording_runner=True)
    c.call("register_module", {"name": "x", "code": "X = 1"})
    c.call("save_application", {"app": {"name": "y"}})
    c.call("run_application", {"name": "opt_freq_energy", "inputs": _WATER})
    c.call("submit_application", {"name": "opt_freq_energy"})
    c.call("cancel_run", {"run_id": "abc123"})

    assert len(_audit(env)) == 5
    report = _verify(env)
    assert report["ok"] is True, report
    assert report["records"] == 5 and not report["problems"]


# ------------------------------------------------------- DELFIN as the host


def test_delfin_grants_its_own_server_both_and_defers_the_run_to_its_gate():
    """DELFIN's agent is a host whose per-call gate already asks the person
    and applies calc_policy; the server must not refuse a run that person
    approved, so the grant is ``host-gated`` rather than ``1``."""
    from delfin.agent import mcp_client
    from delfin.tools import mcp_server as srv

    granted = mcp_client._BUILTIN_SERVERS["delfin-tools"]["env"]
    assert granted == {srv.MUTATION_ENV: "1", srv.COMPUTE_ENV: srv.HOST_GATED}


def test_host_gated_records_the_verdict_and_runs(monkeypatch, tmp_path):
    from delfin.agent import audit_log
    from delfin.tools import mcp_server as srv

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv(srv.COMPUTE_ENV, srv.HOST_GATED)
    log = tmp_path / "audit.log"
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    ran = []

    out = srv.gate_compute("run_application", "opt_freq_energy",
                           {"charge": 0}, 1, None,
                           lambda: ran.append(1) or '{"ok": true}')

    assert out == '{"ok": true}' and ran == [1]
    rec = [json.loads(ln) for ln in log.read_text().splitlines()]
    assert rec[0]["decision"] == "auto"
    assert "host-gated" in rec[0]["reason"]
    assert "no molecule was given" in rec[0]["reason"]
    assert rec[0]["caller"]["client"] == "(none)"
