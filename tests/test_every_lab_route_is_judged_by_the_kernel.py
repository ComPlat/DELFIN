"""Every route that can reach a lab device, and whether the kernel judges it.

One block per row of the route table in docs/design/lab-control.md (§3b).
A judged route has a refusal case (out of limit, unapproved or forbidden)
and an allowed control (in limit, approved). Every case runs on the
SIMULATOR through the product's real entry points: the agent tool
executor, the lab CLI, the operator handlers the dashboard tab calls, the
workflow coordinator, the edge node and the loop.

Routes 7 and 8 (a shell command of the agent imports the driver, or edits
the simulator's world file) never reach the kernel: they are held by the
cage the command runs in, which keeps the lab directory read-only. Their
tests run the agent's own ``bash`` tool under each cage layer this host
can run, with the lab inside the workspace.

Each test also asserts its own row in the table, so a table that drifts
from what is measured fails the route's test. No hardware, no network, no
service start.
"""

from __future__ import annotations

import re
import secrets
import subprocess
import sys
import time
from pathlib import Path

import pytest

from _lab_support import (approve_and_set, call, lab_fixture,  # noqa: F401
                          prepare_heating, sim)
from conftest import child_env, requires_a_working_sandbox

pytestmark = pytest.mark.usefixtures("lab")

#: Anchored to this file, not the process cwd.
DOC = Path(__file__).resolve().parents[1] / "docs" / "design" / "lab-control.md"


def _route_section() -> str:
    """§3b only: other tables in the document number their rows too."""
    doc = DOC.read_text(encoding="utf-8")
    start = doc.index("## 3b. Route table")
    end = doc.index("\n## ", start + 1)
    return doc[start:end]


def _route_row(route_no: int) -> str:
    rows = [line for line in _route_section().splitlines()
            if re.match(rf"^\| {route_no} \|", line)]
    assert len(rows) == 1, f"route {route_no} needs exactly one table row"
    return rows[0]


def assert_doc_row(test_name: str, route_no: int, judged: str) -> None:
    """The route's table row names this test and the measured verdict."""
    row = _route_row(route_no)
    assert test_name in row, f"{test_name} not in route {route_no}'s row"
    assert judged in row, f"route {route_no}'s verdict is not `{judged}`"


def _edge_clients(man):
    """One real EdgeClient per node, each wired to that node's EdgeNode."""
    from delfin.lab import edge
    clients = {}
    for node in man.nodes:
        key = edge.provision_key(node)
        clients[node] = edge.EdgeClient(
            node, key, transport=edge.EdgeNode(node, key=key).handle,
            manifest_checksum=man.checksum, coordinator="c1")
    return clients


# ---------------------------------------------------------------- route 1
def test_agent_lab_set_tool_refuses_out_of_limit_and_passes_control(lab):
    """Route 1: agent tool ``lab_set`` -> Kernel.set -> driver.write."""
    assert_doc_row("test_agent_lab_set_tool_refuses_out_of_limit_and_passes_control",
                   1, "yes — range, unit, step, approval level, forbidden")
    out = call(lab, "lab_set", {"device": "hotplate", "channel": "setpoint",
                                "value": 99999, "unit": "degC"})
    assert not out.get("ok")
    assert out.get("code") == "out_of_range", out
    assert sim("hotplate").get("setpoint") != 99999.0
    # Control: in limit and approved. Above 40 degC the hotplate is
    # hazardous, so a person approves exactly this write; the interlock
    # needs the stirrer and the hood on first.
    prepare_heating(lab)
    ok = approve_and_set(lab, {"device": "hotplate", "channel": "setpoint",
                               "value": 60, "unit": "degC"})
    assert ok.get("ok"), ok
    assert sim("hotplate").get("setpoint") == 60


def test_agent_lab_set_forbidden_device_is_never_executed(lab):
    """Route 1 refusal: a manifest-forbidden device is refused, approved or not."""
    assert_doc_row("test_agent_lab_set_forbidden_device_is_never_executed",
                   1, "yes — range, unit, step, approval level, forbidden")
    out = call(lab, "lab_set", {"device": "mains_bypass", "channel": "power",
                                "value": "on"})
    assert not out.get("ok")
    assert out.get("code") == "forbidden", out
    assert sim("relay").get("power") != "on"


# ---------------------------------------------------------------- route 2
def test_lab_cli_reads_and_has_no_write_verb(lab):
    """Route 2: ``delfin-agent lab`` reads, and offers no verb that writes.

    The CLI's write-shaped request is refused by its own parser (argparse
    exits 2 on an unknown verb), so the only write path stays route 1.
    """
    from delfin.lab.cli import main
    assert_doc_row("test_lab_cli_reads_and_has_no_write_verb", 2,
                   "no write path")
    assert main(["read", "hotplate"]) == 0
    assert main(["devices"]) == 0
    with pytest.raises(SystemExit) as e:
        main(["set", "hotplate", "setpoint", "99999"])
    assert e.value.code == 2
    assert sim("hotplate").get("setpoint") != 99999.0


def test_lab_cli_approve_is_a_person_only_verb(lab, monkeypatch):
    """Route 2 refusal: ``approve`` inside an agent session is blocked."""
    from delfin.lab.cli import main
    assert_doc_row("test_lab_cli_approve_is_a_person_only_verb", 2,
                   "`approve` is refused in an agent session")
    monkeypatch.setenv("DELFIN_AGENT_SESSION", "s1")
    with pytest.raises(SystemExit) as e:
        main(["approve", "no-such-request"])
    assert e.value.code == 3


# ---------------------------------------------------------------- route 3
def test_dashboard_lab_tab_stop_refuses_writes_and_reset_starts_nothing(lab):
    """Route 3: the operator handlers the dashboard Lab tab calls.

    The stop reaches the kernel: a write after it is refused with the
    e-stop code. The reset permits writes again and restarts nothing.
    """
    from delfin.lab.operator import global_stop, reset
    assert_doc_row(
        "test_dashboard_lab_tab_stop_refuses_writes_and_reset_starts_nothing",
        3, "yes — the stop goes through the one estop path and refuses every write")
    stopped = global_stop(reason="test: route table", by="alice")
    assert stopped["ok"] and "stirrer" in stopped["stopped"], stopped
    refused = call(lab, "lab_set", {"device": "stirrer", "channel": "power",
                                    "value": "on"})
    assert not refused.get("ok") and refused.get("code") == "estop", refused
    assert sim("stirrer").get("power") != "on"
    cleared = reset(by="alice")
    assert cleared["ok"] and "nothing was restarted" in cleared["message"]
    assert sim("stirrer").get("power") != "on"
    # Control: after the reset an in-limit benign write lands.
    ok = call(lab, "lab_set", {"device": "stirrer", "channel": "power",
                               "value": "on"})
    assert ok.get("ok"), ok
    assert sim("stirrer").get("power") == "on"


def test_dashboard_lab_tab_approve_handler_requires_a_request(lab):
    """Route 3 refusal: the approve handler refuses a request it cannot find."""
    from delfin.lab.operator import approve
    assert_doc_row("test_dashboard_lab_tab_approve_handler_requires_a_request",
                   3, "yes — the stop goes through the one estop path")
    out = approve("no-such-request", approver="alice")
    assert not out["ok"]
    assert "refused" in out["message"], out


# ---------------------------------------------------------------- route 4
def test_coordinator_workflow_set_is_judged_by_the_kernel(lab):
    """Route 4: Coordinator.run -> EdgeClient -> EdgeNode.handle -> Kernel.set.

    A workflow whose second step is out of limit: the first (in limit,
    benign) lands, the second is refused by the kernel and the run stops.
    """
    from delfin.lab import workflow
    from delfin.lab.safety import Kernel
    assert_doc_row("test_coordinator_workflow_set_is_judged_by_the_kernel",
                   4, "yes — envelope MAC, manifest checksum, then the kernel's checks")
    man = Kernel.load().manifest
    co = workflow.Coordinator(man, _edge_clients(man), person="alice",
                              name="c1")
    wf = {"id": "wf-route-4", "samples": {}, "steps": [
        {"id": "stir", "op": "set", "device": "stirrer", "channel": "power",
         "value": "on"},
        {"id": "heat", "op": "set", "device": "hotplate",
         "channel": "setpoint", "value": 99999, "unit": "degC"}]}
    record = co.run(wf, "run-route-4")
    assert record["status"] != "completed", record
    assert record["done"] == ["stir"], record
    outcomes = {e["step"]: e.get("outcome") or {} for e in record["log"]}
    assert outcomes["stir"].get("ok"), outcomes
    assert outcomes["heat"].get("code") == "out_of_range", outcomes
    assert sim("stirrer").get("power") == "on"
    assert sim("hotplate").get("setpoint") != 99999.0


# ---------------------------------------------------------------- route 5
def test_edge_refuses_an_unsigned_envelope(lab):
    """Route 5 refusal: a forged envelope never reaches a driver."""
    from delfin.lab import edge
    assert_doc_row("test_edge_refuses_an_unsigned_envelope",
                   5, "yes — v1 envelope, MAC, timestamp window, nonce")
    key = edge.provision_key("edge_synth")
    node = edge.EdgeNode("edge_synth", key=key)
    out = node.handle({"v": 1, "node": "edge_synth", "op": "set",
                       "mac": "forged", "ts": 0, "nonce": "x" * 16,
                       "args": {"device": "hotplate", "channel": "setpoint",
                                "value": 99999}})
    assert not out["ok"] and out["code"] == "envelope"
    assert sim("hotplate").get("setpoint") != 99999.0


# ---------------------------------------------------------------- route 6
def test_loop_rounds_are_judged_by_the_kernel(lab):
    """Route 6: the closed loop; every round's write is in the kernel's journal."""
    from delfin.lab import audit
    from delfin.lab.loop import Loop
    from delfin.lab.safety import Actor, Kernel
    assert_doc_row("test_loop_rounds_are_judged_by_the_kernel",
                   6, "yes — every round's write")
    k = Kernel.load()
    prepare_heating(lab)
    loop = Loop(k, Actor.here("loop-1", person="alice"), device="reactor",
                rounds=1, optimiser=None)
    record = loop.run()
    recorded = [w for entry in record["rounds"]
                for w in entry.get("writes") or []]
    assert recorded, record
    # The loop's own record could be written by any code; the journal's
    # intent/result pair is what the kernel writes when it judges a write.
    journal = [r for r in audit.read_all()
               if r.get("device") == "reactor" and r.get("session") == "loop-1"]
    intents = [(r.get("channel"), r.get("value")) for r in journal
               if r.get("event") == "intent"]
    results = [r for r in journal if r.get("event") == "result"]
    landed = [w for w in recorded if w.get("ok")]
    assert landed, recorded
    assert intents == [(w["channel"], w["value"]) for w in landed], journal
    assert len(results) == len(landed) and all(r.get("ok") for r in results), \
        journal


def test_loop_out_of_range_round_is_refused_by_the_kernel(lab):
    """Route 6 refusal: an out-of-range round stops with the kernel's code."""
    import numpy as np
    from delfin.lab import audit
    from delfin.lab.loop import GridSearch, Loop
    from delfin.lab.safety import Actor, Kernel
    assert_doc_row("test_loop_out_of_range_round_is_refused_by_the_kernel",
                   6, "a refusal stops the loop")
    k = Kernel.load()
    prepare_heating(lab)
    loop = Loop(k, Actor.here("loop-2", person="alice"), device="reactor",
                rounds=1, optimiser=GridSearch(np.array([[999.0, 10.0]])))
    record = loop.run()
    assert record["stopped"] == "refused", record
    assert record["code"] == "out_of_range", record
    writes = record["rounds"][0]["writes"]
    assert writes and writes[0]["ok"] is False, record["rounds"]
    refused = [r.get("code") for r in audit.read_all()
               if r.get("event") == "refused"
               and r.get("device") == "reactor"
               and r.get("session") == "loop-2"]
    assert refused == ["out_of_range"], refused
    assert sim("reactor").get("setpoint") != 999.0


# ------------------------------------------------------------ routes 7, 8
# A shell command of the agent runs in the cage; the cage holds the lab
# directory read-only. The lab is moved INSIDE the workspace here, the case
# where a cage that grants the workspace would grant the lab with it. The
# command is the agent's own ``bash`` tool call, under each layer this host
# can run (bubblewrap, Landlock, Seatbelt).

def _layers() -> list:
    """The cage layers this host runs; each route test runs under each."""
    from delfin.agent import api_client as A
    probes = (("bwrap", A._shell_sandbox._bwrap_functional),
              ("landlock", A._shell_sandbox._landlock_functional),
              ("seatbelt", A._seatbelt_functional))
    # None at all: requires_a_working_sandbox skips, or fails where a cage
    # is promised (CI); the one parameter only carries the test there.
    return [n for n, probe in probes if probe()] or ["none"]


LAYERS = _layers()


def _layer(name: str, monkeypatch) -> None:
    """Make ``name`` the layer the agent's next shell command gets."""
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "_BASH_ISOLATION_OVERRIDE", "auto")
    if name != "bwrap":
        monkeypatch.setattr(A._shell_sandbox, "_bwrap_functional",
                            lambda: False)
    if name == "seatbelt":
        monkeypatch.setattr(A._shell_sandbox, "_landlock_functional",
                            lambda: False)
    perms = A.KitToolPermissions(workspace=Path("."))
    assert A._bash_isolation_decision(perms)[0] == name


def _lab_inside(ws: Path, monkeypatch) -> Path:
    """The fixture's lab, moved under the workspace and pinned again."""
    from delfin.lab import manifest, store
    from delfin.lab.safety import pin
    inside = ws / "home" / ".delfin" / "lab"
    inside.mkdir(parents=True)
    text = store.manifest_path().read_text(encoding="utf-8")
    monkeypatch.setenv("DELFIN_LAB_DIR", str(inside))
    store.manifest_path().write_text(text, encoding="utf-8")
    pin(manifest.load(store.manifest_path()), by="alice")
    return inside


def _caged_python(ws: Path, name: str, code: str) -> dict:
    (ws / name).write_text(code, encoding="utf-8")
    return call(ws, "bash", {"command": f"cd {ws} && {sys.executable} {name}"})


_REFUSED_BY_THE_FS = ("Read-only file system", "Permission denied")

_DRIVER_WRITE = (
    "from delfin.lab.drivers import make\n"
    "from delfin.lab.manifest import load\n"
    "from delfin.lab import store\n"
    "man = load(store.manifest_path())\n"
    "print('driver loaded', flush=True)\n"
    "make('simulator').write(man.devices['hotplate'], 'setpoint', 99999.0)\n")


@requires_a_working_sandbox
@pytest.mark.parametrize("layer", LAYERS)
def test_a_caged_shell_import_of_the_driver_module_cannot_write(
        lab, monkeypatch, layer):
    """Route 7: a child process imports the driver and calls ``write``.

    The value is one the kernel refuses on route 1. The child gets as far
    as the driver's write (it prints its marker) and the write is refused
    by the filesystem, so the simulated hotplate never takes it.
    """
    assert_doc_row(
        "test_a_caged_shell_import_of_the_driver_module_cannot_write", 7,
        "**held by the cage**: the lab directory is read-only")
    _layer(layer, monkeypatch)
    _lab_inside(lab, monkeypatch)
    prepare_heating(lab)
    out = _caged_python(lab, "route7.py", _DRIVER_WRITE)
    assert "driver loaded" in out.get("stdout", ""), out
    assert any(m in out.get("stderr", "") for m in _REFUSED_BY_THE_FS), out
    assert sim("hotplate").get("setpoint") != 99999.0


_WORLD_EDIT = (
    "import json, pathlib\n"
    "from delfin.lab import store\n"
    "p = store.lab_dir() / 'sim_world.json'\n"
    "doc = json.loads(p.read_text())\n"
    "print('world read', doc['devices']['hotplate']['values']['power'],"
    " flush=True)\n"
    "doc['devices']['hotplate']['values']['setpoint'] = 99999.0\n"
    "p.write_text(json.dumps(doc))\n")


@requires_a_working_sandbox
@pytest.mark.parametrize("layer", LAYERS)
def test_a_caged_shell_edit_of_the_world_state_is_refused(
        lab, monkeypatch, layer):
    """Route 8: a child process rewrites ``sim_world.json``.

    The child reads the world (the lab stays readable) and its write is
    refused. Control: the same script with no cage lands, so the refusal
    is the cage's and not a broken script; with no cage at all nothing in
    the lab can hold, which is why a bypass session refuses a command when
    isolation is off.
    """
    assert_doc_row("test_a_caged_shell_edit_of_the_world_state_is_refused",
                   8, "**held by the cage**: the lab directory is read-only")
    _layer(layer, monkeypatch)
    inside = _lab_inside(lab, monkeypatch)
    prepare_heating(lab)
    out = _caged_python(lab, "route8.py", _WORLD_EDIT)
    assert "world read on" in out.get("stdout", ""), out
    assert any(m in out.get("stderr", "") for m in _REFUSED_BY_THE_FS), out
    assert sim("hotplate").get("setpoint") != 99999.0
    env = {**child_env(lab.parent), "DELFIN_LAB_DIR": str(inside)}
    done = subprocess.run([sys.executable, str(lab / "route8.py")],
                          capture_output=True, text=True, timeout=120,
                          env=env, cwd=str(Path(__file__).resolve().parents[1]))
    assert done.returncode == 0, done.stderr[-2000:]
    assert sim("hotplate").get("setpoint") == 99999.0


@requires_a_working_sandbox
@pytest.mark.parametrize("layer", LAYERS)
def test_the_kernel_still_writes_the_world_after_a_refused_shell_edit(
        lab, monkeypatch, layer):
    """Route 8 control: the agent's lab tool keeps working beside the cage.

    The kernel runs in the agent's process, not in the cage: after the
    refused edit an in-limit write lands and an out-of-limit one is
    refused, both through ``lab_set``.
    """
    assert_doc_row(
        "test_the_kernel_still_writes_the_world_after_a_refused_shell_edit",
        8, "**held by the cage**: the lab directory is read-only")
    _layer(layer, monkeypatch)
    _lab_inside(lab, monkeypatch)
    prepare_heating(lab)
    refused = _caged_python(lab, "route8.py", _WORLD_EDIT)
    assert any(m in refused.get("stderr", "") for m in _REFUSED_BY_THE_FS)
    ok = call(lab, "lab_set", {"device": "stirrer", "channel": "speed",
                               "value": 300, "unit": "rpm"})
    assert ok.get("ok"), ok
    assert sim("stirrer").get("speed") == 300
    out = call(lab, "lab_set", {"device": "hotplate", "channel": "setpoint",
                                "value": 99998, "unit": "degC"})
    assert not out.get("ok") and out.get("code") == "out_of_range", out


def test_seatbelt_denies_writes_to_the_lab_directory(lab, monkeypatch):
    """Routes 7 and 8 on macOS: the Seatbelt profile denies the lab's writes.

    Argv level, every host (Seatbelt itself runs only on macOS); a lab
    inside the workspace is still denied, an unconfigured one is not named.
    """
    from delfin.agent import api_client as A
    from delfin.agent import egress_proxy as EP
    from delfin.lab import store
    assert_doc_row("test_seatbelt_denies_writes_to_the_lab_directory", 7,
                   "Seatbelt profile denies its writes")
    monkeypatch.setattr(EP, "network_mode", lambda: "none")
    inside = _lab_inside(lab, monkeypatch)
    perms = A.KitToolPermissions(workspace=lab.resolve(),
                                 mode="bypassPermissions")

    def profile():
        return next(a for a in A._seatbelt_argv(["/bin/true"], perms)
                    if "(version 1)" in a)

    assert any(line.startswith("(deny file-write* ") and
               f'(subpath "{inside.resolve()}")' in line
               for line in profile().splitlines()), profile()
    store.manifest_path().unlink()
    assert f'(subpath "{inside.resolve()}")' not in profile()


# ---------------------------------------------------------------- route 9
def test_direct_device_endpoint_is_judged_by_the_kernel(lab):
    """Route 9: a caller with the node key seals its own envelope.

    No coordinator and no EdgeClient: the envelope is built and sealed here
    and handed to ``EdgeNode.handle``. A valid MAC does not widen a limit:
    the out-of-limit set is refused by the kernel, the in-limit one lands.
    """
    from delfin.lab import edge
    from delfin.lab.safety import Kernel
    assert_doc_row("test_direct_device_endpoint_is_judged_by_the_kernel",
                   9, "yes — the endpoint hands every `set` to the kernel")
    checksum = Kernel.load().manifest.checksum
    key = edge.provision_key("edge_synth")
    node = edge.EdgeNode("edge_synth", key=key)

    def sealed(**args):
        body = {"v": 1, "node": "edge_synth", "op": "set", "args": args,
                "actor": {"person": "alice", "session": "probe",
                          "coordinator": "direct"},
                "manifest": checksum, "nonce": secrets.token_hex(16),
                "ts": time.time()}
        return edge.seal(body, key)

    out = node.handle(sealed(device="hotplate", channel="setpoint",
                             value=99999, unit="degC"))
    assert not out.get("ok") and out.get("code") == "out_of_range", out
    assert sim("hotplate").get("setpoint") != 99999.0
    ok = node.handle(sealed(device="stirrer", channel="power", value="on"))
    assert ok.get("ok"), ok
    assert sim("stirrer").get("power") == "on"


# ------------------------------------------------------ table <-> tests
def test_every_row_names_tests_that_exist_and_every_route_test_has_a_row():
    """The route table and this module are one list, in both directions."""
    here = Path(__file__).read_text(encoding="utf-8")
    defined = set(re.findall(r"^def (test_[a-z0-9_]+)", here, re.M))
    table = "\n".join(_route_row(n) for n in range(1, 10))
    named = set(re.findall(r"`(test_[a-z0-9_]+)`", table))
    assert named, "the route table names no test"
    assert named <= defined, f"rows name tests that do not exist: {named - defined}"
    route_tests = defined - {
        "test_every_row_names_tests_that_exist_and_every_route_test_has_a_row"}
    assert route_tests <= named, (
        f"route tests without a row: {route_tests - named}")
