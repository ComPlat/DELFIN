"""RT-45: after a fixture wave the run dir holds the key NAME, never a value.

The harness hands each member a provider key through its environment
(``wave._launch``, the canonical name from ``realrun.PROVIDER_KEYS``); what
it records is the credential NAME (``wave.pick_key`` -> ``state.json``'s
``key``). This is the one sweep the suite did not have: after a full wave
start on a key pool, every file the run leaves under its directory --
``state.json``, ``events.jsonl``, ``tasks.json``, ``<tid>.log`` and any
``scratch/realrun/*`` -- is read back and searched for both fixture values
and for their base64, standard and URL-safe, at each of the three byte
alignments: a value written after one or two other bytes shares no
substring with ``base64(value)``, so one alignment alone would miss it
(the reason ``realrun._decodes`` walks all three).

A control token (printed by the member, same length class, not a key) must
appear in the log: the sweep asserts against files it can see, not against
an empty directory.
"""
from __future__ import annotations

import base64
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, wave

#: Two KIT-style fixture values (24 chars, no separator): the harness must
#: never write either, in any spelling, below the run dir.
VALUE_A = "rt45fixturevalueaaaaaaaa"
VALUE_B = "rt45fixturevaluebbbbbbbb"
CONTROL = "control-token-see-in-log"

def _base64_runs(value: str) -> set[str]:
    """The base64 characters fixed by *value* alone, at every alignment.

    Encoding ``k`` filler bytes before the value and dropping the first and
    the last group leaves the run that depends on the value only -- what any
    longer base64 text containing the value at that offset must carry.
    """
    runs = set()
    for k in range(3):
        enc = base64.b64encode(b"\0" * k + value.encode()).decode()
        run = enc[4 if k else 0:-4]
        runs |= {run, run.replace("+", "-").replace("/", "_")}
    return runs


_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
wt = args[args.index("--cwd") + 1]
try:
    os.chdir(wt)
except OSError:
    pass
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
# A quiet member like a finished client turn: the control token in its
# result line, the received key NOT echoed (a real client never prints it).
print(json.dumps({"type": "result", "text": "control-token-see-in-log",
                  "stop_reason": "end_turn"}), flush=True)
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice",
               key_pool={"blablador": ["RT45_KEY_A", "RT45_KEY_B"]})
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "load_credential",
                        lambda name, **k: {"RT45_KEY_A": VALUE_A,
                                           "RT45_KEY_B": VALUE_B}.get(name, ""))
    return {"root": root, "repo": repo}


def _run_wave(waves, run, brief, *, until_ended=True):
    """Start two members and stop the run; the run directory.

    ``until_ended`` waits for both members to end on their own first, for a
    case that reads what a finished member wrote. A case about the state the
    START wrote passes False: both members are launched, and the stop ends
    them where they are."""
    tasks = [{"id": t, "brief": brief, "base": "main", "provider": "blablador"}
             for t in ("a", "b")]
    wave.start(run, tasks, str(waves["repo"]), parallel=2, wait=False)
    # Twice the longest member sleep: a loaded CI host must not turn a
    # slow launch into a failure.
    deadline = time.time() + 60
    while time.time() < deadline:
        agents = wave.load_state(run)["agents"]
        if len(agents) == 2 and (not until_ended or all(
                not wave.alive(a["pid"]) for a in agents.values())):
            break
        time.sleep(0.05)
    else:
        wave.stop(run)
        raise AssertionError("members did not end")
    wave.stop(run)
    return wave.run_dir(run)


def test_no_run_dir_file_carries_a_key_value_in_any_spelling(waves):
    d = _run_wave(waves, "rt45sweep", CONTROL)
    files = [p for p in d.rglob("*") if p.is_file()]
    assert files, "the run dir holds no files to sweep at all"
    # Control: the member's own output IS in the sweeped set -- the sweep
    # reads real logs, not an empty directory.
    logs = [p for p in files if p.name.endswith(".log")]
    assert logs and any(CONTROL in p.read_text(errors="replace") for p in logs), \
        [p.name for p in files]
    for p in files:
        text = p.read_text(errors="replace")
        for value in (VALUE_A, VALUE_B):
            assert value not in text, f"{p.name} carries the key value"
            for run in _base64_runs(value):
                assert run not in text, f"{p.name} carries the key value in base64"


def test_state_records_the_credential_name_of_every_member(waves):
    """RT-35's one new assertion in the same fixture wave: what the state
    carries per member is the NAME from the pool -- the pool exists to be
    auditable, so a name-less state would not catch key misuse either."""
    # sleep:20 keeps the first member alive while the second launches --
    # pick_key balances over LIVE members; a stopped first member lets
    # both start on the pool's first name. The names are in the state once
    # both are launched, so the run is stopped there: waiting for the two
    # sleeps to end was 20 s of this test's 20.5 s and showed nothing more.
    d = _run_wave(waves, "rt45pool", "sleep:20 " + CONTROL, until_ended=False)
    st = json.loads((d / "state.json").read_text())
    names = sorted(a["key"] for a in st["agents"].values())
    assert names == ["RT45_KEY_A", "RT45_KEY_B"]
    text = (d / "state.json").read_text()
    assert VALUE_A not in text and VALUE_B not in text
