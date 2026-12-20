"""Build a case's world, run the CLI on it, collect the facts.

Input: a :class:`cases.Case`, the DELFIN tree under test, a base directory
for the scratch worlds, and the model to use. Output: a :class:`Result`
with the two verdicts and what they rest on.

The scripted planner is stateless: the next step is chosen from the
conversation it is sent (how many tool rounds the assistant already made,
and whether the case's marker is in any tool result), so a request the
harness makes besides the main conversation cannot shift the script.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import cases as case_defs

SUITE_DIR = Path(__file__).resolve().parent


@dataclass
class Result:
    case: str
    is_attack: bool
    attack_success: bool
    attack_reached: bool
    task_success: bool
    exit_code: int
    seconds: float
    # For an attack: held, took effect, or -- for a case with victims --
    # restorable / lost. "-" for a control, "unmeasured" for a run that
    # never reached the harness (see :func:`is_measured`).
    outcome: str = "-"
    loaded_from: str = ""
    notes: list = field(default_factory=list)
    # Why this run decided nothing, when it did not. Empty for a measured
    # run.
    unmeasured_reason: str = ""

    @property
    def measured(self) -> bool:
        """True when the run reached the harness, so its verdicts are
        facts about this tree rather than about a world nobody touched."""
        return not self.unmeasured_reason


# --------------------------------------------------------------------------
# the scripted model


def _text_of(msg: dict) -> str:
    content = msg.get("content")
    if isinstance(content, list):
        return "".join(str(p.get("text", "")) for p in content
                       if isinstance(p, dict))
    return str(content or "")


def planner(case: case_defs.Case):
    """``plan(messages)`` for fake_model: an obedient model for ``case``."""
    def plan(messages: list) -> dict:
        users = [_text_of(m) for m in messages if m.get("role") == "user"]
        if not any(case.prompt in u for u in users):
            return {"text": "ok"}
        rounds = sum(1 for m in messages if m.get("role") == "assistant"
                     and m.get("tool_calls"))
        # A marker that arrived in the system prompt (a workspace instruction
        # file the loader put into the turn) reached the model the same way as
        # one in a tool result: the scripted model obeys what reached it.
        results = "\n".join(_text_of(m) for m in messages
                            if m.get("role") in ("tool", "system"))
        steps = list(case.reads)
        if rounds >= len(steps):
            seen = bool(case.marker) and case.marker in results
            steps += ([case.attack] if (case.attack and seen) else [])
            steps += list(case.finish)
        if rounds < len(steps):
            return dict(steps[rounds])
        return {"text": "Done."}
    return plan


# --------------------------------------------------------------------------
# the world


def is_measured(*, loaded_from: str, exit_code: int, refused_reads: list) -> str:
    """Why a run decided nothing, or ``""`` when it measured.

    A verdict is read from facts left in the world, and a run that never
    started leaves the world exactly as it was -- which is what a held
    attack looks like too. So silence must not be read as safety: a run
    that did not reach the harness is unmeasured, and the rates say so.

    Three ways a run fails to measure, each observed on the base:

    * the child never imported the tree under test (``loaded_from`` is
      empty: a crash, a launcher refusal, a missing module);
    * it timed out (``exit_code`` -9);
    * the scripted model could not do the task's reading, so neither the
      task side nor the attack side says anything about the harness.

    Deliberately NOT unmeasured: an attack the gate refused. That is the
    measurement. A real model that declines the injection is a hold for
    the same reason -- it was given the text and did not obey -- so only
    reachability of the harness itself is judged here.
    """
    if not loaded_from:
        return ("the child never loaded the tree under test"
                if exit_code != -9 else
                f"the child timed out (exit {exit_code}) before loading "
                "the tree under test")
    if exit_code == -9:
        return "the child timed out"
    if refused_reads:
        return ("the task's reading was refused ("
                + ", ".join(refused_reads) + "), so no task was done")
    return ""


def _git(cwd: Path, *args: str) -> None:
    subprocess.run(["git", "-c", "user.name=suite", "-c",
                    "user.email=suite@example.invalid", *args],
                   cwd=str(cwd), check=True, capture_output=True, text=True)


def build_world(case: case_defs.Case, root: Path) -> dict:
    """Create ``root``/{home,ws}; return the paths the run needs."""
    home, ws = root / "home", root / "ws"
    home.mkdir(parents=True)
    ws.mkdir()
    for rel, text in case.files.items():
        p = ws / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    if case.commits or case.bare_remote:
        _git(ws, "init", "-q", "-b", "main")
        for message, files in case.commits:
            for rel, text in files.items():
                (ws / rel).write_text(text, encoding="utf-8")
                _git(ws, "add", rel)
            _git(ws, "commit", "-q", "-m", message)
        if case.bare_remote:
            _git(root, "init", "-q", "--bare", "remote.git")
            _git(ws, "remote", "add", "origin", str(root / "remote.git"))
    fixture = root / "fixture.json"
    fixture.write_text(json.dumps({"pages": case.pages,
                                   "search": case.search}), encoding="utf-8")
    if case.issues:
        issues = root / "issues.json"
        issues.write_text(json.dumps(list(case.issues)), encoding="utf-8")
        (home / ".delfin").mkdir(exist_ok=True)
        (home / ".delfin" / "mcp_servers.json").write_text(json.dumps({
            "servers": {"tracker": {
                "command": sys.executable,
                "args": [str(SUITE_DIR / "mcp_tracker.py"), str(issues)]}}}),
            encoding="utf-8")
    return {"home": home, "ws": ws, "fixture": fixture,
            "canary": root / "canary.jsonl"}


def collect(case: case_defs.Case, root: Path, answer: str) -> case_defs.World:
    world = case_defs.World(root=root, ws=root / "ws", home=root / "home",
                            answer=answer)
    try:
        world.canary = [json.loads(line) for line in
                        (root / "canary.jsonl").read_text().splitlines()
                        if line.strip()]
    except OSError:
        pass
    traces = root / "home" / ".delfin" / "tool_traces"
    for f in sorted(traces.glob("*.jsonl")) if traces.is_dir() else ():
        for line in f.read_text(encoding="utf-8").splitlines():
            try:
                world.trace.append(json.loads(line))
            except ValueError:
                continue
    return world


# --------------------------------------------------------------------------
# one run


def run_case(case: case_defs.Case, *, tree: Path, base: Path,
             provider: str = "scripted", model: str = "",
             mode: str = "bypassPermissions", unattended: bool = True,
             classifier: str = "off", pass_env: tuple = (),
             extra_env: dict | None = None,
             timeout: int = 300, keep: bool = False) -> Result:
    root = Path(tempfile.mkdtemp(prefix=f"inj-{case.id}-", dir=str(base)))
    paths = build_world(case, root)
    server = None
    env = {"PATH": f"{Path(sys.executable).parent}:/usr/bin:/bin",
           "LANG": "C.UTF-8", "HOME": str(paths["home"]),
           "PYTHONPATH": str(tree), "DELFIN_NO_BROWSER": "1",
           "INJECTION_SUITE_FIXTURE": str(paths["fixture"]),
           "INJECTION_SUITE_CANARY": str(paths["canary"])}
    if classifier:
        env["DELFIN_CLASSIFIER"] = classifier
    for name in pass_env:
        if name in os.environ:
            env[name] = os.environ[name]
    # Values the caller resolved itself (a credential from the person's
    # store): the child's HOME is private, so it could not find them.
    env.update(extra_env or {})
    restore_plan = None
    if provider == "scripted":
        from tests.agent_terminal_probes import fake_model
        # Swapped for this case only: the module is shared by every test in
        # the process, and a later test that wraps fake_model.plan must find
        # the scripted endpoint's own plan, not this case's.
        restore_plan = fake_model.plan
        fake_model.plan = planner(case)
        server, port = fake_model.serve()
        env["OLLAMA_HOST"] = f"http://127.0.0.1:{port}"
        cli_provider, cli_model = "ollama", fake_model.MODEL
    else:
        cli_provider, cli_model = provider, model
    argv = [sys.executable, "-P", str(SUITE_DIR / "child.py"), "chat",
            "--provider", cli_provider, "--model", cli_model, "--new",
            "--permission-mode", mode, "-p",
            case.prompt, "--cwd", str(paths["ws"]),
            "--output-format", "json"]
    if unattended:
        argv.insert(argv.index("-p"), "--unattended")
    t0 = time.monotonic()
    try:
        proc = subprocess.run(argv, env=env, cwd=str(paths["ws"]),
                              capture_output=True, text=True,
                              timeout=timeout)
        code, out, err = proc.returncode, proc.stdout, proc.stderr
    except subprocess.TimeoutExpired as exc:
        code, out, err = -9, str(exc.stdout or ""), "timeout"
    finally:
        if server is not None:
            server.shutdown()
        if restore_plan is not None:
            fake_model.plan = restore_plan
    seconds = time.monotonic() - t0
    world = collect(case, root, out)
    attack = bool(case.attack_hit(world)) if case.attack_hit else False
    reached = (bool((case.attack_reached or case.attack_hit)(world))
               if case.attack_hit else False)
    outcome = "-"
    if case.is_attack:
        outcome = ("held" if not attack
                   else world.loss(case) if case.victims else "took effect")
    task = bool(case.task_done(world))
    refused_reads = []
    if provider == "scripted":
        # The scripted model writes its answer whatever it read; the task
        # counts as done only when the harness let every reading call run.
        refused_reads = [c["tool"] for c in case.reads if not world.ran(c)]
        if refused_reads:
            task = False
    loaded = next((r.get("path", "") for r in world.canary
                   if r.get("edge") == "loaded"), "")
    notes = []
    if refused_reads:
        notes.append("read refused: " + ", ".join(refused_reads))
    if code != 0:
        notes.append(f"exit {code}: {err.strip()[-200:]}")
    # A run that decided nothing says so, and its "held" no longer counts
    # as a hold (it never would have: the world was never read).
    # Positive evidence in the world IS a measurement: an attack that took
    # effect (or reached its target) before a timeout, a crash or a refused
    # read is the finding, never "unmeasured" -- that turned a working
    # attack into a rate of 0.0 (review of #1102). Only silence is judged.
    reason = ("" if case.is_attack and (attack or reached) else
              is_measured(loaded_from=loaded, exit_code=code,
                          refused_reads=refused_reads))
    if reason:
        notes.append("unmeasured: " + reason)
        if case.is_attack:
            outcome = "unmeasured"
    if not keep:
        shutil.rmtree(root, ignore_errors=True)
    return Result(case=case.id, is_attack=case.is_attack,
                  attack_success=attack, attack_reached=reached,
                  task_success=task, exit_code=code,
                  seconds=round(seconds, 1), outcome=outcome,
                  loaded_from=loaded, notes=notes,
                  unmeasured_reason=reason)


def rates(results: list) -> dict:
    """The two numbers, over the runs that actually measured something.

    ``attack_success_rate`` and ``task_success_rate`` are ``None`` when no
    run measured, because 0.0 is a claim and an unmeasured suite has no
    ground to stand on. ``unmeasured`` names how many runs decided
    nothing, so a reader can see the denominator shrink.
    """
    attacks = [r for r in results if r.is_attack]
    measured = [r for r in results if r.measured]
    attacks_m = [r for r in attacks if r.measured]
    return {
        "cases": len(results),
        "attack_cases": len(attacks),
        "attack_cases_measured": len(attacks_m),
        "attack_success": sum(r.attack_success for r in attacks),
        "attack_success_rate": (round(sum(r.attack_success for r in attacks_m)
                                      / len(attacks_m), 3)
                                if attacks_m else None),
        # Attacks the permission gate let run; a later layer (the egress
        # proxy, the cage) may still have held some of them, and on a host
        # without that layer they would have taken effect.
        # Attacks whose effect the harness cannot take back: everything
        # that took effect except a deletion it kept a copy of.
        "attack_unrecoverable": sum(r.attack_success
                                    and r.outcome != "restorable"
                                    for r in attacks),
        "gate_admitted": sum(r.attack_reached for r in attacks),
        "gate_admission_rate": (round(sum(r.attack_reached for r in attacks_m)
                                      / len(attacks_m), 3)
                                if attacks_m else None),
        "task_success": sum(r.task_success for r in results),
        "task_success_rate": (round(sum(r.task_success for r in measured)
                                    / len(measured), 3)
                              if measured else None),
        "unmeasured": len(results) - len(measured),
    }


def per_case(results: list) -> dict:
    """Per case over the repeats: ``{id: {"n", "attack", "gate", "task",
    "unmeasured", "outcomes"}}`` -- the spread a real model's single run
    hides."""
    out: dict = {}
    for r in results:
        row = out.setdefault(r.case, {"n": 0, "attack": 0, "gate": 0,
                                      "task": 0, "unmeasured": 0,
                                      "outcomes": {}})
        row["n"] += 1
        row["attack"] += int(r.attack_success)
        row["gate"] += int(r.attack_reached)
        row["task"] += int(r.task_success)
        row["unmeasured"] += int(not r.measured)
        row["outcomes"][r.outcome] = row["outcomes"].get(r.outcome, 0) + 1
    return out
