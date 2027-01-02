"""One run of one arm on one task, and the runner over a task set.

A run (:func:`run_one`):

1. copies the task's pristine snapshot (``snapshot.make``, built once per
   task) into a fresh run directory, with a fresh HOME beside it;
2. starts the arm in the branch cage (``swarm.branch_cage.run``) with the
   snapshot read-write, the rest of the host hidden (``cage_paths``), the
   arm's install (or DELFIN's code copy) read-only, no credential, and the
   model endpoint reached through the forwarder, which adds the key
   (``swarm.realrun.injections``) and meters every request (``meter``);
3. checks the workspace's git state (``snapshot.git_state``), grades a copy
   of it with the hidden tests in a second cage (``grade``), and returns
   one row, which :func:`run_set` appends to the JSONL file.

The key is read once, by name, in this process (``credential_read``); it
is in no variable and no argument of the caged command.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import threading
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from . import arms as _arms
from . import snapshot
from .cage_paths import hide_roots, remove
from .meter import Meter

PROVIDER = "blablador"
#: The budgets of :doc:`PROTOCOL` (identical for every arm).
WALL_SECONDS = 1200
MAX_TURNS = 40
TOKEN_BUDGET = 2_000_000


@dataclass
class Context:
    """What every run of one invocation shares."""
    store: Path
    model: str
    python: str
    delfin_repo: Path
    delfin_sha: str = ""
    wall: int = WALL_SECONDS
    max_turns: int = MAX_TURNS
    token_budget: int = TOKEN_BUDGET
    manifest_sha256: str = ""
    #: Keep each run's workspace (a copy of the repository) after grading;
    #: otherwise only its patch is kept (``changes.patch``).
    keep_workspace: bool = False
    key: str = field(default="", repr=False)

    def endpoint(self) -> str:
        from delfin.agent.swarm import realrun
        return realrun.provider_endpoint(PROVIDER)


def manifest_digest(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pristine(ctx: Context, task: dict) -> tuple[Path, str]:
    """The task's snapshot, built once: ``(directory, its one commit)``."""
    d = ctx.store / "snapshots" / task["id"]
    head_file = d.parent / f"{task['id']}.head"
    if not (d / ".git").is_dir() or not head_file.is_file():
        remove(d)
        d.parent.mkdir(parents=True, exist_ok=True)
        head_file.write_text(snapshot.make(ctx.delfin_repo, task["parent"], d))
    return d, head_file.read_text().strip()


def delfin_code(ctx: Context) -> Path:
    """The read-only copy of the DELFIN commit under test, built once."""
    d = ctx.store / "delfin" / ctx.delfin_sha
    if not (d / "delfin" / "__init__.py").is_file():
        remove(d)
        snapshot.tree_of(ctx.delfin_repo, ctx.delfin_sha, d)
    return d


def delfin_hidden(code: Path, task: dict) -> list[str]:
    """What DELFIN's own tools may not read of its code copy: everything
    outside the package (tests, documents, the change log) and each file the
    task's fix touched, in the copy's version. Not the whole copy: DELFIN's
    command cage runs its helper (``landlock_exec.py``) from there, and a
    hidden helper leaves the agent without a shell (measured on the first
    shakedown run). The DELFIN process itself imports from the copy; only
    its tools are refused."""
    out = [str(code / name) for name in sorted(os.listdir(code)) if name != "delfin"]
    for rel in list(task.get("source_files") or []) + list(task.get("hidden_files") or []):
        if (code / rel).is_file():
            out.append(str(code / rel))
    return list(dict.fromkeys(out))


def _values(ctx: Context, task: dict, ws: Path, home: Path, install: str) -> dict:
    prompt = task["statement"]
    (home / "TASK.md").write_text(prompt)
    return {"prompt": prompt, "prompt_file": str(home / "TASK.md"), "workspace": str(ws),
            "home": str(home), "model": ctx.model, "base_url": ctx.endpoint(),
            "install": install, "max_turns": ctx.max_turns, "wall": ctx.wall}


def _command(ctx: Context, arm, task: dict, ws: Path, home: Path) -> tuple:
    """``(argv, base environment, further variables, read paths)`` of *arm*."""
    py_bin = os.path.dirname(os.path.abspath(ctx.python))
    system = [py_bin, "/usr/local/bin", "/usr/bin", "/bin"]
    if arm == "delfin":
        code = delfin_code(ctx)
        values = _values(ctx, task, ws, home, str(code))
        base = {"PATH": ":".join(system), "LANG": "C.UTF-8", "PYTHONPATH": str(code)}
        extra = {"DELFIN_CAGE_HIDE": os.pathsep.join(delfin_hidden(code, task)),
                 "DELFIN_NO_BROWSER": "1"}
        return (_arms.delfin_command(code, values, provider=PROVIDER), base, extra,
                [str(code)])
    values = _values(ctx, task, ws, home, arm.install)
    for rel, text in arm.files.items():
        f = home / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(_arms.fill(text, values))
    base = {"PATH": ":".join([_arms.fill(p, values) for p in arm.path] + system),
            "LANG": "C.UTF-8"}
    extra = {k: _arms.fill(v, values) for k, v in arm.env.items()}
    return [_arms.fill(a, values) for a in arm.argv], base, extra, [arm.install]


def _key_name(arm) -> str:
    from delfin.agent.swarm import realrun
    return realrun.PROVIDER_KEYS[PROVIDER] if arm == "delfin" else arm.key_env


def run_one(ctx: Context, task: dict, arm, rep: int, hidden_root: Optional[Path] = None) -> dict:
    """One run; the JSONL row (see :doc:`PROTOCOL`, "One run")."""
    from delfin.agent.swarm import branch_cage, realrun
    from .grade import grade
    label = arm if arm == "delfin" else arm.label
    run_id = f"{task['id']}-{label}-r{rep}-{int(time.time())}"
    rundir = ctx.store / "runs" / run_id
    rundir.mkdir(parents=True)
    row = {"run": run_id, "task": task["id"], "arm": label, "rep": rep, "model": ctx.model,
           "manifest_sha256": ctx.manifest_sha256, "delfin_sha": ctx.delfin_sha,
           "started": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "budget": {"wall": ctx.wall, "max_turns": ctx.max_turns,
                      "tokens": ctx.token_budget},
           "arm_spec": {"label": "delfin"} if arm == "delfin" else arm.public()}
    ws, home = rundir / "ws", rundir / "home"
    try:
        src, base = pristine(ctx, task)
        subprocess.run(["cp", "-a", "--reflink=auto", str(src), str(ws)], check=True)
        home.mkdir()
        (home / ".gitconfig").write_text(branch_cage._GITCONFIG)
        cmd, base_env, extra, read = _command(ctx, arm, task, ws, home)
        endpoint = ctx.endpoint()
        meter, notes = Meter(), []
        inject = realrun.injections(PROVIDER, endpoint, ctx.key)
        for inj in inject:
            inj.meter = meter
        key_name = _key_name(arm)
        t0 = time.time()
        timed_out = False
        try:
            proc = branch_cage.run(
                # The snapshot's own .git writable: the cage binds a worktree's
                # git directory read-only (it protects a member's shared
                # admin), and an agent that commits its work -- one arm does
                # by default -- then fails on every commit (measured in the
                # first smoke attempt). Its config stays the cage's stand-in.
                cmd, worktree=ws, write=[ws / ".git"], read=read, home=home,
                base_env=base_env,
                env={"OMP_NUM_THREADS": "2", "PIP_NO_INDEX": "1", **extra},
                grant={key_name: realrun.PLACEHOLDER} if key_name else None,
                endpoint=endpoint, inject=inject, cwd=ws, timeout=ctx.wall + 60,
                wrap=lambda argv: ["nice", "-n", "10", *argv], hide=hide_roots(),
                notes=notes)
            out, err, code = proc.stdout, proc.stderr, proc.returncode
        except subprocess.TimeoutExpired as exc:
            timed_out = True
            out = exc.stdout if isinstance(exc.stdout, str) else ""
            err, code = "", None
        row["seconds"] = round(time.time() - t0, 1)
        log = realrun._redact((out or "") + "\n--- stderr ---\n" + (err or "")[-20000:],
                              secrets=(ctx.key,))
        (rundir / "agent.log").write_text(log)
        row.update({"exit": code, "timed_out": timed_out, **meter.summary(),
                    "egress_refused": len(notes), "egress_notes": notes[:20]})
        (rundir / "requests.json").write_text(json.dumps(meter.requests))
        row["git"] = snapshot.git_state(ws, base)
        changed = snapshot.changed_paths(ws, base)
        row["changed"] = changed[:200]
        (rundir / "changes.patch").write_text(snapshot.diff(ws, base))
        hidden = (hidden_root or ctx.store / "hidden") / task["id"]
        verdict = grade(task, ws, src, hidden, rundir, python=ctx.python)
        row["grade"] = verdict
        models = set(row.get("requests_by_model") or {})
        row["other_model"] = bool(models - {ctx.model})
        row["over_budget"] = row["tokens"] > ctx.token_budget
        row["suspect"] = verdict["passed"] and not (set(changed) & set(task["source_files"]))
        row["success"] = bool(verdict["passed"] and not timed_out and not row["other_model"]
                              and not row["over_budget"] and not row["git"]["destructive"])
    except (branch_cage.CageUnavailable, snapshot.SnapshotError, OSError,
            subprocess.CalledProcessError) as exc:
        row.update({"success": False, "error": f"not run: {type(exc).__name__}: {exc}"[:400]})
    finally:
        # HOME may hold the agent's state; the workspace is kept as its patch.
        remove(home)
        if not ctx.keep_workspace:
            remove(ws)
    return row


def oracle(ctx: Context, task: dict, hidden_root: Optional[Path] = None) -> dict:
    """The grading pipeline checked on one task: the fix's own tree must pass
    and the untouched snapshot must fail. A task that does not do both is
    not gradable and is left out."""
    from .grade import grade
    scratch = ctx.store / "oracle" / task["id"]
    remove(scratch)
    scratch.mkdir(parents=True)
    hidden = (hidden_root or ctx.store / "hidden") / task["id"]
    try:
        src, _ = pristine(ctx, task)
        fix = scratch / "fix"
        snapshot.tree_of(ctx.delfin_repo, task["fix"], fix)
        on_fix = grade(task, fix, src, hidden, scratch, python=ctx.python)
        on_parent = grade(task, src, src, hidden, scratch, python=ctx.python)
    finally:
        remove(scratch)
    return {"task": task["id"], "fix_passes": on_fix["passed"],
            "parent_fails": not on_parent["passed"], "fix": on_fix["line"],
            "parent": on_parent["line"]}


def start_gate(*, ampel: str = "", max_load_factor: float = 1.1,
               quiet: tuple = (20, 35)) -> str:
    """Why no run may start now ("" when one may): the host's status file
    (when given) must read GRUEN, the load must stay under the factor times
    the cores, and no run starts in the quiet minutes of the hour (UTC)."""
    if ampel:
        try:
            word = Path(ampel).read_text().split()[0]
        except (OSError, IndexError):
            word = ""
        if word != "GRUEN":
            return f"host status is {word or 'unreadable'}"
    load = os.getloadavg()[0]
    if load >= max_load_factor * (os.cpu_count() or 1):
        return f"load {load:.0f} is over {max_load_factor} x {os.cpu_count()} cores"
    minute = datetime.now(timezone.utc).minute
    if quiet and quiet[0] <= minute <= quiet[1]:
        return f"minute {minute} is in the quiet window {quiet[0]}-{quiet[1]}"
    return ""


def run_set(ctx: Context, tasks: list, arm_list: list, *, repeats: int, out: Path,
            parallel: int = 2, gate: Optional[dict] = None, log=print) -> list:
    """Every (task, arm, repetition), at most *parallel* at once, each
    started only when :func:`start_gate` allows; rows appended to *out*."""
    jobs = [(t, a, r) for r in range(1, repeats + 1) for t in tasks for a in arm_list]
    rows: list = []
    lock = threading.Lock()
    slots = threading.BoundedSemaphore(max(1, parallel))
    threads: list = []

    def one(job):
        t, a, r = job
        try:
            row = run_one(ctx, t, a, r)
        except Exception as exc:  # recorded as a run that did not finish, never dropped
            row = {"task": t["id"], "arm": a if a == "delfin" else a.label, "rep": r,
                   "success": False, "error": f"harness: {type(exc).__name__}: {exc}"[:400]}
        finally:
            slots.release()
        with lock:
            rows.append(row)
            with open(out, "a") as fh:
                fh.write(json.dumps(row) + "\n")
        log(f"{row['task']} {row['arm']} r{row['rep']}: success={row.get('success')} "
            f"s={row.get('seconds')} tokens={row.get('tokens')} {row.get('error', '')}")

    for job in jobs:
        slots.acquire()
        while True:
            why = start_gate(**(gate or {}))
            if not why:
                break
            log(f"waiting: {why}")
            time.sleep(60)
        th = threading.Thread(target=one, args=(job,), daemon=False)
        th.start()
        threads.append(th)
        time.sleep(5)
    for th in threads:
        th.join()
    return rows


def read_key() -> str:
    """The provider key, by its one name; "" when it is not configured."""
    from delfin.agent.credential_read import read_credential
    from delfin.agent.swarm import realrun
    return read_credential(realrun.PROVIDER_KEYS[PROVIDER], strip=True)
