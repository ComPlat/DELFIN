"""Claude Code's door to a DELFIN agent on another machine.

Claude Code (on a person's PC) uses the DELFIN agent on a server or the Pi
as it uses a subagent: it gives it a task, follows it, continues the
session later, and moves files in and out of one working folder. The door
is an SSH key that can do nothing but start this module:

    restrict,command="<python> -c '...remote_gate...' serve [--person P]" ssh-ed25519 ... delfin-claude-P

``restrict`` takes away the terminal, every forwarding, the agent and X11;
the forced command takes away the shell. What is left is this module's
MCP server on stdin/stdout (the transport Claude Code speaks), with these
tools and no others:

    delfin_task      give the DELFIN agent a task (new or continued session)
    delfin_result    how a task stands, its answer when done
    delfin_jobs      the tasks given through this door
    delfin_cancel    stop a task
    delfin_files     list the working folder
    delfin_upload    put a file into the working folder
    delfin_download  get a file from the working folder

Every task runs as ``delfin-agent chat -p ... --output-format stream-json
--supervised`` in the working folder: the agent's own sandbox, its own
permission profile, and its approvals go where
every other window answers them (dashboard, terminal, phone). Nothing that
comes through this door can approve anything. Its posture is capped by the
person's Settings; bypassPermissions only where they raised the cap (the
Pi, which is itself the sandbox), and the agent's cage stays either way.

Switched on per person in the dashboard (Settings > Claude Code access):
``~/.config/delfin/claude-access.json``. Off, every tool says so and does
nothing, and no key is registered. The PC's key is made on the PC
(Windows app, "Connect Claude Code") and registered through the app's
normal login (``enroll``); revoked in the same Settings section.

Both Pi set-ups: one account with people (``--person``: the person's home
under ``~/people/<name>``, as remote_bootstrap.sh gives it to the
dashboard) and one Linux account per person (no ``--person``: the
account's own home). A plain server account is the second case.
"""

from __future__ import annotations

import base64
import json
import os
import re
import shlex
import signal
import stat
import subprocess
import sys
import time
import uuid
from pathlib import Path
from typing import Any, Optional

#: Where a person switches the door on and sets it (their own home).
CONFIG_NAME = ".config/delfin/claude-access.json"

#: The working folder when the config names none (in the person's home).
DEFAULT_WORKSPACE = "claude_workspace"

#: The postures a task may start in, most careful first. The person's
#: Settings cap them (``max_mode``, "default" unless raised there).
#: bypassPermissions -- nothing inside the working folders is asked -- is
#: offered for a machine that is itself the sandbox (the Pi agent box); it
#: runs with ``--unattended`` and stays inside the agent's cage (bwrap,
#: the working folder): the cap lifts the questions, not the walls.
MODES = ("plan", "default", "acceptEdits", "bypassPermissions")

#: The comment that marks a key line of this door.
KEY_COMMENT = "delfin-claude-"

#: Largest file moved in one call either way (base64 inside JSON-RPC).
MAX_FILE_BYTES = 20 * 1024 * 1024

#: Longest a tool call waits for a task before it answers "still running".
MAX_WAIT_S = 600

#: Longest task text accepted.
MAX_PROMPT_CHARS = 100_000

_PERSON_RE = re.compile(r"[a-z0-9_][a-z0-9_-]{0,31}")
_KEY_RE = re.compile(r"ssh-ed25519 [A-Za-z0-9+/]+={0,2}( [A-Za-z0-9@._-]{1,64})?")
_JOB_RE = re.compile(r"[0-9a-f]{32}")
_SESSION_RE = re.compile(r"[A-Za-z0-9._-]{1,128}")
#: A provider as the agent's --provider takes it (claude, kit, blablador, ...).
_PROVIDER_RE = re.compile(r"[a-z][a-z0-9_-]{0,31}")
#: Model ids are the provider's own: Blablador's carry spaces and dashes
#: ("10 - Hydrogen 1.0 - ..."). Printable text of this length; the agent
#: says whether the provider serves it.
MAX_MODEL_CHARS = 200

#: ``python -c`` puts the current folder first on sys.path; a plain folder
#: named "delfin" in a home (an install root) would shadow the package.
NO_CWD = 'import sys; sys.path[:] = [p for p in sys.path if p not in ("", ".")]; '


class Refused(Exception):
    """A request this door does not carry out; the text says why."""


# -- whose door, which folders ---------------------------------------------------------------

def valid_person(person: str) -> str:
    person = str(person or "")
    if person and not _PERSON_RE.fullmatch(person):
        raise Refused("invalid person name")
    return person


def account_home() -> Path:
    """The Linux account's own home: where ~/.ssh/authorized_keys lives.

    With people on one account, HOME is the person's (~/people/<name>);
    remote_bootstrap.sh exports DELFIN_ACCOUNT_HOME before it switches."""
    explicit = os.environ.get("DELFIN_ACCOUNT_HOME", "")
    if explicit:
        return Path(explicit)
    home = Path.home()
    person = os.environ.get("DELFIN_PERSON", "")
    if person and home.parent.name == "people" and home.name == person:
        return home.parent.parent
    return home


def enter_person(person: str) -> None:
    """Take on a person's home the way remote_bootstrap.sh does for their
    dashboard, so the agent runs with their sessions, settings and keys.

    Only a home the person already has: it is made by their first
    connection with the DELFIN app, which also sets up the links into the
    account's installation. Refused when the account is not in people mode."""
    person = valid_person(person)
    if not person:
        return
    shared = Path.home()
    if not (shared / ".config/delfin/launcher-people.conf").is_file():
        raise Refused("this account is not shared by people; connect without a person")
    home = shared / "people" / person
    if not home.is_dir():
        raise Refused("no home for this person yet: connect once with the DELFIN app")
    os.environ["DELFIN_ACCOUNT_HOME"] = str(shared)
    os.environ["DELFIN_SETTINGS_DEFAULTS"] = str(shared / ".delfin_settings.json")
    os.environ["HOME"] = str(home)
    os.environ["DELFIN_PERSON"] = person
    os.environ["DELFIN_RUNTIME_DIR"] = str(home / ".run")


#: What a shared installation's agent.env may set for the door: the agent's
#: cage and the box's tool settings, as a person's login shell gets them.
_AGENT_ENV_KEYS = frozenset({
    "DELFIN_AGENT_SANDBOX", "DELFIN_AGENT_SANDBOX_NETWORK", "DELFIN_AGENT_SANDBOX_TIMEOUT",
    "DELFIN_MCP_ISOLATION", "PLAYWRIGHT_BROWSERS_PATH", "DELFIN_QM_TOOLS_ROOT",
})
_ENV_LINE_RE = re.compile(r"export ([A-Z_]+)=(\S*)")
_ENV_VALUE_RE = re.compile(r"[A-Za-z0-9_./:-]*")


def _root_file(path: Path) -> bool:
    """A plain file of root's that no one else may change."""
    try:
        st = path.lstat()
    except OSError:
        return False
    return stat.S_ISREG(st.st_mode) and st.st_uid == 0 and not st.st_mode & 0o022


def shared_install_env(root: Optional[Path] = None) -> dict:
    """What a person's login shell gives DELFIN in the one-account-per-person
    layout, for the door, which runs without it.

    sshd runs the door's forced command in a non-interactive shell, and the
    shell block of delfin-accounts sits behind ``.bashrc``'s interactive
    guard. Without this the door's agent would run without the box's MCP
    isolation and its defaults. Only root's files of the installation the
    door runs from (``<root>/agent.env``, ``<root>/settings-defaults.json``,
    root = the venv's parent), only the keys above, and a value already in
    the environment wins. Returns what was set."""
    if root is None:
        root = Path(sys.prefix).resolve().parent
    applied: dict = {}
    env_file = root / "agent.env"
    if _root_file(env_file):
        for line in env_file.read_text(encoding="utf-8", errors="replace").splitlines():
            m = _ENV_LINE_RE.fullmatch(line.strip())
            if not m or m.group(1) not in _AGENT_ENV_KEYS or m.group(1) in os.environ:
                continue
            value = m.group(2).strip("'\"")
            if _ENV_VALUE_RE.fullmatch(value):
                os.environ[m.group(1)] = applied[m.group(1)] = value
    defaults = root / "settings-defaults.json"
    if "DELFIN_SETTINGS_DEFAULTS" not in os.environ and _root_file(defaults):
        os.environ["DELFIN_SETTINGS_DEFAULTS"] = applied["DELFIN_SETTINGS_DEFAULTS"] = str(defaults)
    return applied


def config_path() -> Path:
    return Path.home() / CONFIG_NAME


def load_config() -> dict:
    """The person's settings for this door; switched off when unreadable."""
    try:
        data = json.loads(config_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        data = {}
    if not isinstance(data, dict):
        data = {}
    mode = str(data.get("max_mode") or "default")
    return {"enabled": data.get("enabled") is True,
            "max_mode": mode if mode in MODES else "default",
            "workspace": str(data.get("workspace") or DEFAULT_WORKSPACE)}


def save_config(*, enabled: bool, max_mode: str = "default", workspace: str = "") -> dict:
    """Written by the Settings tab: owner-only file, the folder made."""
    if max_mode not in MODES:
        raise Refused(f"mode must be one of {', '.join(MODES)}")
    data = {"enabled": bool(enabled), "max_mode": max_mode,
            "workspace": str(workspace or DEFAULT_WORKSPACE)}
    path = config_path()
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    tmp = path.with_suffix(".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)
    os.replace(tmp, path)
    workspace_dir(data).mkdir(parents=True, exist_ok=True, mode=0o700)
    return load_config()


def workspace_dir(config: Optional[dict] = None) -> Path:
    """The one folder tasks run in and files move through (inside the home)."""
    config = config or load_config()
    home = Path.home().resolve()
    raw = Path(os.path.expanduser(str(config.get("workspace") or DEFAULT_WORKSPACE)))
    folder = (raw if raw.is_absolute() else home / raw).resolve()
    if folder != home and home not in folder.parents:
        raise Refused("the working folder must lie inside the home")
    if folder == home:
        raise Refused("the working folder must not be the home itself")
    return folder


def require_enabled() -> dict:
    config = load_config()
    if not config["enabled"]:
        raise Refused("Claude Code access is switched off for this person "
                      "(DELFIN dashboard > Settings > Claude Code access)")
    return config


def inside(folder: Path, relative: str) -> Path:
    """*relative* under *folder*, refused when it leaves it (``..``, an
    absolute path, a link pointing out)."""
    rel = str(relative or "").replace("\\", "/").strip()
    if rel.startswith("/") or re.match(r"^[A-Za-z]:", rel):
        raise Refused("give a path relative to the working folder")
    target = (folder / rel).resolve()
    base = folder.resolve()
    if target != base and base not in target.parents:
        raise Refused("that path leaves the working folder")
    return target


# -- keys ------------------------------------------------------------------------------------

def _keys_file() -> Path:
    return account_home() / ".ssh" / "authorized_keys"


def forced_command(python: str, person: str, pythonpath: str = "") -> str:
    """The command a door key may run: this module's server, nothing else."""
    code = NO_CWD + "from delfin.agent.remote_gate import main; raise SystemExit(main())"
    parts = []
    if pythonpath:
        parts += ["env", "PYTHONPATH=" + pythonpath]
    parts += [python, "-c", code, "serve"]
    if person:
        parts += ["--person", person]
    return " ".join(shlex.quote(p) for p in parts)


def key_line(public_key: str, person: str, python: str, pythonpath: str = "") -> str:
    public_key = str(public_key or "").strip()
    if "\n" in public_key or "\r" in public_key or not _KEY_RE.fullmatch(public_key):
        raise Refused("not one plain ssh-ed25519 public key")
    command = forced_command(python, person, pythonpath)
    if "\\" in command or "\n" in command:
        raise Refused("the install path cannot be written into a key line")
    # sshd reads a quote inside command="..." when a backslash precedes it.
    escaped = command.replace('"', '\\"')
    who = person or os.environ.get("USER", "") or "account"
    body = " ".join(public_key.split()[:2])
    return f'restrict,command="{escaped}" {body} {KEY_COMMENT}{who}'


def list_keys() -> list[dict]:
    """The door keys of this account: who each is for, its fingerprint part."""
    try:
        lines = _keys_file().read_text(encoding="utf-8").splitlines()
    except OSError:
        return []
    out = []
    for line in lines:
        parts = line.split()
        if parts and parts[-1].startswith(KEY_COMMENT):
            body = next((p for p in parts if p.startswith("AAAA")), "")
            out.append({"for": parts[-1][len(KEY_COMMENT):], "key": body[-16:]})
    return out


def _rewrite_keys(keep) -> None:
    path = _keys_file()
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except FileNotFoundError:
        lines = []
    kept = [l for l in lines if keep(l)]
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    tmp = path.with_name(path.name + ".delfin-claude")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write("".join(l + "\n" for l in kept))
    os.replace(tmp, path)


def _is_door_line_of(line: str, who: str) -> bool:
    parts = line.split()
    return bool(parts) and parts[-1] == KEY_COMMENT + who


def revoke(who: str) -> bool:
    """Remove the door key of *who* (a person, or the account's user)."""
    before = len(list_keys())
    _rewrite_keys(lambda l: not _is_door_line_of(l, who))
    return len(list_keys()) < before


def enroll(public_key: str, person: str) -> str:
    """Register a PC's door key, replacing the person's earlier one.

    Run through the DELFIN app's normal login (remote_bootstrap.sh, role
    claude-enroll), after the person's home was taken on: only a person
    who switched the door on in their Settings gets a key."""
    require_enabled()
    workspace_dir().mkdir(parents=True, exist_ok=True, mode=0o700)
    line = key_line(public_key, person, sys.executable, os.environ.get("DELFIN_REPO_PATH", ""))
    who = line.split()[-1][len(KEY_COMMENT):]
    _rewrite_keys(lambda l: not _is_door_line_of(l, who))
    path = _keys_file()
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(line + "\n")
    os.chmod(path, 0o600)
    return who


# -- tasks -----------------------------------------------------------------------------------

def jobs_dir() -> Path:
    return Path.home() / ".delfin" / "claude_jobs"


def model_choice(provider: str = "", model: str = "", effort: str = "") -> dict:
    """The provider, model and effort a task asks for, checked; empty
    fields keep what the person's Settings say (as in the dashboard)."""
    from delfin.agent.service.choices import EFFORTS
    provider = str(provider or "").strip().lower()
    if provider and not _PROVIDER_RE.fullmatch(provider):
        raise Refused("invalid provider name")
    model = str(model or "").strip()
    if len(model) > MAX_MODEL_CHARS or any(ord(c) < 32 or ord(c) == 127 for c in model):
        raise Refused("invalid model name")
    effort = str(effort or "").strip().lower()
    if effort not in EFFORTS:
        raise Refused("effort must be one of " + ", ".join(e for e in EFFORTS if e))
    return {"provider": provider, "model": model, "effort": effort}


def _agent_argv(prompt: str, session: str, mode: str,
                choice: Optional[dict] = None) -> list[str]:
    argv = [sys.executable, "-c",
            NO_CWD + "from delfin.agent.cli import main; raise SystemExit(main())",
            "chat", "--print=" + prompt, "--output-format", "stream-json",
            "--permission-mode", mode, "--supervised"]
    # One word each, --name=value: a model id that starts with "-" stays a
    # value, never an option.
    for key in ("provider", "model", "effort"):
        value = (choice or {}).get(key) or ""
        if value:
            argv.append(f"--{key}={value}")
    if mode == "bypassPermissions":
        argv.append("--unattended")       # what the CLI requires alongside it
    if session:
        argv.append("--session=" + session)
    return argv


#: A task on a cluster login node: nobody sits at it and it runs for as
#: long as the task does -- the work kept off shared login nodes (issue
#: #640, hpc_guard). There it goes to a compute node as a SLURM job
#: (sbatch, the agent job settings of hpc_guard.job_settings: hpc.agent_*),
#: and only the door, which waits, stays on the login node. Files and the
#: job list are light and stay where they are.
SBATCH = "sbatch"
SQUEUE = "squeue"
SCANCEL = "scancel"


def _on_login_node() -> bool:
    from delfin.hpc_guard import on_login_node
    return on_login_node()


def _submit(argv: list[str], folder: Path, jdir: Path, env: dict) -> str:
    """Submit *argv* as a SLURM job; its id. The command goes into a job
    script in the job's own folder, every word shell-quoted: the task text
    is data there as it is in argv."""
    from delfin.hpc_guard import job_settings
    import shutil
    if not shutil.which(SBATCH):
        raise Refused("this is a cluster login node, and sbatch is not on PATH: "
                      "tasks cannot be sent to a compute node from here")
    job = job_settings()
    script = jdir / "job.sh"
    fd = os.open(script, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o700)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write("#!/bin/bash\n"
                 "# DELFIN: a task from Claude Code (delfin.agent.remote_gate)\n"
                 "exec " + " ".join(shlex.quote(a) for a in argv) + "\n")
    cmd = [SBATCH, "--parsable", "--job-name=delfin-claude",
           f"--partition={job['partition']}", f"--time={job['time']}",
           "--nodes=1", "--ntasks=1", f"--cpus-per-task={int(job['cpus'])}",
           f"--mem={job['mem']}", f"--chdir={folder}",
           f"--output={jdir / 'out.jsonl'}", f"--error={jdir / 'err.log'}", str(script)]
    done = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=60)
    slurm_id = (done.stdout or "").strip().split(";")[0]
    if done.returncode != 0 or not slurm_id.isdigit():
        raise Refused("the cluster did not take the job: " + (done.stderr or done.stdout or "").strip()[:500])
    return slurm_id


def _slurm_running(slurm_id: str) -> bool:
    """Queued or running, as squeue says; an unanswered squeue counts as
    running (better to say "still running" than to call a job ended)."""
    try:
        done = subprocess.run([SQUEUE, "-h", "-j", slurm_id, "-o", "%T"],
                              capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return True
    if done.returncode != 0:
        return "Invalid job id" not in (done.stderr or "")
    return bool(done.stdout.strip())


def start_task(prompt: str, session: str = "", mode: str = "",
               provider: str = "", model: str = "", effort: str = "") -> dict:
    config = require_enabled()
    choice = model_choice(provider, model, effort)
    prompt = str(prompt or "").strip()
    if not prompt:
        raise Refused("a task needs some text")
    if len(prompt) > MAX_PROMPT_CHARS:
        raise Refused(f"the task text is longer than {MAX_PROMPT_CHARS} characters")
    session = str(session or "").strip()
    if session and not _SESSION_RE.fullmatch(session):
        raise Refused("invalid session id")
    mode = str(mode or config["max_mode"])
    if mode not in MODES:
        raise Refused(f"mode must be one of {', '.join(MODES)}")
    if MODES.index(mode) > MODES.index(config["max_mode"]):
        raise Refused(f"mode {mode} is above what Settings allow ({config['max_mode']})")
    folder = workspace_dir(config)
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    job = uuid.uuid4().hex
    jdir = jobs_dir() / job
    jdir.mkdir(parents=True, mode=0o700)
    (jdir / "request.json").write_text(json.dumps(
        {"prompt": prompt[:2000], "session": session, "mode": mode,
         **choice, "started_at": time.time()}), encoding="utf-8")
    env = dict(os.environ)
    env["DELFIN_REMOTE_CLIENT"] = "claude-code"
    argv = _agent_argv(prompt, session, mode, choice)
    if _on_login_node():
        slurm_id = _submit(argv, folder, jdir, env)
        (jdir / "slurm").write_text(slurm_id, encoding="utf-8")
        return {"job_id": job, "slurm_job": slurm_id}
    with open(jdir / "out.jsonl", "wb") as out, open(jdir / "err.log", "wb") as err:
        proc = subprocess.Popen(argv, cwd=str(folder),
                                stdin=subprocess.DEVNULL, stdout=out, stderr=err,
                                env=env, start_new_session=True, close_fds=True)
    (jdir / "pid").write_text(str(proc.pid), encoding="utf-8")
    return {"job_id": job}


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    try:                                  # a zombie child of this process
        done, _ = os.waitpid(pid, os.WNOHANG)
        return done == 0
    except ChildProcessError:
        return True
    except OSError:
        return True


def job_status(job: str) -> dict:
    if not _JOB_RE.fullmatch(str(job or "")):
        raise Refused("invalid job id")
    jdir = jobs_dir() / job
    if not jdir.is_dir():
        raise Refused("no such job")
    try:
        pid = int((jdir / "pid").read_text())
    except (OSError, ValueError):
        pid = 0
    try:
        slurm_id = (jdir / "slurm").read_text().strip()
    except OSError:
        slurm_id = ""
    result, info, waiting, last = None, None, "", ""
    session_seen, tool_calls = "", 0
    try:
        lines = (jdir / "out.jsonl").read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        lines = []
    for raw in lines:
        try:
            event = json.loads(raw)
        except ValueError:
            continue
        if not isinstance(event, dict):
            continue
        kind = str(event.get("type") or "")
        if kind == "result":
            result = event
        elif kind == "run_info":
            info = event
        elif kind == "session":
            session_seen = str(event.get("session_id") or "")
        elif kind == "tool_use":
            tool_calls += 1
        elif kind in ("permission_request", "approval_request"):
            waiting = "an approval: answer it in the DELFIN dashboard, terminal or phone"
        elif kind:
            last = kind
    if slurm_id.isdigit():
        running = result is None and _slurm_running(slurm_id)
    else:
        running = pid > 0 and _alive(pid) and result is None
    out: dict[str, Any] = {"job_id": job, "running": running}
    if session_seen:
        out["session_id"] = session_seen
    out["tool_calls"] = tool_calls
    try:
        started = float(json.loads((jdir / "request.json").read_text(encoding="utf-8"))["started_at"])
        if running:
            out["elapsed_s"] = round(time.time() - started, 1)
    except (OSError, ValueError, KeyError, TypeError):
        pass
    if slurm_id:
        out["slurm_job"] = slurm_id
    if result is not None:
        answer = result.get("text") or ""
        notes = ""
        if isinstance(info, dict) and isinstance(info.get("answer"), str):
            # The model's own answer; the harness's notes beside it.
            answer, notes = info["answer"], str(info.get("notes") or "")
        out.update({"done": True, "session_id": result.get("session_id") or session_seen,
                    "answer": answer, "error": result.get("error") or ""})
        if notes:
            out["notes"] = notes
        # What answered and what it took. A turn that ended without an
        # answer says why (stop_reason: max_tokens, a round limit, ...).
        out.update(run_report(info, result))
        if result.get("denials"):
            out["denials"] = result["denials"]
        if isinstance(info, dict) and isinstance(info.get("empty_turn"), dict):
            out["empty_turn"] = info["empty_turn"]
        if not answer.strip() and not out["error"]:
            out["why_no_answer"] = out.get("stop_reason") or "the turn ended without text"
    elif not running:
        try:
            err = (jdir / "err.log").read_text(encoding="utf-8", errors="replace")[-2000:]
        except OSError:
            err = ""
        out.update({"done": True, "error": err or "the task ended without an answer"})
    else:
        out.update({"done": False, "waiting_for": waiting, "last_event": last})
    return out


def run_report(info: Optional[dict], result: dict) -> dict:
    """Provider, model, effort, tokens, duration and stop reason of a
    finished task, from the agent's run_info and result events."""
    info = info if isinstance(info, dict) else {}
    out: dict[str, Any] = {}
    for key in ("provider", "model", "effort", "duration_s"):
        if info.get(key) not in (None, ""):
            out[key] = info[key]
    for key in ("input_tokens", "output_tokens", "stop_reason"):
        if result.get(key) not in (None, ""):
            out[key] = result[key]
    if result.get("model_switches"):
        out["model_switches"] = result["model_switches"]
    return out


def wait_for(job: str, wait_seconds: float) -> dict:
    deadline = time.monotonic() + max(0.0, min(float(wait_seconds or 0), MAX_WAIT_S))
    while True:
        status = job_status(job)
        if status.get("done") or time.monotonic() >= deadline:
            return status
        time.sleep(1.0)


def list_jobs(limit: int = 10) -> list[dict]:
    out = []
    root = jobs_dir()
    if not root.is_dir():
        return out
    dirs = sorted((d for d in root.iterdir() if _JOB_RE.fullmatch(d.name)),
                  key=lambda d: d.stat().st_mtime, reverse=True)
    for d in dirs[:max(1, min(int(limit or 10), 100))]:
        try:
            req = json.loads((d / "request.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            req = {}
        status = job_status(d.name)
        out.append({"job_id": d.name, "task": str(req.get("prompt") or "")[:200],
                    "session_id": status.get("session_id") or req.get("session") or "",
                    "running": status.get("running"), "done": status.get("done")})
    return out


def cancel(job: str) -> dict:
    status = job_status(job)
    if not status.get("running"):
        return {"job_id": job, "stopped": False, "note": "not running"}
    slurm_id = status.get("slurm_job") or ""
    if slurm_id:
        subprocess.run([SCANCEL, slurm_id], capture_output=True, timeout=30)
        return {"job_id": job, "stopped": True, "slurm_job": slurm_id}
    pid = int((jobs_dir() / job / "pid").read_text())
    try:
        os.killpg(pid, signal.SIGTERM)       # its own session (start_new_session)
    except OSError:
        pass
    return {"job_id": job, "stopped": True}


# -- files -----------------------------------------------------------------------------------

def list_files(path: str = "") -> list[dict]:
    require_enabled()
    folder = workspace_dir()
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    target = inside(folder, path)
    if not target.is_dir():
        raise Refused("no such folder in the working folder")
    out = []
    for entry in sorted(target.iterdir())[:500]:
        try:
            info = entry.stat()
        except OSError:
            continue
        out.append({"name": entry.name, "dir": entry.is_dir(),
                    "bytes": info.st_size if entry.is_file() else None})
    return out


def upload(path: str, content_base64: str, overwrite: bool = False) -> dict:
    require_enabled()
    folder = workspace_dir()
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    target = inside(folder, path)
    if target == folder.resolve():
        raise Refused("give a file name")
    try:
        data = base64.b64decode(str(content_base64 or ""), validate=True)
    except (ValueError, TypeError):
        raise Refused("content_base64 is not valid base64") from None
    if len(data) > MAX_FILE_BYTES:
        raise Refused(f"larger than {MAX_FILE_BYTES // (1024 * 1024)} MB")
    if target.exists() and not overwrite:
        raise Refused("the file exists; pass overwrite=true to replace it")
    if target.is_symlink() or (target.exists() and not target.is_file()):
        raise Refused("not a plain file")
    target.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | getattr(os, "O_NOFOLLOW", 0), 0o600)
    with os.fdopen(fd, "wb") as fh:
        fh.write(data)
    return {"path": str(target.relative_to(folder.resolve())), "bytes": len(data)}


def download(path: str) -> dict:
    require_enabled()
    folder = workspace_dir()
    target = inside(folder, path)
    if not target.is_file():
        raise Refused("no such file in the working folder")
    size = target.stat().st_size
    if size > MAX_FILE_BYTES:
        raise Refused(f"larger than {MAX_FILE_BYTES // (1024 * 1024)} MB")
    return {"path": str(target.relative_to(folder.resolve())), "bytes": size,
            "content_base64": base64.b64encode(target.read_bytes()).decode("ascii")}


# -- the MCP server --------------------------------------------------------------------------

def _answer(fn, *args, **kwargs) -> str:
    """Every tool answers JSON; a refusal is an answer, not a crash."""
    try:
        return json.dumps(fn(*args, **kwargs), ensure_ascii=False)
    except Refused as exc:
        return json.dumps({"refused": str(exc)}, ensure_ascii=False)


def serve(person: str = "") -> int:
    shared_install_env()
    enter_person(person)
    from delfin.mcp_compat import load_server_class

    mcp = load_server_class()(
        "delfin-agent",
        instructions=(
            "The DELFIN agent on this machine, used like a subagent: give it a "
            "task (delfin_task), follow it (delfin_result), continue its session "
            "later (delfin_task with session_id). Files move through one working "
            "folder (delfin_files, delfin_upload, delfin_download). Approvals the "
            "agent asks for are answered by the person in DELFIN, never here."),
    )

    @mcp.tool()
    def delfin_task(prompt: str, session_id: str = "", mode: str = "",
                    wait_seconds: int = 60, provider: str = "", model: str = "",
                    effort: str = "") -> str:
        """Give the DELFIN agent a task. session_id continues an earlier
        session; mode is plan, default or acceptEdits (capped by the person's
        Settings). provider, model and effort (low, medium, high, xhigh)
        choose what answers; left empty, the person's Settings decide, as in
        the dashboard. Waits up to wait_seconds, then reports; follow a
        running task with delfin_result."""
        try:
            job = start_task(prompt, session_id, mode, provider, model, effort)["job_id"]
            return json.dumps(wait_for(job, wait_seconds), ensure_ascii=False)
        except Refused as exc:
            return json.dumps({"refused": str(exc)}, ensure_ascii=False)

    @mcp.tool()
    def delfin_result(job_id: str, wait_seconds: int = 60) -> str:
        """How a task stands. While it runs: elapsed_s, tool_calls so far and
        its session_id. Once done: the model's answer (DELFIN's own notes
        apart in notes), session_id, which provider, model and effort
        answered, the tokens in and out, the duration, the stop reason
        (max_tokens, empty, refused, ...; why_no_answer when it gave none)
        and the refused tool calls (denials)."""
        return _answer(wait_for, job_id, wait_seconds)

    @mcp.tool()
    def delfin_jobs(limit: int = 10) -> str:
        """The tasks given through this door, newest first."""
        return _answer(list_jobs, limit)

    @mcp.tool()
    def delfin_cancel(job_id: str) -> str:
        """Stop a running task."""
        return _answer(cancel, job_id)

    @mcp.tool()
    def delfin_files(path: str = "") -> str:
        """List a folder inside the working folder."""
        return _answer(list_files, path)

    @mcp.tool()
    def delfin_upload(path: str, content_base64: str, overwrite: bool = False) -> str:
        """Put a file (base64, at most 20 MB) into the working folder."""
        return _answer(upload, path, content_base64, overwrite)

    @mcp.tool()
    def delfin_download(path: str) -> str:
        """Get a file (base64, at most 20 MB) from the working folder."""
        return _answer(download, path)

    mcp.run(transport="stdio")
    return 0


def main(argv: Optional[list[str]] = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(prog="delfin-agent-remote")
    sub = parser.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("serve", help="the MCP server a door key runs")
    s.add_argument("--person", default="")
    e = sub.add_parser("enroll", help="register this PC's door key (public key on stdin)")
    e.add_argument("--person", default="")
    args = parser.parse_args(argv)
    try:
        if args.cmd == "serve":
            return serve(args.person)
        person = valid_person(args.person)
        who = enroll(sys.stdin.readline(), person)
        print("DELFIN_CLAUDE_ENROLLED:" + who, flush=True)
        return 0
    except Refused as exc:
        print(f"DELFIN: {exc}", file=sys.stderr, flush=True)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
