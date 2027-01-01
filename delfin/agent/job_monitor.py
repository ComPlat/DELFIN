"""Proactive SLURM job monitoring with autonomous failure diagnosis.

The OpenClaw-inspired "always-on" piece (concept only — no external code):
a small **headless daemon** that outlives the dashboard, watches the
user's SLURM jobs, and when one fails runs ONE read-only agent turn to
diagnose the cause — then saves the diagnosis as a loadable session,
fires a desktop notification and (optionally) a webhook.

Cost & consent rules (hard requirements):
- **Opt-in**: ``agent.job_monitor.enabled`` defaults to **False**; ``main()``
  refuses to run while disabled.  Configurable in the Settings tab.
- The watch loop itself is **LLM-free** (squeue/sacct + file checks — zero
  tokens).  Only a detected failure triggers a single diagnosis turn, and
  even that can be disabled separately (``auto_diagnose``) so monitoring
  alone never costs tokens.
- The diagnosis turn runs with ``permission_mode="plan"`` (read-only):
  headless has no UI to confirm anything, therefore it must never mutate.

Communication with the dashboard is file-based (robust on HPC, no
sockets): ``~/.delfin/watched_jobs.json`` (watch list, shared),
``~/.delfin/monitor_findings.jsonl`` (append-only findings the dashboard
polls), ``~/.delfin/job_monitor.pid`` (single-instance guard).

Every scheduler query is TRI-state — a state, "the scheduler does not
know this id", or "the scheduler could not be asked".  Collapsing the last
two into one empty answer is what made an unreachable queue look like a
quiet one, indefinitely.  And the daemon polls the agent's own
per-workspace watch lists as well as the shared one: those are where a
job the agent submitted itself is recorded, and they used to be read only
from inside a turn.
"""

from __future__ import annotations

import json
import os
import re
import time

from delfin import scheduler_client
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

from . import pid_lock as _pid_lock
from . import provider_table as _provider_table


_DELFIN_DIR = Path.home() / ".delfin"
_WATCHED_PATH = _DELFIN_DIR / "watched_jobs.json"
_FINDINGS_PATH = _DELFIN_DIR / "monitor_findings.jsonl"
_PID_PATH = _DELFIN_DIR / "job_monitor.pid"

# SLURM states that mean "this job is over and did NOT succeed".
_FAILURE_STATES = frozenset({
    "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
    "PREEMPTED", "BOOT_FAIL", "DEADLINE",
})
_OK_TERMINAL_STATES = frozenset({"COMPLETED"})

# Known error signatures in .err/.out files → short labels the diagnosis
# prompt (and the notification) can use.  Grown from real cases — the
# venv/tarball entry is a production failure from a field report.
ERROR_SIGNATURES: tuple[tuple[str, str], ...] = (
    (r"bin/activate: No such file or directory", "venv-activation-failed"),
    # Slurm says "oom_kill event" (an underscore) beside the cgroup handler's line.
    (r"(?i)out.of.memory|oom.kill|Killed", "out-of-memory"),
    (r"(?i)DUE TO TIME LIMIT", "slurm-timelimit"),
    (r"(?i)SCF NOT CONVERGED|SCF did not converge", "scf-not-converged"),
    (r"(?i)ORCA finished by error termination", "orca-error-termination"),
    (r"(?i)No such file or directory", "file-missing"),
    (r"(?i)Disk quota exceeded", "disk-quota"),
    (r"(?i)Permission denied", "permission-denied"),
    (r"(?i)segmentation fault|signal 11", "segfault"),
)


@dataclass
class Finding:
    job_id: str
    folder: str
    state: str
    signatures: list[str] = field(default_factory=list)
    ts: float = field(default_factory=time.time)
    diagnosis_session: str = ""
    summary: str = ""
    # Agent fix-assessment payload (delfin.agent.job_fix.assess) — routing
    # class + (for SLURM-resource kills) a prepared, confirm-gated fix.
    fix: dict = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

def monitor_settings(settings: dict | None = None) -> dict:
    if settings is None:
        try:
            from delfin.user_settings import load_settings
            settings = load_settings()
        except Exception:
            settings = {}
    cfg = ((settings or {}).get("agent") or {}).get("job_monitor") or {}
    return {
        "enabled": bool(cfg.get("enabled", False)),
        "interval_s": int(cfg.get("interval_s", 600) or 600),
        "auto_diagnose": bool(cfg.get("auto_diagnose", True)),
        "webhook_url": str(cfg.get("webhook_url", "") or ""),
        # Diagnosis provider/model/backend — empty = agent defaults, so the
        # user can pin e.g. a cheap model for monitoring in the Settings tab.
        "provider": str(cfg.get("provider", "") or ""),
        "model": str(cfg.get("model", "") or ""),
        "backend": str(cfg.get("backend", "") or ""),
    }


# ---------------------------------------------------------------------------
# Watch list (shared file: dashboard writes, daemon reads — and vice versa)
# ---------------------------------------------------------------------------

# Upper bound on a watch file that is read at all. A watch entry is
# ~200 bytes and entries are pruned after seven days, so 1 MiB is ~5000
# live watches; a larger file is not one this module wrote.
WATCH_FILE_MAX_BYTES = 1 << 20


def read_watch_file(path: Path | str) -> Optional[dict]:
    """The parsed top-level mapping of a watch file, or None.

    Input: a path to a watch file (the per-workspace agent watch file,
    the shared ``~/.delfin/watched_jobs.json`` or the workspace index).
    Output: the JSON object it holds; None when the path is missing, is
    not a regular file (FIFO, socket, device, directory), is a symlink,
    is larger than ``WATCH_FILE_MAX_BYTES``, is not UTF-8 JSON, or holds
    a non-object. Never raises.

    Opened ``O_NONBLOCK | O_NOFOLLOW`` and checked with ``fstat`` on the
    open descriptor, so the type check and the read see the same inode:
    a FIFO open returns at once and is then refused, a symlink in the
    last component fails the open (ELOOP), and at most
    ``WATCH_FILE_MAX_BYTES + 1`` bytes are read whatever ``st_size``
    said. The agent watch file lives in a model-writable workspace and
    is read at every turn start, so the read must be bounded in time and
    size. Cost: one open + fstat + read, as before. Symlinked parent
    directories are still followed (``O_NOFOLLOW`` covers the last
    component only), so a ``~/.delfin`` that is itself a link keeps
    working.

    Rejected: ``Path.is_file()`` before ``read_text()`` (follows links,
    and the path can be swapped between check and open); ``signal.alarm``
    around a blocking read (main thread only, and the dashboard reads
    from worker threads).
    """
    import stat as _stat
    try:
        flags = (os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
                 | getattr(os, "O_NOFOLLOW", 0))
        fd = os.open(str(path), flags)
    except Exception:
        return None
    try:
        st = os.fstat(fd)
        if (not _stat.S_ISREG(st.st_mode)
                or st.st_size > WATCH_FILE_MAX_BYTES):
            return None
        with os.fdopen(fd, "rb") as fh:
            fd = -1
            raw = fh.read(WATCH_FILE_MAX_BYTES + 1)
        if len(raw) > WATCH_FILE_MAX_BYTES:
            return None
        data = json.loads(raw.decode("utf-8"))
        return data if isinstance(data, dict) else None
    except Exception:
        return None
    finally:
        if fd >= 0:
            try:
                os.close(fd)
            except OSError:
                pass


def load_watched(path: Path | None = None) -> dict:
    """The watch list at ``path`` (default: the shared file), as
    ``{"jobs": {...}, ...}``; ``{"jobs": {}}`` for anything
    :func:`read_watch_file` refuses or a ``jobs`` that is no mapping.

    A ``jobs`` value that is not itself a mapping is dropped: the file
    sits in a model-writable workspace, and a string or number under a job
    id used to reach ``_kind(j, e or {})`` in ``check_agent_jobs`` (and
    ``info.get(...)`` in ``check_once``) as an ``AttributeError``, which
    killed the daemon's poll and the turn start rather than reading as an
    unknown job. A non-mapping value is no watch entry this module wrote.

    The empty view is the answer for every caller, the turn start
    included: it never blocks and never raises. No warning is emitted --
    the file sits in a model-writable workspace and is read on every
    turn and daemon tick, so an attention event per refusal would be a
    channel the model can flood. The next write (``save_watched``)
    replaces the refused entry with a regular file; for an oversize file
    the entries it held are dropped then, which a file this module wrote
    does not reach (see ``WATCH_FILE_MAX_BYTES``)."""
    data = read_watch_file(path or _WATCHED_PATH)
    if data is None:
        return {"jobs": {}}
    jobs = data.get("jobs", {})
    if not isinstance(jobs, dict):
        data["jobs"] = {}
    elif any(not isinstance(v, dict) for v in jobs.values()):
        data["jobs"] = {k: v for k, v in jobs.items() if isinstance(v, dict)}
    return data


def save_watched(data: dict, path: Path | None = None) -> None:
    p = path or _WATCHED_PATH
    p.parent.mkdir(parents=True, exist_ok=True)
    # Atomic (temp file + os.replace, the memory_store._atomic_write
    # pattern): daemon and dashboard share this file — a reader racing a
    # plain truncate-write would observe an empty or torn watch list.
    # os.replace renames over the last path component without opening
    # it, so a symlink or FIFO there is replaced, never written through;
    # mkstemp creates the temp file O_EXCL in the same directory.
    import tempfile
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{p.name}.", suffix=".tmp", dir=str(p.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(data, indent=2))
        os.replace(tmp, p)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass


def add_watch(job_id: str, folder: str = "", path: Path | None = None) -> dict:
    data = load_watched(path)
    data.setdefault("jobs", {})[str(job_id)] = {
        "folder": folder, "added_at": time.time(), "last_state": "",
    }
    save_watched(data, path)
    return data


def auto_watch_if_enabled(job_id: str, folder: str = "") -> bool:
    """Auto-add a freshly submitted SLURM job to the watch list.

    Called from the dashboard submit paths. Respects the opt-in: a no-op
    unless ``agent.job_monitor.enabled`` is true, so the watch list never
    grows silently for users who didn't turn monitoring on."""
    try:
        jid = str(job_id).strip()
        if not jid.isdigit():
            return False
        if not monitor_settings()["enabled"]:
            return False
        add_watch(jid, folder)
        return True
    except Exception:
        return False


def remove_watch(job_id: str, path: Path | None = None) -> dict:
    data = load_watched(path)
    data.get("jobs", {}).pop(str(job_id), None)
    save_watched(data, path)
    return data


# ---------------------------------------------------------------------------
# SLURM polling (LLM-free, injectable for tests)
# ---------------------------------------------------------------------------

# "The scheduler could not be asked" — as distinct from "the scheduler
# answered and does not know this id". Both used to arrive as the empty
# string, which is why a watch list could sit for days reporting nothing
# changed while the queue it was watching was unreachable.
STATE_UNAVAILABLE = "UNAVAILABLE"
#: The shared scheduler client's gate was closed, so nothing was asked.
#: Unlike STATE_UNAVAILABLE this is no degradation: the next poll asks.
STATE_THROTTLED = "THROTTLED"


def _default_run(cmd: list[str]) -> Optional[str]:
    """Run a scheduler query, throttled through the shared scheduler client.

    Every scheduler query the daemon issues goes through
    :func:`delfin.scheduler_client.query`, the single process-wide gate
    that lets a distinct query kind reach the scheduler at most once per
    25 s and serves the shared cache while the gate is closed (wave-11
    finding 1: idle terminals must not each hammer ``squeue``). ``None``
    means the scheduler could not be run; :data:`scheduler_client.THROTTLED`
    means the gate is closed for a not-yet-cached argv.
    """
    result = scheduler_client.query(
        scheduler_client.kind_of_argv(cmd), list(cmd))
    return result  # type: ignore[return-value]  # str, None or THROTTLED


def _parse_state_lines(text: Optional[str]) -> dict[str, str]:
    states: dict[str, str] = {}
    for line in (text or "").splitlines():
        parts = line.split()
        if len(parts) >= 2:
            states[parts[0]] = parts[1].upper().rstrip("+")
    return states


# One id at a time is the fallback, not the normal path; a watch list that
# has grown large must not turn one aged-out id into N slow queries.
_MAX_PER_ID_RETRIES = 24


def query_job_states_detailed(
    job_ids: list[str],
    run_fn: Callable[[list[str]], Optional[str]] = _default_run,
) -> dict[str, str]:
    """Return {job_id: STATE | "" | STATE_UNAVAILABLE} for EVERY id asked.

    Three answers, deliberately kept apart:

    * a state — the scheduler answered about this job;
    * ``""`` — the scheduler answered and does not know this id (it aged
      out of accounting, or was never real);
    * :data:`STATE_UNAVAILABLE` — the scheduler could not be asked.

    ``squeue -j`` fails as a whole as soon as ONE id has left the queue, so
    a batch that comes back empty-handed is retried per id before anything
    is concluded from it. Dropping the batch silently is how a watch list
    of ten jobs stopped reporting because the eleventh had finished.
    """
    result: dict[str, str] = {j: STATE_UNAVAILABLE for j in job_ids}
    if not job_ids:
        return result

    throttled = False

    def _squeue(ids: list[str]) -> Optional[dict[str, str]]:
        nonlocal throttled
        out = run_fn(["squeue", "-j", ",".join(ids), "-h", "-o", "%i %T"])
        if out is scheduler_client.THROTTLED:
            throttled = True
            return None
        return None if out is None else _parse_state_lines(out)

    found = _squeue(job_ids)
    if found is None and len(job_ids) > 1 and not throttled:
        found = {}
        for jid in job_ids[:_MAX_PER_ID_RETRIES]:
            one = _squeue([jid])
            if one:
                found.update(one)
    for jid, state in (found or {}).items():
        if jid in result:
            result[jid] = state
    if throttled:
        for jid in job_ids:
            if result[jid] == STATE_UNAVAILABLE:
                result[jid] = STATE_THROTTLED

    # Anything squeue did not place is asked of accounting. sacct answers
    # for finished jobs and is happy to be asked about ids it does not know.
    missing = [j for j in job_ids
               if result.get(j) in ("", STATE_UNAVAILABLE, STATE_THROTTLED)]
    if missing:
        out = run_fn(["sacct", "-j", ",".join(missing), "-n", "-X",
                      "-o", "JobID,State"])
        if out is scheduler_client.THROTTLED:
            for jid in missing:
                if result[jid] == STATE_UNAVAILABLE:
                    result[jid] = STATE_THROTTLED
        elif out is not None:
            acct = _parse_state_lines(out)
            for jid in missing:
                result[jid] = acct.get(jid, "")
    return result


def scan_error_signatures(folder: str, max_bytes: int = 65536) -> list[str]:
    """Tail .err/.out/.log files in ``folder`` and label known signatures."""
    found: list[str] = []
    base = Path(folder).expanduser()
    if not base.is_dir():
        return found
    candidates = sorted(
        [p for ext in ("*.err", "*.out", "*.log") for p in base.glob(ext)],
        key=lambda p: p.stat().st_mtime if p.exists() else 0,
        reverse=True,
    )[:6]
    for f in candidates:
        try:
            size = f.stat().st_size
            with f.open("rb") as fh:
                if size > max_bytes:
                    fh.seek(-max_bytes, os.SEEK_END)
                text = fh.read().decode("utf-8", errors="replace")
        except Exception:
            continue
        for pattern, label in ERROR_SIGNATURES:
            if label not in found and re.search(pattern, text):
                found.append(label)
    return found


def check_once(
    path: Path | None = None,
    run_fn: Callable[[list[str]], Optional[str]] = _default_run,
) -> list[Finding]:
    """One LLM-free poll: detect newly failed watched jobs.

    A job the scheduler could not be asked about keeps its last known
    state rather than reading as "nothing changed" — the two look
    identical in the file, and only one of them is a reason to stop
    worrying."""
    data = load_watched(path)
    jobs = data.get("jobs", {})
    if not jobs:
        return []
    states = query_job_states_detailed(list(jobs.keys()), run_fn)
    findings: list[Finding] = []
    for job_id, info in jobs.items():
        state = states.get(job_id, "")
        prev = info.get("last_state", "")
        if state == STATE_THROTTLED:
            continue  # not asked this time; nothing changed, nothing to say
        if state == STATE_UNAVAILABLE:
            info["unavailable_since"] = info.get("unavailable_since") or time.time()
            continue
        info.pop("unavailable_since", None)
        if state:
            info["last_state"] = state
        terminal_fail = state in _FAILURE_STATES
        if terminal_fail and prev not in _FAILURE_STATES:
            findings.append(Finding(
                job_id=job_id,
                folder=info.get("folder", ""),
                state=state,
                signatures=scan_error_signatures(info.get("folder", "")),
            ))
    save_watched(data, path)
    return findings


# ---------------------------------------------------------------------------
# Agent-registered jobs (per-workspace watch list for the tool layer)
# ---------------------------------------------------------------------------

_AGENT_WATCH_FILENAME = "agent_watched_jobs.json"
_AGENT_WATCH_MAX_AGE_S = 7 * 24 * 3600   # prune abandoned entries (~7 days)
# Per-user list of workspaces that hold an agent watch file, so the headless
# daemon can find them. Without it the daemon polled ONLY its own
# ~/.delfin/watched_jobs.json while everything the agent registered went to
# a per-workspace file that is read from inside a turn -- so once the
# session ended, the agent's own twelve-hour job was watched by nobody,
# while the tool result had promised the opposite in so many words.
_AGENT_WATCH_INDEX_PATH = _DELFIN_DIR / "agent_watch_index.json"


def _agent_watch_path(workspace: str | Path) -> Path:
    return Path(workspace).expanduser() / ".delfin" / _AGENT_WATCH_FILENAME


def _note_agent_watch_workspace(workspace: str | Path) -> None:
    """Record that ``workspace`` holds an agent watch file. Best-effort."""
    try:
        ws = str(Path(workspace).expanduser())
        now = time.time()
        data = read_watch_file(_AGENT_WATCH_INDEX_PATH) or {}
        seen = data.get("workspaces")
        if not isinstance(seen, dict):
            seen = {}
        seen = {w: t for w, t in seen.items()
                if float(t or 0.0) >= now - _AGENT_WATCH_MAX_AGE_S}
        seen[ws] = now
        _AGENT_WATCH_INDEX_PATH.parent.mkdir(parents=True, exist_ok=True)
        save_watched({"workspaces": seen}, _AGENT_WATCH_INDEX_PATH)
    except Exception:
        pass


def agent_watch_workspaces() -> list[str]:
    """Workspaces with an agent watch file, newest registration first."""
    try:
        data = read_watch_file(_AGENT_WATCH_INDEX_PATH) or {}
        seen = data.get("workspaces")
        if not isinstance(seen, dict):
            return []
        return [w for w, _ in sorted(seen.items(), key=lambda kv: -float(kv[1] or 0))
                if _agent_watch_path(w).is_file()]
    except Exception:
        return []


def _classify_job_id(jid: str, workspace: str | Path) -> str:
    """Decide whether ``jid`` is a background-bash job or a SLURM id.

    The id SHAPE is not sufficient: background-bash ids are hex tokens,
    and roughly one in forty is all digits, which the digit heuristic
    then mistook for a SLURM job — its completion was polled via
    squeue/sacct forever and never reported. The bash registry knows its
    own jobs, so ask it first and keep the heuristic only for ids it does
    not know (SLURM ids, or bash jobs from a process that is gone).
    """
    if jid.startswith("ci:"):
        return "ci"
    try:
        from delfin.agent import bash_jobs as _bj
        if _bj.get_registry().get(jid, workspace) is not None:
            return "bash"
    except Exception:
        pass
    return "slurm" if jid.isdigit() else "bash"


def register_agent_job(
    workspace: str | Path,
    job_id_or_slurm_id: str,
    description: str = "",
    extra: Optional[dict] = None,
) -> dict:
    """Add a watch entry for a job the agent itself started. LLM-free.

    Per-workspace sibling of the daemon's ``~/.delfin/watched_jobs.json``
    (same ``{"jobs": {...}}`` structure, same load/save helpers), stored
    in ``<workspace>/.delfin/agent_watched_jobs.json``. Numeric ids are
    SLURM jobs (squeue/sacct); anything else is a background-bash job id
    from :mod:`delfin.agent.bash_jobs`. Returns the stored entry."""
    jid = str(job_id_or_slurm_id).strip()
    if not jid:
        raise ValueError("job id must be non-empty")
    kind = _classify_job_id(jid, workspace)
    path = _agent_watch_path(workspace)
    data = load_watched(path)
    entry = {
        "kind": kind,
        "description": str(description or "")[:300],
        "folder": str(Path(workspace).expanduser()),
        "added_at": time.time(),
        "last_state": "",
    }
    entry.update(extra or {})
    data.setdefault("jobs", {})[jid] = entry
    save_watched(data, path)
    _note_agent_watch_workspace(workspace)
    return entry


def session_is_watched(workspace: str | Path, session_id: str) -> bool:
    """Whether a job or batch this session started is still being followed.

    Such a session is parked on purpose: the watcher wakes it when the job
    ends. Only entries that name the session count, and only those not yet
    in a terminal state; an empty session id counts nothing. Never raises."""
    if not session_id or not workspace:
        return False
    try:
        jobs = load_watched(_agent_watch_path(workspace)).get("jobs", {})
    except Exception:
        return False
    done = _OK_TERMINAL_STATES | _FAILURE_STATES
    return any(isinstance(e, dict) and e.get("session_id") == session_id
               and e.get("last_state") not in done for e in jobs.values())


def unwatch_agent_job(workspace: str | Path, job_id: str) -> bool:
    """Stop watching a job. The job itself is not touched: a cluster job or
    a CI run goes on, only nobody is told when it ends. True if it was
    watched."""
    path = _agent_watch_path(workspace)
    data = load_watched(path)
    if data.get("jobs", {}).pop(str(job_id), None) is None:
        return False
    save_watched(data, path)
    return True


def _emit_watch_attention(kind: str, title: str, detail: str,
                          workspace: str | Path) -> None:
    """Surface a watch-list problem where a user will see it. Never raises."""
    try:
        from delfin.agent.attention import emit_attention
        emit_attention(kind, title=title, detail=detail,
                       workspace=str(workspace))
    except Exception:
        pass


# ---------------------------------------------------------------------------
# CI of a pushed commit (GitHub Actions)
# ---------------------------------------------------------------------------
#
# After report 20260915-085107 pushed to main, CI went red and nobody
# looked: the agent had no way to read it -- `gh` is not installed on the
# cluster nodes -- and when the user pasted the log it guessed at a licence
# header. The runs of a pushed commit are now a watched job like a cluster
# job, answered by the public API (or GITHUB_TOKEN / GH_TOKEN when set).

_CI_ID_RE = re.compile(r"^ci:([\w.-]+/[\w.-]+)@([0-9a-f]{7,40})$")
# Unauthenticated, the API allows sixty calls an hour per ADDRESS, and a
# login node is one address for every user on it; every turn and the daemon
# come through check_agent_jobs. On 2026-09-15 two watches polling once a
# minute emptied that budget and every answer was a 403 for the rest of the
# hour. Twenty calls an hour per watch, and a rate-limited answer waits for
# the reset GitHub names instead of asking again.
_CI_MIN_INTERVAL_S = 180.0
# A push whose commit has no run after this long will not get one.
_CI_NO_RUN_AFTER_S = 30 * 60.0
_CI_OK_CONCLUSIONS = frozenset({"success", "skipped", "neutral"})


# A runs listing carries every run's head commit and repository objects,
# so it grows with long merge messages: 626,525 bytes for per_page=50 on
# 2026-12-25, against the guarded stack's 1 MB page cap.
_CI_REPLY_MAX_BYTES = 8 * 1024 * 1024


def _default_fetch(url: str) -> Optional[dict]:
    """GET a GitHub API URL as JSON; None when it cannot be had.

    The GET itself is the public-API owner's (``source_apis.fetch_bytes``:
    the guarded stack, its deny-list and redirect re-checks, its size cap)
    — this function only adds GitHub's own semantics: the Accept header,
    the optional bearer token, and a refusal body carried through so the
    reason ("API rate limit exceeded") reaches the user, with
    ``_retry_at`` (epoch seconds) when GitHub says when the budget
    returns. The wait is the owner's default timeout — this call used to
    hand ``urlopen`` a bare 15. The size cap is ``_CI_REPLY_MAX_BYTES``; a
    larger reply says so ("reply too large") instead of "no answer".
    """
    import urllib.error

    from delfin.agent import source_apis

    headers = {"Accept": "application/vnd.github+json",
               "User-Agent": "delfin-agent"}
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"
    try:
        body = source_apis.fetch_bytes(url, headers=headers,
                                       max_bytes=_CI_REPLY_MAX_BYTES)
    except source_apis.ReplyTooLarge:
        return {"message": "reply too large (over %d MB)"
                % (_CI_REPLY_MAX_BYTES // (1024 * 1024))}
    except urllib.error.HTTPError as exc:
        try:
            payload = json.loads(exc.read().decode("utf-8", "replace"))
        except Exception:
            payload = {}
        if not isinstance(payload, dict):
            payload = {}
        payload.setdefault("message", f"HTTP {exc.code}")
        reset = (exc.headers or {}).get("X-RateLimit-Reset")
        if (exc.code in (403, 429) and reset
                and (exc.headers or {}).get("X-RateLimit-Remaining") == "0"):
            try:
                payload["_retry_at"] = float(reset)
            except ValueError:
                pass
        return payload
    except Exception:
        return None
    try:
        return json.loads(body.decode("utf-8", "replace"))
    except Exception:
        return None


def query_ci_runs(
    repo: str,
    sha: str,
    branch: str = "",
    fetch: Callable[[str], Optional[dict]] = _default_fetch,
) -> dict:
    """State of the GitHub Actions runs of one commit. LLM-free.

    ``state`` is PENDING (no run yet, or one still going), SUCCESS, FAILURE
    or :data:`STATE_UNAVAILABLE`. ``failed`` names what went red as
    ``<workflow> › <job> › <first failed step>``, and ``url`` links the
    first failed run (the first run when all passed)."""
    import urllib.parse

    base = f"https://api.github.com/repos/{repo}/actions/runs"
    # exclude_pull_requests drops each run's pull_requests array, which
    # this check never reads, from the reply.
    tail = "per_page=50&exclude_pull_requests=true"
    if len(sha) == 40:
        url = f"{base}?head_sha={sha}&{tail}"
    elif branch:
        url = f"{base}?branch={urllib.parse.quote(branch)}&{tail}"
    else:
        url = f"{base}?{tail}"
    data = fetch(url)
    if not isinstance(data, dict) or "workflow_runs" not in data:
        detail = data.get("message", "") if isinstance(data, dict) else ""
        retry_at = data.get("_retry_at") if isinstance(data, dict) else None
        return {"state": STATE_UNAVAILABLE, "runs": [], "failed": [],
                "url": "", "detail": str(detail or "no answer")[:120],
                "retry_at": retry_at}
    runs = [r for r in data["workflow_runs"]
            if str(r.get("head_sha", "")).startswith(sha)]
    summary = [{"name": r.get("name", ""), "status": r.get("status", ""),
                "conclusion": r.get("conclusion"),
                "url": r.get("html_url", "")} for r in runs]
    if not runs or any(r.get("status") != "completed" for r in runs):
        return {"state": "PENDING", "runs": summary, "failed": [], "url": ""}
    bad = [r for r in runs if r.get("conclusion") not in _CI_OK_CONCLUSIONS]
    if not bad:
        return {"state": "SUCCESS", "runs": summary, "failed": [],
                "url": summary[0]["url"]}
    failed: list[str] = []
    for run in bad:
        jobs = fetch(str(run["jobs_url"])) if run.get("jobs_url") else None
        names = []
        for job in (jobs or {}).get("jobs", []) if isinstance(jobs, dict) else []:
            if job.get("conclusion") in _CI_OK_CONCLUSIONS:
                continue
            steps = [s.get("name", "") for s in job.get("steps") or []
                     if s.get("conclusion")
                     and s.get("conclusion") not in _CI_OK_CONCLUSIONS]
            names.append(f"{run.get('name', '')} › {job.get('name', '')}"
                         + (f" › {steps[0]}" if steps else ""))
        failed.extend(names or [f"{run.get('name', '')}: {run.get('conclusion')}"])
    return {"state": "FAILURE", "runs": summary, "failed": failed[:6],
            "url": str(bad[0].get("html_url", ""))}


def register_ci_watch(
    workspace: str | Path,
    repo: str,
    sha: str,
    branch: str = "",
    description: str = "",
    session_id: str = "",
) -> str:
    """Watch the CI runs of a pushed commit. Returns the watch id,
    ``ci:<owner>/<repo>@<sha>``.

    ``session_id`` names the session that pushed. Watches belong to the
    session that armed them, and check_agent_jobs(session_id=...) reads
    only that session's: a CI watch registered without one was never
    reported to the session that had pushed, only to the headless daemon.
    """
    jid = f"ci:{repo}@{sha}"
    if not _CI_ID_RE.match(jid):
        raise ValueError(f"not a GitHub repository and commit: {repo}@{sha}")
    extra = {"branch": branch}
    if session_id:
        extra["session_id"] = str(session_id)
    register_agent_job(
        workspace, jid,
        description or (f"CI for {sha[:8]}" + (f" on {branch}" if branch else "")),
        extra=extra)
    return jid


def check_agent_jobs(
    workspace: str | Path,
    run_fn: Callable[[list[str]], Optional[str]] = _default_run,
    *,
    consume: bool = True,
    fetch_fn: Optional[Callable[[str], Optional[dict]]] = None,
    marker: str = "daemon_notified",
    session_id: Optional[str] = None,
) -> list[dict]:
    """Report agent-registered jobs that reached a terminal state — once.

    ``session_id`` limits the report to that session's watches: several
    sessions can work in one workspace, and a job belongs to the
    conversation that is waiting for it. None (the daemon) reads them all.

    LLM-free like :func:`check_once`. Terminal entries are removed from the
    persistent watch file (atomic write), so each completion/failure is
    reported exactly once, even across restarts. Entries older than ~7 days
    are pruned — and a pruned entry that never reached a terminal state
    emits an attention event, because "we gave up watching your job" is
    exactly the thing the silent version of this loop never said.

    ``consume=False`` reports without removing anything and marks the entry
    ``daemon_notified`` instead: that is how the headless daemon can watch
    the same list without eating the completion the next agent turn is
    waiting for. ``marker`` names that flag, so each reader that only
    peeks -- the daemon, and the dashboard that wakes an idle agent -- is
    told about a completion once without hiding it from the other.

    Each result: ``job_id``, ``kind`` ("slurm"/"bash"), ``description``,
    ``state``, ``ok``, ``exit_code`` (bash only; None when the code was
    unrecoverable after a restart), ``signatures`` (failed SLURM jobs
    only, via :func:`scan_error_signatures`), and ``degraded`` when the
    scheduler could not be asked about this job."""
    path = _agent_watch_path(workspace)
    data = load_watched(path)
    jobs = data.get("jobs", {})
    if not jobs:
        return []

    def _kind(jid: str, entry: dict) -> str:
        return entry.get("kind") or ("slurm" if jid.isdigit() else "bash")

    def _takes(entry: dict) -> bool:
        # A consuming read retires the entry unless it is unscoped and the
        # entry has an owner: the owning session is still owed it.
        return consume and (session_id is not None
                            or not entry.get("session_id"))

    def _already_told(jid: str, entry: dict) -> bool:
        """True when this reader must not report a terminal entry again.

        The owner's consuming read skips what the idle wake already told
        it (``wake_notified``) and retires the entry in the same step;
        leaving it would keep a finished job in the file, polled on every
        tick, until the seven-day prune. Every read that does not retire
        the entry -- a peek, or an unscoped consuming read of an owned
        entry -- reports it once under ``marker``; without that, the
        unscoped read reported the same finished job on every turn."""
        nonlocal changed
        if consume and session_id is not None and entry.get("wake_notified"):
            jobs.pop(jid, None)
            changed = True
            return True
        return not _takes(entry) and bool(entry.get(marker))

    slurm_ids = [j for j, e in jobs.items() if _kind(j, e or {}) == "slurm"]
    states = (query_job_states_detailed(slurm_ids, run_fn)
              if slurm_ids else {})
    done: list[dict] = []
    changed = False
    now = time.time()
    for jid, entry in list(jobs.items()):
        entry = entry or {}
        if session_id is not None and entry.get("session_id") != session_id:
            # Another session's watch -- or one from before watches had an
            # owner, which is no session's: a new conversation must not be
            # woken by work an old one left behind. The daemon reads those.
            continue
        if (float(entry.get("added_at") or now) < now - _AGENT_WATCH_MAX_AGE_S
                and not _cluster_job_followed(jid, entry, now)):
            # Only an entry that never got an answer is worth an alarm. One
            # the daemon already reported on is being pruned as bookkeeping.
            resolved = (entry.get("daemon_notified")
                        or entry.get("wake_notified")
                        or entry.get("last_state") in _OK_TERMINAL_STATES
                        or entry.get("last_state") in _FAILURE_STATES)
            if not resolved:
                _emit_watch_attention(
                    "run_failed",
                    f"Stopped watching job {jid} without an outcome",
                    f"{entry.get('description') or 'watched job'} was "
                    f"registered "
                    f"{int((now - float(entry.get('added_at') or now)) / 86400)}"
                    f" day(s) ago and never reached a terminal state "
                    f"(last seen: {entry.get('last_state') or 'never'}). "
                    f"The watch entry has been dropped; check the job "
                    f"yourself if it still matters.",
                    entry.get("folder") or workspace)
            jobs.pop(jid)
            changed = True
            continue
        if _kind(jid, entry) == "slurm":
            state = states.get(jid, "")
            if state == STATE_THROTTLED:
                continue  # not asked this time; the next poll asks
            if state == STATE_UNAVAILABLE:
                # Degradation, not silence: the entry stays, and it says
                # WHY nothing is being reported about it.
                if not entry.get("unavailable_since"):
                    entry["unavailable_since"] = now
                    changed = True
                done.append({
                    "job_id": jid,
                    "kind": "slurm",
                    "description": entry.get("description", ""),
                    "state": STATE_UNAVAILABLE,
                    "ok": False,
                    "exit_code": None,
                    "signatures": [],
                    "degraded": (
                        "the scheduler could not be asked about this job — "
                        "its state is unknown, not unchanged"),
                })
                continue
            if entry.pop("unavailable_since", None) is not None:
                changed = True
            if state and state != entry.get("last_state"):
                entry["last_state"] = state
                changed = True
            if state in _OK_TERMINAL_STATES or state in _FAILURE_STATES:
                if _already_told(jid, entry):
                    continue
                done.append({
                    "job_id": jid,
                    "kind": "slurm",
                    "description": entry.get("description", ""),
                    "state": state,
                    "ok": state in _OK_TERMINAL_STATES,
                    "exit_code": None,
                    "signatures": (scan_error_signatures(entry.get("folder", ""))
                                   if state in _FAILURE_STATES else []),
                })
                if _takes(entry):
                    jobs.pop(jid)
                else:
                    entry[marker] = True
                changed = True
        elif _kind(jid, entry) == "cluster":
            # A job on one of DELFIN's clusters: the agent service's watcher
            # (delfin.remote.watch) asks the cluster and brings the results
            # back; this reads what it found and asks nobody.
            try:
                from delfin.remote import watch as _remote_watch
                seen = _remote_watch.outcome(entry.get("cluster"), entry.get("remote_id"))
            except Exception:
                seen = None
            if seen is None:
                continue        # queued, running, or its results on the way
            if seen.get("state") and seen["state"] != entry.get("last_state"):
                entry["last_state"] = seen["state"]
                changed = True
            if _already_told(jid, entry):
                continue
            done.append({
                "job_id": jid, "kind": "cluster",
                "description": entry.get("description", ""),
                "state": seen.get("state") or "?", "ok": bool(seen.get("ok")),
                "exit_code": seen.get("exit_code"),
                "signatures": list(seen.get("signatures") or []),
                "results": _remote_watch.summary(seen),
            })
            if _takes(entry):
                jobs.pop(jid)
            else:
                entry[marker] = True
            changed = True
        elif _kind(jid, entry) == "ci":
            if (now - float(entry.get("last_checked") or 0) < _CI_MIN_INTERVAL_S
                    or now < float(entry.get("retry_at") or 0)):
                continue
            entry["last_checked"] = now
            changed = True
            match = _CI_ID_RE.match(jid)
            if not match:
                jobs.pop(jid)
                continue
            ci = query_ci_runs(match.group(1), match.group(2),
                               str(entry.get("branch") or ""),
                               fetch_fn or _default_fetch)
            state = ci["state"]
            if ci.get("retry_at"):
                entry["retry_at"] = ci["retry_at"]
            else:
                entry.pop("retry_at", None)
            if state == STATE_UNAVAILABLE:
                # Said once, and the watch goes on: an answer that did not
                # come is not a green run.
                if not entry.get("unavailable_since"):
                    entry["unavailable_since"] = now
                    done.append({
                        "job_id": jid, "kind": "ci",
                        "description": entry.get("description", ""),
                        "state": STATE_UNAVAILABLE, "ok": False,
                        "exit_code": None, "signatures": [],
                        "degraded": (
                            "GitHub could not be asked about this commit's "
                            f"CI ({ci.get('detail', '')}) — its state is "
                            "unknown, not green"),
                    })
                continue
            entry.pop("unavailable_since", None)
            if state == "PENDING":
                entry["last_state"] = "PENDING"
                waited = now - float(entry.get("added_at") or now)
                if ci["runs"] or waited < _CI_NO_RUN_AFTER_S:
                    continue
                state = "NO CI RUN"
            if _already_told(jid, entry):
                continue
            done.append({
                "job_id": jid, "kind": "ci",
                "description": entry.get("description", ""),
                "state": state, "ok": state == "SUCCESS",
                "exit_code": None, "signatures": ci.get("failed", []),
                "url": ci.get("url", ""),
            })
            if _takes(entry):
                jobs.pop(jid)
            else:
                entry[marker] = True
        else:
            # Background-bash job: the bash_jobs registry is the source of
            # truth — in-memory in the same process, re-attached from
            # <workspace>/.delfin/bash_jobs.json after a restart.
            try:
                from delfin.agent import bash_jobs as _bj
                job = _bj.get_registry().get(jid, workspace)
            except Exception:
                job = None
            if job is None or job.poll() is None:
                continue        # unknown yet (age prune applies) or running
            if _already_told(jid, entry):
                continue
            status = job.status_dict()
            rc = status.get("exit_code")
            # The state is the only field a renderer shows besides the
            # description, and it used to drop the code this dict carries:
            # a real run handed the agent "- bash 89dc4f48 [FINISHED]" for a
            # job that exited 3, beside a line that said "exit code 3". A
            # reader taking the glance line read a failure as a clean
            # finish. A non-zero code is therefore named here, in the same
            # reading order the shell row uses; a clean exit stays quiet.
            state = ("FINISHED (children still running)"
                     if status.get("children_running") else "FINISHED")
            if rc not in (0, None):
                state = f"FINISHED, exit {rc}"
                if status.get("children_running"):
                    state += " (children still running)"
            done.append({
                "job_id": jid,
                "kind": "bash",
                "description": entry.get("description", ""),
                "state": state,
                "ok": rc == 0 and not status.get("children_running"),
                "exit_code": rc,
                "signatures": [],
            })
            if _takes(entry):
                jobs.pop(jid)
            else:
                entry[marker] = True
            changed = True
    if changed:
        save_watched(data, path)
    return done


def _cluster_job_followed(jid: str, entry: dict, now: float) -> bool:
    """A cluster job outlives the seven-day prune until the watcher's own
    giving up (GIVE_UP_DAYS): it may wait in a queue, or run, for longer, and
    the outcome the watcher gives every job -- also "given up" -- is reported
    by the cluster branch. Never raises."""
    if entry.get("kind") != "cluster":
        return False
    try:
        from delfin.remote import watch as _remote_watch
        return float(entry.get("added_at") or now) > now - (
            _remote_watch.GIVE_UP_DAYS + 1) * 86400
    except Exception:
        return False


def check_all_agent_jobs(
    run_fn: Callable[[list[str]], Optional[str]] = _default_run,
    *,
    consume: bool = False,
) -> list[dict]:
    """Sweep EVERY workspace that has an agent watch file.

    The daemon's counterpart to :func:`check_agent_jobs`: the agent's own
    submissions live in per-workspace files that only an open session
    reads, so between sessions nobody was looking at them at all. Defaults
    to ``consume=False`` so the daemon reports without eating the event the
    next turn is owed. Each result carries its ``workspace``."""
    out: list[dict] = []
    for ws in agent_watch_workspaces():
        try:
            for item in check_agent_jobs(ws, run_fn, consume=consume) or []:
                item = dict(item)
                item["workspace"] = ws
                out.append(item)
        except Exception:
            continue
    return out


# ---------------------------------------------------------------------------
# Findings log (dashboard polls this for banners)
# ---------------------------------------------------------------------------

def record_finding(finding: Finding, path: Path | None = None) -> None:
    p = path or _FINDINGS_PATH
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("a", encoding="utf-8") as f:
        f.write(json.dumps(asdict(finding), ensure_ascii=False) + "\n")


def load_findings(since: float = 0.0, path: Path | None = None) -> list[dict]:
    p = path or _FINDINGS_PATH
    if not p.exists():
        return []
    out: list[dict] = []
    for line in p.read_text(encoding="utf-8").splitlines():
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            continue
        if rec.get("ts", 0) > since:
            out.append(rec)
    return out


# ---------------------------------------------------------------------------
# Diagnosis (the ONLY token-spending step; read-only; injectable)
# ---------------------------------------------------------------------------

_DIAGNOSIS_PROMPT = (
    "SLURM job {job_id} in `{folder}` has FAILED "
    "(state: {state}{sig_part}).\n"
    "Diagnose READ-ONLY: read the last lines of the .err/.out/log files "
    "in the folder, classify the root cause precisely (quote file + line) "
    "and propose a concrete fix.\n"
    "IMPORTANT: NO changes, NO submits, no writes of any kind — diagnosis "
    "+ fix proposal only. Respond concisely in English."
)


_PROVIDER_KEY_NAMES = _provider_table.key_names()


def _resolve_provider_and_key(model: str, explicit_provider: str = "") -> tuple[str, str]:
    """Resolve provider + API key the SAME way the dashboard agent does.

    Same credential store (env var first, then ~/.delfin/credentials.json
    via ``delfin.agent.credentials``) and the same provider→key-name
    mapping as ``tab_agent._ensure_engine`` — nothing new to configure
    for the monitor.  Provider is inferred from the model name when not
    set explicitly (``pricing.infer_provider``; default kit = the lab
    default).  A provider with no key of its own gets an empty key.
    """
    provider = (explicit_provider or "").strip()
    if not provider:
        from delfin.agent.pricing import infer_provider
        provider = infer_provider(model) or "kit"
    # A provider without a key of its own (ollama, local servers) gets no
    # key: another provider's credential must never reach its endpoint.
    key_name = _PROVIDER_KEY_NAMES.get(provider.lower(), "")
    if not key_name:
        return provider, ""
    from delfin.agent.credential_read import read_credential
    api_key = read_credential(key_name, env_fallback=True)
    return provider, api_key


def _model_and_provider(own: dict, agent_cfg: dict) -> tuple[str, str]:
    """Model and provider of a headless helper: its own, else the agent's.

    The agent's provider only goes with the agent's model: a model of the
    helper's own names its provider through its own setting or its id.
    """
    if own.get("model"):
        return str(own["model"]), str(own.get("provider", "") or "")
    return (str(agent_cfg.get("model", "") or ""),
            str(own.get("provider", "") or agent_cfg.get("provider", "") or ""))


def _settings_or_empty(settings: dict | None) -> dict:
    """The user settings, or ``{}`` when they are missing or unreadable.

    A background helper must never die on a broken settings file — but it
    must also never invent one: unreadable means empty, which means the
    safe defaults (read-only engines, default permission modes)."""
    if settings is None:
        try:
            from delfin.user_settings import load_settings
            settings = load_settings()
        except Exception:
            settings = {}
    return settings or {}


def headless_engine(root, *, settings: dict | None, section_cfg: dict,
                    permission_mode: str, resolve_root: bool = False):
    """THE headless-engine construction: every background engine goes here.

    Input: ``root`` the workspace the engine is rooted at; ``settings``
    the user settings, or ``None`` to load them (an unreadable settings
    file is ``{}``, never a crash); ``section_cfg`` the dict the
    model/provider/backend come from — the helper's own section through
    :func:`_model_and_provider`, or the agent section verbatim for a
    helper without one; ``permission_mode`` the mode the engine starts
    in — a DELIBERATE choice per call site, and the reason this function
    exists in one place: the watcher and the monitor pass ``"plan"`` (a
    headless analysis must never mutate), the scheduler passes its own
    :func:`~delfin.agent.scheduler_daemon.scheduled_permission_mode`;
    ``resolve_root`` expanduser + resolve the root first (the scheduler's
    workspace comes from a persisted entry; the other callers hand in an
    already-resolved path and must keep it verbatim).

    Output: a constructed ``AgentEngine`` in mode ``solo``. The credential
    follows the provider named for the model — a provider without a key
    of its own receives none (``_resolve_provider_and_key``). Nothing else
    happens after construction: a caller with a start-time side effect
    (the scheduler's isolation posture) applies it at its own call site.
    """
    from delfin.agent.engine import AgentEngine
    settings = _settings_or_empty(settings)
    agent_cfg = settings.get("agent")
    if not agent_cfg:
        agent_cfg = {}
    model, provider_hint = _model_and_provider(section_cfg, agent_cfg)
    provider, api_key = _resolve_provider_and_key(model, provider_hint)
    # ``Path(folder or ".")`` is the base idiom this keeper merged from the
    # three factories: None-safe, so the fallback below is reachable. Path()
    # raising on None before the guard would make the guard dead code.
    repo_dir = Path(root) if root else Path(".")
    if resolve_root:
        repo_dir = repo_dir.expanduser().resolve()
    backend = section_cfg.get("backend", "")
    if not backend:
        backend = agent_cfg.get("backend", "api")
    if not backend:
        backend = "api"
    return AgentEngine(
        repo_dir=repo_dir,
        backend=str(backend),
        provider=provider,
        api_key=api_key,
        model=model,
        mode="solo",
        permission_mode=permission_mode,
    )


def _default_engine_factory(folder: str, settings: dict | None = None):
    """Headless read-only engine rooted at the calc folder.

    Provider/model/backend come from ``agent.job_monitor.*`` when set
    (Settings tab: pick a dedicated — e.g. cheap — model for monitoring),
    else from the general agent defaults.
    """
    return headless_engine(folder, settings=settings,
                           section_cfg=monitor_settings(settings),
                           permission_mode="plan")


def diagnose_finding(
    finding: Finding,
    *,
    settings: dict | None = None,
    engine_factory: Callable[..., Any] | None = None,
) -> Finding:
    """Run ONE read-only diagnosis turn and save it as a loadable session.

    Returns the finding updated with ``summary`` + ``diagnosis_session``.
    Honors ``auto_diagnose=False`` (skips — zero tokens). Never raises.
    """
    cfg = monitor_settings(settings)

    # Routing + bounded-fix assessment (LLM-free, never raises). Done even
    # when auto_diagnose is off so the 🚨 session still carries the precise
    # class + any prepared resource fix at zero token cost.
    try:
        from delfin.agent.job_fix import assess as _assess
        _a = _assess(finding.job_id, finding.folder, finding.signatures)
        finding.fix = _a.to_payload()
    except Exception:
        finding.fix = {}

    if not cfg["auto_diagnose"]:
        finding.summary = (
            (finding.fix.get("summary") or "")
            + " (auto_diagnose off — no LLM diagnosis, 0 tokens)"
        ).strip()
        return finding

    sig_part = ("; signatures: " + ", ".join(finding.signatures)
                if finding.signatures else "")
    fix_part = ""
    if finding.fix:
        fix_part = (
            f"\n\nRouting (computed locally, trust it): "
            f"{finding.fix.get('fix_class')} — {finding.fix.get('recommendation')}"
        )
        if finding.fix.get("fix"):
            fix_part += (f"\nA bounded fix is already prepared:\n"
                         f"{finding.fix['fix'].get('diff')}")
    prompt = _DIAGNOSIS_PROMPT.format(
        job_id=finding.job_id, folder=finding.folder,
        state=finding.state, sig_part=sig_part,
    ) + fix_part
    try:
        factory = engine_factory or _default_engine_factory
        engine = factory(finding.folder, settings)
        chunks: list[str] = []
        engine.stream_response(
            user_message=prompt,
            on_token=lambda t: chunks.append(t),
        )
        text = "".join(chunks).strip() or "(no output)"
    except Exception as exc:
        text = (f"(diagnosis failed: {exc} — check API key / "
                f"agent.job_monitor model settings)")

    finding.summary = text[:400]
    # Save as a loadable session so the user can continue the conversation.
    try:
        from delfin.agent.harness_rows import HARNESS_KEY
        from delfin.agent.session_store import save_session
        sid = f"monitor-{finding.job_id}-{int(finding.ts)}"
        save_session(
            sid,
            mode="solo",
            chat_messages=[
                {"role": "user", "content": prompt},
                {"role": "assistant", "content": text,
                 "role_label": "Job-Monitor"},
            ],
            # What a resumed engine reads: without it the session came
            # back with nothing of the diagnosis -- the model had no
            # context, a window showed no conversation. The prompt is the
            # monitor's, not the user's words.
            engine_messages=[
                {"role": "user", "content": prompt, HARNESS_KEY: True},
                {"role": "assistant", "content": text},
            ],
            workspace=str(finding.folder or ""),
            title=f"🚨 Job {finding.job_id} failed — "
                  f"{(finding.signatures or [finding.state])[0]}",
        )
        finding.diagnosis_session = sid
    except Exception:
        pass
    return finding


def announce(finding: Finding, settings: dict | None = None) -> None:
    """Desktop notification + optional webhook + a durable inbox event.

    A failed cluster job is the core unattended case, and it used to
    leave no trace anywhere the user looks later: the findings file needs
    a typed command (whose read then marks the findings seen), the
    desktop popup is gone at the next login, and the attention inbox —
    the one surface built for "tell me what happened while I was away",
    and the one the doctor reports on — never heard about it at all.

    Both transports are driven here, as before, and their real result is
    recorded on the event, so the inbox does not notify a second time and
    does not claim a delivery that never happened. Best-effort
    throughout: never raises.
    """
    cfg = monitor_settings(settings)
    title = f"🚨 DELFIN: job {finding.job_id} failed"
    body = (f"{finding.state}"
            + (f" · {', '.join(finding.signatures)}" if finding.signatures else "")
            + (f" · Session: {finding.diagnosis_session}"
               if finding.diagnosis_session else ""))
    delivered: dict[str, bool] = {}
    try:
        from delfin.agent.notify import send_notification
        delivered["desktop"] = bool(
            send_notification(title, body, urgency="critical"))
    except Exception:
        delivered["desktop"] = False
    if cfg["webhook_url"]:
        try:
            from delfin.agent.notify import send_remote_trigger
            result = send_remote_trigger(
                {"event": "job_failed", "job_id": finding.job_id,
                 "state": finding.state, "folder": finding.folder,
                 "signatures": finding.signatures,
                 "summary": finding.summary,
                 "session": finding.diagnosis_session},
                override_url=cfg["webhook_url"],
            )
            delivered["webhook"] = bool(getattr(result, "sent", False))
        except Exception:
            delivered["webhook"] = False
    try:
        from delfin.agent.attention import emit_attention
        emit_attention(
            "run_failed",
            title=f"Job {finding.job_id} failed ({finding.state})",
            detail=(body + (f"\n{finding.summary}" if finding.summary else ""))[:400],
            workspace=finding.folder,
            delivered_by_caller=delivered,
        )
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Daemon: PID guard + loop + entrypoint
# ---------------------------------------------------------------------------

def acquire_pid_lock(path: Path | None = None) -> bool:
    """Single-instance guard. True = we own the lock now
    (:func:`delfin.agent.pid_lock.acquire_pid_lock`)."""
    return _pid_lock.acquire_pid_lock(path or _PID_PATH)


def release_pid_lock(path: Path | None = None) -> None:
    _pid_lock.release_pid_lock(path or _PID_PATH)


def monitor_status(path: Path | None = None) -> dict:
    """For the dashboard: is a daemon running, how many jobs watched."""
    running, pid = _pid_lock.pid_lock_running(path or _PID_PATH)
    return {
        "running": running,
        "pid": pid,
        "watched": len(load_watched().get("jobs", {})),
    }


def check_agent_workspaces_once(settings: dict | None = None) -> list[dict]:
    """The daemon's pass over the AGENT's own watch lists. LLM-free.

    Reports what finished, failed, or could not be asked about, and
    notifies out of band — the whole point is the stretch of time when no
    session is open, so the in-turn completion block cannot be the only
    delivery. Does not consume: the entry stays for the next turn, which
    is the caller that was actually promised it.
    """
    reported: list[dict] = []
    for item in check_all_agent_jobs(consume=False) or []:
        reported.append(item)
        state = str(item.get("state") or "")
        if state == STATE_UNAVAILABLE:
            continue        # degradation is reported in-turn, not notified
        if item.get("kind") == "cluster":
            # delfin.remote.watch noticed it already, judged on the results
            # it brought back; a diagnosis here would read the workspace.
            continue
        jid = str(item.get("job_id") or "?")
        if item.get("ok"):
            _emit_watch_attention(
                "run_finished", f"Job {jid} finished",
                f"{item.get('description') or 'watched job'} — {state}",
                item.get("workspace") or "")
            continue
        finding = Finding(
            job_id=jid,
            folder=str(item.get("workspace") or ""),
            state=state or "FAILED",
            signatures=list(item.get("signatures") or []),
        )
        finding = diagnose_finding(finding, settings=settings)
        record_finding(finding)
        announce(finding, settings=settings)
    return reported


def run_loop(
    *,
    settings: dict | None = None,
    max_iterations: int = 0,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> int:
    """The daemon loop. ``max_iterations=0`` = run until killed.

    Polls BOTH watch lists: the shared ``~/.delfin/watched_jobs.json`` the
    dashboard writes, and the per-workspace lists the agent's own tool
    layer writes. Watching only the first meant a job the agent submitted
    itself was watched by nobody the moment the session ended."""
    n = 0
    while True:
        cfg = monitor_settings(settings)
        if not cfg["enabled"]:
            # User switched it off in settings — exit cleanly (token safety).
            return 0
        for finding in check_once():
            finding = diagnose_finding(finding, settings=settings)
            record_finding(finding)
            announce(finding, settings=settings)
        try:
            check_agent_workspaces_once(settings)
        except Exception:
            pass        # one bad workspace must not stop the daemon
        n += 1
        if max_iterations and n >= max_iterations:
            return 0
        sleep_fn(cfg["interval_s"])


def main() -> int:
    # Ends with the terminal or dashboard that started it (lifeline).
    from . import lifeline as _lifeline
    _lifeline.guard_daemon()
    cfg = monitor_settings()
    if not cfg["enabled"]:
        print("job_monitor is disabled (agent.job_monitor.enabled=false). "
              "Enable it in the Settings tab — note: the auto-diagnosis "
              "costs tokens (separately switchable via auto_diagnose).")
        return 2
    if not acquire_pid_lock():
        print("job_monitor is already running (PID lock).")
        return 3
    try:
        print(f"job_monitor started (interval {cfg['interval_s']}s, "
              f"auto_diagnose={cfg['auto_diagnose']}).")
        return run_loop()
    finally:
        release_pid_lock()


if __name__ == "__main__":
    import sys
    sys.exit(main())
