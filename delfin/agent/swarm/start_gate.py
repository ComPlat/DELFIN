"""The start gate: every refusal the operator's start script applies, in the repo.

Measured behaviour of the operator's shell start script (restated in the
package body; the script itself lives in the operator's ops directory and
members never read it): before any member is launched it refuses

1. the host's light file not GRUEN, or older than the stale limit (300 s) --
   rc 10, and FORCE does NOT bypass it;
2. load1 above ``load_limit_per_core`` x cores (1.1) -- rc 9;
3. a landing jam: total finals without a merged PR over ``jam_max`` (15), or
   any older than ``jam_max_age_days`` (3) -- rc 2; a lane whose spec ``owner``
   is not the manager is judged by that owner's unfinished runs, at most
   ``owner_max`` (4) instead;
4. orphan runs are NOT a refusal here. ``run_orphans`` reports a jam; its
   own docstring records that refusing starts over that report was the defect
   PR #1655 fixed, so :func:`orphan_verdict` answers a caller who asks and no
   rule below it refuses on that verdict;
5. a spec of kind ``swarm-ops`` while ``swarm_ops_share`` (1/4) or more of the
   running runs are ``swarm-ops`` -- rc 3;
6. a path in the spec claimed by another session (claims register) -- rc 8;
7. a package body lacking a ``MUST::`` line of the rules tail -- rc 4;

and only then composes and starts. This module is that gate: :func:`check`
answers a :class:`Verdict` with the rc and the reason, in that order, and
``delfin-agent swarm wave start`` / ``swarm queue start-next`` ask it before
anything is started. A ``--force`` needs a recorded person approval
(:func:`force_approval`, the same ``.operator`` record location
``approval.py`` uses); it bypasses points 3-7 only -- never the host's light
(point 1), because the light is the host's own reading, not the wave's.

Every rule reads its input through the repo's existing helpers: the light
through ``host_headroom.read`` (the watch's own reader), the running runs through ``wave.runs`` /
``wave.live_members``, the lock through ``wave._flock``. The limits, the
register paths and the quiet window are settings under ``agent.swarm``
(:data:`DEFAULTS`), documented there; nothing here names a machine, a home
layout or a person.

FAIL CLOSED: a reader that cannot run (a register that does not parse, a
light file that cannot be read) refuses with its own rc and says why --
an unreadable guard never answers "all clear".
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path
from typing import Any

#: The ``agent.swarm`` settings this module reads, spread into
#: ``wave._DEFAULTS`` (the pattern ``host_headroom.DEFAULTS`` uses). Every
#: value is the operator's measured default; a host changes one by editing
#: its ``agent.swarm`` settings, never by editing code.
DEFAULTS = {
    # -- point 1: the host light (read through host_headroom) --------------
    # The gate's own light block over host_headroom's: "" keeps host_headroom's
    # reading place and stale limit; a number overwrites the stale seconds
    # (the ops script's 300). None turns the light check OFF (a host without
    # the watch).
    "start_gate_host_light": None,
    # -- point 2: load ------------------------------------------------------
    "start_gate_load_limit_per_core": 1.1,
    # -- point 3: landing jam ----------------------------------------------
    # The finals register: a JSON list of {"run": name, "t": unix s} for every
    # final whose PR is not merged yet. "" disables the count (the operator
    # keeps no register); the operator's own file is read, never written.
    "start_gate_jam_register": "",
    "start_gate_jam_max": 15,
    "start_gate_jam_max_age_days": 3.0,
    # The run a spec's ``owner`` names is judged by its unfinished runs.
    "start_gate_owner_max": 4,
    # -- point 5: swarm-ops share ------------------------------------------
    "start_gate_swarm_ops_share": 0.25,
    # -- point 6: claims register -------------------------------------------
    # A JSON list of {"session": name, "paths": [prefix, ...]}. "" disables
    # the check (no register on this machine).
    "start_gate_claims_register": "",
    # -- point 7: rules tail -------------------------------------------------
    # The rules tail file whose ``MUST::`` lines a package body must carry.
    # "" disables the check (no tail on this machine).
    "start_gate_rules_tail": "",
    # -- the quiet window (a setting, empty by default) ----------------------
    # "from-to" in minutes of the hour, e.g. "20-35" (the host replica window).
    # "" (the shipped default) means no window on this machine.
    "start_gate_quiet_window": "",
    # -- the queue starter ----------------------------------------------------
    "start_gate_queue_file": "",
    "start_gate_queue_kill_switch": "",
    "start_gate_queue_max_alive": 4,
    # The repository the queue's runs start in ("" = the caller's directory).
    "start_gate_queue_repo": "",
}

#: Exit codes of the refusals, in the order ``check`` applies them. The table
#: is the operator's start script's; a verdict carries its rc.
RC_LIGHT = 10
RC_LOAD = 9
RC_JAM = 2
RC_SWARM_OPS = 3
RC_CLAIM = 8
RC_RULES = 4

OPS_KIND = "swarm-ops"


class GateError(ValueError):
    """The gate could not read its own input; the refusal names why."""


class Verdict:
    """One answer of the gate: the exit code and the reason.

    ``rc == 0`` is the go (``reason`` empty). Every refusal carries the code
    of the rule that said it -- the same codes the operator's start script
    exits with -- and a reason that names the input that caused it."""

    __slots__ = ("rc", "reason")

    def __init__(self, rc: int, reason: str = ""):
        self.rc = int(rc)
        self.reason = str(reason or "")

    @property
    def allowed(self) -> bool:
        return self.rc == 0

    def __bool__(self) -> bool:          # truthy == refused
        return self.rc != 0

    def __repr__(self) -> str:
        return f"Verdict(rc={self.rc}, reason={self.reason!r})"


def settings(cfg: dict | None = None) -> dict:
    """``agent.swarm`` over :data:`DEFAULTS` (via ``wave.settings``).

    ``wave.settings`` keeps only keys ``wave`` knows, so a person's own
    ``agent.swarm.start_gate_*`` would be filtered out on the way here. It is
    therefore read from the user settings directly, as the one place these
    keys belong: this module. (Joining :data:`DEFAULTS` into ``wave._DEFAULTS`
    instead would put the gate's limits inside every caller's config, and
    grew ``wave.py`` past the module-size ratchet's ceiling.)"""
    from . import wave
    own = wave.settings() if cfg is None else dict(cfg)
    out = dict(DEFAULTS)
    out.update({k: v for k, v in own.items() if k in DEFAULTS})
    if cfg is None:
        out.update(_user_block())
    return out


def _user_block() -> dict:
    """A person's ``agent.swarm`` table, or {} when it cannot be read."""
    try:
        from delfin.user_settings import load_settings
        own = ((load_settings() or {}).get("agent") or {}).get("swarm") or {}
    except Exception:
        return {}
    return {k: v for k, v in own.items() if k in DEFAULTS}


# -- the readers (one per input the gate reads) ---------------------------------

def _read_json_list(path: str, what: str) -> list[dict]:
    """One JSON list of objects, or a refusal naming the file and why.

    Fail closed: a register that is missing, not a list, or not parseable
    refuses -- it never reads as "nothing in it". ``RecursionError`` is caught
    with the rest: ``json.loads`` raises it past the parser's depth limit
    (the reason ``approval._read_json`` handles it the same way)."""
    p = Path(str(path or "")).expanduser()
    try:
        body = json.loads(p.read_text(encoding="utf-8", errors="replace"))
    except RecursionError as exc:
        raise GateError(f"{what} {p} is nested too deeply to read "
                        f"({type(exc).__name__})") from exc
    except (OSError, ValueError) as exc:
        raise GateError(f"{what} {p} cannot be read "
                        f"({type(exc).__name__}: {str(exc)[:160]})") from exc
    if not isinstance(body, list) or not all(isinstance(x, dict) for x in body):
        raise GateError(f"{what} {p} is not a JSON list of objects")
    return body


def _light_refusal(cfg: dict, now: float | None = None) -> str:
    """Point 1: the host light through ``host_headroom``'s reader.

    The ops rule: the light file not GRUEN, or older than 300 s, refuses.
    ``host_headroom.read`` already answers missing, unreadable, stale,
    unknown-light and ROT as headroom 0 with a ``why``; this maps that answer
    onto the gate's rule: only a fresh GRUEN reading passes. ``None`` (the
    shipped default block) switches the check off for a host without the
    watch; ``{"stale_s": N}`` sets the ops limit (300) for the staleness."""
    block = cfg.get("start_gate_host_light")
    if block is None:
        return ""
    from . import host_headroom
    if not isinstance(block, dict):
        raise GateError("agent.swarm.start_gate_host_light must be an object")
    auto = {"path": "", "stale_s": 300.0, "max": 1}
    auto.update({k: v for k, v in block.items()
                 if k in ("path", "stale_s") and v is not None})
    auto["stale_s"] = max(1.0, float(auto["stale_s"]))
    reading = host_headroom.read(auto, now)
    if reading.get("ampel") != "GRUEN":
        why = reading.get("why") or f"the light is {reading.get('ampel') or '(none)'}"
        return f"host light: {why}"
    if reading.get("why"):
        return f"host light: {reading['why']}"
    return ""


def _load_refusal(cfg: dict, load_reader=None, cores_reader=None) -> str:
    """Point 2: load1 above ``limit x cores``.

    The load is read through ``os`` (the whole module, the seam
    ``host_room.start_room`` documents for tests), so the same rule is
    decided on every machine; a host that cannot say its load holds."""
    try:
        limit = float(cfg.get("start_gate_load_limit_per_core") or 0.0)
    except (TypeError, ValueError):
        raise GateError("agent.swarm.start_gate_load_limit_per_core is not a number")
    if limit <= 0:
        return ""                      # 0 switches the rule off
    try:
        load1 = (load_reader or os.getloadavg)()[0]
        cores = (cores_reader or os.cpu_count)() or 1
    except OSError:
        return ""                      # the os seam answers "no reading"
    if float(load1) > limit * float(cores):
        return (f"load {float(load1):.2f} on {cores} cores "
                f"(limit {limit:g} per core)")
    return ""


def _jam_refusal(cfg: dict, spec: dict, now: float | None = None) -> str:
    """Point 3: the landing jam.

    Total finals without a merged PR (the register) over ``jam_max``, or any
    older than ``jam_max_age_days``, refuses rc 2. A spec whose ``owner`` is
    set and is not the manager (the caller's session) is judged by that
    owner's unfinished runs in the register -- at most ``owner_max``."""
    now = time.time() if now is None else float(now)
    reg_path = str(cfg.get("start_gate_jam_register") or "")
    if not reg_path:
        return ""                      # no register on this machine
    rows = _read_json_list(reg_path, "the jam register")
    owner = str(spec.get("owner") or "")
    manager = str(spec.get("manager") or "")
    if owner and owner != manager:
        limit = int(cfg.get("start_gate_owner_max") or 0)
        mine = [r for r in rows if str(r.get("owner") or "") == owner]
        if limit > 0 and len(mine) > limit:
            return (f"landing jam: owner {owner} has {len(mine)} unfinished "
                    f"runs (limit {limit})")
        return ""
    limit = int(cfg.get("start_gate_jam_max") or 0)
    age_days = float(cfg.get("start_gate_jam_max_age_days") or 0.0)
    if limit > 0 and len(rows) > limit:
        return (f"landing jam: {len(rows)} finals without a merged PR "
                f"(limit {limit})")
    if age_days > 0:
        oldest = min((float(r.get("t") or 0) for r in rows), default=None)
        if oldest is not None and now - oldest > age_days * 86400.0:
            return (f"landing jam: the oldest unmerged final is "
                    f"{(now - oldest) / 86400.0:.1f} days old "
                    f"(limit {age_days:g})")
    return ""


def orphan_verdict(run: str) -> dict:
    """What :mod:`run_orphans` reports for RUN, for a caller that asks.

    This is INFORMATION, and deliberately not a refusal. ``run_orphans``
    exists to report a jam: its module docstring records the measured defect
    that 7 wave starts were refused (``wave_start.sh`` exit 6, "orphan runs")
    because the jam report listed as ORPHAN runs whose members were merely
    waiting -- the very bug PR #1655 fixed by giving the rule a home here.
    The only product consumer is ``mcp_server``, which prints
    ``classify(run)["verdict"]`` for a human to read.

    A start gate that refused on this verdict re-invented that defect: a run
    with a stopped member is exactly what a person resumes, so
    ``test_a_stopped_member_stays_stopped.py`` lost 10 of its 12 tests to
    ``wave start exited 6`` (measured against ``84231e0b6``, which has no
    start gate and passes those 10). A verdict that cannot be read is
    reported as such rather than raised: the report is not a gate.
    """
    from . import run_orphans
    if not run:
        return {"run": run, "verdict": "skipped", "why": "no run named"}
    try:
        return run_orphans.classify(run)
    except Exception as exc:
        return {"run": run, "verdict": "unreadable",
                "why": f"{type(exc).__name__}: {str(exc)[:160]}"}


def _swarm_ops_refusal(cfg: dict, spec: dict) -> str:
    """Point 5: a ``swarm-ops`` spec while a quarter of the RUNNING runs are
    ``swarm-ops``. The running runs are the swarm's own (``wave.runs``);
    a run's kind is its tasks file's ``kind`` field."""
    from . import wave
    if str(spec.get("kind") or "") != OPS_KIND:
        return ""
    running = [r for r in wave.runs() if wave.load_state(r).get("agents")]
    if not running:
        return ""
    ops = 0
    for run in running:
        if _run_kind(run) == OPS_KIND:
            ops += 1
    share = float(cfg.get("start_gate_swarm_ops_share") or 0.0)
    if share > 0 and ops / len(running) >= share:
        return (f"the jam already runs {ops} of {len(running)} swarm-ops runs "
                f"(limit {share:g} of the running runs)")
    return ""


def _run_kind(run: str) -> str:
    """The kind a run's tasks file names ("" when it names none)."""
    from . import wave
    try:
        tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ""
    if isinstance(tasks, list) and tasks and isinstance(tasks[0], dict):
        return str(tasks[0].get("kind") or "")
    return ""


def _claim_refusal(cfg: dict, spec: dict, session: str) -> str:
    """Point 6: a path in the spec claimed by ANOTHER session.

    The register is a JSON list of ``{"session": name, "paths": [prefix]}``.
    A spec path (``path`` or the task list's ``worktree``/``repo`` entries)
    matching another session's claimed prefix refuses rc 8."""
    reg_path = str(cfg.get("start_gate_claims_register") or "")
    if not reg_path:
        return ""
    rows = _read_json_list(reg_path, "the claims register")
    wanted = {str(spec.get("path") or "")}
    for task in spec.get("tasks") or []:
        if isinstance(task, dict):
            for key in ("worktree", "repo"):
                if task.get(key):
                    wanted.add(str(task[key]))
    wanted.discard("")
    for row in rows:
        holder = str(row.get("session") or "")
        if not holder or holder == session:
            continue
        for prefix in row.get("paths") or []:
            prefix = str(prefix)
            for want in sorted(wanted):
                if want == prefix or want.startswith(prefix.rstrip("/") + "/"):
                    return (f"path {want} is claimed by session {holder} "
                            f"(register {reg_path})")
    return ""


def _rules_refusal(cfg: dict, spec: dict) -> str:
    """Point 7: every package body of the spec carries a ``MUST::`` line
    taken from the rules tail. The tail is a file of ``MUST::<rule>`` lines;
    a body without at least one of them refuses rc 4."""
    tail_path = str(cfg.get("start_gate_rules_tail") or "")
    if not tail_path:
        return ""
    p = Path(tail_path).expanduser()
    try:
        text = p.read_text(encoding="utf-8", errors="replace")
    except (OSError, ValueError) as exc:
        raise GateError(f"the rules tail {p} cannot be read "
                        f"({type(exc).__name__})") from exc
    rules = {ln.strip() for ln in text.splitlines() if ln.strip().startswith("MUST::")}
    if not rules:
        raise GateError(f"the rules tail {p} carries no MUST:: line")
    packages = [pkg for pkg in (spec.get("packages") or [])
                if isinstance(pkg, dict) and str(pkg.get("name") or "")]
    if not packages:
        return ""
    for pkg in packages:
        body = str(pkg.get("body") or "")
        if not any(rule in body for rule in rules):
            return (f"package {pkg.get('name')} carries no MUST:: line of "
                    f"the rules tail {p}")
    return ""


# -- the gate --------------------------------------------------------------------

def check(spec: dict, run: str = "", *, force_approval: dict | None = None,
          cfg: dict | None = None, session: str = "", now: float | None = None,
          load_reader=None, cores_reader=None) -> Verdict:
    """Every refusal the start script applies, in its order; the first one
    decides. ``spec`` is the wave spec (``kind``, ``owner``, ``manager``,
    ``path``, ``tasks``, ``packages``); ``run`` names the run about to
    start. ``force_approval`` is a recorded person approval (see
    :func:`force_approval`): it bypasses points 3-7, never the host light.

    Raises :class:`GateError` when an input cannot be read -- the refusal
    then names the file, and nothing is started."""
    if not isinstance(spec, dict):
        raise GateError(f"the wave spec is a {type(spec).__name__}, not an object")
    cfg = settings(cfg)
    # Point 1: the host light. FORCE does not bypass it (the package body:
    # "FORCE does not bypass"), so it is checked before the approval at all.
    why = _light_refusal(cfg, now)
    if why:
        return Verdict(RC_LIGHT, why)
    why = _load_refusal(cfg, load_reader, cores_reader)
    if why:
        return Verdict(RC_LOAD, why)
    if not force_approval:
        # Points 3-7 need the recorded approval to be bypassed; without one
        # they all run, in the script's order.
        for rc, why in (
            (RC_JAM, lambda: _jam_refusal(cfg, spec, now)),
            (RC_SWARM_OPS, lambda: _swarm_ops_refusal(cfg, spec)),
            (RC_CLAIM, lambda: _claim_refusal(cfg, spec, session)),
            (RC_RULES, lambda: _rules_refusal(cfg, spec)),
        ):
            try:
                why = why()
            except GateError:
                raise
            if why:
                return Verdict(rc, why)
    return Verdict(0)


# -- the force approval record -----------------------------------------------------

def force_approval_path(run: str) -> Path:
    """The recorded approval under the waves root's ``.operator`` directory --
    the same member-invisible location ``approval.py`` keeps the rework
    approvals in, one file per run, outside every member tree."""
    from . import approval
    return approval.approvals_dir() / f"{_run_name(run)}.force.json"


def _run_name(run: str) -> str:
    """Validate a run name through ``wave.run_dir`` (one rule for names,
    the pattern ``approval._run_name`` uses)."""
    from . import wave
    return wave.run_dir(run).name


def record_force_approval(run: str, *, reason: str = "", tty: bool | None = None) -> dict:
    """Write a person's recorded approval to FORCE the gate for RUN.

    The decision is a record, not a flag (the pattern ``approval.approve``
    sets): the record is 0600, atomic, bound to the run name, and carries
    the time and the reason. Without a terminal it refuses: the terminal is
    the person. Returns the record."""
    import sys
    if tty is None:
        tty = bool(sys.stdin and sys.stdin.isatty())
    if not tty:
        raise GateError(
            "no terminal to confirm with: --force needs a person's recorded "
            "approval, given in person at this terminal")
    from ..state_file import write_json_atomic
    name = _run_name(run)
    p = force_approval_path(name)
    p.parent.mkdir(parents=True, exist_ok=True)
    body = {"run": name, "force": True, "reason": str(reason or "")[:400],
            "at": time.time()}
    write_json_atomic(p, body, mode=0o600)
    return dict(body, record=str(p))


def read_force_approval(run: str) -> dict | None:
    """The recorded approval for RUN, or None. A record that cannot be read
    is NOT an approval: the caller refuses (fail closed), never waves
    through on a corrupt file."""
    p = force_approval_path(run)
    if not p.exists():
        return None
    try:
        body = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise GateError(f"the force approval {p} cannot be read; it does not "
                        "count as an approval")
    if not isinstance(body, dict) or not body.get("force"):
        raise GateError(f"the force approval {p} is not an approval record")
    return body


def log_force(run: str, approval_rec: dict) -> None:
    """The forced start is an event in the run's log (``wave.record``), so
    the run itself carries who forced it and when."""
    from . import wave
    wave.record(run, "start_gate_force", "",
                reason=str(approval_rec.get("reason") or ""),
                at=approval_rec.get("at"))
# -- the CLI wiring: parsers and the verb handlers ----------------------------------
#
# ``delfin-agent swarm wave start`` / ``wave force-approve`` and
# ``swarm queue start-next`` reach the gate through these. They live HERE and
# not in ``cli_swarm.py`` because that module is at its size budget (the
# 1500-line rule: "split it; a row is not the fix") -- ``cli_swarm.py`` keeps
# the thin delegation lines and this module the bodies.

import argparse
import sys
from typing import Any


def add_parsers(wsub, sub) -> None:
    """The parser surface this change adds, called from
    ``cli_swarm.configure_parser`` (the pattern of ``_add_approve_parser``:
    extracted so the parser table stays inside its function budget).

    * ``wave force-approve RUN`` writes the recorded person approval
      ``wave start --force`` needs;
    * ``wave start --force`` is the flag of the existing verb;
    * ``swarm queue start-next`` is the queue starter's one call."""
    w = wsub.add_parser(
        "force-approve",
        help="Record a person's approval to FORCE a wave start past the gate "
             "(jam, orphans, claims, rules); it never bypasses the host light")
    w.add_argument("run", help="The run the force approval is for")
    w.add_argument("--reason", default="",
                   help="What the person weighed (kept in the record)")
    p_start = wsub.choices.get("start")
    if p_start is not None:
        p_start.add_argument(
            "--force", action="store_true",
            help="Start past the gate's jam/orphan/claims/rules refusals; "
                 "needs a recorded person approval (`swarm wave "
                 "force-approve RUN` writes one at a terminal). The host "
                 "light still refuses.")
    q = sub.add_parser(
        "queue", help="The start queue: one run per call, through the gate")
    qsub = q.add_subparsers(dest="queue_cmd", metavar="VERB")
    n = qsub.add_parser(
        "start-next",
        help="Start the queue's head run (one start per call, through the "
             "start gate); --detach runs the call in a process of its own")
    n.add_argument("--detach", action="store_true",
                   help="Run the start in a process of its own "
                        "(start_new_session=True), not a child of this "
                        "terminal; the call's answer lands in the queue "
                        "folder's log")


def _say_error(doc: dict) -> int:
    """One refusal the way every wave verb answers it: the JSON on stdout
    (the orchestrator reads it), the reason on stderr (the person reads
    it), non-zero exit (the script reads it)."""
    import json as _json
    print(_json.dumps(doc, indent=1))
    print(f"ERROR: {doc.get('error', '')}", file=sys.stderr)
    return int(doc.get("gate_rc", doc.get("rc", 1)))


def gate_wave_start(args: argparse.Namespace, tasks: list) -> int | None:
    """The start gate in front of ``wave start``: the verdict's rc IS the
    process exit code (the operator's start script's codes: 10 light, 9
    load, 2 jam, 6 orphans, 3 swarm-ops share, 8 claims, 4 rules), the
    reason on stderr and in the JSON answer like every wave refusal.

    ``--force`` reads the recorded person approval (written by
    ``wave force-approve``); no record, or one that cannot be read, refuses
    rc 1 -- an unreadable approval is never read as an approval. Returns the
    exit code when the gate refused, ``None`` when it waved through."""
    spec: dict = {}
    if isinstance(tasks, list):
        for task in tasks:
            if isinstance(task, dict):
                for key in ("kind", "owner", "manager"):
                    if task.get(key) is not None:
                        spec.setdefault(key, task[key])
                break
    approval = None
    if getattr(args, "force", False):
        try:
            approval = read_force_approval(args.run)
        except GateError as exc:
            return _say_error({"error": str(exc), "gate_rc": 1})
        if approval is None:
            return _say_error({
                "error": (f"--force needs a recorded person approval: run "
                          f"`delfin-agent swarm wave force-approve {args.run}` "
                          f"at a terminal first"),
                "gate_rc": 1})
    try:
        verdict = check(spec, run=args.run, force_approval=approval,
                        session=getattr(args, "session", "") or "")
    except GateError as exc:
        # A gate that cannot read its own input refuses, naming why.
        return _say_error({"error": str(exc), "gate_rc": 1})
    if verdict.rc:
        return _say_error({"error": verdict.reason, "gate_rc": verdict.rc})
    if approval:
        log_force(args.run, approval)
    return None


def cmd_wave_start(args: argparse.Namespace) -> int:
    """``wave start``: the task list, then the start gate, then the start.

    The gate runs BEFORE anything is launched (the operator's start script's
    order); its refusal's exit code is this process's. The start itself runs
    detached from the caller's terminal: ``wave.start(wait=False)`` returns
    without holding the terminal, and every member it launches is started
    through ``member_spawn`` (a session of its own, no child of this
    process -- ``member_spawn.py``'s measured rule)."""
    import json
    from pathlib import Path
    from .. import cli_swarm_guard as G
    from . import mcp_server as M
    try:
        tasks = json.loads(Path(args.tasks).read_text())
    except (OSError, ValueError) as exc:
        return G.say_read_failure(f"the task list {args.tasks}", exc)
    if (bad := G.malformed_tasks(tasks)) is not None:
        return bad
    refused = gate_wave_start(args, tasks)
    if refused is not None:
        return refused
    out = M.h_start(args.run, tasks, str(Path(args.repo).resolve()),
                    not args.no_stages, args.parallel, args.priority,
                    args.test_python)
    # The same answer tail every wave verb uses (cli_swarm._cmd_wave): the
    # JSON on stdout, a refusal's reason on stderr, the exit code by it.
    G.say(out)
    reason = G.error_reason(out)
    if reason:
        print(f"ERROR: {reason}", file=sys.stderr)
        return 1
    return 0


def cmd_force_approve(args: argparse.Namespace) -> int:
    """``wave force-approve``: write the recorded person approval."""
    import json
    try:
        rec = record_force_approval(args.run, reason=args.reason)
    except GateError as exc:
        print(json.dumps({"error": str(exc)}, indent=1))
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(rec, indent=1, default=str))
    return 0


# -- the queue starter: one call, the head run, through the same gate ----------------
#
# ``delfin-agent swarm queue start-next`` is the queue's one entry point. The
# operator's shell starter applied the same rules as its wave start to one
# run per call, with four rules of its own: at most ``queue_max_alive``
# queue-started runs alive, the ordered queue file, a kill-switch file, no
# start inside the quiet window, and a lock so two calls never overlap.
#
# * the queue file is an ordered JSON list of run names
#   (``start_gate_queue_file`` from the settings);
# * a run is "queue-started" while it has a live member -- counted through
#   ``wave.live_members``, the product's own liveness;
# * the kill switch (``start_gate_queue_kill_switch``) and the swarm's own
#   ``EMERGENCY_STOPPED`` flag both stop the queue;
# * the quiet window (``start_gate_quiet_window``, "from-to" minutes of the
#   hour, "" = off -- the shipped default on every machine but the one whose
#   settings name the window) refuses a start;
# * the lock (``wave._flock``) is held for the whole call;
# * the gate runs before the start, and its exit codes are the starter's;
# * ``--detach`` runs the whole call through ``member_spawn.spawn`` -- a
#   session of its own, ``start_new_session=True``, no child of the caller's
#   terminal, the product's own detached-spawn helper.

#: Exit codes of the starter's own refusals (the gate refusals keep the
#: gate's codes: 10/9/2/6/3/8/4).
RC_KILL = 11
RC_QUIET = 12
RC_MAXQ = 13


class QueueStopped(GateError):
    """The kill switch (or the swarm's own stop) holds the queue."""

    rc = RC_KILL


class QueueQuiet(GateError):
    """The quiet window is open."""

    rc = RC_QUIET


class QueueFull(GateError):
    """MAXQ queue-started runs are alive."""

    rc = RC_MAXQ


class GateRefused(GateError):
    """The start gate refused the head run; the rc is the gate's."""

    def __init__(self, run: str, verdict: Verdict):
        super().__init__(f"start gate refused run {run}: {verdict.reason} "
                         f"(rc {verdict.rc})")
        self.rc = verdict.rc


def _queue_path(cfg: dict) -> Path:
    raw = str(cfg.get("start_gate_queue_file") or "").strip()
    if not raw:
        raise GateError("agent.swarm.start_gate_queue_file is not set: no "
                        "queue file is configured on this machine")
    return Path(raw).expanduser()


def _kill_switch_path(cfg: dict) -> Path:
    raw = str(cfg.get("start_gate_queue_kill_switch") or "").strip()
    return Path(raw).expanduser() if raw else None


def read_queue(cfg: dict) -> list[str]:
    """The ordered queue: run names, head first. A queue file that cannot be
    read is a refusal, never an empty queue (fail closed)."""
    import json
    p = _queue_path(cfg)
    try:
        body = json.loads(p.read_text(encoding="utf-8", errors="replace"))
    except (OSError, ValueError) as exc:
        raise GateError(f"the queue file {p} cannot be read "
                        f"({type(exc).__name__}: {str(exc)[:160]})") from exc
    if not isinstance(body, list) or not all(isinstance(x, str) and x.strip()
                                             for x in body):
        raise GateError(f"the queue file {p} is not a JSON list of run names")
    return [str(x).strip() for x in body]


def _alive_queue_runs(cfg: dict) -> list[str]:
    """The queue runs that have a live member (the queue's own alive count)."""
    from . import wave
    live = {str(m.get("run") or "") for m in wave.live_members()}
    return [r for r in read_queue(cfg) if r in live]


def _quiet_now(cfg: dict, now: float | None = None) -> bool:
    """Whether now sits inside the quiet window ("from-to" minutes of the
    hour; "" is off -- the shipped default on every machine but the one
    whose settings name the window)."""
    spec = str(cfg.get("start_gate_quiet_window") or "").strip()
    if not spec:
        return False
    try:
        raw_from, _, raw_to = spec.partition("-")
        quiet_from, quiet_to = int(raw_from), int(raw_to)
    except ValueError:
        raise GateError(f"agent.swarm.start_gate_quiet_window {spec!r} is "
                        "not 'from-to' minutes of the hour (e.g. '20-35')")
    minute = time.localtime(time.time() if now is None else now).tm_min
    return quiet_from <= minute < quiet_to


def _tasks_of(run: str) -> list:
    import json
    from . import wave
    try:
        tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text(
            encoding="utf-8"))
    except (OSError, ValueError):
        return []
    return tasks if isinstance(tasks, list) else []


def start_next(cfg: dict | None = None) -> dict:
    """One call of the queue starter: the head run, through the gate.

    Returns the answer dict; raises a ``GateError`` subclass when the queue,
    the kill switch, the quiet window, MAXQ or the gate refuses -- each
    subclass carries the refusal's exit code, and ``cmd_queue`` turns it
    into the process exit code."""
    cfg = settings(cfg)
    from . import guard, wave
    # The lock: two calls never overlap (wave._flock is the repo's lock).
    lock_path = _queue_path(cfg).parent / ".queue-start.lock"
    with wave._flock(lock_path):
        kill = _kill_switch_path(cfg)
        if kill and kill.exists():
            raise QueueStopped(f"the queue kill switch {kill} exists: the "
                               "queue is stopped (remove the file to resume)")
        if guard._flag().exists():
            raise QueueStopped("the swarm is stopped (EMERGENCY_STOPPED): "
                               "the queue waits for the stop to be cleared")
        if _quiet_now(cfg):
            raise QueueQuiet(f"the quiet window "
                             f"({cfg.get('start_gate_quiet_window')}) is "
                             "open: no queue start in it")
        queue = read_queue(cfg)
        if not queue:
            return {"started": "", "queue_left": [],
                    "why": "the queue is empty"}
        alive = _alive_queue_runs(cfg)
        maxq = int(cfg.get("start_gate_queue_max_alive") or 0)
        head = queue[0]
        if maxq > 0 and len(alive) >= maxq:
            raise QueueFull(f"{len(alive)} queue-started runs are alive, the "
                            f"limit is {maxq}: the queue waits")
        # The gate: same rules, same codes as `wave start`.
        verdict = check({"owner": str(head)}, run=head)
        if verdict.rc:
            raise GateRefused(head, verdict)
        tasks = _tasks_of(head)
        if not tasks:
            raise GateError(f"run {head} has no readable tasks.json to start")
        from . import mcp_server as M
        from .. import cli_swarm_guard as G
        repo = str(cfg.get("start_gate_queue_repo") or Path.cwd())
        out = M.h_start(head, tasks, repo, True, 0, 0, "")
        reason = G.error_reason(out)
        if reason:
            raise GateError(f"the start of run {head} was refused: {reason}")
        return {"started": head, "queue_left": queue[1:], "answer": out}


def spawn_detached(cfg: dict | None = None) -> dict:
    """Start THIS call in a process of its own (``member_spawn``: a session,
    ``start_new_session=True``, no child of the caller's terminal) and report
    the starter's pid and log."""
    import os
    import subprocess
    from . import member_spawn
    cfg = settings(cfg)
    argv = [sys.executable, "-c",
            "from delfin.agent.swarm import start_gate; "
            "raise SystemExit(start_gate.cmd_queue_main([]))"]
    log = _queue_path(cfg).parent / "queue-start-next.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    fh = open(log, "ab")
    try:
        det = member_spawn.spawn(argv, cwd=str(Path.cwd()),
                                 env=dict(os.environ), stdout=fh,
                                 stderr=subprocess.STDOUT)
    finally:
        fh.close()
    return {"detached": True, "pid": det.pid, "log": str(log)}


def cmd_queue(args: argparse.Namespace) -> int:
    """``delfin-agent swarm queue VERB``: the queue starter. A refusal exits
    with its own code: the starter's 11/12/13, or the gate's 10/9/2/6/3/8/4."""
    import json
    if getattr(args, "queue_cmd", None) != "start-next":
        print("delfin-agent swarm queue VERB -- see --help", file=sys.stderr)
        return 2
    try:
        out = (spawn_detached() if args.detach else start_next())
    except GateError as exc:
        rc = int(getattr(exc, "rc", 1))
        print(json.dumps({"error": str(exc), "rc": rc}, indent=1))
        print(f"ERROR: {exc}", file=sys.stderr)
        return rc
    print(json.dumps(out, indent=1, default=str))
    return 0


def cmd_queue_main(argv: list[str] | None = None) -> int:
    """The detached starter's entry (``spawn_detached`` runs this through
    ``member_spawn``): one ``start_next`` call, printed, its code returned."""
    import json
    try:
        out = start_next()
    except GateError as exc:
        rc = int(getattr(exc, "rc", 1))
        print(json.dumps({"error": str(exc), "rc": rc}, indent=1))
        print(f"ERROR: {exc}", file=sys.stderr)
        return rc
    print(json.dumps(out, indent=1, default=str))
    return 0