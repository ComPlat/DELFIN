"""Keep DELFIN's load on a shared HPC login node within a budget.

A cluster login node is shared by every user of the machine. On 2026-11-10
the cluster operators suspended an account because DELFIN agent sessions,
the agent service, dashboards and test runs filled a login node with tasks
(GitHub issue #640). The rule since then is enforced here, not left to
whoever starts something. It is proportional (the person, 16.12.): what
stays small runs, what draws a lot is stopped, and only what is large by
design is sent to a compute node up front.

* :func:`watch` is the rule itself: it samples this user's processes on the
  login node and, when DELFIN's processes -- with everything they started,
  an xtb, a make, a pip -- keep more than :data:`LOGIN_CORE_BUDGET` cores
  or :data:`LOGIN_MEMORY_BUDGET_GB` busy for a minute, stops the busiest one
  (SIGSTOP; a command an agent started is stopped with its process group).
  It is not started by hand: every ``delfin-agent`` call, dashboard and test
  run on a login node makes sure one watcher runs on that host
  (:func:`ensure_watcher`, one per user and host).
* a test run is small when it names its test files, at most
  :data:`LOGIN_TEST_FILES` of them, without parallel workers
  (:func:`login_test_refusal`); it then runs at the lowest priority, on one
  thread, for at most :data:`LOGIN_TEST_MINUTES` minutes
  (:func:`keep_a_test_run_small`). The whole suite goes to a compute node.
* swarms, waves, the schedule daemon, the pre-PR check and benchmarks are
  many sessions or whole suites by design and start inside a SLURM job; an
  interactive session asked for on a login node by such a command is
  started on a compute node through ``srun --pty``
  (:func:`run_on_compute_node`).

Where a host is a login node is decided in one place,
``delfin.agent.calc_policy.host_kind`` (no job id, scheduler commands on
PATH). There is deliberately no environment switch that turns the refusal
off: a session must not be able to talk its way back onto the login node.
"""
from __future__ import annotations

import os
import re
import shlex
import shutil
import signal
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Optional, Sequence

#: Cores DELFIN's own processes of this user may keep busy on a login node,
#: together. The person's editor, shell and other programs are not DELFIN's
#: to stop and do not count against it: an editor server that keeps two cores
#: busy by itself used to leave no room at all, and every one-core MANTA build
#: in the dashboard was stopped the moment it started. Four (the person,
#: 16.12.): a make -j4, about 4 % of a 96-core login node; what needs more
#: for longer belongs in a job.
LOGIN_CORE_BUDGET = 4.0

#: A process busy with less than this is never the one stopped: stopping an
#: idle process frees nothing (an idle ssh connection was stopped this way).
MIN_STOP_CORES = 0.5

#: Memory DELFIN's processes of this user may hold on a login node, together
#: (resident, in GB). The person's slice there is capped at 24 GiB (soft) and
#: shared with the editor, the dashboard and the shells; twelve leaves them
#: room (the person, 16.12.).
LOGIN_MEMORY_BUDGET_GB = 12.0

#: A test run on a login node: at most this many named test files ...
LOGIN_TEST_FILES = 20
#: ... and at most this long.
LOGIN_TEST_MINUTES = 20

#: Where the compute-node session goes when the settings name nothing. The
#: dev partitions cap the time at 30 minutes, too short for a session.
DEFAULT_JOB = {
    "partition": "cpu",
    "time": "08:00:00",
    "cpus": 4,
    "mem": "16G",
}

#: The srun binary, named once (it is not one of the throttled query
#: commands of delfin.scheduler_client; it starts a job step).
_SRUN = "srun"


class LoginNodeRefused(RuntimeError):
    """A heavy part of DELFIN was asked to start on a shared login node."""


def on_login_node(env: Optional[dict] = None) -> bool:
    """True on a cluster login node: no SLURM job, scheduler on PATH."""
    from delfin.agent.calc_policy import host_kind
    return host_kind(env) == "login_node"


def refusal_text(what: str, how: str = "") -> str:
    """The one message every refusal prints: what, why, what to do."""
    how = how or ("start it inside a SLURM job (sbatch, or srun --pty for "
                  "an interactive shell on a compute node)")
    return (f"DELFIN does not run {what} on a login node. Login nodes are "
            "shared by every user of the cluster; heavy work there breaks "
            f"the cluster's rules and gets the account suspended. Instead: "
            f"{how}.")


#: What runs on a login node after all (the person's decision, 11.11.:
#: users have to get in again). An interactive session, its agent service
#: and the small stdio servers it starts are light -- they mostly wait for
#: the model -- and what they would RUN that is heavy (tests, builds,
#: installs) the bash gate refuses there and sends to SLURM
#: (calc_policy.login_node_heavy). Swarms, waves, the schedule daemon,
#: benchmarks and the pre-PR check stay off the login node.
#: DELFIN_LOGIN_NODE_STRICT=1 refuses these too.
LOGIN_NODE_INTERACTIVE = frozenset({
    "the agent service",
    "the DELFIN tools server",
    "the DELFIN ops server",
    "the DELFIN docs server",
})


def refuse_on_login_node(what: str, how: str = "", *,
                         env: Optional[dict] = None) -> None:
    """Raise :class:`LoginNodeRefused` when this is a login node -- except for
    the interactive pieces in :data:`LOGIN_NODE_INTERACTIVE`."""
    e = os.environ if env is None else env
    strict = str(e.get("DELFIN_LOGIN_NODE_STRICT", "")).strip().lower() in (
        "1", "true", "yes", "on")
    if what in LOGIN_NODE_INTERACTIVE and not strict:
        return
    if on_login_node(env):
        raise LoginNodeRefused(refusal_text(what, how))


def exit_on_login_node(what: str, how: str = "", *,
                       env: Optional[dict] = None) -> None:
    """For a command-line entry point: print the refusal and exit 2."""
    try:
        refuse_on_login_node(what, how, env=env)
    except LoginNodeRefused as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(2) from None


# --------------------------------------------------------------------------
# An interactive session on a compute node
# --------------------------------------------------------------------------

def job_settings(settings: Optional[dict] = None) -> dict:
    """The compute-node job for a session: DEFAULT_JOB under the ``hpc``
    entry of the user settings (``agent_partition``, ``agent_time``,
    ``agent_cpus``, ``agent_mem``). Read only; a broken file gives the
    defaults."""
    if settings is None:
        settings = _read_user_settings()
    hpc = settings.get("hpc") if isinstance(settings, dict) else None
    hpc = hpc if isinstance(hpc, dict) else {}
    job = dict(DEFAULT_JOB)
    for key in DEFAULT_JOB:
        value = hpc.get(f"agent_{key}")
        if value not in (None, ""):
            job[key] = value
    return job


def _read_user_settings() -> dict:
    """The settings as the DECLARED files have them: the personal file
    with the account's defaults layer (``DELFIN_SETTINGS_DEFAULTS``, the
    launcher's people mode) merged under it, through the owner
    ``user_settings.load_declared_settings`` -- never only the personal
    file, or an account-set ``hpc.agent_*``/``login_node_sessions`` value
    is ignored for everyone on the account. Read-only; a broken file
    gives the defaults. The owner answers a dict or raises."""
    try:
        from delfin.user_settings import load_declared_settings
        return load_declared_settings()
    except Exception:
        return {}


def compute_node_argv(argv: Sequence[str], *, job: Optional[dict] = None,
                      name: str = "delfin-agent") -> list:
    """The srun command that runs *argv* interactively on a compute node.

    The environment goes along as srun's default does (all of it); there is
    no ``--export`` with named variables (a known cause of failed job
    starts on this cluster)."""
    job = job_settings() if job is None else job
    return [_SRUN, "--pty",
            f"--partition={job['partition']}",
            f"--time={job['time']}",
            "--nodes=1", "--ntasks=1",
            f"--cpus-per-task={int(job['cpus'])}",
            f"--mem={job['mem']}",
            f"--job-name={name}",
            *argv]


def run_on_compute_node(argv: Sequence[str], what: str, *,
                        env: Optional[dict] = None,
                        execvp: Callable = os.execvp,
                        isatty: Callable[[], bool] = lambda: sys.stdin.isatty(),
                        ) -> None:
    """On a login node, replace this process with *argv* under ``srun --pty``.

    Returns (doing nothing) off a login node. A non-interactive caller (no
    terminal: a script, a cron job, an agent) is refused instead -- it
    belongs in an sbatch job, not in a blocking interactive step."""
    if not on_login_node(env):
        return
    if not isatty() or not shutil.which(_SRUN):
        exit_on_login_node(what, "submit it with sbatch", env=env)
        return
    cmd = compute_node_argv(list(argv))
    print(f"{what}: login node -- starting it on a compute node "
          f"({' '.join(cmd[:8])} ...); it waits for a free node.",
          file=sys.stderr)
    execvp(cmd[0], cmd)


#: delfin-agent subcommands (by handler) that run agent turns or tests and
#: move onto a compute node when started from a terminal on a login node.
#: An interactive session (chat, run, the TUI) stays on the login node
#: since 11.11. (LOGIN_NODE_INTERACTIVE); what it runs heavy goes to SLURM
#: through the bash gate.
MOVED_COMMANDS = {
    "_run_prcheck_subcommand": "the pre-PR check (it runs tests)",
    "cmd_bench": "a benchmark run",
}


def keep_cli_off_login_node(func, args, argv: Sequence[str], *,
                            env: Optional[dict] = None,
                            execvp: Callable = os.execvp,
                            isatty: Optional[Callable[[], bool]] = None) -> None:
    """The delfin-agent entry point's guard, called once its arguments are
    parsed. A session, a turn, the TUI, a pre-PR check or a benchmark moves
    onto a compute node (srun --pty) from a terminal and is refused without
    one. Starting the schedule daemon is refused: it outlives the command,
    so it belongs in an sbatch job. Starting a swarm is handed over to the
    swarm command, which submits it as a SLURM job itself
    (delfin.agent.swarm.job; its members never start on a login node:
    launch.start_members refuses there). Everything else (status, lists,
    approvals, watch, where, ...) stays: it is light."""
    try:
        ensure_watcher(env=env)
    except Exception:
        pass  # the watcher is a net; it never breaks the command
    name = getattr(func, "__name__", "")
    # `delfin-agent swarm start` on a login node: no refusal here -- the
    # swarm command checks the spec and submits the swarm as a SLURM job
    # (delfin.agent.swarm.job.route says "job" on every login node).
    if name == "cmd_scheduler" and getattr(args, "scheduler_action", "") == "start":
        exit_on_login_node("the schedule daemon",
                           "run it inside an sbatch job", env=env)
    what = MOVED_COMMANDS.get(name)
    if what:
        kw = {} if isatty is None else {"isatty": isatty}
        run_on_compute_node([sys.executable, "-m", "delfin.agent.cli", *argv],
                            what, env=env, execvp=execvp, **kw)


# --------------------------------------------------------------------------
# The load watcher
# --------------------------------------------------------------------------

@dataclass
class Proc:
    pid: int
    cpu_s: float      # utime + stime so far
    cmdline: str
    ppid: int = 0
    pgid: int = 0
    rss: int = 0      # resident bytes
    state: str = ""   # /proc state letter; "T" is stopped


def own_processes(uid: Optional[int] = None,
                  proc: Path = Path("/proc")) -> list:
    """This user's processes with their CPU seconds so far (from /proc)."""
    uid = os.getuid() if uid is None else uid
    tick = os.sysconf("SC_CLK_TCK") if hasattr(os, "sysconf") else 100
    page = os.sysconf("SC_PAGE_SIZE") if hasattr(os, "sysconf") else 4096
    out = []
    for entry in proc.iterdir():
        if not entry.name.isdigit():
            continue
        try:
            if entry.stat().st_uid != uid:
                continue
            fields = (entry / "stat").read_text().rsplit(")", 1)[1].split()
            cpu = (int(fields[11]) + int(fields[12])) / tick
            ppid, pgid, rss = int(fields[1]), int(fields[2]), int(fields[21]) * page
            cmd = (entry / "cmdline").read_bytes().replace(b"\0", b" ")
        except (OSError, IndexError, ValueError):
            continue
        out.append(Proc(int(entry.name), cpu, cmd.decode(errors="replace").strip(),
                        ppid, pgid, rss, fields[0]))
    return out


def busy_cores(before: Iterable[Proc], after: Iterable[Proc],
               seconds: float) -> dict:
    """Cores each pid kept busy between two samples, by pid."""
    first = {p.pid: p.cpu_s for p in before}
    return {p.pid: (p.cpu_s - first[p.pid]) / seconds
            for p in after if p.pid in first and seconds > 0}


def is_delfin(cmdline: str) -> bool:
    """A process DELFIN started (a Python interpreter running delfin code, or
    a delfin entry point), never the person's shell, editor or ssh -- an ssh
    connection whose control path happens to contain "delfin" is not DELFIN."""
    if "delfin" not in cmdline or "hpc_guard" in cmdline:
        return False
    words = cmdline.split()
    program = os.path.basename(words[0]) if words else ""
    return program.startswith(("python", "delfin"))


def delfin_pids(procs: Iterable[Proc]) -> set:
    """The pids that are DELFIN's: a DELFIN process, or anything a DELFIN
    process started (an xtb, a make, a pip, the shell of an agent's command).

    The person's own shell, editor and ssh are no descendants of DELFIN and
    stay out; so does the watcher itself."""
    procs = list(procs)
    by_pid = {p.pid: p for p in procs}
    out: set = set()
    for p in procs:
        here: Optional[Proc] = p
        for _ in range(64):                      # a parent chain is short
            if here is None or "hpc_guard" in here.cmdline:
                break
            if here.pid in out or is_delfin(here.cmdline):
                out.add(p.pid)
                break
            here = by_pid.get(here.ppid)
    return out


#: What the person works in and DELFIN serves them with: the dashboard (its
#: server and its kernels), the agent service, an agent session and the
#: small servers it starts. The watcher never ends or stops one of these, nor
#: the process group one of them leads: the dashboard would freeze with
#: nothing on the screen saying why.
_SERVICE_MARKS = (
    "ipykernel", "voila", "delfin.cli_voila",
    "delfin.agent.service", "delfin.agent.cli",
    "delfin.ops_server", "delfin.doc_server", "delfin.tools.mcp_server",
)


def is_service(cmdline: str) -> bool:
    """A dashboard, its kernel, the agent service or an agent session."""
    return any(mark in cmdline for mark in _SERVICE_MARKS)


def _group_to_stop(pid: int, procs: Iterable[Proc]) -> int:
    """The process group to stop with *pid*, or 0 for the process alone.

    A command an agent or a build started runs in a group of its own under
    the DELFIN process (``make -j8`` and its compilers, a pytest and its
    children): that group is stopped as a whole, or stopping one compiler
    would leave the seven others running. So is a build a DELFIN process
    started in a session of its own (a MANTA child ``python -c ... delfin``,
    ``python -m delfin.common.external_builders``): it is DELFIN code itself,
    and its xtb stopped alone would leave the build waiting in state S, which
    the waiters in the dashboard never see as stopped. A group led by a
    service (the agent service, a dashboard kernel; :func:`is_service`) or by
    a DELFIN program the person started from a shell is never stopped whole."""
    procs = list(procs)
    by_pid = {p.pid: p for p in procs}
    me = by_pid.get(pid)
    if me is None or me.pgid <= 1:
        return 0
    leader = by_pid.get(me.pgid)
    if leader is None or is_service(leader.cmdline):
        return 0
    ours = delfin_pids(procs)
    if leader.pid not in ours:
        return 0
    if is_delfin(leader.cmdline):
        # A build child: DELFIN code that a DELFIN process or a kernel started.
        parent = by_pid.get(leader.ppid)
        started_by_delfin = parent is not None and (
            parent.pid in ours or is_service(parent.cmdline))
        return me.pgid if started_by_delfin else 0
    return me.pgid


def _memory_target(before_rss: dict, procs: list, ours: set,
                   handled: set) -> Optional[tuple]:
    """What the memory rule acts on: ``("group", pgid, pid)`` or
    ``("pid", pid, pid)``, or None when nothing may be touched.

    The unit is a process group where :func:`_group_to_stop` gives one, else
    the process. Left out: a service and the group it leads, a process
    already stopped (state T), and a unit in *handled*. Of the rest, the unit
    that grew most since the sample before; when none grew, the largest."""
    growth: dict = {}
    size: dict = {}
    first: dict = {}
    for p in procs:
        if p.pid not in ours or p.state == "T" or is_service(p.cmdline):
            continue
        group = _group_to_stop(p.pid, procs)
        key = ("group", group) if group else ("pid", p.pid)
        if key in handled:
            continue
        growth[key] = growth.get(key, 0) + p.rss - before_rss.get(p.pid, 0)
        size[key] = size.get(key, 0) + p.rss
        first.setdefault(key, p.pid)
    if not size:
        return None
    key = max(size, key=lambda k: (growth[k] > 0,
                                   growth[k] if growth[k] > 0 else size[k]))
    pid = key[1] if key[0] == "group" else first[key]
    return key[0], key[1], pid


def watch(*, budget: float = LOGIN_CORE_BUDGET, interval: float = 30.0,
          strikes: int = 2, rounds: Optional[int] = None,
          sample: Callable[[], list] = own_processes,
          stop: Callable[[int], None] = lambda pid: os.kill(pid, signal.SIGSTOP),
          note: Callable[[str], None] = lambda text: print(text, flush=True),
          sleep: Callable[[float], None] = time.sleep,
          env: Optional[dict] = None,
          memory_gb: float = LOGIN_MEMORY_BUDGET_GB,
          stop_group: Callable[[int], None] = lambda pgid: os.killpg(pgid, signal.SIGSTOP),
          end_group: Optional[Callable[[int], None]] = None,
          record: Optional[Callable[[Iterable[int], str, str], None]] = None,
          ) -> int:
    """Sample this user's load on the login node; stop what keeps it high.

    Every *interval* seconds the cores this user's DELFIN processes keep busy
    are added up, with everything they started (:func:`delfin_pids`; the
    person's editor and shell do not count, they are not DELFIN's to stop).
    Over *budget* for *strikes* samples in a row, the busiest DELFIN process
    (at least :data:`MIN_STOP_CORES`) is stopped with SIGSTOP -- with its
    process group when an agent or a build started it in one
    (:func:`_group_to_stop`); ``kill -CONT`` resumes it inside a job -- and
    the stop is reported through *note*. A service (:func:`is_service`: the
    dashboard kernel, the agent service) is never the one stopped: the
    busiest DELFIN process that is not one is; when only services keep the
    cores busy, that is said once and nothing is stopped.

    DELFIN's resident memory over *memory_gb* for *strikes* samples is
    answered differently, because a stop frees no memory: the target is what
    grew since the sample before (else the largest), never a service
    (:func:`is_service`: the dashboard kernel, the agent service), never a
    process already stopped and never one this rule already acted on. A
    process group (a build, a command an agent started) is ended
    (*end_group*: SIGTERM, then SIGKILL); a lone process is stopped. What it
    ended or stopped is noted first (*record*, :func:`record_guard_action`),
    so the build's waiter in the dashboard says the guard did it and why.
    Returns the number of stops and ends. Off a login node it does nothing."""
    if end_group is None:
        from delfin.agent.contained_run import end_group
    if record is None:
        record = record_guard_action
    if not on_login_node(env):
        note("hpc_guard watch: not a login node, nothing to watch")
        return 0
    stopped = 0
    over = 0
    mem_over = 0
    others_over = 0
    prev = sample()

    def _stop(pid: int, procs: list, why: str) -> bool:
        group = _group_to_stop(pid, procs)
        try:
            if group:
                stop_group(group)
            else:
                stop(pid)
        except OSError as exc:
            note(f"hpc_guard: could not stop {pid}: {exc}")
            return False
        what = f"process group {group}" if group else f"pid {pid}"
        note(f"hpc_guard: {why}; stopped {what}: {names.get(pid, '')[:160]}")
        return True

    handled: set = set()    # ("group", pgid) / ("pid", pid) the memory rule acted on
    mem_noted = False
    services_noted = False
    done = 0
    while rounds is None or done < rounds:
        sleep(interval)
        cur = sample()
        load = busy_cores(prev, cur, interval)
        before_rss = {p.pid: p.rss for p in prev}
        prev = cur
        done += 1
        names = {p.pid: p.cmdline for p in cur}
        everything = sum(load.values())
        ours = delfin_pids(cur)
        mine = {pid: cores for pid, cores in load.items() if pid in ours}
        total = sum(mine.values())
        held = {p.pid: p.rss for p in cur if p.pid in ours}
        alive_groups = {p.pgid for p in cur}
        handled = {key for key in handled
                   if (key[1] in alive_groups if key[0] == "group" else key[1] in names)}
        if sum(held.values()) > memory_gb * 1024 ** 3:
            mem_over += 1
            if mem_over >= strikes and held:
                mem_over = 0
                gb = sum(held.values()) / 1024 ** 3
                why = (f"{gb:.1f} GB held by DELFIN on the login node "
                       f"(budget {memory_gb:g} GB)")
                target = _memory_target(before_rss, cur, ours, handled)
                if target is None:
                    if not mem_noted:
                        note(f"hpc_guard: {why}; nothing DELFIN may end or stop "
                             "(the dashboard and the agent service are left alone)"
                             " -- look with htop")
                    mem_noted = True
                    continue
                kind, ident, pid = target
                # Noted before it happens: the waiter may see the end at once.
                # A lone process is also noted under its group, which is what
                # a build's waiter knows (the build leads its group).
                groups = {p.pgid for p in cur if p.pid == ident and p.pgid > 1}
                record({ident, *groups}, "ended" if kind == "group" else "stopped",
                       f"DELFIN held {gb:.1f} GB on this login node, over its "
                       f"memory budget of {memory_gb:g} GB")
                try:
                    if kind == "group":
                        end_group(ident)
                    else:
                        stop(ident)
                except OSError as exc:
                    note(f"hpc_guard: could not {'end' if kind == 'group' else 'stop'} "
                         f"{ident}: {exc}")
                    continue
                handled.add((kind, ident))
                stopped += 1
                done_what = (f"ended process group {ident}" if kind == "group"
                             else f"stopped pid {ident}")
                note(f"hpc_guard: {why}; {done_what}: {names.get(pid, '')[:160]}")
                continue
        else:
            mem_over = 0
            mem_noted = False
        if total <= budget:
            over = 0
            services_noted = False
            # Not DELFIN's to stop, but worth a line when it alone is high.
            others_over = others_over + 1 if everything > budget else 0
            if others_over >= strikes:
                note(f"hpc_guard: {everything:.1f} cores busy on the login node, "
                     + ("none of it DELFIN" if total < 0.05 else
                        f"{total:.1f} of them DELFIN (within its budget)")
                     + " -- look with htop")
                others_over = 0
            continue
        others_over = 0
        over += 1
        if over < strikes:
            continue
        busy = [pid for pid, cores in mine.items() if cores >= MIN_STOP_CORES]
        # The dashboard kernel and the agent service are never stopped: the
        # dashboard would freeze with nothing on the screen saying why.
        candidates = sorted((pid for pid in busy if not is_service(names.get(pid, ""))),
                            key=lambda pid: mine[pid], reverse=True)
        if not candidates:
            if busy and not services_noted:
                note(f"hpc_guard: {total:.1f} cores busy with DELFIN on the login node "
                     f"(budget {budget:g}), in the dashboard or the agent service, which "
                     "DELFIN never stops -- look with htop")
                services_noted = True
            over = 0
            continue
        pid = candidates[0]
        if not _stop(pid, cur, f"{total:.1f} cores busy with DELFIN on the login node "
                               f"(budget {budget:g}); {mine[pid]:.1f} of them in {pid}"):
            continue
        stopped += 1
        over = 0
    return stopped


# --------------------------------------------------------------------------
# A structure built on a login node: one core, and said when it is stopped
# --------------------------------------------------------------------------

#: What a construction (MANTA, rxembed, Molassembler, MetalloGen, MeCoBi,
#: Architector, molSimplify, epic-MACE) started on a login node runs with: one
#: core, no thread or process pools. Off a login node nothing is changed.
LOGIN_BUILD_ENV = {
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "DELFIN_MAX_PROCESS_WORKERS": "1",
    "DELFIN_MAX_THREAD_WORKERS": "1",
}

STOPPED_BUILD = ("{what} was stopped by DELFIN's login-node guard (hpc_guard): "
                 "DELFIN's processes kept more than {budget:g} cores busy on this "
                 "login node. Start it again once the other DELFIN work here has "
                 "finished, or run the dashboard as a job (delfin-voila --job).")


def login_build_env(env: Optional[dict] = None) -> dict:
    """:data:`LOGIN_BUILD_ENV` on a login node, else ``{}``."""
    try:
        return dict(LOGIN_BUILD_ENV) if on_login_node(env) else {}
    except Exception:  # noqa: BLE001 - no answer is no reason to stop a build
        return {}


# --------------------------------------------------------------------------
# A test run on a login node: small, named, one thread, a time cap
# --------------------------------------------------------------------------

#: pytest options whose next word is their value, not a test target.
_PYTEST_VALUE_OPTIONS = frozenset({
    "-m", "-k", "-p", "-c", "-o", "-W", "-r", "--rootdir", "--deselect",
    "--ignore", "--ignore-glob", "--timeout", "--basetemp", "--confcutdir",
    "--durations", "--maxfail", "--tb", "--log-level", "--junitxml",
    "--import-mode", "--cov", "--cov-report", "--override-ini", "--dist",
    "--capture", "--color", "--log-file", "--html",
})


def login_test_refusal(args: Sequence[str], workers_option=None) -> str:
    """Why this pytest command line is too large for a login node, or "".

    Small is: named test files (``tests/test_x.py``, ``tests/test_x.py::case``),
    at most :data:`LOGIN_TEST_FILES` of them, and no parallel workers. A
    directory, a package or no target at all is the whole suite (17,000
    tests, half an hour on many cores) and goes to a compute node.
    *workers_option* is what pytest resolved for ``-n`` (its
    ``config.option.numprocesses``): it also holds a ``-n`` that came in
    through PYTEST_ADDOPTS or an ini file, which *args* do not."""
    files: set = set()
    whole = False
    workers = "" if workers_option in (None, 0, "0", "") else str(workers_option)
    words = iter(list(args))
    for word in words:
        if word in ("-n", "--numprocesses"):
            workers = next(words, "")
        elif word.startswith("--numprocesses="):
            workers = word.split("=", 1)[1]
        elif word.startswith("-n") and len(word) > 2 and not word.startswith("--"):
            workers = word[2:]
        elif word in _PYTEST_VALUE_OPTIONS:
            next(words, None)
        elif word.startswith("-"):
            continue
        else:
            target = word.split("::", 1)[0]
            if target.endswith(".py"):
                files.add(target)
            else:
                whole = True
    how = "run it on a compute node: delfin-agent test-on-slurm"
    if workers and workers.strip() not in ("0",):
        return (f"DELFIN runs no parallel test workers (-n {workers}) on a login "
                f"node (issue #640). Drop -n, or {how}.")
    if whole or not files:
        return ("DELFIN does not run the whole test suite or a test directory on "
                "a login node (issue #640). Name the test files (at most "
                f"{LOGIN_TEST_FILES}), or {how}.")
    if len(files) > LOGIN_TEST_FILES:
        return (f"DELFIN runs at most {LOGIN_TEST_FILES} test files on a login node "
                f"(issue #640); this run names {len(files)}. Split it, or {how}.")
    return ""


def keep_a_test_run_small(minutes: float = LOGIN_TEST_MINUTES, *,
                          start_timer: bool = True) -> None:
    """Hold a test run on a login node to its share: the lowest priority, one
    thread (inherited by its children), the watcher running, and an end
    after *minutes* with a line that says why."""
    os.environ.update(LOGIN_BUILD_ENV)
    try:
        os.nice(max(0, 19 - os.nice(0)))
    except OSError:
        pass
    try:
        ensure_watcher()
    except Exception:  # noqa: BLE001 - the watcher is a net; it never breaks the run
        pass
    if not start_timer:
        return
    import threading

    def _end() -> None:
        sys.stderr.write(
            f"\nDELFIN ended this test run after {minutes:g} minutes: on a login "
            "node a test run is kept short. Run the rest on a compute node: "
            "delfin-agent test-on-slurm.\n")
        sys.stderr.flush()
        os._exit(124)

    timer = threading.Timer(minutes * 60, _end)
    timer.daemon = True
    timer.start()


#: Commands that start a test run, or a dashboard server, on a cluster login
#: node. Since 16.12. the rule there is proportional (the person): a build,
#: an install or a small test run goes ahead, and DELFIN's load watcher
#: (delfin.hpc_guard.watch) stops it with its process group when it keeps
#: DELFIN over the login node's budget. Only what is large by design is
#: sent to a compute node up front: the whole suite (issue #640: the account
#: was suspended for test suites that agent sessions ran there) and a
#: dashboard server started from an agent session. Matched at the command
#: position of a segment only, so `grep pytest` stays free.
#: ``python ... -m``: interpreter options before -m, including the two that
#: take their value as the next word (``-X importtime``, ``-W ignore``), and
#: -m attached to its module or to a cluster (``-mpytest``, ``-Bm pytest``).
_PY_M = (r"python[\d.]*\s+(?:(?:-[XW]\s+\S+|-\S+)\s+)*"
         r"-[A-Za-z]*m\s*")
_LOGIN_NODE_TESTS = re.compile(
    r"(?:\S*/)?(?:"
    r"py\.?test"
    r"|" + _PY_M + r"(?:pytest|unittest)"
    r")(?=\s|$)")
_LOGIN_NODE_SUITES = re.compile(
    r"(?:\S*/)?(?:tox|nox|" + _PY_M + r"(?:tox|nox))(?=\s|$)")
_LOGIN_NODE_SERVER = re.compile(r"(?:\S*/)?delfin-voila(?=\s|$)")

#: What may stand before the program: assignments and plain wrappers.
_WRAPPER = re.compile(
    r"^(?:\w+=\S*\s+|(?:env|nice|nohup|time|command|exec)\s+"
    r"|timeout\s+(?:-\S+\s+)*\S+\s+|uv\s+run\s+|poetry\s+run\s+)")


def _test_arguments(segment: str, match) -> list:
    """The words after the test runner in *segment*."""
    rest = segment[match.end():]
    try:
        return shlex.split(rest)
    except ValueError:
        return rest.split()


def command_refusal(command: str, kind: str) -> str:
    """The refusal for a shell *command* on a host of this *kind*, or "".

    For the agent's bash gate (``calc_policy.login_node_heavy``).
    Not a dialog: the cluster's rule is not the user's to wave through one
    command at a time. The way that works is named, so the session goes on.
    A small test run (named files, no workers; delfin.hpc_guard.
    login_test_refusal), a build and an install are not refused: the load
    watcher holds them to the budget while they run.
    """
    if kind != "login_node":
        return ""
    for seg in re.split(r"[;&|()\n]+|\$\(|`", command or ""):
        seg = seg.strip()
        while True:
            m = _WRAPPER.match(seg)
            if not m:
                break
            seg = seg[m.end():]
        m = _LOGIN_NODE_TESTS.match(seg)
        if m:
            why = login_test_refusal(_test_arguments(seg, m))
            if why:
                return (f"Refused on this cluster login node: {why} "
                        "Commit, then run the tests with `delfin-agent test-on-slurm "
                        "<repo> <ref> dev_cpu 20 <test files>` and read the log it "
                        "names; its run dir lies in the workspace's state "
                        "directory, outside the repository. (Not a "
                        "shared login node: the user sets DELFIN_HOST_KIND="
                        "workstation or hpc.host_kind.)")
            continue
        if _LOGIN_NODE_SUITES.match(seg):
            return ("Refused on this cluster login node: tox and nox run the whole "
                    "suite (issue #640). Run the tests with `delfin-agent "
                    "test-on-slurm`, or name a few test files for pytest.")
        if _LOGIN_NODE_SERVER.match(seg):
            return ("Refused on this cluster login node: a dashboard server is not "
                    "started from an agent session (issue #640). The person starts "
                    "it, or it runs as a job: delfin-voila --job.")
    return ""


def is_stopped(pid: int, proc: Path = Path("/proc")) -> bool:
    """Whether *pid*, or a process of the group *pid* leads, is stopped
    (state T), as the watcher leaves it.

    A build leads a group of its own (``start_new_session``); a watcher that
    stopped only a process in it (an xtb the build started; an older watcher
    did) left the build itself waiting in state S, and the dashboard waited
    for it forever."""
    try:
        fields = (proc / str(pid) / "stat").read_text().rsplit(")", 1)[1].split()
    except (OSError, IndexError):
        return False
    if fields and fields[0] == "T":
        return True
    if len(fields) < 3 or fields[2] != str(pid):
        return False                      # not a group leader: itself only
    try:
        entries = [e for e in proc.iterdir() if e.name.isdigit() and e.name != str(pid)]
    except OSError:
        return False
    for entry in entries:
        try:
            other = (entry / "stat").read_text().rsplit(")", 1)[1].split()
        except (OSError, IndexError):
            continue
        if len(other) >= 3 and other[2] == str(pid) and other[0] == "T":
            return True
    return False


#: What a build's waiter says when the watcher noted why it acted
#: (:func:`record_guard_action`): the memory rule ends a build's group, and
#: the build then only exits on SIGTERM ("exit -15") without this.
GUARD_ACTED = ("{what} was {verb} by DELFIN's login-node guard (hpc_guard): {why}. "
               "Start it again once the other DELFIN work here has finished, or run "
               "the dashboard as a job (delfin-voila --job).")

#: How long a note of the watcher is kept; a waiter reads it within seconds.
GUARD_NOTE_DAYS = 1.0


def stopped_message(what: str, noted: tuple = ("", "")) -> str:
    """What the waiter of *what* says; *noted* is :func:`guard_note`'s answer."""
    verb, why = noted
    if why:
        return GUARD_ACTED.format(what=what, verb=verb or "stopped", why=why)
    return STOPPED_BUILD.format(what=what, budget=LOGIN_CORE_BUDGET)


def _notes_dir() -> Path:
    """Where this host's watcher notes what it ended or stopped (pids are
    per host, HOME is shared between the login nodes)."""
    lock = _watch_files()[0]
    return lock.parent / lock.name.replace("hpc_watch.", "hpc_acted.").replace(".lock", "")


def record_guard_action(ids: Iterable[int], verb: str, why: str, *,
                        where: Optional[Path] = None) -> None:
    """Note that the watcher *verb* ("ended", "stopped") the process or group
    of each id in *ids*, and *why*; a build's waiter reads it
    (:func:`guard_note`). Notes older than :data:`GUARD_NOTE_DAYS` go."""
    ids = sorted(int(ident) for ident in ids)
    where = _notes_dir() if where is None else Path(where)
    try:
        where.mkdir(parents=True, exist_ok=True)
        old = time.time() - GUARD_NOTE_DAYS * 86400
        for entry in where.iterdir():
            if entry.stat().st_mtime < old:
                entry.unlink()
        now = time.time()      # in the note: HOME's server keeps another clock
        for ident in ids:
            (where / str(ident)).write_text(f"{verb}\n{why}\n{now!r}\n")
    except OSError as exc:
        # The action itself still happens; only its explanation is missing.
        print(f"hpc_guard: could not note why {ids} were {verb}: {exc}",
              file=sys.stderr, flush=True)


def guard_note(pid: int, *, since: float = 0.0,
               where: Optional[Path] = None) -> tuple:
    """``(verb, why)`` when the watcher noted, at or after *since*, that it
    ended or stopped *pid* (or the group *pid* leads); else ``("", "")``.

    *since* is when the build started: a note about an earlier process with
    the same pid is not this build's. A note is read once and removed."""
    note = Path(_notes_dir() if where is None else where) / str(int(pid))
    try:
        verb, why, when = (note.read_text().splitlines() + ["", "", ""])[:3]
        if float(when or 0) < since:
            return ("", "")
        note.unlink()
    except (OSError, ValueError):
        return ("", "")
    return (verb.strip(), why.strip())


# --------------------------------------------------------------------------
# One watcher per user and login node, started by DELFIN itself
# --------------------------------------------------------------------------

def _watch_files() -> tuple:
    """The lock and log of this host's watcher (HOME is shared between the
    login nodes, so the host name is part of the name)."""
    import socket
    base = Path.home() / ".delfin"
    host = socket.gethostname().split(".")[0] or "host"
    return base / f"hpc_watch.{host}.lock", base / f"hpc_watch.{host}.log"


def _try_lock(path: Path):
    """An open file holding an exclusive lock on *path*, or None when
    another process holds it."""
    import fcntl
    path.parent.mkdir(parents=True, exist_ok=True)
    fh = open(path, "a+")
    try:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        fh.close()
        return None
    return fh


def watcher_running() -> bool:
    """True when this host's watcher holds its lock."""
    fh = _try_lock(_watch_files()[0])
    if fh is None:
        return True
    fh.close()
    return False


def _spawn_watcher() -> None:
    """Start the watcher detached (own session, no terminal), its output in
    the host's log file."""
    import subprocess
    log = _watch_files()[1]
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "a") as out:
        subprocess.Popen([sys.executable, "-m", "delfin.hpc_guard", "watch"],
                         stdin=subprocess.DEVNULL, stdout=out,
                         stderr=subprocess.STDOUT, close_fds=True,
                         start_new_session=True)


def ensure_watcher(*, env: Optional[dict] = None,
                   running: Optional[Callable[[], bool]] = None,
                   spawn: Optional[Callable[[], None]] = None) -> bool:
    """On a login node, start this host's watcher unless it runs already.
    Returns True when one was started. Off a login node nothing happens."""
    if not on_login_node(env):
        return False
    if spawn is None and "PYTEST_CURRENT_TEST" in os.environ:
        return False  # a test that simulates a login node starts no daemon
    running = running or watcher_running
    spawn = spawn or _spawn_watcher
    if running():
        return False
    spawn()
    return True


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(
        prog="python -m delfin.hpc_guard",
        description="Keep DELFIN off shared login nodes: check this host, or "
                    "watch this user's load and stop DELFIN processes that "
                    "keep it over the core budget.")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check", help="Say whether this host is a login node")
    w = sub.add_parser("watch", help="Watch the load (until Ctrl+C)")
    w.add_argument("--budget", type=float, default=LOGIN_CORE_BUDGET)
    w.add_argument("--interval", type=float, default=30.0)
    args = parser.parse_args(argv)
    if args.cmd == "check":
        print("login node" if on_login_node() else "not a login node")
        return 0
    if not on_login_node():
        print("hpc_guard watch: not a login node, nothing to watch")
        return 0
    lock = _try_lock(_watch_files()[0])
    if lock is None:
        print("hpc_guard watch: a watcher already runs on this host")
        return 0
    try:
        watch(budget=args.budget, interval=args.interval)
    except KeyboardInterrupt:
        pass
    finally:
        lock.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
