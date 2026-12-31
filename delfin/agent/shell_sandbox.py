"""The cage a shell command runs in: its probes, its argv, its doors.

What this module holds
======================
* the probes that say which isolation layer works on this host
  (:func:`_bwrap_functional`, :func:`_landlock_functional`,
  :func:`_process_cage_functional`), each asked once per process;
* the per-process directories a caged command writes to
  (:func:`_private_tmp_dir`, :func:`_session_scratch_dir`);
* the paths a cage hides and the git directories it must leave writable
  (:func:`_home_secret_paths`, :func:`_landlock_hide_paths`,
  :func:`_git_metadata_roots`);
* the network flags of an isolated command (:func:`_sandbox_network_args`);
* the Landlock argv (:func:`_landlock_argv`) and the process cage
  (:func:`_process_cage_options`, :func:`_in_process_cage`), with the socket
  guard that stands in where bubblewrap cannot build it
  (:func:`_guard_without_cage`).

Which layer a command gets is decided in ``api_client``
(``_bash_isolation_decision``, ``_bash_isolation_argv``); this module builds
what was decided.

Moved here from ``api_client`` without a change to any statement.
``api_client`` re-exports the functions and constants, so
``api_client.<name>`` is the same object. The probe results and the "said
once" flags are rebound with ``global`` and therefore exist only here: a
second binding in ``api_client`` would be a copy that goes stale with the
first probe. Every caller reads a name as an attribute of this module, so
this module is the one place where a patch takes effect.

This module does not import ``api_client``.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Optional

from . import bypass_scope as _bypass_scope
from . import safe_git
from . import trash_paths as _trash_paths
from .security_events import _record_security_event


_BWRAP_FUNCTIONAL: Optional[bool] = None


def _bwrap_functional() -> bool:
    """True only if bwrap is installed AND actually works here (some CI/HPC
    containers ship bwrap but forbid the user-namespace it needs). Probed once
    and cached so the per-command path stays cheap. Never raises."""
    global _BWRAP_FUNCTIONAL
    if _BWRAP_FUNCTIONAL is not None:
        return _BWRAP_FUNCTIONAL
    ok = False
    try:
        if shutil.which("bwrap"):
            # Probe the SAME namespace shape the real wrap uses (ro-bind /,
            # /dev, /proc, tmpfs /tmp) — a minimal probe could pass where the
            # real wrap fails (e.g. /proc or user-namespace restricted), which
            # would then break every bash command in bypass mode with no
            # fallback. Match the real wrap so we fail to plain bash instead.
            r = subprocess.run(
                ["bwrap", "--ro-bind", "/", "/", "--dev", "/dev",
                 "--proc", "/proc", "--tmpfs", "/tmp", "true"],
                capture_output=True, timeout=5,
            )
            ok = r.returncode == 0
    except subprocess.TimeoutExpired:
        # A slow start on a loaded login node is not an answer. Cached,
        # it turned isolation off for the whole life of the process.
        return False
    except Exception:
        ok = False
    _BWRAP_FUNCTIONAL = ok
    return ok


_LANDLOCK_FUNCTIONAL: Optional[bool] = None


def _landlock_functional() -> bool:
    """True when this kernel offers Landlock, the second way to filesystem
    isolation where bubblewrap cannot run. Probed once. Never raises."""
    global _LANDLOCK_FUNCTIONAL
    if _LANDLOCK_FUNCTIONAL is not None:
        return _LANDLOCK_FUNCTIONAL
    ok = False
    try:
        from . import landlock_exec as _ll
        ok = (sys.platform.startswith("linux") and _ll.abi_version() >= 1
              and Path(_ll.__file__).is_file() and Path(sys.executable).is_file())
    except Exception:
        ok = False
    _LANDLOCK_FUNCTIONAL = ok
    return ok


_PRIVATE_TMP: Optional[str] = None


def _private_tmp_dir() -> str:
    """A temp directory only this process's commands use, 0700.

    Made through ``scratch.owned_dir``: the directory carries a stamp
    naming this process, and the first call of the next session sweeps
    the stamped ones whose owner is gone. The atexit half alone was not
    enough -- a killed kernel or agent runs no handler, and each death
    left this directory (with the session scratch dir inside it) in the
    temp root forever: 78 ``delfin-cmd-tmp-*`` left on the login node by
    2026-12-24. The sweep is the half that covers those deaths; the exit
    handler owned_dir registers stays the tidy half for normal ends.
    The sweep never takes a live owner's directory.
    """
    global _PRIVATE_TMP
    if _PRIVATE_TMP and Path(_PRIVATE_TMP).is_dir():
        return _PRIVATE_TMP
    from . import scratch
    # Sessions before this one that were killed left theirs behind. The
    # sweep is a listing and a stat per match, once per process, and it
    # never raises (scratch.sweep).
    scratch.sweep("delfin-cmd-tmp-")
    _PRIVATE_TMP = str(scratch.owned_dir("delfin-cmd-tmp-"))
    return _PRIVATE_TMP


_SESSION_SCRATCH: Optional[str] = None


def _session_scratch_dir() -> str:
    """The session's persistent scratch directory, 0700, private to it.

    /tmp inside a cage is fresh for every command, so a file one command
    writes there is gone for the next, and the file tools cannot reach it
    either. The scratch dir sits under this process's own private temp
    directory (:func:`_private_tmp_dir`), so it inherits three properties
    for free: 0700, never shared with another session (one process = one
    session), and pruned when the session ends (the atexit rmtree of the
    parent). It is exported as TMPDIR/TMP/TEMP in every cage layer and
    bound read-write into each one.

    It is **not a file-tool root**, and that is deliberate: it is shell
    state for caged commands, so ``all_workspace_roots`` and
    ``all_readable_roots`` do not list it (api_client.py, the comment above
    ``all_readable_roots``), a ``write_file`` into it is refused, and
    ``read_file`` cannot read a file a command left there -- the route to
    it is the cage's own TMPDIR, i.e. another command of the same session.
    This docstring claimed the opposite until 2026-11-22, which would send
    a model to read back a file it cannot reach;
    ``test_write_gate_does_not_treat_scratch_as_a_file_tool_root`` is what
    states the contract, and it reads this sentence back.
    /tmp itself stays private and fresh; nothing else becomes writable.
    """
    global _SESSION_SCRATCH
    if _SESSION_SCRATCH and Path(_SESSION_SCRATCH).is_dir():
        return _SESSION_SCRATCH
    # tempfile.mkdtemp, mode 0700, inside this process's private tmp dir
    # -- private per-process state, never a user path. It dies with that
    # parent: the stamp on _private_tmp_dir is the one a sweep reads.
    import tempfile
    _SESSION_SCRATCH = tempfile.mkdtemp(prefix="scratch-",
                                        dir=_private_tmp_dir())
    _bypass_scope.note_scratch(_SESSION_SCRATCH)
    return _SESSION_SCRATCH


def _home_secret_paths() -> list[str]:
    try:
        from delfin.agent.sandbox import home_secret_paths
        out = list(home_secret_paths())
    except Exception:
        out = []
    # The approval-code directory, created and at its redirected location.
    try:
        from delfin.agent.sandbox import runtime_masked_dirs
        out += [d for d in runtime_masked_dirs() if d not in out]
    except Exception:
        pass
    # The run's own hidden paths (DELFIN_CAGE_HIDE).
    try:
        from delfin.agent.sandbox import run_hidden_paths
        out += [d for d in run_hidden_paths() if d not in out]
    except Exception:
        pass
    return out


def _landlock_hide_paths(write_roots) -> list[str]:
    """``_home_secret_paths()`` for a Landlock cage with these write roots.

    Landlock only grants, and a rule covers everything beneath its path:
    ``landlock_exec._grant_except`` hides a path inside a write root by
    granting that root entry by entry, so the root directory itself loses
    the right to create files and every new top-level file there is
    refused. For the approval-code directory (``runtime_masked_dirs`` and
    ``~/.delfin/approval_codes``) inside a write root that cost is not
    paid: the hide is dropped for this run, and the read gates (path deny
    globs, the bash read scan, ``approval_guard``) protect the 0600,
    short-lived code file there. That happens only for a granted
    ``~/.delfin`` or a workspace holding ``$HOME``. The credential
    locations keep their behaviour (hidden, at that cost), and so does the
    account key store (``trust_store``): its key lives as long as the
    account, unlike a code that lives while one request waits."""
    hides = _home_secret_paths()
    soft: set[str] = set()
    try:
        from delfin.agent import approval_code as _ac
        d = _ac.ensure_codes_dir()
        if d is not None:
            soft.add(str(d.resolve()))
        soft.add(str(_ac.home_codes_dir().resolve()))
    except Exception:
        pass
    roots = []
    for r in write_roots:
        try:
            roots.append(os.path.realpath(str(r)).rstrip("/") or "/")
        except Exception:
            continue

    def _inside(path: str) -> bool:
        real = os.path.realpath(path)
        return any(real == r or real.startswith(r.rstrip("/") + "/")
                   for r in roots)

    return [h for h in hides if not (h in soft and _inside(h))]


_GIT_ROOTS_CACHE: dict = {}


def _git_metadata_roots(workspace) -> list[str]:
    """The git directories an isolated command must be able to write for
    ordinary version control to work: the shared object store and the
    worktree's own git dir.

    A session in its own worktree checks out under
    ``<repo>/.delfin/worktrees/<name>``, but git keeps that worktree's
    metadata in ``<repo>/.git/worktrees/<name>`` and the objects and refs
    in ``<repo>/.git`` -- both OUTSIDE the workspace. Without them the
    sandbox refused every git command with "not a git repository". These
    are the same directories a git worktree shares with its repository
    anyway; a session still has its own checkout and its own branch.

    Cached per workspace; never raises; empty when the workspace is not in
    a git repository. The file tools keep their ``.git/**`` deny, so this
    widens only what the shell needs for git itself."""
    key = str(workspace)
    if key in _GIT_ROOTS_CACHE:
        return _GIT_ROOTS_CACHE[key]
    roots: list[str] = []
    try:
        out = safe_git.run(["rev-parse", "--path-format=absolute",
                            "--git-dir", "--git-common-dir"], workspace,
                           timeout=5)
        if out.returncode == 0:
            for line in out.stdout.split("\n"):
                line = line.strip()
                if not line:
                    continue
                try:
                    resolved = str(Path(line).resolve())
                except OSError:
                    continue
                if resolved not in roots:
                    roots.append(resolved)
    except Exception:
        roots = []
    _GIT_ROOTS_CACHE[key] = roots
    return roots


def _git_read_only_paths(git_roots, names) -> list[str]:
    """``<root>/<name>`` for each git root and each of *names*
    (``api_client._GIT_READ_ONLY_IN_THE_SANDBOX``), the ones git reads made
    to exist first: a read-only bind of a missing path binds nothing, and
    the command could then create it -- a ``config.worktree`` (read from
    every git directory) or the common directory's ``hooks/`` and ``info/``,
    which git outside the sandbox would act on. Empty, they change nothing
    git does. Never raises."""
    out = []
    for g in git_roots:
        for name in names:
            p = os.path.join(str(g), name)
            out.append(p)
            try:
                if name == "config.worktree" and not os.path.lexists(p):
                    open(p, "x").close()
                elif name in ("hooks", "info") and g == git_roots[-1]:
                    os.makedirs(p, exist_ok=True)
            except OSError:
                continue
    return out


_SLURM_CONTROLLERS: Optional[list[str]] = None


def _in_multi_node_allocation(env=None) -> bool:
    """Whether this process runs inside a SLURM allocation of more than one
    node: the one rule, ``delfin.inbound_guard.multi_node_allocation``."""
    from delfin.inbound_guard import multi_node_allocation
    return multi_node_allocation(env)


def _sandbox_network_args(perms=None, allow_slurm: bool = True) -> tuple[list[str], str]:
    """Helper flags for an isolated command's network, and the directory of
    the egress proxy's socket ("" without one).

    ``agent.sandbox_network.mode``: "proxy" (default) -- the command reaches
    the network only through the egress proxy, which decides per domain
    for the session ``perms`` belongs to (``EgressProxy.settle``), plus the
    direct TCP endpoints that are not HTTP (SLURM controller, git remotes
    over SSH, license servers); "none" -- no network; "open" --
    unrestricted, cloud metadata still refused.

    ``allow_slurm=False`` is the profile of a command the gate admitted
    without a question (``caged_unasked``). A job runs outside the cage,
    and an SSH remote or a license server is a door to another host's
    processes, so it gets NO direct TCP endpoint at all -- only HTTP(S)
    through the proxy. A configured "open" becomes "proxy" for it: a
    command nobody saw never gets an unrestricted network.

    Rejected: keeping the SSH git remotes for it. Whether a remote can
    start work (a forced command, a hook on the server) is not visible
    from here, so the conservative answer is none."""
    global _SLURM_CONTROLLERS
    from . import egress_proxy as _ep
    mode = _ep.network_mode()
    if not allow_slurm and mode == "open":
        mode = "proxy"
    args = ["--net", mode]
    if mode == "open" and _in_multi_node_allocation():
        # The job's ranks on the other nodes connect to this one: its binds
        # stay as asked. Everywhere else the socket guard binds every
        # internet socket to the loopback (socket_guard.Supervisor._bind).
        args += ["--inbound", "any"]
    proxy_dir = ""
    if mode == "proxy":
        try:
            proxy = _ep.get_proxy()
            args += ["--proxy-socket", proxy.socket_path,
                     "--proxy-token-file", proxy.token_file_for(perms)]
            proxy_dir = os.path.dirname(proxy.socket_path)
        except Exception:
            args = ["--net", "none"]
        if _SLURM_CONTROLLERS is None:
            try:
                _SLURM_CONTROLLERS = _ep.slurm_controllers()
            except Exception:
                _SLURM_CONTROLLERS = []
        direct: list[str] = []
        if allow_slurm:
            direct = list(_SLURM_CONTROLLERS)
            try:
                direct += _ep.direct_tcp_endpoints(getattr(perms, "workspace", None))
            except Exception:
                pass
        for hp in sorted(set(direct)):
            args += ["--allow-tcp", hp]
        # The listening sockets of the session's own background jobs: the
        # socket guard lets a direct loopback connect reach them, as it does
        # a server of the command's own tree (socket_guard.owns_loopback).
        try:
            from .bash_jobs import own_listening_sockets
            for inode in sorted(own_listening_sockets(
                    str(getattr(perms, "task_session_id", "") or ""))):
                args += ["--own-listener", inode]
        except Exception:
            pass
    return args, proxy_dir


def _agent_service_door() -> str:
    """The agent service's socket directory (``delfin-agent tui``): a window
    answers a session's approvals and sends it prompts through it, so a
    command must not reach it, like the tmux and screen sockets."""
    try:
        from .service import rundir as _rd
        return str(_rd.runtime_dir())
    except Exception:
        return os.path.join("/tmp", f"delfin-{os.getuid()}")


def _ctun_doors() -> list[str]:
    """cluster-tunnel's directories (``delfin.remote.state_dirs``): the
    control sockets of the logged-in cluster masters, through which a
    command would act on a cluster as the user without any login, and the
    config whose ssh options DELFIN's own process runs with."""
    try:
        from delfin.remote import state_dirs
        return state_dirs()
    except Exception:
        return []


def _session_doors() -> list[str]:
    """The sockets through which a command would reach the user's sessions:
    the same set the bubblewrap process cage masks."""
    uid = os.getuid()
    home = Path.home()
    doors = [f"/run/user/{uid}", "/run/screen", str(home / ".screen"),
             str(home / ".ssh"),
             os.path.join(os.environ.get("TMUX_TMPDIR") or "/tmp", f"tmux-{uid}"),
             "/var/run/docker.sock", "/run/docker.sock", "/tmp/.X11-unix",
             _agent_service_door(), *_ctun_doors()]
    agent = os.environ.get("SSH_AUTH_SOCK", "")
    if agent and os.path.basename(os.path.dirname(agent)).startswith("ssh-"):
        doors.append(os.path.dirname(agent))
    return doors


def _guard_without_cage(argv: list[str]) -> list[str]:
    """On a host without the bubblewrap cage, an attended command still
    cannot reach the user's terminal, SSH agent or session sockets, nor the
    cloud metadata address: the socket guard, with the filesystem and the
    network otherwise as they are."""
    if not argv or argv[0] != "/bin/bash":
        return argv                 # already guarded, or a refusal
    if sys.platform == "darwin":
        try:
            from . import seatbelt as _sb
            if _sb.available():
                return _sb.argv(argv, _sb.profile(restrict_files=False,
                                                  deny_sockets=_sb.session_doors()))
        except Exception:
            pass
        return argv
    try:
        from . import landlock_exec as _ll
        from . import socket_guard as _sg
        if not _sg.available():
            return argv
        wrapped = [sys.executable, "-I", str(Path(_ll.__file__).resolve()),
                   "--fs", "0", "--net", "open", "--allow-socket", "/"]
        for door in _session_doors():
            wrapped += ["--deny-socket", door]
        return wrapped + ["--"] + argv
    except Exception:
        return argv


def _tmp_binds_for_the_helper(helper_file, write_binds) -> list[str]:
    """``--ro-bind`` options for what the bubblewrap shell cage
    (``api_client._bash_isolation_argv``) needs under ``/tmp``, which it
    replaces with a fresh tmpfs: the DELFIN package the
    helper (``landlock_exec``) belongs to, this interpreter's prefix and
    ``sys.prefix``. A path outside ``/tmp`` is visible through the ``/``
    bind; one inside a writable root (``write_binds``) is visible through
    that root's bind, and binding it again read-only would take the
    write away from that part of the workspace.

    The whole package (``<root>/delfin``), not the helper's directory
    alone: a ``delfin-agent`` a command runs imports ``delfin`` from the
    same tree, and with only ``delfin/agent`` bound ``delfin`` became a
    namespace package holding that one directory -- every subcommand died
    at ``import delfin.common`` (measured in a real run, whose code copy
    lives under ``/tmp``). The package is code, bound read-only, and
    nothing beside it in the checkout comes with it."""
    from ..common.paths import is_within

    roots = []
    for r in write_binds:
        try:
            roots.append(os.path.realpath(str(r)))
        except (OSError, ValueError):
            continue
    out: list[str] = []
    for needed in dict.fromkeys((str(Path(helper_file).resolve().parent.parent),
                                 str(Path(sys.executable).resolve().parent.parent),
                                 str(Path(sys.prefix).resolve()))):
        if is_within(needed, "/tmp") and not any(is_within(needed, r) for r in roots):
            out += ["--ro-bind", needed, needed]
    return out


def _refusal_argv(reason: str) -> list[str]:
    """A command that only says why the real one was not run."""
    return ["/bin/sh", "-c", 'printf "%s\\n" "$1" >&2; exit 126', "refused",
            f"refused: {reason}. The command was not run."]


def _lab_read_only_paths() -> list[str]:
    """The configured lab's directory, for the cages that carve paths out.

    The lab directory holds the simulator's world (``sim_world.json``), the
    kernel's state, approvals and journal. Only the safety kernel, in the
    agent's own process, writes it; a command of the agent that writes it
    -- the simulator driver imported in a child process, or the world file
    edited -- would move a device with no kernel judging it (routes 7 and 8
    of docs/design/lab-control.md). bubblewrap and the container bind it
    read-only through ``approval_guard.answer_rooms``; Landlock and Seatbelt
    take it from here. Empty when no lab is configured: a Landlock
    carve-out takes new top-level files from the write root around it, a
    cost only an installation with a lab pays."""
    from delfin.lab import store as _lab_store
    if not _lab_store.lab_configured():
        return []
    return [os.path.realpath(str(_lab_store.lab_dir()))]


def _landlock_argv(plain: list[str], perms, extra_write=(), *,
                   strict: bool = False, git_reach=None) -> list[str]:
    """``plain`` under Landlock: writes only in the workspace roots, a
    private temp directory and /dev; the home credential locations
    unreadable. The helper refuses to run the command if the policy
    cannot be applied."""
    from . import landlock_exec as _ll
    try:
        roots = [str(Path(r).resolve()) for r in perms.all_workspace_roots()]
    except Exception:
        roots = [str(Path(getattr(perms, "workspace", ".")).resolve())]
    git_roots = _git_metadata_roots(getattr(perms, "workspace", "."))
    # A swarm member writes only its own part of the shared git directory
    # (``git_reach``, api_client._member_git_reach); its siblings' refs
    # cannot be held here.
    argv = [sys.executable, "-I", str(Path(_ll.__file__).resolve())]
    write_roots = (list(roots) + [str(Path(p).resolve()) for p in extra_write]
                   + (git_roots if git_reach is None else git_reach[0]))
    for r in write_roots:
        argv += ["--write", r]
    for h in _landlock_hide_paths(write_roots + [_private_tmp_dir()]):
        argv += ["--hide", h]
    # Bypass: the home credential stores, profiles and histories too. A
    # list that cannot be built (also when it could a moment ago, in
    # bypass_cage.unheld_by_layer) is the refusal with its one event: the
    # command does not start rather than start with them readable.
    from . import bypass_cage as _bypass_cage
    try:
        for h in _bypass_cage.landlock_hides(perms, write_roots):
            argv += ["--hide", h]
    except _bypass_cage.CageIncomplete as exc:
        return _refusal_argv(_bypass_cage.refusal(exc))
    # The lab directory stays readable and is not writable, also where it
    # lies inside a write root (a workspace holding $HOME).
    for p in _lab_read_only_paths():
        argv += ["--read-only", p]
    # git's hooks would run on the user's next git command. bubblewrap and
    # Seatbelt keep them readable-but-not-writable for free; Landlock cannot
    # carve a subpath out of a writable tree without also blocking the new
    # files git creates beside it (index.lock, config.lock), so on a
    # Landlock-only host the shell-command hook deny (_bash_denied_path) is
    # what stops a planted hook -- except for a swarm member, whose write
    # roots never include the common directory (``git_reach`` above). Its
    # own worktree git directory IS a write root (index.lock, HEAD.lock), so
    # its config.worktree cannot be held here either: the harness checks it
    # outside the cage at every tick (swarm.worktree_config), and the
    # per-command git_config_watch puts a new program key back.
    # strict: where not even a filter can keep the command from the user's
    # sessions (tmux, the SSH agent, systemd), a locked or forced isolation
    # refuses the command; an unattended run proceeds on Landlock alone.
    net_args, _proxy_dir = _sandbox_network_args(perms)
    argv += net_args
    # The session scratch dir: writable, and TMPDIR points at it (the
    # helper maps the in-cage path; it equals the host path here).
    # landlock_exec.main keeps the LAST --tmpdir (tmpdir = value, which it
    # also adds to the write roots), so there must be exactly ONE --tmpdir
    # and it must be the scratch dir; the private tmp dir stays a write
    # root of its own (--write) so its non-scratch uses still work, but is
    # no longer the TMPDIR target.
    try:
        scratch = _session_scratch_dir()
        argv += ["--write", scratch, "--tmpdir", scratch]
    except Exception:
        scratch = None
        # Keep the TMPDIR invariant when the scratch dir cannot be made:
        # exactly one --tmpdir, falling back to the private tmp dir (what
        # this argv had before the scratch work), so landlock_exec still
        # controls TMPDIR/TMP/TEMP for every program in the cage.
        argv += ["--tmpdir", _private_tmp_dir()]
    argv += ["--write", _private_tmp_dir(), "--strict",
             "1" if strict else "0", "--"]
    return argv + plain


_LANDLOCK_ANNOUNCED = False


def _announce_isolation_via_landlock(what: str) -> None:
    """Say once that filesystem isolation holds through Landlock."""
    global _LANDLOCK_ANNOUNCED
    if _LANDLOCK_ANNOUNCED:
        return
    _LANDLOCK_ANNOUNCED = True
    try:
        _record_security_event(
            "isolation", "bash",
            f"filesystem isolation active for this {what} through Landlock "
            "(bubblewrap cannot run here): writes only in the workspace, "
            "credential folders unreadable, no connection to the user's "
            "terminal, SSH agent or session sockets, network only through "
            "the egress proxy (agent.sandbox_network)", blocked=False)
    except Exception:
        pass


# -- the process cage --------------------------------------------------------
#
# Filesystem isolation decides what a command may WRITE. The process cage
# decides what it may LEAVE BEHIND, and it holds in every mode, "off"
# included: nothing an agent's command starts outlives the command (a
# background job: the kernel that started it), and the ways a process could
# be handed to something that outlives both are closed.
#
# * Its own PID namespace. When the command ends, the kernel kills every
#   process in the namespace -- `setsid`, `nohup`, `disown` and a double
#   fork all included, which the lifeline ledger cannot see.
# * --die-with-parent: the cage ends with the kernel or CLI that started it,
#   however that one ends.
# * --new-session: no controlling terminal, so nothing can be typed into the
#   terminal running delfin-voila (TIOCSTI).
# * The doors to long-lived servers outside are masked: the systemd user
#   manager and D-Bus (/run/user/<uid>: `systemd-run --user`), running tmux
#   and screen servers, the SSH directory (keys, and the control sockets a
#   dashboard transfer leaves open), the SSH agent, and cluster-tunnel's
#   directories (the control sockets of the logged-in cluster masters).
#   `crontab` and `at` cannot use their setuid helpers inside a user
#   namespace.
#
# Measured on a bwUniCluster login node, 2026-09-16: every escape above
# ended with the command; SLURM (sbatch/squeue) keeps working inside, so
# cluster jobs -- calculations, which end with their walltime -- are the one
# thing a command still hands on.
#
# DELFIN_PROCESS_CAGE=off in the environment of the process that runs the
# agent (the delfin-voila terminal) turns it off. A setting would be
# something an agent can write; that environment is not.

_PROCESS_CAGE_ENV = "DELFIN_PROCESS_CAGE"
_PROCESS_CAGE_FUNCTIONAL: Optional[bool] = None
_PROCESS_CAGE_GAP_ANNOUNCED = False
_PROCESS_CAGE_UNSET = ("SSH_AUTH_SOCK", "SSH_AGENT_PID", "TMUX", "TMUX_PANE",
                       "STY", "DBUS_SESSION_BUS_ADDRESS")


def _process_cage_functional() -> bool:
    """bwrap works here in the shape the cage uses. Probed once."""
    global _PROCESS_CAGE_FUNCTIONAL
    if _PROCESS_CAGE_FUNCTIONAL is not None:
        return _PROCESS_CAGE_FUNCTIONAL
    ok = False
    try:
        if shutil.which("bwrap"):
            r = subprocess.run(
                ["bwrap", "--dev-bind", "/", "/", "--proc", "/proc",
                 *_process_cage_options(), "true"],
                capture_output=True, timeout=10,
            )
            ok = r.returncode == 0
    except Exception:
        ok = False
    _PROCESS_CAGE_FUNCTIONAL = ok
    return ok


def _process_cage_enabled() -> bool:
    """The cage applies: not turned off, and bwrap works. Says once when it
    cannot, because then a command's processes can outlive it."""
    global _PROCESS_CAGE_GAP_ANNOUNCED
    if os.environ.get(_PROCESS_CAGE_ENV, "").strip().lower() == "off":
        return False
    if _process_cage_functional():
        return True
    if not _PROCESS_CAGE_GAP_ANNOUNCED:
        _PROCESS_CAGE_GAP_ANNOUNCED = True
        try:
            _record_security_event(
                "isolation", "bash",
                "the process cage is NOT active: bubblewrap is missing or "
                "its namespaces are refused here. A process a command starts "
                "detached (setsid, nohup, a double fork) can outlive the "
                "command; delfin-voila's lifeline and `delfin-agent stop-all` "
                "still end what they can find.",
                blocked=False,
            )
        except Exception:
            pass
    return False


def _process_cage_options() -> list[str]:
    """bwrap options for the cage, without the filesystem layout."""
    opts = ["--unshare-pid", "--new-session", "--die-with-parent"]
    home = Path.home()
    # One list of doors (``_session_doors``), the same one the socket guard
    # denies where there is no cage: a door missing here would be open on
    # exactly the host where the stronger cage is built. A directory is
    # covered by an empty tmpfs; a socket or other file (the Docker socket)
    # by /dev/null, which nothing can connect to.
    doors = _session_doors()
    never = {"/", "/tmp", "/run", str(home), str(home.resolve())}
    seen: set[str] = set()
    for door in doors:
        try:
            # bwrap cannot mount through a symlinked path; mask the real one.
            real = os.path.realpath(door)
        except OSError:
            continue
        if real in never or real in seen or not os.path.exists(real):
            continue
        seen.add(real)
        if os.path.isdir(real):
            opts += ["--tmpfs", real]
        else:
            opts += ["--ro-bind", "/dev/null", real]
    for var in _PROCESS_CAGE_UNSET:
        opts += ["--unsetenv", var]
    return opts


def _undo_store_binds(perms) -> list[str]:
    """bwrap options binding each root's undo store and overlay layers
    (``overlay_workspace.protected``) read-only, where they exist: what
    ``undo_changes`` restores from is out of reach of every command, run
    over the overlay or not. The trash's day folders are writable
    (``trash_paths.writable``). An error fails the cage's construction."""
    return _trash_paths.cage_binds(perms)


def _in_process_cage(argv: list[str], run_cwd, perms=None) -> list[str]:
    """``argv`` inside the process cage, with the filesystem as it is. Where
    bwrap cannot build the cage (not where the terminal turned it off), the
    socket guard keeps the session doors shut instead. With ``perms`` the
    undo store is bound read-only here too (``_undo_store_binds``)."""
    if not _process_cage_enabled():
        if os.environ.get(_PROCESS_CAGE_ENV, "").strip().lower() == "off":
            return argv
        return _guard_without_cage(argv)
    return ["bwrap", "--dev-bind", "/", "/", "--proc", "/proc",
            *(_undo_store_binds(perms) if perms is not None else ()),
            *_process_cage_options(),
            "--chdir", str(Path(run_cwd).resolve()), *argv]
