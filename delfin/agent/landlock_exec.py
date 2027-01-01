"""Run a command under a Landlock filesystem policy, then become it.

Filesystem isolation for the agent's shell uses bubblewrap where
unprivileged user namespaces work. Many hosts refuse those (HPC login
nodes, hardened distributions, CI runners) while their kernel has
Landlock (Linux 5.13+), which any process may apply to itself. This
helper is the second way to the same promise:

* writes only beneath the workspace roots, a private temp directory and
  ``/dev``;
* reads everywhere except the credential locations it is told to hide.

It is executed BY PATH with ``python -I`` in a fresh single-threaded
process, applies the policy to itself and ``exec``s the command, which
inherits the policy and cannot drop it. Standalone on purpose: no DELFIN
import, so nothing in the workspace or the environment can change what
runs before the policy holds. Any failure refuses the command (exit 126)
instead of running it unconfined. The one layer a run that is not
``--strict 1`` may go without is the Unix-socket filter on a platform for
which ``socket_guard`` has no filter program at all
(``_block_unix_sockets``); a filter that exists but cannot be installed
refuses the command.

    python -I landlock_exec.py --write DIR ... --hide PATH ... \
        [--tmpdir DIR] [--allow-socket DIR ...] [--strict 1] [--fs 0] \
        [--net open|proxy|none] [--proxy-socket PATH] [--allow-tcp IP:PORT ...] \
        [--deny-socket DIR ...] [--read-only PATH ...] [--read DIR ...] \
        [--proxy-token-file PATH] [--guard 0] [--netns 1] [--status-fd N] \
        [--own-listener INODE ...] [--inbound loopback|any] -- /bin/bash -c CMD

``--read-only`` (any number) keeps a path beneath a write root readable
but not writable. ``--read`` (any number) confines reading to beneath those
directories and the write roots; without it the command reads everywhere
except ``--hide``. ``--status-fd N`` names a pipe the caller reads after
the run: this helper writes ``started`` to it right before the command
replaces the child, or ``refused: ...`` when it does not run the command,
and closes it first, so the command can never write the first line. ``--proxy-token-file`` names the per-session proxy token
(default: ``token`` beside the proxy socket). ``--guard 0`` leaves out the
seccomp supervisor (a host without user notification, or a test of the
layers below it); ``--netns 1`` says the caller already put the command in
a network namespace of its own. ``--own-listener`` (any number) names a
listening socket of the session's own background jobs by inode: under the
socket guard the command may connect to it on the loopback directly, as it
may to a server its own process tree listens on
(``socket_guard.owns_loopback``). ``--inbound`` is what the socket guard
does with the command's binds: ``loopback`` (default) binds every internet
socket to the loopback, ``any`` binds as asked (an open network inside a
SLURM allocation of several nodes, where the job's other ranks connect).

Unix sockets are guarded too (``socket_guard``): the command reaches them
only beneath the write roots, the private temp directory and the cluster's
authentication and name services.
    python -I landlock_exec.py --probe
"""
from __future__ import annotations

import ctypes
import os
import stat
import sys

_SYS_CREATE_RULESET = 444
_SYS_ADD_RULE = 445
_SYS_RESTRICT_SELF = 446
_CREATE_RULESET_VERSION = 1
_RULE_PATH_BENEATH = 1
_PR_SET_NO_NEW_PRIVS = 38
_PR_SET_PDEATHSIG = 1

#: Set in the environment of a command the socket guard holds. A DELFIN
#: inside it (a workflow an agent's command starts) runs its programs
#: without a guard of its own (``delfin.inbound_guard``): the kernel takes
#: one notifying filter per process tree, and this one already holds them.
GUARD_MARKER = "DELFIN_INBOUND_GUARD"

_EXECUTE = 1 << 0
_WRITE_FILE = 1 << 1
_READ_FILE = 1 << 2
_READ_DIR = 1 << 3
_REMOVE_DIR = 1 << 4
_REMOVE_FILE = 1 << 5
_MAKE_CHAR = 1 << 6
_MAKE_DIR = 1 << 7
_MAKE_REG = 1 << 8
_MAKE_SOCK = 1 << 9
_MAKE_FIFO = 1 << 10
_MAKE_BLOCK = 1 << 11
_MAKE_SYM = 1 << 12
_REFER = 1 << 13
_TRUNCATE = 1 << 14

_READ = _READ_FILE | _READ_DIR
_FILE_RIGHTS = _EXECUTE | _WRITE_FILE | _READ_FILE | _TRUNCATE


class _RulesetAttr(ctypes.Structure):
    _fields_ = [("handled_access_fs", ctypes.c_uint64)]


class _PathBeneathAttr(ctypes.Structure):
    _pack_ = 1
    _fields_ = [("allowed_access", ctypes.c_uint64),
                ("parent_fd", ctypes.c_int32)]


class _NetRulesetAttr(ctypes.Structure):
    _fields_ = [("handled_access_fs", ctypes.c_uint64),
                ("handled_access_net", ctypes.c_uint64)]


class _NetPortAttr(ctypes.Structure):
    _pack_ = 1
    _fields_ = [("allowed_access", ctypes.c_uint64),
                ("port", ctypes.c_uint64)]


_RULE_NET_PORT = 2
_NET_CONNECT_TCP = 1 << 1


_libc = ctypes.CDLL(None, use_errno=True)
_libc.syscall.restype = ctypes.c_long


def abi_version() -> int:
    """The kernel's Landlock ABI version, or 0 where there is none."""
    try:
        v = _libc.syscall(ctypes.c_long(_SYS_CREATE_RULESET), None,
                          ctypes.c_size_t(0),
                          ctypes.c_uint32(_CREATE_RULESET_VERSION))
    except Exception:
        return 0
    return int(v) if v > 0 else 0


def _write_rights(abi: int) -> int:
    rights = (_WRITE_FILE | _REMOVE_DIR | _REMOVE_FILE | _MAKE_CHAR
              | _MAKE_DIR | _MAKE_REG | _MAKE_SOCK | _MAKE_FIFO
              | _MAKE_BLOCK | _MAKE_SYM)
    if abi >= 2:
        rights |= _REFER
    if abi >= 3:
        rights |= _TRUNCATE
    return rights


class _Refused(Exception):
    pass


def _add_rule(ruleset_fd: int, path: str, access: int) -> None:
    try:
        fd = os.open(path, os.O_PATH | os.O_CLOEXEC)
    except OSError:
        return                      # gone or unreadable: nothing to grant
    try:
        if not stat.S_ISDIR(os.fstat(fd).st_mode):
            access &= _FILE_RIGHTS
        if not access:
            return
        attr = _PathBeneathAttr(allowed_access=access, parent_fd=fd)
        rc = _libc.syscall(ctypes.c_long(_SYS_ADD_RULE),
                           ctypes.c_int(ruleset_fd),
                           ctypes.c_int(_RULE_PATH_BENEATH),
                           ctypes.byref(attr), ctypes.c_uint32(0))
        if rc != 0:
            raise _Refused(f"landlock_add_rule({path}) failed: "
                           f"{os.strerror(ctypes.get_errno())}")
    finally:
        os.close(fd)


def _grant_except(ruleset_fd: int, directory: str, hidden: list[str],
                  access: int, *, list_dirs: bool) -> None:
    """Grant ``access`` beneath ``directory`` except beneath ``hidden``.

    Landlock only allows, and a rule covers everything beneath its path,
    so a directory that holds a hidden path is granted entry by entry and
    only the branch towards the hidden path is walked. With ``list_dirs``
    the directories on that branch stay listable (``ls ~`` works); the
    hidden content still needs a right it does not get. Symlinks are not
    granted: access through one is judged at its target."""
    prefix = directory.rstrip("/") + "/"
    if not any(h == directory or h.startswith(prefix) for h in hidden):
        _add_rule(ruleset_fd, directory, access)
        return
    if directory in hidden:
        return
    if list_dirs:
        _add_rule(ruleset_fd, directory, _READ_DIR)
    try:
        entries = list(os.scandir(directory))
    except OSError:
        return
    for entry in entries:
        full = prefix + entry.name
        if full in hidden:
            continue
        try:
            if entry.is_symlink():
                continue
            if entry.is_dir(follow_symlinks=False):
                _grant_except(ruleset_fd, full, hidden, access,
                              list_dirs=list_dirs)
            else:
                _add_rule(ruleset_fd, full, access & _FILE_RIGHTS)
        except OSError:
            continue


def apply(write: list[str], hide: list[str], read_only: list[str] = (),
          read: list[str] | None = None) -> None:
    """Restrict this process. Raises ``_Refused`` when it cannot.

    ``read_only`` paths stay readable (from the top-level read grant) but are
    carved out of every write grant, so a directory inside a write root can
    be readable and executable without being writable -- git's ``hooks``.

    ``read``: None reads everywhere except ``hide``. A list confines
    reading to beneath those paths and the write paths (``hide`` still
    carved out); a path outside them answers EACCES. Execution is not
    handled, so a program anywhere still starts if its loader and
    libraries are beneath a read path."""
    abi = abi_version()
    if abi < 1:
        raise _Refused("Landlock is not available on this kernel")
    write_rights = _write_rights(abi)
    handled = _READ | write_rights
    attr = _RulesetAttr(handled_access_fs=handled)
    ruleset_fd = _libc.syscall(ctypes.c_long(_SYS_CREATE_RULESET),
                               ctypes.byref(attr),
                               ctypes.c_size_t(ctypes.sizeof(attr)),
                               ctypes.c_uint32(0))
    if ruleset_fd < 0:
        raise _Refused("landlock_create_ruleset failed: "
                       f"{os.strerror(ctypes.get_errno())}")
    try:
        hidden = sorted({os.path.realpath(h) for h in hide if h})
        no_write = sorted(set(hidden) | {os.path.realpath(r) for r in read_only if r})
        if read is None:
            _grant_except(ruleset_fd, "/", hidden, _READ, list_dirs=True)
        else:
            seen: set[str] = set()
            for path in list(read) + list(write):
                rp = os.path.realpath(path) if path else ""
                if rp and rp not in seen:
                    seen.add(rp)
                    _grant_except(ruleset_fd, rp, hidden, _READ,
                                  list_dirs=True)
        # Write roots get the write rights only; reading comes from the
        # walk above, so a hidden path inside a workspace stays hidden,
        # and it is not writable either. A read_only path is skipped by the
        # write walk but not by the read grant: readable, not writable.
        for path in write:
            if path:
                _grant_except(ruleset_fd, os.path.realpath(path), no_write,
                              write_rights, list_dirs=False)
        if _libc.prctl(_PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0) != 0:
            raise _Refused("prctl(PR_SET_NO_NEW_PRIVS) failed")
        rc = _libc.syscall(ctypes.c_long(_SYS_RESTRICT_SELF),
                           ctypes.c_int(ruleset_fd), ctypes.c_uint32(0))
        if rc != 0:
            raise _Refused("landlock_restrict_self failed: "
                           f"{os.strerror(ctypes.get_errno())}")
    finally:
        os.close(ruleset_fd)


def apply_tcp_connect(ports: list[int]) -> None:
    """Restrict this process's TCP connects to ``ports`` (Landlock ABI 4,
    Linux 6.7+). Port-level only: the kernel rule names no address, and
    UDP is not covered. Raises ``_Refused`` when it cannot."""
    if abi_version() < 4:
        raise _Refused("Landlock ABI 4 (TCP connect) is not available")
    attr = _NetRulesetAttr(handled_access_fs=0, handled_access_net=_NET_CONNECT_TCP)
    fd = _libc.syscall(ctypes.c_long(_SYS_CREATE_RULESET), ctypes.byref(attr),
                       ctypes.c_size_t(ctypes.sizeof(attr)), ctypes.c_uint32(0))
    if fd < 0:
        raise _Refused("landlock_create_ruleset (net) failed: "
                       f"{os.strerror(ctypes.get_errno())}")
    try:
        for port in sorted({int(p) for p in ports if 0 < int(p) < 65536}):
            rule = _NetPortAttr(allowed_access=_NET_CONNECT_TCP, port=port)
            if _libc.syscall(ctypes.c_long(_SYS_ADD_RULE), ctypes.c_int(fd),
                             ctypes.c_int(_RULE_NET_PORT), ctypes.byref(rule),
                             ctypes.c_uint32(0)) != 0:
                raise _Refused(f"landlock_add_rule(port {port}) failed: "
                               f"{os.strerror(ctypes.get_errno())}")
        if _libc.prctl(_PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0) != 0:
            raise _Refused("prctl(PR_SET_NO_NEW_PRIVS) failed")
        if _libc.syscall(ctypes.c_long(_SYS_RESTRICT_SELF), ctypes.c_int(fd),
                         ctypes.c_uint32(0)) != 0:
            raise _Refused("landlock_restrict_self (net) failed: "
                           f"{os.strerror(ctypes.get_errno())}")
    finally:
        os.close(fd)


def _load_socket_guard():
    """socket_guard.py beside this file, loaded by path: under ``python -I``
    the script's directory is not on sys.path, which is the point."""
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "socket_guard.py")
    spec = importlib.util.spec_from_file_location("_delfin_socket_guard", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _exit_code(status: int) -> int:
    code = os.waitstatus_to_exitcode(status)
    return 128 - code if code < 0 else code


class _Forwarder:
    """A loopback port inside the sandbox that leads to the egress proxy's
    Unix socket. Runs in the supervising process, outside the filter."""

    def __init__(self, unix_path: str):
        import socket as _socket
        self._socket = _socket
        self.unix_path = unix_path
        self.server = _socket.socket(_socket.AF_INET, _socket.SOCK_STREAM)
        self.server.bind(("127.0.0.1", 0))
        self.server.listen(64)
        self.port = self.server.getsockname()[1]

    def start(self) -> None:
        import threading
        threading.Thread(target=self._accept, daemon=True).start()

    def _accept(self) -> None:
        import threading
        while True:
            try:
                conn, _ = self.server.accept()
            except OSError:
                return
            threading.Thread(target=self._pipe, args=(conn,), daemon=True).start()

    def _pipe(self, conn) -> None:
        import select as _select
        up = self._socket.socket(self._socket.AF_UNIX, self._socket.SOCK_STREAM)
        try:
            up.connect(self.unix_path)
            pair = [conn, up]
            while True:
                readable, _, _ = _select.select(pair, [], [], 600)
                if not readable:
                    return
                for s in readable:
                    data = s.recv(65536)
                    if not data:
                        return
                    (up if s is conn else conn).sendall(data)
        except OSError:
            return
        finally:
            for s in (conn, up):
                try:
                    s.close()
                except OSError:
                    pass


# Package managers keep their cache under $HOME (~/.npm, ~/.cache/uv), which
# a caged command may not write: npm then fails before it fetches anything
# (measured 2026-10-19, "Log files were not written ... /home/.../.npm/_logs").
# Each gets a directory in the command's private temp dir instead. pip is
# not here: it warns and carries on without its cache. The same pairs are
# set by the bubblewrap and Seatbelt routes (api_client).
PACKAGE_CACHE_DIRS = (
    ("npm_config_cache", "npm-cache"),
    ("YARN_CACHE_FOLDER", "yarn-cache"),
    ("npm_config_store_dir", "pnpm-store"),
    ("UV_CACHE_DIR", "uv-cache"),
)

_PROXY_VARS = ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY")
_UNSET_VARS = ("no_proxy", "NO_PROXY", "all_proxy", "ALL_PROXY",
               "SSH_AUTH_SOCK", "SSH_AGENT_PID", "TMUX", "TMUX_PANE", "STY",
               "DBUS_SESSION_BUS_ADDRESS")

#: ``--status-fd``: a pipe the caller reads after the run. This helper
#: writes one line to it -- ``started`` right before the command replaces
#: the child, or ``refused: ...`` when it refuses to run the command -- and
#: closes it before the command exists. The command inherits no end of the
#: pipe and can only ever append after the first line, so the first line
#: is the helper's own: a command that prints ``refused:`` and exits 126
#: is a command that ran. -1: no such pipe.
_STATUS_FD = -1


def _status(line: str) -> None:
    """One line on the status pipe, when there is one. Never raises."""
    if _STATUS_FD < 0:
        return
    try:
        os.write(_STATUS_FD, (line.rstrip("\n") + "\n").encode("utf-8", "replace"))
    except OSError:
        pass


def _status_close() -> None:
    global _STATUS_FD
    if _STATUS_FD >= 0:
        try:
            os.close(_STATUS_FD)
        except OSError:
            pass
        _STATUS_FD = -1


def _refuse(message: str) -> int:
    """Say why the command was not run, on stderr and on the status pipe,
    and answer the exit code that means it (126)."""
    print(message, file=sys.stderr)
    _status(message.splitlines()[0] if message else "refused: the command was not run")
    return 126


def _block_unix_sockets(sg, strict: bool) -> None:
    """Refuse every Unix socket to this process and the command it becomes
    (the plain seccomp filter, for a run without the socket guard).

    Raises ``_Refused`` when the filter cannot be installed: the socket
    guard module did not load, or the kernel refused a filter this
    platform supports. Only a platform with no filter at all (an
    architecture or byte order ``socket_guard`` has no program for) lets a
    run that is not ``strict`` go on without it, on Landlock alone, as the
    confinement probe reports for such a host; a strict run refuses."""
    if sg is None:
        raise _Refused("the socket guard could not be loaded")
    if not sg.filter_supported():
        if strict:
            raise _Refused("no seccomp filter for this platform")
        return
    try:
        sg.install_block_unix_filter(block_inet_datagrams=False)
    except Exception as exc:
        raise _Refused(f"seccomp filter: {exc}") from exc


def _run_guarded(write: list[str], hide: list[str], allowed: list[str],
                 command: list[str], strict: bool, *, use_fs: bool = True,
                 net_mode: str = "open", proxy_socket: str = "",
                 allow_tcp: list[str] | None = None,
                 deny_socket: list[str] | None = None,
                 read_only: list[str] | None = None,
                 read: list[str] | None = None,
                 token_file: str = "", use_guard: bool = True,
                 netns: bool = False,
                 own_listeners: list[str] | None = None,
                 inbound: str = "loopback") -> int:
    """Apply the filesystem policy (unless ``use_fs`` is off, inside
    bubblewrap), the socket guard and the network mode, and run the command.

    With user notification the command runs as a child under a filter that
    hands every connect() to the supervisor in this process. Without it, a
    restricted network is held by one of two other layers: a network
    namespace the caller made (``netns``: bubblewrap --unshare-net, the
    forwarder inside it is the only way out) or Landlock's TCP connect
    restriction (ABI 4: only the forwarder's port and the ``allow_tcp``
    ports). Without any of them Unix sockets are refused outright and a
    strict run refuses the command."""
    allow_tcp = list(allow_tcp or [])
    restricted = net_mode in ("proxy", "none")
    try:
        sg = _load_socket_guard()
    except Exception:
        sg = None
    guard = use_guard and sg is not None and sg.available()
    held = restricted and not guard and (netns or abi_version() >= 4)
    forwarder = None
    env_updates: dict[str, str] = {}
    if net_mode == "proxy" and proxy_socket and (guard or held):
        try:
            token_path = token_file or os.path.join(os.path.dirname(proxy_socket), "token")
            with open(token_path, encoding="utf-8") as fh:
                token = fh.read().strip()
            forwarder = _Forwarder(proxy_socket)
            url = f"http://delfin:{token}@127.0.0.1:{forwarder.port}"
            env_updates = {k: url for k in _PROXY_VARS}
            allow_tcp.append(f"127.0.0.1:{forwarder.port}")
        except OSError as exc:
            if strict:
                return _refuse(f"refused: the sandbox's network proxy is not reachable "
                               f"({exc}); the command was not run.")
            forwarder = None
    if held:
        return _run_held(write, hide, read_only or [], command, strict,
                         use_fs=use_fs, forwarder=forwarder,
                         env_updates=env_updates, allow_tcp=allow_tcp,
                         netns=netns, sg=sg, read=read)
    if not guard:
        if restricted and strict:
            return _refuse("refused: this host cannot restrict the command's network "
                           "(no seccomp user notification); the command was not run.")
        try:
            if use_fs:
                apply(write, hide, read_only or [], read)
            elif _libc.prctl(_PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0) != 0:
                raise _Refused("prctl(PR_SET_NO_NEW_PRIVS) failed")
        except _Refused as exc:
            return _refuse(f"refused: filesystem isolation could not be applied ({exc}); "
                           "the command was not run.")
        try:
            _block_unix_sockets(sg, strict)
        except _Refused as exc:
            return _refuse("refused: the command could not be kept from the user's "
                           f"sessions ({exc}); the command was not run.")
        for key in _UNSET_VARS:
            os.environ.pop(key, None)
        _status("started")
        _status_close()
        try:
            os.execvp(command[0], command)
        except OSError as exc:
            print(f"landlock_exec: cannot run {command[0]}: {exc}", file=sys.stderr)
            return 127
        return 127

    import socket as _socket
    parent_end, child_end = _socket.socketpair()
    pid = os.fork()
    if pid == 0:                                    # the command
        parent_end.close()
        try:
            if forwarder is not None:
                forwarder.server.close()
            if use_fs:
                apply(write, hide, read_only or [], read)
            elif _libc.prctl(_PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0) != 0:
                raise _Refused("prctl(PR_SET_NO_NEW_PRIVS) failed")
            listener = sg.install_filter(block_inet_datagrams=restricted)
            # The listener stays in this process: the parent is told the
            # listener's fd NUMBER and fetches it with pidfd_getfd. A
            # send_fds handoff here would be a sendmsg notified to
            # nobody (the live-run deadlock on f4217992a).
            child_end.send(str(listener).encode())
            child_end.recv(1)                       # the parent's "go"
            child_end.close()
            for key in _UNSET_VARS:
                os.environ.pop(key, None)
            os.environ.update(env_updates)
            os.environ[GUARD_MARKER] = "held"
            # Without its supervisor the command can bind nothing and
            # connect nowhere; it ends with it rather than run on.
            _libc.prctl(_PR_SET_PDEATHSIG, 9, 0, 0, 0)
            if os.getppid() == 1:
                os._exit(126)
            _status("started")
            _status_close()
            os.execvp(command[0], command)
        except BaseException as exc:                # noqa: BLE001 - child must exit
            try:
                _status(f"refused: sandbox could not be applied ({exc})")
                os.write(2, f"refused: sandbox could not be applied ({exc}); "
                            "the command was not run.\n".encode())
            finally:
                os._exit(126)
    _status_close()
    child_end.close()
    # The child holds the listener and has reported its fd NUMBER over
    # the socketpair (a plain send, not a filtered syscall). The parent
    # fetches it with pidfd_getfd, serves, then tells the child to go.
    # Every failure path here ends the cage with an error -- the child
    # waits for its "go", so a silent fallthrough would deadlock.
    listener = -1
    go = False
    try:
        audit, _sc, _nc, _ns, _nu, nr_pidfd_open, nr_pidfd_getfd = sg._arch()
        number = parent_end.recv(16).decode().strip()
        if not number.isdigit():
            raise OSError(f"the child reported no listener number ({number!r})")
        pidfd = _libc.syscall(ctypes.c_long(nr_pidfd_open),
                              ctypes.c_int(pid), ctypes.c_uint(0))
        if pidfd < 0:
            raise OSError(f"pidfd_open failed ({ctypes.get_errno()})")
        try:
            listener = _libc.syscall(ctypes.c_long(nr_pidfd_getfd),
                                     ctypes.c_int(pidfd),
                                     ctypes.c_int(int(number)),
                                     ctypes.c_uint(0))
        finally:
            os.close(pidfd)
        if listener < 0:
            raise OSError(f"pidfd_getfd failed ({ctypes.get_errno()}) -- "
                          "check /proc/sys/kernel/yama/ptrace_scope")
        go = True
    except Exception as exc:
        # The status pipe is closed already; the child's own line stands.
        print(f"refused: the cage supervisor could not take over ({exc}); "
              "the command was not run.", file=sys.stderr)
        parent_end.close()
        _pid, status = os.waitpid(pid, 0)
        return _exit_code(status) if status else 126
    if go:
        parent_end.send(b"k")
    parent_end.close()
    try:
        _libc.prctl(4, 0, 0, 0, 0)                  # PR_SET_DUMPABLE: not readable
    except Exception:
        pass
    if forwarder is not None:
        forwarder.start()
    # A caller that stops "the process" it started (terminate(), a timeout)
    # reaches this supervisor: the signal goes on to the command, which
    # stops as it would have without the guard in between.
    import signal as _signal

    def _forward(signum, _frame):
        try:
            os.kill(pid, signum)
        except OSError:
            pass

    for _sig in (_signal.SIGTERM, _signal.SIGINT, _signal.SIGHUP):
        try:
            _signal.signal(_sig, _forward)
        except (OSError, ValueError):
            pass
    status = sg.Supervisor(listener, allowed, net_mode, allow_tcp,
                           denied=deny_socket or (),
                           own_listeners=own_listeners or (),
                           inbound=inbound).serve(pid)
    return _exit_code(status)


def _run_held(write, hide, read_only, command, strict, *, use_fs, forwarder,
              env_updates, allow_tcp, netns, sg, read=None) -> int:
    """The command as a child held by a namespace or Landlock TCP, with the
    forwarder (when there is one) served from this process."""
    ports = [int(hp.rpartition(":")[2]) for hp in allow_tcp
             if hp.rpartition(":")[2].isdigit()]
    pid = os.fork()
    if pid == 0:
        try:
            if forwarder is not None:
                forwarder.server.close()
            if use_fs:
                apply(write, hide, read_only, read)
            elif _libc.prctl(_PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0) != 0:
                raise _Refused("prctl(PR_SET_NO_NEW_PRIVS) failed")
            if not netns:
                apply_tcp_connect(ports)
                # Inside a namespace the mount namespace masks the session
                # doors; here nothing does, so Unix sockets are refused.
                _block_unix_sockets(sg, strict)
            for key in _UNSET_VARS:
                os.environ.pop(key, None)
            os.environ.update(env_updates)
            _status("started")
            _status_close()
            os.execvp(command[0], command)
        except BaseException as exc:                # noqa: BLE001 - child must exit
            try:
                _status(f"refused: sandbox could not be applied ({exc})")
                os.write(2, f"refused: sandbox could not be applied ({exc}); "
                            "the command was not run.\n".encode())
            finally:
                os._exit(126)
    _status_close()
    if forwarder is not None:
        forwarder.start()
    _pid, status = os.waitpid(pid, 0)
    return _exit_code(status)


OOM_SCORE_ADJ = 1000


def prefer_as_oom_victim(path: str = "/proc/self/oom_score_adj") -> bool:
    """Make this process, and the command it becomes, the first the kernel
    kills when memory runs out: before the agent that started it, and before
    anything else of anyone's on a shared host. Raising the value needs no
    privilege; where there is no such file (not Linux) nothing changes.

    A full test suite an agent ran outgrew its memory limit and the kill
    took the agent with it (2026-11-24); with this the command dies and the
    agent reads exit 137."""
    try:
        with open(path, "w") as fh:
            fh.write(str(OOM_SCORE_ADJ))
        return True
    except OSError:
        return False


def main(argv: list[str]) -> int:
    if argv[:1] == ["--probe"]:
        print(abi_version())
        return 0
    write: list[str] = []
    hide: list[str] = []
    allow_socket: list[str] = []
    allow_tcp: list[str] = []
    own_listeners: list[str] = []
    deny_socket: list[str] = []
    read_only: list[str] = []
    read: list[str] | None = None
    strict = False
    use_fs = True
    net_mode = "open"
    proxy_socket = ""
    token_file = ""
    use_guard = True
    netns = False
    inbound = "loopback"
    tmpdir = ""
    i = 0
    while i < len(argv) and argv[i] != "--":
        flag = argv[i]
        value = argv[i + 1] if i + 1 < len(argv) else ""
        if flag == "--write":
            write.append(value)
        elif flag == "--hide":
            hide.append(value)
        elif flag == "--tmpdir":
            tmpdir = value
        elif flag == "--allow-socket":
            allow_socket.append(value)
        elif flag == "--allow-tcp":
            allow_tcp.append(value)
        elif flag == "--deny-socket":
            deny_socket.append(value)
        elif flag == "--read-only":
            read_only.append(value)
        elif flag == "--read":
            read = (read or []) + [value]
        elif flag == "--strict":
            strict = value == "1"
        elif flag == "--fs":
            use_fs = value != "0"
        elif flag == "--net":
            net_mode = value if value in ("open", "proxy", "none") else "none"
        elif flag == "--proxy-socket":
            proxy_socket = value
        elif flag == "--proxy-token-file":
            token_file = value
        elif flag == "--guard":
            use_guard = value != "0"
        elif flag == "--netns":
            netns = value == "1"
        elif flag == "--own-listener":
            own_listeners.append(value)
        elif flag == "--inbound":
            inbound = "any" if value == "any" else "loopback"
        elif flag == "--status-fd":
            global _STATUS_FD
            _STATUS_FD = int(value) if value.isdigit() else -1
        else:
            return _refuse(f"landlock_exec: unknown option {flag}")
        i += 2
    command = argv[i + 1:]
    if not command:
        return _refuse("landlock_exec: no command")
    if tmpdir:
        write.append(tmpdir)
        for key in ("TMPDIR", "TMP", "TEMP"):
            os.environ[key] = tmpdir
        for key, sub in PACKAGE_CACHE_DIRS:
            os.environ[key] = os.path.join(tmpdir, sub)
    roots = [w for w in write if w]
    write.append("/dev")
    prefer_as_oom_victim()
    try:
        _sg = _load_socket_guard()
        sg_defaults = (list(_sg.DEFAULT_ALLOWED)
                       + list(_sg.name_lookup_sockets(bool(allow_tcp), net_mode)))
    except Exception:
        sg_defaults = []
    return _run_guarded(write, hide, sg_defaults + roots + allow_socket,
                        command, strict, use_fs=use_fs, net_mode=net_mode,
                        proxy_socket=proxy_socket, allow_tcp=allow_tcp,
                        deny_socket=deny_socket, read_only=read_only,
                        read=read, token_file=token_file,
                        use_guard=use_guard, netns=netns,
                        own_listeners=own_listeners, inbound=inbound)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
