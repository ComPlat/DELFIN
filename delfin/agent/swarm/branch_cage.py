"""Code from a member's branch runs here, in a cage, or it does not run.

The harness executes code a swarm member wrote: the land gate runs the
branch's test files (``land.check``, ``land.proof_refusal``) and the
real-run stage starts the branch's own DELFIN (``realrun``). Both did so
with a plain ``subprocess.run`` as the person's account -- outside every
cage, with the person's credentials readable at their absolute paths
(``~/.delfin/credentials.json``, ``~/.config/gh``), $HOME writable and the
network open. A test file is a program; whoever wrote the branch chose
what it does. This module is the one path through which the harness runs
such code, so that a new caller (a benchmark grader, a repository-wide
scanner run on a branch) inherits the cage by calling :func:`run`.

What the cage holds (bubblewrap, the mechanism DELFIN's other cages use;
the secret list and the hide list are ``sandbox``'s):

* filesystem -- ``/`` read-only; ``/tmp`` and ``/run`` fresh tmpfs (no
  agent, bus, tmux or docker socket of the host); every home directory of
  the account (``$HOME`` and the passwd entry's) a fresh tmpfs, remounted
  read-only. Bound back: the worktree and the caller's ``write`` dirs
  read-write; the interpreter's prefix, the ``PYTHONPATH`` and ``PATH``
  entries under a hidden home, the worktree's git metadata and the
  caller's ``read`` dirs read-only. The git ``config`` files are masked
  (a remote URL can carry a token), and every ``sandbox`` home secret and
  ``DELFIN_CAGE_HIDE`` / ``agent.swarm.branch_cage_hide`` path that a bind
  brings back is masked again after the binds.
* home -- a fresh directory (HOME and the XDG directories point there)
  holding a ``.gitconfig`` with a neutral identity and nothing else; the
  person's own git configuration names a credential helper.
* network -- a namespace of its own (loopback only, which reaches nothing
  on the host). A caller that names an ``endpoint`` gets a way to that one
  host and port and to nothing else: a proxy of the harness's
  (``egress_proxy.EgressProxy``, allowing exactly the endpoint) listens on
  a unix socket in a private directory bound read-only into the cage, and
  ``landlock_exec.py`` -- the sandbox helper DELFIN's other cages run,
  here with ``python -I`` from a copy beside that socket -- leads a
  loopback port inside the namespace to it and sets the proxy variables
  for the command. The namespace is not shared: a real run reaches its
  model endpoint through the forwarder, and a service on the host's
  loopback (a local model server, a message broker, a dashboard) is as
  unreachable as from the land gate. The provider key still travels in
  the command's environment: the branch's client pins its endpoint URL
  and the tunnel is TLS end to end, so the harness cannot put the key in
  on the way; with egress limited to the endpoint the key can only be
  spent at the provider, which a real run does anyway. ``network=True``
  shares the host's network for a caller that must have it and says so;
  no caller in the harness does.
* environment -- an allow-list (locale, PATH, the Python variables); a
  variable the caller adds is dropped when its name looks like a secret,
  unless it is handed in on purpose through ``grant``. Values never appear
  in the argv, which every local account can read.
* processes -- own PID, IPC, UTS and cgroup namespaces, a new session (no
  terminal to type into), the cage dies with the harness, and the whole
  process group ends with the command (``contained_run``).

It fails CLOSED: where bubblewrap is missing or cannot build this cage,
:class:`CageUnavailable` is raised and the caller refuses; nothing here
falls back to running the code uncaged. ``agent.swarm.branch_code`` can
only make it stricter: ``"refuse"`` refuses every execution of branch
code; any other value means the cage.
"""
from __future__ import annotations

import os
import pwd
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Callable, Iterable, Mapping, Optional, Sequence
from urllib.parse import urlsplit

#: Connections the endpoint forwarder serves at once; one above it is
#: answered 503 and closed. A branch can open the proxy's socket directly
#: (it is bound into the cage), so the number of harness threads it can
#: hold is this and not the number of connections it opens (measured
#: 2026-11-29: 4000 connections, 4005 harness threads, before this).
_MAX_CONNECTIONS = 48
#: Seconds a connection has to finish its request header; a trickled
#: header held a serving thread for as long as it trickled.
_HEADER_SECONDS = 10.0
_MAX_HEADER = 64 * 1024

#: Variables a caged command inherits from the harness, by exact name.
_KEEP_ENV = frozenset({
    "PATH", "LANG", "LANGUAGE", "TZ", "TERM", "COLUMNS", "LINES",
    "USER", "LOGNAME", "SHELL",
    "PYTHONPATH", "PYTHONHASHSEED", "PYTHONIOENCODING", "PYTHONUNBUFFERED",
    "PYTHONWARNINGS", "PYTHONDONTWRITEBYTECODE",
    "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS", "CONDA_PREFIX", "CONDA_DEFAULT_ENV",
    "SOURCE_DATE_EPOCH", "CI",
})
#: Name prefixes inherited the same way.
_KEEP_ENV_PREFIXES = ("LC_",)
#: Name prefixes never passed in, whoever adds them: forge and git
#: credentials, SSH agents, the session bus.
_NEVER_ENV_PREFIXES = ("GH_", "GITHUB_", "GIT_", "SSH_", "DBUS_", "XDG_RUNTIME")
#: Variables the outer wrapper may need (``systemd-run --user`` reaches the
#: user manager through them) and the cage removes before the command runs.
_OUTER_ONLY_ENV = ("XDG_RUNTIME_DIR", "DBUS_SESSION_BUS_ADDRESS")

#: Identity the fresh home's git configuration carries: tests that commit
#: in a scratch repository need one, and the person's own file is not
#: brought in (it names a credential helper).
_GITCONFIG = ("[user]\n\tname = DELFIN branch test\n"
              "\temail = branch-test@localhost.invalid\n"
              "[init]\n\tdefaultBranch = main\n")

_PROBE_OK: Optional[bool] = None
_PROBE_WHY = ""

#: The sandbox helper that forwards a loopback port inside the cage to the
#: endpoint proxy's socket: the harness's own copy, never the branch's.
_HELPER_SRC = Path(__file__).resolve().parents[1] / "landlock_exec.py"


class CageUnavailable(RuntimeError):
    """The cage cannot be built on this host, or policy refuses branch code.

    The message is one sentence a refusal can carry as it is."""


def _endpoint_address(url: str) -> tuple[str, int]:
    """``(host, port)`` of an endpoint URL; the port from the URL, else the
    scheme's. Raises ``CageUnavailable`` for anything but an http(s) URL
    with a host, because a forwarder to nowhere is not a forwarder."""
    parts = urlsplit(str(url or "").strip())
    try:
        port = parts.port
    except ValueError:
        port = None
        parts = parts._replace(scheme="")
    if parts.scheme not in ("http", "https") or not parts.hostname:
        raise CageUnavailable(f"the endpoint {str(url)[:80]!r} is not an http(s) URL "
                              "with a host; the code was not run")
    return parts.hostname, int(port or (443 if parts.scheme == "https" else 80))


def _public_connect(host: str, port: int, timeout: float):
    """The forwarder's one way out: ``web_tools._checked_create_connection``,
    which resolves ``host`` once and connects to a public address only --
    a loopback, private, link-local, multicast or CGNAT answer is refused
    (``OSError("refused: ...")``, which the proxy answers 403). Whatever
    the person's settings say about the host: an endpoint whose name is
    pointed at the host's loopback (DNS rebinding) must not become a door
    to the services there."""
    from delfin.agent.web_tools import _checked_create_connection
    return _checked_create_connection((host, port), timeout=timeout)


class _Buffered:
    """A socket whose first ``recv`` calls return bytes read already (the
    request header the forwarder read under its deadline); everything else
    is the socket's."""

    def __init__(self, sock, data: bytes) -> None:
        self._sock = sock
        self._data = data

    def recv(self, n: int, *a):
        # The whole buffer at once, whatever ``n``: the header reader takes
        # the request's first bytes after the header end as ``rest`` and
        # sends them on; bytes left here would never have been sent
        # (measured: a POST split so that its body stayed buffered).
        if self._data:
            out, self._data = self._data, b""
            return out
        return self._sock.recv(n, *a)

    def __getattr__(self, name):
        return getattr(self._sock, name)


def _endpoint_proxy(url: str, connector: Optional[Callable] = None,
                    hosts: Iterable = ()):
    """A proxy that lets a caged command reach ``url``'s host and port and
    refuses every other target, built on ``egress_proxy.EgressProxy`` (the
    socket, the token, the serving and the relay are its). Replaced: the
    decision (one host and port, nobody to ask), the way out
    (:func:`_public_connect`, or ``connector`` -- a test's stand-in), and
    the accepting (at most ``_MAX_CONNECTIONS`` at once, a header within
    ``_HEADER_SECONDS`` and ``_MAX_HEADER`` bytes, a malformed request
    answered 400 rather than left to a thread). Raises ``CageUnavailable``
    when it cannot be started, so the caller refuses instead of running
    without it.

    ``hosts`` are further ``(host, port)`` pairs an operator granted the
    run (``realrun`` grants): each reached by exact name and port, and by
    ``CONNECT`` only -- a TLS tunnel, never a plain-http request the
    forwarder would carry in the clear."""
    host, port = _endpoint_address(url)
    extra = {(str(h).lower(), int(p)) for h, p in hosts}
    try:
        from delfin.agent import egress_proxy as _ep
    except Exception as exc:
        raise CageUnavailable(f"the egress proxy cannot be imported ({type(exc).__name__}); "
                              "the code was not run")

    class _EndpointProxy(_ep.EgressProxy):
        """One ``(host, port)``: allowed; everything else: refused, with
        nobody to ask. No upload limit either way -- a chat request with
        a long context is an upload by size, and the endpoint is the one
        place the run is meant to send it."""

        def __init__(self) -> None:
            self._slots = threading.BoundedSemaphore(_MAX_CONNECTIONS)
            names = [host, *sorted({h for h, _ in extra})]
            super().__init__(allowed_domains=names,
                             allowed_ports=sorted({int(port), *(p for _, p in extra)}),
                             upload_ask_bytes=0, upload_domains=names,
                             connector=connector or _public_connect)
            self.endpoint = (host.lower(), int(port))
            self.granted = frozenset(extra)

        # -- accepting: bounded ------------------------------------------------
        def _accept_loop(self, server) -> None:
            while not self._closed:
                try:
                    conn, _ = server.accept()
                except OSError:
                    return
                if not self._slots.acquire(blocking=False):
                    try:
                        self._refuse(conn, 503, "too many connections to this run's "
                                                "forwarder; nothing else is served")
                    finally:
                        conn.close()
                    continue
                threading.Thread(target=self._serve_slot, args=(conn,), daemon=True).start()

        def _serve_slot(self, conn) -> None:
            try:
                self._serve(conn)
            except Exception as exc:   # never a thread traceback for a request
                try:
                    self._refuse(conn, 400, f"malformed request ({type(exc).__name__})")
                except Exception:
                    pass
            finally:
                try:
                    conn.close()
                except OSError:
                    pass
                self._slots.release()

        def _serve(self, conn) -> None:
            """The header under a deadline and a size, then the request
            line checked (three words; an http URL with a valid port, or a
            CONNECT target), then ``EgressProxy._serve`` on the bytes."""
            deadline = time.monotonic() + _HEADER_SECONDS
            data = b""
            while b"\r\n\r\n" not in data:
                left = deadline - time.monotonic()
                if left <= 0:
                    self._refuse(conn, 400, "request header not finished in time")
                    return
                conn.settimeout(min(left, 2.0))
                try:
                    chunk = conn.recv(4096)
                except socket.timeout:
                    continue
                if not chunk:
                    return
                data += chunk
                if len(data) > _MAX_HEADER:
                    self._refuse(conn, 400, "request header too large")
                    return
            parts = data.split(b"\r\n", 1)[0].decode("latin-1").split(" ")
            if len(parts) != 3:
                self._refuse(conn, 400, "malformed request line")
                return
            if parts[0].upper() != "CONNECT":
                try:
                    urlsplit(parts[1]).port
                except ValueError:
                    self._refuse(conn, 400, "invalid port in the request URL")
                    return
            super()._serve(_Buffered(conn, data))

        # -- the decision: one host and port -------------------------------------
        def decide(self, h, p, *, method="CONNECT", body_bytes=0, perms=None,
                   peer_pid=0):
            target = (str(h or "").lower(), int(p))
            if target == self.endpoint:
                return "allow", "", False
            if target in self.granted:
                if str(method or "").upper() == "CONNECT":
                    return "allow", "", False
                return "deny", (f"blocked: {h}:{p} is granted to this run over "
                                "https only; a plain-http request is refused"), False
            return "deny", (f"blocked: this real run reaches {host}:{port}"
                            + (" and the hosts its grant names" if self.granted else "")
                            + f" and nothing else; {h}:{p} is not one of them"), False

        def settle(self, h, p, *, method="CONNECT", body_bytes=0, perms=None,
                   peer_pid=0):
            verdict, why, _ = self.decide(h, p, method=method, body_bytes=body_bytes,
                                          perms=perms, peer_pid=peer_pid)
            return None if verdict == "allow" else why

        def known(self, h, perms=None):
            name = str(h or "").lower()
            return name == self.endpoint[0] or any(name == g for g, _ in self.granted)

        def upload_allowed(self, h):
            return self.known(h)

        def _payload_refusal(self, url, h, perms):
            return None

        def _refuse(self, conn, code: int, reason: str) -> None:
            """``EgressProxy._refuse`` knows 403 and 407 (it records the 403);
            every other code it labelled "Bad Gateway". The 400 and 503 this
            proxy answers carry their own phrase."""
            if code in (403, 407):
                return super()._refuse(conn, code, reason)
            from http import HTTPStatus
            try:
                phrase = HTTPStatus(code).phrase
            except ValueError:
                phrase = "Error"
            body = (reason + "\n").encode("utf-8", "replace")
            head = (f"HTTP/1.1 {code} {phrase}\r\nContent-Type: text/plain; charset=utf-8\r\n"
                    f"Content-Length: {len(body)}\r\nConnection: close\r\n\r\n").encode()
            try:
                conn.sendall(head + body)
            except OSError:
                pass

        def close(self) -> None:
            # The helper copy staged beside the socket goes with the directory.
            try:
                os.unlink(os.path.join(os.path.dirname(self.socket_path), "landlock_exec.py"))
            except OSError:
                pass
            super().close()

    try:
        return _EndpointProxy()
    except (OSError, ValueError) as exc:
        raise CageUnavailable(f"the forwarder to {host}:{port} could not start ({exc}); "
                              "the code was not run")


def _forwarded(cmd: Sequence[str], proxy, status_fd: int) -> list[str]:
    """``cmd`` under the sandbox helper, which serves a loopback port inside
    the cage's network namespace leading to ``proxy``'s socket and sets the
    proxy variables for the command (``--netns 1``: the namespace is the
    caller's; ``--fs 0 --guard 0``: the cage's own layers hold the files
    and the sockets; ``--strict 1``: an unreachable proxy refuses the
    command, exit 126; ``--status-fd``: the pipe the helper reports on,
    see :func:`run`). The helper is a copy of the harness's own beside
    the socket, run with ``python -I`` so that the branch's ``PYTHONPATH``
    cannot put a module in front of the standard library it uses."""
    d = os.path.dirname(proxy.socket_path)
    helper = os.path.join(d, "landlock_exec.py")
    try:
        shutil.copyfile(_HELPER_SRC, helper)
    except OSError as exc:
        raise CageUnavailable(f"the sandbox helper cannot be staged ({exc}); "
                              "the code was not run")
    return [sys.executable, "-I", helper, "--fs", "0", "--guard", "0", "--netns", "1",
            "--net", "proxy", "--strict", "1", "--proxy-socket", proxy.socket_path,
            "--proxy-token-file", proxy.token_file_for(None),
            "--status-fd", str(status_fd), "--", *cmd]


def remove_tree(path) -> None:
    """Remove a directory tree that branch code may have shaped, without
    recursing into it: ``rm -rf --one-file-system``, with ``shutil.rmtree``
    as the fallback where that ``rm`` is not available. Never raises.

    Why: ``shutil.rmtree(..., ignore_errors=True)`` ignores ``OSError``
    only; a tree nested a few thousand directories deep -- which a conftest
    can make in any directory the cage lets it write -- raised
    ``RecursionError`` out of the cleanup and with it out of the gate
    (measured 2026-11-29)."""
    p = str(path)
    if not p or p == "/" or not os.path.lexists(p):
        return
    if os.path.islink(p):
        # The path itself a link: the link goes, what it points to stays
        # (chmod -R and rm -rf would both follow a link named on the line).
        try:
            os.unlink(p)
        except OSError:
            pass
        return
    try:
        # A directory the run left without permissions (mode 000) cannot be
        # listed, so rm leaves it and the tree stays (measured: one such
        # directory per gate run). GNU chmod -R changes no link it meets
        # while recursing, so nothing outside the tree is touched.
        subprocess.run(["chmod", "-R", "u+rwx", "--", p],
                       stdin=subprocess.DEVNULL, capture_output=True, timeout=600)
        r = subprocess.run(["rm", "-rf", "--one-file-system", "--", p],
                           stdin=subprocess.DEVNULL, capture_output=True, timeout=600)
        if r.returncode == 0 and not os.path.lexists(p):
            return
    except Exception:
        pass

    def _retry(func, target, _exc):
        # The fallback where no GNU rm exists: give the owner the bits a
        # removal needs and try the one step again; never raise out.
        try:
            parent = os.path.dirname(target.rstrip("/")) or target
            for q in (parent, target):
                if not os.path.islink(q):
                    os.chmod(q, 0o700)
            func(target)
        except Exception:
            pass

    try:
        shutil.rmtree(p, onerror=_retry)
    except Exception:
        pass


def _settings() -> dict:
    try:
        from delfin.user_settings import load_settings
        return ((load_settings() or {}).get("agent") or {}).get("swarm") or {}
    except Exception:
        return {}


def policy() -> str:
    """``"refuse"`` when ``agent.swarm.branch_code`` says so, else ``"caged"``.

    Input: the person's settings. Only the stricter value is honoured: an
    ``"off"`` or ``"uncaged"`` there still means the cage, because the
    unattended path must not be one setting away from running a branch as
    the person."""
    value = str(_settings().get("branch_code") or "").strip().lower()
    return "refuse" if value == "refuse" else "caged"


def _bwrap() -> str:
    """The bubblewrap binary, or "" when the host has none."""
    return shutil.which("bwrap") or ""


def available() -> tuple[bool, str]:
    """Whether this cage can be built here: ``(ok, why not)``.

    Probes once per process with the namespace shape :func:`argv` uses (all
    namespaces unshared, read-only root, fresh /tmp); a host whose user
    namespaces are refused, or that has no bubblewrap, answers no. Never
    raises."""
    global _PROBE_OK, _PROBE_WHY
    exe = _bwrap()
    if not exe:
        return False, "bubblewrap (bwrap) is not installed on this host"
    if _PROBE_OK is None:
        try:
            r = subprocess.run(
                [exe, "--unshare-all", "--die-with-parent", "--new-session",
                 "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc",
                 "--tmpfs", "/tmp", "--", "true"],
                capture_output=True, text=True, timeout=20)
            _PROBE_OK = r.returncode == 0
            _PROBE_WHY = (r.stderr or "").strip().splitlines()[0][:200] if (
                r.returncode and (r.stderr or "").strip()) else ""
        except (OSError, subprocess.SubprocessError) as exc:
            # A slow start is not an answer: not cached, asked again next time.
            return False, f"bubblewrap did not start ({type(exc).__name__})"
    if not _PROBE_OK:
        return False, ("bubblewrap cannot build a namespace here"
                       + (f" ({_PROBE_WHY})" if _PROBE_WHY else
                          " (user namespaces refused)"))
    return True, ""


def _real(p) -> str:
    return os.path.realpath(os.path.expanduser(str(p)))


def _under(path: str, root: str) -> bool:
    root = root.rstrip("/") or "/"
    return path == root or path.startswith(root + "/")


def hidden_homes() -> list[str]:
    """The account's home directories the cage replaces: ``$HOME`` and the
    passwd entry's home, resolved, once each. Never ``/``."""
    out: list[str] = []
    cands = [str(Path.home())]
    try:
        cands.append(pwd.getpwuid(os.getuid()).pw_dir)
    except (KeyError, OSError):
        pass
    for c in cands:
        r = _real(c)
        if r != "/" and os.path.isdir(r) and r not in out:
            out.append(r)
    return out


def _git_metadata(worktree: str) -> list[str]:
    """The git directories ``worktree`` reads from, without running git:
    ``.git`` itself, or the gitdir a linked worktree's ``.git`` file names
    and its ``commondir``. Existing directories only, resolved."""
    out: list[str] = []
    dot = Path(worktree) / ".git"
    try:
        if dot.is_dir():
            out.append(_real(dot))
        elif dot.is_file():
            line = dot.read_text(errors="replace").strip()
            if line.startswith("gitdir:"):
                gd = Path(line[len("gitdir:"):].strip())
                if not gd.is_absolute():
                    gd = Path(worktree) / gd
                if gd.is_dir():
                    out.append(_real(gd))
                    common = gd / "commondir"
                    if common.is_file():
                        cd = Path(common.read_text().strip())
                        if not cd.is_absolute():
                            cd = gd / cd
                        if cd.is_dir():
                            out.append(_real(cd))
    except OSError:
        pass
    return list(dict.fromkeys(out))


#: The git configuration keys a caged command sees: those that say how to
#: read the repository, none that names a program, a remote or a credential.
_GIT_FORMAT_KEYS = frozenset({
    "core.repositoryformatversion", "core.bare", "core.filemode",
    "core.logallrefupdates", "core.ignorecase", "core.precomposeunicode",
    "core.symlinks", "core.autocrlf", "core.eol", "core.safecrlf",
})


def _format_keys(config_file: str) -> str:
    """The format keys of one git configuration file, as configuration text.

    Input: a repository's ``config`` or ``config.worktree``. Output: its
    ``_GIT_FORMAT_KEYS`` and ``extensions.*`` entries, nothing else; "" when
    git is missing or the file cannot be read. ``git config -f --no-includes`` reads
    the file only (no include is followed, no program named in it runs)."""
    exe = shutil.which("git")
    if not exe:
        return ""
    try:
        r = subprocess.run([exe, "config", "-f", config_file, "--no-includes", "--null", "--list"],
                           capture_output=True, text=True, timeout=20,
                           stdin=subprocess.DEVNULL,
                           env={"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
                                "GIT_CONFIG_NOSYSTEM": "1", "HOME": "/nonexistent"})
    except (OSError, subprocess.SubprocessError):
        return ""
    sections: dict[str, list[str]] = {}
    for item in (r.stdout or "").split("\0"):
        key, _, value = item.partition("\n")
        key = key.strip().lower()
        if key in _GIT_FORMAT_KEYS or (key.startswith("extensions.")
                                       and key.count(".") == 1):
            sec, _, name = key.partition(".")
            if value and not any(c in value for c in '\n"\\'):
                sections.setdefault(sec, []).append(f"\t{name} = {value}")
    return "".join(f"[{sec}]\n" + "\n".join(lines) + "\n"
                   for sec, lines in sections.items())


def _prefix_of(exe: str) -> list[str]:
    """The directories a program needs besides itself: its own directory and,
    for an interpreter in a conda environment or a venv, the environment's
    prefix (and a venv's base interpreter prefix)."""
    out: list[str] = []
    for p in dict.fromkeys([os.path.abspath(exe), _real(exe)]):
        d = os.path.dirname(p)
        out.append(d)
        prefix = os.path.dirname(d)
        if os.path.isdir(os.path.join(prefix, "conda-meta")):
            out.append(prefix)
        cfg = os.path.join(prefix, "pyvenv.cfg")
        if os.path.isfile(cfg):
            out.append(prefix)
            try:
                for line in Path(cfg).read_text().splitlines():
                    k, _, v = line.partition("=")
                    if k.strip() == "home" and v.strip():
                        out += _prefix_of(os.path.join(v.strip(), "python"))
            except OSError:
                pass
    return list(dict.fromkeys(out))


def _programs(cmd: Sequence[str], path: str) -> list[str]:
    """The executables ``cmd`` names: absolute paths that exist, and the
    first word looked up on ``path``."""
    out: list[str] = []
    for i, tok in enumerate(cmd):
        if os.path.isabs(tok) and os.path.isfile(tok) and os.access(tok, os.X_OK):
            out.append(tok)
        elif i == 0:
            found = shutil.which(tok, path=path)
            if found:
                out.append(found)
    return out


def scrub_env(extra: Optional[Mapping[str, str]] = None,
              grant: Optional[Mapping[str, str]] = None,
              base: Optional[Mapping[str, str]] = None) -> dict:
    """The environment a caged command gets.

    Input: ``base`` (default: the harness's own environment) filtered to the
    allow-list; ``extra`` added, minus every name that looks like a secret
    (``api_client``'s markers and names, ``GH_*``, ``GITHUB_*``, ``GIT_*``,
    ``SSH_*``); ``grant`` added unfiltered -- the one way a key reaches the
    command, so that doing it is visible at the call. Output: a new dict."""
    try:
        from delfin.agent.api_client import _SECRET_ENV_MARKERS, _SECRET_ENV_NAMES
    except Exception:  # the cage must not depend on the client importing
        _SECRET_ENV_MARKERS = ("_API_KEY", "_TOKEN", "_SECRET", "_PASSWORD",
                               "_CREDENTIALS", "_PRIVATE_KEY")
        _SECRET_ENV_NAMES = frozenset()

    def secret(name: str) -> bool:
        up = name.upper()
        return (name in _SECRET_ENV_NAMES or up.startswith(_NEVER_ENV_PREFIXES)
                or any(m in up for m in _SECRET_ENV_MARKERS))

    src = os.environ if base is None else base
    env = {k: v for k, v in src.items()
           if (k in _KEEP_ENV or k.startswith(_KEEP_ENV_PREFIXES)) and not secret(k)}
    for k, v in (extra or {}).items():
        if not secret(str(k)):
            env[str(k)] = str(v)
    for k, v in (grant or {}).items():
        env[str(k)] = str(v)
    env.setdefault("PATH", "/usr/bin:/bin")
    return env


def argv(cmd: Sequence[str], *, worktree, home: str, write: Iterable = (),
         read: Iterable = (), network: bool = False, cwd=None,
         env: Optional[Mapping[str, str]] = None, status_fd: int = -1) -> list[str]:
    """The bubblewrap argv that runs ``cmd`` in the cage (see the module).

    Input: the command; the member's ``worktree`` (read-write); the cage's
    ``home`` (read-write, made by the caller); further ``write`` and
    ``read`` directories; ``network`` (False: a namespace of its own);
    ``cwd`` inside a writable or readable bind (default: the worktree);
    ``env``, the environment the command will see (its PATH and PYTHONPATH
    entries are bound back read-only where a fresh mount hides them);
    ``status_fd``, a pipe the launcher (``_ANNOUNCE``, the harness
    interpreter under ``-I``) writes ``started`` to and closes right before
    it becomes the command (see :func:`run`; -1: none). Raises ``CageUnavailable``
    when a writable directory would re-expose a hidden home (a worktree at
    $HOME), or a path does not exist."""
    exe = _bwrap()
    if not exe:
        raise CageUnavailable("bubblewrap (bwrap) is not installed on this host")
    cmd = list(cmd)
    if status_fd >= 0:
        cmd = [sys.executable, "-I", "-c", _ANNOUNCE, str(int(status_fd)), *cmd]
    homes = hidden_homes()
    wt = _real(worktree)
    rw = [wt, _real(home)] + [_real(p) for p in write]
    for p in rw:
        if not os.path.isdir(p):
            raise CageUnavailable(f"the cage cannot bind {p}: it does not exist")
        if any(_under(h, p) for h in homes):
            raise CageUnavailable(
                f"the cage cannot make {p} writable: it holds the home directory")
    ro: list[str] = []
    ro += _git_metadata(wt)
    ro += [_real(p) for p in read]
    env = os.environ if env is None else env
    env_path = str(env.get("PATH") or "")
    for prog in _programs(cmd, env_path):
        ro += _prefix_of(prog)
    for entry in (str(env.get("PYTHONPATH") or "").split(os.pathsep)
                  + env_path.split(os.pathsep)):
        if entry and os.path.isabs(entry):
            ro.append(_real(entry))
            if os.path.basename(entry.rstrip("/")) == "bin":
                parent = os.path.dirname(_real(entry))
                if os.path.isdir(os.path.join(parent, "conda-meta")):
                    ro.append(parent)

    # Only what the fresh mounts hide needs binding back, and never a
    # directory that would bring a whole home back with it.
    def needed(p: str) -> bool:
        return (os.path.isdir(p) and not any(_under(h, p) for h in homes)
                and (any(_under(p, h) for h in homes) or _under(p, "/tmp")))

    binds: list[tuple[str, str]] = [(p, "--bind") for p in dict.fromkeys(rw)]
    named = {p for p, _ in binds}
    for p in dict.fromkeys(ro):
        if p not in named and needed(p):
            binds.append((p, "--ro-bind"))
            named.add(p)
    # bwrap binds recursively and in order: a shallow bind placed after a
    # deep one would cover it, so the shallow ones go first (stable sort).
    binds.sort(key=lambda b: b[0].rstrip("/").count("/"))

    args = [exe, "--unshare-all"]
    if network:
        args.append("--share-net")
    args += ["--die-with-parent", "--new-session",
             "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc",
             "--tmpfs", "/tmp", "--tmpfs", "/run"]
    if network:
        # The host's stub resolver configuration (/etc/resolv.conf points
        # into /run/systemd/resolve on systemd hosts). The two files only:
        # the directory also holds resolved's Varlink sockets.
        for name in ("resolv.conf", "stub-resolv.conf"):
            f = os.path.join("/run/systemd/resolve", name)
            if os.path.isfile(f):
                args += ["--ro-bind", f, f]
    for h in homes:
        if not _under(h, "/tmp"):
            args += ["--tmpfs", h]
        else:
            args += ["--dir", h]        # already behind the fresh /tmp
    for p, flag in binds:
        args += [flag, p, p]
    # The git configuration files, replaced by their format keys alone: a
    # remote URL or an http header can carry a token, and the rest names
    # programs. git refuses a device in their place, so the stand-in is a
    # regular file in the cage's home.
    for n, g in enumerate(_git_metadata(wt)):
        for name in ("config", "config.worktree"):
            f = os.path.join(g, name)
            if os.path.isfile(f):
                stand_in = os.path.join(_real(home), f".git-{name}-{n}")
                Path(stand_in).write_text(_format_keys(f))
                args += ["--ro-bind", stand_in, f]
    # Secrets a bind brought back, masked after every bind: the sandbox's
    # list for each home, the run's DELFIN_CAGE_HIDE and this setting's.
    masks: list[str] = []
    try:
        from delfin.agent import sandbox as _sb
        for h in homes:
            masks += _sb.home_secret_paths(Path(h))
        masks += _sb.run_hidden_paths()
    except Exception:
        pass
    masks += [_real(p) for p in (_settings().get("branch_cage_hide") or [])
              if str(p).strip()]
    bound = [p for p, _ in binds]
    for m in dict.fromkeys(masks):
        if not any(_under(m, b) for b in bound):
            continue
        if os.path.isdir(m):
            args += ["--tmpfs", m]
        elif os.path.isfile(m):
            args += ["--ro-bind", "/dev/null", m]
    for h in homes:
        if not _under(h, "/tmp"):
            args += ["--remount-ro", h]
    for var in _OUTER_ONLY_ENV:
        args += ["--unsetenv", var]
    # The command runs under a shell that waits for it (two statements, so
    # the shell does not exec the last one): in the PID namespace bwrap's
    # init is PID 1, and a command whose parent is PID 1 looks orphaned to
    # code that walks its ancestry (measured: a stop_all test failed caged
    # and passed uncaged until this).
    args += ["--chdir", _real(cwd or wt), "--",
             "/bin/sh", "-c", '"$@"; exit $?', "branch-code", *cmd]
    return args


#: The launcher that announces the command on the status pipe and becomes
#: it: ``python -I -c _ANNOUNCE <fd> <cmd...>``. It closes the pipe before
#: the exec, so the command inherits no end of it; a shell could not (dash
#: redirects one-digit descriptors only, and ``echo >/dev/fd/N`` left N
#: open in the command). Written before the command exists: the command can
#: append to the pipe through /proc, never write its first line.
_ANNOUNCE = ("import os, sys\n"
             "fd = int(sys.argv[1])\n"
             "os.write(fd, b'started\\n')\n"
             "os.close(fd)\n"
             "os.execvp(sys.argv[2], sys.argv[2:])\n")


def run(cmd: Sequence[str], *, worktree, write: Iterable = (), read: Iterable = (),
        env: Optional[Mapping[str, str]] = None,
        grant: Optional[Mapping[str, str]] = None,
        base_env: Optional[Mapping[str, str]] = None,
        home=None, network: bool = False, endpoint: str = "", cwd=None,
        hosts: Iterable = (),
        timeout: Optional[float] = None,
        wrap: Optional[Callable[[list], list]] = None,
        outer_env: Optional[Mapping[str, str]] = None) -> subprocess.CompletedProcess:
    """Run branch code ``cmd`` in the cage; the harness's only way to do so.

    Input: ``cmd`` an argv list; ``worktree`` the member's tree; ``write``
    and ``read`` further directories; ``env`` extra variables (filtered,
    see :func:`scrub_env`), ``grant`` variables handed in on purpose,
    ``base_env`` the environment to filter instead of the harness's own;
    ``home`` a directory to use as HOME (default: a fresh one, removed
    afterwards); ``endpoint`` an http(s) URL whose host and port are the
    one place the command may reach, through the forwarder (see the
    module); ``hosts`` further ``(host, port)`` pairs the same forwarder
    lets through over ``CONNECT`` only (an operator's real-run grant; only
    together with ``endpoint``); ``network`` to share the host's network instead (never
    together with ``endpoint``); ``wrap`` a function that puts an outer
    wrapper around the finished argv (a ``systemd-run --scope``), whose
    own variables ``outer_env`` reach only it. Output: the
    ``CompletedProcess`` with text output, as
    ``subprocess.run(capture_output=True, text=True)`` gives it; raises
    ``subprocess.TimeoutExpired`` after ending the whole group.

    Raises ``CageUnavailable`` -- and runs nothing -- when policy refuses
    branch code, when bubblewrap cannot build the cage here, when the
    forwarder to ``endpoint`` cannot be started or refuses, or when the
    cage fails before the command (bwrap's setup): the caller refuses with
    that sentence. There is no uncaged fallback.

    Whether the command ran is read from a status pipe, not from the
    output: the launcher (or, with ``endpoint``, the sandbox helper)
    writes ``started`` to it and closes it right before the command, so
    the command inherits no end of it; the helper writes
    ``refused: ...`` when it does not run the command, and nothing is
    written when bwrap fails first. The command inherits no end of the
    pipe; what it can reach through ``/proc`` of the processes above it
    only appends after that first line. A command that prints ``bwrap:``
    or ``refused:`` and exits 126 is therefore a command that ran, and its
    exit code is returned as it is (measured 2026-11-29: before this, such
    a command turned a run into "not started")."""
    if network and endpoint:
        raise ValueError("network=True and endpoint= contradict each other")
    hosts = [(str(h), int(p)) for h, p in hosts]
    if hosts and not endpoint:
        raise ValueError("hosts= widens the endpoint's forwarder and needs endpoint=")
    if policy() == "refuse":
        raise CageUnavailable("agent.swarm.branch_code is \"refuse\": no code "
                              "from a member's branch is run on this host")
    ok, why = available()
    if not ok:
        raise CageUnavailable(f"the cage for branch code cannot be built: {why}; "
                              "the code was not run")
    made = None
    proxy = None
    status_r, status_w = os.pipe()
    if home is None:
        made = tempfile.mkdtemp(prefix="delfin-branch-home-")
        home = made
    try:
        home = _real(home)
        if made:
            # Only in a home this call made: a caller's home is the caller's.
            (Path(home) / ".gitconfig").write_text(_GITCONFIG)
        announce = status_w
        if endpoint:
            proxy = (_endpoint_proxy(endpoint, hosts=hosts) if hosts
                     else _endpoint_proxy(endpoint))
            cmd = _forwarded(cmd, proxy, status_w)
            read = [*read, os.path.dirname(proxy.socket_path)]
            announce = -1           # the helper reports, not the shell
        full_env = scrub_env(env, grant, base_env)
        full_env.update({"HOME": home, "TMPDIR": "/tmp", "TMP": "/tmp", "TEMP": "/tmp",
                         "XDG_CONFIG_HOME": os.path.join(home, ".config"),
                         "XDG_CACHE_HOME": os.path.join(home, ".cache"),
                         "XDG_DATA_HOME": os.path.join(home, ".local", "share"),
                         "XDG_STATE_HOME": os.path.join(home, ".local", "state")})
        cage = argv(cmd, worktree=worktree, home=home, write=write, read=read,
                    network=network, cwd=cwd, env=full_env, status_fd=announce)
        full = list(wrap(cage)) if wrap is not None else cage
        popen_env = dict(full_env)
        for k in _OUTER_ONLY_ENV:
            if outer_env and outer_env.get(k):
                popen_env[k] = str(outer_env[k])
        from delfin.agent import contained_run
        r = contained_run.run(full, cwd="/", env=popen_env, timeout=timeout,
                              pass_fds=[status_w])
        os.close(status_w)
        status_w = -1
        first = _first_line(status_r)
        if first == "started":
            return r
        err = ((r.stderr or "").strip().splitlines() or [""])[0][:200]
        if first.startswith("refused:"):
            raise CageUnavailable("the forwarder to the endpoint refused to start: "
                                  + first[:200] + "; the code was not run")
        raise CageUnavailable("the cage for branch code did not start"
                              + (f" ({err})" if err else "") + "; the code was not run")
    finally:
        for fd in (status_r, status_w):
            if fd >= 0:
                try:
                    os.close(fd)
                except OSError:
                    pass
        if proxy is not None:
            proxy.close()
        if made:
            remove_tree(made)


def _first_line(fd: int) -> str:
    """The first line on a pipe whose writers have all exited: read to the
    end (bounded; the writers are gone, so this returns), the first line
    decoded. "" when nothing was written."""
    chunks: list[bytes] = []
    total = 0
    try:
        while total < 1 << 20:
            b = os.read(fd, 65536)
            if not b:
                break
            chunks.append(b)
            total += len(b)
    except OSError:
        pass
    return b"".join(chunks).split(b"\n", 1)[0].decode("utf-8", "replace").strip()
