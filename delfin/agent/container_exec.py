"""The agent's shell command inside a container (``agent.bash_isolation = "container"``).

Settings (user file only; the agent's write gates refuse it and no tool
changes it):

``agent.bash_isolation = "container"``
    selects this backend for ``bash``, ``bash_background`` and
    ``run_tests`` (all three build their argv through
    ``api_client._bash_isolation_argv``).
``agent.container.runtime``
    ``auto`` (default) | ``apptainer`` | ``singularity`` | ``podman`` |
    ``docker``. ``auto`` takes the first of ``RUNTIMES`` that is installed
    and has the image. A named runtime is never swapped for another.
``agent.container.image``
    OCI runtimes: an image reference present locally (never pulled at run
    time, ``--pull=never``); default ``DEFAULT_OCI_IMAGE``, python:3.11-slim
    pinned by digest (a copy pulled by tag is a different reference and is
    not used; the notice says what to pull). Apptainer: a
    ``.sif`` file or sandbox directory, or a URI (``docker://...``) the
    runtime resolves itself; default ``default_sif()``.

Output: ``session_argv(cmd, run_cwd, perms, extra_write) -> list | None``.
A list is the full argv: the session's writable roots (workspace roots,
``extra_write``, the git metadata directories) bound read-write; read-only
and confirm-write roots, git hooks and approval answer rooms bound
read-only; credential directories of ``sandbox._HOME_SECRET_DIRS`` that lie
inside a bound root covered by an empty read-only directory, credential
files by ``/dev/null``; nothing else of the host's filesystem. Network
none, unless ``agent.sandbox_network.mode`` is ``open``. The user's uid
(Apptainer by default, Podman ``--userns=keep-id``, Docker ``--user``),
no capabilities, no-new-privileges, a read-only root filesystem (OCI
``--read-only``; a SIF image is read-only by construction).

A path the runtime's mount syntax would split (Apptainer: ',' ':' '\\';
Docker/Podman: ':'; any control character), or an image reference
starting with '-', gives a refusal argv that names the path and the fix.

``None`` means no container can run (no runtime, no image, unknown
runtime name): the caller falls back to bubblewrap/Landlock/Seatbelt and
a notice is recorded once. It is never an open shell and never a broken
run.

Rejected alternatives:
- the egress proxy inside the container. The proxy is a Unix socket and
  the existing forwarder runs in the supervising process's network
  namespace; a container with its own namespace would need a forwarder
  inside the image. ``proxy`` therefore means network none here, and the
  notice says so.
- wrapping the runtime in the bubblewrap process cage: a runtime needs
  user namespaces of its own and does not start inside the cage.
- pulling a missing image on first use: a first command would wait for a
  download of unknown size, from a registry the network policy may not
  allow. The image is a setup step the user does once.

Cost: one ``shutil.which`` per runtime and, for an OCI runtime, one
``<runtime> image inspect`` per process (cached); nothing for a session
whose setting is not ``container``.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

RUNTIMES = ("apptainer", "singularity", "podman", "docker")
_APPTAINER = ("apptainer", "singularity")
#: python:3.11-slim by the digest of its image index, read from the registry
#: 2026-10-16. A tag is a pointer the registry can move; a digest names the
#: bytes. Digest only, without the tag: Docker, Podman and Apptainer all
#: accept repository@sha256, and they do not treat tag@digest alike.
#: Dependabot proposes updates through .github/ci/agent-container/Dockerfile,
#: whose digest a test holds equal to this one.
DEFAULT_OCI_IMAGE = "docker.io/library/python@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce"
_SIF_SOURCE = "docker://" + DEFAULT_OCI_IMAGE


def default_sif() -> Path:
    """Where the Apptainer image is looked for when none is configured."""
    return Path.home() / ".local" / "share" / "delfin" / "containers" / "python_3.11-slim.sif"


@dataclass(frozen=True)
class Choice:
    runtime: str        # "" when no container can run
    binary: str
    image: str
    reason: str         # why not, when runtime is ""


_CHOICE: Choice | None = None
#: The settings file ``_CHOICE`` was derived from. The cache is per process and
#: the setting it is derived from can change WITHIN one process: a public-issue
#: attempt names its own settings file (``ATTEMPT_SETTINGS_ENV``), and two
#: attempts run back to back in one process name two files with two images. A
#: bare ``_CHOICE`` therefore answered the second attempt with the first
#: attempt's image. Keyed, the cached choice is only reused while the file it
#: came from is still the file in force.
_CHOICE_KEY: str = ""
_ANNOUNCED: set[str] = set()
_EMPTY_DIR: str = ""

#: Names a settings file that belongs to the WORK rather than to the person
#: running it: ``bench public-issue run`` exports it as
#: ``<attempt home>/.delfin_settings.json``, which the instance's setup script
#: writes, and it is read INSTEAD OF the operator's file.
#:
#: Read here, and not only by the setup script, because ``agent.container`` has
#: one reader in the product -- :func:`_settings` below -- and it was reading
#: the operator's file. The settings the setup script wrote were therefore never
#: opened by the engine that ran the attempt (measured 2026-12-04: probe1 got
#: mode "auto", argv ``bwrap --ro-bind / / ...``, the image nowhere in it).
#: ``agent.bash_isolation`` has its own reader in the bash gate, which cannot be
#: changed from here; ``cli_bench_public`` sets that half through the product's
#: ``set_bash_isolation_override`` for the length of an attempt.
ATTEMPT_SETTINGS_ENV = "DELFIN_ATTEMPT_SETTINGS"


def attempt_settings_path() -> Path | None:
    """The attempt's own settings file, or None outside an attempt.

    A variable naming a file that does not exist is the same as no variable:
    a run that configured nothing must not be told it is configured.
    """
    raw = str(os.environ.get(ATTEMPT_SETTINGS_ENV, "") or "").strip()
    if not raw:
        return None
    try:
        path = Path(raw).expanduser()
        return path if path.is_file() else None
    except (OSError, ValueError):
        return None


def _settings_key() -> str:
    """Which settings file the next ``_settings()`` answer comes from."""
    attempt = attempt_settings_path()
    return str(attempt) if attempt is not None else ""


def reset() -> None:
    """Forget the cached choice and the once-per-process notices."""
    global _CHOICE, _CHOICE_KEY
    _CHOICE = None
    _CHOICE_KEY = ""
    _ANNOUNCED.clear()


def _attempt_settings() -> dict:
    """The ``agent`` block of the attempt's own settings file, or ``{}``.

    Read as a REPLACEMENT for the operator's file, not a layer over it: during
    an attempt the file the setup script wrote is the whole statement of how
    this work runs, and the operator's isolation choice is none of the
    attempt's business. A malformed or unreadable file is ``{}`` rather than an
    exception -- a bash command must not fail because a settings file is
    broken, and the caller that wrote it (the setup script) is the one that
    reports it.
    """
    path = attempt_settings_path()
    if path is None:
        return {}
    try:
        import json
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    agent = raw.get("agent") if isinstance(raw, dict) else None
    return dict(agent) if isinstance(agent, dict) else {}


def _settings() -> dict:
    agent = _attempt_settings()
    if "container" in agent:
        cfg = agent.get("container") or {}
        return dict(cfg) if isinstance(cfg, dict) else {}
    if attempt_settings_path() is not None:
        # The attempt named a file and that file says nothing about containers:
        # the answer is the default, never the operator's image.
        return {}
    try:
        from delfin.user_settings import load_settings
        cfg = ((load_settings() or {}).get("agent") or {}).get("container") or {}
        return dict(cfg) if isinstance(cfg, dict) else {}
    except Exception:
        return {}


def _configured_mode() -> str:
    """The isolation mode in force: the per-process override, else the setting."""
    try:
        from . import api_client as ac
        if ac._BASH_ISOLATION_OVERRIDE:
            return ac._BASH_ISOLATION_OVERRIDE.strip().lower()
    except Exception:
        pass
    agent = _attempt_settings()
    if attempt_settings_path() is not None:
        # The attempt's own file is the whole answer, as in `_settings`.
        return str(agent.get("bash_isolation", "auto") or "auto").strip().lower()
    try:
        from delfin.user_settings import load_settings
        return str(((load_settings() or {}).get("agent") or {})
                   .get("bash_isolation", "auto") or "auto").strip().lower()
    except Exception:
        return "auto"


def _image_present(runtime: str, binary: str, image: str) -> bool:
    if runtime in _APPTAINER:
        if "://" in image:
            return True
        return Path(image).expanduser().exists()
    try:
        done = subprocess.run([binary, "image", "inspect", image],
                              capture_output=True, timeout=20)
        return done.returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


def _missing_image_reason(runtime: str, image: str) -> str:
    if runtime in _APPTAINER:
        return (f"the image {image} is not a .sif file on this host (build it "
                f"once: {runtime} pull {image} {_SIF_SOURCE})")
    return (f"the image {image} is not present for {runtime}, or its daemon "
            f"does not answer (pull it once: {runtime} pull {image})")


def choose() -> Choice:
    """The runtime and image a command would use, cached per process."""
    global _CHOICE, _CHOICE_KEY
    key = _settings_key()
    if _CHOICE is not None and _CHOICE_KEY == key:
        return _CHOICE
    # A different settings file than the cached one: the cached answer
    # describes someone else's configuration. Recomputed, and the
    # once-per-process notices go with it -- `_ANNOUNCED` suppresses the
    # "container isolation was requested but ..." line so a session says it
    # once, and a second attempt's fallback would otherwise be silent.
    if _CHOICE is not None:
        _ANNOUNCED.clear()
    _CHOICE_KEY = key
    cfg = _settings()
    pref = str(cfg.get("runtime") or "auto").strip().lower()
    if pref != "auto" and pref not in RUNTIMES:
        _CHOICE = Choice("", "", "", f"agent.container.runtime {pref!r} is not "
                         f"one of auto, {', '.join(RUNTIMES)}")
        return _CHOICE
    names = RUNTIMES if pref == "auto" else (pref,)
    found = [(n, shutil.which(n)) for n in names]
    found = [(n, b) for n, b in found if b]
    if not found:
        what = ", ".join(names)
        _CHOICE = Choice("", "", "", f"no container runtime ({what}) is installed")
        return _CHOICE
    configured = str(cfg.get("image") or "").strip()
    first_reason = ""
    for name, binary in found:
        image = configured or (str(default_sif()) if name in _APPTAINER
                               else DEFAULT_OCI_IMAGE)
        if _image_present(name, binary, image):
            _CHOICE = Choice(name, binary, image, "")
            return _CHOICE
        first_reason = first_reason or _missing_image_reason(name, image)
    _CHOICE = Choice("", "", "", first_reason)
    return _CHOICE


def _empty_dir() -> str:
    """An empty, read-only-mounted source that covers a secret directory."""
    global _EMPTY_DIR
    if not _EMPTY_DIR or not os.path.isdir(_EMPTY_DIR):
        _EMPTY_DIR = tempfile.mkdtemp(prefix="delfin-empty-")
        os.chmod(_EMPTY_DIR, 0o500)
    return _EMPTY_DIR


class UnsafeMountPath(ValueError):
    """A path that the runtime's mount syntax cannot carry as one mount."""


#: Characters a path may not hold in a mount spec, per runtime family.
#: Apptainer's ``--bind`` is a comma-separated list of ``src:dst:opts``
#: with backslash escapes; ``-v`` of Docker and Podman splits on ':' only.
_APPTAINER_SPEC_CHARS = frozenset(",:\\")
_OCI_SPEC_CHARS = frozenset(":")


def _check_mount_path(runtime: str, path: str) -> str:
    """``path`` unchanged, or ``UnsafeMountPath`` naming the character."""
    forbidden = _APPTAINER_SPEC_CHARS if runtime in _APPTAINER else _OCI_SPEC_CHARS
    for ch in path:
        if ch in forbidden or ord(ch) < 0x20 or ord(ch) == 0x7f:
            raise UnsafeMountPath(
                f"the path {path!r} contains {ch!r}, which the {runtime} "
                "mount syntax reads as a separator, so it cannot be mounted "
                "as one path")
    return path


def build_argv(runtime: str, binary: str, image: str, command: list[str], *,
               cwd: str, write_roots, read_roots, mask_dirs=(), mask_files=(),
               network: str = "none", uid: int | None = None,
               gid: int | None = None) -> list[str]:
    """The runtime's argv for ``command``. Pure apart from the existence
    checks: a root that does not exist is not mounted (Docker would create
    it as root, Podman would refuse to start).

    Raises ``UnsafeMountPath`` for a mounted path that the runtime's spec
    syntax would split (see ``_check_mount_path``), and ``ValueError`` for
    an empty image or one starting with '-', which the runtime would parse
    as an option."""
    image = str(image or "")
    if not image or image.startswith("-"):
        raise ValueError(f"the container image {image!r} is not an image "
                         "reference (empty, or read as an option)")
    uid = os.getuid() if uid is None else uid
    gid = os.getgid() if gid is None else gid
    seen: set[str] = set()
    mounts: list[tuple[str, str, str]] = []
    for mode, roots in (("rw", write_roots), ("ro", read_roots)):
        for r in roots:
            r = str(r)
            if r in seen or not os.path.exists(r):
                continue
            seen.add(r)
            mounts.append((r, r, mode))
    if mask_dirs:
        empty = _empty_dir()
        mounts += [(empty, str(d), "ro") for d in mask_dirs]
    mounts += [("/dev/null", str(f), "ro") for f in mask_files]
    for src, dst, _mode in mounts:
        _check_mount_path(runtime, src)
        _check_mount_path(runtime, dst)
    closed = network != "open"

    if runtime in _APPTAINER:
        argv = [binary, "exec", "--containall", "--cleanenv", "--no-privs",
                "--no-mount", "hostfs,bind-paths", "--pwd", cwd]
        if closed:
            argv += ["--net", "--network", "none"]
        for src, dst, mode in mounts:
            argv += ["--bind", f"{src}:{dst}:{mode}"]
        return argv + [image, *command]

    argv = [binary, "run", "--rm", "--pull=never", "--read-only",
            "--cap-drop=ALL", "--security-opt=no-new-privileges",
            "--env", "HOME=/tmp", "--workdir", cwd]
    if runtime == "podman":
        # keep-id maps the user's uid into the container unchanged, so a
        # file written in a root belongs to the user on the host; the
        # read-only root comes with tmpfs on /tmp, /run and /var/tmp.
        argv += ["--userns=keep-id"]
    else:
        argv += ["--init", "--user", f"{uid}:{gid}",
                 "--tmpfs", "/tmp:rw,nosuid,nodev,mode=1777"]
    if closed:
        argv += ["--network=none"]
    for src, dst, mode in mounts:
        argv += ["-v", f"{src}:{dst}:{mode}"]
    return argv + [image, *command]


def _announce(key: str, detail: str) -> None:
    if key in _ANNOUNCED:
        return
    _ANNOUNCED.add(key)
    try:
        from . import api_client as ac
        ac._record_security_event("isolation", "bash", detail, blocked=False)
    except Exception:
        pass


def _inside(path: Path, roots) -> bool:
    return any(path == r or r in path.parents for r in roots)


def session_argv(cmd: str, run_cwd, perms, extra_write=()) -> list[str] | None:
    """The container argv for one command of a session, or None (see module)."""
    choice = choose()
    if not choice.runtime:
        _announce("fallback", (
            "container isolation was requested (agent.bash_isolation = "
            f"\"container\") but {choice.reason}; commands fall back to "
            "bubblewrap, Landlock or Seatbelt, whichever holds here"))
        return None
    from . import api_client as ac

    def _resolved(items) -> list[Path]:
        out = []
        for p in items:
            try:
                out.append(Path(p).resolve())
            except (OSError, RuntimeError):
                continue
        return out

    try:
        writable = _resolved(perms.all_workspace_roots())
    except Exception:
        writable = _resolved([getattr(perms, "workspace", ".")])
    writable += _resolved(extra_write)
    git_roots = _resolved(ac._git_metadata_roots(getattr(perms, "workspace", ".")))
    writable += git_roots
    try:
        readable = _resolved(perms.all_readable_roots())
    except Exception:
        readable = []
    read_only = [r for r in readable if r not in writable]
    # Nested read-only mounts inside a writable root, after it: git hooks
    # (a planted hook would run on the user's next git command) and the
    # rooms where approvals are answered.
    read_only += [g / "hooks" for g in git_roots]
    try:
        from . import approval_guard as _ag
        read_only += [room for room in _resolved(_ag.answer_rooms())
                      if _inside(room, writable)]
    except Exception:
        pass
    bound = writable + read_only
    mask_dirs, mask_files = [], []
    try:
        from .sandbox import home_secret_paths
        secrets_ = home_secret_paths()
    except Exception:
        secrets_ = []
    for raw in secrets_:
        p = Path(raw)
        if not _inside(p, bound):
            continue
        if p.is_dir():
            mask_dirs.append(str(p))
        elif p.is_file():
            mask_files.append(str(p))
    try:
        from . import egress_proxy as _ep
        net_setting = _ep.network_mode()
    except Exception:
        net_setting = "none"
    network = "open" if net_setting == "open" else "none"
    note = ""
    if net_setting == "proxy":
        note = ("; the egress proxy is not reachable from inside a container, "
                "so the allowed domains are not either (set "
                "agent.sandbox_network.mode = \"open\" to give it the network)")
    _announce("active", (
        f"commands run in a {choice.runtime} container (image {choice.image}): "
        "only the session's roots are mounted, as the user's uid, without "
        f"capabilities; network {network}{note}"))
    try:
        return build_argv(choice.runtime, choice.binary, choice.image,
                          ["/bin/bash", "-c", cmd],
                          cwd=str(Path(run_cwd).resolve()),
                          write_roots=[str(p) for p in writable],
                          read_roots=[str(p) for p in read_only],
                          mask_dirs=mask_dirs, mask_files=mask_files,
                          network=network)
    except ValueError as exc:
        # Refused, not handed to another layer: the setting asks for the
        # container, and a path is what decides here, not the host.
        reason = (f"container isolation cannot run this command: {exc}. "
                  "Use a workspace (and added directories) whose path has "
                  "none of these characters, or set agent.container.image "
                  "to an image reference")
        try:
            ac._record_security_event("isolation", "bash", reason[:300],
                                      blocked=True)
        except Exception:
            pass
        return ac._refusal_argv(reason)
