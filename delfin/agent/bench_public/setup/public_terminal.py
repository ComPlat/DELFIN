"""One terminal-task attempt: the container the agent works in.

A terminal task is scored by ITS OWN ``tests/`` running inside ITS OWN
container, so an attempt has three phases and this module owns the first:

1. **prepare** (here) — the container is created from ``environment.json``,
   the agent-only wheel named by ``$DELFIN_AGENT_WHEEL`` is pip-installed
   from a LOCAL path inside it, the endpoint credential is copied from the
   ATTEMPT home on the host into the container's HOME, and
   ``delfin-agent run --unattended --json <instruction>`` is started inside.
2. the agent works (``delfin-agent run``, unchanged code).
3. **accept** (``accept.public_terminal``) — the task's ``tests/`` are run in
   the same container and mapped to a verdict.

Why this builds its own argv instead of ``container_exec.build_argv``
----------------------------------------------------------------------
``container_exec`` builds the argv for the agent's SESSION SHELL: it binds
the host's writable roots, masks the host's credential directories and
mounts ``/dev/null`` over secret files, defaults to ``--read-only`` and
``HOME=/tmp``. None of that is right for an attempt. An attempt container is
not a shell around the user's checkout — it is a disposable machine of its
own, its working directory is a bind mount the harness owns, and it must be
able to ``pip install`` into its own filesystem and write a credential into
its own ``HOME``. Reusing the session argv would mean loosening a rule that
exists for the session's protection; two argvs with two stated purposes is
the smaller change.

Where the credential lives, and where it does not
-------------------------------------------------
It is written into the container's HOME as a bind mount of a file in the
ATTEMPT's home on the host — never COPYed in a Dockerfile, never a layer,
never in an image anyone can pull, and never in the user's home. It is
created 0600 through a temporary file, so there is no window in which it is
world-readable. Exit code 125 and ``OSError`` are the runtime speaking, not
the command: both are UNMEASURED. A benchmark that folds a runtime outage
into "failed" reports an infrastructure fault as a model regression.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

#: Runtimes this module can drive, in the order ``auto`` tries them.
RUNTIMES = ("docker", "podman")

#: The runtime's own "I could not do what you asked" exit code: unknown
#: command, missing image, daemon down. It is the runtime speaking, not the
#: command inside.
RUNTIME_REFUSED_EXIT = 125

#: Where the attempt's work directory is mounted inside the container.
WORKDIR = "/work"

#: Where the wheel's directory is mounted read-only for the install.
WHEELDIR = "/wheel"

#: The in-container HOME the credential file is mounted into.
CONTAINER_HOME = "/root"


@dataclass(frozen=True)
class Attempt:
    """What one attempt's prepare phase established.

    ``verdict`` is ``None`` for every prepare outcome: prepare installs the
    agent and starts the turn; the verdict comes from ``accept``. ``reason``
    is the only place a person reads why something did not work.
    """

    verdict: bool | None = None
    reason: str = ""
    image: str = ""
    runtime: str = ""
    workdir: Path | None = None
    commands: tuple[tuple[str, ...], ...] = field(default_factory=tuple)

    @property
    def unmeasured(self) -> bool:
        return self.verdict is None

    def score(self) -> float | None:
        """The bench score: 1.0 / 0.0, or ``None`` when unmeasured."""
        if self.verdict is None:
            return None
        return 1.0 if self.verdict else 0.0


def choose_runtime(preferred: str = "auto") -> str:
    """The runtime to use, or ``""`` when none can run.

    ``preferred`` is ``auto`` or one of ``RUNTIMES``. A named runtime that is
    not installed is never swapped for another: an attempt configured for one
    runtime that silently ran under another is a different measurement.
    """
    preferred = (preferred or "auto").strip().lower()
    if preferred == "auto":
        for name in RUNTIMES:
            if shutil.which(name):
                return name
        return ""
    if preferred not in RUNTIMES:
        return ""
    return preferred if shutil.which(preferred) else ""


def attempt_argv(runtime: str, image: str, command: list[str], *,
                 mounts: tuple[tuple[str, str, str], ...] = (),
                 env_names: tuple[str, ...] = (),
                 env_values: tuple[tuple[str, str], ...] = (),
                 workdir: str = WORKDIR) -> list[str]:
    """The runtime argv for ``command`` in an attempt container.

    ``mounts`` are ``(host_path, container_path, "ro"|"rw")``. ``env_names``
    are variable NAMES the runtime forwards from THIS process's environment:
    a name, never a value, because argv lands in a process list. A name whose
    value must NOT be the host's -- ``HOME``, which decides where the agent
    looks for its credential -- is set with ``env_values`` instead: a
    ``(name, value)`` pair becomes ``-e NAME=VALUE``, so no host value crosses
    into the container and the value is one the attempt chose.
    """
    image = str(image or "")
    if not image or image.startswith("-"):
        raise ValueError(
            f"the container image {image!r} is not an image reference "
            "(empty, or read as an option)")
    argv = [runtime, "run", "--rm", "--pull=never", "--init",
            "--cap-drop=ALL", "--security-opt=no-new-privileges",
            "--workdir", workdir]
    for name in env_names:
        argv += ["-e", str(name)]
    for name, value in env_values:
        argv += ["-e", f"{name}={value}"]
    for host_path, container_path, mode in mounts:
        argv += ["-v", f"{host_path}:{container_path}:{mode}"]
    return argv + [image, *command]


def materialise_credential(source: Path, destination: Path) -> bool:
    """Copy ``source`` to ``destination``, owner-readable only.

    Returns False when ``source`` is not a file. The write goes through a
    0600 temporary file and a rename, so the key is never briefly
    world-readable on a filesystem that honours modes.
    """
    source = Path(source)
    if not source.is_file():
        return False
    destination = Path(destination)
    try:
        destination.parent.mkdir(parents=True, exist_ok=True)
        data = source.read_bytes()
        tmp = destination.with_name(destination.name + ".tmp")
        fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        try:
            os.write(fd, data)
        finally:
            os.close(fd)
        os.replace(tmp, destination)
    except OSError:
        try:
            tmp.unlink()
        except (OSError, UnboundLocalError):
            pass
        return False
    return True


def run_argv(argv: list[str], *, env: dict | None = None,
             timeout_s: float = 900.0) -> tuple[int, str]:
    """Run one argv. ``(exit code, combined output)``.

    An argv that cannot be started at all (``OSError``) is reported as exit
    127 with the exception text — the same channel a runtime failure uses, so
    one branch in ``accept`` covers both.
    """
    try:
        done = subprocess.run(argv, capture_output=True, text=True,
                              timeout=timeout_s, env=env)
    except (OSError, subprocess.SubprocessError) as exc:
        return 127, f"{type(exc).__name__}: {exc}"
    return done.returncode, (done.stdout or "") + (done.stderr or "")


def prepare(task, host_home: Path, *, runtime: str = "auto",
            wheel_env: str = "DELFIN_AGENT_WHEEL",
            credential_store: str = ".delfin/credentials.json",
            timeout_s: float = 900.0) -> Attempt:
    """Install the agent into the attempt container and start its turn.

    ``task`` is a ``terminal_task_suite.TerminalTask``; ``host_home`` is the
    ATTEMPT's home (not the user's), whose ``credential_store`` is copied in.

    The recorded ``commands`` are the three the harness reviews: the wheel
    install from the local path, the credential write, and the agent run.
    """
    chosen = choose_runtime(runtime)
    if not chosen:
        return Attempt(reason=f"no container runtime ({runtime!r}) on this host",
                       image=task.image)
    image = task.image
    if not image:
        return Attempt(reason="environment.json names no image", runtime=chosen)

    wheel = Path(os.environ.get(wheel_env, "") or "").expanduser()
    if not wheel.is_file():
        return Attempt(reason=f"${wheel_env} does not name a wheel file "
                              f"({wheel or 'unset'})",
                       image=image, runtime=chosen)

    host_home = Path(host_home)
    work = host_home / "attempt" / "work"
    work.mkdir(parents=True, exist_ok=True)
    credential = host_home / "attempt" / "home" / "credentials.json"
    if not materialise_credential(host_home / credential_store, credential):
        return Attempt(reason=f"no credential at {host_home / credential_store}",
                       image=image, runtime=chosen, workdir=work)

    env = dict(os.environ)
    commands: list[tuple[str, ...]] = []

    install = attempt_argv(
        chosen, image,
        ["pip", "install", "--no-index", "--no-deps",
         f"/{WHEELDIR.strip('/')}/{wheel.name}"],
        mounts=((str(work), WORKDIR, "rw"),
                (str(wheel.parent), WHEELDIR, "ro")),
    )
    commands.append(tuple(install))
    code, out = run_argv(install, env=env, timeout_s=timeout_s)
    if code != 0:
        return Attempt(reason=f"the agent wheel did not install "
                              f"(exit {code}): {out.strip()[-400:]}",
                       image=image, runtime=chosen, workdir=work,
                       commands=tuple(commands))

    # The posture an attempt runs in, and why it is this one.
    #
    # ``bash_isolation="auto"``: the container IS the cage, so DELFIN must not
    # try to build a second one inside it (bubblewrap needs namespaces this
    # process does not have). "off" was written here before, but the product
    # does not keep it: ``user_settings._apply_security_updates`` rewrites
    # "off" to "auto" once per settings file, so the attempt ran with a
    # setting nobody had chosen -- and the file on disk disagreed with the
    # protocol in ``experiments/``. "auto" is what the product actually holds,
    # and it is the value written here so the two agree.
    #
    # ``permissions.allow: ["bash"]``: with no layer inside the container the
    # bash gate admits only the auto-allow list, and a task's own build and
    # test commands are not on it. The standing grant is the person's decision
    # for this disposable machine -- the container bounds what any command can
    # reach, which is exactly the condition ``bypassPermissions`` needs and
    # cannot get here.
    #
    # ``--permission-mode acceptEdits``: writes go through, and shell commands
    # are answered by the grant above. NOT ``bypassPermissions``: with no
    # isolation layer the product refuses EVERY command of a bypass run
    # (``api_client._REFUSAL_BYPASS``), so a bypass attempt could not run
    # ``ls``. ``isolation_posture.apply_at_start`` would also lower it, so a
    # bypass attempt announced a mode it did not run in.
    settings = host_home / "attempt" / "home" / "settings.json"
    settings.write_text(
        json.dumps({"agent": {"bash_isolation": "auto"},
                    "permissions": {"allow": ["bash"]}},
                   indent=2) + "\n",
        encoding="utf-8")

    # ``--`` before the instruction: it is task DATA, and an instruction that
    # starts with "-" must not be read as an option of ``delfin-agent run``.
    agent = attempt_argv(
        chosen, image,
        ["delfin-agent", "run", "--unattended", "--json",
         "--permission-mode", "acceptEdits",
         "--",
         task.instruction],
        mounts=((str(work), WORKDIR, "rw"),
                (str(credential), f"{CONTAINER_HOME}/.delfin/credentials.json",
                 "ro"),
                (str(settings), f"{CONTAINER_HOME}/.delfin_settings.json",
                 "ro")),
        # HOME is SET, not forwarded: ``-e HOME`` hands the container the
        # HOST's home, so the agent looked for its credential wherever the
        # host keeps it and never found the file mounted at CONTAINER_HOME.
        env_values=(("HOME", CONTAINER_HOME),),
    )
    commands.append(tuple(agent))
    code, out = run_argv(agent, env=env, timeout_s=timeout_s)
    if code == RUNTIME_REFUSED_EXIT:
        return Attempt(reason=f"the runtime refused the attempt "
                              f"(exit {RUNTIME_REFUSED_EXIT}): "
                              f"{out.strip()[-400:]}",
                       image=image, runtime=chosen, workdir=work,
                       commands=tuple(commands))
    return Attempt(reason="the agent turn ran; the verdict comes from accept",
                   image=image, runtime=chosen, workdir=work,
                   commands=tuple(commands))


__all__ = [
    "Attempt",
    "CONTAINER_HOME",
    "RUNTIMES",
    "RUNTIME_REFUSED_EXIT",
    "WHEELDIR",
    "WORKDIR",
    "attempt_argv",
    "choose_runtime",
    "materialise_credential",
    "prepare",
    "run_argv",
]
