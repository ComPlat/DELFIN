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

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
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


def image_problem(image: str) -> str:
    """Why ``image`` is not an image reference, or ``""`` when it is one.

    One rule, two readers: ``attempt_argv`` raises on it, and ``prepare``
    turns it into an UNMEASURED attempt. Folded into one function because
    the two must not drift -- a refusal that a helper makes and the harness
    does not carry to the row is a guard nobody sees.

    An empty value names nothing to run, and a value starting with ``-`` is
    read by the runtime as one of ITS OWN options: ``docker run --pull=never
    ... -rm <image>`` where ``-rm`` (no leading double dash) is not a
    container flag at all, and a crafted ``environment.json`` could put
    anything there. Both are refused before an argv is built.
    """
    text = str(image or "")
    if not text:
        return "it is empty"
    if text.startswith("-"):
        return "it reads as an option, not an image"
    return ""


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
    problem = image_problem(image)
    if problem:
        raise ValueError(
            f"the container image {str(image or '')!r} is not an image "
            f"reference ({problem})")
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


def attempt_container_name(workdir: Path) -> str:
    """The attempt container's name, derived from its private work dir.

    Both ``prepare`` and ``accept`` derive the same name from the attempt's
    ``mkdtemp`` directory, so the container is discoverable without a file
    the agent could rewrite: the name is a pure function of the path the
    harness owns. Unique per attempt because the work dir is.
    """
    digest = hashlib.sha256(str(workdir).encode("utf-8")).hexdigest()[:12]
    return f"attempt-{digest}"


def container_argv(runtime: str, image: str, name: str,
                    mounts: tuple[tuple[str, str, str], ...] = ()) -> list[str]:
    """Start ONE named attempt container that lives across ``exec`` steps.

    This is the attempt's machine: ``pip install`` into it carries to the
    agent step and to the tests, because nothing is thrown away between
    them. ``--rm`` is what an ephemeral ``run`` container carries — a named
    container is started with ``-d`` and removed at the end of the attempt
    instead.
    """
    image = str(image or "")
    if not image or image.startswith("-"):
        raise ValueError(
            f"the container image {image!r} is not an image reference "
            "(empty, or read as an option)")
    argv = [runtime, "run", "-d", "--pull=never",
            "--cap-drop=ALL", "--security-opt=no-new-privileges",
            "--name", name]
    for host_path, container_path, mode in mounts:
        argv += ["-v", f"{host_path}:{container_path}:{mode}"]
    return argv + [image]


def exec_argv(runtime: str, name: str, command: list[str], *,
              workdir: str = WORKDIR,
              env_names: tuple[str, ...] = (),
              env_values: tuple[tuple[str, str], ...] = ()) -> list[str]:
    """One step INSIDE the attempt container: ``docker exec N <command>``.

    Install, agent and tests arrive as ``exec`` on the same name, so each
    step sees the filesystem the previous step left — the wheel installed
    by the first ``exec pip`` is still there when ``exec delfin-agent``
    runs, and the tests run against the machine the agent worked on.

    ``env_names`` / ``env_values`` mean what they mean in ``attempt_argv``,
    and they matter here for the same reason: the agent step needs ``HOME``
    SET to the mount point (``env_values``), not forwarded from the host.
    """
    argv = [runtime, "exec", "--workdir", workdir]
    for name_ in env_names:
        argv += ["-e", name_]
    for key, value in env_values:
        argv += ["-e", f"{key}={value}"]
    argv += [name, *command]
    return argv


def copy_in_argv(runtime: str, name: str, source: Path,
                 container_path: str) -> list[str]:
    """``docker cp`` — stage a host tree INTO the container filesystem."""
    return [runtime, "cp", str(source), f"{name}:{container_path}"]


def teardown_argv(runtime: str, name: str,
                  workdir: str = WORKDIR) -> list[str]:
    """Empty the agent's leftovers INSIDE the container, then remove it.

    A rootful runtime leaves root-owned files in the bind mount that the
    host cannot remove later; the container's own user can. Clearing the
    work dir as the container and then removing the container means one
    attempt's leftovers never make the next attempt UNMEASURED.
    """
    return [runtime, "exec", name,
            "find", workdir, "-mindepth", "1", "-delete"]


def rm_container_argv(runtime: str, name: str) -> list[str]:
    """Remove the attempt container at the end of the attempt."""
    return [runtime, "rm", "-f", name]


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

    The attempt is ONE named container: ``pip install``, the agent turn and
    (through ``accept``) the tests arrive as ``exec`` on the same name, so
    the wheel installed by the first step is still there when the agent
    runs, and the tests run against the machine the agent worked on. The
    container is removed at the end of the attempt.

    The work directory is private to this attempt: ``mkdtemp`` under the
    attempt home, 0700, never shared with another task or attempt.

    The recorded ``commands`` are the argvs the harness reviews: the
    container start, the wheel install, the credential write, the agent
    run — each an ``exec`` on the attempt container.
    """
    chosen = choose_runtime(runtime)
    if not chosen:
        return Attempt(reason=f"no container runtime ({runtime!r}) on this host",
                       image=task.image)
    image = task.image
    if not image:
        return Attempt(reason="environment.json names no image", runtime=chosen)
    # A malformed image is THIS task's unmeasured row, not the run's end. The
    # refusal used to escape as a ValueError from attempt_argv and end
    # cli.main: one bad environment.json suppressed every task after it, and
    # the traceback is not a measurement.
    _bad_image = image_problem(image)
    if _bad_image:
        return Attempt(reason=f"the container image {image!r} is not an image "
                              f"reference ({_bad_image})",
                       image=image, runtime=chosen)

    wheel = Path(os.environ.get(wheel_env, "") or "").expanduser()
    if not wheel.is_file():
        return Attempt(reason=f"${wheel_env} does not name a wheel file "
                              f"({wheel or 'unset'})",
                       image=image, runtime=chosen)

    host_home = Path(host_home)
    work = Path(tempfile.mkdtemp(prefix="attempt-", dir=host_home))
    os.chmod(work, 0o700)
    credential = host_home / "attempt" / "home" / "credentials.json"
    if not materialise_credential(host_home / credential_store, credential):
        return Attempt(reason=f"no credential at {host_home / credential_store}",
                       image=image, runtime=chosen, workdir=work)

    env = dict(os.environ)
    commands: list[tuple[str, ...]] = []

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
    #
    # The file is written BEFORE the container starts, because in the
    # one-container shape the settings and the credential are bind mounts
    # handed to ``run -d``: a file written after the start would be read by
    # nothing.
    settings = host_home / "attempt" / "home" / "settings.json"
    settings.write_text(
        json.dumps({"agent": {"bash_isolation": "auto"},
                    "permissions": {"allow": ["bash"]}},
                   indent=2) + "\n",
        encoding="utf-8")

    name = attempt_container_name(work)
    start = container_argv(
        chosen, image, name,
        mounts=((str(work), WORKDIR, "rw"),
                # The wheel's directory is mounted for the pip step: the
                # container is pulled with --pull=never, so the wheel cannot
                # come from a registry and must arrive as a local path.
                (str(wheel.parent), WHEELDIR, "ro"),
                (str(credential), f"{CONTAINER_HOME}/.delfin/credentials.json",
                 "ro"),
                (str(settings), f"{CONTAINER_HOME}/.delfin_settings.json",
                 "ro")))
    commands.append(tuple(start))
    code, out = run_argv(start, env=env, timeout_s=timeout_s)
    if code != 0:
        return Attempt(reason=f"the attempt container did not start "
                              f"(exit {code}): {out.strip()[-400:]}",
                       image=image, runtime=chosen, workdir=work,
                       commands=tuple(commands))

    install = exec_argv(
        chosen, name,
        ["pip", "install", "--no-index", "--no-deps",
         f"/{WHEELDIR.strip('/')}/{wheel.name}"],
    )
    commands.append(tuple(install))
    code, out = run_argv(install, env=env, timeout_s=timeout_s)
    if code != 0:
        _remove_attempt(chosen, name, commands)
        # UNMEASURED: the wheel never installed, so the agent binary is
        # missing and the agent never ran on this machine. No workdir reaches
        # accept, so the row cannot carry a numeric score.
        return Attempt(reason=f"the agent wheel did not install "
                        f"(exit {code}): {out.strip()[-400:]}",
                       image=image, runtime=chosen,
                       commands=tuple(commands))

    # ``--`` before the instruction: it is task DATA, and an instruction that
    # starts with "-" must not be read as an option of ``delfin-agent run``.
    #
    # HOME is SET, not forwarded: ``-e HOME`` hands the container the HOST's
    # home, so the agent looked for its credential wherever the host keeps it
    # and never found the file mounted at CONTAINER_HOME.
    agent = exec_argv(
        chosen, name,
        ["delfin-agent", "run", "--unattended", "--json",
         "--permission-mode", "acceptEdits",
         "--",
         task.instruction],
        env_values=(("HOME", CONTAINER_HOME),),
    )
    commands.append(tuple(agent))
    code, out = run_argv(agent, env=env, timeout_s=timeout_s)
    if code == RUNTIME_REFUSED_EXIT:
        _remove_attempt(chosen, name, commands)
        return Attempt(reason=f"the runtime refused the attempt "
                              f"(exit {RUNTIME_REFUSED_EXIT}): "
                              f"{out.strip()[-400:]}",
                       image=image, runtime=chosen,
                                commands=tuple(commands))
    if code == 127:
        # The agent binary is missing (or the step could not start): the
        # wheel never made it into THIS container. UNMEASURED - a numeric
        # score from a machine the agent never ran on is the defect this
        # module exists to prevent. No workdir reaches accept, so the row
        # cannot be scored at all.
        _remove_attempt(chosen, name, commands)
        return Attempt(reason=f"the agent binary is missing in the attempt "
                              f"container (exit 127): {out.strip()[-400:]}",
                       image=image, runtime=chosen,
                       commands=tuple(commands))
    return Attempt(reason="the agent turn ran; the verdict comes from accept",
                   image=image, runtime=chosen, workdir=work,
                   commands=tuple(commands))


def cleanup_attempt(runtime: str, name: str, workdir: Path,
                    commands: list[tuple[str, ...]]) -> None:
    """Empty the container's leftovers, remove the container, remove the
    work dir — so one attempt's files never reach the next attempt.

    The container-side cleanup runs first: a rootful runtime leaves
    root-owned files in the bind mount that the host cannot remove, and
    the container's own user can. A work dir that still cannot be removed
    is recorded and never fails the next attempt.
    """
    code, _out = run_argv(teardown_argv(runtime, name))
    commands.append(tuple(teardown_argv(runtime, name))
                    if code == 0 else tuple(teardown_argv(runtime, name)))
    run_argv(rm_container_argv(runtime, name))
    commands.append(tuple(rm_container_argv(runtime, name)))
    workdir = Path(workdir)
    if workdir.exists():
        shutil.rmtree(workdir, ignore_errors=True)


def _remove_attempt(runtime: str, name: str,
                    commands: list[tuple[str, ...]]) -> None:
    """Best-effort container teardown on a fault path (work dir stays for
    the row's reason to point at; the caller removes it)."""
    code, _out = run_argv(teardown_argv(runtime, name))
    commands.append(tuple(teardown_argv(runtime, name)))
    run_argv(rm_container_argv(runtime, name))
    commands.append(tuple(rm_container_argv(runtime, name)))


__all__ = [
    "Attempt",
    "CONTAINER_HOME",
    "RUNTIMES",
    "RUNTIME_REFUSED_EXIT",
    "WHEELDIR",
    "WORKDIR",
    "attempt_argv",
    "attempt_container_name",
    "container_argv",
    "copy_in_argv",
    "exec_argv",
    "teardown_argv",
    "rm_container_argv",
    "choose_runtime",
    "image_problem",
    "materialise_credential",
    "prepare",
    "run_argv",
]
