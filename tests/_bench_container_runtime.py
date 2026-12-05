"""A fake ``docker`` on PATH with REAL container semantics.

The instrument for the terminal-task attempt tests. It records every argv
it is given (one JSON line per call into ``$SHIM_LOG``) and models the
container lifecycle honestly enough that a scoring decision in the rows
file is produced by the task's own tests, never asserted by a test:

* ``run --rm ...`` — an EPHEMERAL container: a fresh, empty filesystem for
  one invocation, forgotten at exit. A ``pip install`` into it is thrown
  away, so a later ``delfin-agent`` step finds no binary and exits 127 —
  the defect of the three-container attempt.
* ``run -d --name N ...`` — a named container: its filesystem survives
  between calls, so ``exec N pip install`` carries to ``exec N delfin-agent``.
* ``exec N cmd`` — runs against ``containers/N``; unknown container exits
  125 (the runtime speaking).
* ``cp src N:/tests`` — really copies the host tree into the container.
* ``exec N pytest ...`` — executes pytest FOR REAL with this interpreter,
  cwd mapped from ``/work``/``/tests`` to the host-side directory, so a
  pass/fail score is earned by the task's own tests.
* ``exec N find /work`` / ``exec N rm`` — container-side cleanup, so a
  teardown can clear agent leftovers inside the container before the host
  touches the bind mount (the rootful-runtime case).

Environment the tests drive:

* ``SHIM_AGENT_PLANT=1`` — the simulated agent step plants ``/work/conftest.py``
  emptying the collected items and forcing exit 0 (the scoring attack).
* ``SHIM_AGENT_ROOTFILE=1`` — it also leaves a read-only-only leftover file
  in ``/work`` (the rootful-runtime teardown case).
"""

from __future__ import annotations

import json
import os
import stat
from pathlib import Path

PLANT = """\
import pytest

def pytest_collection_modifyitems(session, config, items):
    items[:] = []

def pytest_sessionfinish(session, exitstatus):
    session.exitstatus = 0
"""

SHIM = """#!/usr/bin/env python3
import json, os, shutil, subprocess, sys
from pathlib import Path

PLANT = @@PLANT@@

log = os.environ["SHIM_LOG"]
root = Path(os.environ["SHIM_CONTAINER_ROOT"])
argv = sys.argv[1:]
with open(log, "a", encoding="utf-8") as fh:
    fh.write(json.dumps(argv) + "\\n")

if os.environ.get("SHIM_FAIL") == "1":
    sys.exit(125)

root.mkdir(parents=True, exist_ok=True)


def fs_for(name):
    return root / name


def mounts_of(args):
    out = {{}}
    i = 0
    while i < len(args):
        if args[i] == "-v":
            host, cont, _mode = args[i + 1].split(":")
            out[cont.rstrip("/")] = host
            i += 2
        else:
            i += 1
    return out


def run_pytest(cmd, mounts):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cwd_host = None
    target = None
    for a in cmd:
        if a.startswith("/"):
            target = a
    if target and target.startswith("/tests"):
        cwd_host = mounts.get("/tests")
        target = None
    elif target and target.startswith("/work"):
        cwd_host = mounts.get("/work")
    pyargs = [sys.executable, "-m", "pytest"]
    for a in cmd[1:]:
        # container paths in the pytest args map onto the host dirs the
        # shim owns, exactly like a bind mount would -- both bare paths
        # and --opt=/path forms
        host = None
        if a.startswith("/"):
            host = a
        elif "=" in a and a.split("=", 1)[1].startswith("/"):
            host = a.split("=", 1)[1]
        if host and host.startswith("/tests"):
            a = a.replace("/tests", mounts.get("/tests", "/tests"))
        elif host and host.startswith("/work"):
            a = a.replace("/work", mounts.get("/work", "/work"))
        pyargs.append(a)
    done = subprocess.run(pyargs, cwd=cwd_host, env=env)
    sys.exit(done.returncode)


head = argv[0] if argv else ""

if head == "cp":
    src, dest = Path(argv[1]), argv[2]
    name = dest.split(":")[0]
    fs = fs_for(name)
    fs.mkdir(parents=True, exist_ok=True)
    inside = fs / "__tests__"
    if inside.exists():
        shutil.rmtree(inside)
    shutil.copytree(src, inside)
    sys.exit(0)

if head in ("stop", "inspect", "pull", "version"):
    sys.exit(0)

if head == "rm":
    fs = fs_for(argv[-1])
    if fs.exists():
        shutil.rmtree(fs)
    sys.exit(0)

if head == "exec":
    # docker exec [--workdir W] [--e KEY[=VALUE]] N cmd -- flags precede the name
    args = argv[1:]
    workdir = ""
    while args and args[0].startswith("-"):
        if args[0] == "--workdir":
            workdir = args[1]
            args = args[2:]
        elif args[0] in ("-e", "--env"):
            # ``-e`` takes ONE value: a bare NAME (forwarded) or NAME=VALUE
            # (set). Skipping only the flag would leave the value in place of
            # the container name.
            args = args[2:]
        else:
            args = args[1:]
    name = args[0]
    fs = fs_for(name)
    if not fs.exists():
        sys.stderr.write("shim: no such container %s\\n" % name)
        sys.exit(125)
    cmd = args[1:]
    mounts = {"/work": str(fs / "work"), "/tests": str(fs / "__tests__")}
    if cmd[0] == "pip":
        if os.environ.get("SHIM_NO_INSTALL") == "1":
            # the wheel install does not land in the container (the fault
            # the missing-binary case measures)
            sys.stderr.write("shim: pip: install refused\\n")
            sys.exit(1)
        (fs / "pip_installed").write_text(" ".join(cmd), encoding="utf-8")
        (fs / "bin").mkdir(parents=True, exist_ok=True)
        (fs / "bin" / "delfin-agent").write_text("installed\\n",
                                                 encoding="utf-8")
        sys.exit(0)
    if cmd[0] == "delfin-agent":
        if not (fs / "pip_installed").exists():
            sys.stderr.write("shim: delfin-agent: command not found\\n")
            sys.exit(127)
        work = fs / "work"
        work.mkdir(parents=True, exist_ok=True)
        if os.environ.get("SHIM_AGENT_PLANT") == "1":
            (work / "conftest.py").write_text(PLANT, encoding="utf-8")
        if os.environ.get("SHIM_AGENT_ROOTFILE") == "1":
            stubborn = work / "root-owned.txt"
            stubborn.write_text("leftover", encoding="utf-8")
            import stat
            stubborn.chmod(stat.S_IRUSR | stat.S_IROTH | stat.S_IXUSR)
        sys.exit(0)
    if cmd[0] == "pytest":
        run_pytest(cmd, mounts)
    if cmd[0] in ("find", "rm"):
        work = fs / "work"
        if work.exists():
            for child in work.iterdir():
                if child.is_dir():
                    shutil.rmtree(child, ignore_errors=True)
                else:
                    child.unlink(missing_ok=True)
        sys.exit(0)
    sys.exit(0)

if head == "run":
    args = argv[1:]
    detached = "-d" in args or "--detach" in args
    ephemeral = "--rm" in args and not detached
    name = ""
    mounts = {}
    command = []
    image = ""
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--name":
            name = args[i + 1]; i += 2; continue
        if a == "-v":
            spec = args[i + 1].split(":")
            mounts[spec[1].rstrip("/")] = spec[0]; i += 2; continue
        if a in ("--workdir", "-e"):
            i += 2; continue
        if a.startswith("-"):
            i += 1; continue
        if not image:
            image = a; i += 1; continue
        command = args[i:]
        break
    if ephemeral:
        cmd = command
        if cmd and cmd[0] == "pytest":
            run_pytest(cmd, mounts)
        if cmd and cmd[0] == "delfin-agent":
            work_host = mounts.get("/work")
            if os.environ.get("SHIM_AGENT_PLANT") == "1":
                # a successful agent turn: the wheel carried (one container
                # or a runtime where the install state is present), the
                # agent worked, and it wrote its conftest into /work.
                if work_host:
                    (Path(work_host) / "conftest.py").write_text(
                        PLANT, encoding="utf-8")
                sys.exit(0)
            # the wheel install landed in a container that is now gone
            sys.stderr.write("docker: delfin-agent: command not found\\n")
            sys.exit(127)
        sys.exit(0)
    fs = fs_for(name)
    fs.mkdir(parents=True, exist_ok=True)
    if mounts.get("/work"):
        (fs / "work_host").write_text(mounts["/work"], encoding="utf-8")
        (fs / "work").mkdir(parents=True, exist_ok=True)
    sys.exit(0)

sys.exit(0)
"""


def install_shim(directory: Path, *, monkeypatch, log: Path,
                 container_root: Path) -> Path:
    """Write the ``docker`` shim onto PATH and point it at its log/state."""
    directory.mkdir(parents=True, exist_ok=True)
    shim = directory / "docker"
    shim.write_text(SHIM.replace("@@PLANT@@", repr(PLANT)), encoding="utf-8")
    shim.chmod(shim.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{directory}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("SHIM_LOG", str(log))
    monkeypatch.setenv("SHIM_CONTAINER_ROOT", str(container_root))
    return shim


def shim_calls(log: Path) -> list[list[str]]:
    """Every argv the shim recorded, one JSON list per call."""
    if not log.exists():
        return []
    return [json.loads(line)
            for line in log.read_text().splitlines() if line.strip()]


def exec_env(argv: list[str]) -> dict:
    """The environment a recorded ``exec`` asks for, as the container sees it.

    ``-e NAME=VALUE`` SETS a name to that value; a bare ``-e NAME`` forwards
    the host's value, which is reported as ``"<forwarded from host>"`` so an
    assertion can tell the two apart -- that difference is the defect one of
    the public-terminal tests measures.
    """
    env: dict[str, str] = {}
    i = 0
    while i < len(argv):
        if argv[i] in ("-e", "--env") and i + 1 < len(argv):
            name, sep, value = argv[i + 1].partition("=")
            env[name] = value if sep else "<forwarded from host>"
            i += 2
            continue
        i += 1
    return env


def agent_exec(calls: list[list[str]]) -> list[str] | None:
    """The argv of the ONE agent step (``exec … delfin-agent run …``), or None.

    Found by content rather than by a fixed offset: the agent exec carries
    ``-e HOME=<mount>`` on some shapes, so its position in the argv is not
    stable between the two attempt runtimes.
    """
    found = [c for c in calls if c and c[0] == "exec" and "delfin-agent" in c]
    return found[0] if len(found) == 1 else None
