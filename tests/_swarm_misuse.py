"""The rig `test_every_swarm_verb_survives_misuse.py` drives the swarm verbs in.

Two jobs, and both are part of what the test measures rather than scaffolding
around it:

**Walking the parser.** :func:`verbs` reads the verb list out of the argparse
tree `cli_swarm.configure_parser` builds, so a verb added without a misuse row
fails the ratchet in the test instead of going unmeasured. A hand-written list
would quietly stop covering the product the day someone adds ``wave land-foo``.

**Running a verb in a home of its own.** :class:`Rig` points ``HOME``, the
swarm settings and the waves root at a tmp directory, drives the verb through
``cli.main`` -- the real entry point, so argparse, the dispatch in
``cli_swarm.run_args`` and the handler all run -- and reports what a person
would see: the exit code, stdout, stderr, and whether the run's state files
changed. Nothing here reads the live waves root or this machine's settings, and
no member is ever started: a seeded run's state is written directly, with a pid
that cannot exist.

Every case is judged by the same rules, :func:`judge_misuse`:

  exit     non-zero, so a script can tell a refusal from an empty answer
  stderr   one line naming the problem, so the person reads *why*
  traceback  neither stream carries one
  state    the run directory is byte-for-byte what it was -- a refusal that
           half-writes ``tasks.json`` leaves a run nobody can start, and a
           refusal must never rewrite a running run's task list
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import traceback
from dataclasses import dataclass, field
from pathlib import Path

#: Misuse ids that are a path, or carry ``..``, a space or a newline. Each is
#: one argv element: these survive a shell unchanged, and a verb that joins one
#: onto the waves root reads or writes outside the run it names.
BAD_IDS = (
    "../escape",
    "a/../../b",
    "..",
    ".",
    "a b",
    "a\nb",
    "/etc/passwd",
    "sub/dir",
)

#: A pid no process holds, so a seeded member reads as ended and nothing here
#: can signal anything.
DEAD_PID = 4194303

_TRACEBACK = "Traceback (most recent call last)"

#: The value each positional gets before a case swaps in what it is testing.
#: Keyed by the argparse ``dest``, because that is what the handler reads.
_PLACEHOLDER = {
    "run": "r",
    "member": "m",
    "pr": "1",
    "tasks": "tasks.json",
    "spec": "spec.json",
    "findings": "findings.json",
    "repo": ".",
    "goal": "g",
    "why": "test",
    "verdict": "ok",
    "by": "a person",
    "action": "remove",
    "n": "0",
    "head": "0" * 40,
    "package": "p",
    "tid": "m",
    "worktree": ".",
    "record": "",
}


def _swarm_parser() -> argparse.ArgumentParser:
    from delfin.agent import cli_swarm

    return cli_swarm.configure_parser(argparse.ArgumentParser(prog="delfin-agent swarm"))


def _plain(parser: argparse.ArgumentParser, word: str) -> argparse.ArgumentParser:
    subs = [a for a in parser._actions if isinstance(a, argparse._SubParsersAction)]
    return subs[0].choices[word]


def verbs() -> list[list[str]]:
    """Every leaf path of the ``swarm`` argparse tree, as argv lists.

    ``["wave", "status"]``, ``["status"]``, ... -- read from the parser
    ``cli_swarm.configure_parser`` builds, never from a list kept here.
    """
    found: list[list[str]] = []

    def walk(parser: argparse.ArgumentParser, path: list[str]) -> None:
        subs = [a for a in parser._actions if isinstance(a, argparse._SubParsersAction)]
        if not subs:
            found.append(path)
            return
        for name, sub in subs[0].choices.items():
            walk(sub, path + [name])

    walk(_swarm_parser(), [])
    return found


def _node(verb: list[str]) -> argparse.ArgumentParser:
    parser = _swarm_parser()
    for word in verb:
        parser = _plain(parser, word)
    return parser


def _positionals(verb: list[str]) -> list[argparse.Action]:
    return [a for a in _node(verb)._actions
            if not a.option_strings and not isinstance(a, (argparse._SubParsersAction,
                                                           argparse._HelpAction))]


def ask_for(verb: list[str]) -> list[str]:
    """The positional arguments *verb* needs, by ``dest``, in argv order.

    A misuse case has to reach the handler to be a misuse of it: a verb
    argparse rejects for a missing argument never gets as far as the run-name
    check, so the case would measure argparse and not the verb.
    """
    return [a.dest for a in _positionals(verb) if a.nargs != 0]


def placeholders(verb: list[str]) -> dict[str, str]:
    """:func:`ask_for` as a dest -> starting value map."""
    return {dest: _PLACEHOLDER.get(dest, "x") for dest in ask_for(verb)}


def takes_variadic(verb: list[str]) -> bool:
    """Whether an extra positional would be absorbed rather than refused.

    ``wave friction`` and ``wave land`` take ``runs`` as ``nargs="*"``, so an
    extra word is a run name they are meant to accept; driving them with one
    would measure the flag, not the refusal.
    """
    return any(a.nargs in ("*", argparse.REMAINDER) for a in _positionals(verb))


#: The positionals that carry a NAME the verb looks up -- a run, a package, a
#: member. A misuse id goes into the first of these the verb has, because a
#: verb that names its run ``runs`` or its package ``package`` is asked the
#: same question as one that names it ``run``.
_NAME_DESTS = ("run", "runs", "package", "member")


def name_dest(verb: list[str]) -> str:
    """Which positional of *verb* a run name is written into, or ``""``."""
    for dest in ask_for(verb):
        if dest in _NAME_DESTS:
            return dest
    return ""


@dataclass
class Outcome:
    """What one misuse run produced, in the terms a person would judge it."""

    rc: int
    stdout: str = ""
    stderr: str = ""
    raised: str = ""
    state_before: dict = field(default_factory=dict)
    state_after: dict = field(default_factory=dict)

    @property
    def stderr_lines(self) -> list[str]:
        return [ln for ln in self.stderr.splitlines() if ln.strip()]

    @property
    def traceback(self) -> bool:
        return bool(self.raised) or _TRACEBACK in self.stdout or _TRACEBACK in self.stderr


def tree(root: Path) -> dict:
    """Every path under *root*, files by digest, dirs as ``dir``.

    The comparison a refusal has to survive: a verb that refuses after
    rewriting ``tasks.json`` has left a run that cannot be started again.
    """
    out: dict[str, str] = {}
    if not root.exists():
        return out
    for path in sorted(root.rglob("*")):
        rel = str(path.relative_to(root))
        if path.is_file():
            out[rel] = hashlib.sha256(path.read_bytes()).hexdigest()
        elif path.is_dir():
            out[rel + "/"] = "dir"
    return out


#: What a refusal's last stderr line looks like when it names the problem: the
#: product's own ``ERROR:`` prefix, or argparse's ``prog: error:`` line.
_REFUSAL_SHAPES = ("ERROR:", "error:", "Error:", "REFUSED:", "refused:")


def _last_line_names_it(stderr: str) -> bool:
    """Whether the LAST stderr line names a problem rather than trailing off.

    The last line, not a line count: argparse opens its refusal with a usage
    block and ends it with ``prog: error: <reason>``, which is the line a
    person reads and the one this rule holds. A verb that printed a usage
    block and nothing else would fail -- and so would one whose refusal ended
    with a list or a traceback tail.
    """
    for line in reversed([ln.strip() for ln in stderr.splitlines() if ln.strip()]):
        return any(shape in line for shape in _REFUSAL_SHAPES)
    return False


def judge_misuse(outcome: Outcome, *, what: str) -> list[str]:
    """Every way *outcome* fails to be a refusal, as prose; empty is a pass.

    Returned rather than asserted so one case reports all its problems at once
    and the same rules judge every verb.
    """
    bad: list[str] = []
    if outcome.traceback:
        bad.append(f"{what}: a traceback reached the user "
                   f"({outcome.raised or 'printed on stdout/stderr'})")
    if outcome.rc == 0:
        bad.append(f"{what}: exited 0 -- a caller cannot tell this refusal from "
                   f"success (stdout was {outcome.stdout.strip()[:160]!r})")
    if not outcome.stderr.strip():
        bad.append(f"{what}: said nothing on stderr, so the person is not told why "
                   f"(stdout was {outcome.stdout.strip()[:160]!r})")
    elif not _last_line_names_it(outcome.stderr):
        bad.append(f"{what}: the last line on stderr does not name the problem "
                   f"({outcome.stderr_lines[-1] if outcome.stderr_lines else ''!r})")
    if outcome.state_before != outcome.state_after:
        before, after = outcome.state_before, outcome.state_after
        added = sorted(set(after) - set(before))
        gone = sorted(set(before) - set(after))
        rewritten = sorted(k for k in before if k in after and before[k] != after[k])
        bad.append(f"{what}: the run's state changed during a refusal "
                   f"(added {added[:6]}, removed {gone[:6]}, rewritten {rewritten[:6]})")
    return bad


class Rig:
    """A tmp home, a tmp waves root and a git repo the verbs can be run against."""

    def __init__(self, child_env: dict | None = None) -> None:
        self._tmp = Path(tempfile.mkdtemp(prefix="swarm-misuse-"))
        self.home = self._tmp / "home"
        self.home.mkdir()
        self.waves = self._tmp / "waves"
        self.waves.mkdir()
        self.repo = self._tmp / "repo"
        self._make_repo(self.repo)
        #: Where a seeded member's worktree points: a dir no process holds, so
        #: nothing here can be killed or resumed by accident.
        self.worktree = self._tmp / "wt"
        self.worktree.mkdir()
        #: The environment a child of this rig is started with. The suite's
        #: ``child_env`` fixture, so a child that imports DELFIN resolves its
        #: ``~/.delfin`` sinks here and not in the operator's home.
        self._child_env = dict(child_env or {"PATH": os.environ.get("PATH", "")})
        self._saved: dict = {}

    @staticmethod
    def _make_repo(path: Path) -> None:
        path.mkdir(parents=True, exist_ok=True)
        env = {**os.environ,
               "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@example.org",
               "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@example.org"}
        for args in (["init", "-q", "-b", "main"],
                     ["config", "user.email", "t@example.org"],
                     ["config", "user.name", "t"]):
            subprocess.run(["git", *args], cwd=path, check=True, env=env)
        (path / "README").write_text("r\n")
        (path / ".gitignore").write_text("scratch/\n")
        subprocess.run(["git", "add", "."], cwd=path, check=True, env=env)
        subprocess.run(["git", "commit", "-qm", "init"], cwd=path, check=True, env=env)

    def __enter__(self) -> Rig:
        from delfin.agent.swarm import wave

        self._saved["home"] = os.environ.get("HOME")
        self._saved["settings"] = wave.settings
        self._saved["refuse_login"] = getattr(wave, "_refuse_on_a_login_node", None)
        os.environ["HOME"] = str(self.home)
        cfg = dict(wave._DEFAULTS,
                   waves_root=str(self.waves),
                   min_available_gb=0,
                   max_load_per_core=1e9,
                   harness="",
                   wait_max_s=0,
                   # The shipped slice is the live swarm's: ``wave
                   # emergency-stop`` driven twice stopped it (2026-12-27).
                   slice=f"delfin-test-{os.getpid()}.slice")
        wave.settings = lambda: dict(cfg)
        # A login node is a host property, and no case here is about one.
        if self._saved["refuse_login"] is not None:
            wave._refuse_on_a_login_node = lambda: None
        return self

    def __exit__(self, *exc) -> None:
        from delfin.agent.swarm import wave

        wave.settings = self._saved["settings"]
        if self._saved["refuse_login"] is not None:
            wave._refuse_on_a_login_node = self._saved["refuse_login"]
        if self._saved["home"] is None:
            os.environ.pop("HOME", None)
        else:
            os.environ["HOME"] = self._saved["home"]
        shutil.rmtree(self._tmp, ignore_errors=True)

    # -- running -------------------------------------------------------------

    def run(self, argv: list[str], *, stdin: str | None = None) -> Outcome:
        """Drive one ``swarm`` invocation through ``cli.main``."""
        from delfin.agent.cli import main

        out, err = io.StringIO(), io.StringIO()
        rc = 0
        raised = ""
        before = tree(self.waves)
        saved_stdin = sys.stdin
        try:
            sys.stdin = io.StringIO(stdin if stdin is not None else "")
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                try:
                    rc = int(main(["swarm", *argv]) or 0)
                except SystemExit as exc:
                    # argparse's own refusal: still what a person sees.
                    rc = exc.code if isinstance(exc.code, int) else 1
                except BaseException as exc:  # noqa: BLE001 -- a traceback IS the finding
                    raised = f"{type(exc).__name__}: {exc}"
                    err.write("".join(traceback.format_exception(exc)))
        finally:
            sys.stdin = saved_stdin
        return Outcome(rc=rc, stdout=out.getvalue(), stderr=err.getvalue(),
                       raised=raised, state_before=before, state_after=tree(self.waves))

    # -- seeding -------------------------------------------------------------

    def text_file(self, name: str, body: str) -> Path:
        path = self._tmp / name
        path.write_text(body)
        return path

    def tasks_file(self, name: str, tasks) -> Path:
        return self.text_file(name, json.dumps(tasks))

    def started_run(self, run: str = "r", tid: str = "m") -> None:
        """A run on disk with one member, written the way ``start`` writes it.

        Written directly rather than by ``start``: starting a member spawns a
        session, and no case here is about what a session does -- it is about
        what a verb answers when it is asked for something that is not there.
        """
        d = self.waves / run
        d.mkdir(parents=True, exist_ok=True)
        task = {"id": tid, "brief": "work", "base": "main"}
        (d / "tasks.json").write_text(json.dumps([task]))
        (d / "state.json").write_text(json.dumps({
            "repo": str(self.repo),
            "agents": {tid: {"pid": DEAD_PID, "worktree": str(self.worktree),
                             "branch": f"wave/{run}/{tid}",
                             "log": str(d / f"{tid}.log"),
                             "started": 0.0, "task": task}}}))
        (d / f"{tid}.log").write_text("")

    def finished_run(self, run: str = "f", tid: str = "m") -> None:
        """A run every one of whose tasks carries its ``.final`` marker."""
        self.started_run(run, tid)
        (self.waves / run / f"{tid}.final").write_text("done\n")

    def closed_run(self, run: str = "c", tid: str = "m") -> None:
        """A finished run a person closed (``zz-land.closed``)."""
        self.finished_run(run, tid)
        (self.waves / run / "zz-land.closed").write_text("closed\n")

    # -- the closed-pipe child -----------------------------------------------

    def closed_pipe_child(self, report: Path, argv: list[str]) -> subprocess.CompletedProcess:
        """Run *argv* in a child whose stdout is a pipe with no reader.

        A real EPIPE, not a stand-in: the reader end is closed before the
        child writes, so the verb's output is genuinely lost. The child writes
        what happened to *report* because its stdout cannot carry it, and
        exits normally so the flush at shutdown takes the same path the real
        ``delfin-agent`` does.

        The child's environment is ``child_env`` (the suite fixture) with the
        child's own waves root added -- never the raw environment. A child
        that imports DELFIN resolves its ``~/.delfin`` sinks against ``HOME``
        at import time, and this rig exists to keep every sink in a tmp
        directory (measured 2026-09-22: nine confirmation requests from suite
        children landed in the operator's real home).
        """
        env = dict(self._child_env)
        env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1])
        return subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "closed-pipe", str(report),
             json.dumps(argv), str(self.waves), str(self.home)],
            env=env, capture_output=True, text=True, timeout=180,
            cwd=str(Path(__file__).resolve().parents[1]))


def _closed_pipe_main(argv: list[str]) -> int:
    """``_swarm_misuse.py closed-pipe REPORT ARGV WAVES HOME`` -- the child.

    Kept in this module so the rig and the child cannot drift apart: the child
    is what :meth:`Rig.closed_pipe_child` launches, and it reads the same
    settings the rig sets.
    """
    report, verb_json, waves, home = argv[0], argv[1], argv[2], argv[3]
    verb = json.loads(verb_json)
    os.environ["HOME"] = home

    from delfin.agent.swarm import wave

    cfg = dict(wave._DEFAULTS, waves_root=waves, min_available_gb=0,
               max_load_per_core=1e9, harness="", wait_max_s=0,
               slice=f"delfin-test-{os.getpid()}.slice")
    wave.settings = lambda: dict(cfg)
    if hasattr(wave, "_refuse_on_a_login_node"):
        wave._refuse_on_a_login_node = lambda: None

    read_fd, write_fd = os.pipe()
    os.close(read_fd)                     # no reader: every write raises EPIPE
    os.dup2(write_fd, 1)
    os.close(write_fd)
    err = open(str(report) + ".stderr", "w")
    sys.stderr = err

    from delfin.agent.cli import main

    rc, raised = 0, ""
    try:
        rc = int(main(["swarm", *verb]) or 0)
    except SystemExit as exc:
        rc = exc.code if isinstance(exc.code, int) else 1
    except BaseException as exc:  # noqa: BLE001 -- a traceback IS the finding
        raised = f"{type(exc).__name__}: {exc}"
        err.write("".join(traceback.format_exception(exc)))
    err.flush()
    stderr_text = Path(str(report) + ".stderr").read_text(errors="replace")
    Path(report).write_text(json.dumps({"rc": rc, "raised": raised,
                                        "stderr": stderr_text}))
    # A normal exit, so the buffered stdout is flushed into the closed pipe at
    # shutdown -- which is exactly where a verb that ignores EPIPE is caught.
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "closed-pipe":
        raise SystemExit(_closed_pipe_main(sys.argv[2:]))
    raise SystemExit("usage: _swarm_misuse.py closed-pipe REPORT ARGV WAVES HOME")
