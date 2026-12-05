"""``delfin-agent bench public-terminal`` — the CLI half of the adapter.

Two entry points, and only these two: ``add_parser`` registers the action on
the ``bench`` subparser and ``cli`` runs it. Everything else lives in the
sibling modules, so ``cli.py`` gains one registration line and one dispatch
line and nothing else (see its comment at the call site).

The two sub-commands answer two different questions:

``run``   prepare each task's container, let the agent work, accept its
          verdict, and write the rows.
``list``  what ``load_tasks`` sees under a root, and which of those a seed
          and a count would select. Read-only, and the one command a person
          can run before committing to a container round.

``--arm``
---------
``agent`` (default) is the DELFIN agent in the container. ``plain`` is the
control arm: the same container, the same credential, the same tests, and a
plain loop driving the model instead of the agent. The control arm lives in
another package (it owns ``plain_loop.py``); when it is not installed this
command refuses by NAME rather than falling back to the agent arm — an arm
labelled "plain" that silently ran the agent is not a control, it is a
duplicate, and it would swamped a comparison with a false null result.
"""

from __future__ import annotations

import argparse
import json
import os
import stat
import sys
from pathlib import Path

from . import terminal_task_suite as _suite
from .accept import public_terminal as _accept
from .setup import public_terminal as _setup

ARMS = ("agent", "plain")


def add_parser(bench_sub) -> None:
    """Register ``public-terminal`` (and its ``run``/``list``) on ``bench_sub``."""
    pt = bench_sub.add_parser(
        "public-terminal",
        help=("Run a terminal-task suite: each task's agent runs inside the "
              "task's own container and is scored by the task's own tests"),
        description=(
            "A terminal task is a directory with an instruction file, an "
            "environment.json and tests/.\n\n"
            "  delfin-agent bench public-terminal list --root DIR [--seed N "
            "--count N]\n"
            "  delfin-agent bench public-terminal run --root DIR\n\n"
            "The agent is installed into the task's container from the "
            "agent-only wheel named by $DELFIN_AGENT_WHEEL (a local path, "
            "never a registry), the credential is copied from the attempt's "
            "own HOME, and the task's tests/ decide the score. A runtime "
            "that cannot run them is UNMEASURED, never a failure."),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ptsub = pt.add_subparsers(dest="pt_action", required=False)

    def _shared(p: argparse.ArgumentParser) -> None:
        p.add_argument("--root", default="", required=True,
                       help="Directory holding one sub-directory per task")
        p.add_argument("--arm", default="agent", choices=list(ARMS),
                       help=("agent (default) = DELFIN agent in the container; "
                             "plain = the control arm (plain loop)"))
        p.add_argument("--runtime", default="auto",
                       help=("Container runtime: auto (default) | "
                             + " | ".join(_setup.RUNTIMES)))
        p.add_argument("--seed", type=int, default=0,
                       help="Sampling seed for --count (default 0)")

    pt_list = ptsub.add_parser("list",
                               help="Show the tasks a root holds (read-only)")
    _shared(pt_list)
    pt_list.add_argument("--count", type=int, default=0,
                         help="If >0, show the subset this seed would pick")
    pt_list.add_argument("--json", action="store_true",
                         help="Emit JSON instead of lines")
    pt_list.set_defaults(bench_action="public-terminal", pt_action="list")

    pt_run = ptsub.add_parser("run",
                              help="Run the selected tasks and write the rows")
    _shared(pt_run)
    pt_run.add_argument("--count", type=int, default=0,
                        help="Run only this many tasks (0 = all; drawn with "
                             "--seed, so a subset is reproducible)")
    pt_run.add_argument("--out", default="",
                        help=("JSON file to write the rows to (default: "
                              "$home/attempt/rows.json under the attempt "
                              "home)"))
    pt_run.set_defaults(bench_action="public-terminal", pt_action="run")

    pt.set_defaults(bench_action="public-terminal", pt_action="list")


def _load(args: argparse.Namespace) -> list:
    root = Path(str(getattr(args, "root", "") or "")).expanduser()
    tasks = _suite.load_tasks(root)
    if not tasks:
        print(f"No terminal tasks under {root} — a task needs an instruction "
              "file, environment.json and tests/", file=sys.stderr)
        return []
    count = int(getattr(args, "count", 0) or 0)
    if count > 0:
        tasks = _suite.select_subset(tasks, int(getattr(args, "seed", 0) or 0),
                                     count)
    return tasks


class AttemptHomeRefused(ValueError):
    """A named attempt home this run will not write a credential into.

    A refusal is not a crash: ``cmd_run`` prints it and returns the module's
    own exit code for "I did not run", the same as an unreadable task root.
    """


def _symlink_message(home: Path, part: Path) -> str:
    """The refusal for an attempt home reached through ``part``."""
    where = ("is a symlink" if part == home
             else f"is reached through the symlink {part}")
    return (f"The attempt home {home} {where}. An attempt's credential is "
            "written there and read back, so a link would let whoever made it "
            "choose the directory. Name a real directory in "
            "$DELFIN_ATTEMPT_HOME (or unset it for a fresh private one).")


def _named_attempt_home(named: str) -> Path:
    """Check a directory named in ``$DELFIN_ATTEMPT_HOME`` and return it.

    Raises ``AttemptHomeRefused`` rather than ``SystemExit``: an exit whose
    code is the message text reports exit status 1 with the reason on no
    channel a caller reads, and leaves the module's other refusals (exit 2,
    reason on stderr) looking like a different kind of failure.
    """
    home = Path(named).expanduser()
    # A link can be an ANCESTOR: ``home.is_symlink()`` alone accepts
    # ``link/attempt-home``, where ``link`` is what chooses the directory, and
    # the credential is then written wherever it points. What makes an
    # ancestor a risk is another user being able to put it there, so the walk
    # goes up to the highest directory group or others can write into -- the
    # boundary of what this user chose -- and refuses a link at or below it.
    # Above that boundary a link is the administrator's layout (a host whose
    # ``/tmp`` is a link), not a plant.
    if home.is_symlink():
        raise AttemptHomeRefused(_symlink_message(home, home))
    parts = list(home.parents)
    boundary = -1
    for index, part in enumerate(parts):
        try:
            mode = part.lstat().st_mode
        except OSError:
            continue                    # does not exist yet: nothing to follow
        if mode & (stat.S_IWGRP | stat.S_IWOTH):
            boundary = index            # someone else could have written here
    for part in parts[:boundary + 1]:
        if part.is_symlink():
            raise AttemptHomeRefused(_symlink_message(home, part))
    if home.exists():
        st = home.stat()
        if not stat.S_ISDIR(st.st_mode):
            raise AttemptHomeRefused(
                f"The attempt home {home} is not a directory.")
        if st.st_uid != os.getuid():
            raise AttemptHomeRefused(
                f"The attempt home {home} belongs to another user (uid "
                f"{st.st_uid}, this run is uid {os.getuid()}). Its credential "
                "would come from a directory this run does not control.")
        if st.st_mode & (stat.S_IRWXG | stat.S_IRWXO):
            raise AttemptHomeRefused(
                f"The attempt home {home} is readable or writable by group or "
                f"others (mode {oct(st.st_mode & 0o777)}). An attempt's "
                "credential is written there: use a directory only this user "
                "can enter (0700), or unset $DELFIN_ATTEMPT_HOME for a fresh "
                "private one.")
    return home


def _attempt_home() -> Path:
    """Where an attempt keeps its own HOME, credentials and work tree.

    Not the user's home: an attempt's credential is the benchmark account's
    and its work tree is disposable. ``$DELFIN_ATTEMPT_HOME`` names it when
    the harness sets one, else a fresh private directory is created.

    The default used to be the FIXED path ``<tmp>/delfin-bench-public-terminal``.
    The attempt's credential is written under it and read back from it, so a
    directory another user could pre-create -- in a world-writable ``/tmp``,
    which is what ``tempfile.gettempdir()`` names on most hosts -- was a way
    to plant ``credentials.json`` or to point ``attempt/work`` at a tree of
    their choosing with a symlink. The path is now ``mkdtemp`` (0700, a name
    nobody can predict) and a named directory is accepted only when it is
    reached without following a link, is a real directory, is owned by the
    caller, and carries no group or other bits. Anything else is refused by
    name rather than used, because a benchmark whose credential came from
    someone else's directory measures something other than the model.

    Cost: one ``mkdtemp`` per run (one per invocation, not per task).
    """
    import tempfile

    named = os.environ.get("DELFIN_ATTEMPT_HOME", "")
    if not named:
        return Path(tempfile.mkdtemp(prefix="delfin-bench-public-terminal-"))
    return _named_attempt_home(named)


def _arm_runner(arm: str):
    """The module that drives the model inside the container, by arm name."""
    if arm == "agent":
        return _setup.prepare
    if arm == "plain":
        try:
            from ..setup import plain_loop  # type: ignore[attr-defined]
        except ImportError:
            return None
        return plain_loop.prepare
    return None


def cmd_run(args: argparse.Namespace) -> int:
    tasks = _load(args)
    if not tasks:
        return 2
    arm = str(getattr(args, "arm", "agent") or "agent")
    runner = _arm_runner(arm)
    if runner is None:
        print(f"The {arm!r} arm is not installed (its module is absent, "
              "another package owns it). Refusing rather than running the "
              "agent arm under this label: an arm named 'plain' that ran "
              "the agent is not a control.", file=sys.stderr)
        return 2

    try:
        home = _attempt_home()
    except AttemptHomeRefused as exc:
        print(str(exc), file=sys.stderr)
        return 2
    # 0700: the credential is written under this directory. A named attempt
    # home may not exist yet, and the default mode a bare mkdir leaves
    # (0775 under a permissive umask) is one the check in ``_attempt_home``
    # refuses on the next run -- so the mode is set here, not inherited.
    home.mkdir(parents=True, exist_ok=True, mode=0o700)
    try:
        home.chmod(0o700)      # an already-existing directory: tighten it
    except OSError:
        pass
    rows: list[dict] = []
    for task in tasks:
        attempt = runner(task, home, runtime=getattr(args, "runtime", "auto"))
        row = {
            "task": task.id,
            "arm": arm,
            "image": attempt.image,
            "runtime": attempt.runtime,
            "environment": task.environment_fingerprint(),
        }
        if attempt.workdir is None:
            row.update(score=None, outcome="unmeasured", reason=attempt.reason)
            rows.append(row)
            continue
        verdict = _accept.accept(task, attempt.workdir,
                                 runtime=getattr(args, "runtime", "auto"))
        row.update(score=verdict.score,
                   outcome=("unmeasured" if verdict.unmeasured
                            else ("pass" if verdict.passed else "fail")),
                   reason=verdict.reason)
        rows.append(row)
        # the attempt is over: empty the container as its own user, remove
        # it, and remove the attempt's private work dir so nothing the
        # agent left behind reaches the next attempt
        _setup.cleanup_attempt(getattr(args, "runtime", "auto"),
                               _setup.attempt_container_name(attempt.workdir),
                               attempt.workdir, list(attempt.commands))

    out = Path(str(getattr(args, "out", "") or "")
               or (home / "rows.json")).expanduser()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")

    scored = [r for r in rows if r["score"] is not None]
    passed = sum(1 for r in scored if r["score"] == 1.0)
    unmeasured = len(rows) - len(scored)
    print(f"{len(rows)} tasks, {len(scored)} measured, {passed} passed, "
          f"{len(scored) - passed} failed, {unmeasured} unmeasured")
    for r in rows:
        print(f"  {r['task']:<28} {r['outcome']:<10} {r['reason'][:90]}")
    print(f"\nrows: {out}")
    return 0


def cmd_list(args: argparse.Namespace) -> int:
    tasks = _load(args)
    if not tasks:
        return 2
    if getattr(args, "json", False):
        print(json.dumps([{"id": t.id, "image": t.image,
                           "environment": t.environment_fingerprint()}
                          for t in tasks], indent=2))
        return 0
    for t in tasks:
        print(f"  {t.id:<28} {t.image or '(no image)':<32} "
              f"{t.instruction.splitlines()[0][:50] if t.instruction.strip() else ''}")
    print(f"\n{len(tasks)} tasks")
    return 0


def cli(args: argparse.Namespace) -> int:
    """Dispatch ``bench public-terminal`` on its own ``pt_action``."""
    action = getattr(args, "pt_action", "") or "list"
    if action == "run":
        return cmd_run(args)
    if action == "list":
        return cmd_list(args)
    print(f"Unknown public-terminal action: {action}", file=sys.stderr)
    return 2


__all__ = ["ARMS", "add_parser", "cli", "cmd_list", "cmd_run"]
