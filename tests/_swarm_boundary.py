"""Shared machinery for ``test_every_swarm_verb_survives_misuse``.

The point of this module is that the misuse rows are **derived from the
parser**, never hand-listed: a verb added to ``cli_swarm.configure_parser``
without a misuse row makes the test fail, because the walk finds it and no
row covers it.

Two things are shared with the test:

* :func:`verbs` walks ``cli.build_parser()`` and returns one
  :class:`Verb` per ``swarm`` / ``swarm wave`` subcommand, carrying the
  positional names and ``--flags`` argparse itself declared. A verb's
  misuse case is then built from its own surface, not from a table.
* :func:`misuse_cases` turns a :class:`Verb` into the misuse invocations
  the package names: unknown ids, ids that are paths or carry ``..``, a
  space or a newline, missing/malformed input files, unknown arguments,
  and a closed stdout.

:func:`run_probe` drives ``cli.main`` in a subprocess whose ``HOME`` and
``DELFIN_SCRATCH_STATE`` are the test's tmp directory, so nothing here
touches the developer's own ``~/.delfin`` or ``~/delfin-waves``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
from dataclasses import dataclass, field
from pathlib import Path

#: Positional names whose value the wave module's own ``_ID`` accepts, in
#: the order a verb declares them. ``run``/``member`` are the two names the
#: package's precondition cases turn on.
_RUN_NAMES = ("run", "runs", "pr")
_MEMBER_NAMES = ("member", "tid")

#: The ways a person can get an id wrong. Each is (label, value). ``../evil``
#: and ``sub/dir`` escape the run directory; ``a..b`` carries the traversal
#: marker without being a path; the last two carry whitespace, which no id
#: may hold and which a shell-splitting bug would hide.
BAD_IDS = (
    ("path", "../evil"),
    ("nested_path", "sub/dir"),
    ("dotdot", "a..b"),
    ("space", "a b"),
    ("newline", "a\nb"),
)

#: The value of an id that names a run (or member) that was never started.
UNKNOWN_ID = "nosuchrun"

#: A tasks/spec/queue file that is not there.
MISSING_FILE = "missing.json"


@dataclass
class Verb:
    """One subcommand of ``swarm`` or ``swarm wave``, as argparse declares it."""

    group: str                      # "swarm" or "wave"
    name: str                       # the subcommand word
    positionals: tuple[str, ...] = ()   # required positionals, in order
    optional_positionals: tuple[str, ...] = ()
    flags: tuple[str, ...] = ()          # "--flag" spellings (no value ones)
    takes_file: tuple[str, ...] = field(default_factory=tuple)

    @property
    def path(self) -> list[str]:
        """The argv prefix that selects this verb."""
        return ["swarm", self.name] if self.group == "swarm" else \
               ["swarm", "wave", self.name]

    @property
    def label(self) -> str:
        return "/".join(self.path)

    def required(self) -> list[str]:
        """One placeholder value per required positional."""
        out = []
        for name in self.positionals:
            out.append(name)
        return out

    def with_run(self, value: str, member: str | None = None) -> list[str] | None:
        """The verb's argv with every run positional set to ``value``.

        ``None`` when the verb takes no run positional at all: such a verb
        has no precondition on a run and is covered by the other classes.
        """
        args = []
        used_run = False
        used_member = False
        for name in self.positionals:
            if name in _RUN_NAMES:
                args.append(value)
                used_run = True
            elif name in _MEMBER_NAMES:
                args.append(member if member is not None else "m1")
                used_member = True
            else:
                args.append(_placeholder(name))
        if not used_run:
            return None
        # A verb that takes a member but no run is not a thing in this tree;
        # one that takes a run but no member still wants the member set for
        # the member-specific rows, which only exist when it declares one.
        del used_member
        return args

    def takes_a_run(self) -> bool:
        return any(n in _RUN_NAMES for n in self.positionals)

    def takes_a_member(self) -> bool:
        return any(n in _MEMBER_NAMES for n in self.positionals)


def _placeholder(name: str) -> str:
    """A value for a positional that is not a run/member id."""
    if name in ("tasks", "spec", "findings", "queue"):
        return MISSING_FILE
    if name == "why":
        return "a reason"
    if name == "goal":
        return "ship it"
    if name in ("n", "pr"):
        return "1"
    return "x"


def _subparsers(parser):
    """The {name: parser} of a parser's subcommands, or {}."""
    for action in parser._actions:
        if hasattr(action, "choices") and isinstance(action.choices, dict):
            return action.choices
    return {}


def _verb_from(parser, group: str, name: str) -> Verb:
    """Read one verb's surface off its own argparse parser."""
    positionals, optional, flags = [], [], []
    for action in parser._actions:
        if action.dest in ("help", "swarm_cmd", "wave_cmd"):
            continue
        opts = [o for o in action.option_strings]
        if opts:
            # Only store_true-style flags (no value) are safe to append
            # without inventing an argument for them.
            if not action.nargs and action.const is not None:
                flags.append(opts[0])
            continue
        if action.required or action.nargs in (None, 1):
            (positionals if action.required or not action.nargs
             else optional).append(action.dest)
        else:
            optional.append(action.dest)
    return Verb(group=group, name=name, positionals=tuple(positionals),
                optional_positionals=tuple(optional), flags=tuple(flags))


def verbs() -> list[Verb]:
    """Every ``swarm`` and ``swarm wave`` verb, walked out of the parser.

    This is the anti-hand-list: the test asserts this returns the same set
    as the parser, so a new verb is a new row or a failure.
    """
    from delfin.agent.cli import build_parser
    top = _subparsers(build_parser())
    swarm = top["swarm"]
    out = []
    for name, sub in sorted(_subparsers(swarm).items()):
        out.append(_verb_from(sub, "swarm", name))
        if name == "wave":
            for wname, wsub in sorted(_subparsers(sub).items()):
                out.append(_verb_from(wsub, "wave", wname))
    return out


@dataclass
class Case:
    """One misuse invocation and what the test expects of it."""

    verb: str            # the verb's label, for the report
    kind: str            # the misuse class, for the report
    argv: list[str]
    expect_file_before: Path | None = None


def misuse_cases(verb: Verb, home: Path) -> list[Case]:
    """The misuse invocations for one verb.

    Built from the verb's own declared surface, so a verb that takes an id
    gets the id cases and a verb that takes no arguments gets the argument
    cases -- never a row that does not fit the verb.
    """
    cases: list[Case] = []

    # 1. Extra / unknown arguments: every verb can be given one.
    cases.append(Case(verb.label, "unknown_argument",
                      [*verb.path, *verb.required(), "--definitely-not-a-flag"]))

    # 2. A run that does not exist, for every verb that takes one.
    base = verb.with_run(UNKNOWN_ID) if verb.takes_a_run() else None
    if base is not None:
        cases.append(Case(verb.label, "unknown_run", [*verb.path, *base]))
        if verb.takes_a_member():
            cases.append(Case(verb.label, "unknown_member",
                              [*verb.path, *verb.with_run(UNKNOWN_ID, "nomember")]))

    # 4. Ids that are paths, carry "..", or whitespace.
    for label, value in BAD_IDS:
        args = verb.with_run(value) if verb.takes_a_run() else None
        if args is None:
            break
        cases.append(Case(verb.label, f"id_{label}", [*verb.path, *args]))

    # 5. A file argument that is not there / is malformed.
    if "tasks" in verb.positionals or "spec" in verb.positionals:
        args = []
        for name in verb.positionals:
            args.append(MISSING_FILE if name in ("tasks", "spec")
                        else (UNKNOWN_ID if name in _RUN_NAMES else "m1"))
        cases.append(Case(verb.label, "missing_file", [*verb.path, *args]))
        bad = home / "malformed.json"
        bad.write_text("{not json", encoding="utf-8")
        args = [str(bad) if n in ("tasks", "spec") else
                (UNKNOWN_ID if n in _RUN_NAMES else "m1")
                for n in verb.positionals]
        cases.append(Case(verb.label, "malformed_file", [*verb.path, *args]))

    return cases


_RUNNER = textwrap.dedent("""
    import json, sys
    from delfin.agent import cli
    rc = cli.main(json.loads(sys.argv[1]))
    sys.exit(rc if isinstance(rc, int) else 0)
""")


def run_probe(argv: list[str], home: Path, *, close_stdout: bool = False,
              timeout: float = 120.0) -> subprocess.CompletedProcess:
    """Drive ``cli.main(argv)`` in a child process with a private HOME."""
    env = dict(os.environ)
    env["HOME"] = str(home)
    env["DELFIN_SCRATCH_STATE"] = str(home / ".delfin-state")
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1])
    env.pop("DELFIN_SWARM_RUN", None)
    env.pop("DELFIN_AGENT_LABEL", None)
    kwargs = {}
    if close_stdout:
        # A closed pipe: the reader went away. stdout is dropped, stderr is
        # captured, so the verb's explanation still reaches the test.
        kwargs["stdout"] = subprocess.DEVNULL
    else:
        kwargs["capture_output"] = True
    done = subprocess.run([sys.executable, "-c", _RUNNER, json.dumps(argv)],
                          text=True, env=env,
                          cwd=str(home), timeout=timeout, **kwargs)
    # One shape for the caller: a dropped stdout reads as empty, never None.
    if done.stdout is None:
        done.stdout = ""
    if done.stderr is None:
        done.stderr = ""
    return done


def tree(root: Path) -> dict[str, int]:
    """Every path under ``root`` with its size: the state before/after check.

    A misuse must leave this unchanged. ``_state_lock`` creates the run
    directory, so a traversal id that reaches it is visible here.

    A lock file is not state: ``_flock`` creates ``.state.lock`` for any
    locked access to a run that exists, whether or not the access was a
    misuse, and what it holds is a lock. The directory carrying it still
    shows, so a traversal that mkdirs a run stays visible.
    """
    out: dict[str, int] = {}
    if not root.exists():
        return out
    for p in sorted(root.rglob("*")):
        try:
            rel = str(p.relative_to(root))
            if p.name.endswith(".lock"):
                continue
            out[rel] = p.stat().st_size if p.is_file() else -1
        except OSError:
            out[str(p.relative_to(root))] = -2
    return out


__all__ = ["verbs", "misuse_cases", "run_probe", "tree", "waves_root",
           "Verb", "Case", "BAD_IDS", "UNKNOWN_ID", "MISSING_FILE",
           "os", "sys", "Path"]


def waves_root(home: Path) -> Path:
    """Where ``wave.root()`` points for this HOME."""
    return home / "delfin-waves"
