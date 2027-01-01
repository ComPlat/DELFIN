"""The one command a reproducibility bundle may re-run, and how it runs.

A bundle's manifest is untrusted input: a received bundle, or one edited
after export, can name any text as its recorded command. ``delfin repro
run`` therefore never hands that text to a shell. It accepts only the
plain form a DELFIN run records (``orca input.inp > output.out``,
``xtb mol.xyz --sp > out.log``) and runs it as the calculation policy runs
any calculation on this host:

* the program is xtb or orca, named bare and resolved to the INSTALLED
  file by
  ``calc_policy.trusted_program``. A file of that name inside the bundle,
  the scratch copy or a temp dir is not the program;
* the command passes ``calc_policy.judge_command`` on the scratch copy:
  its input exists, its charge and spin fit, and its cores, memory and
  wall time stay inside what this host runs without asking;
* the words carry no shell syntax at all. A separator, substitution,
  quote, glob or variable refuses the whole command, an argument holding
  ``/`` or ``..`` anywhere does too, and so does a redirection other than
  ``> name`` and ``2> name`` (or ``2>/dev/null``);
* the INPUT cannot start a program or read outside the scratch directory
  (``agent.calc_input_reach.input_reaches_out``: xtb's flag allow-list and its
  ``$external``/``$cmd`` deny, ORCA's ExtOpt/ProgExt/``%include``/path
  deny). The inputs are copied 0600, so no bundle file is executable;
* the child gets ``scrub.scrubbed_child_env``, not this process's
  environment, a thread count, a CPU binding on a login node
  (``calc_policy.bound_argv``) and a wall-time cap, and where the host has
  Landlock it runs inside the shell cage's Landlock helper
  (``agent/landlock_exec.py``): writes only in the scratch directory, the
  home credential locations hidden, no network.

Anything else is refused with the reason, and nothing runs.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

#: The programs a bundle may re-run: those whose inputs
#: ``calc_input_reach.input_reaches_out`` judges (not crest, which takes binary
#: paths on its command line, nor delfin, which reads a CONTROL tree).
RERUN_PROGRAMS = ("xtb", "orca")

#: The only assignments a recorded command may lead with.
_THREAD_ENV = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")

#: Longest recorded command considered at all.
_MAX_COMMAND_CHARS = 2000

#: Characters a shell gives meaning to. Any of them refuses the command;
#: ``>`` is handled separately, only in the two redirection forms.
_SHELL_SYNTAX = set(";&|`$()<{}[]*?!~#\\\"'")

_WORD = re.compile(r"[A-Za-z0-9_.,:=+@%/-]+")
_PLAIN_NAME = re.compile(r"[A-Za-z0-9_.,+@%-]+")


class CommandRefused(ValueError):
    """The recorded command is not one a bundle may re-run."""


@dataclass
class Plan:
    """A recorded command taken apart into what will run."""

    program: str
    args: list
    stdout: Optional[str] = None
    stderr: Optional[str] = None
    threads: dict = field(default_factory=dict)
    text: str = ""


def _target(word: str, *, allow_devnull: bool) -> str:
    if allow_devnull and word == "/dev/null":
        return word
    if not _PLAIN_NAME.fullmatch(word) or word in (".", ".."):
        raise CommandRefused(
            f"redirection target {word!r} is not a plain file name in the "
            "scratch directory")
    return word


def parse(command) -> Plan:
    """The :class:`Plan` of ``command``, or :class:`CommandRefused`."""
    if not isinstance(command, str) or not command.strip():
        raise CommandRefused("the recorded command is not a text")
    if len(command) > _MAX_COMMAND_CHARS:
        raise CommandRefused("the recorded command is longer than "
                             f"{_MAX_COMMAND_CHARS} characters")
    if any(ord(c) < 32 or 0x7F <= ord(c) <= 0x9F for c in command):
        raise CommandRefused("the recorded command carries a control "
                             "character (a newline is a second command)")
    bad = sorted(set(command) & _SHELL_SYNTAX)
    if bad:
        raise CommandRefused("the recorded command carries shell syntax "
                             f"({' '.join(bad)}); only a plain calculation "
                             "command is re-run")
    words = command.split()
    threads: dict = {}
    while words and "=" in words[0] and not words[0].startswith("-"):
        name, _, value = words.pop(0).partition("=")
        if name not in _THREAD_ENV or not value.isdigit() or int(value) < 1:
            raise CommandRefused(f"the assignment {name}= is not a thread "
                                 "count; no other variable may be set")
        threads[name] = value
    if not words:
        raise CommandRefused("the recorded command names no program")
    program = words.pop(0)
    if program not in RERUN_PROGRAMS:
        raise CommandRefused(
            f"{program!r} is not a calculation program a bundle may re-run "
            f"({', '.join(RERUN_PROGRAMS)}, named bare)")
    plan = Plan(program=program, args=[], threads=threads, text=command)
    i = 0
    while i < len(words):
        w = words[i]
        m = re.fullmatch(r"(1?>|2>)(.*)", w)
        if m:
            target = m.group(2)
            if not target:
                i += 1
                if i >= len(words):
                    raise CommandRefused("a redirection names no file")
                target = words[i]
            if ">" in target:
                raise CommandRefused("only '> name' and '2> name' "
                                     "redirections are re-run")
            if m.group(1) == "2>":
                if plan.stderr is not None:
                    raise CommandRefused("stderr is redirected twice")
                plan.stderr = _target(target, allow_devnull=True)
            else:
                if plan.stdout is not None:
                    raise CommandRefused("stdout is redirected twice")
                plan.stdout = _target(target, allow_devnull=False)
            i += 1
            continue
        if ">" in w or not _WORD.fullmatch(w):
            raise CommandRefused(f"the word {w!r} is not a plain argument")
        if "/" in w or ".." in w:
            raise CommandRefused(f"the argument {w!r} holds a path "
                                 "separator or '..'; only names of files "
                                 "in the scratch directory are re-run")
        plan.args.append(w)
        i += 1
    return plan


def admit(plan: Plan, scratch: Path, *, untrusted=(),
          resolve_program: Optional[Callable[[str], Optional[str]]] = None,
          wall_s: float = 1800.0, uncaged: bool = False) -> tuple[list, dict]:
    """``(argv, env)`` to run ``plan`` in ``scratch``, or CommandRefused.

    ``resolve_program`` maps a bare program name to the file that runs;
    the default is ``calc_policy.trusted_program`` with ``scratch`` and
    ``untrusted`` (the bundle) as directories the program may not sit in.
    """
    from delfin.agent import calc_policy as cp
    from delfin.agent.scrub import scrubbed_child_env

    if cage_kind() != "landlock" and not uncaged:
        raise CommandRefused(
            "no process cage on this host (Landlock unavailable): a received "
            "bundle's inputs would run unconfined; pass --uncaged to accept that")
    if resolve_program is None:
        def resolve_program(name: str) -> Optional[str]:
            return cp.trusted_program(
                name, untrusted=(str(scratch),) + tuple(str(u) for u in untrusted))
    exe = resolve_program(plan.program)
    if not exe:
        raise CommandRefused(
            f"{plan.program}: no installed program of that name on PATH "
            "(a file in the bundle, the scratch copy or a temp dir does not "
            "count)")
    kind = cp.host_kind()
    verdict = cp.judge_command(
        [plan.text], scratch, lambda _seg: False, tool_wall_s=wall_s,
        kind=kind, program_trusted=lambda _n: True)
    if not (verdict.calculation and verdict.admit):
        raise CommandRefused(verdict.reason or
                             "the calculation policy does not admit it")
    from delfin.agent.calc_input_reach import input_reaches_out

    reach = input_reaches_out(plan.program, plan.args, scratch)
    if reach:
        raise CommandRefused(reach)
    env = scrubbed_child_env(lambda: str(scratch))
    threads = dict(plan.threads)
    if not threads:
        threads["OMP_NUM_THREADS"] = str(cp.default_threads(kind, env))
    env.update(threads)
    argv = cp.bound_argv([exe, *plan.args], cp.unasked_cpu_set(kind))
    return caged(argv, scratch), env


def cage_kind() -> str:
    """``landlock`` when the shell cage's Landlock helper works here, else
    ``none`` (the input rules and the scrubbed environment still hold)."""
    try:
        from delfin.agent import shell_sandbox
        return "landlock" if shell_sandbox._landlock_functional() else "none"
    except Exception:
        return "none"


def caged(argv: list, scratch: Path) -> list:
    """``argv`` under the Landlock helper: writes only in ``scratch`` (and
    /dev), the home credential locations hidden, no network. Unchanged
    where the host has no Landlock."""
    if cage_kind() != "landlock":
        return list(argv)
    import sys

    from delfin.agent import landlock_exec, shell_sandbox
    root = str(Path(scratch).resolve())
    out = [sys.executable, "-I", str(Path(landlock_exec.__file__).resolve()),
           "--write", root, "--tmpdir", root]
    for h in shell_sandbox._home_secret_paths():
        out += ["--hide", h]
    return out + ["--net", "none", "--strict", "0", "--", *argv]
