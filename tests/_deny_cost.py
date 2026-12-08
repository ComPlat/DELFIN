"""One measure for the cost of a gate pattern, shared by its tests.

Input: a callable and a line; output: the CPU seconds it spends on that line.
Input: two lines whose lengths differ by a known factor; output: how much the
cost grew between them. That ratio is what tells a linear pattern from a
quadratic one, and it is measured on the machine that runs the test, so a
loaded or a slow host moves both numbers together.

Why a ratio and not a wall-clock bound: a shipped test asserted
``< 1.0 s`` and flaked in CI at ``1.8 s`` while nothing was slow. A second
bound in seconds would flake the same way. ``time.process_time`` also stops
the measurement from including time the process spent descheduled, which is
most of what a busy CI runner adds.

Why a mutation test alongside: a check that passes is only evidence if a
failing case would fail it. :data:`CATASTROPHIC_REFERENCE` is therefore
measured by the same instrument in the tests that use it -- a pattern that
really does backtrack has to be convicted, or the instrument measures
nothing.

The corpus is built from the shapes a backtracking engine finds ambiguous,
not from the shapes the current patterns happen to have: long runs of a
separator, of a repeated ``ab`` token, of nested openers, and long runs of
the literal words a pattern requires. That last one matters -- a pattern
anchored behind ``curl`` cannot be pushed into its expensive branch by
separators alone, so a corpus without the word reports "linear" for a
pattern that hangs on real text.
"""
from __future__ import annotations

import ast
import contextlib
from pathlib import Path
import re
import signal
import time
from typing import Callable, Iterable, Sequence

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent

#: How many times a span is timed; the cheapest run is the one that was not
#: interrupted, so a scheduler hiccup cannot make a linear pattern look slow.
REPEATS = 3

#: The fetch-and-run pattern as it stood before the repair, kept as the
#: reference a quadratic pattern has to be convicted against. ``[^;&]*``
#: matches the ``|`` the group then also consumes, so every split of a pipe
#: run is tried: ``curl u |a |a |a ... sh`` costs 2**n.
CATASTROPHIC_REFERENCE = re.compile(
    r"\b(?:curl|wget)\b[^;&]*\|(?:[^;&]*\|)*"
    r"\s*(?:sh|bash|zsh|python3?|perl|ruby|node)\b", re.IGNORECASE)

#: Growth from ``n`` to ``4n`` that a linear pattern cannot exceed and a
#: quadratic one cannot stay under. Linear is 4; quadratic is 16.
LINEAR_RATIO_MAX = 8.0

#: One measured line may not exceed this, as an absolute backstop. The corpus
#: is ~4 kB a line and a linear pattern reads it in well under a millisecond,
#: so this is three orders of magnitude of head room: no CI load reaches it,
#: and the exponential pattern passes it by seconds.
CPU_CEILING_S = 0.5


#: The longest a single measurement may run before it is abandoned, in wall
#: seconds. Every other bound in this module is a CEILING -- it says what a
#: passing number looks like -- and a ceiling cannot stop a pattern that does
#: not come back at all: a run of ``|a`` tokens costs 2**n, and n=30 is a day.
#: On the unrepaired tree the ratio test did not FAIL, it hung, and a RED test
#: that hangs is not red: it is an interrupted run that says nothing about
#: the cases after it.
#:
#: Wall clock, not CPU: the point is to stop waiting, and a busy machine is
#: exactly when it has to fire. That is safe only because it is not a
#: threshold a passing case can approach -- a linear pattern answers the whole
#: 4 kB corpus in microseconds, so this fires on nothing but a pattern that
#: costs seconds already.
FAULT_S = 5.0


class PatternHangs(Exception):
    """A pattern did not answer inside :data:`FAULT_S` seconds."""


def _raise_fault(_signum, _frame):
    raise PatternHangs(f"no answer within {FAULT_S}s")


@contextlib.contextmanager
def fault(seconds: float = FAULT_S):
    """Interrupt the block after ``seconds`` of wall clock.

    On a platform without ``SIGALRM`` the block runs without the guard --
    the measurement still happens, it is just unbounded, and the caller's
    own ceiling is what reports a problem. Not a skip: the case runs.
    """
    if not hasattr(signal, "SIGALRM"):
        yield
        return
    previous = signal.signal(signal.SIGALRM, _raise_fault)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def cpu_seconds(fn: Callable[[str], object], text: str) -> float:
    """The CPU seconds ``fn(text)`` spends, over :data:`REPEATS` runs.

    Raises :class:`PatternHangs` when a single run does not answer inside
    :data:`FAULT_S`. A pattern that never returns has no cost to report, and
    waiting for it would report nothing about anything else either.
    """
    best = float("inf")
    for _ in range(REPEATS):
        with fault():
            start = time.process_time()
            fn(text)
            best = min(best, time.process_time() - start)
    return best


def growth_ratio(fn: Callable[[str], object], small: str,
                 large: str) -> tuple[float, float, float]:
    """``(ratio, small_seconds, large_seconds)`` between two lines.

    The lines are cut from the SAME shape, so the only difference between
    them is their length: a factor of four in length is a factor of four in
    cost for a linear pattern, and sixteen for a quadratic one.
    """
    t_small = cpu_seconds(fn, small)
    t_large = cpu_seconds(fn, large)
    return t_large / max(t_small, 1e-6), t_small, t_large


def corpus(n: int) -> list[str]:
    """Adversarial lines at scale ``n``, one per shape worth measuring.

    Each entry is a line the gate can really be handed: the agent composes
    shell text, so a multi-kilobyte argument is ordinary. ``n`` sets the
    number of repetitions, so ``corpus(n)`` and ``corpus(4 * n)`` are the
    same shapes at two lengths.
    """
    return [
        # a long run of git's own options, which the option group consumes
        "git " + "--a " * n + "x",
        "git " + "-C " * n + "x",
        "git " + "-c x " * n + "y",
        "git " + "--git-dir=x " * n + "x",
        # the same, with the quotes the option group also accepts: the
        # nesting of `[^"']*` inside a repeated group is the shape that
        # squared the group once already
        "git " + '"a' * n + "x",
        "git " + '"a" ' * n + "x",
        "git " + "'a " * n + "x",
        # fetch-and-run, immediate and through extra stages
        "curl u " + "|" * (2 * n),
        "curl u " + "|a " * n + "sh",
        "curl u " + "|a " * n + "| sh",
        "curl u " + "|a " * n + "| python3",
        "curl " + "a " * n + "x",
        "curl " + "a" * (4 * n) + " x",
        "wget " + "a " * n + "x",
        # the destructive deletes
        "rm " + "-r " * n + "-f x",
        "rm " + "-f " * n + "-r x",
        "rm " + "a " * n + "x",
        "find " + "/ " * n + "-delete",
        "find " + "/tmp " * n + "-delete",
        "git clean " + "-f " * n + "-d x",
        # the rest of the list, on the token each one repeats
        "chmod " + "a" * (4 * n) + " 777",
        "scancel " + "a " * n + "x",
        "dd " + "if=" * n + "x",
        "gh api " + "-f " * n + "x",
        # here-documents opened on one line, one per command: the walk that
        # finds each opening's command was one loop per opening, so this
        # line cost the square of its openings before any pattern ran
        "cat " + "<<a;" * n + "\nx\n",
        # a shell handed a shell: each `sh -c` reads one word, and reading
        # it by splitting the whole rest of the line made this line cost the
        # square of its shells (a 32 kB one did not answer inside FAULT_S)
        "bash -c " * n + "x",
        # pure separator and quote runs: the cheapest way for a class that
        # also matches the separator to give a group two parses per token
        ";" * (4 * n),
        "|" * (4 * n),
        "{" * (4 * n),
        '"' * (4 * n),
        " " * (4 * n) + "x",
        "a" * (4 * n),
    ]


def suite_strings(limit: int = 300) -> list[str]:
    """Every string literal of up to ``limit`` characters in ``tests/*.py``.

    These are the commands the gate is driven with across the whole suite,
    so a rewritten pattern that answers differently on one of them is
    caught before it can refuse a command somebody's test expects to run.
    """
    seen: set[str] = set()
    for path in sorted(TESTS_DIR.glob("*.py")):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for node in ast.walk(tree):
            if (isinstance(node, ast.Constant) and isinstance(node.value, str)
                    and len(node.value) <= limit):
                seen.add(node.value)
    return sorted(seen)


def exhaustive(alphabet: Sequence[str], max_len: int) -> Iterable[str]:
    """Every string over ``alphabet`` up to ``max_len`` characters."""
    import itertools
    for n in range(max_len + 1):
        for chars in itertools.product(alphabet, repeat=n):
            yield "".join(chars)


def answers(pattern: "re.Pattern[str]", text: str) -> bool:
    """Whether ``pattern`` finds the gate's subject in ``text``."""
    return bool(pattern.search(text))
