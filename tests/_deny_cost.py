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
import math
from pathlib import Path
import re
import signal
import statistics
import time
from typing import Callable, Iterable, Sequence

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent

#: How many times a span is timed. The MEDIAN of them is the measurement:
#: the cheapest run is not the honest one, it is the run that was interrupted
#: most favourably, and a ratio built from two best cases is dominated by
#: whichever side got the luckier schedule. Five is the smallest odd count
#: whose median one outlier cannot move.
REPEATS = 5

#: How many runs :func:`best_seconds` takes per length and keeps the cheapest
#: of. Minimum of several, not one run: a scheduler that deschedules the
#: process adds time and never subtracts it.
BEST_REPEATS = 3

#: The largest log-log slope a linear pattern may show: log(8.0)/log(4) = 1.5,
#: the ratio bound expressed per length factor instead of per 4x jump. A
#: quadratic answer is 2.0 and a backtracking one is far above it.
LINEAR_SLOPE_MAX = 1.5

#: How far the ratio may sit from linear before the growth is called real.
#:
#: A bare ratio is a quotient of two noisy numbers, and the noise does not
#: cancel: a literal pattern costing 30 us on both lines produced x8.9 on a
#: loaded CI host on an unrelated change. The measured reproducibility of a
#: real cost is about 8% (one CPU, idle and under four burners: a 159 us span
#: read at most 171 us), and a quadratic answer costs 16x where a linear one
#: costs 4x. 8.0 is twice the linear factor: far enough above it that two
#: sides each drifting 8% cannot reach it, far enough below 16 that a
#: quadratic answer cannot hide.
LINEAR_RATIO_MAX = 8.0

#: The smallest LARGE-SIDE reading a growth ratio is derived from.
#:
#: The small side of a deny pattern is the cost of entering the regex engine,
#: not of reading the line: measured over all 48 default patterns on the six
#: stress shapes, 43 of them read 29-36 us at 4 kB whatever the pattern does.
#: A floor there is a choice between excluding nothing and excluding the whole
#: tier, which is why :func:`growth_ratio` asks the question of the LARGE side
#: instead -- the side that carries the work.
#:
#: The number is measured on the two ends of one shape (``curl u |a ... sh``):
#: the repaired fetch-and-run pattern reads 1.5 ms at 16 kB for a linear
#: answer, and the same class before its repair reads 72 ms for a quadratic
#: one -- a factor of 47. 500 us sits under the slowest linear reading the
#: tier actually produces (measured over all 48 patterns and both compiled
#: alternations on all six stress shapes) and 140x under the quadratic one, so
#: a pattern that backtracks is not excused by being fast enough to skip. A
#: pattern BELOW the floor passes: its cost at 16 kB is not a function of the
#: line in a way this instrument can see, which is exactly the case that flaked
#: -- 30 us against 60 us read as x8.9 on a loaded host.
#:
#: The reach is host-calibrated, so it is quoted as a range and never pinned:
#: the same sweep read 12, 14, 17, 18 and 19 of the 288 pattern/shape readings
#: on the hosts measured so far (17 of 288 here, plus 8 of the 12 alternation
#: readings, i.e. 25 of the fuller 300). What the tests depend on is only that
#: the surviving set is not empty -- ``test_the_floor_does_not_swallow_the_
#: patterns_it_is_meant_to_measure`` holds it to at least 4 -- so a slow host
#: narrows the sweep without silently turning it into a no-op.
LINEAR_FLOOR_S = 500e-6

#: How many passes of both sides are taken before the measurement is reported.
#:
#: One pass is a quotient of two numbers that each move ~8% under load, so a
#: single pass cannot tell a 4x linear answer from a 5x one. A second pass that
#: agrees to within :data:`STABLE_SPREAD` settles it; a third is taken when the
#: two disagree, and then the WORST pass is reported (fail closed).
MAX_PASSES = 3

#: The spread of the RATIO between passes that counts as agreement. A linear
#: answer's ratio moves by about 4 * drift per pass (each side drifts on its
#: own); at the measured 8% drift that is 0.6, so 1.5 is comfortably above the
#: noise and nowhere near the 8.0 bound a quadratic answer has to be convicted
#: against.
STABLE_SPREAD = 1.5

#: The fetch-and-run pattern as it stood before the repair, kept as the
#: reference a quadratic pattern has to be convicted against. ``[^;&]*``
#: matches the ``|`` the group then also consumes, so every split of a pipe
#: run is tried: ``curl u |a |a |a ... sh`` costs 2**n.
CATASTROPHIC_REFERENCE = re.compile(
    r"\b(?:curl|wget)\b[^;&]*\|(?:[^;&]*\|)*"
    r"\s*(?:sh|bash|zsh|python3?|perl|ruby|node)\b", re.IGNORECASE)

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


def best_seconds(fn: Callable[[str], object], text: str,
                 repeats: int = None) -> float:
    """The CPU seconds ``fn(text)`` spends, the BEST of ``repeats`` runs.

    Why the minimum here and the median in :func:`cpu_seconds`: a loaded
    host only ever ADDS time (it deschedules this measurement or runs another
    process beside it), so the cheapest run is the pattern's own cost and the
    spread of the rest is the load. That is the right estimator for a slope
    over grow-long inputs, where a single noise-inflated point at the long end
    dominates the fit and turns a linear pattern into a quadratic-looking one.
    For a two-point RATIO of sub-millisecond costs the minimum is wrong -- it
    picks whichever side the scheduler favoured, which is the ratio flake that
    :func:`test_a_measured_sample_ignores_the_one_lucky_run` pins.

    Raises :class:`PatternHangs` when a single run does not answer inside
    :data:`FAULT_S`.
    """
    n = BEST_REPEATS if repeats is None else int(repeats)
    best = float("inf")
    for _ in range(max(1, n)):
        with fault():
            start = time.process_time()
            fn(text)
            best = min(best, time.process_time() - start)
    return best


def growth_slope(fn: Callable[[str], object],
                 texts: Sequence[str]) -> tuple[float | None, list[tuple[int, float]]]:
    """``(exponent, [(length, seconds), ...])`` for ``fn`` over 3+ lengths.

    The cost of a linear pattern grows with the line (exponent 1); a
    quadratic one grows with its square (2); a backtracking one grows far
    faster still. The exponent is the least-squares slope of log(seconds)
    against log(length), measured with :func:`best_seconds` at every length
    so that a busy host cannot bend the fit upward at its expensive end.

    Points whose cost is below :data:`LINEAR_FLOOR_S` are not read as growth
    -- a pattern that does not read the line costs the same at every length,
    and its sub-microsecond readings are the clock, not the pattern. When
    fewer than three points are above the floor the exponent is ``None``: the
    pattern is not reading the line in a way this instrument can see, the same
    "not measurable" answer a cost below the floor gives :func:`growth_ratio`.
    A pattern that costs under the floor on a megabyte line cannot hide a
    quadratic in its far end, which is where a quadratic is dear.
    """
    points: list[tuple[int, float]] = [(len(t), best_seconds(fn, t)) for t in texts]
    measured = [(n, t) for n, t in points if n > 0 and t >= LINEAR_FLOOR_S]
    if len({n for n, _ in measured}) < 3:
        return None, points
    xs = [math.log(n) for n, _ in measured]
    ys = [math.log(t) for _, t in measured]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    denom = sum((x - mx) ** 2 for x in xs)
    if denom <= 0.0:
        return None, points
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom
    return slope, points


def cpu_seconds(fn: Callable[[str], object], text: str) -> float:
    """The CPU seconds ``fn(text)`` spends, as the MEDIAN of :data:`REPEATS`.

    Raises :class:`PatternHangs` when a single run does not answer inside
    :data:`FAULT_S`. A pattern that never returns has no cost to report, and
    waiting for it would report nothing about anything else either.

    The median, not the minimum: a minimum is the run that was interrupted
    least -- a best case, not the cost -- and a ratio built from two best
    cases is decided by whichever side got the luckier schedule.

    What this is pinned against is the FAST outlier, the one the flake took:
    :func:`test_a_measured_sample_ignores_the_one_lucky_run` feeds one 0 s run
    among four 50 ms ones and requires 50 ms. The slow direction is not pinned
    and is deliberately not claimed: a five-run median tolerates a spike in
    either direction, so a test for the slow case passes on the minimum of
    three as well -- it would prove nothing about this measure and would pass
    on an unfixed base.
    """
    times = []
    for _ in range(REPEATS):
        with fault():
            start = time.process_time()
            fn(text)
            times.append(time.process_time() - start)
    return statistics.median(times)


#: The lengths :func:`measurable_length` tries, shortest first. Each is four
#: times the last, the same factor the ratio tests use, so a linear pattern
#: costs about four times more at each step.
MEASURABLE_LENGTHS = (4000, 16000, 64000)


def measurable_length(fn: Callable[[str], object], make: Callable[[int], str],
                      lengths: Sequence[int] = MEASURABLE_LENGTHS) -> int | None:
    """The shortest length at which ``fn(make(n))`` costs at least the floor.

    A fixed length made the floor a property of the CPU: at 4,000 characters
    the compiled alternations read about 500 us on the hosts measured, and a
    faster CI runner read less, so the check that they are measurable at all
    went red with the pattern unchanged. Growing the line until the cost is
    above :data:`LINEAR_FLOOR_S` asks the same question on any host. ``None``
    means no length tried was enough: the pattern is not reading the line in
    a way this instrument can see.
    """
    for n in lengths:
        if cpu_seconds(fn, make(n)) >= LINEAR_FLOOR_S:
            return n
    return None


def growth_ratio(fn: Callable[[str], object], small: str,
                 large: str) -> tuple[float, float, float]:
    """``(ratio, small_seconds, large_seconds)`` between two lines.

    The lines are cut from the SAME shape, so the only difference between
    them is their length: a factor of four in length is a factor of four in
    cost for a linear pattern, and sixteen for a quadratic one.

    One pass is not trusted. Both sides are measured again, and again while
    :data:`MAX_PASSES` allows it, until two passes agree to within
    :data:`STABLE_SPREAD` -- at which point the WORST ratio of the passes is
    reported (fail closed: a genuinely quadratic pattern must not escape by
    being inconsistent, and an inconsistent linear one is not certified
    either).

    The first pass whose LARGE side is below :data:`LINEAR_FLOOR_S` yields a
    ratio of 0.0: at 16 kB the pattern is not reading the line in a way this
    instrument can see, so there is no growth to report and no finding to
    make. That is the case that flaked -- a literal, 30 us against 60 us --
    and calling it a finding was arithmetic on the clock.

    Only the FIRST such pass short-circuits. Once a pass has read the line
    above the floor, a later one dipping under it does not withdraw what that
    pass measured: the tier straddles the floor, and the worst pass is what is
    reported here, so the low reading must not cancel a conviction -- that is
    the fail-open direction, and it is the one a self-disagreeing quadratic
    pattern would take.
    """
    if len(large) <= len(small):
        raise ValueError("growth_ratio needs a longer second line "
                         f"(got {len(small)} and {len(large)} characters)")
    seen: list[tuple[float, float, float]] = []
    for _ in range(MAX_PASSES):
        t_small = cpu_seconds(fn, small)
        t_large = cpu_seconds(fn, large)
        if t_large < LINEAR_FLOOR_S:
            if not seen:
                return 0.0, t_small, t_large
            # Later than a pass that read the line: the reading straddles the
            # floor and the earlier one stands. Record nothing here -- a 0.0
            # row would drag the worst-of choice in the fail-open direction.
            continue
        # max(, 1e-6), not a truth test on t_small: a collapsed denominator
        # means the pattern did no measurable work on the short line while it
        # did on the long one, which is the strongest growth there is. Dividing
        # by the floor convicts it; returning 0.0 would pass it.
        seen.append((t_large / max(t_small, 1e-6), t_small, t_large))
        ratios = [r for r, _s, _l in seen]
        if len(seen) >= 2 and max(ratios) - min(ratios) <= STABLE_SPREAD:
            break
    worst = max(seen, key=lambda row: row[0])
    return worst


#: The length factor between the two lines a ratio test compares: a linear
#: pattern costs four times more on the longer one, a quadratic sixteen.
GROWTH_FACTOR = 4


def growth_ratio_above_floor(fn: Callable[[str], object],
                             make: Callable[[int], str], n: int,
                             factor: int = GROWTH_FACTOR,
                             ) -> tuple[float, float, float, int]:
    """``(ratio, small_seconds, large_seconds, n_used)`` for ``make(n)``
    against ``make(factor * n)``, read only where BOTH sides reach the floor.

    :func:`growth_ratio` skips a pair whose LARGE side is under
    :data:`LINEAR_FLOOR_S`, but a pair whose SMALL side is under it is still
    a quotient with the clock in its denominator: a linear pattern measured
    0.17 ms -> 0.71 ms on an idle host and 0.32 ms -> 3.06 ms (x9.5) on a
    loaded CI runner. When the small side is under the floor both lengths are
    grown by the same factor until the small side reaches it, through
    :func:`measurable_length` over at most ``len(MEASURABLE_LENGTHS)`` steps
    (``factor * n``, ``factor**2 * n``, ...), and the ratio is measured again
    there. A quadratic pattern still costs ``factor**2`` per step on the grown
    pair, and a backtracking one raises :class:`PatternHangs` on it, so the
    growth cannot excuse either.

    When no step brings the small side to the floor the answer is the
    ``0.0`` "not measurable" sentinel: the pattern costs under the floor on a
    line ``factor**len(MEASURABLE_LENGTHS)`` times longer than the first one,
    which is not a cost that grows with the line. ``n_used`` is the length
    the reported reading was taken at.
    """
    ratio, t_small, t_large = growth_ratio(fn, make(n), make(factor * n))
    if ratio == 0.0 or t_small >= LINEAR_FLOOR_S:
        return ratio, t_small, t_large, n
    steps = [n * factor ** k for k in range(1, len(MEASURABLE_LENGTHS) + 1)]
    grown = measurable_length(fn, make, steps)
    if grown is None:
        return 0.0, t_small, t_large, n
    ratio, t_small, t_large = growth_ratio(fn, make(grown), make(factor * grown))
    return ratio, t_small, t_large, grown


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
