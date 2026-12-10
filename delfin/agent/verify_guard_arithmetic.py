"""Arithmetic claims: a stated sum that does not add up.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

from dataclasses import dataclass
import re

from .verify_guard_quantities import _strip_non_claim_regions


@dataclass(frozen=True)
class ArithmeticFlag:
    """One stated equation whose arithmetic does not hold.

    "0.031522 - 0.087844 = 0.056322" claims an identity; the operands
    and the operator are IN the claim, so the check is exact -- no pool,
    no tolerance beyond the printed precision. This is the only place
    the wave-10 sign flip (s17) is detectable: against an unordered
    observation pool a sign can never be checked, because for any pair
    a, b both ordered differences a-b and b-a exist. See the module
    docstring of the test that pins this (tests/test_claim_wrong_arithmetic.py).
    """

    equation: str      # the matched equation, whitespace-normalized
    claimed: str       # the stated result, as printed
    actual: float      # the value the operands give

    def message(self) -> str:
        return (
            f"⚠️ Verify: the equation '{self.equation}' does not hold -- "
            f"the operands give {self.actual:.6g}, not {self.claimed}. "
            f"Recompute or state the numbers as unverified.")


# An equation of decimal numbers joined by + or -, then a result:
# "0.031522 - 0.087844 = -0.056322", "96 + 18.14085054 + 15.99491462 =
# 130.13576516". The WHOLE chain is read: a scanner that knew only two
# operands matched the last two terms of a three-term sum and reported a
# correct molar mass as wrong (Hydrogen on the Pi, 2026-12-01: it read
# "18.14085054 + 15.99491462 = 130.13576516" out of the line above).
# Unicode minus is accepted (the scanner's own _QTY_NUM class does the
# same). An operand may be parenthesised -- "E(S1) - (-1705.219605)" is how
# answers write a difference of negative energies, the commonest form in
# this project.
_ARITH_NUM = r"[-+−]?\d+(?:[.,]\d+)?"


_ARITH_OPERAND = rf"(?:\(\s*{_ARITH_NUM}\s*\)|{_ARITH_NUM})"


#: At most this many terms after the first. Bounded on purpose: with an
#: open-ended repeat a long run of "1,1 + 1,1 + ..." made every start
#: position re-read the rest of the text (measured: 36 kB took 10.7 s on
#: the scanner that runs on every answer); a sum in a written answer has
#: a handful of terms.
_ARITH_MAX_TERMS = 15


_ARITHMETIC_EQ_RE = re.compile(
    rf"(?<![\w.])({_ARITH_OPERAND}(?:\s*[+−-]\s*{_ARITH_OPERAND}){{1,{_ARITH_MAX_TERMS}}})"
    rf"\s*=\s*({_ARITH_NUM})")


_ARITH_FIRST_RE = re.compile(rf"\s*({_ARITH_OPERAND})")


_ARITH_TERM_RE = re.compile(rf"\s*([+−-])\s*({_ARITH_OPERAND})")


#: Signs that make the matched chain part of a larger expression the
#: scanner does not evaluate ("2 × 48 + 18 = 114", "= 3.5 · 2"): there it
#: stays silent rather than check a fragment.
_ARITH_BEFORE = frozenset("+-−*/×·÷^0123456789")


_ARITH_AFTER_RE = re.compile(r"\s*[*/×·÷^]")


def _arith_chain(chain: str) -> tuple[list[str], list[str]] | None:
    """The operands and operators of a matched chain, in order; None when
    it does not read cleanly."""
    first = _ARITH_FIRST_RE.match(chain)
    if not first:
        return None
    operands, ops = [first.group(1)], []
    pos = first.end()
    while pos < len(chain):
        term = _ARITH_TERM_RE.match(chain, pos)
        if not term:
            return None
        ops.append(term.group(1))
        operands.append(term.group(2))
        pos = term.end()
    return [o.strip("() ").replace(" ", "") for o in operands], ops


def _read_decimal(token: str) -> float | None:
    """The value of a decimal token under BOTH separator conventions.

    "0.056322" is unambiguous; "0,056322" is the German form of the same
    value; "1.234" could be a grouped thousand. A guard that has to
    guess should guess toward silence: the equation is flagged only when
    it is wrong under EVERY reading the operands and result admit. See
    _claim_readings for the same discipline on single numbers.
    """
    token = token.replace("−", "-")
    readings: list[float] = []
    if "," in token:
        head, _, tail = token.partition(",")
        try:
            readings.append(float(f"{head}.{tail}"))
        except ValueError:
            return None
        if len(tail) == 3:
            try:
                readings.append(float(head + tail))
            except ValueError:
                pass
        return readings[0] if len(readings) == 1 else None
    if "." in token:
        head, _, tail = token.partition(".")
        try:
            readings.append(float(token))
        except ValueError:
            return None
        if len(tail) == 3:
            try:
                readings.append(float(head + tail))
            except ValueError:
                pass
        return readings[0] if len(readings) == 1 else None
    try:
        return float(token)
    except ValueError:
        return None


def scan_for_wrong_arithmetic(text: str, max_flags: int = 6
                              ) -> list[ArithmeticFlag]:
    """Equations the answer states whose arithmetic does not hold.

    Fires only on "A + B = C" / "A - B = C" forms written in the agent's
    own prose (fenced blocks and backtick spans are blanked first, like
    every scanner here). An equation is flagged only when the arithmetic
    is wrong under every reading its ambiguous decimals admit -- a
    number with three digits after the separator is read both ways, and
    a disagreement inside the 5e-3 absolute tolerance the quantity
    grounding already uses is not claimed. Never raises.
    """
    flags: list[ArithmeticFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        scrubbed = _strip_non_claim_regions(text)
        seen: set[str] = set()
        for m in _ARITHMETIC_EQ_RE.finditer(scrubbed):
            chain, c_raw = m.groups()
            before = scrubbed[:m.start()].rstrip()
            if before and before[-1] in _ARITH_BEFORE:
                continue
            if _ARITH_AFTER_RE.match(scrubbed, m.end()):
                continue
            parsed = _arith_chain(chain)
            if parsed is None:
                continue
            operands, ops = parsed
            values = [_read_decimal(o) for o in operands]
            c = _read_decimal(c_raw)
            if c is None or any(v is None for v in values):
                continue
            actual = values[0]
            for op, value in zip(ops, values[1:]):
                actual = actual + value if op == "+" else actual - value
            tolerance = max(abs(actual) * 1e-4, 5e-3)
            if abs(actual - c) <= tolerance:
                continue
            equation = " ".join(m.group(0).split())
            key = equation.lower()
            if key in seen:
                continue
            seen.add(key)
            flags.append(ArithmeticFlag(equation=equation,
                                        claimed=c_raw, actual=actual))
            if len(flags) >= max_flags:
                break
    except Exception:
        return flags
    return flags


def arithmetic_feedback(flags: list[ArithmeticFlag]) -> str:
    """Feedback message for the forced self-correction turn.

    A wrong equation differs from an unsourced quantity: the claim
    itself carries its operands, so no source read can ground it --
    only recomputation or an explicit unverified statement fixes it.
    The wording says so."""
    def computed(value) -> str:
        try:
            return f"{float(value):.10g}"
        except (TypeError, ValueError):
            return str(value)
    eqs = "; ".join(f"'{f.equation}' (it computed {computed(f.actual)})" for f in flags)
    return (
        f"An automatic check read these equations as not adding up: {eqs}. "
        "The check can misread an equation. Recompute each one yourself. "
        "If it is right, keep it and say in one short sentence that you "
        "recomputed it -- do not apologise for an error you did not make. "
        "If it is wrong, correct it, or state the numbers as unverified."
    )
