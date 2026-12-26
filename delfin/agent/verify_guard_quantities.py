"""Physical-quantity claims need an evidence act.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional
import re

from .verify_guard_keywords import _BACKTICK_SPAN

from .verify_guard_scoping import _is_hedged


# ---------------------------------------------------------------------------
# Physical-quantity grounding — numbers with units need an evidence act
# ---------------------------------------------------------------------------
#
# The citation ledger above covers claims about CODE; nothing covered a
# chemistry agent's most consequential claim type: PHYSICAL QUANTITIES.
# Without this scanner an answer could state a numeric result ("the S1
# energy is 2.31 eV") in a turn that never read any calculation output and
# never performed a docs/calc lookup. This scanner detects unit-anchored
# numeric claims and flags them when the turn shows NO evidence act at all.
#
# Scope: this is a TURN-LEVEL gate, deliberately. Attributing individual
# numbers to individual files (did 2.31 eV really come from tddft.out?) is
# out of scope — once at least one evidence act exists this turn (any
# calculation-output-like file observed, or any lookup tool used), nothing
# is flagged. The gate only catches the zero-evidence case, which is the
# unambiguous hallucination signature.

# File extensions that mark an observed file as calculation output —
# reading one counts as an evidence act for numeric claims.
_CALC_OUTPUT_EXTS = frozenset({
    "out", "log", "json", "xyz", "hess", "gbw",
})


# Tool names whose use counts as an evidence act (docs / calc / file /
# history lookups). Compared against bare names; mcp__ns__name forms are
# reduced to their tail before comparison.
_EVIDENCE_TOOLS = frozenset({
    "search_docs", "read_section", "search_calcs", "get_calc",
    "read_file", "grep_file", "history_search", "web_fetch",
})


# Fallback shape match so lookup tools count as evidence regardless of the
# backend's naming scheme (CLI backends report e.g. "Read"/"Grep"/"WebFetch"
# instead of the snake_case names above). Editing/exec tools never match.
_EVIDENCE_TOOL_SHAPE = re.compile(r"(?i)(read|grep|search|fetch|docs|glob)")


# Number token for unit-anchored claims. The lookbehind stops mid-token
# matches (dotted version strings like 6.0.1 can never contribute their
# tail digits); the sign class includes the Unicode minus.
#
# The first alternative admits GROUPED THOUSANDS — "1.650,4 cm-1"
# (German) and "1,650.4 cm-1" (English), the same class of token
# _claim_readings already resolves for one separator. Without it the
# token could not match whole: "1.650,4" has no admissible start except
# the "4" after the comma (the lookbehind blocks starts after a digit
# or a dot), so the scanner judged the claim "4 cm-1" — a digit the
# answer never states — and flagged a correct, grounded 1650.4.
_QTY_NUM = (r"(?<![\w.])[-+−]?(?:\d{1,3}(?:[.,]\d{3})+(?:[.,]\d+)?"
            r"|\d+(?:[.,]\d+)?)")


# A number that LOOKS like a measurement rather than a count: it carries a
# decimal, or it has three digits and up. Used where the unit token is
# also an ordinary word and the number has to carry the discrimination on
# its own.
#
# The threshold is three because the live runs put it there. Four missed
# "737 au" — a hyperpolarizability written without decimals, which is an
# ordinary way to write one — while the prose this rule exists to ignore
# ("3 au weiteren Quellen", "7 au fond") is one digit. Nothing between
# those two has been seen; if it is, the discriminator has to become
# something other than length.
_QTY_MEASURED = r"(?<![\w.])[-+−]?(?:\d+[.,]\d+|\d{3,})"


# Unit-anchored claim patterns: a number IMMEDIATELY before the unit
# (at most one whitespace char between them). Percentages and bare
# version numbers never match because every pattern requires a unit
# token. Order is significant only for readability — matches are sorted
# by text position afterwards; bare 'kcal' excludes 'kcal/mol' via a
# lookahead so the two patterns never double-flag one claim.
_QUANTITY_PATTERNS: tuple[tuple[str, "re.Pattern[str]"], ...] = tuple(
    (unit, re.compile(pattern, re.MULTILINE))
    for unit, pattern in (
        ("eV",       rf"{_QTY_NUM}\s?eV\b"),
        ("kcal/mol", rf"{_QTY_NUM}\s?kcal\s?/\s?mol\b"),
        ("kJ/mol",   rf"{_QTY_NUM}\s?kJ\s?/\s?mol\b"),
        ("Hartree",  rf"{_QTY_NUM}\s?(?:[Hh]artrees?|Eh)\b"),
        ("nm",       rf"{_QTY_NUM}\s?nm\b"),
        ("cm-1",     rf"{_QTY_NUM}\s?cm(?:\^-1|-1|⁻¹|−1)(?!\d)"),
        ("Debye",    rf"{_QTY_NUM}\s?[Dd]ebye\b"),
        ("Angstrom", rf"{_QTY_NUM}\s?(?:[Åå](?:ngstr(?:ö|o)ms?)?"
                     rf"|[Aa]ngstr(?:ö|o)ms?)\b"),
        ("ps",       rf"{_QTY_NUM}\s?ps\b"),
        ("fs",       rf"{_QTY_NUM}\s?fs\b"),
        # Kelvin: only the standalone-uppercase-K form directly after a
        # number, terminated by punctuation/whitespace/end — the loosest
        # anchor in the set, so it gets the strictest boundary.
        ("K",        rf"{_QTY_NUM}\s?K(?=$|[\s.,;:)\]!?])"),
        ("kcal",     rf"{_QTY_NUM}\s?kcal\b(?!\s?/)"),
        ("GHz",      rf"{_QTY_NUM}\s?GHz\b"),
        # Atomic units — the unit DELFIN stores its own hyperpolarizability,
        # polarizability and dipole values in, and the one this list did
        # not have. Measured on a live turn: the model recomputed a stored
        # beta_HRS with a formula of its own, delivered "367.91 au" beside
        # the stored "447.9339 au", and nothing flagged it. The same answer
        # with "eV" in place of "au" is flagged at once — so the gap was
        # never the reasoning, only the vocabulary.
        #
        # Anchored tighter than the rest, in two halves. "a.u." is
        # unambiguous. Bare "au" is a word in the languages this agent
        # answers in — measured, "3 au weiteren Quellen" and "7 au fond"
        # were both flagged — so it is accepted only after something
        # SHAPED like a measurement: a decimal, or four digits and up.
        # Same discriminator the conflict scan uses, for the same reason.
        ("au",       rf"{_QTY_NUM}\s?a\.u\.?(?=$|[\s,;:)\]!?*_]|\b)"),
        # The terminator class carries the markdown a model writes AROUND
        # its result: `**483,2 au**` was missed for want of `*`, and a
        # bolded final figure is the common case, not an edge one.
        ("au",       rf"{_QTY_MEASURED}\s?au(?=$|[\s.,;:)\]!?*_])"),
    )
)


# Fenced code blocks (``` ... ``` or ~~~ ... ~~~): never claims.
_FENCED_BLOCK = re.compile(r"```.*?```|~~~.*?~~~", re.DOTALL)


@dataclass(frozen=True)
class QuantityClaimFlag:
    """One physical-quantity claim stated without any evidence act."""

    quantity: str      # matched text, whitespace-normalized ("2.31 eV")
    unit: str          # canonical unit tag ("eV", "kcal/mol", ...)

    def message(self) -> str:
        return (f"⚠️ Verify: quantity '{self.quantity}' stated without any "
                f"calculation output or docs lookup this turn — state the "
                f"source or verify first.")


def _strip_non_claim_regions(text: str) -> str:
    """Blank out regions that are not the agent's own claims: fenced code
    blocks, inline backtick spans, and blockquoted lines ('> ...')."""
    t = _FENCED_BLOCK.sub(" ", text)
    t = _BACKTICK_SPAN.sub(" ", t)
    return "\n".join(
        "" if ln.lstrip().startswith(">") else ln
        for ln in t.split("\n")
    )


def _observed_calc_output(observed) -> bool:
    """True when any observed file looks like calculation output (.out,
    .log, .json, .xyz, .hess, .gbw, or an ORCA property file)."""
    for p in observed or ():
        name = str(p).replace("\\", "/").rsplit("/", 1)[-1].lower()
        ext = name.rsplit(".", 1)[-1] if "." in name else ""
        if ext in _CALC_OUTPUT_EXTS or "property" in name:
            return True
    return False


def _used_evidence_tool(tools) -> bool:
    """True when any tool name (bare or mcp__ns__name) is a lookup tool."""
    for t in tools or ():
        name = str(t).strip().lower()
        if name in _EVIDENCE_TOOLS or name.rsplit("__", 1)[-1] in _EVIDENCE_TOOLS:
            return True
        if _EVIDENCE_TOOL_SHAPE.search(name):
            return True
    return False


# The energy units this scanner can convert between, expressed in eV.
#
# Used ONLY to recognise that two claims IN THE SAME ANSWER are the same
# quantity written twice — see _restates_a_grounded_claim. It is
# deliberately not used to widen the observation pool: an attempt to do
# that is recorded there, along with what it cost.
#
# nm is absent on purpose. It is an inverse measure, so it is not one
# factor away from these, and a wavelength is a different claim from an
# energy rather than the same one restated. Values from CODATA.
_ENERGY_UNITS_IN_EV: dict[str, float] = {
    "eV": 1.0,
    "Hartree": 27.211386245988,
    "kcal/mol": 1.0 / 23.060547830619,
    "kJ/mol": 1.0 / 96.48533212331,
    "cm-1": 1.0 / 8065.543937,
}


def _grounded_in_observations(value: float, pool: list[float]) -> bool:
    """Is this value one the tools returned, or a difference of two?

    The difference is in because an energy gap is the most ordinary
    derived quantity there is: an answer that reads 2.31 and 3.90 out of
    an output and reports a 1.59 eV gap has done arithmetic, not
    invention, and flagging it would teach the model to stop reporting
    gaps. Bounded to the same base size the office ledger uses, because
    the derived set grows with its square and a large enough base makes
    every number derivable.

    A unit conversion is deliberately NOT tried here. Rescaling the value
    and asking the pool again was measured and rejected: the pool already
    carries every number a tool printed, including state indices and
    other labels, and its difference set is quadratic — so multiplying
    the candidate set by a table of factors makes coincidences ordinary.
    It grounded "7.77 eV" against |2.0 - 0.143331| kcal/mol, where the
    2.0 is the "STATE 2" label, and raised the false-grounding rate on a
    random eV-scale value from 0.23% to 3.0% even after the tolerance was
    tied to the claim's printed precision. Conversions are recognised
    where they can be recognised exactly instead — between two claims in
    the same answer, whose units are both known. See
    ``_restates_a_grounded_claim``.
    """
    tolerance = max(abs(value) * 1e-4, 5e-3)
    for known in pool:
        if abs(value - known) <= tolerance:
            return True
    base = pool[:MAX_DERIVATION_BASE]
    for i, a in enumerate(base):
        for b in base[i + 1:]:
            if abs(value - abs(a - b)) <= tolerance:
                return True
    return False


# How many observed numbers take part in deriving a difference.
MAX_DERIVATION_BASE = 24


_CLAIM_VALUE_RE = re.compile(
    r"[-+−]?(?:\d{1,3}(?:[.,]\d{3})+(?:[.,]\d+)?|\d+(?:[.,]\d+)?)")


def _claim_readings(quantity: str) -> list[tuple[float, float]]:
    """Every number a matched claim could be asserting, with its precision.

    A separator means opposite things in the two languages this agent
    answers in: "2,31" is two-and-a-bit where the user writes German and
    two thousand three hundred and ten where they do not, and "1.234" is
    the same disagreement mirrored. The scanner knew only the dot, so a
    German answer had its claims read wrong rather than not read —
    measured, "2,31 eV" was checked as "31 eV", a number the answer never
    states. That fails in both directions: a correct value is accused,
    and a wrong one can be excused by whatever the fragment happens to
    match.

    The same disagreement mirrored on THOUSANDS GROUPING was the second
    half of the defect, measured on the frequency "1.650,4 cm-1" (and
    its mirror "1,650.4 cm-1" in English): only the last separator group
    could start a match, so the claim was read as "4 cm-1". A token with
    more than one separator is read whole: everything before the last
    separator is the integer part with its grouping removed, the rest
    the decimal part.

    Three digits after the separator is the ambiguous case and yields BOTH
    readings; one or two digits can only be a decimal. A claim grounded
    under either reading is left alone, because a guard that has to guess
    should guess toward silence.
    """
    match = _CLAIM_VALUE_RE.search(str(quantity or ""))
    if not match:
        return []
    token = match.group(0).replace("−", "-")
    if not any(ch in token for ch in ".,"):
        try:
            return [(float(token), 0.5)]
        except ValueError:
            return []
    # The LAST separator is the decimal separator under the reading that
    # matches the answer's own language; everything before it is the
    # integer part, whose earlier separators are thousands grouping.
    sep = max((c for c in token if c in ".,"), key=token.rindex)
    head_raw, _sep, tail = token.rpartition(sep)
    head = head_raw.replace(",", "").replace(".", "")
    out: list[tuple[float, float]] = []
    try:
        out.append((float(f"{head}.{tail}"), 0.5 * (10.0 ** -len(tail))))
    except ValueError:
        return []
    if len(tail) == 3:                    # a grouped thousand, or not
        try:
            out.append((float(head + tail), 0.5))
        except ValueError:
            pass
    return out


def _claim_value(quantity: str) -> tuple[float, float] | None:
    """The number inside a matched claim, and how precise it says it is.

    "0.858" asserts ±0.0005, "3" asserts ±0.5 — read off the digits, so a
    value quoted to more decimals is held to more decimals.
    """
    readings = _claim_readings(quantity)
    return readings[0] if readings else None


def _value_is_observed(value: float, quantum: float,
                       pool: list[float]) -> bool:
    """Is ``value``, printed to half-unit ``quantum``, one the tools returned?

    Either as before (within ``_grounded_in_observations``' tolerance of a
    returned number or of a difference of two), or as a returned number
    rounded to the claim's printed precision: 2.571 printed as "2.6".
    The rounding applies to returned numbers only, never to differences,
    and never to integers: a half unit of 0.5 grounds most invented
    values. Measured on the GFN2-xTB butane pools, random claims in
    [0.1, 10] kcal/mol: one decimal 7.2% -> 19.6% grounded by
    coincidence, two decimals 4.8% -> 5.0%, three decimals unchanged;
    correct values rounded to one decimal 18.5% -> 100% grounded.
    """
    if _grounded_in_observations(value, pool):
        return True
    if quantum >= 0.5:
        return False
    reach = quantum * (1.0 + 1e-9)
    return any(abs(value - known) <= reach for known in pool)


def _claim_is_observed(quantity: str, pool: list[float]) -> bool:
    """Does the number inside a matched claim come from the tools?

    Any reading the claim admits will do — see ``_claim_readings``.
    """
    return any(_value_is_observed(value, quantum, pool)
               for value, quantum in _claim_readings(quantity))


def _restates_a_grounded_claim(
    quantity: str, unit: str,
    matches: list[tuple[int, str, str]], pool: list[float],
) -> bool:
    """Is this claim another claim in the SAME answer, in another unit?

    ORCA reports Hartree; chemists read eV and kcal/mol, so an answer
    puts both in the table. The second column is not a second claim — it
    is the first one written down again — and the guard used to flag it,
    because rescaling was not a derivation it knew. In the field that
    produced a caveat telling the reader to distrust 0.858 eV while
    0.031522 Hartree, the identical quantity, stood unchallenged two
    columns to the left.

    Recognised here rather than by rescaling against the observation pool
    because BOTH units are known, which makes it one exact factor instead
    of a search over a table — no combinatorial widening, and nothing to
    coincide with. It can only fire when the answer actually shows the
    grounded partner, which is the whole claim being made: *this* value
    restates *that* one.
    """
    here = _ENERGY_UNITS_IN_EV.get(unit)
    parsed = _claim_value(quantity)
    if here is None or parsed is None:
        return False
    value, quantum = parsed
    in_ev = value * here
    for _pos, other_qty, other_unit in matches:
        there = _ENERGY_UNITS_IN_EV.get(other_unit)
        if there is None or other_unit == unit:
            continue
        other = _claim_value(other_qty)
        if other is None or not _value_is_observed(other[0], other[1], pool):
            continue
        # Both roundings ride along into eV, and neither claim can be
        # held to more precision than it printed.
        tol = quantum * here + other[1] * there
        if abs(in_ev - other[0] * there) <= tol:
            return True
    return False


def scan_for_unsourced_quantities(
    text: str,
    *,
    observed_files: Optional[frozenset[str] | set[str]] = None,
    evidence_tools_used: Optional[frozenset[str] | set[str]] = None,
    numbers: Optional[list[float]] = None,
    max_flags: int = 6,
) -> list[QuantityClaimFlag]:
    """Scan ``text`` for physical-quantity claims made in a turn with no
    evidence act.

    A claim is a number immediately followed by a physical unit (eV,
    kcal/mol, kJ/mol, Hartree/Eh, nm, cm-1, Debye, Angstrom/Å, ps, fs,
    K, kcal, GHz). Backticked spans, fenced code blocks, blockquoted
    lines, percentages and version strings never count.

    Evidence is PER CLAIM. ``numbers`` is what this turn's tools actually
    returned (``observed_numbers()``); a quantity is grounded when its
    value is in there, or is the difference of two that are. What is not
    in there is flagged even in a turn full of tool calls -- which is the
    whole point, because the old rule exempted every energy in an answer
    on the strength of one read of one unrelated spreadsheet.

    ``numbers=None`` means no tool returned anything to judge against. The
    turn-level shape survives only for that case: a calculation output
    observed or a lookup tool used still exempts the turn, because
    without a pool there is nothing to check a value against and flagging
    an answer whose evidence this function simply cannot see would be a
    guard punishing work it is blind to.

    Deterministic, order-stable (text position), de-duplicated, capped at
    ``max_flags``. Never raises.
    """
    flags: list[QuantityClaimFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        pool = numbers
        if pool is None:
            if _observed_calc_output(observed_files):
                return []
            if _used_evidence_tool(evidence_tools_used):
                return []
        scrubbed = _strip_non_claim_regions(text)
        matches: list[tuple[int, str, str]] = []
        for unit, rx in _QUANTITY_PATTERNS:
            for m in rx.finditer(scrubbed):
                if _is_hedged(scrubbed, m.start(), m.end()):
                    continue
                qty = " ".join(m.group(0).split())
                matches.append((m.start(), qty, unit))
        matches.sort(key=lambda t: (t[0], t[2]))
        seen: set[str] = set()
        for _pos, qty, unit in matches:
            key = qty.lower()
            if key in seen:
                continue
            seen.add(key)
            if pool is not None and _claim_is_observed(qty, pool):
                continue
            if pool is not None and _restates_a_grounded_claim(
                    qty, unit, matches, pool):
                continue
            flags.append(QuantityClaimFlag(quantity=qty, unit=unit))
            if len(flags) >= max_flags:
                break
    except Exception:
        return flags
    return flags


def quantity_claim_feedback(flags: list[QuantityClaimFlag]) -> str:
    """Feedback message for the forced self-correction turn."""
    qtys = ", ".join(f"'{f.quantity}'" for f in flags)
    return (
        f"The following physical quantities were stated without any "
        f"evidence act this turn: {qtys}. Either read the source now "
        "(calculation output via get_calc/read_file, or the docs via "
        "search_docs) and cite it next to each value, or restate each "
        "value as unverified and say what would confirm it."
    )
