"""The UCUM grammar check DELFIN's registry enforces (product, not test-only).

From the UCUM v2.3 specification's grammar (the print of the code, ideas
only, no copied code): a code is a sequence of one or more unit atoms with
optional metric prefixes; a product is stated with the full stop (``.``), a
quotient with the solidus (``/``), and an exponent is a signed integer
straight after the atom it belongs to, with no ``^`` and no space. Square
brackets are reserved for UCUM's own atoms, so a code that is not UCUM's
(``[Eh]``, the hartree) may not claim the grammar.

The subset DELFIN uses: atoms (case-sensitive), the metric prefixes,
``.``, ``/``, ``-`` as exponent sign, and the digits. Nothing else.

``register()`` in ``delfin/ontology/domains/chemistry/units.py`` refuses a
UCUM-labelled code that fails this check, so an invalid code cannot enter
the table at the layer that runs.
"""

from __future__ import annotations

import re

#: UCUM's metric prefixes (all, so a new chemistry code is not refused
#: because DELFIN had not yet needed one). An exponent follows the atom,
#: never the prefix.
_UCUM_PREFIXES = (
    "Q", "R", "Y", "Z", "E", "P", "T", "G", "M", "k", "h", "da", "d", "c",
    "m", "u", "n", "p", "f", "a", "z", "y",
)

#: UCUM atoms DELFIN's tables register or reference. ``D`` (debye) and
#: ``cal`` (the thermochemical calorie) are UCUM-defined, so ``D`` and
#: ``kcal/mol`` are UCUM grammar once the prefix is split off.
_UCUM_ATOMS = {
    "m", "g", "s", "K", "mol", "A", "V", "J", "Pa", "W", "C", "Hz", "Ao",
    "N", "eV", "D", "cal",
}

#: UCUM reserves square brackets for its own atoms; a code carrying one is
#: not in the grammar (DELFIN's ``[Eh]`` is such a code, vocabulary DELFIN).
_UCUM_RESERVED = ("[", "]")

#: One term: an optional metric prefix, the atom, an optional exponent.
_TERM = re.compile(r"(-?\d+)$")


class UcumGrammarError(ValueError):
    """The code is claimed to be UCUM but the grammar refuses it."""


def check_ucum_grammar(code: str) -> bool:
    """True when ``code`` is one UCUM grammar term; ``UcumGrammarError`` otherwise.

    A term is one or more ``atom[exponent]`` parts joined by ``.`` (product)
    or ``/`` (quotient); an exponent is an optionally-signed integer written
    straight after its atom, with no ``^`` and no space.
    """
    if not isinstance(code, str) or not code.strip():
        raise UcumGrammarError("an empty string is no UCUM code")
    if any(ch in code for ch in _UCUM_RESERVED):
        raise UcumGrammarError(
            f"{code!r}: square brackets are reserved for UCUM's own atoms")

    # ``1`` is UCUM's unity code; ``1`` is the only legal bare-digit term.
    if code.strip() == "1":
        return True

    parts = re.split(r"([./])", code.strip())
    operators = [parts[i] for i in range(1, len(parts), 2)]
    terms = parts[::2]
    if any(op not in (".", "/") for op in operators):
        raise UcumGrammarError(f"{code!r}: unknown operator")

    for term in terms:
        if not _term_is_grammatical(term):
            raise UcumGrammarError(f"{code!r}: term {term!r} is not UCUM")
    return True


def _term_is_grammatical(term: str) -> bool:
    """One ``atom`` or ``prefix+atom``, each with an optional exponent.

    ``nm`` is the prefix ``n`` on ``m``; ``cm-1`` is ``c`` on ``m`` with the
    exponent ``-1``; ``kg`` is ``k`` on ``g``. The prefix is stripped only
    when the rest is an atom, so an unknown ``nmX`` is refused, not misread.
    """
    if not term:
        raise UcumGrammarError("empty term")
    unit = _TERM.sub("", term)  # an exponent rides at the end, if there is one
    if unit in _UCUM_ATOMS:
        return True
    for prefix in _UCUM_PREFIXES:
        if unit.startswith(prefix) and unit[len(prefix):] in _UCUM_ATOMS:
            return True
    raise UcumGrammarError(
        f"{term!r}: {unit!r} is not a UCUM atom DELFIN registers")


def ucum_labelled(table: dict) -> list:
    """The registered definitions whose vocabulary is UCUM, read from ``table``."""
    return [d for d in table.values() if d.vocabulary == "UCUM"]


def enforce_ucum_grammar(unit) -> None:
    """Refuse a UCUM-labelled unit whose code fails the UCUM grammar.

    ``register()`` calls this for every unit before it enters the table, so
    an invalid code is refused at the layer that runs, never only checked
    in a test. A unit whose vocabulary is not UCUM (``[Eh]``, the hartree,
    vocabulary DELFIN) passes untouched.
    """
    if unit.vocabulary == "UCUM":
        check_ucum_grammar(unit.code)
