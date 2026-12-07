"""The core names no domain's vocabulary, read from the source that ships.

The claim "a second science plugs in without touching core" is only true while
core holds no science's words. The base version asserted it in prose -- and
held ``Hartree``, ``kcal/mol``, ``cm-1``, ``Debye`` and a MOLAR energy base in
``core/units.py``, plus ``SMILES``/``InChI``/``InChIKey``/``ChEBI`` in
``core/identifier.py``. The prose was therefore false in the one place it was
most expensive to be false: the fix for a second domain was an edit to core.

This test reads the shipped files under ``delfin/ontology/core/`` as TEXT, so
it answers for what is committed rather than for what is imported, and it
refuses a chemistry or materials term in any of them.

Two kinds of exception, both explicit and both narrow:

* a term that is the same word in another science is not a domain word. Those
  are listed in ``_SHARED`` with the reason;
* a mention inside a prose paragraph that explains what the core does NOT
  hold is still a mention, so the docstrings simply do not spell the terms --
  the test then needs no allowance for prose at all, which is why there are
  none below.

RED on the base: ``Hartree``, ``kcal``, ``cm-1``, ``Debye``, ``SMILES``,
``InChI`` and ``ChEBI`` all appear in the core sources there, so this test
fails there naming them -- which is the reason it exists.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "delfin" / "ontology" / "core"

#: Vocabulary of a particular science. A core that needs one of these has
#: stopped being neutral: the next domain would have to edit core to add its
#: own, and the whole point is that it does not.
_DOMAIN_WORDS = (
    # chemistry's units -- these belong to domains/chemistry/units.py
    "hartree", "[eh]", "kcal", "debye", "angstrom", "ångström", "wavenumber",
    "cm-1", "cm^-1", "ev/atom", "da",
    # chemistry's identifier schemes -- domains/chemistry/identifiers.py
    "smiles", "inchi", "inchikey", "chebi",
    # chemistry's property vocabulary
    "gibbs", "enthalpy", "singlet", "triplet", "homo", "lumo", "pka",
    "spin-orbit", "soc", "risc", "isc",
    # other sciences' words, so that a later pack's term does not arrive here
    "gpa", "millimolar", "icsd",
)

#: Words that LOOK like one science's and are in fact general. Each needs its
#: reason, because an allowance without one is how the list stops meaning
#: anything.
_SHARED = {
    # A molar energy is a dimension of the core on purpose (item 1: "molar is
    # a dimension of its own"), so the word "molar" is core vocabulary.
    "molar": "the core owns a molar_energy dimension by decision",
    # "energy", "mass", "pressure" and the rest are physical dimensions, not
    # one science's terms.
    "energy": "a physical dimension",
    "mass": "a physical dimension",
}

_WORD = re.compile(r"[A-Za-z][A-Za-z0-9_.\-\[\]^]*")


def _core_sources() -> list[Path]:
    """Every shipped source of the core, or an assertion that there are none."""
    assert CORE.is_dir(), f"the core is not in this tree: {CORE}"
    files = sorted(CORE.rglob("*.py"))
    assert files, f"no sources under {CORE}: a scan of nothing is not a pass"
    return files


def _tokens(text: str) -> set[str]:
    return {word.lower().rstrip(".") for word in _WORD.findall(text)}


def test_the_scan_finds_the_core_and_a_real_population():
    """The control. An empty or mis-rooted scan would report no domain words
    for the wrong reason, so the population is asserted first."""
    sources = _core_sources()
    assert len(sources) >= 5, [str(p) for p in sources]
    names = {p.name for p in sources}
    assert {"units.py", "identifier.py", "prov.py", "quantity.py",
            "registry.py", "rules.py"} <= names, names
    joined = "".join(p.read_text(encoding="utf-8") for p in sources)
    assert _tokens(joined), "the token scan found nothing, so it measures nothing"


def test_no_core_source_names_a_domain_word():
    """The claim, measured: not one of the domain words appears in core.

    Named input that makes it fail: putting ``"Hartree"`` in ``units.py`` --
    which is what the base tree did, along with ``kcal/mol``, ``cm-1``,
    ``Debye`` and a ``[Eh]`` code.
    """
    found: dict[str, list[str]] = {}
    for path in _core_sources():
        text = path.read_text(encoding="utf-8")
        hits = sorted(word for word in _DOMAIN_WORDS
                      if word in _tokens(text))
        if hits:
            found[str(path.relative_to(ROOT))] = hits
    assert not found, (
        "core names another science's vocabulary, so a second domain cannot "
        "plug in without editing core: "
        + "; ".join(f"{path}: {', '.join(words)}" for path, words in found.items())
        + ". Move it into the domain pack that owns it (see "
          "delfin/ontology/domains/chemistry/).")


def test_the_allowance_list_is_not_a_loophole():
    """Every shared word has a reason, and every allowed word really does
    appear -- a stale allowance is how the list stops being read."""
    sources = _core_sources()
    joined = "".join(p.read_text(encoding="utf-8") for p in sources)
    tokens = _tokens(joined)
    for word, reason in _SHARED.items():
        assert reason.strip(), f"the allowance for {word!r} has no reason"
    stale = [word for word in _SHARED if word not in tokens]
    assert not stale, (
        "these allowances are for words core no longer uses, so they excuse "
        f"nothing and hide a future use: {stale}")
