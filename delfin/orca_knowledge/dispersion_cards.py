"""Executable dispersion-pairing decisions for the card store.

The dispersion cards in ``cards/dispersion.json`` carry the pairing data
(``applies`` + ``check``), which the existing ``findings`` ->
``orca_check_input`` path evaluates. This module carries the DECISIONS that
decide whether a pairing is a card finding, as plain Python the land
check's mutation gate can mutate and the tests call directly:

* :func:`is_unparametrized` -- is a functional missing from the curated
  D4/D3/D3ZERO parameter tables (a case-folded, exact-match membership
  decision)?
* :func:`pairing_finding` -- the pairing verdict for one functional and
  one dispersion keyword, or ``None`` when the pairing is fine.

Every function here is reached from ``orca_check_input`` through
``delfin/orca_knowledge/checks.py::findings`` (the card engine drives the
JSON cards; this module is the executable half of the same decision, kept
in Python so a mutant of a decisive line is measurable).
"""
from __future__ import annotations

from delfin.common.control_validator import (
    D3BJ_FUNCTIONALS,
    D3ZERO_FUNCTIONALS,
    D4_FUNCTIONALS,
    ORCA_FUNCTIONALS,
)

# The curated tables lag behind ORCA: a pairing hint stays advisory. These
# are the functionals DELFIN's curated tables omit for each dispersion
# keyword -- a card fires when the input's functional is a member. Each
# table is the exact complement of the matching shipped card's
# ``check.forbids_keyword`` list (card_drift refuses on drift).
UNPARAMETRIZED_D4 = frozenset({
    "B2K-PLYP", "B2T-PLYP", "B3LYP/G", "B3P", "B97", "B97-3C", "B97M-V",
    "BHLYP", "BNULL", "BP", "BVWN", "DSD-BLYP", "DSD-PBEB95", "DSD-PBEP86",
    "G1LYP", "G1P", "G3LYP", "G3P", "GP", "HF-3C", "HFS", "LC-PBE", "LDA",
    "LSD", "M062X", "PBE-QIDH", "PBE0-2", "PBE0-DH", "PBEH-3C", "PW91_0",
    "PWLDA", "PWP", "R2SCAN-3C", "RI-B2PLYP", "RSX-0DH", "RSX-QIDH",
    "SCANFUNC", "VWN", "VWN3", "VWN5", "WB97M-V", "WB97X-2", "WB97X-V",
})

# One data source: the complement is DERIVED at runtime from the curated
# tables in ``delfin.common.control_validator`` -- the same tables the
# cards' ``check.forbids_keyword`` lists were derived from -- so the two
# cannot disagree and the hand copy is gone. ORCA spelling aliases are
# canonicalised to the curated tables' spelling before the complement
# (BP is BP86 in ORCA; BP86-D3(BJ)/-D4 parameters are published, so BP
# must not be flagged).
CURATED_TABLES = {
    "D4": D4_FUNCTIONALS,
    "D3": D3BJ_FUNCTIONALS,
    "D3BJ": D3BJ_FUNCTIONALS,
    "D3ZERO": D3ZERO_FUNCTIONALS,
    "D30": D3ZERO_FUNCTIONALS,
}


def _canonical(functional: str) -> str:
    """The curated tables' spelling for one ORCA functional name.

    ``_FUNCTIONALS_NOSEP`` from the curated module maps separator-free
    lower-case spellings to the canonical ORCA spelling; a small alias
    map covers the spellings where the curated tables use a different
    form than ORCA's own (BP -> BP86, PBE0-DH -> PBE0DH, PBE0-2 -> PBE02).
    """
    aliases = {"BP": "BP86", "PBE0-DH": "PBE0DH", "PBE0-2": "PBE02"}
    name = str(functional).strip().upper()
    return aliases.get(name, name)


def _complement(keyword: str) -> frozenset[str]:
    """ORCA functionals the curated table for ``keyword`` does not list.

    Derived at runtime, so a curated-table update moves the complement
    without this module changing. Aliases are canonicalised first, so a
    spelling whose target IS in the table (BP -> BP86) is not flagged.
    Restricted to keywords ORCA's own parser knows: name-encoded
    dispersions (``-D<digit>``) and spellings ORCA 6.1.1's parser
    refuses never reach a real ORCA input, so flagging them would be
    noise (and the card validator refuses them).
    """
    from . import known_keyword, KEYWORDS_FILE
    import json
    import re

    catalogue = json.loads(KEYWORDS_FILE.read_text())
    refused = {str(x).lower() for x in catalogue.get("orca_parser_rejected", [])}
    table = CURATED_TABLES[keyword]
    known = {t.upper() for t in table}
    return frozenset(
        f for f in ORCA_FUNCTIONALS
        if _canonical(f) not in known
        and not re.search(r"-D[0-9]", f.upper())
        and f.lower() not in refused
        and known_keyword(f)
    )


COMPLEMENT_FOR_KEYWORD = {kw: _complement(kw) for kw in CURATED_TABLES}

#: Which dispersion keyword each table answers, exactly as ORCA spells it.
TABLE_FOR_KEYWORD = COMPLEMENT_FOR_KEYWORD


def is_unparametrized(functional: str, dispersion_keyword: str) -> bool:
    """Whether the curated tables omit ``functional`` for this dispersion.

    Case-folded exact match against the keyword's table; an unknown
    dispersion keyword refuses (fails closed) instead of answering.
    """
    table = TABLE_FOR_KEYWORD.get(str(dispersion_keyword).strip().upper())
    if table is None:
        raise ValueError(f"unknown dispersion keyword {dispersion_keyword!r}")
    return str(functional).strip().upper() in {t.upper() for t in table}


def pairing_finding(functional: str, dispersion_keyword: str) -> str | None:
    """The pairing verdict for one functional + dispersion keyword.

    Returns a finding detail when the curated tables omit the functional
    (the card's finding), or ``None`` when the pairing is parametrized.
    Refuses (raises) when the dispersion keyword is unknown -- a typo in
    the keyword list must not silently pass as "no finding".
    """
    if not is_unparametrized(functional, dispersion_keyword):
        return None
    return (
        f"{dispersion_keyword} is not in DELFIN's curated table for "
        f"{functional}; ORCA decides whether the pairing carries published "
        f"parameters. Check the ORCA manual before trusting this pairing."
    )


def card_drift() -> list[str]:
    """Every way the executable tables and the shipped cards disagree.

    Checks, for each shipped dispersion card, that the card's ``check``
    forbidden keyword list matches the table this module carries for the
    card's ``applies`` keyword. A mismatch means the JSON data and the
    executable decision have drifted apart -- ``python -m
    delfin.orca_knowledge check`` refuses (the caller fails closed) until
    one of the two is corrected.
    """
    from . import cards as load_cards
    problems: list[str] = []
    for card in load_cards(topic="dispersion"):
        check = card.get("check") or {}
        forbidden = {str(kw).upper() for kw in check.get("forbids_keyword") or []}
        applies = card.get("applies") or {}
        keyword = _applies_keyword(applies)
        table = TABLE_FOR_KEYWORD.get(keyword)
        if table is None:
            problems.append(
                f"{card.get('id')}: no executable table for keyword {keyword!r}")
            continue
        for functional in forbidden:
            if not is_unparametrized(functional, keyword):
                problems.append(
                    f"{card.get('id')}: card forbids {functional!r} but the "
                    f"executable table for {keyword} does not list it")
        for functional in table:
            if str(functional).upper() not in forbidden:
                problems.append(
                    f"{card.get('id')}: executable table lists {functional!r} "
                    f"but the card does not forbid it")
    return problems


def _applies_keyword(applies: dict) -> str:
    """The dispersion keyword a card's ``applies`` condition carries.

    A single ``{'keyword': 'D4'}`` answers 'D4'; an ``any`` of several
    keywords answers the first spelling the table knows (a card that
    fires for both D3 and D3BJ spellings shares one table). Empty string
    when no spelling matches -- the caller reports the drift.
    """
    if "keyword" in applies:
        return str(applies["keyword"]).upper()
    for sub in applies.get("any") or []:
        if isinstance(sub, dict) and "keyword" in sub:
            spelling = str(sub["keyword"]).upper()
            if spelling in TABLE_FOR_KEYWORD:
                return spelling
    return ""
