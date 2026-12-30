"""The executable dispersion decisions are product code a mutant can be
judged by.

The land check's mutation gate draws mutants from changed ``.py`` product
files only; this bundle's pairing decision was JSON data, so no mutant
could be applied. ``delfin/orca_knowledge/dispersion_cards.py`` carries the
decisions as Python -- these tests call the functions DIRECTLY and assert
exact values, so a flipped comparison, a negated return or a dropped
table element changes the verdict.

* Red on origin/main: ``delfin/orca_knowledge/dispersion_cards.py`` does
  not exist there, so the import fails.
* Controls on BOTH trees: ``checks.evaluate_check`` on the shipped cards
  answers ``[]`` for B3LYP + D4 (parametrized) and non-empty for
  M062X + D4 -- the card engine's own verdict, unchanged by this module.
"""
from __future__ import annotations

import pytest

from delfin.orca_knowledge import dispersion_cards


def test_m062x_is_unparametrized_for_d4():
    assert dispersion_cards.is_unparametrized("M062X", "D4") is True


def test_b3lyp_is_parametrized_for_d4():
    assert dispersion_cards.is_unparametrized("B3LYP", "D4") is False


def test_m062x_pairing_finding_names_the_functional():
    detail = dispersion_cards.pairing_finding("M062X", "D4")
    assert "M062X" in detail
    assert "D4" in detail
    # Point 3: the wording claims only what the derivation supports --
    # the curated table omits the functional; ORCA decides the parameters.
    assert "not in DELFIN's curated table" in detail
    assert "ORCA decides" in detail
    # the generic detail must never leak through this branch
    assert "forbidden keyword" not in detail


def test_b3lyp_pairing_finding_is_none():
    assert dispersion_cards.pairing_finding("B3LYP", "D4") is None


def test_unknown_dispersion_keyword_refuses():
    with pytest.raises(ValueError, match="unknown dispersion keyword"):
        dispersion_cards.is_unparametrized("B3LYP", "D4XYZ")


def test_card_drift_is_empty_on_the_shipped_store():
    assert dispersion_cards.card_drift() == []


def test_check_store_covers_drift():
    # check_store extends its problems with the executable-table drift
    # check: a store whose card omits a forbidden functional the table
    # carries must be refused. Feed one drifting card through the loader
    # card_drift actually reads -- delfin.orca_knowledge.cards, which
    # card_drift imports as load_cards -- and expect check_store to name
    # the drift: a refusal, not an empty answer.
    import delfin.orca_knowledge as store

    real = store.cards(topic="dispersion")
    drifting = dict(real[0])
    drifting["check"] = {"forbids_keyword": ["M062X"]}  # table lists far more

    def drifting_cards(*, include_unverified=False, topic=None):
        rows = real if topic is None else [
            c for c in real if c.get("topic") == topic]
        return [drifting if c["id"] == "dispersion.d4-unparametrized-functional"
                else c for c in rows]

    store.cards = drifting_cards
    try:
        problems = store.check_store()
    finally:
        import importlib
        importlib.reload(store)
    assert any(
        "executable table" in p.lower() and "does not forbid" in p.lower()
        for p in problems
    ), (
        f"check_store refused nothing on a drifting card: {problems}"
    )
