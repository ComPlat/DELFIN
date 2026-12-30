"""Dispersion pairing knowledge must be executable, not only prose.

The knowledge store (``delfin/orca_knowledge/cards/*.json``) held the
dispersion/functional pairing only as dictionary prose, while
``orca_check_input`` answered ``findings: []`` for a spec pairing ``!D4``
with a functional DELFIN's own curated tables say is not parametrized for
D4 (e.g. M06-2X). The cards added in ``cards/dispersion.json`` carry an
executable ``applies`` condition plus a ``check``; the existing
``findings`` -> ``orca_check_input`` path evaluates them, so the check
must fire WITHOUT any engine change. (The review of the bundle later added
one canonicalisation in ``evaluate_check``: separator variants of a
functional spelling -- ``M06-2X`` / ``M062X`` -- are accused by the same
card, mirroring ``control_validator._FUNCTIONALS_NOSEP``.)

* Red on origin/main: no shipped card had an ``applies`` key (grep
  ``'"applies":'`` over ``cards/*.json`` was empty), so no
  ``dispersion.*`` finding existed for any description.
* Controls pass on BOTH trees: parametrized pairs (B3LYP + D4) must get no
  dispersion finding -- otherwise any input would be accused.
* The pin test holds the measured decision in ``control_validator.py``
  (curated tables lag behind ORCA, so a pairing hint must stay ADVISORY:
  ``validate_control_config`` logs it and does not refuse the CONTROL).
  That file stays untouched here; the test binds the behaviour.
"""
from __future__ import annotations

import ast
import json
import logging
import re
from pathlib import Path

import pytest

import delfin.orca_knowledge as ok
from delfin import api
from delfin.common.control_validator import validate_control_config


def _desc(**kw) -> dict:
    base = {"keywords": [], "blocks": {}, "method_family": "dft",
            "job": "opt", "charge": 0, "mult": 1, "orca_version": "6.1.1"}
    base.update(kw)
    return base


def _dispersion_findings(out: dict) -> list[dict]:
    return [f for f in out.get("findings", [])
            if str(f.get("id", "")).startswith("dispersion.")]


# ---------------------------------------------------------------- the judge

def test_d4_with_an_unparametrised_functional_is_a_card_finding():
    """The card check must fire on a D4 / unparametrised-functional spec.

    Red on origin/main: the store's findings for this description carried
    no dispersion entry -- no shipped card was executable for dispersion.
    """
    out = api.orca_check_input(json.dumps(
        _desc(keywords=["M062X", "D4", "def2-TZVP", "RKS"])))
    fired = _dispersion_findings(out)
    assert fired, (
        "no dispersion finding for D4 on a functional the curated tables "
        f"do not parametrize: {json.dumps(out)[:400]}")
    f = fired[0]
    assert "D4" in f.get("detail", "") + f.get("statement", "")
    # the detail must carry the executable pairing decision, not the
    # generic "forbidden keyword ... is set" line: mutating
    # forbids_detail's dispersion guard to the generic branch must fail
    # here, so assert the curated-table wording only the decision has
    assert "curated table" in f.get("detail", ""), (
        "detail lost the executable pairing decision — forbids_detail "
        f"took the generic branch: {f.get('detail')}")
    assert f.get("severity") == "warning", (
        "a pairing hint may not block: the curated tables lag behind ORCA")
    assert f.get("sources"), "the finding must name its source"
    assert out["ok"] is True, (
        "a warning-severity card finding must not flip the check to not-ok")


def test_d3bj_on_a_mnnesota_functional_fires_the_d3_card():
    """A second group fires too: M06L is parametrized for zero damping, not
    BJ damping (manual 3.4.1: Minnesota functionals want D3ZERO)."""
    out = api.orca_check_input(json.dumps(
        _desc(keywords=["M06L", "D3BJ", "def2-SVP", "RKS"], job="sp")))
    fired = [f for f in _dispersion_findings(out) if "M06L" in f.get("detail", "")]
    assert fired, f"D3BJ on M06L raised no card finding: {json.dumps(out)[:400]}"


def test_a_parametrised_pair_gets_no_dispersion_finding():
    """Selectivity: the check fires for the bad pair and STAYS SILENT for
    parametrized pairs -- one half without the other is no control.

    Red on origin/main: the positive anchor is red there (the store has no
    executable dispersion card, so the bad pair is NOT accused and the
    "stays silent" half below would pass vacuously on an empty store --
    the failure mode this pairing exists to exclude: a store that
    accuses everything and a store that checks nothing both pass a
    one-sided test).
    """
    # Positive anchor (red on base): the same store CAN accuse -- without
    # this, the loop below would be satisfied by a store with no cards.
    fired = _dispersion_findings(api.orca_check_input(json.dumps(
        _desc(keywords=["M062X", "D4", "def2-TZVP", "RKS"]))))
    assert fired, (
        "positive anchor missing: the store accuses nothing, so the "
        "silence asserted below would measure nothing")
    # Negative half: parametrized pairs (B3LYP + D4, PBE0 + D4, ...) must
    # not be accused -- a store that flagged every input would pass the
    # anchor and fail here.
    for kws in (["B3LYP", "D4", "def2-TZVP", "RKS"],
                ["PBE0", "D4", "def2-TZVP", "RKS"],
                ["B3LYP", "D3BJ", "def2-TZVP", "RKS"],
                ["M062X", "D3ZERO", "def2-TZVP", "RKS"]):
        out = api.orca_check_input(json.dumps(_desc(keywords=kws)))
        quiet = _dispersion_findings(out)
        assert not quiet, f"parametrized pair accused: {kws} -> {quiet}"


# ------------------------------------------------------------- the store

def test_the_store_ships_executable_dispersion_cards():
    """Count of cards with an ``applies`` key > 0 (the judge criterion).

    Red on origin/main: the count there is 0 -- every shipped card was a
    v1 statement card, which ``findings`` cannot fail on.
    """
    applicable = [c for c in ok.cards() if "applies" in c]
    assert len(applicable) > 0, "no shipped card carries an applies rule"
    ids = {c["id"] for c in applicable}
    assert {"dispersion.d4-unparametrized-functional",
            "dispersion.d3bj-unparametrized-functional",
            "dispersion.d3zero-unparametrized-functional"} <= ids
    for card in applicable:
        if card["id"].startswith("dispersion."):
            assert card["severity"] == "warning"
            assert card["sources"], "every card names its source"
            assert card.get("license") == "LGPL-3.0-or-later"


# The card data must stay the derivation it was generated from, or the
# store drifts silently away from the curated tables. Re-deriving here is
# the same rule scratch/generate_cards.py applied; it kills any mutant
# that drops or adds one functional in a forbids_keyword list.
_VALIDATOR_SRC = (Path(ok.__file__).parent.parent
                  / "common" / "control_validator.py")


def _expected_forbidden(table: str) -> set[str]:
    tree = ast.parse(_VALIDATOR_SRC.read_text(encoding="utf-8"))
    sets, vocab = {}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name.endswith("_FUNCTIONALS"):
                sets[name] = {ast.literal_eval(e) for e in node.value.elts}
            if name == "ORCA_FUNCTIONALS":
                vocab = {ast.literal_eval(e) for e in node.value.elts}
    # ORCA spelling aliases canonicalised to the curated tables' spelling
    # before the complement: BP is BP86 in ORCA, and BP86-D3(BJ)/-D4
    # parameters are published, so BP must not be flagged.
    aliases = {"BP": "BP86", "PBE0-DH": "PBE0DH", "PBE0-2": "PBE02"}
    out = set()
    for f in vocab:
        fu = f.upper().replace("_", "-")
        if re.search(r"-D[0-9]", fu) or aliases.get(fu, fu) in sets[table]:
            continue
        if ok.known_keyword(f):
            out.add(f.upper())
    return out


@pytest.mark.parametrize("card_id,table", [
    ("dispersion.d4-unparametrized-functional", "D4_FUNCTIONALS"),
    ("dispersion.d3bj-unparametrized-functional", "D3BJ_FUNCTIONALS"),
    ("dispersion.d3zero-unparametrized-functional", "D3ZERO_FUNCTIONALS"),
])
def test_card_lists_match_the_curated_table_derivation(card_id, table):
    """Every forbids_keyword entry is exactly the table's complement.

    Red on origin/main: the cards do not exist there, so the lookup below
    fails on the missing id.
    """
    card = next((c for c in ok.cards() if c["id"] == card_id), None)
    assert card is not None, f"{card_id} is not in the verified store"
    forbidden = {str(k).upper() for k in card["check"]["forbids_keyword"]}
    assert forbidden == _expected_forbidden(table), (
        f"{card_id} drifted from the curated-table derivation")


# ------------------------------------------------------- the validator pin

def test_control_validator_stays_non_blocking_for_a_dispersion_mismatch(caplog):
    """A dispersion mismatch is ADVISORY at BOTH layers, pinned and extended.

    PIN (the validator half, green on main and on this branch): a CONTROL
    pairing D4 with a functional the curated tables do not list is warned
    about and accepted -- it must NOT be refused. Measured decision: ORCA
    decides what is parametrized and DELFIN's tables lag behind it
    (control_validator.py, comment at the call site). This binds that
    behaviour so no later change can quietly make it blocking; the file
    itself is untouched here (claimed by another session).

    Red on origin/main: the card half at the bottom is new behaviour --
    the same mismatch seen through the knowledge API must ALSO stay
    advisory (warning-severity finding, check still ok). On the base no
    card finding exists there at all, so that assertion fails.
    """
    cfg = {"functional": "M062X", "disp_corr": "D4", "charge": 0,
           "method": "classic", "multiplicity": 1}
    # The validator says each note once per process (_LOGGED_NOTES); clear
    # that memory so the assertion does not depend on test order.
    from delfin.common import control_validator as cv
    cv._LOGGED_NOTES.clear()
    with caplog.at_level(logging.WARNING):
        validated = validate_control_config(dict(cfg))   # must NOT raise
    assert validated["disp_corr"] == "D4"
    warnings = [r.getMessage() for r in caplog.records
                if "may not be parametrized" in r.getMessage()]
    assert warnings, "the pairing hint must still be said"
    assert all(r.levelno == logging.WARNING for r in caplog.records
               if "may not be parametrized" in r.getMessage()), (
        "the dispersion pairing hint must stay a warning, never an error")
    # The card layer, same pairing: it must SEE the mismatch and still be
    # advisory -- a blocking card would make the store stricter than the
    # pinned validator, which the package forbids. Red on base (no card
    # finding exists there).
    card_out = api.orca_check_input(json.dumps(
        _desc(keywords=["M062X", "D4", "def2-TZVP", "RKS"])))
    card_fired = _dispersion_findings(card_out)
    assert card_fired, "the card layer must see the same mismatch"
    assert all(f.get("severity") == "warning" for f in card_fired), (
        "card findings must be advisory like the validator's, not blocking")
    assert card_out["ok"] is True, (
        "the card check must stay ok=True for a pairing hint")
