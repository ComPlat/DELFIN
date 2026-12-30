"""Dispersion/functional pairing is an executable card, not prose only.

The pairing knowledge lived as curated sets in
``delfin/common/control_validator.py`` (``D4_FUNCTIONALS``,
``D3BJ_FUNCTIONALS``, ``D3ZERO_FUNCTIONALS``) and a non-blocking warning. This
suite pins the executable cards in the one card store
(``delfin/orca_knowledge/cards/dispersion.json``) and the existing knowledge
API's use of them:

* ``orca_check_input`` (the agent tool behind ``delfin.api.orca_check_input``)
  returns a ``dispersion.*`` finding for a dispersion keyword paired with a
  functional DELFIN's curated tables do not list for it;
* a parametrized pairing yields no such finding (the control);
* the card store has at least one card carrying an ``applies`` condition;
* each card's ``forbids_keyword`` list is exactly the derivation from the
  curated tables on disk (no drift in either direction);
* every dispersion card names its source and licence;
* the CONTROL validator's dispersion warning stays NON-BLOCKING (pinned, the
  file itself is untouched);
* the executable decisions in ``delfin/orca_knowledge/dispersion_cards.py``
  answer exact values when called directly, and ``check_store`` refuses a
  card whose list drifts from them.

Red on origin/main: neither the cards nor ``dispersion_cards`` exist there.
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path

import pytest

from delfin.orca_knowledge import dispersion_cards

DISPERSION_CARDS = (Path(__file__).resolve().parents[1]
                    / "delfin" / "orca_knowledge" / "cards" / "dispersion.json")


def _desc(**kw) -> str:
    base = {"keywords": [], "blocks": {}, "method_family": "dft", "job": "sp",
            "charge": 0, "mult": 1, "elements": ["C", "H", "O"],
            "orca_version": "6.1.1"}
    base.update(kw)
    return json.dumps(base)


def _dispersion_findings(out: dict) -> list[dict]:
    return [f for f in out.get("findings", [])
            if str(f.get("id", "")).startswith("dispersion.")]


def _shipped_dispersion_cards() -> list[dict]:
    return json.loads(DISPERSION_CARDS.read_text(encoding="utf-8"))


# --------------------------------------------------------------- the product path

def test_orca_check_input_reports_d4_unparametrised_functional():
    """RED on origin/main: no executable dispersion card existed, so a D4 +
    M062X description came back with no finding at all (the canonical,
    separator-free spelling of the functional; ``M06-2X`` is accused too,
    see ``test_a_dash_spelled_unparametrized_functional_is_accused_too``)."""
    from delfin import api

    out = api.orca_check_input(_desc(keywords=["M062X", "D4", "def2-SVP"]))
    found = _dispersion_findings(out)
    assert found, f"no dispersion finding for M062X+D4: {out['findings']}"
    assert any(f["id"] == "dispersion.d4-unparametrized-functional" for f in found)
    assert all(f["severity"] == "warning" for f in found), found
    assert any("M062X" in str(f.get("detail", "")) for f in found), found
    # the detail must carry the executable pairing decision, not the
    # generic "forbidden keyword ... is set" line: mutating
    # forbids_detail's guards (the dispersion branch and the empty-applies
    # branch) to the generic text must fail here, so assert the
    # curated-table wording only the decision has
    assert any("is not in DELFIN's curated D4 table" in str(f.get("detail", ""))
               for f in found), (
        "detail lost the executable pairing decision — forbids_detail "
        f"took the generic branch: {[f.get('detail') for f in found]}")
    # the finding is advisory: no error severity, ok stays true
    assert out["ok"] is True


def test_orca_check_input_reports_d3bj_and_d3zero_unparametrised_functional():
    """RED on origin/main: the D3BJ and D3ZERO pairings had no card either."""
    from delfin import api

    d3bj = _dispersion_findings(api.orca_check_input(
        _desc(keywords=["M062X", "D3BJ"])))
    assert [f["id"] for f in d3bj] == ["dispersion.d3bj-unparametrized-functional"], d3bj

    d3 = _dispersion_findings(api.orca_check_input(
        _desc(keywords=["M062X", "D3"])))
    assert [f["id"] for f in d3] == ["dispersion.d3bj-unparametrized-functional"], d3

    d3zero = _dispersion_findings(api.orca_check_input(
        _desc(keywords=["B3P", "D3ZERO"])))
    assert [f["id"] for f in d3zero] == ["dispersion.d3zero-unparametrized-functional"], d3zero

    d30 = _dispersion_findings(api.orca_check_input(
        _desc(keywords=["B3P", "D30"])))
    assert [f["id"] for f in d30] == ["dispersion.d3zero-unparametrized-functional"], d30

    # M06L carries zero-damping parameters, not BJ (manual 3.4.1: the
    # Minnesota family wants D3ZERO).
    m06l = _dispersion_findings(api.orca_check_input(
        _desc(keywords=["M06L", "D3BJ", "def2-SVP"])))
    assert [f["id"] for f in m06l] == ["dispersion.d3bj-unparametrized-functional"], m06l


@pytest.mark.parametrize("kws", [
    ["BP", "D3BJ"], ["BP", "D4"], ["PBE0DH", "D3BJ"], ["PBE02", "D3ZERO"],
    ["PBE0-DH", "D3BJ"], ["PBE0-2", "D3ZERO"],
])
def test_an_orca_alias_of_a_curated_functional_is_not_accused(kws):
    """The four pairings the first review found falsely flagged.

    BP is BP86 in ORCA, PBE0DH/PBE02 are the curated spellings of
    PBE0-DH/PBE0-2; all carry published parameters. Both layers are
    asked: the shipped card data (through orca_check_input; red if a card
    lists the alias again) and the executable decision (red with the
    alias map in ``dispersion_cards._canonical`` emptied).
    """
    from delfin import api

    out = api.orca_check_input(_desc(keywords=kws))
    assert _dispersion_findings(out) == [], (kws, out["findings"])
    functional, keyword = kws
    assert dispersion_cards.pairing_finding(functional, keyword) is None, kws


def test_a_parametrized_pairing_has_no_dispersion_finding():
    """RED on origin/main: no dispersion card existed, so the control had
    nothing to pass against; on the branch the store carries the pairing rule
    (applies keyword D4/D3BJ/D3ZERO) and a functional the curated table lists
    for the correction is not accused."""
    from delfin import api

    cards = {c["id"]: c for c in _shipped_dispersion_cards()}
    d4 = cards["dispersion.d4-unparametrized-functional"]
    assert d4["applies"] == {"keyword": "D4"}
    assert "B3LYP" not in d4["check"]["forbids_keyword"]
    assert "PBE0" not in cards["dispersion.d3bj-unparametrized-functional"]["check"]["forbids_keyword"]
    assert "PBE0" not in cards["dispersion.d3zero-unparametrized-functional"]["check"]["forbids_keyword"]
    for kws in (["B3LYP", "D4", "def2-SVP"], ["PBE0", "D4"],
                ["PBE0", "D3BJ"], ["PBE0", "D3ZERO"], ["B3LYP", "D3BJ"],
                ["M062X", "D3ZERO"]):
        out = api.orca_check_input(_desc(keywords=kws))
        assert _dispersion_findings(out) == [], (kws, out["findings"])


def test_the_agent_tool_dispatch_returns_the_dispersion_finding(tmp_path, monkeypatch):
    """The same finding through the real tool dispatch the agent calls."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    ws = tmp_path / "ws"
    ws.mkdir()
    from delfin.agent import api_client as A

    perms = A.KitToolPermissions(workspace=str(ws))
    perms.mode = "bypassPermissions"
    perms.confirm_callback = lambda *a, **k: True
    executor = A._DocToolExecutor()
    raw = executor.execute(
        "orca_check_input",
        {"calc_description": _desc(keywords=["M062X", "D4", "def2-SVP"])},
        perms)
    out = json.loads(raw) if isinstance(raw, str) else raw
    assert any(f.get("id", "").startswith("dispersion.d4-")
               for f in out.get("findings", [])), out.get("findings")


# ------------------------------------------------------------ the card store data

def test_the_store_has_at_least_one_card_with_an_applies_condition():
    """RED on origin/main: no shipped card carried an ``applies`` key."""
    from delfin import orca_knowledge as ok

    with_applies = [c["id"] for c in ok.cards() if "applies" in c]
    assert with_applies, "no verified card in the store has an `applies` condition"
    assert "dispersion.d4-unparametrized-functional" in with_applies


def _expected_forbidden(table: set[str]) -> list[str]:
    """The derivation the cards are written from: ORCA functionals the
    curated table does not list, skipping name-encoded dispersions (-D<digit>)
    and names ORCA 6.1.1's own parser refuses, with ORCA spelling aliases
    canonicalised to the curated tables' spelling first (BP is BP86 in
    ORCA; BP86-D3(BJ)/-D4 parameters are published, so BP is not flagged).
    """
    from delfin.common import control_validator as cv
    from delfin.orca_knowledge import KEYWORDS_FILE, known_keyword

    catalogue = json.loads(KEYWORDS_FILE.read_text())
    refused = {str(x).lower() for x in catalogue.get("orca_parser_rejected", [])}
    aliases = {"BP": "BP86", "PBE0-DH": "PBE0DH", "PBE0-2": "PBE02"}
    out = []
    for name in sorted(set(cv.ORCA_FUNCTIONALS)):
        upper = name.strip().upper().replace("_", "-")
        if aliases.get(upper, upper) in table:
            continue
        if re.search(r"-D[0-9]", upper):
            continue
        if name.lower() in refused:
            continue
        if known_keyword(name):
            out.append(name)
    return out


@pytest.mark.parametrize("card_id, table_name, applies_keyword", [
    ("dispersion.d4-unparametrized-functional", "D4_FUNCTIONALS", "D4"),
    ("dispersion.d3bj-unparametrized-functional", "D3BJ_FUNCTIONALS", "D3BJ"),
    ("dispersion.d3zero-unparametrized-functional", "D3ZERO_FUNCTIONALS", "D3ZERO"),
])
def test_card_forbids_exactly_the_functionals_curated_tables_omit(
        card_id, table_name, applies_keyword):
    """The card cannot drift from the curated table: its forbids_keyword list
    equals the derivation from control_validator's table on disk."""
    from delfin.common import control_validator as cv

    cards = {c["id"]: c for c in _shipped_dispersion_cards()}
    assert card_id in cards, sorted(cards)
    card = cards[card_id]
    expected = _expected_forbidden(getattr(cv, table_name))
    assert sorted(card["check"]["forbids_keyword"]) == expected
    assert card["severity"] == "warning"


def test_every_dispersion_card_names_a_source_and_a_licence():
    """Each card names its source (manual section, DOI or DELFIN path) and
    its licence; none is empty."""
    from delfin import orca_knowledge as ok

    for card in _shipped_dispersion_cards():
        assert ok.validate(card) == [], (card["id"], ok.validate(card))
        sources = card.get("sources") or []
        assert sources, card["id"]
        assert any(s.get("type") in ("manual", "paper", "delfin-doc") for s in sources)
        assert str(card.get("license") or "").strip(), card["id"]


# ---------------------------------------------------- the validator stays advisory

def test_control_validator_dispersion_warning_stays_non_blocking(caplog):
    """RED on origin/main: the cards this test ties the validator's advisory
    warning to did not exist there.  Pins the validator: validate_control_config
    logs the dispersion pairing warning and does NOT raise, and every shipped
    dispersion card is also only a warning (the executable rule is never
    promoted to an error severity).

    delfin/common/control_validator.py is claimed by another session and is
    not edited by this change; this test holds its measured, advisory
    behaviour in place so the new cards never become a second blocking gate.
    """
    from delfin import define
    from delfin.common import control_validator as cv
    from delfin.config import parse_control_text, set_control_value

    cards = _shipped_dispersion_cards()
    assert len(cards) == 3, [c["id"] for c in cards]
    assert all(c["severity"] == "warning" for c in cards), [c["severity"] for c in cards]

    text = (define.OLD_TEMPLATE.replace("[CHARGE]", "0")
            .replace("[SOLVENT]", "water")
            .replace("method=[classic|manually|OCCUPIER]", "method=classic"))
    text = set_control_value(text, "smiles_converter", "NORMAL")
    text = set_control_value(text, "functional", "M062X")
    text = set_control_value(text, "disp_corr", "D4")
    config = parse_control_text(text)
    with caplog.at_level(logging.WARNING,
                         logger="delfin.common.control_validator"):
        validated = cv.validate_control_config(config)
    assert validated.get("functional") == "M062X"
    assert validated.get("disp_corr") == "D4"
    assert "may not be parametrized" in caplog.text
    # no blocking error list naming the pairing
    assert cv.validate_disp_corr_functional_combo("D4", "M062X") == [
        "D4 dispersion may not be parametrized for functional 'M062X'"
    ]


# ------------------------------------------ separator-insensitive accusation (F2)

def test_a_dash_spelled_unparametrized_functional_is_accused_too():
    """RED on the finished bundle before the canonicalisation fix: ORCA's own
    manual spells the functional ``M06-2X`` (and ``M06-L``), and
    ``control_validator`` canonicalises the separator variants to one
    functional (``_FUNCTIONALS_NOSEP``), but ``evaluate_check`` matched
    ``forbids_keyword`` exactly -- so a D4 description with ``M06-2X`` came
    back with no finding while ``M062X`` was accused. The accusation must
    not depend on the separator spelling of the same functional."""
    from delfin import api

    for kws, card_id in (
        (["M06-2X", "D4", "def2-SVP"],
         "dispersion.d4-unparametrized-functional"),
        (["M06-L", "D3BJ"], "dispersion.d3bj-unparametrized-functional"),
    ):
        out = api.orca_check_input(_desc(keywords=kws))
        found = _dispersion_findings(out)
        assert any(f["id"] == card_id for f in found), (kws, out["findings"])
        assert all(f["severity"] == "warning" for f in found), found
        assert out["ok"] is True


def test_the_separator_variant_fires_through_the_agent_tool(tmp_path, monkeypatch):
    """The dash-spelled functional reaches the finding through the real tool
    dispatch the agent calls, not only through ``delfin.api`` directly."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    ws = tmp_path / "ws"
    ws.mkdir()
    from delfin.agent import api_client as A

    perms = A.KitToolPermissions(workspace=str(ws))
    perms.mode = "bypassPermissions"
    perms.confirm_callback = lambda *a, **k: True
    executor = A._DocToolExecutor()
    raw = executor.execute(
        "orca_check_input",
        {"calc_description": _desc(keywords=["M06-2X", "D4", "def2-SVP"])},
        perms)
    out = json.loads(raw) if isinstance(raw, str) else raw
    assert any(f.get("id", "").startswith("dispersion.d4-")
               for f in out.get("findings", [])), out.get("findings")


# ------------------------------------------ the executable decisions, directly

def test_m062x_is_unparametrized_for_d4():
    assert dispersion_cards.is_unparametrized("M062X", "D4") is True


def test_b3lyp_is_parametrized_for_d4():
    assert dispersion_cards.is_unparametrized("B3LYP", "D4") is False


def test_m062x_pairing_finding_names_the_functional():
    detail = dispersion_cards.pairing_finding("M062X", "D4")
    # The wording claims only what the derivation supports: the curated
    # table omits the functional; ORCA decides the parameters.
    assert detail.startswith("M062X is not in DELFIN's curated D4 table")
    assert "ORCA decides" in detail
    assert "forbidden keyword" not in detail


def test_b3lyp_pairing_finding_is_none():
    assert dispersion_cards.pairing_finding("B3LYP", "D4") is None


def test_unknown_dispersion_keyword_refuses():
    with pytest.raises(ValueError, match="unknown dispersion keyword"):
        dispersion_cards.is_unparametrized("B3LYP", "D4XYZ")


@pytest.mark.parametrize("spelling, table, other", [
    ("D3BJ", "D3", "D3ZERO"), ("D30", "D3ZERO", "D3"),
])
def test_each_orca_spelling_reads_its_own_curated_table(spelling, table, other):
    """D3BJ is the BJ-damped D3, D30 the zero-damped D3: each spelling
    answers exactly like its table's key, and the two damping tables
    disagree somewhere, so a spelling mapped onto the wrong table fails.
    """
    from delfin.common import control_validator as cv

    names = sorted(set(cv.ORCA_FUNCTIONALS))
    mine = [dispersion_cards.is_unparametrized(f, spelling) for f in names]
    assert mine == [dispersion_cards.is_unparametrized(f, table) for f in names]
    assert mine != [dispersion_cards.is_unparametrized(f, other) for f in names]
    assert set(dispersion_cards.CURATED_TABLES) == {"D4", "D3", "D3ZERO"}


def test_card_drift_is_empty_on_the_shipped_store():
    assert dispersion_cards.card_drift() == []


def test_check_store_covers_drift(monkeypatch):
    """check_store refuses a card whose list drifts from the executable
    table: one card is fed through the loader card_drift reads
    (``delfin.orca_knowledge.cards``) with a list far shorter than the
    table, and check_store must name the drift."""
    import delfin.orca_knowledge as store

    real = store.cards(topic="dispersion")
    drifting = dict(next(c for c in real
                         if c["id"] == "dispersion.d4-unparametrized-functional"))
    drifting["check"] = {"forbids_keyword": ["M062X"]}

    def drifting_cards(*, include_unverified=False, topic=None):
        rows = real if topic is None else [
            c for c in real if c.get("topic") == topic]
        return [drifting if c["id"] == drifting["id"] else c for c in rows]

    monkeypatch.setattr(store, "cards", drifting_cards)
    problems = store.check_store()
    assert any(
        "executable table" in p.lower() and "does not forbid" in p.lower()
        for p in problems
    ), f"check_store refused nothing on a drifting card: {problems}"
