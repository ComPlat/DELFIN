"""The approximation/SCF/task share: honest status, dash-tolerant lookup.

A grounded record states what its keyword does; a placeholder (an OPI
catalog docstring, "see manual page") is a draft. The input spelling
without dashes finds the record the manual writes with them.
"""
from __future__ import annotations

from delfin.orca_knowledge.dictionary import explain, records

_PLACEHOLDERS = ("OPI catalog:", "see manual page", "see page",
                 "Not documented under this exact spelling")


def test_the_share_is_loaded():
    # Precondition: the dictionary must actually hold records.  An empty
    # records() makes every claim below vacuous -- the loop never runs.
    assert records(), 'the dictionary must hold records'
    assert explain("stabmaxdim") is not None


def test_a_grounded_record_states_its_purpose():
    records_list = list(records())
    # Precondition: at least one grounded record must exist, so the loop
    # below really runs.  A store where every record is a draft would
    # pass vacuously -- the claim would never be tested.
    grounded = [r for r in records_list if r.get("status") == "grounded"]
    assert grounded, (
        'the dictionary must hold at least one grounded record; '
        f'got {len(records_list)} records, none grounded')
    for rec in grounded:
        purpose = rec.get("purpose") or ""
        assert purpose and not any(p in purpose for p in _PLACEHOLDERS), \
            rec.get("keyword")


def test_a_dashed_manual_spelling_is_found_without_dashes():
    records_list = list(records())
    dashed = next((r["keyword"] for r in records_list
                   if "-" in r["keyword"]), None)
    # Precondition: the store must hold a dashed manual spelling, so the
    # dash-tolerant lookup below really runs.
    assert dashed is not None, (
        'the dictionary must hold a dashed manual spelling')
    found = explain(dashed.replace("-", ""))
    assert found is not None
