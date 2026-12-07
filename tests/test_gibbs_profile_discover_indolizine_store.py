"""Discover reproduces the private indolizine reference numbers.

The store is hash-checked against its manifest
(``delfin.fixtures_store.private_fixtures_path``); the test skips when
the store is not configured -- the acceptance lives in
``tests/fixtures/gibbs_profile/reference/indolizine_reference.json``
and the ORCA outputs stay private (LICENSE_GUARD.md rule family 2:
no ORCA output is committed).
"""
from __future__ import annotations

import json

import pytest

from delfin.fixtures_store import private_fixtures_path
from delfin.gibbs_profile.discover import discover

pytest.importorskip("delfin.fixtures_store",
                    reason="fixtures_store is part of delfin")

REFERENCE = "tests/fixtures/gibbs_profile/reference/indolizine_reference.json"


def _reference() -> dict:
    try:
        return json.loads(
            private_fixtures_path(REFERENCE).read_text())
    except LookupError:
        pytest.skip("private fixture store absent", allow_module_level=True)


def test_discover_returns_the_reference_species(tmp_path):
    ref = _reference()
    expected = ref["species"]
    assert len(expected) == 14
    # the store carries the outputs; discover reads the folder it names.
    root = private_fixtures_path(
        "tests/fixtures/gibbs_profile/indolizine")
    records = discover(root)
    by_key = {r.key: r for r in records}
    for name, want in expected.items():
        assert name in by_key, f"{name} not discovered"
        got = by_key[name]
        assert got.g_eh == pytest.approx(want["g_eh"], abs=1e-6), name
        assert got.formula == want["formula"], name
        assert got.charge == want["charge"], name
        assert len(got.imag_cm) == want["n_imag"], name
        assert got.xyz, name
        assert len(got.sha256) == 64, name
    assert len(records) == len(expected)
