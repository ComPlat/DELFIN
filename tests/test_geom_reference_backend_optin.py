"""Licensing machines must not crash: the CSD/Mogul backend is opt-in only.

Root cause fixed here: ``geometry_reference.get_reference`` line ~121 selected
``CCDCMogulReference`` whenever a CCDC install was found (``ccdc.available()``),
and that backend's ``feature_density`` raises ``NotImplementedError`` — so on a
machine WITH a CSD licence the fragment-fit detector behaved differently (its
count became ``None`` through the dispatch's ``except Exception`` at
``run_all_detectors.py``) than on a machine without one.

The contract under test:
  * no ``ccdc`` import and no ``DELFIN_GEOM_REF`` -> COD, exactly as shipped;
  * a *found* CCDC installation (simulated) -> still COD, byte-identical record;
  * ``DELFIN_GEOM_REF=ccdc`` explicitly -> the backend is requested but not
    implemented: ``get_reference`` falls back to COD and says so once in a
    verdict note; nothing raises.

No test here calls a real ccdc API: the ``ccdc`` module is simulated with a
stub on ``sys.modules``, never installed.
"""
from __future__ import annotations

import json

import pytest

pytest.importorskip("numpy")
pytest.importorskip("rdkit")

from rdkit.Chem import AllChem
from rdkit import Chem

from delfin.weddell.detectors.geometry_reference import (
    CODFragmentLibrary,
    CCDCMogulReference,
    get_reference,
)
from delfin.weddell.detectors.metric_fragment_fit import fragment_fit_violations
from delfin.weddell.detectors import geometry_reference as gr


class _FakeCcdcModule:
    """Smallest stand-in for the ``ccdc`` package: importable, has ``mogul``."""

    __name__ = "ccdc"


def _install_fake_ccdc(monkeypatch):
    monkeypatch.setitem(__import__("sys").modules, "ccdc", _FakeCcdcModule())
    monkeypatch.setitem(__import__("sys").modules, "ccdc.mogul", _FakeCcdcModule())
    monkeypatch.setenv("CSD_LICENCE_FILE", "/tmp/fake-licences/fake.csc")
    return CCDCMogulReference()


def _methane():
    m = Chem.AddHs(Chem.MolFromSmiles("C"))
    AllChem.EmbedMolecule(m, randomSeed=0xC0FFEE)
    AllChem.MMFFOptimizeMolecule(m)
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    P = m.GetConformer().GetPositions()
    return syms, P


def test_no_install_and_no_switch_gives_cod(monkeypatch):
    monkeypatch.delenv("DELFIN_GEOM_REF", raising=False)
    for name in ("CSD_LICENCE_FILE", "CCDC_API_KEY", "CSDHOME"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setitem(__import__("sys").modules, "ccdc", None)
    ref = get_reference()
    assert ref.name == "cod"


def test_found_ccdc_install_is_ignored_and_verdict_is_byte_identical(monkeypatch):
    """A found CCDC installation must not change one byte of the verdict."""
    monkeypatch.delenv("DELFIN_GEOM_REF", raising=False)
    fake = _install_fake_ccdc(monkeypatch)
    assert fake.available(), "the fake install must look real for this test"

    # Without any install: the shipped verdict.
    monkeypatch.setitem(__import__("sys").modules, "ccdc", None)
    import sys as _sys
    _sys.modules.pop("ccdc", None)
    syms, P = _methane()
    no_licence = fragment_fit_violations(syms, P)
    reference = get_reference()

    # With a found install: same structure, same bytes, no exception. The
    # memo is cleared first, so the backend is chosen again WITH the install
    # in sight (without the reset the memo answered and the test could not
    # fail -- cr1 review R1).
    gr.reset()
    monkeypatch.setitem(__import__("sys").modules, "ccdc", _FakeCcdcModule())
    monkeypatch.setitem(__import__("sys").modules, "ccdc.mogul", _FakeCcdcModule())
    monkeypatch.setenv("CSD_LICENCE_FILE", "/tmp/fake-licences/fake.csc")
    with_licence = fragment_fit_violations(syms, P)
    ref2 = get_reference()

    assert ref2.name == reference.name == "cod"
    assert json.dumps(with_licence, sort_keys=True) == json.dumps(no_licence, sort_keys=True)


def test_explicit_ccdc_request_falls_back_to_cod_with_a_warning(monkeypatch):
    """DELFIN_GEOM_REF=ccdc: requested but unimplemented -> COD + one warning.

    A warning, not a verdict field: the reference answers only the per-frame
    fragment metric, never the judge's verdict (review of cod-reg-2412)."""
    monkeypatch.setenv("DELFIN_GEOM_REF", "ccdc")
    gr.reset()
    fake = _install_fake_ccdc(monkeypatch)
    assert fake.available()

    with pytest.warns(RuntimeWarning, match="DELFIN_GEOM_REF=ccdc") as rec:
        ref = get_reference()
        get_reference()                      # cached: no second warning
    assert ref.name == "cod", "the unimplemented Mogul backend must never be selected"
    assert len([w for w in rec if issubclass(w.category, RuntimeWarning)]) == 1
    syms, P = _methane()
    # nothing raises through the detector entry point either
    assert isinstance(fragment_fit_violations(syms, P), list)


def test_explicit_cod_request_is_unchanged(monkeypatch):
    import warnings
    monkeypatch.setenv("DELFIN_GEOM_REF", "cod")
    gr.reset()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert get_reference().name == "cod"
    gr.reset()


def test_ccdc_backend_never_raised_when_requested_but_unimplemented(monkeypatch):
    """The stub raises NotImplementedError today; the gate must answer through
    the COD fallback instead of letting it escape.  Direct backend probe."""
    monkeypatch.setenv("DELFIN_GEOM_REF", "ccdc")
    fake = _install_fake_ccdc(monkeypatch)
    backend = CCDCMogulReference()
    assert backend.available()
    # the backend is never asked directly by the dispatcher; through get_reference
    # the query lands on COD, so no NotImplementedError escapes.
    ref = get_reference()
    assert ref.name == "cod"
    d = ref.feature_density("bond", "C-H", 1.09)  # may be None (no data) — never raise
    assert d is None or isinstance(d, float)
