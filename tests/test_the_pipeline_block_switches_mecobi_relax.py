"""The pipeline block's ``mecobi_relax`` reaches the MeCoBi build.

``MECOBI_RELAX`` already switches the CONTROL route (delfin.smiles_converter.
``smiles_to_xyz_with`` reads it from the run's config); the ``smiles_to_xyz``
block (delfin/tools/adapters/smiles.py) now carries the same switch as its own
``mecobi_relax`` parameter. Driven through the REAL adapter path
(SmilesToXyzAdapter.execute) with the build dispatch mocked — no real MeCoBi:

1. the parameter exists and defaults to True (MeCoBi as shipped);
2. ``mecobi_relax=False`` reaches the build for MECOBI as the
   ``MECOBI_RELAX`` spelling the CONTROL route uses;
3. for every other converter the parameter is ignored: the build call is
   unchanged, no ``MECOBI_RELAX`` key reaches the dispatch.
"""
from __future__ import annotations

import pytest

from delfin.tools.adapters.smiles import SmilesToXyzAdapter


def _spec(adapter):
    return {p.name: p for p in adapter.params}


def test_the_block_declares_mecobi_relax_defaulting_to_relaxed():
    adapter = SmilesToXyzAdapter()
    spec = _spec(adapter)
    assert spec["mecobi_relax"].type == "bool"
    assert spec["mecobi_relax"].default is True
    # it is the pendant of the CONTROL key, and the description says so
    assert "MECOBI_RELAX" in spec["mecobi_relax"].description


def test_mecobi_relax_false_reaches_the_mecobi_build(tmp_path, monkeypatch):
    import delfin.workflows.pipeline as pipeline

    calls = []

    def fake_dispatch(smiles, converter, start_path, config):
        calls.append((smiles, converter, config))
        start_path.write_text("Pt 0 0 0")
        return "Pt 0 0 0"

    monkeypatch.setattr(pipeline, "build_smiles_geometry", fake_dispatch)
    adapter = SmilesToXyzAdapter()
    work = tmp_path / "mecobi-relax-off"
    work.mkdir(parents=True, exist_ok=True)

    res = adapter.execute(work, smiles="[Pt](Cl)(Cl)(N)N",
                         converter="MECOBI", mecobi_relax=False)

    assert len(calls) == 1
    smiles, converter, config = calls[0]
    assert converter == "MECOBI"
    # the CONTROL spelling: the dispatch reads MECOBI_RELAX from this config
    assert config["MECOBI_RELAX"] == "no"

    assert res.status.value == "success"


def test_mecobi_relax_default_builds_as_shipped(tmp_path, monkeypatch):
    import delfin.workflows.pipeline as pipeline

    calls = []

    def fake_dispatch(smiles, converter, start_path, config):
        calls.append(config)
        start_path.write_text("Pt 0 0 0")
        return "Pt 0 0 0"

    monkeypatch.setattr(pipeline, "build_smiles_geometry", fake_dispatch)
    adapter = SmilesToXyzAdapter()
    work = tmp_path / "mecobi-relax-default"
    work.mkdir(parents=True, exist_ok=True)

    adapter.execute(work, smiles="[Pt](Cl)(Cl)(N)N", converter="MECOBI")

    assert calls[0]["MECOBI_RELAX"] == "yes"


@pytest.mark.parametrize("converter", ["ARCHITECTOR", "MOLASSEMBLER", "METALLOGEN"])
def test_other_converters_build_unchanged_without_the_key(tmp_path, monkeypatch,
                                                          converter):
    import delfin.workflows.pipeline as pipeline

    calls = []

    def fake_dispatch(smiles, converter, start_path, config):
        calls.append(config)
        start_path.write_text("Pt 0 0 0")
        return "Pt 0 0 0"

    monkeypatch.setattr(pipeline, "build_smiles_geometry", fake_dispatch)
    adapter = SmilesToXyzAdapter()
    work = tmp_path / f"other-{converter}"
    work.mkdir(parents=True, exist_ok=True)

    adapter.execute(work, smiles="[Pt](Cl)(Cl)(N)N",
                    converter=converter, mecobi_relax=False)

    assert len(calls) == 1
    assert "MECOBI_RELAX" not in calls[0], calls[0]


def test_default_route_has_no_build_dispatch_to_ignore(tmp_path, monkeypatch):
    """Without converter, the plain RDKit route runs and no config is built."""
    import delfin.workflows.pipeline as pipeline

    def fail_dispatch(*args, **kwargs):
        raise AssertionError("the default route must not reach the dispatch")

    monkeypatch.setattr(pipeline, "build_smiles_geometry", fail_dispatch)
    adapter = SmilesToXyzAdapter()
    work = tmp_path / "plain-route"
    work.mkdir(parents=True, exist_ok=True)

    res = adapter.execute(work, smiles="C", mecobi_relax=False)
    assert res.status.value == "success"
