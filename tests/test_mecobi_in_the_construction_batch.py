"""The construction batch offers MeCoBi once the cluster batch has a worker for it.

MeCoBi joins rxembed / Molassembler / MetalloGen in the construction batch's
Builder dropdown (delfin.dashboard.construction_batch; CB_TOOL_CHOICES derives
it from delfin.cluster_bench.provenance.TOOLS): mode ``relax`` (as shipped,
every isomer relaxed with MeCoBi's own GFN2-xTB) and ``construction`` (the same
build without the relaxation).  The worker is delfin/cluster_bench/
tool_workers/smiles_worker.py, which hands MeCoBi its spec and the ``relax``
flag only -- not the MetalloGen geometries list, which MeCoBi does not take.
"""
from __future__ import annotations

import os

from delfin.cluster_bench.provenance import MODES, TOOLS
from delfin.cluster_bench.tool_workers import smiles_worker as sw
from delfin.dashboard import construction_batch as cb


def test_mecobi_is_offered_by_the_construction_batch():
    assert ("MECOBI", "mecobi") in cb.CB_TOOL_CHOICES


def test_mecobi_entry_and_modes_in_the_provenance_and_worker_tables():
    assert TOOLS["mecobi"] == {"worker": "smiles_worker.py", "mode": "relax", "workers": 48,
                               "threads": 1, "mem": "80G", "shard_size": 50, "needs_specs": True}
    assert TOOLS["mecobi"]["mode"] == "relax"
    assert MODES["mecobi"] == ("relax", "construction")
    assert sw.MODES["mecobi"] == ("relax", "construction")


def test_sw_run_passes_mecobi_the_relax_flag_and_not_the_geometries(tmp_path, monkeypatch):
    """Mode ``relax`` passes ``relax=True``, mode ``construction`` passes
    ``relax=False``; MetalloGen keeps exactly the options it always got."""
    calls = []

    def fake(source, work, options):
        calls.append((dict(source), dict(options)))
        return ([], {})

    monkeypatch.setitem(sw.st.RUNNERS, "mecobi", fake)
    rec = {"status": "ok", "metal": "Pt", "ligands": []}
    sw.sw_run("mecobi", dict(rec), str(tmp_path), "relax")
    sw.sw_run("mecobi", dict(rec), str(tmp_path), "construction")
    assert calls == [(dict(rec), {"relax": True}), (dict(rec), {"relax": False})]

    monkeypatch.setitem(sw.st.RUNNERS, "metallogen", fake)
    sw.sw_run("metallogen", dict(rec), str(tmp_path), "common")
    assert calls[-1] == (dict(rec),
                         {"geometries": "common", "partial_xyz": os.path.join(str(tmp_path),
                                                                              "partial.xyz")})


def test_every_other_tools_entry_is_unchanged():
    """The seven pre-existing TOOLS entries, as they were before MeCoBi was
    added: the new key moves nothing that was already there."""
    expected = {
        "manta": {"worker": None, "mode": "champion", "workers": 36, "threads": 7,
                  "mem": "72G", "shard_size": 500, "needs_specs": False},
        "architector": {"worker": "bench_worker.py", "mode": "full", "workers": 48, "threads": 1,
                        "mem": "80G", "shard_size": 250, "needs_specs": True},
        "molsimplify": {"worker": "bench_worker.py", "mode": "full", "workers": 48, "threads": 1,
                        "mem": "80G", "shard_size": 250, "needs_specs": True},
        "mace": {"worker": "mace_worker.py", "mode": "paper", "workers": 48, "threads": 1,
                 "mem": "80G", "shard_size": 250, "needs_specs": True},
        "rxembed": {"worker": "smiles_worker.py", "mode": "default", "workers": 48, "threads": 1,
                    "mem": "80G", "shard_size": 250, "needs_specs": True},
        "molassembler": {"worker": "smiles_worker.py", "mode": "default", "workers": 48, "threads": 1,
                         "mem": "80G", "shard_size": 250, "needs_specs": True},
        "metallogen": {"worker": "smiles_worker.py", "mode": "common", "workers": 48, "threads": 1,
                       "mem": "80G", "shard_size": 50, "needs_specs": True},
    }
    for tool, entry in expected.items():
        assert TOOLS[tool] == entry, tool
    assert set(TOOLS) == set(expected) | {"mecobi"}
