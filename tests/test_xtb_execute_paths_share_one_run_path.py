"""xtb_opt and xtb_goat run through ONE path, byte-identically to before.

The two adapters' ``execute`` bodies were one run path written twice. The
census recorded that clone as a ``clone-size 151`` row anchored at
``xtb.py::XtbGoatAdapter.execute`` and ``::XtbOptAdapter.execute``; the row is
removed here (it must be, or it would let the number drift back up), so 151 no
longer identifies it — four clusters shared that size at the base commit. They
now delegate to ``_run_xtb_job``, which
takes the former differences (ORCA keyword, file stem, result-xyz name,
failure note) as data. What the calculation sees must not change by one byte:
this test drives BOTH old call sites — the real ``XtbOptAdapter().execute`` /
``XtbGoatAdapter().execute`` — and compares the generated ORCA input text, the
``run_orca`` argv and every StepResult field against
``tests/fixtures/xtb_execute_golden.json``, which was captured on the
pre-merge tree (commit freezing the fixture; capture script under scratch/).

The stub sits at ``delfin.orca.run_orca`` — the same seam the product's own
tests use (tests/test_an_mpi_start_without_sockets_is_explained.py:46) — so
the fake intercepts the real launch call, not a helper.

The claim that the clone is GONE (not just wrapped) belongs to
tests/test_the_duplication_census_freezes_its_number.py, which is red on the
base for exactly that reason; this test is the byte-identity lock that must
stay green on both sides.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pytest

import delfin.orca as orca_mod
from delfin.tools.adapters import xtb as xtb_adapter

GOLDEN = Path(__file__).parent / "fixtures" / "xtb_execute_golden.json"

# Must equal the capture script's structure exactly: same bytes in, same bytes
# of coordinate lines out.
XYZ_TEXT = (
    "3\nwater\n"
    "O 0.000000 0.000000 0.117790\n"
    "H 0.000000 0.755453 -0.471161\n"
    "H 0.000000 -0.755453 -0.471161\n"
)

# adapter name -> result-xyz filename, so the fake knows when to "succeed".
_RESULT_XYZ = {
    "xtb_opt": "xtb_opt.xyz",
    "xtb_goat": "xtb_goat.globalminimum.xyz",
}


def _drive(adapter_cls, mode: str) -> dict:
    """Execute one adapter for real, capturing the input text at the run_orca
    call exactly like the base-tree capture script did."""
    with tempfile.TemporaryDirectory() as td:
        work_dir = Path(td)
        geom = work_dir / "in.xyz"
        geom.write_text(XYZ_TEXT)

        calls: list[dict] = []

        def fake_run_orca(input_file_path, output_log, **kw):
            inp = Path(input_file_path)
            calls.append({
                "inp_text": inp.read_text() if inp.is_file() else None,
                "argv_inp": inp.name,
                "argv_out": Path(output_log).name,
                "argv_kwargs": {k: (str(v) == str(work_dir))
                                for k, v in kw.items()},
            })
            if mode == "success":
                (work_dir / _RESULT_XYZ[adapter_cls.name]).write_text(XYZ_TEXT)
                return True
            return False

        real = orca_mod.run_orca
        orca_mod.run_orca = fake_run_orca
        try:
            res = adapter_cls().execute(
                work_dir, geometry=geom, cores=2, charge=-1, mult=1,
                method="XTB2", maxcore=1234)
        finally:
            orca_mod.run_orca = real

        return {
            "calls": calls,
            "status": str(res.status),
            "geometry": res.geometry.name if res.geometry else None,
            "output_file": res.output_file.name if res.output_file else None,
            "data": dict(res.data),
            "error": res.error,
            "error_kind": str(res.error_kind),
        }


ADAPTERS = {
    "xtb_opt": xtb_adapter.XtbOptAdapter,
    "xtb_goat": xtb_adapter.XtbGoatAdapter,
}


@pytest.mark.parametrize("name", sorted(ADAPTERS))
@pytest.mark.parametrize("mode", ["success", "failure"])
def test_execute_is_byte_identical_to_the_frozen_base(name, mode):
    """Every observable of the real execute call equals the base-tree golden."""
    golden = json.loads(GOLDEN.read_text())[name][mode]
    assert _drive(ADAPTERS[name], mode) == golden


@pytest.mark.parametrize("name", sorted(ADAPTERS))
def test_missing_geometry_is_refused_inside_the_shared_helper(name, monkeypatch,
                                                             tmp_path):
    """The geometry guard lives in the ONE helper, and fires before any write.

    Asserting the error text alone measures nothing: the pre-merge bodies
    returned that same sentence from two copies. What this pins is that the
    call REACHES ``_run_xtb_job`` with no geometry, that the refusal comes from
    there, and that the refusal wrote no file."""
    reached: list[dict] = []
    real_helper = xtb_adapter._run_xtb_job

    def spy(adapter, work_dir, geometry, cores, **kw):
        reached.append({"name": adapter.name, "geometry": geometry})
        return real_helper(adapter, work_dir, geometry, cores, **kw)

    monkeypatch.setattr(xtb_adapter, "_run_xtb_job", spy)
    res = ADAPTERS[name]().execute(tmp_path, geometry=None, cores=1, charge=0)

    assert reached == [{"name": name, "geometry": None}]
    assert "geometry is required" in res.error
    assert not list(tmp_path.iterdir())


def test_both_execute_paths_delegate_to_the_shared_helper(monkeypatch, tmp_path):
    """The two old call sites reach ONE function: record every _run_xtb_job
    call while driving both adapters' execute, and show both landed there with
    their former per-method data."""
    seen: list[dict] = []
    real_helper = xtb_adapter._run_xtb_job

    def spy(adapter, work_dir, geometry, cores, **kw):
        seen.append({"name": adapter.name, "kw": kw})
        return real_helper(adapter, work_dir, geometry, cores, **kw)

    monkeypatch.setattr(xtb_adapter, "_run_xtb_job", spy)
    monkeypatch.setattr(orca_mod, "run_orca", lambda *a, **k: False)

    geom = tmp_path / "in.xyz"
    geom.write_text(XYZ_TEXT)
    xtb_adapter.XtbOptAdapter().execute(tmp_path, geometry=geom, cores=1,
                                        charge=0)
    xtb_adapter.XtbGoatAdapter().execute(tmp_path, geometry=geom, cores=1,
                                         charge=0)

    assert [s["name"] for s in seen] == ["xtb_opt", "xtb_goat"]
    opt, goat = seen
    assert (opt["kw"]["keyword"], opt["kw"]["stem"]) == ("OPT", "xtb_opt")
    assert (goat["kw"]["keyword"], goat["kw"]["stem"]) == ("GOAT", "xtb_goat")
    # The per-method differences ARE the only extra data the shared path
    # receives (beyond the caller's own kwargs, identical for both).
    per_method = {"keyword", "stem", "result_xyz", "failure_note"}
    assert per_method <= set(opt["kw"])
    assert set(opt["kw"]) == set(goat["kw"])
