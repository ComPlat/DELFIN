"""SELECTION_ENERGY: the energy head of the WEDDELL selection.

Off by default and then byte-identical to origin/main (the golden fixture);
on, the first K clean frames of WEDDELL's order go in energy order while hard
and unjudged frames stay behind every clean one; energies are computed at the
funnel's own multiplicities and charge (never chosen, never compared across);
a g-xTB frame without an energy falls back to GFN2 and says so; the screen
finds the selection's single points in its cache.  The case is
``tests/selection_energy_case.py`` (constructed, no crystal data).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
import selection_energy_case as case  # noqa: E402

from delfin.workflows import selection as sel  # noqa: E402
from delfin.workflows import selection_energy as se  # noqa: E402

GOLDEN = json.loads((ROOT / "tests" / "fixtures" / "selection_energy_head_golden.json")
                    .read_text(encoding="utf-8"))


def _energy_ctx_for_test(*mults, first=None, assumed=False):
    return se.EnergyContext(charge=0, multiplicities=tuple(mults), first=first or mults[0],
                            source="test", assumed=assumed)


def _run_energy_case(tmp_path, monkeypatch, *, context=None, calls=None, by_mult=None,
                     **energy):
    monkeypatch.setattr(se, "selection_frame_energy", case.energy_case_stub(calls, by_mult))
    return sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                             settings=case.energy_case_settings(**energy),
                             workdir=tmp_path / "SELECT", judge=case.energy_case_judge,
                             notes=["constructed case"], energy_context=context)


def _report_order(result):
    report = json.loads(result.report_path.read_text(encoding="utf-8"))
    return [row["index"] for row in report["frames"]], report


# --------------------------------------------------------------------------
# Off: main's bytes
# --------------------------------------------------------------------------

def test_off_writes_mains_report_and_frames_byte_for_byte(tmp_path, monkeypatch):
    def _no_energy(*_a, **_k):
        raise AssertionError("an energy was computed with SELECTION_ENERGY off")
    monkeypatch.setattr(se, "selection_frame_energy", _no_energy)
    result = case.energy_case_run_off(tmp_path / "SELECT")
    assert result.report_path.read_text(encoding="utf-8") == GOLDEN["selection_report"]
    assert (tmp_path / "SELECT" / "selected.xyz").read_text(encoding="utf-8") \
        == GOLDEN["selected_xyz"]
    assert result.energy is None


@pytest.mark.parametrize("config", [
    {}, {"SELECTION_ENERGY": ""}, {"SELECTION_ENERGY": "none"},
    {"SELECTION_ENERGY": "[none|gfnff|gfn2|gxtb]", "SELECTION_ENERGY_MODE": "[sp|opt]"},
    {"SELECTION_ENERGY": "b3lyp"}])
def test_unset_or_unknown_keys_mean_off(config):
    settings = sel.selection_settings(config)
    assert (settings.energy_method, settings.energy_mode, settings.energy_k,
            settings.energy_tie_kcal) == ("none", "sp", 10, 0.0)


def test_the_keys_are_read_case_insensitively():
    settings = sel.selection_settings({"SELECTION_ENERGY": "GFN2", "SELECTION_ENERGY_MODE": "OPT",
                                       "SELECTION_ENERGY_K": "4", "SELECTION_ENERGY_TIE": "0.5"})
    assert (settings.energy_method, settings.energy_mode, settings.energy_k,
            settings.energy_tie_kcal) == ("gfn2", "opt", 4, 0.5)


# --------------------------------------------------------------------------
# On: the order
# --------------------------------------------------------------------------

def test_gfn2_puts_the_clean_frames_in_energy_order(tmp_path, monkeypatch):
    order, report = _report_order(_run_energy_case(
        tmp_path, monkeypatch, context=_energy_ctx_for_test(1), energy_method="gfn2"))
    assert order == case.ENERGY_ORDER_M1
    record = report["selection_energy"]
    assert record["method"] == "gfn2" and record["ranked_by"] == {"1": "gfn2"}
    assert [row["index"] for row in record["frames"]] == [0, 1, 5, 2]
    assert record["frames"][2]["energy_kcal"] == {"1": case.ENERGY_M1[5]}


def test_a_hard_or_unjudged_frame_with_the_lowest_energy_stays_behind(tmp_path, monkeypatch):
    calls = []
    order, _ = _report_order(_run_energy_case(
        tmp_path, monkeypatch, context=_energy_ctx_for_test(1), calls=calls,
        energy_method="gfn2", keep_hard=True))
    assert order[-2:] == [3, 4]
    assert {c["index"] for c in calls} == {0, 1, 2, 5}, "only clean frames get an energy"


def test_only_the_first_k_clean_frames_move(tmp_path, monkeypatch):
    order, _ = _report_order(_run_energy_case(
        tmp_path, monkeypatch, context=_energy_ctx_for_test(1), energy_method="gfn2",
        energy_k=2))
    assert order == [1, 0, 5, 2, 3, 4]


def test_inside_the_tie_window_weddells_order_decides(tmp_path, monkeypatch):
    order, report = _report_order(_run_energy_case(
        tmp_path, monkeypatch, context=_energy_ctx_for_test(1), energy_method="gfn2",
        energy_tie_kcal=5.0))
    assert order == case.WEDDELL_ORDER
    assert report["selection_energy"]["tie_kcal"] == 5.0


# --------------------------------------------------------------------------
# Multiplicity: the funnel's, never chosen, never compared across
# --------------------------------------------------------------------------

@pytest.mark.parametrize("mult", [1, 3])
def test_the_funnels_multiplicity_reaches_the_backend(tmp_path, monkeypatch, mult):
    calls = []
    _run_energy_case(tmp_path, monkeypatch, context=_energy_ctx_for_test(mult), calls=calls,
                     energy_method="gfn2")
    assert calls and {c["multiplicity"] for c in calls} == {mult}
    assert {c["charge"] for c in calls} == {0}


def test_energies_of_two_multiplicities_are_never_compared(tmp_path, monkeypatch):
    """M=3 energies are all lower than M=1 ones; an order across them would put
    the M=3 favourite first and then only M=3 frames.  The screen's rounds give
    the best of M=1, the best of M=3, the second of M=1, ..."""
    calls = []
    order, report = _report_order(_run_energy_case(
        tmp_path, monkeypatch, context=_energy_ctx_for_test(1, 3, first=1), calls=calls,
        energy_method="gfn2"))
    assert order[:4] == [5, 0, 2, 1]
    assert all(c["spin_key"] for c in calls), "several spins: spin is part of the cache key"
    assert report["selection_energy"]["multiplicities"] == [1, 3]


def test_an_assumed_multiplicity_is_marked(tmp_path, monkeypatch):
    """No context (no CONTROL multiplicity, no list): the parity rule, marked."""
    calls = []
    _order, report = _report_order(_run_energy_case(tmp_path, monkeypatch, calls=calls,
                                                    energy_method="gfn2"))
    record = report["selection_energy"]
    assert record["multiplicity_assumed"] is True and record["multiplicity_source"] == "parity rule"
    assert all(row["multiplicity_assumed"] for row in record["frames"])
    assert any("assumption" in n for n in record["notes"])
    assert {c["multiplicity"] for c in calls} == {1}     # FeN4Cl2: 88 electrons


def test_the_parity_rule_gives_a_doublet_for_an_odd_electron_count():
    coords = ["Co 0 0 0"] + case.energy_case_coords(0)[1:]       # 89 electrons
    ctx = se.funnel_energy_context("Cl[Co]Cl", coords, multiplicities=(), override=None,
                                   rank_multiplicity=None)
    assert (ctx.multiplicities, ctx.first, ctx.assumed) == ((2,), 2, True)


def test_the_funnels_list_and_override_are_used_not_an_assumption():
    coords = case.energy_case_coords(0)
    listed = se.funnel_energy_context(case.SMILES, coords, multiplicities=[5, 1, 3],
                                      override=None, rank_multiplicity=None)
    assert listed.multiplicities == (1, 3, 5) and not listed.assumed
    assert listed.first == 1                       # the state the job continues at
    told = se.funnel_energy_context(case.SMILES, coords, multiplicities=[1, 3],
                                    override=5, rank_multiplicity=None)
    assert (told.multiplicities, told.source, told.assumed) == ((5,), "CONTROL multiplicity", False)


# --------------------------------------------------------------------------
# g-xTB: per-frame fallback to GFN2, never two methods in one order
# --------------------------------------------------------------------------

def test_a_gxtb_failure_falls_back_to_gfn2_for_that_multiplicity(tmp_path, monkeypatch):
    calls = []
    plain = case.energy_case_stub(calls)

    def _gxtb_fails_on_frame_2(coords, **kw):
        if kw["method"] == "gxtb" and case.energy_case_index(coords) == 2:
            raise RuntimeError("g-xTB failed on frame.xyz: SCF not converged")
        value = plain(coords, **kw)
        return value + (1000.0 if kw["method"] == "gxtb" else 0.0)

    monkeypatch.setattr(se, "selection_frame_energy", _gxtb_fails_on_frame_2)
    result = sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                               settings=case.energy_case_settings(energy_method="gxtb"),
                               workdir=tmp_path / "SELECT", judge=case.energy_case_judge,
                               energy_context=_energy_ctx_for_test(1))
    order, report = _report_order(result)
    record = report["selection_energy"]
    assert record["ranked_by"] == {"1": "gfn2"}
    assert [f["index"] for f in record["fallbacks"]] == [2]
    assert "SCF not converged" in record["fallbacks"][0]["notes"][0]
    assert all(row["method"] == {"1": "gfn2"} for row in record["frames"])
    assert order == case.ENERGY_ORDER_M1                     # ordered by GFN2 throughout
    assert {c["index"] for c in calls if c["method"] == "gfn2"} == {0, 1, 2, 5}


def test_no_gxtb_build_falls_back_to_gfn2_through_the_real_path(tmp_path, monkeypatch):
    from delfin import gxtb, guppy_sampling
    from delfin.manta import _gfnff_rank as ranking

    def _gxtb_absent_here():
        raise gxtb.GxtbNotFoundError("no g-xTB build")
    monkeypatch.setattr(guppy_sampling, "gxtb_screen_energy_binary", _gxtb_absent_here)
    monkeypatch.setattr(ranking, "available", lambda method=None: True)
    monkeypatch.setattr(ranking, "gfnff_energy",
                        lambda block, **kw: case.ENERGY_M1[case.energy_case_index(
                            block.split("\n"))])
    result = sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                               settings=case.energy_case_settings(energy_method="gxtb"),
                               workdir=tmp_path / "SELECT", judge=case.energy_case_judge,
                               energy_context=_energy_ctx_for_test(1))
    order, report = _report_order(result)
    assert order == case.ENERGY_ORDER_M1
    assert len(report["selection_energy"]["fallbacks"]) == 4
    assert "GxtbNotFoundError" in report["selection_energy"]["fallbacks"][0]["notes"][0]


# --------------------------------------------------------------------------
# The screen reuses the selection's single points
# --------------------------------------------------------------------------

class _CountedRun:
    def __init__(self, stdout):
        self.calls, self.stdout = [], stdout

    def __call__(self, cmd, **kw):
        self.calls.append(list(cmd))
        return type("Done", (), {"stdout": self.stdout, "stderr": "", "returncode": 0})()


def _shifted_case_frame(shift):
    return [row.replace("0.000000 0.000000 0.000000", f"{shift:.6f} 0.000000 0.000000")
            for row in case.energy_case_coords(0)]


@pytest.mark.parametrize("mults", [[1], [1, 3]])
def test_the_screen_and_the_head_share_gfn2_single_points_keyed_by_spin(monkeypatch, mults):
    """The head keys every single point by uhf.  With several multiplicities the
    screen does too and finds the head's energies; with one, the screen keys
    without uhf and computes its own (the price of never mixing spins)."""
    from delfin import guppy_sampling
    from delfin.manta import _gfnff_rank as ranking
    run = _CountedRun("          | TOTAL ENERGY             -12.5 Eh   |\n")
    monkeypatch.setattr(ranking, "available", lambda method=None: True)
    monkeypatch.setattr(ranking, "binary_for", lambda method=None: "/fake/xtb")
    monkeypatch.setattr(ranking.subprocess, "run", run)
    coords = _shifted_case_frame(0.123 + 0.01 * len(mults))
    request = se.EnergyRequest(method="gfn2", context=_energy_ctx_for_test(*mults))
    energies, *_rest = se.compute_selection_energies({0: coords}, request)
    assert len(run.calls) == len(mults)
    assert all(energies[(0, m)] is not None for m in mults)
    scored = guppy_sampling._screen_start_geometries(
        [(1, coords, "frame", "case")], method="gfn2", keep=None, charge=0,
        multiplicities=mults, first_multiplicity=1)
    shared = len(mults) > 1
    assert len(run.calls) == (len(mults) if shared else 2 * len(mults))
    assert all(e is not None for _g, _m, e in scored)


def test_an_energy_at_one_multiplicity_is_never_returned_for_another(monkeypatch):
    """SORT FRAMES at M=1, then at M=3 on the same frames: the second run asks
    xtb again (uhf 2) and gets the M=3 energies: the cache key holds uhf even
    with a single multiplicity."""
    from delfin.dashboard import weddell_check as wc
    from delfin.manta import _gfnff_rank as ranking
    calls = []

    def _spin_run(cmd, **_kw):
        uhf = int(cmd[cmd.index("--uhf") + 1])
        calls.append(uhf)
        return type("Done", (), {"stdout": f"          | TOTAL ENERGY  {-10.0 - uhf} Eh   |\n",
                                 "stderr": "", "returncode": 0})()
    monkeypatch.setattr(ranking, "available", lambda method=None: True)
    monkeypatch.setattr(ranking, "binary_for", lambda method=None: "/fake/xtb")
    monkeypatch.setattr(ranking.subprocess, "run", _spin_run)
    frames = [{"index": i, "label": f"frame {i}", **dict(case.JUDGE[i])} for i in sorted(case.FRAMES)]
    rows = [_shifted_case_frame(0.777 + 0.001 * i) for i in sorted(case.FRAMES)]
    seen = {}
    for mult in (1, 3):
        before = len(calls)
        record = wc.sort_energies(frames, rows, {"method": "gfn2", "mode": "sp", "charge": 0,
                                                 "multiplicity": mult, "workers": 1})
        assert len(calls) > before and set(calls[before:]) == {mult - 1}
        seen[mult] = record["frames"][0]["energy_kcal"][str(mult)]
    from delfin.common.units import HARTREE_TO_KCAL_MOL
    assert seen[1] == pytest.approx(-10.0 * HARTREE_TO_KCAL_MOL)
    assert seen[3] == pytest.approx(-12.0 * HARTREE_TO_KCAL_MOL)


def test_the_screen_finds_the_selections_gxtb_single_point(monkeypatch, tmp_path):
    from delfin import gxtb, guppy_sampling
    calls = []
    stub = str(tmp_path / "xtb-gxtb")
    monkeypatch.setattr(guppy_sampling, "gxtb_screen_energy_binary", lambda: stub)
    monkeypatch.setattr(gxtb, "run", lambda binary, path, **kw: calls.append(kw) or (-3.0, None))
    coords = _shifted_case_frame(0.456)
    first = se.selection_frame_energy(coords, method="gxtb", mode="sp", charge=0,
                                      multiplicity=1)
    guppy_sampling._screen_start_geometries(
        [(1, coords, "frame", "case")], method="gxtb", keep=None, charge=0,
        multiplicities=[1], first_multiplicity=1)
    assert len(calls) == 1 and first < 0


# --------------------------------------------------------------------------
# opt: the MANTA_OPT held-shell runner, and the frame handed on is the built one
# --------------------------------------------------------------------------

@pytest.mark.parametrize("method, flags", [("gfn2", ["--gfn", "2"]), ("gxtb", None)])
def test_opt_mode_runs_the_held_shell_optimisation(tmp_path, monkeypatch, method, flags):
    from delfin import gxtb_optimise
    from delfin.guppy_sampling import held_shell_atoms
    from delfin.manta import _gfnff_rank as ranking
    seen = []

    def _fake_held_shell_optimise(path, **kw):
        seen.append(kw)
        index = case.energy_case_index(Path(path).read_text(encoding="utf-8").split("\n")[2:-1])
        return {"ok": True, "energy": case.ENERGY_M1[index] / 627.5}
    monkeypatch.setattr(gxtb_optimise, "optimise", _fake_held_shell_optimise)
    monkeypatch.setattr(ranking, "binary_for", lambda m=None: "/fake/xtb")
    se._OPT_CACHE.clear()
    built = {c.index: list(c.coords) for c in case.energy_case_candidates()}
    result = sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                               settings=case.energy_case_settings(energy_method=method,
                                                                  energy_mode="opt",
                                                                  energy_timeout_s=120.0),
                               workdir=tmp_path / "SELECT", judge=case.energy_case_judge,
                               energy_context=_energy_ctx_for_test(3))
    order, report = _report_order(result)
    assert order == case.ENERGY_ORDER_M1
    assert len(seen) == 4 and {kw["uhf"] for kw in seen} == {2}
    assert seen[0]["held_atoms"] == held_shell_atoms(case.energy_case_coords(0))
    assert seen[0]["method_flags"] == flags
    assert all(list(c.coords) == built[c.index] for c in result.selected), \
        "opt orders by the relaxed energy but hands on the built frame"
    assert report["selection_energy"]["mode"] == "opt"
    assert {kw["timeout"] for kw in seen} == {120.0}, "SELECTION_ENERGY_TIMEOUT bounds each optimisation"
    assert report["selection_energy"]["timeout_s"] == 120.0
    assert report["selection_energy"]["solvent"] == {"3": "gas phase"}


# --------------------------------------------------------------------------
# The funnel reads the keys (run_constructor_funnel -> run_selection -> rank_candidates)
# --------------------------------------------------------------------------

def _run_energy_funnel(tmp_path, monkeypatch, extra):
    from delfin.workflows import constructor_funnel as cf
    monkeypatch.setattr(cf, "build_pool", lambda *a, **k: (case.energy_case_candidates(),
                                                           ["case: 6 frame(s)"]))
    monkeypatch.setattr(sel, "judge_candidates",
                        lambda cands, smiles, **k: case.energy_case_judge(cands, smiles) or [])
    monkeypatch.setattr("delfin.common.best_version.resolved_versions", lambda smiles: {})
    calls = []
    monkeypatch.setattr(se, "selection_frame_energy", case.energy_case_stub(calls))
    job = tmp_path / (extra.get("SELECTION_ENERGY") or "unset")
    job.mkdir()
    config = {"SELECTION": "WEDDELL", "SELECTION_RANKING": "CLEAN", "MANTA_SCREEN": "none",
              "MANTA_OPT": "none", "SELECTION_CONFORMERS_PER_ISOMER": "2", **extra}
    cf.run_constructor_funnel(case.SMILES, job / "start.txt", config, "MANTA")
    start = (job / "start.txt").read_text(encoding="utf-8").splitlines()
    report = json.loads((job / "SELECT" / "selection_report.json").read_text(encoding="utf-8"))
    guppy = json.loads((job / "guppy_settings.json").read_text(encoding="utf-8"))
    return case.energy_case_index(start), report, guppy, calls, job


def test_the_funnel_reads_selection_energy(tmp_path, monkeypatch):
    first_off, report_off, guppy_off, calls_off, _ = _run_energy_funnel(tmp_path, monkeypatch, {})
    first_on, report_on, guppy_on, calls_on, job = _run_energy_funnel(
        tmp_path, monkeypatch, {"SELECTION_ENERGY": "gfn2"})
    assert (first_off, first_on) == (case.WEDDELL_ORDER[0], case.ENERGY_ORDER_M1[0])
    assert calls_off == [] and calls_on
    assert "selection_energy" not in report_off and "selection_energy" not in guppy_off
    assert report_on["selection_energy"]["multiplicity_source"] == "parity rule"
    assert guppy_on["selection_energy"]["method"] == "gfn2"
    assert guppy_on["selection_energy"]["first_multiplicity"] == 1
    info = json.loads((job / "start_info.json").read_text(encoding="utf-8"))
    assert info["methods"]["selection_energy"]["mode"] == "sp"


# --------------------------------------------------------------------------
# CONTROL: declared in the validator and the template
# --------------------------------------------------------------------------

def test_the_keys_are_declared_and_validated():
    from delfin.common.control_validator import CONTROL_FIELD_SPECS
    specs = {spec.name: spec for spec in CONTROL_FIELD_SPECS}
    assert specs["SELECTION_ENERGY"].coerce("gxtb") == "GXTB"
    assert specs["SELECTION_ENERGY"].coerce("[none|gfnff|gfn2|gxtb]") == ""
    assert specs["SELECTION_ENERGY_MODE"].coerce("opt") == "OPT"
    assert specs["SELECTION_ENERGY_K"].coerce("") == ""
    assert specs["SELECTION_ENERGY_TIE"].coerce("0.5") == 0.5
    for key, bad in (("SELECTION_ENERGY", "b3lyp"), ("SELECTION_ENERGY_MODE", "md"),
                     ("SELECTION_ENERGY_K", "0"), ("SELECTION_ENERGY_TIE", "-1")):
        with pytest.raises(ValueError):
            specs[key].coerce(bad)


def test_the_gxtb_single_point_gets_an_xyz_file_the_build_can_read(monkeypatch, tmp_path):
    """The screen holds bare ``Sym x y z`` rows; the g-xTB build stops on a
    frame.xyz without its atom-count line ("abnormal termination", measured on
    ZnCl2), so every MANTA_SCREEN=gxtb and SELECTION_ENERGY=gxtb single point
    failed.  The file written for the build starts with the count now."""
    from delfin import gxtb, guppy_sampling
    seen = []
    monkeypatch.setattr(guppy_sampling, "gxtb_screen_energy_binary",
                        lambda: str(tmp_path / "xtb-gxtb"))
    monkeypatch.setattr(gxtb, "run", lambda binary, path, **kw: seen.append(
        Path(path).read_text(encoding="utf-8")) or (-1.0, None))
    rows = _shifted_case_frame(0.789)
    guppy_sampling.gxtb_screen_energy("\n".join(rows), charge=0, uhf=0)
    assert seen == [f"{len(rows)}\n\n" + "\n".join(rows) + "\n"]


@pytest.mark.parametrize("template_name", ["OLD_TEMPLATE", "NEW_TEMPLATE"])
def test_a_control_file_reads_the_keys_and_the_template_stays_as_approved(template_name, tmp_path):
    """The CONTROL templates are not changed (the new head is user-approved):
    a CONTROL from them has no SELECTION_ENERGY and reads as off; a CONTROL
    that adds the keys loads, validates and reads them; a bracket list
    written by hand means not set."""
    import delfin.define as define
    from delfin import config

    text = getattr(define, template_name)
    assert "SELECTION_ENERGY" not in text
    filled = (text.replace("charge=[CHARGE]", "charge=0").replace("solvent=[SOLVENT]", "solvent=DMF")
              .replace("method=[classic|manually|OCCUPIER]", "method=classic"))
    cases = (("", ("none", "sp")),
             ("SELECTION_ENERGY=gfn2\nSELECTION_ENERGY_MODE=opt\n", ("gfn2", "opt")),
             ("SELECTION_ENERGY=[none|gfnff|gfn2|gxtb]\nSELECTION_ENERGY_MODE=[sp|opt]\n", ("none", "sp")))
    for extra, expected in cases:
        control = filled + "\n" + extra
        errors = config.validate_control_text(control)
        assert not [e for e in errors if "SELECTION_ENERGY" in e], errors
        path = tmp_path / "CONTROL.txt"
        path.write_text(control, encoding="utf-8")
        settings = sel.selection_settings(config.read_control_file(str(path)))
        assert (settings.energy_method, settings.energy_mode) == expected


# --------------------------------------------------------------------------
# Edge cases: non-finite energies, a frame without an energy, no energy at
# all, the solvent each method really ran in, the caches under many threads (smoke)
# --------------------------------------------------------------------------

def _run_with_table(tmp_path, monkeypatch, table, tie, tag, solvent=""):
    def _table_energy(coords, *, method, mode, charge, multiplicity, solvent="", spin_key=False):
        value = table[case.energy_case_index(coords)]
        if isinstance(value, Exception):
            raise value
        return value
    monkeypatch.setattr(se, "selection_frame_energy", _table_energy)
    ctx = se.EnergyContext(charge=0, multiplicities=(1,), first=1, source="test",
                           assumed=False, solvent=solvent)
    result = sel.run_selection(case.energy_case_candidates(), smiles=case.SMILES,
                               settings=case.energy_case_settings(energy_method="gfn2",
                                                                  energy_tie_kcal=tie),
                               workdir=tmp_path / tag / "SELECT", judge=case.energy_case_judge,
                               energy_context=ctx)
    return _report_order(result)


@pytest.mark.parametrize("frame, bad, tie, expected", [
    (1, float("nan"), 0.0, [5, 1, 2, 0, 3, 4]),
    (0, float("nan"), 0.0, [0, 5, 2, 1, 3, 4]),
    (1, float("nan"), 0.5, [5, 1, 2, 0, 3, 4]),
    (1, float("nan"), 5.0, [0, 1, 5, 2, 3, 4]),
    (0, float("-inf"), 0.0, [0, 5, 2, 1, 3, 4]),
    (0, float("-inf"), 0.5, [0, 5, 2, 1, 3, 4]),
    (0, float("inf"), 0.5, [0, 5, 2, 1, 3, 4]),
])
def test_a_non_finite_energy_is_no_energy_and_keeps_weddells_place(
        tmp_path, monkeypatch, frame, bad, tie, expected):
    order, report = _run_with_table(tmp_path, monkeypatch, {**case.ENERGY_M1, frame: bad},
                                    tie, "nonfinite")
    assert order == expected
    row = next(r for r in report["selection_energy"]["frames"] if r["index"] == frame)
    assert row["energy_kcal"] == {"1": None}
    assert "no finite energy" in row["notes"][0] and "keeps WEDDELL's place" in row["notes"][0]
    json.dumps(report, allow_nan=False)                 # the report holds no NaN / inf


def test_a_frame_whose_energy_fails_keeps_weddells_place(tmp_path, monkeypatch):
    """WEDDELL's favourite times out: it stays first, the others fill the
    remaining places in energy order."""
    order, report = _run_with_table(
        tmp_path, monkeypatch, {**case.ENERGY_M1, 0: RuntimeError("xtb timed out")}, 0.0, "fail0")
    assert case.WEDDELL_ORDER[0] == 0
    assert order == [0, 5, 2, 1, 3, 4]
    assert report["selected"][0] == 0
    notes = report["selection_energy"]["fallbacks"][0]["notes"]
    assert "xtb timed out" in notes[0] and "keeps WEDDELL's place" in notes[0]


def test_without_any_energy_the_head_does_nothing(tmp_path, monkeypatch):
    off = case.energy_case_run_off(tmp_path / "off")
    order, report = _run_with_table(
        tmp_path, monkeypatch, {i: RuntimeError("no xtb") for i in case.FRAMES}, 0.0, "none")
    assert order == [row["index"] for row in json.loads(
        off.report_path.read_text(encoding="utf-8"))["frames"]]
    record = report["selection_energy"]
    assert record["applied"] is False and record["n_frames_with_energy"] == 0
    assert any("head did nothing" in note for note in record["notes"])


def test_without_any_energy_an_unjudged_frame_ahead_of_clean_ones_keeps_its_place():
    """WEDDELL may rank a frame it could not judge above clean ones (a higher
    crystal frequency outranks cleanliness).  When every energy fails, that
    order stands as it is: the head does not even regroup clean before unjudged."""
    cands = {c.index: c for c in case.energy_case_candidates()}
    case.energy_case_judge(list(cands.values()), case.SMILES)
    weddell = [4, 0, 1, 5, 2, 3]                    # 4 unjudged, 3 hard
    assert cands[4].cleanliness() == 1 and cands[0].cleanliness() == 0

    def _fails(*_a, **_k):
        raise RuntimeError("no xtb")
    request = se.EnergyRequest(method="gfn2", context=_energy_ctx_for_test(1))
    out = se.reorder_by_energy([cands[i] for i in weddell], request, _fails)
    assert [c.index for c in out] == weddell
    assert request.record["applied"] is False


def test_the_record_names_the_solvent_each_method_ran_in(tmp_path, monkeypatch):
    _order, report = _run_with_table(tmp_path, monkeypatch, dict(case.ENERGY_M1), 0.0, "solv",
                                     solvent="Acetonitrile")
    record = report["selection_energy"]
    assert record["solvent"] == {"1": "Acetonitrile (ALPB)"}
    assert record["screen_solvent"] == "Acetonitrile"
    assert se._solvent_of("gxtb", "sp", "Acetonitrile") == "gas phase"
    assert se._solvent_of("gfn2", "opt", "Acetonitrile") == "gas phase"
    calls = []
    plain = case.energy_case_stub(calls)

    def _gxtb_fails(coords, **kw):
        if kw["method"] == "gxtb" and case.energy_case_index(coords) == 2:
            raise RuntimeError("SCF not converged")
        return plain(coords, **kw)
    monkeypatch.setattr(se, "selection_frame_energy", _gxtb_fails)
    request = se.EnergyRequest(method="gxtb", context=se.EnergyContext(
        charge=0, multiplicities=(1,), first=1, source="test", assumed=False,
        solvent="Acetonitrile"))
    _e, _p, ranked_by, notes = se.compute_selection_energies(
        {i: case.energy_case_coords(i) for i in (0, 1, 2, 5)}, request)
    assert ranked_by == {1: "gfn2"}
    assert "gfn2 in Acetonitrile (ALPB), g-xTB in the gas phase" in notes[0]


def test_smoke_the_energy_caches_under_many_threads(monkeypatch):
    """A smoke test: 16 threads fill and evict both bounded caches without an
    exception and the caches stay bounded.  It forces no interleaving, so it
    does not prove the locks are needed (the code without them may pass too)."""
    import threading
    from delfin import gxtb, gxtb_optimise, guppy_sampling
    from delfin.manta import _gfnff_rank as ranking
    monkeypatch.setattr(gxtb, "run", lambda binary, path, **kw: (-1.0, None))
    monkeypatch.setattr(guppy_sampling, "gxtb_screen_energy_binary", lambda: "/fake/xtb-gxtb")
    monkeypatch.setattr(guppy_sampling, "GXTB_SCREEN_CACHE_MAX", 4)
    monkeypatch.setattr(gxtb_optimise, "optimise", lambda path, **kw: {"ok": True, "energy": -1.0})
    monkeypatch.setattr(ranking, "binary_for", lambda m=None: "/fake/xtb")
    monkeypatch.setattr(se, "OPT_CACHE_MAX", 4)
    errors = []

    def _hammer(worker):
        for i in range(300):
            try:
                guppy_sampling.gxtb_screen_energy(f"H 0 0 {worker}.{i}\nH 0 0 0.74", charge=0, uhf=0)
                se._held_shell_energy_kcal([f"H 0 0 {i % 7}.0", "H 0 0 0.74"], "gfn2", 0, 1)
            except Exception as exc:  # noqa: BLE001 - counted
                errors.append(f"{type(exc).__name__}: {exc}")
    threads = [threading.Thread(target=_hammer, args=(w,)) for w in range(16)]
    for th in threads:
        th.start()
    for th in threads:
        th.join()
    assert errors == []
    assert len(guppy_sampling._GXTB_SCREEN_CACHE) <= 4 and len(se._OPT_CACHE) <= 4


def test_the_timeout_key_is_read_and_validated():
    from delfin.common.control_validator import CONTROL_FIELD_SPECS
    specs = {spec.name: spec for spec in CONTROL_FIELD_SPECS}
    assert specs["SELECTION_ENERGY_TIMEOUT"].coerce("120") == 120
    with pytest.raises(ValueError):
        specs["SELECTION_ENERGY_TIMEOUT"].coerce("1")
    assert sel.selection_settings({}).energy_timeout_s == 600.0
    assert sel.selection_settings({"SELECTION_ENERGY_TIMEOUT": "120"}).energy_timeout_s == 120.0
    assert sel.selection_settings({"SELECTION_ENERGY_TIE": "nan"}).energy_tie_kcal == 0.0
    assert sel.selection_settings({"SELECTION_ENERGY_TIE": "inf"}).energy_tie_kcal == 0.0
