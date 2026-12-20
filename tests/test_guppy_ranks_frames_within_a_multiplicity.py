"""GUPPY ranks frames within one multiplicity; it never lets GFN2 pick the spin.

With several MANTA_MULTIPLICITIES every frame is screened and optimised at
each of them.  Until 18.12.2026 the (frame, multiplicity) pairs were then put
in ONE energy order: the screen kept the lowest pairs across spin states, the
energy window dropped whole spin states, and the winner -- the geometry the
job continues with -- was the lowest pair, i.e. the spin state plain GFN2
likes best.  The OCCUPIER archive study (3,795 runs; 300 systems recomputed
with xTB) measured what that means: plain GFN2 puts a too-low multiplicity
first in 53 % of systems (76 % of 3d d4-d7) with a median spin-gap error of
34 kcal/mol.  So GFN2 orders frames only inside one spin state now:

* the screen, the energy window, the deduplication and the refinement top-k
  take the multiplicities in turns (best of each, then second best of each);
* the job continues with the best frame at the multiplicity it would have
  used without the list (parity, or MANTA_RANK_MULTIPLICITY), never with the
  multiplicity whose GFN2 energy happens to be lowest;
* the best frame of every multiplicity is written as
  best_coordniation_M<m>.xyz.

With one multiplicity nothing changes (scripts/funnel_identity proves the
bytes).  The real-world case is a recorded run of a 3d d6 and a 3d d7
complex (tests/fixtures/guppy_spin_ranking/, recorded by
scripts/funnel_identity/record_spin_ranking_fixture.py with the GFN2 screen
through xtb and the GFN2-xTB optimisations through ORCA).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

import delfin.guppy_sampling as sampling
import delfin.manta._gfnff_rank as ranking

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "guppy_spin_ranking"
KCAL = 1.0 / sampling._KCAL_PER_HARTREE


# --------------------------------------------------------------------------
# A synthetic complex: Ni + O, 36 electrons, so the parity state is M=1.
# --------------------------------------------------------------------------

def _ni_o_frames(n):
    return [(i, [f"Ni {i}.000000 0.000000 0.000000", "O 0.000000 0.000000 2.000000"],
             f"iso{i}", "isomer") for i in range(1, n + 1)]


def _frame_of_rows(rows):
    return int(float(rows[0].split()[1]))


def _no_global_manager():
    raise RuntimeError("no global manager in this test")


def _answer_xtb_and_orca(monkeypatch, *, screen_kcal, opt_eh):
    """screen_kcal(frame, mult) and opt_eh(frame, mult) answer for xtb and ORCA."""
    def synthetic_screen(block, *, charge=0, uhf=0, method="gfn2", solvent="", **_kw):
        return screen_kcal(_frame_of_rows(block.splitlines()), uhf + 1)

    def synthetic_xtb_opt(inp, out, working_dir=None, isolate=True, **_kw):
        text = Path(inp).read_text(encoding="utf-8")
        header, *body = text.split("*xyz", 1)[1].splitlines()
        mult = int(header.split()[1])
        rows = [r for r in body if r.strip() and r.strip() != "*"]
        work = Path(working_dir) if working_dir else Path(inp).parent
        (work / "XTB.xyz").write_text(f"{len(rows)}\nreplayed\n" + "\n".join(rows) + "\n",
                                      encoding="utf-8")
        energy = opt_eh(_frame_of_rows(rows), mult)
        Path(out).write_text(f"FINAL SINGLE POINT ENERGY {energy:.12f}\n", encoding="utf-8")
        return True

    monkeypatch.setattr(ranking, "available", lambda *a, **k: True)
    monkeypatch.setattr(ranking, "gfnff_energy", synthetic_screen)
    monkeypatch.setattr(sampling, "run_orca", synthetic_xtb_opt)
    monkeypatch.setattr(sampling, "get_global_manager", _no_global_manager)


def _run_the_funnel(tmp_path, starts, mults, charge=0, **kwargs):
    workdir = tmp_path / "GUPPY"
    outcome = {}
    ret = sampling.run_funnel(
        starts, smiles="", resolved_charge=charge, mol_template=None,
        input_file=tmp_path / "guppy_input.txt", runs=1, pal=2, maxcore=500,
        parallel_jobs=1, method="XTB2", output_file=workdir / "GUPPY_try.xyz",
        workdir=workdir, seed=1, allow_partial=True, multiplicities=mults,
        refine="none", outcome=outcome, **kwargs)
    assert ret == 0
    summary = json.loads((workdir / "guppy_run_summary.json").read_text(encoding="utf-8"))
    return workdir, summary, outcome


def _mult_in_label(label):
    return sampling.multiplicity_of_label(label, 0)


# --------------------------------------------------------------------------
# The screen
# --------------------------------------------------------------------------

def test_the_screen_keeps_the_best_frame_of_every_multiplicity(monkeypatch):
    # GFN2 puts every triplet 40 kcal/mol under every singlet.  Keeping the
    # lowest two pairs across spin states would keep two triplets and never
    # optimise a singlet; within each multiplicity the best of each survives.
    _answer_xtb_and_orca(monkeypatch,
                         screen_kcal=lambda f, m: 10.0 * f - (40.0 if m == 3 else 0.0),
                         opt_eh=lambda f, m: 0.0)
    kept = sampling._screen_start_geometries(
        _ni_o_frames(3), method="gfn2", keep=2, charge=0, multiplicities=[1, 3])
    assert [(entry[0], mult) for entry, mult, _ in kept] == [(1, 1), (1, 3)]


def test_the_screen_deals_the_multiplicities_out_in_rounds(monkeypatch):
    _answer_xtb_and_orca(monkeypatch,
                         screen_kcal=lambda f, m: -10.0 * f + (0.0 if m == 1 else -50.0 * m),
                         opt_eh=lambda f, m: 0.0)
    ordered = sampling._screen_start_geometries(
        _ni_o_frames(3), method="gfn2", keep=None, charge=0, multiplicities=[1, 3, 5],
        first_multiplicity=3)
    # Inside each multiplicity frame 3 < 2 < 1; M=3 leads every round.
    assert [(entry[0], mult) for entry, mult, _ in ordered] == [
        (3, 3), (3, 1), (3, 5), (2, 3), (2, 1), (2, 5), (1, 3), (1, 1), (1, 5)]


def test_one_multiplicity_is_the_plain_energy_order(monkeypatch):
    _answer_xtb_and_orca(monkeypatch, screen_kcal=lambda f, m: {1: 3.0, 2: 1.0, 3: 2.0}[f],
                         opt_eh=lambda f, m: 0.0)
    ordered = sampling._screen_start_geometries(
        _ni_o_frames(3), method="gfn2", keep=None, charge=0, multiplicities=[1])
    assert [entry[0] for entry, _, _ in ordered] == [2, 3, 1]


# --------------------------------------------------------------------------
# The funnel: which geometry the job continues with
# --------------------------------------------------------------------------

def _gfn2_prefers_the_triplet(monkeypatch):
    # After the optimisation every triplet lies 30 kcal/mol under every
    # singlet.  Among the singlets frame 2 is best, among the triplets frame 1.
    table = {(1, 1): 0.0, (2, 1): -2.0, (1, 3): -32.0, (2, 3): -31.0}
    _answer_xtb_and_orca(monkeypatch, screen_kcal=lambda f, m: table[(f, m)],
                         opt_eh=lambda f, m: -100.0 + table[(f, m)] * KCAL)


def test_the_job_continues_at_the_parity_multiplicity_not_the_lowest_gfn2_one(
        monkeypatch, tmp_path):
    _gfn2_prefers_the_triplet(monkeypatch)
    workdir, summary, _ = _run_the_funnel(tmp_path, _ni_o_frames(2), [1, 3])
    assert summary["winner"]["multiplicity"] == 1
    assert summary["winner"]["label"] == "iso2 M=1"
    assert summary["continues_at_multiplicity"] == 1
    first = (workdir / "best_coordniation.xyz").read_text().splitlines()
    assert "iso2 M=1" in first[1]


def test_the_best_frame_of_every_multiplicity_is_written(monkeypatch, tmp_path):
    _gfn2_prefers_the_triplet(monkeypatch)
    workdir, summary, _ = _run_the_funnel(tmp_path, _ni_o_frames(2), [1, 3])
    best = summary["best_by_multiplicity"]
    assert {m: v["label"] for m, v in best.items()} == {"1": "iso2 M=1", "3": "iso1 M=3"}
    assert "iso1 M=3" in (workdir / "best_coordniation_M3.xyz").read_text().splitlines()[1]
    assert "iso2 M=1" in (workdir / "best_coordniation_M1.xyz").read_text().splitlines()[1]


def test_the_energy_window_never_drops_a_spin_state(monkeypatch, tmp_path):
    # 30 kcal/mol between the spin states, a 25 kcal/mol window: across
    # multiplicities the singlets would all go; within each, none does.
    _gfn2_prefers_the_triplet(monkeypatch)
    _, _, outcome = _run_the_funnel(tmp_path, _ni_o_frames(2), [1, 3],
                                    energy_window_kcal=25.0)
    survivors = [item[4] for item in outcome["survivors"]]
    assert {_mult_in_label(label) for label in survivors} == {1, 3}
    assert survivors[0] == "iso2 M=1"


def test_an_explicit_rank_multiplicity_in_the_list_is_the_one_continued(monkeypatch, tmp_path):
    _gfn2_prefers_the_triplet(monkeypatch)
    _, summary, _ = _run_the_funnel(tmp_path, _ni_o_frames(2), [1, 3], rank_multiplicity=3)
    assert summary["winner"]["label"] == "iso1 M=3"


def test_one_multiplicity_still_takes_the_lowest_frame_and_writes_nothing_new(
        monkeypatch, tmp_path):
    _gfn2_prefers_the_triplet(monkeypatch)
    workdir, summary, _ = _run_the_funnel(tmp_path, _ni_o_frames(2), [3])
    assert summary["winner"]["label"] == "iso1 M=3"
    assert "continues_at_multiplicity" not in summary
    assert "best_by_multiplicity" not in summary
    assert not list(workdir.glob("best_coordniation_M*.xyz"))


def test_the_rounds_keep_the_order_inside_each_multiplicity():
    items = [("a", 3), ("b", 1), ("c", 3), ("d", 5), ("e", 1)]
    out = sampling._rounds_by_multiplicity(items, mult_of=lambda t: t[1], first=1)
    assert [t[0] for t in out] == ["b", "a", "d", "e", "c"]
    one = [("a", 1), ("b", 1)]
    assert sampling._rounds_by_multiplicity(one, mult_of=lambda t: t[1], first=3) == one


def test_the_continued_multiplicity_follows_parity_else_the_lowest_listed():
    ni_o = ["Ni 0 0 0", "O 0 0 2"]                    # 36 electrons
    assert sampling.continue_multiplicity([1, 3, 5], None, ni_o, 0) == 1
    assert sampling.continue_multiplicity([1, 3, 5], None, ni_o, 1) == 1   # odd: 2 not listed
    assert sampling.continue_multiplicity([2, 4], None, ni_o, 1) == 2
    assert sampling.continue_multiplicity([1, 3, 5], 5, ni_o, 0) == 5


# --------------------------------------------------------------------------
# The single-point cache knows the spin state when it is asked to
# --------------------------------------------------------------------------

class _FakeXtbSinglePoint:
    """xtb --sp answering -1.000 Eh plus 0.01 per unpaired electron."""

    calls = 0

    def __call__(self, cmd, **_kw):
        type(self).calls += 1
        uhf = int(cmd[cmd.index("--uhf") + 1])

        class _Done:
            stdout = f"          | TOTAL ENERGY {-1.0 + 0.01 * uhf:.6f} Eh   |\n"
            stderr = ""
            returncode = 0
        return _Done()


@pytest.fixture
def fake_xtb_sp(monkeypatch):
    monkeypatch.setattr(ranking, "_CACHE", {})
    monkeypatch.setattr(ranking, "binary_for", lambda *a, **k: "/nonexistent/xtb")
    monkeypatch.setattr(ranking.subprocess, "run", _FakeXtbSinglePoint())
    monkeypatch.setattr(ranking, "available", lambda *a, **k: True)
    _FakeXtbSinglePoint.calls = 0
    return _FakeXtbSinglePoint


def test_the_cache_answers_each_spin_state_with_its_own_energy(fake_xtb_sp):
    block = "Ni 0.0 0.0 0.0\nO 0.0 0.0 2.0"
    singlet = ranking.gfnff_energy(block, uhf=0, method="gfn2", spin_in_cache_key=True)
    triplet = ranking.gfnff_energy(block, uhf=2, method="gfn2", spin_in_cache_key=True)
    assert triplet - singlet == pytest.approx(0.02 * 627.509474, abs=1e-3)
    assert fake_xtb_sp.calls == 2


def test_the_builders_cache_key_is_unchanged(fake_xtb_sp):
    # The builder's callers do not pass the flag, and their results must not
    # move: without it the key is what it always was.
    block = "Ni 0.0 0.0 0.0\nO 0.0 0.0 2.0"
    first = ranking.gfnff_energy(block, uhf=0, method="gfn2")
    again = ranking.gfnff_energy(block, uhf=2, method="gfn2")
    assert again == first and fake_xtb_sp.calls == 1


def test_the_screen_scores_one_frame_at_each_spin_state_separately(fake_xtb_sp):
    scored = sampling._screen_start_geometries(
        _ni_o_frames(1), method="gfn2", keep=None, charge=0, multiplicities=[1, 3])
    energies = {mult: energy for _, mult, energy in scored}
    assert energies[3] - energies[1] == pytest.approx(0.02 * 627.509474, abs=1e-3)


# --------------------------------------------------------------------------
# The real case: a 3d d6 and a 3d d7 complex, recorded with xtb and ORCA
# --------------------------------------------------------------------------

def _recorded_case(name):
    return json.loads((FIXTURES / f"{name}.json").read_text(encoding="utf-8"))


def _replay_recorded_run(monkeypatch, record):
    screen = {(e["block_sha256"], e["uhf"]): e["kcal_mol"] for e in record["screen"]}
    opt = {(e["multiplicity"], tuple(e["start_rows"])): e for e in record["xtb_opt"]}

    def replay_screen(block, *, charge=0, uhf=0, method="gfn2", solvent="", **_kw):
        return screen[(hashlib.sha256(block.encode("utf-8")).hexdigest(), int(uhf))]

    def replay_xtb_opt(inp, out, working_dir=None, isolate=True, **_kw):
        text = Path(inp).read_text(encoding="utf-8")
        header, *body = text.split("*xyz", 1)[1].splitlines()
        rows = tuple(r for r in body if r.strip() and r.strip() != "*")
        entry = opt[(int(header.split()[1]), rows)]
        if not entry["ok"]:
            return False
        work = Path(working_dir) if working_dir else Path(inp).parent
        done = entry["optimised_rows"]
        (work / "XTB.xyz").write_text(f"{len(done)}\nrecorded\n" + "\n".join(done) + "\n",
                                      encoding="utf-8")
        Path(out).write_text(f"FINAL SINGLE POINT ENERGY {entry['energy_eh']:.12f}\n",
                             encoding="utf-8")
        return True

    monkeypatch.setattr(ranking, "available", lambda *a, **k: True)
    monkeypatch.setattr(ranking, "gfnff_energy", replay_screen)
    monkeypatch.setattr(sampling, "run_orca", replay_xtb_opt)
    monkeypatch.setattr(sampling, "get_global_manager", _no_global_manager)
    return [(f["run_idx"], f["coords"], f["label"], f["source"]) for f in record["frames"]]


def _best_within(record, mult):
    """The recorded optimisation that is lowest at *mult*: its energy."""
    done = [e for e in record["xtb_opt"] if e["ok"] and e["multiplicity"] == mult]
    return min(e["energy_eh"] for e in done)


@pytest.mark.parametrize("name, parity", [("fe2_d6_tetraammine_dichloro", 1),
                                           ("co2_d7_tetraammine_dichloro", 2)])
def test_a_real_d6_and_d7_complex_continue_at_parity_with_their_best_frame(
        monkeypatch, tmp_path, name, parity):
    record = _recorded_case(name)
    starts = _replay_recorded_run(monkeypatch, record)
    workdir, summary, _ = _run_the_funnel(tmp_path, starts, record["multiplicities"],
                                          charge=record["resolved_charge"])
    assert summary["continues_at_multiplicity"] == parity
    assert summary["winner"]["multiplicity"] == parity
    assert summary["winner"]["energy_eh"] == pytest.approx(_best_within(record, parity),
                                                           abs=1e-9)
    for mult in record["multiplicities"]:
        best = summary["best_by_multiplicity"][str(mult)]
        assert best["energy_eh"] == pytest.approx(_best_within(record, mult), abs=1e-9)
        assert (workdir / f"best_coordniation_M{mult}.xyz").exists()


@pytest.mark.parametrize("name", ["fe2_d6_tetraammine_dichloro", "co2_d7_tetraammine_dichloro"])
def test_a_real_screen_keep_optimises_every_spin_state(monkeypatch, tmp_path, name):
    # Keep as many pairs as there are multiplicities: one frame of each.
    record = _recorded_case(name)
    starts = _replay_recorded_run(monkeypatch, record)
    mults = record["multiplicities"]
    _, summary, _ = _run_the_funnel(tmp_path, starts, mults,
                                    charge=record["resolved_charge"],
                                    screen_method="gfn2", keep_frames=len(mults))
    assert sorted(_mult_in_label(r["label"]) for r in summary["ranking"]) == sorted(mults)
