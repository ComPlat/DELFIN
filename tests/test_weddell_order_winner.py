"""WEDDELL's isomer choice is not overruled by the GOAT/CREST energies.

Under ``screen_order='weddell'`` (``isomer_rank`` handed in) the refinement
only orders conformers inside one isomer: each refined frame keeps the rank
of the start frame it came from, and the winner is the best refined frame of
the top-ranked isomer at the continued multiplicity -- never a lower-ranked
isomer's refined frame that happens to lie lower under GOAT.

Two holes pinned here:

* a GOAT energy below every xTB energy must not move a lower-ranked isomer
  ahead (the refinement ranks frames, it does not rank isomers);
* when the top-ranked isomer has no refined frame at the continued
  multiplicity (its refinement failed, or it was not refined), the job
  continues with that isomer's best xTB-optimised frame, not a lower-ranked
  isomer's refined frame -- the same rule the ``refined_elsewhere`` case
  already applies to multiplicities.

All quantum chemistry is stubbed; nothing runs xTB, ORCA or GOAT.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pytest

import delfin.guppy_sampling as sampling


def _ni_o_frames(n, source="manta2"):
    return [(i, [f"Ni {i}.000000 0.000000 0.000000",
                "O 0.000000 0.000000 2.000000"],
             f"iso{i}", source) for i in range(1, n + 1)]


def _frame_of_rows(rows):
    return int(float(rows[0].split()[1]))


def _no_global_manager():
    raise RuntimeError("no global manager in this test")


def _answer_xtb_and_opt(monkeypatch, *, opt_eh):
    """The GFN2 screen answers 0.0 (it must not decide the isomer order);
    the xTB optimisation answers opt_eh(frame) -- synthetic, no real run."""
    def synthetic_screen(block, *, charge=0, uhf=0, method="gfn2", solvent="", **_kw):
        return 0.0

    def synthetic_xtb_opt(inp, out, working_dir=None, isolate=True, **_kw):
        text = Path(inp).read_text(encoding="utf-8")
        header, *body = text.split("*xyz", 1)[1].splitlines()
        rows = [r for r in body if r.strip() and r.strip() != "*"]
        work = Path(working_dir) if working_dir else Path(inp).parent
        xyz = f"{len(rows)}\nreplayed\n" + "\n".join(rows) + "\n"
        (work / "XTB.xyz").write_text(xyz, encoding="utf-8")
        energy = opt_eh(_frame_of_rows(rows))
        Path(out).write_text(f"FINAL SINGLE POINT ENERGY {energy:.12f}\n",
                             encoding="utf-8")
        return True

    import delfin.manta._gfnff_rank as ranking
    monkeypatch.setattr(ranking, "available", lambda *a, **k: True)
    monkeypatch.setattr(ranking, "gfnff_energy", synthetic_screen)
    monkeypatch.setattr(sampling, "run_orca", synthetic_xtb_opt)
    monkeypatch.setattr(sampling, "get_global_manager", _no_global_manager)


def _run_sampling(monkeypatch, tmp_path, starts, isomer_rank, goat_results_by_run, *,
                  goat_topk=2, refine="goat", screen_order="weddell", **kwargs):
    """run_sampling with the refinement stubbed: goat_results_by_run maps the
    candidate run_idx to a GOAT energy; a run missing from it failed."""
    workdir = tmp_path / "GUPPY"
    outcome = {}

    def fake_topk(*, ranked_results, **_kw):
        results = []
        for item in ranked_results:
            energy = goat_results_by_run.get(item[3])
            if energy is not None:
                results.append((energy, item[1], item[2], item[3],
                                item[4], f"goat:{item[3]:02d}"))
        failed = [f"{item[3]:02d}" for item in ranked_results
                  if item[3] not in goat_results_by_run]
        return results, failed

    monkeypatch.setattr(sampling, "_run_topk_refinement", fake_topk)
    ret = sampling.run_funnel(
        starts, smiles="", resolved_charge=0, mol_template=None,
        input_file=tmp_path / "guppy_input.txt", runs=1, pal=2, maxcore=500,
        parallel_jobs=1, method="XTB2", output_file=workdir / "GUPPY_try.xyz",
        workdir=workdir, seed=1, allow_partial=True, goat_topk=goat_topk,
        refine=refine, outcome=outcome, screen_order=screen_order,
        isomer_rank=isomer_rank if screen_order == "weddell" else None, **kwargs)
    assert ret == 0
    summary = json.loads((workdir / "guppy_run_summary.json").read_text(
        encoding="utf-8"))
    return workdir, summary, outcome


# --------------------------------------------------------------------------
# (d) isomer B lies lower under GOAT, but WEDDELL ranked A first
# --------------------------------------------------------------------------

def test_a_lower_goat_energy_never_moves_a_lower_isomer_ahead(monkeypatch, tmp_path, caplog):
    # Two isomers; WEDDELL ranked iso1 first.  GOAT hands iso2 the lowest
    # energy of the whole run -- it still does not win: the refinement ranks
    # conformers, WEDDELL ranks isomers.
    _answer_xtb_and_opt(monkeypatch, opt_eh=lambda f: -10.0 - f)
    starts = _ni_o_frames(2)
    workdir, summary, outcome = _run_sampling(
        monkeypatch, tmp_path, starts, {1: 1, 2: 2},
        {2: -100.0, 1: -5.0})   # GOAT: iso2 far below iso1
    caplog.set_level(logging.WARNING)
    assert summary["winner"]["run_idx"] == 1
    assert summary["winner_source"] == "goat"


# --------------------------------------------------------------------------
# (e) the top isomer's refinement fails: its xTB frame wins
# --------------------------------------------------------------------------

def test_a_failed_refinement_falls_back_to_the_top_isomers_xtb_frame(monkeypatch, tmp_path, caplog):
    # iso1 (WEDDELL's first) has no refined frame -- its refinement failed;
    # iso2 was refined and lies lower.  The job continues with iso1's best
    # xTB-optimised frame, not iso2's refined one.
    _answer_xtb_and_opt(monkeypatch, opt_eh=lambda f: -10.0 - f)
    starts = _ni_o_frames(2)
    workdir, summary, outcome = _run_sampling(
        monkeypatch, tmp_path, starts, {1: 1, 2: 2},
        {2: -100.0})            # only iso2 refined; iso1's refinement failed
    caplog.set_level(logging.WARNING)
    assert summary["winner"]["run_idx"] == 1
    assert summary["winner_source"] == "xtb"
    assert "refined no frame of the top-ranked isomer" in "\n".join(
        r.getMessage() for r in caplog.records)


# --------------------------------------------------------------------------
# (f) one isomer, several conformers: the lowest GOAT energy wins as before
# --------------------------------------------------------------------------

def test_one_isomer_still_takes_the_lowest_goat_energy(monkeypatch, tmp_path):
    # One isomer, three conformers (run_idx 1..3, all isomer rank 1): the
    # refinement is free to order them -- the lowest GOAT energy wins, exactly
    # as it did before the weddell order existed.  The xTB energies sit close
    # together so the energy window keeps all three candidates.
    _answer_xtb_and_opt(monkeypatch, opt_eh=lambda f: -10.0 - 0.001 * f)
    starts = _ni_o_frames(3)
    workdir, summary, _ = _run_sampling(
        monkeypatch, tmp_path, starts, {1: 1, 2: 1, 3: 1},
        {2: -50.0, 1: -20.0})   # GOAT ranks run 2 first, run 1 second
    assert summary["winner"]["run_idx"] == 2
    assert summary["winner_source"] == "goat"


# --------------------------------------------------------------------------
# F1 regression: energy order still assigns the refinement winner
# --------------------------------------------------------------------------

def test_energy_order_refinement_winner_is_assigned(monkeypatch, tmp_path, caplog):
    # screen_order='energy': the refinement is free to order everything, and
    # the winner is goat_results[0] -- the branch the weddell change accidentally
    # swallowed.  It must not fall into the "produced no successful candidates"
    # warning, and winner_source must name the refinement engine.
    _answer_xtb_and_opt(monkeypatch, opt_eh=lambda f: -10.0 - f)
    starts = _ni_o_frames(2)
    workdir, summary, outcome = _run_sampling(
        monkeypatch, tmp_path, starts, {1: 1, 2: 2},
        {1: -50.0, 2: -100.0},   # both refined; GOAT ranks run 2 first
        screen_order="energy")
    caplog.set_level(logging.WARNING)
    assert summary["winner"]["run_idx"] == 2
    assert summary["winner_source"] == "goat"
    assert "produced no successful candidates" not in "\n".join(
        r.getMessage() for r in caplog.records)


# --------------------------------------------------------------------------
# F2 regression: no refined frame for the top isomer at all -> the xTB frame,
# and the fallback must not raise
# --------------------------------------------------------------------------

def test_no_refined_frame_for_top_isomer_falls_back_without_raising(monkeypatch, tmp_path, caplog):
    # iso1 is WEDDELL's first and was not refined; iso2 was refined and lies
    # lower.  The fallback picks iso1's best xTB frame out of `results`; when
    # results holds no such frame it answers None instead of raising
    # StopIteration, and the unrefined winner stays in place.
    _answer_xtb_and_opt(monkeypatch, opt_eh=lambda f: -10.0 - f)
    starts = _ni_o_frames(2)
    workdir, summary, outcome = _run_sampling(
        monkeypatch, tmp_path, starts, {1: 1, 2: 2},
        {2: -100.0},             # only iso2 refined
        goat_topk=1, screen_order="weddell")
    caplog.set_level(logging.WARNING)
    assert summary["winner"]["run_idx"] == 1
    assert summary["winner_source"] == "xtb"
