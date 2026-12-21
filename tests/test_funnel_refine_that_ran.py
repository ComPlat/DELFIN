"""Coordinator round 2: the funnel writer records what actually ran.

Both writers must derive screen/opt/refine from what happened, through
ONE shared helper (``pipeline._refine_that_ran``).  The funnel is the
route AUTO jobs take, so ``methods.refine`` there must say "none" when
GOAT never ran and carry the method with the refined count when it did
-- never the configured default.
"""
import json

from delfin.workflows import constructor_funnel as cf
from delfin.workflows import pipeline


def _read(path):
    return path.read_text(encoding="utf-8")


def _funnel_settings(selection, goat_topk=0):
    """Settings in the shape ``run_constructor_funnel`` builds."""
    return {
        "selection": selection,
        "goat_topk": goat_topk,
        "pal": 4,
        "maxcore": 4000,
        "method": "XTB2",
        "runs": 1,
        "parallel_jobs": 1,
        "seed": 1,
        "manta_solvation": None,
    }


def _candidate():
    from delfin.workflows.selection import Candidate
    return Candidate(index=0, coords=["O 0.0 0.0 0.0", "H 0.9 0.0 0.0"],
                     label="MANTA2 frame_1", tool="manta2",
                     tool_rank=0, emitted=0)


def _write_summary(tmp_path, winner):
    """Write guppy_goat_summary.json in the production nested shape.

    ``winner_source`` sits at the top level -- that is the field
    ``_refine_that_ran`` reads; the winner record is nested beside it.
    """
    summary_dir = tmp_path / "GUPPY"
    summary_dir.mkdir(exist_ok=True)
    summary = {"winner_source": winner.get("source"),
               "winner": winner}
    (summary_dir / "guppy_goat_summary.json").write_text(
        json.dumps(summary), encoding="utf-8")


def test_funnel_refine_topk_zero_records_none(tmp_path):
    """refine_topk 0 means GOAT did not run: provenance says "none"."""
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    winner = _candidate()
    winner.isomer_key = "cis"
    winner.isomer_rank = 1
    winner.judge = {"n_hard": 0, "n_findings": 2}
    survivors = [(winner, None, None)]  # ranks_nothing shape

    selection = {"screen": "none", "optimise": "none",
                 "refine_topk": 0, "refine": None}
    settings = _funnel_settings(selection, goat_topk=0)

    cf._write_funnel_start_info("CCO", start, survivors=survivors,
                                isomer_rank={0: 1}, settings=settings,
                                versions=None)

    data = json.loads(_read(tmp_path / "start_info.json"))
    # The methods block says what ran: GOAT did not run here.
    assert data["methods"]["refine"] == "none"
    assert _read(start) == coordinates  # byte-identical


def test_funnel_goat_ran_records_method_and_count(tmp_path):
    """When GOAT refinement ran, provenance names it with the count."""
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    winner = _candidate()
    winner.isomer_key = "cis"
    winner.isomer_rank = 1
    winner.judge = {"n_hard": 0, "n_findings": 2}
    survivors = [(winner, None, None)]

    selection = {"screen": "ewaxed", "optimise": "xtb",
                 "refine_topk": 8, "refine": "goat"}
    settings = _funnel_settings(selection, goat_topk=8)

    # GOAT ran: the summary beside start.txt carries winner_source (the
    # field _refine_that_ran reads) plus the nested winner record.
    _write_summary(tmp_path, {"run_idx": 3, "energy_eh": -12.7,
                              "label": "MANTA2 frame_3", "source": "goat",
                              "multiplicity": 2, "winner_source": "goat"})

    cf._write_funnel_start_info("CCO", start, survivors=survivors,
                                isomer_rank={0: 1}, settings=settings,
                                versions={"manta": "2", "weddell_config": None})

    data = json.loads(_read(tmp_path / "start_info.json"))
    refine = data["methods"]["refine"]
    assert refine["method"] == "goat"
    assert refine["refined"] == 8
    assert _read(start) == coordinates  # byte-identical
