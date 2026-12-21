"""Both routes write start_info.json beside start.txt.

Each route is tested at its own write seam with stubbed binaries -- no
real quantum chemistry in CI.  The funnel route's writer is called
exactly as ``run_constructor_funnel`` calls it after writing start.txt;
the MANTA route's writer is called exactly as ``_run_guppy_for_smiles``
calls it.  Both tests pin the invariant that start.txt keeps the
coordinates the route wrote: byte-identical, coordinates only.

Review rework: every field must record what actually ran.  The MANTA
route tests use ``_manta_run_settings`` shapes (settings produced with a
real CONTROL-derived config), not hand-made stubs, and a stubbed
``guppy_goat_summary.json`` in the production shape -- ``winner`` nested
with ``label``, ``energy_eh`` and ``multiplicity`` (guppy_sampling.py
writes ``winner`` at :2318-2329; no writer emits a top-level
``winner_label``).
"""
import json

from delfin.workflows import constructor_funnel as cf
from delfin.workflows import pipeline


def _read(path):
    return path.read_text(encoding="utf-8")


def _production_settings(**overrides):
    """A settings dict in the shape ``_manta_run_settings`` returns.

    Built through ``_manta_run_settings`` itself (the real shape, not a
    hand-made stub): the review's finding 1 was that a stub shape hid the
    multiplicity defect.
    """
    config = {"GUPPY_RUNS": "1", "GUPPY_SEED": "1",
              "xTB_method": "XTB2", "PAL": "4", "maxcore": "4000"}
    settings = pipeline._manta_run_settings(config)
    settings.update(overrides)
    return settings


def _write_summary(tmp_path, winner):
    """Write guppy_goat_summary.json in the production nested shape."""
    summary_dir = tmp_path / "GUPPY"
    summary_dir.mkdir(exist_ok=True)
    summary = {"winner": winner,
               "winner_source": "goat"}
    (summary_dir / "guppy_goat_summary.json").write_text(
        json.dumps(summary), encoding="utf-8")


def test_funnel_route_writes_start_info(tmp_path):
    from delfin.workflows.selection import Candidate

    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    winner = Candidate(index=0,
                       coords=["O 0.0 0.0 0.0", "H 0.9 0.0 0.0",
                               "H -0.45 0.78 0.0"],
                       label="MANTA2 frame_1", tool="manta2",
                       tool_rank=0, emitted=0)
    winner.isomer_key = "cis"
    winner.isomer_rank = 3
    winner.judge = {"n_hard": 0, "n_findings": 2}
    survivors = [(winner, [-12.3, None, ["O 0.0 0.0 0.0"], None, "frame_1"],
                  2)]  # winner came from run 2, not run 1
    settings = {
        "method": "XTB2",
        "selection": {"screen": "none", "optimise": "xtb", "refine": None},
    }
    cf._write_funnel_start_info(
        "CCO", start,
        survivors=survivors, isomer_rank={2: 3},
        settings=settings,
        versions={"manta": {"construction": "champion",
                             "manta2_rebuild": True},
                  "weddell_config": "best"},
    )

    data = json.loads(_read(tmp_path / "start_info.json"))
    assert data["weddell_verdict"] == {"hard": 0, "soft": 2}
    assert data["weddell_config"] == "best"
    assert data["energy"] == {"value": -12.3, "method": "XTB2"}
    assert data["multiplicity"]["note"] == "geometry-only; OCCUPIER decides the spin"
    assert data["smiles"] == "CCO"
    # finding 5: the winner's own rank (run 2 -> rank 3), never run 1's
    assert data["isomer_rank"] == 3
    # finding 4: constructor_version is JSON-native (a dict), not a
    # str()-ed settings dict -- the equality check below pins the shape.
    assert isinstance(data["constructor_version"], dict)
    assert data["constructor_version"] == {"construction": "champion",
                                           "manta2_rebuild": True}
    assert _read(start) == coordinates  # byte-identical


def test_manta_route_reads_nested_winner(tmp_path):
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    # Production shape: winner nested, guppy_sampling writes it at
    # guppy_sampling.py:2318-2329 with label, energy_eh and multiplicity.
    _write_summary(tmp_path, {
        "run_idx": 3,
        "energy_eh": -12.7,
        "label": "MANTA2 frame_3",
        "source": "goat",
        "multiplicity": 2,
    })

    settings = _production_settings(
        selection={"screen": "none", "optimise_method": None,
                   "refine_topk": 0, "parallel_jobs": 1,
                   "multiplicities": [2]},
    )
    pipeline._write_manta_start_info("CCO", start, settings=settings)

    data = json.loads(_read(tmp_path / "start_info.json"))
    assert data["constructor"] == "MANTA"
    # finding 2: the real winner label, not the constant fallback
    assert data["frame_label"] == "MANTA2 frame_3"
    # finding 3: the screen method that actually ran (CONTROL said none)
    assert data["methods"]["screen"] == "none"
    # finding 1: multiplicity comes from the summary's winner record,
    # the spin the geometry was actually made at
    assert data["multiplicity"]["value"] == 2
    # the task asks for the energy of the written frame and its method
    assert data["energy"]["value"] == -12.7
    assert data["energy"]["method"] == settings["method"]
    assert data["weddell_verdict"] is None  # honest null: this route judges nothing
    # minor 2: no judging on this route, so the config is an honest null
    # too -- a resolved-but-unused config beside a null verdict would say
    # "judged with it".
    assert data["weddell_config"] is None
    # minor 3: the energy is the summary's own energy_eh -- Hartree by
    # construction (guppy_sampling.py's own records call it energy_eh).
    assert data["energy"]["value"] == -12.7
    # finding 4 (MANTA side): no str()-ed settings dict
    assert not isinstance(data["constructor_version"], str)
    assert data["smiles"] == "CCO"
    assert _read(start) == coordinates  # byte-identical


def test_manta_route_nulls_when_summary_missing(tmp_path):
    """No summary file: honest nulls, never a fabricated label or screen."""
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    settings = _production_settings(
        selection={"screen": "none", "optimise_method": None,
                   "refine_topk": 0, "parallel_jobs": 1,
                   "multiplicities": [1]},
    )
    pipeline._write_manta_start_info("CCO", start, settings=settings)

    data = json.loads(_read(tmp_path / "start_info.json"))
    assert data["frame_label"] is None
    assert data["methods"]["screen"] == "none"
    assert data["energy"] is None
    assert data["weddell_verdict"] is None
    # R2: the requested multiplicity list lives under selection -- the
    # fallback answers from there, never a fabricated value.
    assert data["multiplicity"]["value"] == 1
    assert data["smiles"] == "CCO"
    assert _read(start) == coordinates  # byte-identical


def test_funnel_ranks_nothing_path_writes_isomer_rank(tmp_path):
    """R1 regression: on the ranks_nothing path survivors carry None, and
    the isomer_rank lookup must not crash -- the writer is best-effort, so
    a TypeError here silently skips start_info.json entirely.

    Reaches the exact CONTROL combo the review names: WEDDELL order keeps
    isomer_rank non-None while the survivors tuple's run record is None
    (constructor_funnel.py:493,537) -- the shape that crashed before the
    guard.
    """
    from delfin.workflows.selection import Candidate

    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    winner = Candidate(index=0,
                       coords=["O 0.0 0.0 0.0", "H 0.9 0.0 0.0",
                              "H -0.45 0.78 0.0"],
                       label="MANTA2 frame_1", tool="manta2",
                       tool_rank=0, emitted=0)
    winner.isomer_rank = 1  # the Candidate's own rank: the honest fallback
    winner.judge = {"n_hard": 0, "n_findings": 2}
    # ranks_nothing shape, constructor_funnel.py:537: (cand, None, None)
    survivors = [(winner, None, None)]
    settings = {
        "method": "XTB2",
        "selection": {"screen": "none", "optimise": "none", "refine": None},
    }

    cf._write_funnel_start_info("CCO", start, survivors=survivors,
                                isomer_rank={0: 1}, settings=settings,
                                versions=None)

    data = json.loads(_read(tmp_path / "start_info.json"))
    # the honest fallback: the Candidate's own rank, not a crash, not
    # run 1's rank
    assert data["isomer_rank"] == 1
    assert data["smiles"] == "CCO"
    assert _read(start) == coordinates  # byte-identical


def test_writer_leaves_coordinates_byte_identical(tmp_path):
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    pipeline.write_start_info_json(
        start,
        {"constructor": "MANTA", "constructor_version": "1", "frame_label": "f",
         "isomer_key": None, "isomer_rank": None, "weddell_verdict": None,
         "weddell_config": "best", "methods": {}, "energy": None,
         "multiplicity": {"value": 1, "note": "geometry-only"},
         "point_group": None, "smiles": "CCO"},
    )

    assert _read(start) == coordinates  # byte-identical, not rewritten

def test_refine_topk_zero_records_none(tmp_path):
    """Coordinator F2, case 1: refine_topk 0 means GOAT did not run, so
    provenance says \"none\" -- never a method the run did not do."""
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    settings = _production_settings(
        selection={"screen": "none", "optimise_method": None,
                   "refine_topk": 0, "parallel_jobs": 1,
                   "multiplicities": [1]},
    )
    pipeline._write_manta_start_info("CCO", start, settings=settings)

    data = json.loads(_read(tmp_path / "start_info.json"))
    assert data["methods"]["refine"] == "none"
    assert _read(start) == coordinates  # byte-identical


def test_refine_ran_records_goat_with_count(tmp_path):
    """Coordinator F2, case 2: when refinement ran, the provenance names
    the method and carries the number of frames it refined."""
    start = tmp_path / "start.txt"
    coordinates = "O 0.0 0.0 0.0\nH 0.9 0.0 0.0\nH -0.45 0.78 0.0\n"
    start.write_text(coordinates, encoding="utf-8")

    _write_summary(tmp_path, {
        "run_idx": 1,
        "energy_eh": -12.7,
        "label": "MANTA2 frame_1",
        "source": "goat",
        "multiplicity": 1,
    })
    settings = _production_settings(
        selection={"screen": "none", "optimise_method": None,
                   "refine_topk": 8, "parallel_jobs": 1,
                   "multiplicities": [1]},
    )
    pipeline._write_manta_start_info("CCO", start, settings=settings)

    data = json.loads(_read(tmp_path / "start_info.json"))
    assert data["methods"]["refine"] == {"method": "goat", "refined": 8}
    assert _read(start) == coordinates  # byte-identical
