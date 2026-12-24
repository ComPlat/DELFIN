"""The "Show stages" selector offers what the scanned runs actually hold.

The selector used to be built from the fixed STAGE_CHOICES tuple, so a run
that holds ox_step_2 / red_step_2 had no way to select exactly what it had,
and a run without ox_step_3 was still offered that stage -- a selection of
something the export cannot carry. After a scan, the options are what
``stage_ids_for_runs`` reports over the discovered runs (S0 shown under the
selector's own label "initial"), a selection that survives the rescan is
kept, and a scan that discovers nothing leaves the current options alone.

Every test here is red on the base for its own named reason: either
``ResultsOverviewPanel`` never refreshes ``_stage_select.options`` from the
run (the base has no ``_refresh_stage_options``, so any options assertion
shows the static tuple), or ``smiles_from_coordinate_block`` does not exist
there at all.

Input: runs built by the anonymised stand-in fixture (the same .inp/.xyz
pair the geometry tests use); no cluster, no personal path. The scan thread
started by the panel is joined before assertions (the same pattern the
other panel suites use), so nothing here races a daemon thread.
"""

from __future__ import annotations

import json
import os
import shutil
import sys

from delfin.analysis import results_overview as ro
from delfin.dashboard import tab_results_overview as tab

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fixtures",
                                "results_overview"))
import stand_in_run as fixture  # noqa: E402


class _Ctx:
    def __init__(self, root):
        self.calc_dir = str(root)
        self.archive_dir = os.path.join(str(root), "no_archive")


def _panel(tmp_path):
    """A panel whose startup scan has finished (no thread races below)."""
    panel = tab.ResultsOverviewPanel(_Ctx(tmp_path))
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    return panel


def _run(root, stages, name="run_a"):
    """A discovered calculation: DELFIN_Data.json + initial + *stages*."""
    calc = os.path.join(str(root), name)
    os.makedirs(calc, exist_ok=True)
    with open(os.path.join(calc, "DELFIN_Data.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"input": {"smiles": "O=C=O"}}, fh)
    with open(os.path.join(calc, "initial.xyz"), "w", encoding="utf-8") as fh:
        fh.write("1\nstart\nC 0.0 0.0 0.0\n")
    for i, stage in enumerate(stages):
        fixture.add_stage(calc, stage, charge=i, mult=1)
    return calc


def test_a_rescan_offers_exactly_the_stages_the_run_has(tmp_path):
    """The defect this pins: options must come from the run, not the tuple.

    The run holds ox_step_1 and red_step_2 only. The static tuple offered
    all six redox stages regardless, so red_step_2's absence of ox_step_2/
    ox_step_3 was invisible and the selection could name stages with no
    data behind them.
    """
    _run(tmp_path, ["ox_step_1", "red_step_2"])
    panel = _panel(tmp_path)
    assert tuple(panel._stage_select.options) == (
        "initial", "ox_step_1", "red_step_2"), (
        "the selector still offers the static STAGE_CHOICES tuple instead "
        "of what the scanned run holds")


def test_a_run_stage_outside_the_tuple_becomes_selectable(tmp_path,
                                                          monkeypatch):
    """A pack that grew a fourth step must be selectable after a rescan.

    REDOX_STAGES is the pipeline's stage list; if the pipeline adds a
    stage, the selector must follow it through discovery. The static
    options could not, which is the same defect as the test above with a
    longer run -- the guard is that the ORDERING places an unknown-stage
    past the known ones instead of dropping it.
    """
    calc = _run(tmp_path, ["ox_step_1", "red_step_1"])
    monkeypatch.setattr(ro, "REDOX_STAGES",
                        tuple(ro.REDOX_STAGES) + ("ox_step_4",))
    fixture.add_stage(calc, "ox_step_4", charge=3, mult=1)
    panel = _panel(tmp_path)          # startup scan ran with old REDOX_STAGES
    panel._on_rescan()                # this scan sees the extended list
    assert tuple(panel._stage_select.options) == (
        "initial", "ox_step_1", "red_step_1", "ox_step_4")


def test_a_selection_surviving_the_rescan_is_kept(tmp_path):
    """The refresh offers the discovered stages AND keeps a valid selection.

    Red on the base at the first assertion: a base rescan never refreshes
    the options, so they are still the static tuple (it keeps the value
    only because it never touches the selector at all). The second
    assertion is what the change must not break on top: a refresh that
    wipes what the author picked is as useless as a stale list.
    """
    _run(tmp_path, ["ox_step_1", "red_step_1", "red_step_2"])
    panel = _panel(tmp_path)
    assert tuple(panel._stage_select.options) == (
        "initial", "ox_step_1", "red_step_1", "red_step_2")
    panel._stage_select._trait_values["value"] = ("ox_step_1", "red_step_1")
    panel._on_rescan()
    assert tuple(panel._stage_select.value) == ("ox_step_1", "red_step_1")


def test_a_selection_the_rescan_invalidates_falls_back_to_all(tmp_path):
    """A selection naming a stage no scanned run has selects everything.

    Empty would also "select everything" downstream, but it leaves the
    author staring at an empty box; offering the found set keeps the box
    honest about what will be exported.
    """
    _run(tmp_path, ["red_step_2"])
    panel = _panel(tmp_path)
    # The panel default names ox_step_1, which this run does not have.
    panel._stage_select._trait_values["value"] = ("ox_step_1",)
    panel._on_rescan()
    assert tuple(panel._stage_select.value) == ("initial", "red_step_2")


def test_an_empty_scan_leaves_the_options_alone(tmp_path):
    """Discovery that found stages earlier must not lose an empty rescan.

    Red on the base at the first assertion: there a rescan never discovers
    anything, so the options after the first (populated) scan are still the
    static tuple. On the branch the runs are then removed and the empty
    scan must KEEP the previously discovered list: an empty scan that
    emptied the selector would leave the author with no stages to pick.
    """
    calc = _run(tmp_path, ["ox_step_2"])
    panel = _panel(tmp_path)
    assert tuple(panel._stage_select.options) == ("initial", "ox_step_2")
    shutil.rmtree(calc)
    panel._on_rescan()
    assert tuple(panel._stage_select.options) == ("initial", "ox_step_2")


def test_one_unreadable_run_does_not_empty_the_discovery(tmp_path,
                                                         monkeypatch):
    """One broken folder is skipped; the healthy run still fills the list.

    A bare DELFIN_Data.json folder without any geometry contributes
    nothing; without the skip-on-exception the first bad folder poisons
    every scan (or raises out of the thread).
    """
    bad = os.path.join(str(tmp_path), "broken_run")
    os.makedirs(bad, exist_ok=True)
    with open(os.path.join(bad, "DELFIN_Data.json"), "w",
              encoding="utf-8") as fh:
        fh.write("{}")
    _run(tmp_path, ["ox_step_2"])

    real = ro.state_geometries

    def flaky(path):
        if os.path.basename(str(path)) == "broken_run":
            raise OSError("simulated unreadable folder")
        return real(path)

    monkeypatch.setattr(ro, "state_geometries", flaky)
    panel = _panel(tmp_path)
    panel._on_rescan()
    assert tuple(panel._stage_select.options) == ("initial", "ox_step_2")


def test_the_discovery_orders_by_delfins_own_stage_order(tmp_path):
    """S0 first, then REDOX_STAGES order, whatever discovery found them in."""
    found = ro.stage_ids_for_runs([])
    assert found == []                      # nothing to order
    calc = _run(tmp_path, ["red_step_1", "ox_step_2", "ox_step_1"])
    assert ro.stage_ids_for_runs([calc]) == [
        "S0", "ox_step_1", "ox_step_2", "red_step_1"]


def test_a_stages_coordinate_text_reaches_the_export_as_smiles(tmp_path):
    """The geometry-text reader the exports call, pinned case by case.

    ``state_geometries`` hands out a stage's atoms as printed text, and
    both the XLSX/LaTeX stage columns (``tab._stage_smiles``) and the
    structure card rebuild the molecule from that text through
    ``smiles_from_coordinate_block``. Red on the base: the function is not
    in the base module at all (there it was a tab-private copy).
    Pinned per case: a clean block gives the canonical SMILES; a truncated
    atom line and a non-numeric coordinate are skipped, not fatal (the
    parse guards, whose failure modes differ); a block without any atom
    line gives None instead of feeding an empty molecule to RDKit; the
    stage's charge reaches the molecule as its net charge; and the product
    caller returns a non-empty SMILES for a fixture stage.
    """
    clean = "C 0.0 0.0 0.0\nO 1.16 0.0 0.0\nO -1.16 0.0 0.0\n"
    assert ro.smiles_from_coordinate_block(clean, 0) == "O=C=O"
    # truncated atom line (3 fields) and non-numeric coordinate: skipped.
    assert ro.smiles_from_coordinate_block(clean + "C 0.0 0.0\n", 0) == "O=C=O"
    assert ro.smiles_from_coordinate_block(clean + "C x 0.0 0.0\n", 0) == "O=C=O"
    # no parseable atom line at all: None, not an RDKit empty-molecule call.
    assert ro.smiles_from_coordinate_block("nonsense\n\n", 0) is None
    charged = ro.smiles_from_coordinate_block(clean, 1)
    from rdkit import Chem
    assert charged and Chem.GetFormalCharge(Chem.MolFromSmiles(charged)) == 1
    calc = _run(tmp_path, ["ox_step_2"])
    assert tab._stage_smiles(calc, "SMILES ox_step_2")


def test_the_column_discovery_and_the_selector_share_one_rule(tmp_path):
    """_redox_stage_columns and the selector answer from ONE discovery.

    The export columns are the selector's options minus S0 (which the
    export prints on its own); if the two ever disagree, an exported
    column exists that the selector cannot gate.
    """
    calc = _run(tmp_path, ["ox_step_1", "red_step_2"])
    panel = _panel(tmp_path)
    panel._on_rescan()
    columns = tab._redox_stage_columns([{"path": calc}])
    assert columns == ["SMILES " + s for s in panel._stage_select.options
                       if s != "initial"]


def test_two_runs_sharing_a_stage_offer_it_once(tmp_path):
    """A stage held by several runs is one option, not one per run.

    Both runs hold S0 and ox_step_1; only the second holds red_step_1.
    Without the discovery's dedupe the selector would list "initial" and
    "ox_step_1" twice, and the export would write each shared stage
    column twice.
    """
    first = _run(tmp_path, ["ox_step_1"], name="run_a")
    second = _run(tmp_path, ["ox_step_1", "red_step_1"], name="run_b")
    assert ro.stage_ids_for_runs([first, second]) == [
        "S0", "ox_step_1", "red_step_1"]
    panel = _panel(tmp_path)
    assert tuple(panel._stage_select.options) == (
        "initial", "ox_step_1", "red_step_1")
    assert tab._redox_stage_columns([{"path": first}, {"path": second}]) == [
        "SMILES ox_step_1", "SMILES red_step_1"]


def test_a_rescan_sees_a_stage_written_after_the_first_scan(tmp_path):
    """The per-run cache never hides a stage file that changed.

    The discovery remembers each run's stages while its geometry files
    keep their names, mtimes and sizes. A stage added after the first
    scan, and a stage whose geometry file was emptied, must both show on
    the next rescan.
    """
    calc = _run(tmp_path, ["ox_step_1"])
    assert ro.stage_ids_for_runs([calc]) == ["S0", "ox_step_1"]
    fixture.add_stage(calc, "red_step_1", charge=-1, mult=2)
    assert ro.stage_ids_for_runs([calc]) == ["S0", "ox_step_1", "red_step_1"]
    for suffix in (".xyz", ".inp"):
        with open(os.path.join(calc, "ox_step_1" + suffix), "w",
                  encoding="utf-8") as fh:
            fh.write("")
    assert ro.stage_ids_for_runs([calc]) == ["S0", "red_step_1"]
