"""The "Show stages" selector offers what the scanned runs actually hold.

The selector used to be built from the fixed STAGE_CHOICES tuple, so a run
that holds ox_step_2 / red_step_2 had no way to select exactly what it had,
and a run without ox_step_3 was still offered that stage -- a selection of
something the export cannot carry. After a scan, the options are what
``stage_ids_for_runs`` reports over the discovered runs (S0 shown under the
selector's own label "initial"), a selection that survives the rescan is
kept, and a scan that discovers nothing leaves the current options alone.

Red on the base for the named reason: there ``ResultsOverviewPanel`` has no
``_refresh_stage_options`` and ``_on_rescan`` never touches
``_stage_select.options`` -- the first test fails with the static tuple
still in place. The selection-kept and empty-scan cases are controls: they
assert behaviour the change must NOT break, and they pass on both trees.

Input: runs built by the anonymised stand-in fixture (the same .inp/.xyz
pair the geometry tests use); no cluster, no personal path. The scan thread
started by the panel is joined before assertions (the same pattern the
other panel suites use), so nothing here races a daemon thread.
"""

from __future__ import annotations

import json
import os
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


def _run(root, stages):
    """A discovered calculation: DELFIN_Data.json + initial + *stages*."""
    calc = os.path.join(str(root), "run_a")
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
    """Control: the user's still-valid selection must not be reset.

    Passes on the base (which never touches the selection) and must keep
    passing -- the refresh may not silently wipe what the author picked.
    """
    _run(tmp_path, ["ox_step_1", "red_step_1", "red_step_2"])
    panel = _panel(tmp_path)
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
    """Control: no runs found must not empty the selector.

    An empty options list would leave the user no stages at all -- worse
    than the fixed list -- so discovery that finds nothing keeps whatever
    was there. Passes on the base and after the change.
    """
    panel = _panel(tmp_path)          # empty root: the scan finds nothing
    before = tuple(panel._stage_select.options)
    panel._on_rescan()
    assert tuple(panel._stage_select.options) == before
    assert before == tab.STAGE_CHOICES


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
