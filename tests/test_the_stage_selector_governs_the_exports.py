"""The "Show stages" selector governs which stages the exports carry.

One SelectMultiple (initial | ox_step_1 | red_step_1 | red_step_2 |
red_step_3) steers the CSV, the XLSX and the LaTeX details page alike,
so a published figure set can drop stages the author does not want to
show without editing each format separately.  Empty selection means
every stage.

The fixtures below are plain folders: an ``initial.xyz``, one ORCA input
per redox stage as DELFIN writes them, and a hand-built table record.
No calculation, no cluster, no RDKit is needed -- the selector only
decides which stages are visited.
"""

import os

import pytest

from delfin.dashboard import tab_results_overview as tab


# -- fixtures ----------------------------------------------------------


_XYZ_TEMPLATE = (
    "synthetic\n"
    "coordinates for the export test\n"
    "  C          -2.66827022440559      1.69002926635602     -1.17004255876475\n"
    "  C          -3.37611908691300      0.97466100609123     -0.21237588018632\n"
    "  O          -2.73957956118558      3.32058593993381     -2.79431778482129\n"
)

_INP_TEMPLATE = (
    "! wB97X def2-SVP D4 RIJCOSX def2/J CPCM(dmf) OPT FREQ\n"
    "%maxcore 6000\n"
    "* xyz {charge} {mult}\n"
    "  C          -2.66827022440559      1.69002926635602     -1.17004255876475\n"
    "  C          -3.37611908691300      0.97466100609123     -0.21237588018632\n"
    "  O          -2.73957956118558      3.32058593993381     -2.79431778482129\n"
    "*\n"
)


def _make_calc(root, stages, name="synthetic_calc"):
    """A calc folder holding initial.xyz plus one .inp per stage name."""
    calc = os.path.join(str(root), name)
    os.makedirs(calc, exist_ok=True)
    with open(os.path.join(calc, "initial.xyz"), "w", encoding="utf-8") as fh:
        fh.write(_XYZ_TEMPLATE)
    for i, stage in enumerate(stages):
        with open(os.path.join(calc, stage + ".inp"), "w",
                  encoding="utf-8") as fh:
            fh.write(_INP_TEMPLATE.format(charge=i, mult=1))
    return calc


ALL_STAGES = ("ox_step_1", "red_step_1", "red_step_2", "red_step_3")


class _Ctx:
    """Just enough context: one root, no archive."""

    def __init__(self, calc_dir):
        self.calc_dir = calc_dir
        self.archive_dir = os.path.join(calc_dir, "no_archive")


def _panel(calc):
    """A panel with a hand-built table record for *calc*.

    ``_table`` is set directly: the selector's job is to filter the
    exports, not to collect data, and going through the widget pipeline
    would drag in metric extraction that is tested elsewhere.
    """
    panel = tab.ResultsOverviewPanel(_Ctx(os.path.dirname(calc)))
    panel._table = {
        "columns": [{"id": "redox_E_ox",
                     "label": "Oxidation potential E_ox (V vs E_ref)"}],
        "rows": [{"path": calc, "label": os.path.basename(calc),
                  "values": {"redox_E_ox": None}}],
    }
    return panel


def _set_stages(panel, stages):
    panel._stage_select._trait_values["value"] = tuple(stages)


# -- the selector itself -----------------------------------------------


def test_a_ticked_stage_is_wanted_and_an_unticked_one_is_not(tmp_path):
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ("initial", "red_step_1"))

    assert panel._stage_wanted("SMILES initial")
    assert panel._stage_wanted("SMILES red_step_1")
    assert not panel._stage_wanted("SMILES ox_step_1")
    assert not panel._stage_wanted("SMILES red_step_2")


def test_an_empty_selection_means_every_stage(tmp_path):
    """Empty is not "nothing": it is the documented "show everything"."""
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ())

    for stage in ALL_STAGES:
        assert panel._stage_wanted("SMILES " + stage)


def test_the_default_selection_drops_the_second_and_third_reduction(tmp_path):
    """The factory default is initial + ox_step_1 + red_step_1, not all."""
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))

    assert panel._stage_wanted("SMILES initial")
    assert panel._stage_wanted("SMILES ox_step_1")
    assert panel._stage_wanted("SMILES red_step_1")
    assert not panel._stage_wanted("SMILES red_step_2")
    assert not panel._stage_wanted("SMILES red_step_3")


# -- CSV ---------------------------------------------------------------


def _csv_header(panel):
    first = panel._table_bytes_csv().decode("utf-8-sig").splitlines()[0]
    return first.split(";")


def test_the_csv_carries_only_the_ticked_stage_columns(tmp_path):
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ("initial", "red_step_2"))
    header = _csv_header(panel)

    assert "SMILES red_step_2" in header
    for dropped in ("ox_step_1", "red_step_1", "red_step_3"):
        assert "SMILES " + dropped not in header


def test_an_empty_selection_gives_the_csv_every_stage_column(tmp_path):
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ())
    header = _csv_header(panel)

    assert [h for h in header if h.startswith("SMILES ")] == [
        "SMILES ox_step_1", "SMILES red_step_1",
        "SMILES red_step_2", "SMILES red_step_3"]


# -- LaTeX details page ------------------------------------------------


def _latex_details(panel):
    """LaTeX source with the details page switched on."""
    panel._show_details._trait_values["value"] = True
    return panel._latex_bytes().decode("utf-8")


def test_the_latex_details_page_shows_only_the_ticked_stages(tmp_path):
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ("red_step_1",))
    tex = _latex_details(panel)

    assert r"\textbf{State red\_step\_1:}" in tex
    assert r"\textbf{State ox\_step\_1:}" not in tex
    assert r"\textbf{State red\_step\_2:}" not in tex


def test_the_initial_coordinates_are_left_out_when_initial_is_unticked(tmp_path):
    """The selector covers initial.xyz too, not only the redox stages."""
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ("red_step_1",))
    tex = _latex_details(panel)

    assert r"\textbf{Initial coordinates (initial.xyz):}" not in tex


def test_ticking_initial_keeps_the_initial_coordinates(tmp_path):
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ("initial",))
    tex = _latex_details(panel)

    assert r"\textbf{Initial coordinates (initial.xyz):}" in tex
    # ... and, with only "initial" ticked, no stage block at all.
    assert r"\textbf{State " not in tex


def test_the_details_page_is_complete_with_an_empty_selection(tmp_path):
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, ())
    tex = _latex_details(panel)

    assert r"\textbf{Initial coordinates (initial.xyz):}" in tex
    for stage in ALL_STAGES:
        assert r"\textbf{State " + stage.replace("_", r"\_") in tex


@pytest.mark.parametrize("stages", [("initial",), ("red_step_2",), ()])
def test_a_selection_only_ever_narrows_the_export(tmp_path, stages):
    """Every ticked stage must be present -- the filter never over-drops."""
    panel = _panel(_make_calc(tmp_path, ALL_STAGES))
    _set_stages(panel, stages)
    tex = _latex_details(panel)

    for stage in stages:
        if stage == "initial":
            assert r"\textbf{Initial coordinates (initial.xyz):}" in tex
        else:
            assert r"\textbf{State " + stage.replace("_", r"\_") in tex
