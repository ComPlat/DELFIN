"""Every XLSX value sits under its own header, whatever the image options.

Input: a calculation with an initial structure, three redox stages
(ox_step_2, red_step_1, red_step_2), one metric value and a relative RSS
scan image, exported to XLSX with every combination of the 2D / 3D image
options.

Output:
* the value of each metric is in the column whose header names it, and each
  stage SMILES is under its "SMILES <stage>" header -- with "Include 2D
  images" unticked the stage SMILES used to land under the E_ox header,
  because the header put them after the metrics and the rows before;
* the RSS scan image is anchored in the "RSS PNG" column (a miscounted
  first-metric column put it into a metric column);
* the stage selector offers every stage DELFIN writes, ox_step_1..3 and
  red_step_1..3, and the stage columns follow that order (ox_step_2 sorted
  behind red_step_1 when it was missing from the order list).
"""

from __future__ import annotations

import io
import itertools
import json
import os

import pytest

openpyxl = pytest.importorskip("openpyxl")

from delfin.analysis import results_overview as ro  # noqa: E402
from delfin.dashboard import tab_results_overview as tab  # noqa: E402

_ATOMS = ("C 0.0 0.0 0.0\nO 1.16 0.0 0.0\nO -1.16 0.0 0.0\n")
STAGES = ("red_step_2", "ox_step_2", "red_step_1")


def _png_bytes(width=40, height=20):
    from PIL import Image
    buf = io.BytesIO()
    Image.new("RGB", (width, height), (255, 255, 255)).save(buf, "PNG")
    return buf.getvalue()


def _calc(tmp_path):
    d = tmp_path / "calc_b"
    d.mkdir()
    (d / "initial.xyz").write_text("3\nCO2\n" + _ATOMS, encoding="utf-8")
    (d / "DELFIN_Data.json").write_text(json.dumps({
        "input": {"smiles": "O=C=O"},
        "metadata": {"charge": 0},
        "computed": {"redox_potentials": {"final": {"E_ox": 1.25}}},
    }), encoding="utf-8")
    # Neutral stages: this file measures the layout, and a neutral CO2 has
    # a SMILES at every stage, so an empty cell cannot pass for a match.
    for stage in STAGES:
        (d / f"{stage}.inp").write_text(
            f"! PBE\n* xyz 0 1\n{_ATOMS}*\n", encoding="utf-8")
    rss = d / ro.RSS_DIR
    rss.mkdir(parents=True)
    (rss / "scan_relative.png").write_bytes(_png_bytes())
    return str(d)


class _Ctx:
    def __init__(self, root):
        self.calc_dir = root
        self.archive_dir = os.path.join(root, "no_archive")


def _panel(tmp_path):
    calc = _calc(tmp_path)
    panel = tab.ResultsOverviewPanel(_Ctx(str(tmp_path)))
    panel._table = ro.build_table([calc], ["redox_E_ox"])
    panel._stage_select._trait_values["value"] = ()  # every stage
    return panel, calc


def _sheet(panel, with_2d, with_3d, with_o3d, monkeypatch):
    # The image columns exist whether or not a picture can be drawn; the
    # renderers are stubbed so the test measures the layout, not RDKit.
    monkeypatch.setattr(tab, "initial_xyz_png_bytes",
                        lambda *a, **k: _png_bytes())
    monkeypatch.setattr(tab, "optimized_3d_png_bytes",
                        lambda *a, **k: _png_bytes())
    monkeypatch.setattr(tab, "smiles_png_bytes", lambda *a, **k: _png_bytes())
    panel._show_2d._trait_values["value"] = with_2d
    panel._show_3d._trait_values["value"] = with_3d
    panel._show_3d_opt._trait_values["value"] = with_o3d
    wb = openpyxl.load_workbook(io.BytesIO(panel._table_bytes_xlsx()))
    return wb.active


@pytest.mark.parametrize("with_2d,with_3d,with_o3d",
                         list(itertools.product((False, True), repeat=3)))
def test_each_value_is_under_its_own_header(tmp_path, monkeypatch,
                                             with_2d, with_3d, with_o3d):
    panel, calc = _panel(tmp_path)
    ws = _sheet(panel, with_2d, with_3d, with_o3d, monkeypatch)
    header = [c.value for c in ws[1]]
    row = [c.value for c in ws[2]]

    e_ox = header.index(ro.METRICS[0]["label"])
    assert row[e_ox] == 1.25, (header, row)
    for stage in STAGES:
        col = header.index("SMILES " + stage)
        assert row[col] == tab._stage_smiles(calc, "SMILES " + stage), (
            stage, header, row)
        assert row[col], f"empty stage SMILES under {stage}"

    # The scan image sits in the RSS column (the last one), not in a
    # metric column.
    rss_col = len(header) - 1
    assert header[rss_col].startswith("RSS PNG"), header
    anchors = [img.anchor._from.col for img in ws._images]
    assert rss_col in anchors, (header, anchors)
    # And every picture sits in an image or RSS column, never on a value.
    picture_cols = {i for i, h in enumerate(header)
                    if h in ("SMILES 2D", "Structure 3D",
                             "3D view (optimized, viewer style)")}
    picture_cols.add(rss_col)
    assert set(anchors) <= picture_cols, (header, anchors)


def test_the_stage_columns_are_the_stages_the_selector_offers(tmp_path, monkeypatch):
    # The export columns and the "Show stages" selector must answer from
    # ONE discovery: a stage column the selector cannot gate, or a stage
    # offered with no column behind it, means the export lies about the
    # run. Red on the base: there the selector keeps its static tuple
    # while the columns already discover from the run, so the two disagree.
    panel, _calc = _panel(tmp_path)
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    assert tuple(panel._stage_select.options) == (
        "initial", "ox_step_2", "red_step_1", "red_step_2"), (
        "the selector does not offer what this run holds")
    ws = _sheet(panel, False, False, False, monkeypatch)
    header = [c.value for c in ws[1]]
    stage_cols = [h for h in header if str(h).startswith("SMILES ")]
    assert stage_cols == ["SMILES " + s
                          for s in panel._stage_select.options
                          if s != "initial"], (stage_cols, header)


def test_the_stage_columns_follow_delfins_stage_order(tmp_path):
    _panel_obj, calc = _panel(tmp_path)
    columns = tab._redox_stage_columns([{"path": calc}])
    assert columns == ["SMILES ox_step_2", "SMILES red_step_1",
                       "SMILES red_step_2"], columns
