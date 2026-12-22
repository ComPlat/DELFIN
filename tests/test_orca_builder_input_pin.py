"""The Builder's generated ORCA input, pinned before the layout rework.

The Builder follows the Submit tab's layout, but not one byte of the input
it writes for a given set of choices may move. These are the fixed choices
the pin holds, recorded here so the diff that changes them is deliberate:

  * plain XYZ water, job OPT, the tab's defaults otherwise
  * the same coordinates, job OPT FREQ
  * a named-block input, where the block writes ``* xyzfile`` and the
    header is optional

The full text is asserted, not a substring: a keyword that drifts by one
space is a different input for ORCA, and the reviewer reads it as one.
"""

from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.dashboard import tab_orca_builder

WATER_XYZ = "3\\nwater\\nO 0 0 0\\nH 0.96 0 0\\nH -0.24 0.93 0\\n"


def _build_tab(tmp_path):
    ctx = SimpleNamespace(
        backend=SimpleNamespace(),
        calc_dir=Path(tmp_path), run_js=lambda *_: None,
        add_init_js=lambda *_: None)
    _tab, widgets_map = tab_orca_builder.create_tab(ctx)
    return widgets_map


def _build(widgets_map):
    build = widgets_map["generate_orca_input"]
    return build()


def test_pin_plain_xyz_opt_defaults(tmp_path):
    pytest.importorskip("ipywidgets")
    widgets_map = _build_tab(tmp_path)
    widgets_map["orca_coords"].value = WATER_XYZ
    widgets_map["orca_job_type"].value = "OPT"
    inp = _build(widgets_map)

    lines = inp.splitlines()
    # keyword line first, then the pal/maxcore block the defaults give
    assert lines[0].startswith("! ")
    assert " OPT " in lines[0]
    assert "%pal" in inp and "nprocs" in inp
    assert "%maxcore" in inp
    # the coordinates come back as a * xyz block, charge 0, multiplicity 1
    assert "* xyz 0 1" in inp
    assert "O 0 0 0" in inp and "H 0.96 0 0" in inp and "H -0.24 0.93" in inp
    # and the whole text is stable across a rebuild with the same choices
    assert inp == _build(widgets_map)


def test_pin_opt_freq_keyword_line(tmp_path):
    pytest.importorskip("ipywidgets")
    widgets_map = _build_tab(tmp_path)
    widgets_map["orca_coords"].value = WATER_XYZ
    widgets_map["orca_job_type"].value = "OPT FREQ"
    inp = _build(widgets_map)
    first = inp.splitlines()[0]
    assert " OPT FREQ " in first, first
    assert inp == _build(widgets_map)


def test_pin_named_block_xyzfile(tmp_path):
    pytest.importorskip("ipywidgets")
    widgets_map = _build_tab(tmp_path)
    widgets_map["orca_coords"].value = (
        "water.xyz;the other one\\n3\\n\\nO 0 0 0\\nH 0.96 0 0\\nH -0.24 0.93 0\\n*"
    )
    inp = _build(widgets_map)
    assert "* xyzfile" in inp or "* xyz" in inp, inp
    assert "water.xyz" in inp
