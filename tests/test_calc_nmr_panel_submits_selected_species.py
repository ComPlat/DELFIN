"""Calc NMR must submit the species that was selected.

Two defects in the Calc NMR panel (Calculations browser, ``_calc_on_nmr_submit``):

* the panel had no Charge / Mult widgets and ``build_calc_nmr_input`` wrote
  ``* xyz 0 1`` for every structure, so an ion or radical selected in the
  browser was computed as the neutral closed-shell molecule and its shifts
  reported for the wrong species;
* the submit path accepted any .xyz without the single-structure check its
  neighbours enforce, so a multi-frame trajectory was pasted whole into the
  coordinate block and a doomed job was submitted.

Both are driven through the product path: ``create_tab`` -> select the .xyz
-> pick "Calc NMR" in the options dropdown -> fill the panel -> click Submit.
The backend is a stand-in that records the call and returns a job id.
"""

from __future__ import annotations

import pytest

from delfin.dashboard import tab_calculations_browser as browser
from delfin.dashboard.context import DashboardContext


class _Backend:
    def __init__(self):
        self.submitted = []

    def submit_orca(self, **kwargs):
        self.submitted.append(kwargs)
        return browser.__dict__.get("_SubmitResultStub") or type(
            "R", (), {"returncode": 0, "stdout": "12345", "stderr": ""})()


@pytest.fixture
def tab(tmp_path):
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    calc = tmp_path / "calc"
    (calc / "radical.xyz").write_text(
        "4\nradical cation\nC 0.0 0.0 0.0\nH 0.0 0.0 1.1\n"
        "H 0.0 1.1 0.0\nH 1.1 0.0 0.0\n", encoding="utf-8")
    (calc / "trajectory.xyz").write_text(
        "3\nframe 1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        "3\nframe 2\nC 0.0 0.0 0.0\nH 0.0 0.0 1.1\nH 0.0 1.1 0.0\n",
        encoding="utf-8")
    ctx = DashboardContext(calc_dir=calc, archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    ctx.backend = _Backend()
    _tab, refs = browser.create_tab(ctx)
    refs["calc_list_directory"]()
    return refs, ctx, calc


def _label_for(refs, name):
    for option in refs["calc_file_list"].options:
        text = option[1] if isinstance(option, tuple) else option
        if name in str(text):
            return text
    raise AssertionError(f"{name} is not listed: {refs['calc_file_list'].options}")


def _select_file(refs, name):
    label = _label_for(refs, name)
    refs["calc_file_list"].value = (label,)
    refs["calc_on_selection_change"]({"new": (label,)})
    refs["calc_options_dropdown"].value = "Calc NMR"


def _submit(refs):
    refs["calc_nmr_submit_btn"].click()


def test_nmr_input_carries_the_selected_charge_and_multiplicity():
    inp = browser.build_calc_nmr_input(
        ["C 0.0 0.0 0.0", "H 0.0 0.0 1.0"],
        pal=8, maxcore=2500, solvent="chloroform",
        charge=1, multiplicity=2)
    assert "* xyz 1 2" in inp
    assert "* xyz 0 1" not in inp


def test_the_panel_offers_charge_and_multiplicity_widgets(tab):
    refs, _ctx, _calc = tab
    _select_file(refs, "radical.xyz")
    assert refs["calc_nmr_charge"].value == 0
    assert refs["calc_nmr_multiplicity"].value == 1
    assert refs["calc_nmr_charge"].description == "Charge"
    assert refs["calc_nmr_multiplicity"].description == "Mult"


def test_submit_writes_the_widgets_charge_and_multiplicity_into_the_input(tab):
    refs, ctx, calc = tab
    _select_file(refs, "radical.xyz")
    refs["calc_nmr_charge"].value = 1
    refs["calc_nmr_multiplicity"].value = 2
    _submit(refs)
    assert ctx.backend.submitted, "the job was not submitted"
    inp = next(calc.rglob("*.inp"))
    assert "* xyz 1 2" in inp.read_text(encoding="utf-8")


def test_a_multi_frame_trajectory_is_refused_before_submission(tab):
    refs, ctx, calc = tab
    _select_file(refs, "trajectory.xyz")
    _submit(refs)
    assert not ctx.backend.submitted, "a trajectory was sbatch-submitted"
    status = refs["calc_nmr_status"].value
    assert "single-structure" in status
    assert not list(calc.rglob("*.inp")), "an .inp was written for a trajectory"
