"""Three defects in the calculation index and its search.

* A DELFIN_Data.json whose metadata carries ``"solvent": null`` (what
  ``parse_initial_inp`` writes when it cannot read the CPCM keyword) blocked
  CONTROL.txt and the .inp header from supplying the solvent: the key is
  always written, and its presence alone counted as a stated solvent. A
  CPCM(DMF) run was then labelled gas phase.
* The scan entered every calculation folder, so a run with an ``ESD/``
  folder of .inp files was indexed twice, once as a calculation named ESD.
* A structured filter raised AttributeError on a record whose field is
  None (a JSON null), so one such record broke every ``search_calcs`` call
  with that filter.
"""
from __future__ import annotations

import json

from delfin.doc_server.calc_indexer import build_calc_index, method_parts_of_folder
from delfin.doc_server.calc_search import CalcSearchEngine


def test_a_null_solvent_in_the_data_file_does_not_hide_the_control_solvent(tmp_path):
    d = tmp_path / "run"
    d.mkdir()
    (d / "DELFIN_Data.json").write_text(json.dumps({"metadata": {
        "functional": "PBE0", "basis_set": "def2-SVP", "solvent": None,
        "implicit_solvation": "CPCM", "dispersion_correction": "D4"}}))
    (d / "CONTROL.txt").write_text("solvent = DMF\nimplicit_solvation_model = CPCM\n")
    (d / "initial.inp").write_text("! PBE0 def2-SVP D4 RIJCOSX CPCM(DMF)\n")
    assert method_parts_of_folder(d)["solvent"] == "DMF"


def test_a_stated_gas_phase_in_the_data_file_still_wins(tmp_path):
    d = tmp_path / "run"
    d.mkdir()
    (d / "DELFIN_Data.json").write_text(json.dumps({"metadata": {
        "functional": "PBE0", "basis_set": "def2-SVP", "solvent": "none"}}))
    (d / "CONTROL.txt").write_text("solvent = DMF\n")
    assert method_parts_of_folder(d)["solvent"] is None


def test_a_calculation_with_an_esd_folder_is_one_record(tmp_path):
    calc = tmp_path / "calc"
    run = calc / "Emitter_run"
    (run / "ESD").mkdir(parents=True)
    (run / "CONTROL.txt").write_text("functional = PBE0\nsolvent = DMF\n")
    for state in ("S0", "S1", "T1"):
        (run / "ESD" / f"{state}.inp").write_text("! PBE0 def2-SVP\n")
    idx = build_calc_index(calc_dir=calc, quiet=True)
    assert [r["rel_path"] for r in idx["records"]] == ["Emitter_run"]
    assert idx["provenance"]["truncated"] == []


def test_a_grouping_folder_is_still_entered(tmp_path):
    calc = tmp_path / "calc"
    run = calc / "group" / "run_a"
    run.mkdir(parents=True)
    (run / "CONTROL.txt").write_text("functional = PBE0\n")
    idx = build_calc_index(calc_dir=calc, quiet=True)
    assert [r["rel_path"] for r in idx["records"]] == ["group/run_a"]


def test_a_null_field_does_not_break_a_structured_search():
    eng = CalcSearchEngine({"records": [
        {"calc_id": "a", "functional": None, "basis_set": None, "solvent": None},
        {"calc_id": "b", "functional": "PBE0", "basis_set": "def2-SVP",
         "solvent": "DMF"},
    ]})
    for kw in ({"functional": "PBE0"}, {"basis_set": "SVP"}, {"solvent": "dmf"}):
        assert [r["calc_id"] for r in eng.search(**kw)["results"]] == ["b"], kw
