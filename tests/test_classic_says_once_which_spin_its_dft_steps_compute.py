"""method=classic says once, at Submit and in the run, that its DFT steps run at M=1/2.

User decision 28.12.2026 ("classic strikt 1/2"), confirmed 29.12.2026 ("O2 -
dafuer ist manually und OCCUPIER, classic ist classic"): classic computes
every DFT state at the lowest spin its electron parity allows, and a set
multiplicity_global_opt only shapes the geometry before DFT. O2 (16
electrons) with multiplicity_global_opt=3 therefore runs its DFT as the
singlet. At e2bd58ced the Submit check said nothing about it (only the run
logged a warning), a set multiplicity_0=3 was not mentioned anywhere, and
the --report mode and the calculation index stated the CONTROL's
multiplicity_0, not the one that ran. Each test below names the input that
makes it fail.
"""

from __future__ import annotations

import logging
import os
import re
from pathlib import Path
from unittest import mock

O2 = "O 0.0 0.0 0.0\nO 0.0 0.0 1.21\n"

_BASE = """NAME=demo
input_file=input.txt
charge=0
implicit_solvation_model=CPCM
solvent=water
method={method}
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""

_NOTE = "method=classic computes the DFT steps at M=1/2"


def _control(method: str = "classic", **keys) -> str:
    return _BASE.format(method=method) + "".join(f"{k}={v}\n" for k, v in keys.items())


def _hints(text: str, geometry: str = O2) -> list:
    from delfin.config import get_multiplicity_hints

    return get_multiplicity_hints(text, geometry)


def _notes(hints: list) -> list:
    return [h for h in hints if h.startswith(_NOTE)]


def test_the_submit_check_names_a_start_spin_classic_does_not_compute():
    """O2 triplet start spin: one hint at Submit saying the DFT runs at M=1,
    the key shapes only the geometry, and where a triplet belongs. The same
    file without the key, with the parity spin itself, or with another
    method says nothing of the kind, and nothing is refused."""
    from delfin.config import validate_control_text

    text = _control(multiplicity_global_opt=3)
    assert validate_control_text(text, geometry_text=O2) == []
    notes = _notes(_hints(text))
    assert len(notes) == 1, _hints(text)
    note = notes[0]
    assert "(here M=1)" in note
    assert "multiplicity_global_opt=3 only shapes the pre-DFT geometry" in note
    assert "For a triplet ground state use method=manually or OCCUPIER" in note
    assert ";" not in note
    # An unset key, or the parity spin itself, gives no hint.
    assert _hints(_control()) == []
    assert _hints(_control(multiplicity_global_opt=1)) == []
    # OCCUPIER and manually: what they said before, and no classic note.
    assert _hints(_control("OCCUPIER", multiplicity_global_opt=3)) == []
    assert _hints(_control("manually", multiplicity_global_opt=3, multiplicity_0=3)) == []


def test_a_multiplicity_0_classic_does_not_read_gets_one_note_not_two():
    """multiplicity_0=3 of the right parity: one note (it is not read by
    classic). Set together with multiplicity_global_opt=3: still one note,
    naming both. A multiplicity_0 of the wrong parity keeps its one parity
    warning and gets no second note."""
    only_0 = _hints(_control(multiplicity_0=3))
    assert len(only_0) == 1 and only_0[0].startswith(_NOTE), only_0
    assert "multiplicity_0=3 is not read by classic" in only_0[0]
    both = _hints(_control(multiplicity_global_opt=3, multiplicity_0=3))
    assert len(both) == 1, both
    assert "multiplicity_global_opt=3" in both[0] and "multiplicity_0=3" in both[0]
    misfit = _hints(_control(multiplicity_0=2))
    assert len(misfit) == 1 and misfit[0].startswith("multiplicity_0=2 is impossible"), misfit


def test_a_smiles_build_is_named_as_the_reader_of_multiplicity_0():
    """With a SMILES input and no start spin, the build reads multiplicity_0:
    the note says so instead of calling it unread."""
    notes = _notes(_hints(_control(multiplicity_0=3), "O=O"))
    assert len(notes) == 1
    assert "multiplicity_0=3 only shapes the structure built from the SMILES" in notes[0]


# --- the run ------------------------------------------------------------------


def _template_control(**overrides: str) -> str:
    from delfin.define import TEMPLATE

    values = {"input_file": "input.txt", "charge": "0", "solvent": "water",
              "method": "classic", "smiles_converter": "NORMAL", "global_optimizer": "none",
              "XTB_preOPT": "no", "IMAG": "no", "calc_initial": "yes", "oxidation_steps": "",
              "reduction_steps": "", "ESD_modul": "no", "ESD_modus": "tddft", **overrides}
    text = TEMPLATE
    for key, value in values.items():
        pattern = rf"(?m)^{re.escape(key)}\s*=.*$"
        if re.search(pattern, text):
            text = re.sub(pattern, f"{key}={value}", text)
        else:
            text += f"\n{key}={value}\n"
    return text


def _run_classic(workspace: Path, monkeypatch, **overrides):
    """cli.main on O2 up to the classic jobs: (ground multiplicity, report multiplicity)."""
    import delfin.cli as cli
    from delfin.workflows import pipeline
    from delfin.workflows.engine.classic import WorkflowRunResult

    (workspace / "CONTROL.txt").write_text(_template_control(**overrides), encoding="utf-8")
    (workspace / "input.txt").write_text(O2, encoding="utf-8")
    cli._load_full_cli_dependencies()
    seen = {}

    def _execute(config, allow_parallel, scheduler, **kwargs):
        seen["ground"] = kwargs["ground_multiplicity"]
        return WorkflowRunResult(completed=set(), failed={}, skipped={})

    def _summary_report_seen(charge, multiplicity, *args, **kwargs):
        seen["report"] = multiplicity

    monkeypatch.setattr(pipeline, "execute_classic_workflows", _execute)
    monkeypatch.setattr(pipeline, "GlobalOrcaScheduler", mock.MagicMock())
    monkeypatch.setattr(cli, "generate_summary_report", _summary_report_seen)
    monkeypatch.setattr(cli, "save_esd_data_json", lambda *a, **k: workspace / "x.json")
    monkeypatch.setattr("delfin.cli_report_docx.run_docx_report_mode", lambda *a, **k: 0)
    env_before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}
    try:
        cli.main([str(workspace), "--no-cleanup"])
    except SystemExit:
        pass
    finally:
        for name in [k for k in os.environ if k.startswith("DELFIN_")]:
            if name not in env_before:
                del os.environ[name]
        os.environ.update(env_before)
    return seen


def test_the_run_says_it_once_and_reports_the_spin_that_ran(tmp_path, monkeypatch, caplog):
    """cli.main, O2, classic, multiplicity_global_opt=3: the DFT steps get
    M=1, DELFIN.txt is handed M=1, and the log carries the Submit note
    exactly once."""
    with caplog.at_level(logging.WARNING):
        seen = _run_classic(tmp_path, monkeypatch, multiplicity_global_opt="3")
    assert seen.get("ground") == 1, seen
    assert seen.get("report") == 1, seen
    said = [r.getMessage() for r in caplog.records if _NOTE in r.getMessage()]
    assert len(said) == 1, said
    assert "multiplicity_global_opt=3" in said[0]


def test_the_report_mode_states_the_spin_that_ran(tmp_path, monkeypatch):
    """delfin --report on a classic folder whose CONTROL sets multiplicity_0=3:
    DELFIN.txt states the multiplicity initial.inp ran with (1), not 3."""
    from delfin import cli_report
    from delfin.config import read_control_file

    (tmp_path / "CONTROL.txt").write_text(_template_control(multiplicity_0="3"),
                                          encoding="utf-8")
    (tmp_path / "input.txt").write_text(O2, encoding="utf-8")
    (tmp_path / "initial.inp").write_text(
        "! PBE0 def2-SVP D4 OPT FREQ\n%pal nprocs 4 end\n\n* xyz 0 1\n" + O2 + "*\n",
        encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    config = read_control_file(str(tmp_path / "CONTROL.txt"))
    seen = {}
    monkeypatch.setattr(cli_report, "extract_energies_from_outputs", lambda config: {"0": -150.0})
    monkeypatch.setattr(cli_report, "generate_summary_report_DELFIN",
                        lambda **kwargs: seen.update(kwargs))
    assert cli_report.run_report_mode(config) == 0
    assert seen["multiplicity"] == 1, seen["multiplicity"]


def test_the_calculation_index_files_a_classic_run_under_the_spin_that_ran(tmp_path):
    """The doc server's index of a classic run whose CONTROL sets
    multiplicity_0=3 and whose initial.inp ran at M=1 says 1."""
    from delfin.doc_server import calc_indexer

    text = _template_control(multiplicity_0="3")
    (tmp_path / "input.txt").write_text(O2, encoding="utf-8")
    (tmp_path / "initial.inp").write_text("! PBE0 def2-SVP\n\n* xyz 0 1\n" + O2 + "*\n",
                                          encoding="utf-8")
    rec = calc_indexer._extract_from_control_txt(text, tmp_path)
    assert rec["multiplicity"] == "1", rec["multiplicity"]
    # A manual run states its multiplicity_0, which is what it runs.
    manual = calc_indexer._extract_from_control_txt(
        _template_control(method="manually", multiplicity_0="3"), tmp_path)
    assert manual["multiplicity"] == "3"
