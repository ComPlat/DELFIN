"""The GOAT re-ranking runs its single points in the GOAT input's solvent.

``prescreen.py`` runs as a process with fake ``xtb``/``orca``/``sbatch``
(see ``test_the_goat_prescreen_prepares_and_submits.py``); g-xTB is gas phase.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "delfin/analysis_tools/pre_gxtb_sp_workflow/prescreen.py"
BASE = "wB97X-D4 def2-TZVP RIJCOSX def2/J"
GAS_GXTB = "--gxtb --opt (gas phase"
DCM = "dichloromethane"
REC = "MLIP provenance record"

ENSEMBLE = """3
-40.123456789 frame zero
O 0.000000 0.000000 0.000000
H 0.957000 0.000000 0.000000
H -0.240000 0.927000 0.000000
3
-40.120000000 frame one
O 0.000000 0.000000 0.100000
H 0.950000 0.000000 0.100000
H -0.230000 0.930000 0.100000
"""
ONE_FRAME = ENSEMBLE[ENSEMBLE.index("3\n", 1):]


def _windows_check(tmp_path: Path) -> None:
    """On Windows check the plain-Python read instead of running prescreen."""
    from delfin.analysis_tools import goat_solvent

    folder = tmp_path / "goat"
    folder.mkdir()
    (folder / "molecule.finalensemble.xyz").write_text(ENSEMBLE)
    (folder / "molecule.inp").write_text("! XTB2 GOAT ALPB(thf)\n")
    got = goat_solvent.read_goat_solvent(folder / "molecule.finalensemble.xyz")
    assert (got.orca_solvent, got.goat_solvation, got.source) == (
        "thf", "ALPB(thf)", "GOAT input")


@pytest.fixture
def cluster(tmp_path, monkeypatch):
    """Fake xtb/orca/sbatch on PATH; None on Windows after the plain check."""
    if os.name == "nt":
        _windows_check(tmp_path)
        return None
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    sbatch = ("import sys, pathlib\n"
              f"log = pathlib.Path({str(tmp_path / 'sbatch.log')!r})\n"
              "n = len(log.read_text().splitlines()) if log.exists() else 0\n"
              "with log.open('a') as f:\n"
              "    f.write(' '.join(sys.argv[1:]) + '\\n')\n"
              "print(f'{1000 + n};cluster')\n")
    for name, body in (("xtb", "print('usage: xtb --gxtb ...')\n"),
                       ("orca", "print('orca')\n"), ("sbatch", sbatch)):
        exe = bin_dir / name
        exe.write_text(f"#!{sys.executable}\n{body}")
        exe.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    monkeypatch.delenv("SBATCH_ACCOUNT", raising=False)
    monkeypatch.setenv("DELFIN_SLURM_PARTITIONS", "cpu")  # one candidate
    return {"xtb": bin_dir / "xtb", "orca": bin_dir / "orca",
            "log": tmp_path / "sbatch.log"}


def _run(*args, cwd: Path, env=None) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], cwd=cwd,
                          capture_output=True, text=True, timeout=120, env=env)


def _prepare(tmp_path, cluster, inp_text, *, inp_name="molecule.inp",
             ensemble_name=None, record=None, submit=False, env=None):
    """One prepare, with the GOAT input (or none) beside the ensemble."""
    src = tmp_path / "goat" / (ensemble_name or "molecule.finalensemble.xyz")
    src.parent.mkdir(parents=True, exist_ok=True)
    src.write_text(ENSEMBLE)
    inp = src.parent / inp_name
    if inp_text is not None:
        inp.write_text(inp_text)
    if record is not None:
        # The MLIP provenance record of the GOAT run sits beside its input.
        (src.parent / "mlip_method_provenance.json").write_text(
            record if isinstance(record, str) else json.dumps(record))
    run = tmp_path / "run"
    args = ["prepare", "--ensemble", str(src), "--run-dir", str(run),
            "--gxtb", str(cluster["xtb"]), "--orca", str(cluster["orca"])]
    if submit:
        args.append("--submit")
    return inp, run, _run(*args, cwd=tmp_path, env=env)


def _method(solvent: str | None) -> str:
    return f"! {BASE} {'' if solvent is None else f'CPCM({solvent}) '}TightSCF"


def _check_run(run: Path, cpcm: str | None) -> dict:
    """The whole ``!`` line of every staged single point is the recorded
    method, with CPCM(cpcm) or none for the gas phase; g-xTB is gas phase."""
    settings = json.loads((run / "settings.json").read_text())
    method = settings["sp_method"]
    assert method.startswith("! ") and "\n" not in method and method == _method(cpcm)
    assert settings["sp_solvent"] == (
        "gas phase" if cpcm is None else f"CPCM({cpcm})")
    for i in (0, 1):
        staged = (run / "sp" / f"conf_{i:04d}" / "job.inp").read_text()
        assert staged.splitlines()[0] == method
        assert ("CPCM" not in staged) if cpcm is None else f"CPCM({cpcm})" in staged
    assert settings["gxtb_model"].startswith(GAS_GXTB)
    return settings


def _kw(solvent: str) -> str:
    return f"! XTB2 GOAT {solvent}\n" if solvent else "! XTB2 GOAT\n"


def _xtb_block(flag: str, key: str, value: str) -> str:
    return f'! XTB2 GOAT\n%xtb\n  {flag} true\n  {key} "{value}"\nend\n'


def _cpcm_block(body: str) -> str:
    return f"! XTB2 GOAT\n%cpcm\n{body}end\n"


def _mlip(params: str) -> str:
    return ('! GOAT ExtOpt\n%method\n  ProgExt "/x/orca-mlips-aimnet2"\n'
            f'  Ext_Params "{params}"\nend\n')


def _record(orca, xtb):
    return {"solvent": {"orca": orca, "xtb_solvent": xtb, "stand_in": None}}


# (id, GOAT input, CPCM name (None = gas), solvation)
FORMS = [
    ("alpb-ch2cl2", _kw("ALPB(ch2cl2)"), DCM, "ALPB(ch2cl2)"),
    ("alpb-thf", _kw("ALPB(thf)"), "thf", "ALPB(thf)"),
    ("alpb-water", _kw("ALPB(water)"), "water", "ALPB(water)"),
    ("alpb-toluene", _kw("ALPB(toluene)"), "toluene", "ALPB(toluene)"),
    ("cpcm-ether", _kw("CPCM(diethyl ether)"), "diethylether", "CPCM(diethyl ether)"),
    ("cpcm-dce", _kw("CPCM(1,2-dichloroethane)"), "1,2-dichloroethane", "CPCM(1,2-dichloroethane)"),
    ("cpcm-ch2cl2", _kw("CPCM(ch2cl2)"), DCM, "CPCM(ch2cl2)"),
    ("smd-ether", _kw("SMD(diethyl ether)"), "diethylether", "SMD(diethyl ether)"),
    ("xtb-doalpb", _xtb_block("DOALPB", "ALPBSOLVENT", "ch2cl2"), DCM, "ALPB(ch2cl2)"),
    ("xtb-ddcosmo", _xtb_block("DODDCOSMO", "DDCOSMOSOLVENT", "ch2cl2"), DCM, "DDCOSMO(ch2cl2)"),
    ("xtb-string", '! XTB2 GOAT\n%xtb\n  XTBINPUTSTRING "--alpb ch2cl2"\nend\n', DCM, "ALPB(ch2cl2)"),
    ("cpcm-block", _cpcm_block('  solvent "thf"\n'), "thf", "CPCM(thf)"),
    ("smd-block", _cpcm_block('  smd true\n  SMDsolvent "diethyl ether"\n'), "diethylether", "SMD(diethyl ether)"),
    # Gas phase: nothing named, and a commented-out solvent is ignored.
    ("gas-phase", _kw(""), None, "gas phase"),
    ("commented-out", "# CPCM(water) was considered\n" + _kw(""), None, "gas phase"),
]


@pytest.mark.parametrize("text,cpcm,goat_solvation", [f[1:] for f in FORMS],
                         ids=[f[0] for f in FORMS])
def test_the_goat_input_solvent_reaches_the_single_points(
        tmp_path, cluster, text, cpcm, goat_solvation):
    if cluster is None:
        return
    inp, run, out = _prepare(tmp_path, cluster, text)
    assert out.returncode == 0, out.stdout + out.stderr
    source = _check_run(run, cpcm)["solvent_source"]
    assert source["source"] == "GOAT input"
    assert source["goat_solvation"] == goat_solvation
    assert Path(source["source_file"]).resolve() == inp.resolve()
    assert Path(source["goat_input"]).resolve() == inp.resolve()
    assert source["goat_input_sha256"] == hashlib.sha256(inp.read_bytes()).hexdigest()
    if goat_solvation == "CPCM(ch2cl2)":
        assert source["note"] == ""
    assert (run / "goat_input.inp").read_text() == text


MLIP_INPUT = _mlip("--solvent ch2cl2 --solvent-model alpb")
MLIP_BARE = _mlip("")
# (id, input, record, CPCM name, source, goat_solvation, note substring or None)
MLIP_CASES = [
    ("ext-params-ch2cl2", MLIP_INPUT, None, DCM, "GOAT input", "ALPB(ch2cl2)", None),
    ("record-with-dce-wins", MLIP_INPUT, _record("1,2-dichloroethane", "ch2cl2"), "1,2-dichloroethane", REC, "ALPB(ch2cl2)", None),
    ("mismatching-record-ignored", MLIP_INPUT, _record("thf", "thf"), DCM, "GOAT input", "ALPB(ch2cl2)", "ignored"),
    ("unreadable-record-input-wins", MLIP_INPUT, "{not json at all", DCM, "GOAT input", "ALPB(ch2cl2)", None),
    ("record-solvent-for-unsolvated-input", MLIP_BARE, _record("thf", None), "thf", REC, "gas phase", None),
    ("unsolvated-input-no-record", MLIP_BARE, None, None, "GOAT input", "gas phase", None),
]


@pytest.mark.parametrize("text,record,cpcm,src,goat_solvation,note",
                         [c[1:] for c in MLIP_CASES],
                         ids=[c[0] for c in MLIP_CASES])
def test_the_mlip_provenance_record_is_read_when_it_matches(
        tmp_path, cluster, text, record, cpcm, src, goat_solvation, note):
    # A matching provenance record wins, a mismatching one is ignored, an
    # unreadable one leaves the input in charge; with no --solvent in the
    # input a record can supply the liquid, otherwise the run is gas phase.
    if cluster is None:
        return
    _, run, out = _prepare(tmp_path, cluster, text, record=record)
    assert out.returncode == 0, out.stdout + out.stderr
    source = _check_run(run, cpcm)["solvent_source"]
    assert source["source"] == src, source
    assert source["goat_solvation"] == goat_solvation, source
    expected = "mlip_method_provenance.json" if src == REC else "molecule.inp"
    assert source["source_file"].endswith(expected)
    if note is not None:
        assert note in source["note"]


@pytest.mark.parametrize("ensemble,inp,base", [
    ("molecule_recalc_1", "molecule_recalc_1", False),
    ("molecule.goat.3.1", "molecule", True),
    ("molecule_recalc_1", "molecule_recalc_1", "missing"),
], ids=["recalc-1-uses-its-own-input", "worker-ensemble-finds-base-input",
        "recalc-1-missing-its-own-input"])
def test_the_ensemble_pairs_with_its_own_goat_input(tmp_path, cluster,
                                                    ensemble, inp, base):
    """``molecule_recalc_1.finalensemble.xyz`` reads ``molecule_recalc_1.inp``
    (never the base input, which names water); a worker ensemble
    ``molecule.goat.3.1.finalensemble.xyz`` reads the base ``molecule.inp``.
    Without ``molecule_recalc_1.inp`` prepare stops and names it."""
    if cluster is None:
        return
    if base is not True:
        (tmp_path / "goat").mkdir(parents=True)
        (tmp_path / "goat" / "molecule.inp").write_text("! XTB2 GOAT CPCM(water)\n")
    missing = base == "missing"
    src_inp, run, out = _prepare(
        tmp_path, cluster, None if missing else "! XTB2 GOAT ALPB(thf)\n",
        inp_name=f"{inp}.inp", ensemble_name=f"{ensemble}.finalensemble.xyz")
    if missing:
        msg = out.stdout + out.stderr
        assert out.returncode != 0, msg
        assert "molecule_recalc_1.inp" in msg, msg
        assert not run.exists()
        return
    assert out.returncode == 0, out.stdout + out.stderr
    source = _check_run(run, "thf")["solvent_source"]
    assert source["goat_solvation"] == "ALPB(thf)"
    assert Path(source["source_file"]).resolve() == src_inp.resolve()


# (id, input text or None for no input, substrings the message must hold)
ERRORS = [
    ("missing-input", None, ("molecule.inp",)),
    ("furan", "! XTB2 GOAT ALPB(furan)\n", ("furan", "CPCM")),
    ("unknown", "! XTB2 GOAT CPCM(xyzliquid)\n", ("xyzliquid",)),
    ("two-liquids", "! XTB2 GOAT ALPB(thf) CPCM(dichloromethane)\n", ("thf", "dichloromethane")),
    ("bare-cpcm", "! XTB2 GOAT CPCM\n", ("CPCM",)),
]


@pytest.mark.parametrize("text,needles", [e[1:] for e in ERRORS],
                         ids=[e[0] for e in ERRORS])
def test_an_unreadable_solvent_dies_before_anything_runs(
        tmp_path, cluster, text, needles):
    if cluster is None:
        return
    _, run, out = _prepare(tmp_path, cluster, text, submit=True)
    msg = out.stdout + out.stderr
    assert out.returncode != 0, msg
    for needle in needles:
        assert needle.lower() in msg.lower(), msg
    assert not run.exists(), "no run folder is staged"
    assert not cluster["log"].exists(), "sbatch is never called"


def test_furan_is_refused_for_its_own_reason(tmp_path, cluster):
    """Furan is a liquid ORCA's CPCM does not have, not a misspelling."""
    if cluster is None:
        return
    outs = [_prepare(tmp_path / tag, cluster, text)[2] for tag, text in (
        ("a", "! XTB2 GOAT ALPB(furan)\n"), ("b", "! XTB2 GOAT CPCM(xyz)\n"))]
    assert all(o.returncode for o in outs)
    furan, unknown = [(o.stdout + o.stderr).lower() for o in outs]
    assert "no parameters" in furan and "unknown" not in furan
    assert "unknown solvent" in unknown and "xyz" in unknown


def test_a_stale_delfin_package_earlier_on_pythonpath_does_not_win(
        tmp_path, cluster):
    """A stale ``delfin`` package on PYTHONPATH must not shadow this one."""
    if cluster is None:
        return
    stale = tmp_path / "stale" / "delfin"
    stale.mkdir(parents=True)
    (stale / "__init__.py").write_text("")
    env = dict(os.environ, PYTHONPATH=str(tmp_path / "stale"))
    _, run, out = _prepare(tmp_path, cluster, "! XTB2 GOAT ALPB(thf)\n", env=env)
    assert out.returncode == 0, out.stdout + out.stderr
    assert _check_run(run, "thf")["solvent_source"]["source"] == "GOAT input"


def _staged_run(run: Path, *, with_source: bool) -> Path:
    """A finished run folder written by hand: one-frame xtbopt.xyz frames."""
    run.mkdir(parents=True, exist_ok=True)
    (run / "original.finalensemble.xyz").write_text(ENSEMBLE)
    (run / "manifest.csv").write_text(
        "goat_index,goat_Eh,gxtb_dir,sp_dir\n0,,gxtb/conf_0000,sp/conf_0000\n"
        "1,,gxtb/conf_0001,sp/conf_0001\n")
    texts = {"xtbopt.xyz": ONE_FRAME,
             "gxtb.out": "GEOMETRY OPTIMIZATION CONVERGED\nnormal termination of xtb\n",
             "job.out": "ORCA TERMINATED NORMALLY\nFINAL SINGLE POINT ENERGY -40.123\n"}
    for i in (0, 1):
        for stage, name in (("gxtb", "xtbopt.xyz"), ("gxtb", "gxtb.out"),
                            ("sp", "job.out")):
            p = run / stage / f"conf_{i:04d}" / name
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(texts[name])
    settings = {
        "input": str(run.parent / "goat" / "molecule.finalensemble.xyz"),
        "frames": 2, "atoms": 3, "elements": ["O", "H", "H"],
        "charge": 0, "multiplicity": 1, "account": None,
        "gxtb_binary": "/x/xtb", "orca_binary": "/x/orca",
        "gxtb_model": "--gxtb --opt (gas phase)",
        "sp_method": _method("thf"), "sp_solvent": "CPCM(thf)",
        "sp_optimize": False, "sp_freq": False, "partition": "auto"}
    if with_source:
        settings["solvent_source"] = {
            "goat_input": "/x/goat/molecule.inp", "goat_input_sha256": "1",
            "goat_solvation": "ALPB(thf)", "source": "GOAT input",
            "source_file": "/x/goat/molecule.inp", "note": ""}
    (run / "settings.json").write_text(json.dumps(settings, indent=2))
    return run


@pytest.mark.parametrize("with_source", [True, False],
                         ids=["with-provenance", "old-run"])
def test_report_keeps_working_with_and_without_provenance(
        tmp_path, cluster, with_source):
    if cluster is None:
        return
    run = _staged_run(tmp_path / "run", with_source=with_source)
    out = _run("report", "--run-dir", str(run), cwd=tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr
    summary = json.loads((run / "results" / "summary.json").read_text())
    assert summary["sp_solvent"] == "CPCM(thf)"
    assert summary["sp_method"] == _method("thf")
    assert summary["gxtb_model"].startswith(GAS_GXTB)
    if with_source:
        assert summary["solvent_source"]["goat_solvation"] == "ALPB(thf)"
        assert summary["solvent_source"]["source"] == "GOAT input"
    else:
        assert summary["solvent_source"] is None


def test_prescreen_solvent_info_shows_the_provenance(tmp_path):
    from delfin.dashboard.prescreen_status import prescreen_solvent_info

    run = tmp_path / "new"
    run.mkdir()
    (run / "settings.json").write_text(json.dumps({
        "sp_solvent": "CPCM(thf)", "gxtb_model": "--gxtb --opt (gas phase)",
        "solvent_source": {
            "goat_input": "/x/goat/molecule.inp", "goat_input_sha256": "2",
            "goat_solvation": "ALPB(thf)", "source": "GOAT input",
            "source_file": "/x/goat/molecule.inp", "note": "names thf"}}))
    line = prescreen_solvent_info(run)
    for needle in ("CPCM(thf)", "ALPB(thf)", "molecule.inp", "gas phase"):
        assert needle in line, line
    # An old run has no solvent_source; a folder with no settings gives ''.
    for folder, payload in (("old", {"frames": 2}), ("missing", None)):
        d = tmp_path / folder
        d.mkdir()
        if payload is not None:
            (d / "settings.json").write_text(json.dumps(payload))
        assert prescreen_solvent_info(d) == ""  # old run / no settings


def test_dashboard_labels_are_renamed(tmp_path, monkeypatch):
    """The prescreen controls carry the new names (read from the real tab)."""
    pytest.importorskip("ipywidgets")

    from delfin.dashboard import tab_calculations_browser
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda *_a, **_k: None
    ctx.tabs_widget = type("Tabs", (), {"selected_index": None})()
    ctx.tab_indices = {}
    _tab, refs = tab_calculations_browser.create_tab(ctx)
    assert refs["calc_prescreen_btn"].description == "Re-rank conformers (DFT)"
    assert refs["calc_prescreen_refresh_btn"].description == "Load DFT ranking"
    text = (REPO / "delfin" / "dashboard" / "tab_calculations_browser.py").read_text()
    assert "Pre-g-xTB + DFT-SP" not in text and "Load SP ranking" not in text
