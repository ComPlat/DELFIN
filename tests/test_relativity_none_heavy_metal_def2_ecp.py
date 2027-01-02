"""relativity=none on a 4d/5d metal writes def2 bases with the def2-ECP, not ZORA bases.

Before: with relativity=none (or a CONTROL dict without the key) DELFIN
still took main_basisset_rel / metal_basisset_rel / aux_jk_rel for a 4d/5d
metal and wrote ZORA-def2-SVP + SARC-ZORA-TZVP + SARC/J with no ZORA keyword.
ORCA 6.1.1 runs that without a word, as a NON-relativistic all-electron
calculation; on 13 COD complexes (Ru, Os, Pt) the Pt-L bonds came out
0.07 A too long.  Now the def2 family is written instead: the
non-relativistic main_basisset, metal_basisset on the metal (ORCA attaches
the def2-ECP from Rb on) and def2/J, with a one-line note saying why.

relativity=ZORA, X2C or DKH and every 3d metal stay exactly as before.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pytest

from delfin import utils
from delfin.config import _load_template_defaults

PT_COMPLEX = """Pt 0.000000 0.000000 0.000000
Cl 2.300000 0.000000 0.000000
Cl -2.300000 0.000000 0.000000
N 0.000000 2.050000 0.000000
N 0.000000 -2.050000 0.000000
H 0.000000 2.600000 0.850000
"""

CU_COMPLEX = PT_COMPLEX.replace("Pt ", "Cu ")

REL_TOKENS = ("ZORA", "SARC", "X2C", "DKH")


def _config(**values):
    """The shipped template's level of theory (relativity=ZORA), then ``values``."""
    config = {
        **_load_template_defaults(),
        "PAL": 4,
        "maxcore": 1000,
        "maxiter": 125,
        "solvent": "",
        "implicit_solvation_model": "",
    }
    config.update(values)
    return config


def _write_opt_input(tmp_path: Path, body: str, metals, config) -> str:
    from delfin.xyz_io import read_and_modify_file

    src = tmp_path / "start.txt"
    src.write_text(body, encoding="utf-8")
    out = tmp_path / "opt.inp"
    main, metal = utils.set_main_basisset(metals, config)
    read_and_modify_file(str(src), str(out), 0, 1, "", metals, metal, main, dict(config), "")
    return out.read_text(encoding="utf-8")


def test_the_template_is_zora_with_zora_bases():
    config = _config()
    assert config["relativity"] == "ZORA"
    assert config["main_basisset_rel"] == "ZORA-def2-SVP"
    assert config["metal_basisset_rel"] == "SARC-ZORA-TZVP"


@pytest.mark.parametrize("metal", ["Ru", "Pt", "Os"])
def test_relativity_none_on_a_heavy_metal_gives_def2_and_def2_j(metal):
    # The template's ZORA bases stay in the file: written explicitly together
    # with relativity=none they must not reach the input either.
    main, metal_basis, rel_token, aux = utils.resolve_level_of_theory(
        [metal], _config(relativity="none"))
    assert (main, metal_basis, rel_token, aux) == ("def2-SVP", "def2-TZVP", "", "def2/J")


def test_a_missing_relativity_key_is_none_and_gets_def2():
    config = _config()
    del config["relativity"]
    assert utils.resolve_level_of_theory(["Pt"], config) == ("def2-SVP", "def2-TZVP", "", "def2/J")


def test_metal_basisset_is_the_metal_basis_and_empty_falls_back_to_def2_tzvp():
    assert utils.resolve_level_of_theory(
        ["Ru"], _config(relativity="none", metal_basisset="def2-QZVPP"))[1] == "def2-QZVPP"
    assert utils.resolve_level_of_theory(
        ["Ru"], _config(relativity="none", metal_basisset=""))[1] == "def2-TZVP"


def test_a_relativistic_basis_handed_in_does_not_come_back():
    # Writers take explicit main/metal bases from their caller; a ZORA/SARC
    # one from an older step must not bring the mismatch back.
    main, metal, rel_token, aux = utils.resolve_level_of_theory(
        ["Pt"], _config(relativity="none"), "ZORA-def2-SVP", "SARC-ZORA-TZVP")
    assert (main, metal, rel_token, aux) == ("def2-SVP", "def2-TZVP", "", "def2/J")


def test_the_written_input_has_no_relativistic_token_and_the_note_is_logged(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        text = _write_opt_input(tmp_path, PT_COMPLEX, ["Pt"], _config(relativity="none"))
    bang = text.splitlines()[0]
    assert bang.startswith("! PBE0 def2-SVP D4 RIJCOSX def2/J"), bang
    assert not any(tok in text.upper() for tok in REL_TOKENS), text
    pt_line = next(ln for ln in text.splitlines() if ln.startswith("Pt "))
    assert pt_line.endswith('NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'), pt_line
    notes = [r.getMessage() for r in caplog.records if "relativity=none" in r.getMessage()]
    assert len(notes) == 1, notes
    assert "def2-ECP on Pt" in notes[0] and "def2/J" in notes[0]


def test_the_note_is_logged_once_per_system(caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        for _ in range(3):
            utils.resolve_level_of_theory(["Ru"], _config(relativity="none"))
    assert sum("relativity=none" in r.getMessage() for r in caplog.records) == 1


# A Hamiltonian keeps its token; the template's *_rel bases follow it under
# DKH and X2C (user decision 1, 2026-12-26; relativity_basis=auto).
@pytest.mark.parametrize("relativity, token, main, metal, aux", [
    ("ZORA", "ZORA", "ZORA-def2-SVP", "SARC-ZORA-TZVP", "SARC/J"),
    ("X2C", "X2C", "x2c-SVPall", "x2c-TZVPall", "x2c/J"),
    ("DKH", "DKH", "DKH-def2-SVP", "SARC-DKH-TZVP", "SARC/J"),
])
def test_an_explicit_hamiltonian_is_unchanged(relativity, token, main, metal, aux, caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        got = utils.resolve_level_of_theory(["Pt"], _config(relativity=relativity))
    assert got == (main, metal, token, aux)
    assert not any("relativity=none" in r.getMessage() for r in caplog.records)


def test_zora_writes_the_same_input_as_before(tmp_path):
    text = _write_opt_input(tmp_path, PT_COMPLEX, ["Pt"], _config())
    assert text.splitlines()[0].startswith("! PBE0 ZORA ZORA-def2-SVP D4 RIJCOSX SARC/J")
    pt_line = next(ln for ln in text.splitlines() if ln.startswith("Pt "))
    assert pt_line.endswith('NewGTO "SARC-ZORA-TZVP" end')


@pytest.mark.parametrize("metal", ["Fe", "Cu"])
def test_a_light_metal_with_relativity_none_is_unchanged(metal, caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        got = utils.resolve_level_of_theory([metal], _config(relativity="none"))
    assert got == ("def2-SVP", "def2-TZVP", "", "def2/J")
    assert not caplog.records


@pytest.mark.parametrize("metals, relativity", [
    (["Pt"], "ZORA"), (["Pt"], "X2C"), (["Pt"], "DKH"), (["Fe"], "none"), (["Cu"], "none"), ([], "none"),
])
def test_no_note_with_a_hamiltonian_or_without_a_heavy_metal(metals, relativity):
    assert utils.relativity_basis_note(metals, _config(relativity=relativity)) is None


def test_a_light_metal_input_is_the_same_under_none_and_zora(tmp_path):
    none_dir, zora_dir = tmp_path / "none", tmp_path / "zora"
    none_dir.mkdir()
    zora_dir.mkdir()
    assert (_write_opt_input(none_dir, CU_COMPLEX, ["Cu"], _config(relativity="none"))
            == _write_opt_input(zora_dir, CU_COMPLEX, ["Cu"], _config()))


def test_a_mixed_system_puts_def2_on_both_metals():
    assert utils.resolve_level_of_theory(
        ["Fe", "Ru"], _config(relativity="none")) == ("def2-SVP", "def2-TZVP", "", "def2/J")


def test_a_lanthanide_has_a_def2_ecp_and_switches_too():
    assert utils.resolve_level_of_theory(
        ["Dy"], _config(relativity="none")) == ("def2-SVP", "def2-TZVP", "", "def2/J")


def test_an_actinide_has_no_def2_and_keeps_its_bases_with_a_warning(caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        got = utils.resolve_level_of_theory(["U"], _config(relativity="none"))
    assert got == ("ZORA-def2-SVP", "SARC-ZORA-TZVP", "", "SARC/J")
    notes = [r.getMessage() for r in caplog.records]
    assert any("no def2 basis or def2-ECP" in n and "NOT relativistic" in n for n in notes), notes


def _delfin_report(tmp_path: Path, config) -> str:
    from delfin.reporting.delfin_reports import generate_summary_report_DELFIN

    (tmp_path / "initial.xyz").write_text("6\n\n" + PT_COMPLEX, encoding="utf-8")
    config = dict(config, method="classic", ESD_modul="no", NAME="pt", input_file="none.txt")
    main, metal = utils.set_main_basisset(["Pt"], config)
    generate_summary_report_DELFIN(0, 1, "", None, None, None, None, None, None, None, None,
                                   ["Pt"], metal, "pt", main, config, 1.0, None,
                                   output_dir=tmp_path)
    return (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")


def test_the_run_record_says_why_and_zora_runs_say_nothing(tmp_path):
    none_dir, zora_dir = tmp_path / "none", tmp_path / "zora"
    none_dir.mkdir()
    zora_dir.mkdir()
    report = _delfin_report(none_dir, _config(relativity="none"))
    assert "Note: relativity=none with a heavy metal (Pt): DELFIN writes def2-SVP, def2-TZVP " \
           "with the def2-ECP on Pt and def2/J" in report
    method = next(ln for ln in report.splitlines() if ln.startswith("Method freq:"))
    assert "def2-SVP" in method and "def2/J" in method, method
    assert not any(tok in method.upper() for tok in REL_TOKENS), method
    assert "Note: relativity" not in _delfin_report(zora_dir, _config())


def test_the_pre_start_check_sees_the_def2_basis_and_its_ecp(tmp_path, caplog):
    # The science gate reads the basis from the same policy, so for
    # relativity=none it judges def2-SVP, which brings the quasi-relativistic
    # def2-ECP on Pt: no "relativistic-required" warning, and no note logged
    # by a check that writes no input.
    from delfin.config import read_control_file, set_control_value
    from delfin.define import TEMPLATE
    from delfin.tools.science_gate import control_config_to_spec, science_gate

    text = TEMPLATE
    for key, value in (("SMILES", "[Pt+2]"), ("charge", "2"), ("relativity", "none"),
                       ("method", "classic"), ("solvent", "water")):
        text = set_control_value(text, key, value)
    path = tmp_path / "CONTROL.txt"
    path.write_text(text, encoding="utf-8")
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        spec = control_config_to_spec(read_control_file(str(path)))
    step = spec["steps"][0]["kwargs"]
    assert step["metals"] == ["Pt"] and step["basis"] == "def2-SVP"
    assert "relativity" not in step
    assert not any("relativistic-required" in m for m in science_gate(spec)["warning_messages"])
    assert not any("relativity=none" in r.getMessage() for r in caplog.records)


# ---- a non-def2 main basis: the def2-ECP must be written explicitly ---------

PD_H2 = """Pd 0.000000 0.000000 0.000000
H 0.000000 0.000000 1.550000
H 0.000000 0.000000 -1.550000
"""


@pytest.mark.parametrize("main", ["6-31G*", "pcseg-1", "cc-pVDZ"])
def test_a_non_def2_main_basis_gets_the_def2_ecp_on_the_metal_line(tmp_path, main):
    # ORCA attaches the def2-ECP only through a def2 main basis: with 6-31G*
    # and NewGTO "def2-TZVP" alone ORCA 6.1.1 runs Pd all-electron (NEL 48,
    # no ECP section). With the explicit NewECP it shows the Def2-ECP
    # replacing 28 core electrons (NEL 20 for PdH2).
    text = _write_opt_input(tmp_path, PD_H2, ["Pd"], _config(relativity="none", main_basisset=main))
    assert text.splitlines()[0].startswith(f"! PBE0 {main} D4 RIJCOSX def2/J"), text
    pd_line = next(ln for ln in text.splitlines() if ln.startswith("Pd "))
    assert pd_line.endswith('NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'), pd_line
    assert "NewECP" not in "".join(ln for ln in text.splitlines() if ln.startswith("H "))


def test_a_non_def2_metal_basis_is_left_as_given_and_noted(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        text = _write_opt_input(tmp_path, PD_H2, ["Pd"],
                                _config(relativity="none", metal_basisset="LANL2DZ"))
    pd_line = next(ln for ln in text.splitlines() if ln.startswith("Pd "))
    assert pd_line.endswith('NewGTO "LANL2DZ" end'), pd_line
    assert "NewECP" not in text
    notes = [r.getMessage() for r in caplog.records if "relativity=none" in r.getMessage()]
    assert len(notes) == 1 and "LANL2DZ is not a def2 basis" in notes[0], notes


def test_the_explicit_ecp_needs_the_switch_and_a_heavy_atom():
    cfg_none, cfg_zora = _config(relativity="none"), _config()
    assert utils.def2_ecp_tag("Pd", "def2-TZVP", ["Pd"], cfg_none) == 'NewECP "def2-ECP" end'
    assert utils.def2_ecp_tag("Pd", "def2-TZVP", ["Pd"], cfg_zora) == ""
    assert utils.def2_ecp_tag("Se", "def2-TZVP", ["Pd"], cfg_none) == ""  # Z 34, no ECP
    assert utils.def2_ecp_tag("Cu", "def2-TZVP", ["Cu"], cfg_none) == ""  # no switch for 3d
    assert utils.def2_ecp_tag("Pd", "LANL2DZ", ["Pd"], cfg_none) == ""
    assert utils.def2_ecp_tag("U", "def2-TZVP", ["U"], cfg_none) == ""   # no def2-ECP


def test_the_esd_basis_block_carries_the_ecp_line():
    from delfin.esd_input_generator import _format_basis_block_for_metals

    block = _format_basis_block_for_metals(["Pd"], "def2-TZVP", _config(relativity="none"))
    assert block == '%basis\n  NewGTO Pd "def2-TZVP" end\n  NewECP Pd "def2-ECP" end\nend\n'
    assert "NewECP" not in _format_basis_block_for_metals(["Pd"], "SARC-ZORA-TZVP", _config())


# ---- a finished run is described by its own input ---------------------------

OLD_RELNONE_INPUT = """! PBE0 ZORA-def2-SVP D4 RIJCOSX SARC/J OPT PModel
%maxcore 1000
* xyz 0 1
Pt 0.0 0.0 0.0   NewGTO "SARC-ZORA-TZVP" end
Cl 2.3 0.0 0.0
*
"""


def test_the_input_states_the_level_of_theory_that_ran():
    ran = utils.level_of_theory_from_inp(OLD_RELNONE_INPUT, ["Pt"])
    assert ran == {"rel_token": "", "main": "ZORA-def2-SVP", "aux": "SARC/J",
                   "metal": "SARC-ZORA-TZVP"}
    zora = utils.level_of_theory_from_inp(OLD_RELNONE_INPUT.replace("PBE0 ", "PBE0 ZORA "), ["Pt"])
    assert zora["rel_token"] == "ZORA" and zora["main"] == "ZORA-def2-SVP"
    assert utils.level_of_theory_from_inp("no bang line\n", ["Pt"]) is None
    esd = utils.level_of_theory_from_inp("! B3LYP RKS def2-TZVP d3bj RIJCOSX def2/J TIGHTOPT\n", ["Pt"])
    assert esd["main"] == "def2-TZVP" and esd["aux"] == "def2/J" and esd["rel_token"] == ""


def test_a_report_of_an_old_run_names_the_bases_its_input_had(tmp_path):
    (tmp_path / "initial.inp").write_text(OLD_RELNONE_INPUT, encoding="utf-8")
    report = _delfin_report(tmp_path, _config(relativity="none"))
    method = next(ln for ln in report.splitlines() if ln.startswith("Method freq:"))
    assert "ZORA-def2-SVP" in method and "SARC/J" in method, method
    assert "SARC-ZORA-TZVP" in report
    assert "Note: relativity" not in report


def test_a_report_of_a_new_run_is_unchanged_by_its_input(tmp_path):
    with_inp, without = tmp_path / "with", tmp_path / "without"
    with_inp.mkdir()
    without.mkdir()
    _write_opt_input(with_inp, PT_COMPLEX, ["Pt"], _config(relativity="none"))
    (with_inp / "opt.inp").rename(with_inp / "initial.inp")
    first = _delfin_report(with_inp, _config(relativity="none"))
    second = _delfin_report(without, _config(relativity="none"))
    strip = lambda text: [ln for ln in text.splitlines() if not ln.startswith("TOTAL RUN TIME")]  # noqa: E731
    assert strip(first) == strip(second)


def test_the_index_reads_an_old_run_from_its_input_and_logs_nothing(tmp_path, caplog):
    from delfin.doc_server.calc_indexer import _extract_from_control_txt

    control = "NAME=pt\nSMILES=[Pt+2]\nrelativity=none\nmain_basisset=def2-SVP\n" \
              "main_basisset_rel=ZORA-def2-SVP\nmetal_basisset=def2-TZVP\n" \
              "metal_basisset_rel=SARC-ZORA-TZVP\n"
    with caplog.at_level(logging.WARNING, logger="delfin.utils"):
        fresh = _extract_from_control_txt(control, tmp_path)
        (tmp_path / "initial.inp").write_text(OLD_RELNONE_INPUT, encoding="utf-8")
        old = _extract_from_control_txt(control, tmp_path)
    assert (fresh["basis_set"], fresh["metal_basis"]) == ("def2-SVP", "def2-TZVP")
    assert (old["basis_set"], old["metal_basis"]) == ("ZORA-def2-SVP", "SARC-ZORA-TZVP")
    assert not any("relativity=none" in r.getMessage() for r in caplog.records)


# ---- configurations that skip read_control_file -----------------------------

def test_a_free_config_without_relativity_reads_like_a_control_file():
    from delfin.config import with_template_relativity

    filled = with_template_relativity({"functional": "PBE0", "main_basisset": "def2-SVP"})
    assert filled["relativity"] == "ZORA"
    assert utils.resolve_level_of_theory(["Pt"], filled) == (
        "ZORA-def2-SVP", "SARC-ZORA-TZVP", "ZORA", "SARC/J")
    stated = {"relativity": "none", "main_basisset": "def2-SVP"}
    assert with_template_relativity(stated) == stated


def test_the_fukui_lenient_fallback_keeps_the_template_relativity(tmp_path):
    from delfin import cli_fukui

    (tmp_path / "CONTROL.txt").write_text("functional=PBE0\nmain_basisset=def2-SVP\n",
                                          encoding="utf-8")
    merged = cli_fukui._resolve_fukui_config(tmp_path, {
        "functional": "PBE0", "basis": "def2-SVP", "pal": "4", "maxcore": "1000",
        "dispersion": "", "solvation": "", "solvent": ""})
    assert merged["relativity"] == "ZORA"


# ---- round 2: the OCCUPIER writers, checked without OPI ----------------------

PD_H2_XYZ = "3\n\n" + PD_H2


def test_the_classic_occupier_writer_puts_the_ecp_on_pd_under_6_31gs(tmp_path):
    from delfin.occupier import read_and_modify_file_OCCUPIER

    stage = tmp_path / "initial_OCCUPIER"
    stage.mkdir()
    (stage / "input0.xyz").write_text(PD_H2_XYZ, encoding="utf-8")
    config = _config(relativity="none", main_basisset="6-31G*")
    read_and_modify_file_OCCUPIER(0, "input.inp", 0, 1, "", ["Pd"], "def2-TZVP", "6-31G*",
                                  config, "", work_dir=stage)
    text = (stage / "input.inp").read_text(encoding="utf-8")
    assert text.startswith("! PBE0 6-31G*"), text
    pd_line = next(ln for ln in text.splitlines() if ln.startswith("Pd "))
    assert pd_line.endswith('NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'), pd_line


def test_the_opi_occupier_atom_tags_carry_the_ecp_without_opi():
    from delfin.tools.occupier_opi import _atom_appends, _metal_and_first_sphere

    atoms = [("Pd", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 1.55)), ("H", (0.0, 0.0, -1.55))]
    for config, expected in (
        (_config(relativity="none", main_basisset="6-31G*"),
         'NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'),
        # under ZORA no ECP (the metal basis this writer passes explicitly
        # is the pre-existing ZORA + def2 case, not changed here)
        (_config(), 'NewGTO "def2-TZVP" end'),
    ):
        main, metal, _rel, _aux = utils.resolve_level_of_theory(
            ["Pd"], config, config.get("main_basisset"), config.get("metal_basisset"))
        newgto = _metal_and_first_sphere(atoms, ["Pd"], metal, False, 1.2, None)
        assert _atom_appends(atoms, newgto, ["Pd"], config) == [expected, None, None]


def test_the_opi_parity_normalisers_see_the_ecp():
    from delfin.tools.esd_opi import _normalise_basis_block
    from delfin.tools.occupier_opi import normalise_inp

    with_ecp = _normalise_basis_block(['NewGTO Pd "def2-TZVP" end', 'NewECP Pd "def2-ECP" end'])
    assert with_ecp == {"Pd": "def2-tzvp", "Pd:ecp": "def2-ecp"}
    assert with_ecp != _normalise_basis_block(['NewGTO Pd "def2-TZVP" end'])
    inp = ("! PBE0 6-31G* D4\n* xyz 0 1\n"
           'Pd 0.0 0.0 0.0   NewGTO "def2-TZVP" end   NewECP "def2-ECP" end\nH 0.0 0.0 1.55\n*\n')
    coords = normalise_inp(inp)["coords"]
    assert coords[0][2] == "def2-TZVP + NewECP def2-ECP", coords
    assert normalise_inp(inp.replace('   NewECP "def2-ECP" end', ""))["coords"][0][2] == "def2-TZVP"


# ---- round 2: writers outside the CONTROL policy -----------------------------

def _co2_lines(keywords, metal_basis):
    from ase import Atoms

    from delfin.co2.CO2_Coordinator6 import _format_geometry_lines

    atoms = Atoms("PdH2", positions=[(0, 0, 0), (0, 0, 1.55), (0, 0, -1.55)])
    return _format_geometry_lines(atoms, keywords, metal_basis, {}, None)


@pytest.mark.parametrize("main", ["6-31G*", "pcseg-1"])
def test_the_co2_coordinator_writes_the_ecp_under_a_main_basis_without_one(main):
    lines = _co2_lines(f"PBE0 {main} D4 RIJCOSX def2/J", "def2-TZVP")
    assert lines[0].rstrip().endswith('NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'), lines
    assert "NewECP" not in "".join(lines[1:])


@pytest.mark.parametrize("keywords, metal_basis", [
    ("PBE0 def2-SVP D4 RIJCOSX def2/J", "def2-TZVP"),       # the ECP comes with def2-SVP
    ("PBE0 ma-def2-SVP D4 RIJCOSX def2/J", "def2-TZVP"),
    ("PBE0 ZORA ZORA-def2-SVP D4 RIJCOSX SARC/J", "SARC-ZORA-TZVP"),
    ("PBE0 6-31G* D4 RIJCOSX def2/J", "LANL2DZ"),            # not def2: the user's own
    ("r2SCAN-3c CPCM(water) SP", "def2-TZVP"),               # 3c: def2-mTZVPP with its ECP
    ("B97-3c SP", "def2-TZVP"),
])
def test_the_co2_coordinator_lines_are_as_before_otherwise(keywords, metal_basis):
    lines = _co2_lines(keywords, metal_basis)
    assert lines[0] == f'Pd      0.00000000     0.00000000     0.00000000   NewGTO "{metal_basis}" end\n'


def test_the_agent_orca_step_writes_the_ecp_in_its_basis_block():
    from delfin.tools.adapters.orca import _build_full_orca_input

    def _block(bang, basis):
        text = _build_full_orca_input(bang, 0, 1, 4, 1000, "Pd 0 0 0\nH 0 0 1.55\nH 0 0 -1.55\n",
                                      metal_basis={"Pd": basis})
        return text[text.index("%basis"):text.index("end\nend") + 8]

    assert _block("! PBE0 6-31G* SP", "def2-TZVP") == (
        '%basis\n  NewGTO Pd "def2-TZVP" end\n  NewECP Pd "def2-ECP" end\nend\n')
    assert "NewECP" not in _block("! PBE0 def2-SVP SP", "def2-TZVP")
    assert "NewECP" not in _block("! PBE0 6-31G* SP", "LANL2DZ")
    assert "NewECP" not in _block("! PBE0 ZORA 6-31G* SP", "def2-TZVP")


# ---- round 2: an override that sets a Hamiltonian keeps the switch off ------

def _control_with(tmp_path: Path, extra: str, values=()) -> Path:
    from delfin.config import set_control_value
    from delfin.define import TEMPLATE

    text = TEMPLATE
    for key, value in (("SMILES", "[Pt+2]"), ("charge", "2"), ("relativity", "none"),
                       ("method", "classic"), ("solvent", "water"), *values):
        text = set_control_value(text, key, value)
    (tmp_path / "CONTROL.txt").write_text(text.rstrip() + "\n" + extra, encoding="utf-8")
    return tmp_path / "CONTROL.txt"


def _two_jobs_with_overrides(tmp_path: Path, extra: str, caplog, values=()):
    """initial.inp and red_step_1.inp as the relativity=none switch writes them,
    then the CONTROL's keyword: overrides merged the way a run merges them."""
    from delfin.config import read_control_file
    from delfin.orca import _apply_control_overrides_to_input

    control = _control_with(tmp_path, extra, values)
    config = {**read_control_file(str(control)), "PAL": 4, "maxcore": 1000}
    texts = {}
    for stem in ("initial", "red_step_1"):
        job = tmp_path / stem
        job.mkdir()
        written = _write_opt_input(job, PT_COMPLEX, ["Pt"], config)
        inp = tmp_path / f"{stem}.inp"
        inp.write_text(written, encoding="utf-8")
        with caplog.at_level(logging.WARNING):
            _apply_control_overrides_to_input(inp, tmp_path)
        texts[stem] = inp.read_text(encoding="utf-8")
    return config, texts


@pytest.mark.parametrize("override", ["keyword:initial=ZORA", "keyword:initial=[ZORA]"])
def test_a_hamiltonian_override_gives_only_its_job_the_relativistic_bases(tmp_path, caplog, override):
    config, texts = _two_jobs_with_overrides(tmp_path, override + "\n", caplog)
    # the switch stays on for the run: the note is there, the policy is def2
    assert utils.resolve_level_of_theory(["Pt"], config) == ("def2-SVP", "def2-TZVP", "", "def2/J")
    assert utils.relativity_basis_note(["Pt"], config)
    initial = texts["initial"]
    bang = initial.splitlines()[0]
    assert "ZORA" in bang.split() and "ZORA-def2-SVP" in bang and "SARC/J" in bang, bang
    assert "def2-ECP" not in initial and "def2/J" not in initial
    assert next(ln for ln in initial.splitlines() if ln.startswith("Pt ")).endswith(
        'NewGTO "SARC-ZORA-TZVP" end')
    other = texts["red_step_1"]
    assert other.splitlines()[0].startswith("! PBE0 def2-SVP D4 RIJCOSX def2/J"), other
    assert next(ln for ln in other.splitlines() if ln.startswith("Pt ")).endswith(
        'NewGTO "def2-TZVP" end   NewECP "def2-ECP" end')
    notes = [r.getMessage() for r in caplog.records if "CONTROL override for initial" in r.getMessage()]
    assert any("sets ZORA" in n and "the other jobs keep" in n for n in notes), notes


@pytest.mark.parametrize("override", [
    "keyword:S1=ZORA",                          # another job: these two keep def2 + ECP
    "keyword:initial=x2c-TZVPall",              # a basis name, not X2C
    "keyword:all=SlowConv",
])
def test_an_override_without_a_hamiltonian_for_the_job_changes_no_bases(tmp_path, caplog, override):
    config, texts = _two_jobs_with_overrides(tmp_path, override + "\n", caplog)
    assert utils.relativity_none_uses_def2_ecp(["Pt"], config)
    assert utils.relativity_basis_note(["Pt"], config)
    for stem, text in texts.items():
        pt_line = next(ln for ln in text.splitlines() if ln.startswith("Pt "))
        assert pt_line.endswith('NewGTO "def2-TZVP" end   NewECP "def2-ECP" end'), (stem, pt_line)
        assert not utils.hamiltonian_on_bang_lines(text), (stem, text.splitlines()[0])
    assert not any("sets " in r.getMessage() and "relativity=none" in r.getMessage()
                   for r in caplog.records)


def test_a_comment_in_the_control_does_not_switch_the_run(tmp_path, caplog):
    # The CONTROL value is no longer read for a Hamiltonian at all; what a job
    # gets follows its own merged input. (The merge writes a comment's words
    # onto the "!" line -- a pre-existing override-parser matter -- so there
    # "initial" really carries DKH and is given the DKH bases; the other job
    # keeps def2 + ECP.)
    config, texts = _two_jobs_with_overrides(tmp_path, "keyword:initial=TightSCF  # no DKH here\n", caplog)
    assert utils.relativity_none_uses_def2_ecp(["Pt"], config)
    assert utils.relativity_basis_note(["Pt"], config)
    other = texts["red_step_1"]
    assert next(ln for ln in other.splitlines() if ln.startswith("Pt ")).endswith(
        'NewGTO "def2-TZVP" end   NewECP "def2-ECP" end')
    assert "def2-ECP" not in texts["initial"] or not utils.hamiltonian_on_bang_lines(texts["initial"])


def test_the_hamiltonian_is_read_as_a_whole_word_before_a_comment():
    assert utils.hamiltonian_on_bang_lines("! PBE0 x2c-TZVPall x2c/J\n") == ""
    assert utils.hamiltonian_on_bang_lines("! PBE0 def2-SVP TightSCF  # no DKH here\n") == ""
    assert utils.hamiltonian_on_bang_lines("! PBE0 def2-SVP\n! dkh2\n") == "DKH2"
    assert utils.hamiltonian_on_bang_lines("* xyz 0 1\nZORA 0 0 0\n") == ""


def test_the_override_swap_covers_a_basis_block_and_leaves_no_ecp():
    config = _config(relativity="none")
    before = ('! PBE0 def2-SVP D4 RIJCOSX def2/J\n%basis\n  NewGTO Pt "def2-TZVP" end\n'
              '  NewECP Pt "def2-ECP" end\nend\n* xyzfile 2 1 S0.xyz\n')
    after = before.replace("def2/J\n", "def2/J X2C\n", 1)
    text, note = utils.bases_for_a_hamiltonian_override(before, after, config)
    assert text == ('! PBE0 x2c-SVPall D4 RIJCOSX x2c/J X2C\n%basis\n'
                    '  NewGTO Pt "x2c-TZVPall" end\nend\n* xyzfile 2 1 S0.xyz\n'), text
    assert note and "sets X2C" in note
    # a job that had its Hamiltonian already, or none now, is left alone
    assert utils.bases_for_a_hamiltonian_override(after, after, config) == (after, None)
    assert utils.bases_for_a_hamiltonian_override(before, before, config) == (before, None)


# ---- round 2: reading inputs that are not the plain opt input ---------------

def test_the_input_reader_names_only_orbital_bases_and_reads_the_first_job():
    composite = utils.level_of_theory_from_inp(
        "! r2SCAN-3c CPCM(water) OPT FREQ\n* xyz 0 1\nPt 0 0 0\n*\n", ["Pt"])
    assert composite == {"rel_token": "", "main": "", "aux": "", "metal": ""}
    block = utils.level_of_theory_from_inp(
        '! PBE0 ZORA ZORA-def2-SVP D4 RIJCOSX SARC/J\n%basis\n  NewGTO Pt "SARC-ZORA-TZVP" end\n'
        "end\n* xyzfile 0 1 S0.xyz\n", ["Pt"])
    assert block["metal"] == "SARC-ZORA-TZVP" and block["rel_token"] == "ZORA"
    second_bang = utils.level_of_theory_from_inp(
        "! PBE0 ZORA-def2-SVP D4 RIJCOSX SARC/J OPT\n! ZORA\n* xyz 0 1\nPt 0 0 0\n*\n", ["Pt"])
    assert second_bang["rel_token"] == "ZORA"
    two_jobs = utils.level_of_theory_from_inp(
        '! PBE0 def2-SVP D4 OPT\n* xyz 0 1\nPt 0 0 0   NewGTO "def2-TZVP" end\n*\n$new_job\n'
        '! PBE0 ZORA ZORA-def2-TZVP SARC/J\n* xyz 0 1\nPt 0 0 0   NewGTO "SARC-ZORA-QZVPP" end\n*\n',
        ["Pt"])
    assert two_jobs == {"rel_token": "", "main": "def2-SVP", "aux": "", "metal": "def2-TZVP"}


ZORA_CONTROL = ("NAME=pt\nSMILES=[Pt+2]\nrelativity=ZORA\nmain_basisset=def2-SVP\n"
                "main_basisset_rel=ZORA-def2-SVP\nmetal_basisset=def2-TZVP\n"
                "metal_basisset_rel=SARC-ZORA-TZVP\n")


def test_the_index_keeps_the_policy_for_a_composite_and_a_block_metal(tmp_path):
    from delfin.doc_server.calc_indexer import _extract_from_control_txt

    composite, block = tmp_path / "composite", tmp_path / "block"
    composite.mkdir()
    block.mkdir()
    (composite / "initial.inp").write_text("! r2SCAN-3c CPCM(water) OPT FREQ\n* xyz 0 1\nPt 0 0 0\n*\n",
                                           encoding="utf-8")
    (block / "S0.inp").write_text('! PBE0 ZORA ZORA-def2-SVP D4 RIJCOSX SARC/J\n%basis\n'
                                  '  NewGTO Pt "SARC-ZORA-TZVP" end\nend\n* xyzfile 0 1 S0.xyz\n',
                                  encoding="utf-8")
    for folder in (composite, block):
        rec = _extract_from_control_txt(ZORA_CONTROL, folder)
        assert (rec["basis_set"], rec["metal_basis"], rec["relativity"]) == (
            "ZORA-def2-SVP", "SARC-ZORA-TZVP", "ZORA"), (folder.name, rec)


def test_a_report_of_a_composite_run_keeps_the_derived_method(tmp_path):
    with_inp, without = tmp_path / "with", tmp_path / "without"
    with_inp.mkdir()
    without.mkdir()
    (with_inp / "initial.inp").write_text("! r2SCAN-3c CPCM(water) OPT FREQ\n* xyz 0 1\nPt 0 0 0\n*\n",
                                          encoding="utf-8")
    strip = lambda text: [ln for ln in text.splitlines() if not ln.startswith("TOTAL RUN TIME")]  # noqa: E731
    assert strip(_delfin_report(with_inp, _config())) == strip(_delfin_report(without, _config()))


# OPI's classes, as far as the ESD helpers use them: enough to read what
# they would hand OPI, where OPI is not installed.
_FAKE_OPI = {
    "Atom": lambda sym, coordinates, append_str: (sym, coordinates, append_str),
    "BlockBasis": lambda **fields: fields,
    "NewBasis": lambda element, basis: (element, basis),
    "make_keyword": str,   # delfin.opi_compat.make_keyword (OPI 3.0)
}


def test_the_opi_esd_atoms_and_basis_blocks_carry_the_ecp(tmp_path):
    from delfin.tools.esd_opi import _inline_atoms, _new_basis_block

    (tmp_path / "S0.xyz").write_text(PD_H2_XYZ, encoding="utf-8")
    none = _config(relativity="none", main_basisset="6-31G*")
    atoms = _inline_atoms(_FAKE_OPI, tmp_path, "S0.xyz", ["Pd"], "def2-TZVP", none)
    assert atoms[0][2] == 'NewGTO "def2-TZVP" end   NewECP "def2-ECP" end', atoms
    assert atoms[1][2] is None
    assert _new_basis_block(_FAKE_OPI, ["Pd"], "def2-TZVP", none) == [
        {"newgto": ("Pd", "def2-TZVP"), "newecp": ("Pd", "def2-ECP")}]
    assert _new_basis_block(_FAKE_OPI, ["Pd"], "SARC-ZORA-TZVP", _config()) == [
        {"newgto": ("Pd", "SARC-ZORA-TZVP")}]


# ---- round 4: a Hamiltonian set in a % block, the note, an empty *_rel key ---

@pytest.mark.parametrize("job, expected", [
    ("! PBE0 def2-SVP\n%rel method DKH end\n", "DKH"),
    ("! PBE0 def2-SVP\n%rel\n  method X2C   # the exact two-component one\nend\n", "X2C"),
    ("! PBE0 def2-SVP\n%method Relativity DKH2 end\n", "DKH2"),
    ("! PBE0 def2-SVP\n%method\n  RunTyp Opt\n  Relativity ZORA\nend\n", "ZORA"),
    ("! PBE0 def2-SVP\n%method\n  RunTyp Opt\nend\n", ""),               # no Relativity
    ("! PBE0 def2-SVP\n%method\n  # Relativity DKH\nend\n", ""),          # a comment
    ("! PBE0 def2-SVP\n%scf method DKH end\n", ""),                      # not %rel
    ("! PBE0 def2-SVP\n%rel method = DKH end\n", "DKH"),
    ("! PBE0 def2-SVP\n%rel method=X2C end\n", "X2C"),
    ('! PBE0 def2-SVP\n%rel method "DKH" end\n', "DKH"),
    ("! PBE0 def2-SVP\n%method\n  Relativity=DKH2\nend\n", "DKH2"),
])
def test_a_hamiltonian_in_a_percent_block_is_read(job, expected):
    assert utils.hamiltonian_of_job(job) == expected


@pytest.mark.parametrize("override", [
    'additions:initial=["%rel method DKH end"]',
    'additions:initial=["%method Relativity DKH2 end"]',
    "additions:initial=[\n%rel\n  method DKH\nend\n]",            # over several lines, unquoted
    'additions:initial=["%rel method = DKH end"]',
    'additions:initial=["%rel method=DKH end"]',
    'additions:initial=["%method Relativity=DKH2 end"]',
])
def test_a_hamiltonian_override_in_a_block_switches_its_job(tmp_path, caplog, override):
    _config, texts = _two_jobs_with_overrides(tmp_path, override + "\n", caplog)
    initial = texts["initial"]
    assert utils.hamiltonian_of_job(initial) in ("DKH", "DKH2"), initial
    assert "def2-ECP" not in initial and "def2/J" not in initial, initial
    # the DKH job takes the DKH bases of the template's *_rel keys (decision 1)
    assert next(ln for ln in initial.splitlines() if ln.startswith("Pt ")).endswith(
        'NewGTO "SARC-DKH-TZVP" end')
    assert 'NewECP "def2-ECP" end' in texts["red_step_1"]
    assert any("CONTROL override for initial" in r.getMessage() for r in caplog.records)


def test_a_percent_method_block_without_relativity_changes_nothing(tmp_path, caplog):
    _config, texts = _two_jobs_with_overrides(
        tmp_path, 'additions:initial=["%method FrozenCore FC_NONE end"]\n', caplog)
    assert 'NewGTO "def2-TZVP" end   NewECP "def2-ECP" end' in texts["initial"]
    assert not any("sets " in r.getMessage() for r in caplog.records
                   if "CONTROL override" in r.getMessage())


def test_the_note_says_what_the_job_is_written_with(tmp_path, caplog):
    _config, texts = _two_jobs_with_overrides(tmp_path, "keyword:initial=[def2-TZVP ZORA]\n", caplog)
    bang = texts["initial"].splitlines()[0]
    assert "def2-TZVP" in bang.split() and "ZORA" in bang.split(), bang
    note = next(r.getMessage() for r in caplog.records if "CONTROL override for initial" in r.getMessage()
                and "sets ZORA" in r.getMessage())
    assert "written with def2-TZVP, SARC-ZORA-TZVP on Pt and SARC/J" in note, note
    assert "ZORA-def2-SVP" not in note


def test_an_empty_metal_rel_basis_writes_no_none(tmp_path, caplog):
    _config, texts = _two_jobs_with_overrides(tmp_path, "keyword:initial=ZORA\n", caplog,
                                              values=(("metal_basisset_rel", ""),))
    initial = texts["initial"]
    assert "None" not in initial and "def2-ECP" not in initial, initial
    assert next(ln for ln in initial.splitlines() if ln.startswith("Pt ")).rstrip() == \
        "Pt 0.000000 0.000000 0.000000"
    note = next(r.getMessage() for r in caplog.records if "CONTROL override for initial" in r.getMessage()
                and "sets ZORA" in r.getMessage())
    assert "metal_basisset_rel is empty" in note, note


def test_the_submit_hints_name_a_hamiltonian_override_under_none(tmp_path):
    from delfin.config import get_orca_override_hints

    for extra, expected in (("keyword:initial=ZORA\n", True),
                            ('additions:S1=["%rel method DKH end"]\n', True),
                            ("keyword:all=SlowConv\n", False),
                            ("keyword:initial=x2c-TZVPall\n", False)):
        text = _control_with(tmp_path, extra).read_text(encoding="utf-8")
        hints = [h for h in get_orca_override_hints(text) if "while relativity=none" in h]
        assert bool(hints) is expected, (extra, hints)
    zora = _control_with(tmp_path, "keyword:initial=ZORA\n", (("relativity", "ZORA"),))
    assert not [h for h in get_orca_override_hints(zora.read_text(encoding="utf-8"))
                if "while relativity=none" in h]


def test_the_submit_hint_skips_a_keyword_for_all_or_a_pattern(tmp_path):
    from delfin.config import get_orca_override_hints

    # merge_keywords adds no relativity keyword to all or a pattern
    for extra, expected in (("keyword:all=ZORA\n", False),
                            ("keyword:S*=X2C\n", False),
                            ("keyword:red_step_?=DKH\n", False),
                            ("keyword:S1=ZORA\n", True),
                            ('additions:all=["%rel method DKH end"]\n', True)):
        text = _control_with(tmp_path, extra).read_text(encoding="utf-8")
        hints = [h for h in get_orca_override_hints(text) if "while relativity=none" in h]
        assert bool(hints) is expected, (extra, hints)


# ---- combined branch: the CO2 coordinator under relativity=none ------------

@pytest.mark.parametrize("relativity", ["none", "None", "no", "off", "false", ""])
def test_the_co2_keywords_carry_no_word_that_is_no_hamiltonian(relativity):
    # ORCA 6.1.1 stops on "! ... none": UNRECOGNIZED OR DUPLICATED KEYWORD(S)
    from delfin.co2.CO2_Coordinator6 import build_orca_keywords

    words = build_orca_keywords({"functional": "PBE0", "main_basisset": "def2-SVP",
                                 "relativity": relativity}, "SP").split()
    assert words == ["PBE0", "def2-SVP", "def2/J", "D4", "SP"], words


@pytest.mark.parametrize("relativity", ["ZORA", "X2C", "DKH", "DKH2", "zora"])
def test_the_co2_keywords_keep_a_hamiltonian_as_written(relativity):
    from delfin.co2.CO2_Coordinator6 import build_orca_keywords

    words = build_orca_keywords({"functional": "PBE0", "relativity": relativity}, "SP").split()
    assert relativity in words, words


def _co2_bases_for(relativity, main, metal, aux, symbol="Pd"):
    from delfin.co2.CO2_Coordinator6 import _def2_bases_without_a_hamiltonian

    args = {"functional": "PBE0", "main_basisset": main, "metal_basisset": metal, "aux_jk": aux}
    if relativity is not None:
        args["relativity"] = relativity
    metal_basis = _def2_bases_without_a_hamiltonian(args, symbol, metal)
    return args["main_basisset"], metal_basis, args["aux_jk"]


@pytest.mark.parametrize("relativity", ["none", None])   # None: no relativity line
def test_the_co2_run_on_pd_without_a_hamiltonian_takes_def2_like_classic(relativity):
    # the ZORA bases without their Hamiltonian give way to classic's def2 choice
    assert _co2_bases_for(relativity, "ZORA-def2-SVP", "SARC-ZORA-TZVP", "SARC/J") == \
        ("def2-SVP", "def2-TZVP", "def2/J")
    # a basis that is no relativistic contraction is kept as given
    assert _co2_bases_for(relativity, "6-31G*", "def2-TZVP", "def2/J") == ("6-31G*", "def2-TZVP", "def2/J")
    assert _co2_bases_for(relativity, "", "def2-TZVP", "def2/J") == ("", "def2-TZVP", "def2/J")
    # classic writes the same bases for this CONTROL
    config = _config(relativity="none", main_basisset="ZORA-def2-SVP",
                     metal_basisset="SARC-ZORA-TZVP", aux_jk="SARC/J")
    main, metal, _rel, aux = utils.resolve_level_of_theory(["Pd"], config)
    assert (main, metal, aux) == ("def2-SVP", "def2-TZVP", "def2/J")


@pytest.mark.parametrize("relativity, symbol", [("ZORA", "Pd"), ("IORA", "Pd"), ("none", "Cu")])
def test_the_co2_bases_stay_with_a_hamiltonian_or_a_3d_metal(relativity, symbol):
    assert _co2_bases_for(relativity, "ZORA-def2-SVP", "SARC-ZORA-TZVP", "SARC/J", symbol) == \
        ("ZORA-def2-SVP", "SARC-ZORA-TZVP", "SARC/J")


def test_the_co2_main_run_takes_the_def2_bases_before_its_keywords():
    import inspect

    from delfin.co2 import CO2_Coordinator6 as co2

    src = inspect.getsource(co2.main)
    swap = src.index("_def2_bases_without_a_hamiltonian(args, metal_symbol, metal_basis)")
    assert swap < src.index("build_orca_keywords(args")


def test_the_co2_sp_input_on_pd_under_none_is_def2_with_the_ecp(tmp_path):
    from ase import Atoms

    from delfin.co2 import CO2_Coordinator6 as co2

    for main, ecp_line in (("ZORA-def2-SVP", False), ("6-31G*", True)):
        args = {"functional": "PBE0", "main_basisset": main, "metal_basisset": "SARC-ZORA-TZVP",
                "aux_jk": "SARC/J", "relativity": "none", "disp_corr": "D4", "ri_jkx": "RIJCOSX"}
        metal_basis = co2._def2_bases_without_a_hamiltonian(args, "Pd", args["metal_basisset"])
        keywords = co2.build_orca_keywords(args, "SP")
        atoms = Atoms("PdH2", positions=[(0, 0, 0), (0, 0, 1.55), (0, 0, -1.55)])
        out = tmp_path / main.replace("*", "s")
        out.mkdir()
        co2.write_orca_sp_input(atoms, str(out / "g.xyz"), str(out), orca_keywords=keywords,
                                charge=0, multiplicity=1, PAL=1, maxcore=1000, tag="sp",
                                metal_symbol="Pd", metal_basis=metal_basis, control_args=args)
        text = (out / "sp.inp").read_text(encoding="utf-8")
        bang = text.splitlines()[0].split()
        assert "none" not in bang and not any(t in text for t in ("ZORA", "SARC")), text
        pd_line = next(ln for ln in text.splitlines() if ln.startswith("Pd "))
        # a def2 main basis brings the def2-ECP itself; 6-31G* needs it written
        assert ('NewECP "def2-ECP" end' in pd_line) is ecp_line, pd_line
        assert 'NewGTO "def2-TZVP" end' in pd_line, pd_line
