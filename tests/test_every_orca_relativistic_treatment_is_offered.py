"""DELFIN offers every scalar-relativistic treatment ORCA 6.1.1 has, and refuses what ORCA stops on.

One table (delfin/common/relativity_table.py) holds the Hamiltonians, their
keywords and basis families, the refused values with their reasons, the
spin-orbit operators and the bases a CONTROL left at the template get under
DKH and X2C (user decision 1, 2026-12-26). The values ZORA and none write
what they wrote before (tests/test_relativity_inputs_match_the_golden_bytes.py);
here the new values, the new keys and every refusal are checked with the
exact text a person sees.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin import utils
from delfin.common import relativity_table as rt
from delfin.common.control_validator import validate_control_config
from tests.support import relativity_golden as rg


def _config(relativity: str, **values) -> dict:
    config = rg.control(relativity)
    config.update(values)
    return config


def _bang(text: str) -> list:
    return next(ln for ln in text.splitlines() if ln.startswith("!")).split()


def _in_dir(work: Path, writer: str, system: str, config: dict) -> dict:
    work.mkdir(parents=True, exist_ok=True)
    here = os.getcwd()
    os.chdir(work)
    try:
        return rg.WRITERS[writer](work, system, config)
    finally:
        os.chdir(here)


def _classic_opt(tmp_path: Path, system: str, config: dict) -> str:
    return _in_dir(tmp_path, "classic_opt", system, config)["opt.inp"]


def _metal_tags(text: str) -> dict:
    tags = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) > 4 and parts[4] == "NewGTO":
            tags[parts[0]] = parts[5].strip('"')
    return tags


def _validate(**values):
    """validate_control_config on the template with ``values``; (validated, error text)."""
    config = rg.control(values.pop("relativity", "ZORA"))
    # the template as validated holds the OCCUPIER sequences in their
    # parsed form, which a second validation does not take again
    for key in ("even_seq", "odd_seq"):
        config.pop(key, None)
    config.update(values)
    try:
        return validate_control_config(dict(config)), ""
    except ValueError as exc:
        return None, str(exc)


# ---- the table -----------------------------------------------------------------

def test_the_table_holds_every_hamiltonian_orca_runs():
    assert set(rt.HAMILTONIANS) == {"ZORA", "IORA", "DKH", "DKH2", "DKH1", "X2C", "DLU-X2C"}
    families = {value: h.family for value, h in rt.HAMILTONIANS.items()}
    assert families == {"ZORA": "ZORA", "IORA": "ZORA", "DKH": "DKH", "DKH2": "DKH",
                        "DKH1": "DKH", "X2C": "X2C", "DLU-X2C": "X2C"}
    # DKH2 writes DKH, as DELFIN always did
    assert rt.HAMILTONIANS["DKH2"].keyword == "DKH"
    assert all(h.probes for h in rt.HAMILTONIANS.values())
    # ORCA stops with the one-centre approximation under X2C (probes A09, A31)
    assert {v for v, h in rt.HAMILTONIANS.items() if not h.one_center_ok} == {"X2C", "DLU-X2C"}


def test_the_hamiltonian_lists_elsewhere_are_views_of_the_table():
    from delfin.common import control_validator, orca_input
    from delfin.tools import _science, science_gate

    keywords = {kw.lower() for kw in rt.HAMILTONIAN_KEYWORDS}
    assert control_validator._RELATIVITY_VALUES == set(rt.HAMILTONIANS)
    assert orca_input._FAMILIES["relativity"] == keywords
    assert _science._RELATIVISTIC == keywords
    assert science_gate._REL_WORDS == keywords
    assert utils._REL_HAMILTONIAN_TOKENS == rt.HAMILTONIAN_KEYWORDS
    assert set(utils._HAMILTONIAN_RELATIVITY) == rt.HAMILTONIAN_KEYWORDS


@pytest.mark.parametrize("value, stored", [
    ("zora", "ZORA"), ("IORA", "IORA"), ("dkh", "DKH"), ("DKH2", "DKH2"), ("dkh1", "DKH1"),
    ("x2c", "X2C"), ("dlu-x2c", "DLU-X2C"), ("none", "none"), ("No", "none"), ("", "none"),
])
def test_every_value_is_accepted_and_stored_canonically(value, stored):
    validated, error = _validate(relativity=value)
    assert error == ""
    assert validated["relativity"] == stored


@pytest.mark.parametrize("value, reason", [
    ("IORAMM", "IORAmm is not documented in the ORCA 6.1 manual: the keyword is unknown to "
               "ORCA and only an undocumented %rel setting runs it, so DELFIN does not offer "
               "it; use IORA."),
    ("DKH3", "ORCA implements DKH to second order only (DKH3 bases exist, the Hamiltonian "
             "does not)."),
    ("ZORA/RI", "This legacy RI variant was removed from ORCA 6; use ZORA or IORA."),
    ("NESC", "NESC is not part of ORCA 6 (it stops inside the relativistic module)."),
    ("RESC", "RESC is not part of ORCA 6."),
    ("SOMETHING", "not a relativistic Hamiltonian ORCA knows."),
])
def test_a_value_orca_does_not_run_is_refused_with_its_reason(value, reason):
    _validated, error = _validate(relativity=value)
    assert (f"relativity={value}: ORCA 6.1.1 offers none, ZORA, IORA, DKH (= DKH2), DKH1, "
            f"X2C and DLU-X2C. {reason}") in error


# ---- the "!" line and the bases of the new values --------------------------------

@pytest.mark.parametrize("relativity, keyword, main, metal, aux", [
    ("IORA", "IORA", "ZORA-def2-SVP", "SARC-ZORA-TZVP", "SARC/J"),
    ("DKH1", "DKH1", "DKH-def2-SVP", "SARC-DKH-TZVP", "SARC/J"),
    ("DLU-X2C", "DLU-X2C", "x2c-SVPall", "x2c-TZVPall", "x2c/J"),
    ("X2C", "X2C", "x2c-SVPall", "x2c-TZVPall", "x2c/J"),
    ("DKH", "DKH", "DKH-def2-SVP", "SARC-DKH-TZVP", "SARC/J"),
    ("DKH2", "DKH", "DKH-def2-SVP", "SARC-DKH-TZVP", "SARC/J"),
    ("ZORA", "ZORA", "ZORA-def2-SVP", "SARC-ZORA-TZVP", "SARC/J"),
])
def test_each_hamiltonian_writes_its_keyword_once_and_bases_of_its_family(
        tmp_path, relativity, keyword, main, metal, aux):
    text = _classic_opt(tmp_path, "Ru", _config(relativity))
    bang = _bang(text)
    assert [w for w in bang if w.upper() in rt.HAMILTONIAN_KEYWORDS] == [keyword]
    assert main in bang and aux in bang
    assert _metal_tags(text) == {"Ru": metal}
    assert "NewECP" not in text


@pytest.mark.parametrize("relativity, sarc, fe_basis", [
    ("IORA", "SARC-ZORA-TZVP", "ZORA-def2-TZVP"),
    ("DKH1", "SARC-DKH-TZVP", "DKH-def2-TZVP"),
    ("DLU-X2C", "SARC-ZORA-TZVP", "x2c-TZVPall"),
])
def test_a_3d_metal_next_to_a_4d_one_gets_its_family_basis(relativity, sarc, fe_basis):
    config = _config(relativity, metal_basisset_rel=sarc, relativity_basis="as_given")
    assert utils.metal_basis_for_element("Fe", sarc, ["Fe", "Ru"], config) == fe_basis


@pytest.mark.parametrize("level, x2c", [("def2-SVP", "x2c-SVPall"), ("def2-TZVP", "x2c-TZVPall"),
                                        ("def2-TZVPP", "x2c-TZVPPall"),
                                        ("def2-QZVPP", "x2c-QZVPPall")])
def test_under_x2c_a_light_metal_keeps_the_metal_basis_level(level, x2c):
    config = _config("X2C", metal_basisset=level, relativity_basis="as_given")
    assert utils.metal_basis_for_element("Fe", "SARC-ZORA-TZVP", ["Fe", "Ru"], config) == x2c


@pytest.mark.parametrize("basis", ["SARC2-ZORA-QZVP", "SARC2-DKH-QZVP", "SARC2-DKH-QZV"])
def test_sarc2_stays_on_the_lanthanides_and_a_4d_metal_gets_the_tzvp_set(basis):
    config = _config("DKH" if "DKH" in basis else "ZORA")
    assert utils.metal_basis_for_element("Gd", basis, ["Gd", "Ru"], config) == basis
    expected = "SARC-DKH-TZVP" if "DKH" in basis else "SARC-ZORA-TZVP"
    assert utils.metal_basis_for_element("Ru", basis, ["Gd", "Ru"], config) == expected


# ---- user decision 1: bases left at the template follow the Hamiltonian ---------

def test_a_basis_the_person_set_is_kept_and_named_in_a_warning(tmp_path, caplog):
    config = _config("X2C", main_basisset_rel="ZORA-def2-TZVP")
    text = _classic_opt(tmp_path, "Ru", config)
    assert "ZORA-def2-TZVP" in _bang(text)
    assert _metal_tags(text) == {"Ru": "x2c-TZVPall"}   # the metal was left at the template
    _validated, error = _validate(relativity="X2C", main_basisset_rel="ZORA-def2-TZVP")
    assert error == ""
    assert ("main_basisset_rel=ZORA-def2-TZVP is contracted for ZORA, the job runs X2C: "
            "absolute energies shift by Eh, relative ones are not guaranteed. It is kept "
            "because CONTROL sets it (relativity_basis=auto replaces only the template's "
            "ZORA bases); the X2C basis is x2c-SVPall.") in caplog.text


def test_as_given_says_that_it_kept_the_template_bases(caplog):
    # user decision 9: the warning names the key that kept them, not "you set this"
    _validated, error = _validate(relativity="X2C", relativity_basis="as_given")
    assert error == ""
    assert ("metal_basisset_rel=SARC-ZORA-TZVP is contracted for ZORA, the job runs X2C: "
            "absolute energies shift by Eh, relative ones are not guaranteed. It is kept "
            "because relativity_basis=as_given; relativity_basis=auto would write "
            "x2c-TZVPall.") in caplog.text
    assert "because CONTROL sets it" not in caplog.text


def test_as_given_keeps_the_template_bases_under_x2c(tmp_path):
    text = _classic_opt(tmp_path, "Ru", _config("X2C", relativity_basis="as_given"))
    assert "ZORA-def2-SVP" in _bang(text) and "SARC/J" in _bang(text)
    assert _metal_tags(text) == {"Ru": "SARC-ZORA-TZVP"}


def test_an_empty_metal_and_aux_rel_key_stay_empty_and_the_main_one_follows():
    config = _config("DKH", main_basisset_rel="", metal_basisset_rel="", aux_jk_rel="")
    assert rt.rel_bases(config) == {"main_basisset_rel": "DKH-def2-SVP",
                                    "metal_basisset_rel": "", "aux_jk_rel": ""}
    zora = _config("ZORA", main_basisset_rel="", metal_basisset_rel="", aux_jk_rel="")
    assert rt.rel_bases(zora)["main_basisset_rel"] == "ZORA-def2-SVP"


def test_zora_and_iora_write_the_rel_keys_exactly_as_given():
    for relativity in ("ZORA", "IORA"):
        config = _config(relativity, main_basisset_rel="zora-def2-svp")
        assert rt.rel_bases(config)["main_basisset_rel"] == "zora-def2-svp"
        assert rt.matched_bases_note(config) is None


def test_the_run_says_which_bases_followed_the_hamiltonian():
    # user decision 9: name the replacement as such, and the way to keep the ZORA bases
    assert rt.matched_bases_note(_config("X2C")) == (
        "relativity=X2C: template ZORA bases replaced by X2C bases (main x2c-SVPall, metal "
        "x2c-TZVPall, aux x2c/J); to keep them set relativity_basis=as_given")
    assert rt.matched_bases_note(_config("DKH1")) == (
        "relativity=DKH1: template ZORA bases replaced by DKH bases (main DKH-def2-SVP, "
        "metal SARC-DKH-TZVP); to keep them set relativity_basis=as_given")


def test_the_replacement_is_logged_as_a_warning(tmp_path, caplog):
    import logging

    utils._RELATIVITY_NOTES_LOGGED.clear()
    with caplog.at_level(logging.WARNING):
        _classic_opt(tmp_path, "Ru", _config("X2C"))
    assert any(r.levelno == logging.WARNING and "template ZORA bases replaced by X2C bases"
               in r.getMessage() for r in caplog.records)


def test_a_per_job_hamiltonian_override_takes_the_bases_of_its_family():
    before = ("! PBE0 def2-SVP D4 RIJCOSX def2/J OPT\n* xyz 0 1\n"
              'Pd 0.0 0.0 0.0   NewGTO "def2-TZVP" end   NewECP "def2-ECP" end\n'
              "H 0.0 0.0 1.5\n*\n")
    after = before.replace("! PBE0", "! PBE0 X2C", 1)
    text, note = utils.bases_for_a_hamiltonian_override(before, after, _config("none"))
    assert "x2c-SVPall" in _bang(text) and "x2c/J" in _bang(text)
    assert 'NewGTO "x2c-TZVPall" end' in text and "NewECP" not in text
    assert note


# ---- the one-centre approximation -----------------------------------------------

def test_one_centre_on_writes_rel1c_after_the_hamiltonian(tmp_path):
    text = _classic_opt(tmp_path / "on", "Ru", _config("ZORA", relativity_one_center="on"))
    bang = _bang(text)
    assert bang[bang.index("ZORA") + 1] == "Rel1C"
    off = _classic_opt(tmp_path / "off", "Ru", _config("DKH", relativity_one_center="off"))
    assert "RelFull" in _bang(off)
    # nothing without a Hamiltonian, nothing for a 3d-only system
    assert "Rel1C" not in _classic_opt(tmp_path / "none", "Ru",
                                       _config("none", relativity_one_center="on"))
    assert "Rel1C" not in _classic_opt(tmp_path / "fe", "Fe",
                                       _config("ZORA", relativity_one_center="on"))


@pytest.mark.parametrize("relativity", ["X2C", "DLU-X2C"])
def test_one_centre_on_with_x2c_is_refused(relativity):
    _validated, error = _validate(relativity=relativity, relativity_one_center="on")
    assert (f"relativity_one_center=on with {relativity}: ORCA 6.1.1 stops in the property "
            f"integrals (unitary-matrix response is not implemented with the one-centre "
            f"approximation). X2C needs no one-centre approximation: its gradients are "
            f"analytic.") in error


def test_one_centre_off_is_said_to_apply_to_single_points_only(caplog):
    validated, error = _validate(relativity="ZORA", relativity_one_center="off")
    assert error == "" and validated["relativity_one_center"] == "off"
    assert ("relativity_one_center=off: ORCA still uses the one-centre approximation for ZORA "
            "gradients and Hessians (OPT, FREQ); only single points run without it.") in caplog.text


def test_the_new_keys_refuse_values_they_do_not_know():
    for key, value in (("relativity_one_center", "maybe"), ("relativity_basis", "matched"),
                       ("soc_operator", "SOC9")):
        _validated, error = _validate(**{key: value})
        assert f"Invalid value for {key}" in error, (key, error)


def test_dkh1_and_iora_get_a_note(caplog):
    _validate(relativity="DKH1")
    _validate(relativity="IORA")
    assert ("relativity=DKH1: first-order DKH lacks the second-order terms; DKH2 "
            "(relativity=DKH) is the standard.") in caplog.text
    assert ("relativity=IORA: ORCA has no IORA-contracted bases; the ZORA families are "
            "used.") in caplog.text


# ---- spin-orbit coupling ----------------------------------------------------------

@pytest.mark.parametrize("operator", rt.SOC_OPERATORS)
def test_the_soc_operator_is_written_once_on_the_isc_and_phosphorescence_jobs(tmp_path, operator):
    config = _config("ZORA", soc_operator=operator.lower())
    for writer, name in (("esd_isc", "esd_isc.inp"), ("esd_phosp", "esd_phosp.inp")):
        text = _in_dir(tmp_path / writer, writer, "Pt", config)[name]
        assert _bang(text).count(operator) == 1, (writer, _bang(text))
    validated, error = _validate(soc_operator=operator.lower())
    assert error == "" and validated["soc_operator"] == operator


def test_the_opi_isc_writer_writes_the_soc_operator_too(tmp_path):
    pytest.importorskip("opi")
    config = _config("ZORA", soc_operator="veff-soc")
    text = _in_dir(tmp_path, "esd_opi_isc", "Pt", config)["esd_opi_isc.inp"].lower()
    assert text.count("veff-soc") == 1, text
    plain = _in_dir(tmp_path / "plain", "esd_opi_isc", "Pt", _config("ZORA"))["esd_opi_isc.inp"]
    assert "soc" not in "".join(ln for ln in plain.lower().splitlines() if ln.startswith("!"))


def test_amfi_and_a_second_operator_are_refused():
    _validated, error = _validate(soc_operator="AMFI")
    assert "soc_operator=AMFI was removed from ORCA (it stops); use RI-SOMF(1X)." in error
    _validated, error = _validate(soc_operator="VEFF-SOC", phosp_keywords="RI-SOMF(1X)")
    # ORCA does not stop on two: it uses one of them without a word (review probe P5)
    assert ("soc_operator=VEFF-SOC and phosp_keywords=RI-SOMF(1X) both name a spin-orbit "
            "operator; ORCA then uses only one of them and says nothing about the other. "
            "Keep soc_operator and remove RI-SOMF(1X) from phosp_keywords.") in error
    assert "stops on two" not in error


def test_an_operator_without_a_spin_orbit_job_is_said(caplog):
    _validate(soc_operator="VEFF-SOC")
    assert ("soc_operator=VEFF-SOC: it is written on the ESD ISC and phosphorescence jobs "
            "only, and this CONTROL runs neither.") in caplog.text


# ---- the start check on the real system -------------------------------------------

def _golden_system_elements(system: str) -> list:
    return list(dict.fromkeys(ln.split()[0] for ln in rg.SYSTEMS[system][0].splitlines()))


def _findings(system: str, config: dict):
    return rt.system_findings(_golden_system_elements(system), rg.SYSTEMS[system][3], config)


def test_spin_orbit_coupling_with_an_ecp_atom_is_refused_early():
    config = _config("none", ESD_modul="yes", ISCs="S1>T1", emission_rates="")
    errors, _warnings = _findings("Pt", config)
    assert errors == [
        "ESD ISC S1>T1 needs spin-orbit integrals, which ORCA does not have for ECPs; it would "
        "stop (or, with forceecp, drop the spin-orbit coupling of Pt). Pt carries an ECP "
        "(relativity=none with Pt). Choose relativity=ZORA, DKH or X2C so every atom is "
        "all-electron."]
    assert _findings("Pt", _config("ZORA", ESD_modul="yes", ISCs="S1>T1")) == ([], [])


def test_spin_orbit_coupling_on_an_organic_iodide_is_refused_with_a_route_that_works():
    # user decision 10: a metal-free molecule runs relativity=none whatever CONTROL says
    # (an explicit Hamiltonian for it comes with PR 3), so the message names the route
    # that works today -- an all-electron main basis -- and that route clears the refusal
    elements, metals = ["C", "H", "I"], []
    errors, _ = rt.system_findings(elements, metals, _config("none", TDDFT_SOC="true"))
    assert errors == [
        "TDDFT_SOC=true needs spin-orbit integrals, which ORCA does not have for ECPs; it "
        "would stop (or, with forceecp, drop the spin-orbit coupling of I). I carries an ECP "
        "(def2 main basis on I). Give I an all-electron basis: main_basisset=x2c-SVPall with "
        "aux_jk=x2c/J (H-Rn) is the route today; relativity applies only to systems with a "
        "4d/5d/4f/5f metal."]
    assert "Choose relativity" not in errors[0]
    followed = _config("none", TDDFT_SOC="true", main_basisset="x2c-SVPall", aux_jk="x2c/J")
    assert rt.system_findings(elements, metals, followed) == ([], [])
    assert rt.system_findings(elements, metals, _config("none")) == ([], [])


#: hydrogen iodide, the molecule of review probe P7
_HI = ("H    0.000000   0.000000   0.000000\nI    0.000000   0.000000   1.609000", 0, 1, [])


def test_half_of_the_route_is_refused_because_def2_j_is_fitted_for_ecp_cores():
    # review probe P7 (HI, x2c-SVPall, RKS PBE0): -6910.8657 Eh with def2/J against
    # -6728.9541 Eh with x2c/J, 182 Eh of RI-J error, and ORCA only warns
    half = _config("none", TDDFT_SOC="true", main_basisset="x2c-SVPall")
    errors, warnings = rt.system_findings(["H", "I"], [], half)
    assert errors == [
        "aux_jk=def2/J is fitted for ECP cores; with all-electron I (x2c-SVPall) the RI-J "
        "energy is wrong by about 180 Eh (HI, probe P7; ORCA only warns). Use x2c/J or "
        "AutoAux."] and warnings == []
    # the check needs no spin-orbit job and no Hamiltonian
    assert rt.system_findings(["H", "I"], [], _config("none", main_basisset="x2c-SVPall")) \
        == (errors, [])
    assert rt.system_findings(["H", "I"], [], dict(half, aux_jk="AutoAux")) == ([], [])
    # the default none runs carry def2 + ECP and stay silent
    assert rt.system_findings(["H", "I"], [], _config("none")) == ([], [])
    assert _findings("Pt", _config("none")) == ([], [])
    assert _findings("RuI", _config("none")) == ([], [])


def test_the_route_for_an_organic_iodide_runs_end_to_end(tmp_path, monkeypatch):
    monkeypatch.setitem(rg.SYSTEMS, "HI", _HI)
    route = {"main_basisset": "x2c-SVPall", "aux_jk": "x2c/J"}
    validated, error = _validate(relativity="none", ESD_modul="yes", ISCs="S1>T1",
                                 emission_rates="", **route)
    assert error == ""
    assert rt.system_findings(["H", "I"], [], validated) == ([], [])
    for writer in ("esd_isc", "classic_opt"):
        text = next(iter(_in_dir(tmp_path / writer, writer, "HI", validated).values()))
        bang = _bang(text)
        assert "x2c-SVPall" in bang and "x2c/J" in bang, (writer, bang)
        assert "def2/J" not in bang and "ECP" not in text.upper().replace("FORCEECP", ""), writer


def test_spin_orbit_coupling_with_ecp_on_a_metal_and_an_iodide_names_x2c():
    config = _config("none", ESD_modul="yes", ISCs="S1>T1", emission_rates="")
    errors, _ = rt.system_findings(["Pt", "Cl", "I"], ["Pt"], config)
    assert len(errors) == 1
    assert errors[0].endswith("Set relativity=X2C: x2c-SVPall and x2c-TZVPall cover Pt, I "
                              "all-electron."), errors[0]


def test_phosphorescence_without_dosoc_needs_no_spin_orbit_integrals():
    on = _config("none", ESD_modul="yes", ISCs="", emission_rates="p")
    assert "ESD phosphorescence (ESD_PHOSP_DOSOC=true)" in _findings("Pt", on)[0][0]
    off = dict(on, ESD_PHOSP_DOSOC="false")
    assert _findings("Pt", off) == ([], [])


def test_a_heavy_main_group_atom_without_a_basis_is_refused():
    errors, _ = _findings("RuI", _config("ZORA"))
    assert errors == [
        "ZORA: I has no basis: ZORA-def2-SVP does not cover I, and no per-atom basis covers it. "
        "Bases of the ZORA family that do: SARC-ZORA-TZVP, SARC-ZORA-TZVPP (Rb-Lr except "
        "Fr and Ra)."]
    # x2c-SVPall covers H-Rn
    assert _findings("RuI", _config("X2C")) == ([], [])


def test_sarc_has_no_basis_for_francium_and_radium():
    # orca_exportbasis -b SARC-ZORA-TZVP: Rb-Lr without Fr (87) and Ra (88)
    for basis in ("SARC-ZORA-TZVP", "SARC-DKH-TZVP", "SARC-ZORA-TZVPP", "SARC-DKH-TZVPP"):
        assert [rt.basis_covers(basis, z) for z in (36, 37, 86, 87, 88, 89, 103, 104)] == [
            False, True, True, False, False, True, True, False], basis
    assert rt.basis_covers("SARC-ZORA-SVP", 79) and not rt.basis_covers("SARC-ZORA-SVP", 87)


def test_relativity_none_with_an_actinide_is_a_warning_at_validation_and_start(caplog):
    # earlier decision "actinides: warn and continue": def2 has neither a basis nor an
    # ECP for U, so the run keeps the ZORA-contracted bases without a Hamiltonian
    text = ("relativity=none with U: ORCA 6.1.1 has no def2 basis or def2-ECP for it, so "
            "DELFIN keeps the relativistic bases (ZORA-def2-SVP, SARC-ZORA-TZVP on U) and the "
            "run is NOT relativistic. Set relativity=ZORA or DKH for a relativistic run.")
    errors, warnings = _findings("U", _config("none"))
    assert errors == [] and warnings == [text]
    _validated, error = _validate(relativity="none", SMILES="F[U](F)(F)(F)(F)F")
    assert error == ""
    assert f"CONTROL validation: {text}" in caplog.text
    assert _findings("Pt", _config("none")) == ([], [])


def test_an_actinide_under_x2c_is_refused_because_no_x2c_basis_exists():
    errors, _ = _findings("U", _config("X2C"))
    assert errors == ["X2C: ORCA 6.1.1 has no X2C basis for U. DKH covers it with ANO-RCC (H-Cm)."]
    assert _findings("U", _config("DKH")) == ([], [])


def test_an_ecp_basis_under_a_hamiltonian_is_refused():
    errors, _ = _findings("Ru", _config("ZORA", metal_basisset_rel="def2-TZVP"))
    assert errors == [
        "Ru would get an ECP (Ru (def2-TZVP)) while the jobs run ZORA; ORCA stops on this "
        "combination. Under ZORA every atom needs an all-electron basis: remove the def2 basis "
        "for these atoms or use relativity=none."]


def test_an_ecp_fitted_aux_set_with_all_electron_heavy_atoms_is_refused():
    errors, _ = _findings("Ru", _config("ZORA", aux_jk_rel="def2/J"))
    assert errors == [
        "aux_jk_rel=def2/J is fitted for ECP cores; with all-electron Ru the RI-J energy is "
        "wrong by about 190 Eh (ORCA only warns). Use SARC/J or AutoAux."]


def test_every_template_system_passes_the_start_check_under_zora_dkh_and_none():
    for system in rg.SYSTEMS:
        for relativity in ("ZORA", "none", "DKH"):
            if system == "RuI" and relativity != "none":
                continue
            errors, warnings = _findings(system, _config(relativity))
            assert errors == [], (system, relativity)
            # the one warning: an actinide under relativity=none
            assert len(warnings) == (system == "U" and relativity == "none"), (system, warnings)


def test_the_run_checks_the_system_before_it_writes_any_input():
    source = (Path(utils.__file__).parent / "cli.py").read_text(encoding="utf-8")
    check = source.index("relativity_table.system_findings(")
    assert source.index("search_transition_metals(input_file)") < check
    assert check < source.index("calculate_total_electrons_txt(str(control_file_path))")


def test_the_geometry_reader_skips_the_count_and_comment_lines(tmp_path):
    path = tmp_path / "g.xyz"
    path.write_text("3\nGenerated by someone\nPt 0 0 0\nI 2.6 0 0\nH 0 0 1\n", encoding="utf-8")
    assert utils.elements_of_geometry_file(str(path)) == ["Pt", "I", "H"]
    assert utils.elements_of_geometry_file(str(tmp_path / "missing.xyz")) == []


# ---- a per-job override and the adapters -------------------------------------------

@pytest.mark.parametrize("token", ["IORA", "DKH1", "DLU-X2C", "X2C"])
def test_a_per_job_hamiltonian_replaces_the_one_the_job_has(token):
    from delfin.common.orca_input import apply_to_job

    text, _notes = apply_to_job("! PBE0 ZORA ZORA-def2-SVP SARC/J OPT\n* xyz 0 1\nH 0 0 0\n*\n",
                                keywords=[token])
    words = _bang(text)
    assert [w for w in words if w.upper() in rt.HAMILTONIAN_KEYWORDS] == [token]


def test_the_relspin_adapter_refuses_what_orca_does_not_run_as_asked():
    from delfin.tools.adapters.orca_relspin_opi import validate_method

    errors, _ = validate_method(job="rel_sp", functional="PBE0", hamiltonian="IORAMM",
                                basis="ZORA-def2-SVP")
    assert any("IORAmm is not documented" in e for e in errors), errors
    errors, _ = validate_method(job="rel_sp", functional="PBE0", hamiltonian="X2C",
                                basis="x2c-SVPall", rel_options={"method": "dkh"})
    assert any("'%rel Method dkh' overrides the X2C keyword (ORCA then runs dkh)" in e
               for e in errors), errors
    errors, _ = validate_method(job="rel_sp", functional="PBE0", hamiltonian="X2C",
                                basis="x2c-SVPall", rel_options={"onecenter": True})
    assert any("onecenter true with X2C" in e for e in errors), errors


@pytest.mark.parametrize("hamiltonian, options, text", [
    ("DKH2", {"order": 4},
     "rel: order 4: ORCA implements DKH to second order only and stops "
     "('DKH with Order>2 is not available')."),
    ("DKH", {"order": 3},
     "rel: order 3: ORCA implements DKH to second order only and stops "
     "('DKH with Order>2 is not available')."),
    ("ZORA", {"order": 2},
     "rel: order sets the order of the DKH transformation; with ZORA it means nothing. "
     "Use hamiltonian DKH2 or drop order."),
    # the keyword already sets the level; an order that says otherwise leaves the input
    # self-contradictory, so it is refused (order 0 is no DKH at all)
    ("DKH1", {"order": 2},
     "rel: order 2 contradicts DKH1, which is DKH to order 1. Drop order, or set "
     "hamiltonian DKH1 for order 1 and DKH2 for order 2."),
    ("DKH2", {"order": 1},
     "rel: order 1 contradicts DKH2, which is DKH to order 2. Drop order, or set "
     "hamiltonian DKH1 for order 1 and DKH2 for order 2."),
    ("DKH", {"order": 0},
     "rel: order 0 contradicts DKH, which is DKH to order 2. Drop order, or set "
     "hamiltonian DKH1 for order 1 and DKH2 for order 2."),
])
def test_the_relspin_adapter_refuses_a_dkh_order_orca_does_not_run(hamiltonian, options, text):
    from delfin.tools.adapters.orca_relspin_opi import validate_method

    errors, _ = validate_method(job="rel_sp", functional="PBE0", hamiltonian=hamiltonian,
                                basis="DKH-def2-SVP" if "DKH" in hamiltonian
                                else "ZORA-def2-SVP", rel_options=options)
    assert text in errors, errors
    for keyword, order in (("DKH2", 2), ("DKH", 2), ("DKH1", 1)):
        ok, _ = validate_method(job="rel_sp", functional="PBE0", hamiltonian=keyword,
                                basis="DKH-def2-SVP", rel_options={"order": order})
        assert not any("order" in e for e in ok), (keyword, ok)


def test_soc_tddft_on_an_open_shell_is_refused_before_orca_stops_on_it(tmp_path):
    # probe E17: "Spin-orbit coupling only implemented for RHF reference", 0 s
    from delfin.tools.adapters.orca_relspin_opi import (build_soc_tddft_input,
                                                        validate_relspin)

    text = ("soc_tddft: spin-orbit coupling in TDDFT needs a closed-shell (RKS) reference; "
            "ORCA stops on UKS ('Spin-orbit coupling only implemented for RHF reference').")
    errors, _ = validate_relspin(job="soc_tddft", functional="BP86", basis="ZORA-def2-SVP",
                                 hamiltonian="ZORA", elements=["H", "I"], charge=1, mult=2,
                                 nroots=3)
    assert text in errors, errors
    errors, _ = validate_relspin(job="soc_tddft", functional="BP86", basis="ZORA-def2-SVP",
                                 hamiltonian="ZORA", elements=["H", "I"], charge=0, mult=1,
                                 nroots=3)
    assert not any("closed-shell" in e for e in errors), errors
    # an explicit UKS on a singlet is the same open-shell reference
    errors, _ = validate_relspin(job="soc_tddft", functional="BP86", basis="ZORA-def2-SVP",
                                 hamiltonian="ZORA", elements=["H", "I"], charge=0, mult=1,
                                 nroots=3, extra_keywords=["UKS"])
    assert text in errors, errors
    with pytest.raises(ValueError, match=r"needs a closed-shell \(RKS\) reference"):
        build_soc_tddft_input(tmp_path, functional="BP86", basis="ZORA-def2-SVP",
                              hamiltonian="ZORA", nroots=3, elements=["H", "I"],
                              coordinates=[[0, 0, 0], [0, 0, 1.609]], charge=0, mult=1,
                              extra_keywords=["UKS"], maxcore=1000, ncores=1,
                              base_name="soc_uks")


def test_the_relspin_adapter_x2c_input_runs_x2c(tmp_path):
    pytest.importorskip("opi")
    from delfin.tools.adapters.orca_relspin_opi import build_rel_sp_input

    path = build_rel_sp_input(tmp_path, functional="PBE0", hamiltonian="X2C", basis="x2c-SVPall",
                              elements=["He"], coordinates=[[0.0, 0.0, 0.0]], charge=0, mult=1,
                              maxcore=1000, ncores=1, base_name="x2c")
    text = Path(path).read_text(encoding="utf-8").lower()
    assert "!x2c" in text and "%rel" not in text and "method dkh" not in text


def test_the_occupier_report_names_the_hamiltonian_the_writers_chose():
    source = (Path(utils.__file__).parent / "reporting" / "occupier_reports.py").read_text(
        encoding="utf-8")
    assert 'rel == "zora"' not in source
    assert source.count("select_rel_and_aux(metals, config)") == 1
