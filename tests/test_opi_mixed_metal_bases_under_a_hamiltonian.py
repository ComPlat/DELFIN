"""Every metal of a job under ZORA/X2C/DKH gets a per-atom basis that exists for it.

A 3d metal next to a 4d/5d/4f one (Fe + Ru) puts the whole system under the
Hamiltonian, and the job's one metal basis is metal_basisset_rel, typically
SARC-ZORA-TZVP. ORCA 6.1.1 has the SARC -TZVP sets for Rb-Lr only, the -SVP
sets for Hf-Hg, SARC2-ZORA-QZV for La-Lu (orca_exportbasis); on Fe it
stops: "The basis set was either not assigned or not available for this
element" (exit 55; the same input with ZORA-def2-TZVP on Fe terminates
normally), as on Ru under SARC-ZORA-SVP. The recontracted ZORA-/DKH-def2
sets exist at the levels SVP, TZVP, TZVP(-f), TZVPP and QZVPP only. Each
metal now gets a basis of its own row (utils.metal_basis_for_element), in
the classic, OCCUPIER, ESD and ESD OPI writers and the
IP/EA and reorganisation jobs appended to an input.

The OPI OCCUPIER adapter resolved its bases from the raw main_basisset /
metal_basisset, so Pd under ZORA ran def2 bases next to ZORA; it now
resolves them as run_OCCUPIER does (resolve_level_of_theory).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin import utils
from delfin.config import _load_template_defaults

# [(NH3)Fe...Ru(NH3)]2+, ideal distances (no crystal data).
_FE_RU = """\
Fe   0.000000   0.000000   0.000000
N   -2.000000   0.000000   0.000000
H   -2.370000   0.470000   0.820000
H   -2.370000   0.470000  -0.820000
H   -2.370000  -0.950000   0.000000
Ru   3.000000   0.000000   0.000000
N    5.140000   0.000000   0.000000
H    5.510000   0.470000   0.820000
H    5.510000   0.470000  -0.820000
H    5.510000  -0.950000   0.000000"""


def _mixzora_config(**values) -> dict:
    """The shipped template (relativity=ZORA, SARC-ZORA-TZVP), then ``values``."""
    return {**_load_template_defaults(), "PAL": 1, "maxcore": 1000, "solvent": "",
            "implicit_solvation_model": "", **values}


def _mixzora_metal_tags(text: str) -> dict:
    import re

    tags = {}
    for line in text.splitlines():
        parts = line.split()
        if parts and parts[0] in ("Fe", "Ru"):
            match = re.search(r'NewGTO\s+"([^"]+)"', line)
            tags[parts[0]] = match.group(1) if match else ""
    return tags


# ---- the rule ---------------------------------------------------------------

@pytest.mark.parametrize("relativity, fe_basis", [
    ("ZORA", "ZORA-def2-TZVP"), ("DKH", "DKH-def2-TZVP"), ("X2C", "x2c-TZVPall"),
])
def test_a_3d_metal_next_to_a_heavy_one_gets_its_rows_basis(relativity, fe_basis):
    config = _mixzora_config(relativity=relativity)
    assert utils.metal_basis_for_element("Fe", "SARC-ZORA-TZVP", ["Fe", "Ru"], config) == fe_basis
    # SARC exists from Rb on: the heavy metal keeps it
    for heavy in ("Rb", "Ru", "La", "Pt"):
        assert utils.metal_basis_for_element(heavy, "SARC-ZORA-TZVP", ["Fe", heavy], config) == \
            "SARC-ZORA-TZVP"


@pytest.mark.parametrize("metal_basisset, fe_basis", [
    ("def2-SVP", "ZORA-def2-SVP"), ("def2-TZVP(-f)", "ZORA-def2-TZVP(-f)"),
    ("def2-qzvpp", "ZORA-def2-QZVPP"),
    # ORCA 6.1.1 has no ZORA-def2-QZVP, -SVPD, -TZVPD (orca_exportbasis)
    ("def2-QZVP", "ZORA-def2-TZVP"), ("def2-SVPD", "ZORA-def2-TZVP"),
    ("def2-TZVPD", "ZORA-def2-TZVP"),
])
def test_only_recontracted_levels_orca_has_are_written(metal_basisset, fe_basis, caplog):
    config = _mixzora_config(metal_basisset=metal_basisset)
    utils._METAL_BASIS_WARNED.clear()
    with caplog.at_level("WARNING"):
        assert utils.metal_basis_for_element("Fe", "SARC-ZORA-TZVP", ["Fe", "Ru"], config) == \
            fe_basis
    falls_back = fe_basis == "ZORA-def2-TZVP"
    assert ("no relativistic" in caplog.text) is falls_back, caplog.text


@pytest.mark.parametrize("basis, covered, outside, heavy", [
    # SARC-ZORA/DKH-SVP exist for Hf-Hg only, SARC2-ZORA-QZV for La-Lu only
    ("SARC-ZORA-SVP", ("Hf", "Pt", "Hg"), ("Ru", "La", "Tl"), "SARC-ZORA-TZVP"),
    ("SARC-DKH-SVP", ("Hf", "Hg"), ("Ru", "Lu"), "SARC-DKH-TZVP"),
    ("SARC2-ZORA-QZV", ("La", "Ce", "Lu"), ("Ba", "Hf", "Pt"), "SARC-ZORA-TZVP"),
    ("SARC-ZORA-TZVP", ("Rb", "Ru", "La", "Pt", "Lr"), (), "SARC-ZORA-TZVP"),
])
def test_each_sarc_family_keeps_its_own_elements(basis, covered, outside, heavy, caplog):
    config = _mixzora_config()
    utils._METAL_BASIS_WARNED.clear()
    with caplog.at_level("WARNING"):
        for el in covered:
            assert utils.metal_basis_for_element(el, basis, [el], config) == basis, el
        assert "does not exist" not in caplog.text, caplog.text
        for el in outside:
            assert utils.metal_basis_for_element(el, basis, [el], config) == heavy, el
    assert all(f"does not exist for {el}" in caplog.text for el in outside), caplog.text
    # and a 3d metal next to it gets its row's recontracted def2 basis
    assert utils.metal_basis_for_element("Fe", basis, ["Fe", "Pt"], config) == "ZORA-def2-TZVP"


def test_the_level_follows_metal_basisset_when_it_is_def2():
    assert utils.metal_basis_for_element(
        "Fe", "SARC-ZORA-TZVP", ["Fe", "Ru"], _mixzora_config(metal_basisset="def2-TZVPP")) == \
        "ZORA-def2-TZVPP"
    assert utils.metal_basis_for_element(
        "Fe", "SARC-ZORA-TZVP", ["Fe", "Ru"], _mixzora_config(metal_basisset="cc-pVTZ")) == \
        "ZORA-def2-TZVP"


def test_a_basis_that_exists_is_left_alone():
    config = _mixzora_config()
    for basis in ("def2-TZVP", "ZORA-def2-TZVP", "x2c-TZVPall", ""):
        assert utils.metal_basis_for_element("Fe", basis, ["Fe", "Ru"], config) == basis
    # a 3d-only system under ZORA keeps metal_basisset (no Hamiltonian written)
    main, metal, rel, _aux = utils.resolve_level_of_theory(["Fe"], config)
    assert (metal, rel) == ("def2-TZVP", "")


# ---- the writers ------------------------------------------------------------

def test_the_classic_initial_input_gives_fe_and_ru_bases_they_have(tmp_path):
    from delfin.xyz_io import read_and_modify_file_1

    config = _mixzora_config()
    start = tmp_path / "start.txt"
    start.write_text(_FE_RU + "\n", encoding="utf-8")
    main, metal, rel, _aux = utils.resolve_level_of_theory(["Fe", "Ru"], config)
    assert (main, metal, rel) == ("ZORA-def2-SVP", "SARC-ZORA-TZVP", "ZORA")
    out = tmp_path / "initial.inp"
    read_and_modify_file_1(str(start), str(out), 2, 1, "", ["Fe", "Ru"], metal, main, config, "")
    assert _mixzora_metal_tags(out.read_text(encoding="utf-8")) == \
        {"Fe": "ZORA-def2-TZVP", "Ru": "SARC-ZORA-TZVP"}


def test_the_occupier_input_gives_fe_and_ru_bases_they_have(tmp_path):
    from delfin.occupier import read_and_modify_file_OCCUPIER

    config = _mixzora_config()
    (tmp_path / "input0.xyz").write_text(f"10\n\n{_FE_RU}\n", encoding="utf-8")
    main, metal, _rel, _aux = utils.resolve_level_of_theory(["Fe", "Ru"], config)
    read_and_modify_file_OCCUPIER(0, "input.inp", 2, 1, "", ["Fe", "Ru"], metal, main, config, "",
                                  work_dir=tmp_path)
    assert _mixzora_metal_tags((tmp_path / "input.inp").read_text(encoding="utf-8")) == \
        {"Fe": "ZORA-def2-TZVP", "Ru": "SARC-ZORA-TZVP"}


def test_the_esd_basis_block_gives_fe_and_ru_bases_they_have():
    from delfin.esd_input_generator import _format_basis_block_for_metals

    block = _format_basis_block_for_metals(["Fe", "Ru"], "SARC-ZORA-TZVP", _mixzora_config())
    assert 'NewGTO Fe "ZORA-def2-TZVP" end' in block
    assert 'NewGTO Ru "SARC-ZORA-TZVP" end' in block
    assert "NewECP" not in block


def test_the_esd_opi_blocks_give_fe_and_ru_bases_they_have():
    from delfin.tools.esd_opi import _new_basis_block

    fake_opi = {"BlockBasis": lambda **fields: fields,
                "NewBasis": lambda element, basis: (element, basis),
                "SimpleKeyword": str}
    blocks = _new_basis_block(fake_opi, ["Fe", "Ru"], "SARC-ZORA-TZVP", _mixzora_config())
    assert blocks == [{"newgto": ("Fe", "ZORA-def2-TZVP")}, {"newgto": ("Ru", "SARC-ZORA-TZVP")}]


def test_the_ip_ea_and_reorganisation_jobs_give_fe_and_ru_bases_they_have(tmp_path):
    from delfin.esd_input_generator import (append_properties_of_interest_jobs,
                                            append_reorganisation_energy_jobs)

    config = _mixzora_config(properties_of_interest="IP,EA", calc_prop_of_interest="yes",
                             functional="PBE")
    main, metal, _rel, _aux = utils.resolve_level_of_theory(["Fe", "Ru"], config)
    with_jobs = tmp_path / "initial.inp"
    with_jobs.write_text("! PBE ZORA ZORA-def2-SVP SARC/J\n* xyzfile 2 1 initial.xyz\n",
                         encoding="utf-8")
    append_properties_of_interest_jobs(
        inp_file=str(with_jobs), xyz_file="initial.xyz", base_charge=2, base_multiplicity=1,
        properties="IP,EA", config=config, solvent="", metals=["Fe", "Ru"],
        main_basisset=main, metal_basisset=metal)
    reorganisation = tmp_path / "ox_step_1.inp"
    reorganisation.write_text("! PBE ZORA ZORA-def2-SVP SARC/J\n* xyzfile 3 2 ox_step_1.xyz\n",
                              encoding="utf-8")
    append_reorganisation_energy_jobs(
        inp_file=str(reorganisation), neutral_charge=2, neutral_multiplicity=1,
        reorganisation_energy="lambda_p", config=config, solvent="", metals=["Fe", "Ru"],
        main_basisset=main, metal_basisset=metal, mode="lambda_p")
    for path in (with_jobs, reorganisation):
        text = path.read_text(encoding="utf-8")
        assert 'NewGTO Fe "ZORA-def2-TZVP" end' in text, (path.name, text)
        assert 'NewGTO Ru "SARC-ZORA-TZVP" end' in text, (path.name, text)
        assert 'NewGTO Fe "SARC' not in text, (path.name, text)


# ---- finding 3: the OPI OCCUPIER adapter resolves like run_OCCUPIER ----------

def test_the_opi_occupier_bases_are_run_occupiers():
    from delfin.tools.occupier_opi import _bang_tokens, _occupier_fob_level_of_theory

    config = _mixzora_config()
    assert _occupier_fob_level_of_theory(["Pd"], config) == \
        utils.resolve_level_of_theory(["Pd"], config)
    main, metal, rel, aux = _occupier_fob_level_of_theory(["Pd"], config)
    assert (main, metal, rel, aux) == ("ZORA-def2-SVP", "SARC-ZORA-TZVP", "ZORA", "SARC/J")
    tokens = _bang_tokens({**config, "_found_metals": ["Pd"]}, qmmm_range=None,
                          broken_sym="", pass_wavefunction="")
    assert "ZORA" in tokens and "ZORA-def2-SVP" in tokens and "SARC/J" in tokens, tokens
    assert "def2-SVP" not in tokens and "def2/J" not in tokens, tokens


class _MixzoraStopAtTheBases(Exception):
    """Raised by the stand-in tagger: the write site's bases are known."""


def test_the_opi_occupier_write_site_hands_the_tagger_run_occupiers_metal_basis(
        tmp_path, monkeypatch):
    # Without OPI: the writer resolves its bases before it touches OPI's
    # classes; the stand-in tagger records the metal basis and stops there.
    from delfin.tools import occupier_opi

    seen = {}

    def _record(atoms, found_metals, metal_basis, cfg):
        seen["metal_basis"] = metal_basis
        raise _MixzoraStopAtTheBases

    monkeypatch.setattr(occupier_opi, "_import_opi", lambda: {})
    monkeypatch.setattr(occupier_opi, "_fob_newgto_from_control", _record)
    with pytest.raises(_MixzoraStopAtTheBases):
        occupier_opi.write_occupier_fob_opi_input(
            work_dir=tmp_path, config=_mixzora_config(), charge=2, multiplicity=1, PAL=1,
            maxcore=1000, solvent="", found_metals=["Pd"], from_index=1, base_name="input",
            atoms=[("Pd", (0.0, 0.0, 0.0)), ("N", (2.05, 0.0, 0.0))])
    assert seen == {"metal_basis": "SARC-ZORA-TZVP"}


def test_the_opi_occupier_writer_writes_run_occupiers_pd_input(tmp_path):
    pytest.importorskip("opi")
    import re

    from delfin.occupier import read_and_modify_file_OCCUPIER
    from delfin.tools.occupier_opi import write_occupier_fob_opi_input

    config = _mixzora_config()
    atoms = [("Pd", (0.0, 0.0, 0.0)), ("N", (2.05, 0.0, 0.0)), ("N", (-2.05, 0.0, 0.0))]
    path = write_occupier_fob_opi_input(
        work_dir=tmp_path / "opi", config=config, charge=2, multiplicity=1, PAL=1, maxcore=1000,
        solvent="", found_metals=["Pd"], from_index=1, base_name="input", atoms=atoms)
    opi_text = Path(path).read_text(encoding="utf-8")
    classic = tmp_path / "classic"
    classic.mkdir()
    body = "\n".join(f"{el} {x} {y} {z}" for el, (x, y, z) in atoms)
    (classic / "input0.xyz").write_text(f"3\n\n{body}\n", encoding="utf-8")
    main, metal, _rel, _aux = utils.resolve_level_of_theory(["Pd"], config)
    read_and_modify_file_OCCUPIER(0, "input.inp", 2, 1, "", ["Pd"], metal, main, config, "",
                                  work_dir=classic)
    classic_text = (classic / "input.inp").read_text(encoding="utf-8")
    for text in (opi_text, classic_text):
        assert re.search(r'Pd\s.*NewGTO\s+"SARC-ZORA-TZVP"', text, re.IGNORECASE), text
        assert "zora-def2-svp" in text.lower() and "sarc/j" in text.lower(), text
