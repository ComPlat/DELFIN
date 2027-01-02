"""The CONTROL validator and the ORCA 6.1 catalog of the pre-start input check agree -- and ORCA 6.1.1 agrees.

The catalog (delfin.common.orca_input_checks, on delfin/orca_knowledge's
OPI keyword list) is the one place DELFIN keeps the ORCA names it knows.
The validator's closed value lists may stay shorter than the catalog
(they are what DELFIN's writers handle), but every entry on them must be
a name the catalog knows, a catalog name the validator used to refuse is
accepted only where ORCA 6.1.1 runs it, and an ORCA word the validator
cannot judge is a warning, never a refusal.  The keys the templates write
that had no spec are checked and left exactly as written.

Where a test says what ORCA does, the expectation is what ORCA 6.1.1 did
with a small input per name (H2 or water, and AgH for the relativistic
aux sets): "runs" means it parsed the input and started the SCF,
"stops" means it ended with UNRECOGNIZED OR DUPLICATED KEYWORD, "no AuxJ
basis set" or "not available for this element".
"""
from __future__ import annotations

import logging

import pytest

from delfin.common import control_validator as cv
from delfin.common import orca_input_checks as checks
from delfin.common.control_advisory_keys import ADVISORY_KEYS, ESD_ONLY_KEYS, DELTASCF_ONLY_KEYS
from delfin.common.control_orca_names import orca_name_notes
from delfin import define
from delfin.config import (
    get_orca_name_hints,
    parse_control_text,
    validate_control_text,
)

pytestmark = pytest.mark.skipif(not checks.catalog_is_readable(),
                                reason="the ORCA keyword catalog is not shipped in this install")


@pytest.fixture(autouse=True)
def _every_test_logs_its_notes_afresh():
    cv._LOGGED_NOTES.clear()
    yield
    cv._LOGGED_NOTES.clear()


def _template_text(**edits: str) -> str:
    from delfin.config import set_control_value

    text = (define.OLD_TEMPLATE.replace("[CHARGE]", "0").replace("[SOLVENT]", "water")
            .replace("method=[classic|manually|OCCUPIER]", "method=classic"))
    text = set_control_value(text, "smiles_converter", "NORMAL")
    for key, value in edits.items():
        text = set_control_value(text, key, value)
    return text


def _validate(**edits: str) -> dict:
    return cv.validate_control_config(parse_control_text(_template_text(**edits)))


# --- every closed list entry is a name the catalog knows -------------------

def test_every_curated_basis_set_is_a_catalog_keyword():
    # Precondition: the curated list is not empty, or `unknown == []`
    # below would pass with nothing checked.
    assert len(cv.ORCA_BASIS_SETS) > 0
    unknown = [b for b in cv.ORCA_BASIS_SETS if not checks.known_orca_keyword(b)]
    assert unknown == []


def test_the_catalog_check_still_refuses_words_orca_does_not_know():
    """Paired control for the test above: a check that accepted EVERY
    word would pass `unknown == []` too.  These words are absent from
    the pinned catalog and from the manual's simple-input keywords, so
    a vacuous `known_orca_keyword` must fail here."""
    for word in ("fakezork99", "def2svp", "notakeyword42"):
        assert not checks.known_orca_keyword(word), word


def test_every_curated_solvent_orca_reads_is_a_catalog_solvent_spelled_exactly():
    unknown = [s for s in cv.ORCA_SOLVENTS
               if s.lower() not in checks.ORCA_REFUSED_SOLVENTS and not checks.known_orca_solvent(s)]
    assert unknown == []


def test_the_refused_solvents_are_the_measured_ones():
    # ORCA 6.1.1 stops on each with CPCM and with SMD; the CPCM half was
    # measured over all of DELFIN's solvent list (goat_solvent)
    from delfin.analysis_tools.goat_solvent import _CPCM_REJECTED

    assert checks.ORCA_REFUSED_SOLVENTS == _CPCM_REJECTED
    curated = {s.lower() for s in cv.ORCA_SOLVENTS}
    # all but dce are on DELFIN's list (and accepted); dce never was
    assert checks.ORCA_REFUSED_SOLVENTS - curated == {"dce"}
    with pytest.raises(ValueError):
        cv._as_solvent("dce")


@pytest.mark.parametrize("word", sorted(cv._RI_JKX_KEYWORDS | cv._RELATIVITY_VALUES
                                        | cv._GEOM_OPT_BASES
                                        | {"FREQ", "NUMFREQ", "PATOM", "PMODEL", "HUECKEL",
                                           "HCORE", "CPCM", "SMD", "DEF2/J", "DEF2/JK", "AUTOAUX",
                                           "SARC/J", "X2C/J", "CC-PVTZ/C"}))
def test_every_closed_list_word_is_a_catalog_keyword(word):
    assert checks.known_orca_keyword(word), word


@pytest.mark.parametrize("disp", sorted(cv.DISP_CORR_VALUES - {""}))
def test_every_dispersion_value_is_a_catalog_or_manual_keyword(disp):
    # D30, NOVDW, NL and SCNL each run in ORCA 6.1.1
    assert checks.known_orca_keyword(disp), disp


def test_the_precheck_knows_the_manual_keywords_orca_runs_and_flags_nosplitrijk():
    issues = checks.check_keyword_line("! B3LYP def2-SVP D30 NOVDW RIJDX")
    assert [i for i in issues if i.code == "unknown_keyword"] == []
    # ORCA 6.1.1 stops on NoSplitRIJK, alone and with RIJK
    issues = checks.check_keyword_line("! PBE def2-SVP RIJK NoSplitRIJK def2/JK")
    assert any("NoSplitRIJK" in i.message for i in issues if i.code == "unknown_keyword")


# --- solvents: case-blind, every space kept, never one ORCA refuses ----------

#: Space-less spellings the catalog lists only with a space; ORCA 6.1.1 stops
#: on each one, with CPCM and with SMD.
_SPACELESS_ORCA_STOPS_ON = (
    "butanoicacid", "butylethanoate", "carbontetrachloride", "diethylsulfide",
    "dimethyldisulfide", "ethylethanoate", "ethylmethanoate", "ethylphenylether", "formicacid",
    "hexanoicacid", "methylbenzoate", "methylbutanoate", "methylethanoate", "methylmethanoate",
    "methylpropanoate", "pentanoicacid", "pentylethanoate", "propanoicacid", "propylethanoate",
)


@pytest.mark.parametrize("solvent", _SPACELESS_ORCA_STOPS_ON + ("o cresol", "phenyl ether"))
def test_a_solvent_spelling_orca_stops_on_is_refused(solvent):
    assert not checks.known_orca_solvent(solvent)
    with pytest.raises(ValueError):
        cv._as_solvent(solvent)


@pytest.mark.parametrize("solvent", ["ethyl ethanoate", "Ethyl Ethanoate", "ocresol", "phenylether"])
def test_a_catalog_solvent_orca_runs_is_accepted_as_written(solvent):
    # each one runs in ORCA 6.1.1 with CPCM and SMD; none is on DELFIN's list
    assert cv._as_solvent(solvent) == solvent


def test_a_typo_is_still_refused_with_a_suggestion():
    with pytest.raises(ValueError, match="Did you mean"):
        cv._as_solvent("watre")


@pytest.mark.parametrize("bang, flagged", [
    ("! HF STO-3G CPCM(ethylethanoate)", True),
    ("! HF STO-3G SMD(o cresol)", True),
    ("! HF STO-3G CPCM(furan)", True),
    ("! HF STO-3G SMD(dce)", True),
    ("! HF STO-3G CPCM(phenyl ether)", True),
    ("! HF STO-3G CPCM(ethyl ethanoate)", False),
    ("! HF STO-3G CPCM(diethyl ether) TightSCF", False),
    ("! HF STO-3G SMD(ocresol)", False),
    ("! HF STO-3G CPCM(water)", False),
])
def test_the_precheck_solvent_check_says_what_orca_does(bang, flagged):
    # a solvent with a space is one word for ORCA, and for the check
    issues = checks.check_keyword_line(bang)
    assert not [i for i in issues if i.code == "unknown_keyword"]
    assert bool([i for i in issues if i.code == "unknown_solvent"]) is flagged


@pytest.mark.parametrize("bang, word", [
    # ORCA 6.1.1: "Closing parenthesis missing"
    ("! LibXC(SCAN TightSCF) def2-SVP", "LibXC(SCAN"),
    # ORCA 6.1.1: UNRECOGNIZED, for each one
    ("! PBE def2-SVP CPCM( water)", "CPCM( water)"),
    ("! PBE def2-SVP CPCM(water )", "CPCM(water )"),
    ("! PBE def2-SVP SMD18(water)", "SMD18(water)"),
    ("! PBE def2-SVP SMD18(ethyl ethanoate)", "SMD18(ethyl ethanoate)"),
])
def test_the_precheck_reports_parentheses_orca_stops_on(bang, word):
    issues = checks.check_keyword_line(bang)
    assert any(word in i.message for i in issues if i.severity == "error"), issues


@pytest.mark.parametrize("bang", ["! LibXC(SCAN) def2-SVP CPCM(diethyl ether)",
                                  "! PBE def2-SVP CPCM(carbon tetrachloride)",
                                  "! XTB ALPB(water)"])
def test_the_precheck_passes_parentheses_orca_runs(bang):
    assert checks.check_keyword_line(bang) == []


@pytest.mark.parametrize("word", ["LibXC(SCAN TightSCF)", "CPCM( water)", "CPCM(water )",
                                  "SMD18(water)"])
def test_known_orca_keyword_refuses_what_orca_stops_on(word):
    assert not checks.known_orca_keyword(word)
    assert orca_name_notes({"functional": word})


@pytest.mark.parametrize("solvent", sorted(checks.ORCA_REFUSED_SOLVENTS))
def test_a_refused_solvent_is_unknown_although_the_catalog_lists_it(solvent):
    # the catalog (or the manual list) spells most of these; ORCA 6.1.1 stops on every one
    from delfin.orca_knowledge import _catalog

    spelled = {s.lower() for s in _catalog().get("solvents", [])} | checks._MANUAL_SOLVENTS
    assert not checks.known_orca_solvent(solvent)
    assert not checks.known_orca_keyword(f"CPCM({solvent})")
    assert not checks.known_orca_keyword(f"SMD({solvent})")
    if solvent in {"furan", "furane", "conductor", "ethyl acetate", "ethanoate"}:
        assert solvent in spelled


@pytest.mark.parametrize("model", ["CPCM", "SMD"])
@pytest.mark.parametrize("solvent", sorted(checks.ORCA_REFUSED_SOLVENTS - {"dce"}))
def test_a_listed_solvent_orca_refuses_is_still_accepted_and_noted(model, solvent):
    curated = cv._SOLVENTS_LOWER[solvent]
    assert cv._as_solvent(curated) == curated
    notes = orca_name_notes({"implicit_solvation_model": model, "solvent": curated})
    assert len(notes) == 1 and f"implicit_solvation_model={model}" in notes[0]
    assert "would stop" in notes[0]


def test_a_solvent_orca_reads_gets_no_note():
    for model in ("CPCM", "SMD"):
        assert orca_name_notes({"implicit_solvation_model": model, "solvent": "water"}) == []


# --- ri_jkx: any case, no space inside, nothing ORCA stops on ----------------

@pytest.mark.parametrize("spelling", ["rijcosx", "nosfitting", "splitrij", "RIJCOSX",
                                      "NoSFitting", "RI-JK", "Split-RI-J", "NoSplitRIJ"])
def test_ri_jkx_is_read_in_any_case(spelling):
    assert cv._as_ri_jkx(spelling) == spelling


@pytest.mark.parametrize("spelling", ["RIJ COSX", "rij cosx", "NoSplit RIJ", "RI JK", "R I",
                                      "RIJ\tCOSX", "NoSplitRIJK", "nosplitrijk", "NoSplit-RIJK"])
def test_ri_jkx_orca_stops_on_is_refused(spelling):
    with pytest.raises(ValueError):
        cv._as_ri_jkx(spelling)


# --- basis sets ---------------------------------------------------------------

@pytest.mark.parametrize("basis", ["aug-pcH-1", "def-SVP", "cc-pV7Z", "MINAO",
                                   "ZORA-ma-def2-TZVP", "haV(T+d)Z", "gfn2basis", "CRENBL"])
def test_catalog_basis_sets_orca_runs_are_accepted_as_written(basis):
    assert checks.known_orca_keyword(basis), basis
    assert cv._as_basis_set_optional(basis).lower() == basis.lower()


@pytest.mark.parametrize("basis", ["pcX-2", "aug-pcX-1", "cc-pV8Z"])
def test_catalog_basis_sets_without_h_and_o_stay_refused(basis):
    with pytest.raises(ValueError):
        cv._as_basis_set_optional(basis)


# --- aux_jk / aux_jk_rel: only what ORCA takes as AuxJ ------------------------

@pytest.mark.parametrize("aux", ["def2-mTZVP/J", "def2-mSVP/J", "dgauss-a1/J", "min/J",
                                 "AutoAuxTrim", "AutoAux"])
def test_catalog_coulomb_fitting_sets_are_accepted(aux):
    assert cv._as_aux_jk(aux).lower() == aux.lower()
    assert cv._as_aux_jk_rel(aux).lower() == aux.lower()


@pytest.mark.parametrize("not_aux_j", ["def2-TZVP/C", "aug-cc-pVTZ/C", "cc-pVTZ-MP2Fit",
                                       "cc-pVDZ-F12-MP2Fit", "def/J", "SARC2-ZORA-QZVP/JK",
                                       "RI-BUPO/J", "QM/XTB", "def2-TZVP", "B3LYP", "notabasis/J"])
def test_sets_orca_does_not_use_as_aux_j_stay_refused(not_aux_j):
    with pytest.raises(ValueError):
        cv._as_aux_jk(not_aux_j)
    with pytest.raises(ValueError):
        cv._as_aux_jk_rel(not_aux_j)


def test_the_values_accepted_before_still_are():
    assert cv._as_aux_jk("def2/JK") == "def2/JK"
    # accepted, but noted: ORCA 6.1.1 stops on it with a heavy metal
    assert cv._as_aux_jk_rel("cc-pVTZ/C") == "cc-pVTZ/C"
    # cross use runs in ORCA 6.1.1 (SARC/J for Ag without ZORA, def2/J with ZORA)
    assert cv._as_aux_jk("SARC/J") == "SARC/J"
    assert cv._as_aux_jk_rel("def2/J") == "def2/J"


def test_cc_pvtz_c_as_the_metal_aux_basis_validates_and_is_noted(caplog):
    # ZORA AgH with cc-pVTZ/C: ORCA 6.1.1 stops ("There are no AuxC basis
    # functions on atom number 0 (Ag)"), with PBE and with B2PLYP; SARC/J runs
    with caplog.at_level(logging.WARNING, logger="delfin.common.control_validator"):
        validated = _validate(aux_jk_rel="cc-pVTZ/C")
    assert validated["aux_jk_rel"] == "cc-pVTZ/C"
    assert "aux_jk_rel=cc-pVTZ/C" in caplog.text and "aux_jk_rel=SARC/J" in caplog.text
    assert not [n for n in cv.control_value_notes({"aux_jk_rel": "SARC/J"}) if "aux_jk_rel" in n]


def test_a_jk_set_is_accepted_only_with_rijk():
    # with RIJK ORCA 6.1.1 runs cc-pVTZ/JK; with RIJCOSX it has no AuxJ basis
    assert _validate(ri_jkx="RIJK", aux_jk="cc-pVTZ/JK")["aux_jk"] == "cc-pVTZ/JK"
    with pytest.raises(ValueError, match="only with ri_jkx=RIJK"):
        _validate(ri_jkx="RIJCOSX", aux_jk="cc-pVTZ/JK")
    with pytest.raises(ValueError, match="only with ri_jkx=RIJK"):
        _validate(ri_jkx="RIJCOSX", aux_jk_rel="def2/JKsmall")


@pytest.mark.parametrize("ri", ["RIJCOSX", "RIJONX", "RI", "NoSplitRIJ", ""])
def test_def2_jk_without_rijk_still_validates_and_is_noted(caplog, ri):
    # ORCA 6.1.1 has no AuxJ basis with each of these (and with no RI keyword)
    with caplog.at_level(logging.WARNING, logger="delfin.common.control_validator"):
        validated = _validate(ri_jkx=ri, aux_jk="def2/JK")
    assert validated["aux_jk"] == "def2/JK"
    assert "aux_jk=def2/JK with ri_jkx=" in caplog.text and "ORCA 6.1.1 stops" in caplog.text


def test_def2_jk_with_rijk_gets_no_note():
    # RIJK def2/JK runs in ORCA 6.1.1
    for ri in ("RIJK", "RI-JK", "rijk"):
        assert not [n for n in cv.control_value_notes({"ri_jkx": ri, "aux_jk": "def2/JK"})
                    if "def2/JK" in n]


@pytest.mark.parametrize("disp", ["NL", "SCNL"])
def test_vv10_dispersion_is_accepted(disp):
    assert cv._as_disp_corr(disp) == disp


def test_the_writer_lists_stay_closed():
    # DELFIN's writers map only these: a catalog word for a relativistic
    # method ORCA 6.1.1 does not run, or another solvation model, is still
    # refused (DKH1 and IORA are offered since 2026-12-26).
    for value in ("NESC", "RESC", "DKH3", "IORAMM"):
        with pytest.raises(ValueError):
            cv._as_relativity(value)
    for value in ("ALPB", "SMD18", "DRACO"):
        with pytest.raises(ValueError):
            cv._as_implicit_solvation_model(value)


# --- unknown ORCA words: notes, never refusals --------------------------------

def test_a_mistyped_functional_is_a_note_with_a_functional_in_catalog_case():
    text = _template_text(functional="B3LPY")
    assert validate_control_text(text) == []
    hints = get_orca_name_hints(text)
    assert any(h.startswith("functional=B3LPY:") and "Did you mean b3lyp?" in h for h in hints)


def test_functional_suggestions_come_from_functionals_only():
    # a keyword that is no functional is never offered for functional=
    note = orca_name_notes({"functional": "TIGHTOPTT"})[0]
    assert "tightopt" not in note.lower().split("did you mean")[-1]
    note = orca_name_notes({"geom_opt": "OPT TIGHTOPTT"})[0]
    assert "Did you mean tightopt?" in note


@pytest.mark.parametrize("functional", ["SCAN", "MN15", "MN15L"])
def test_functionals_orca_reads_as_libxc_are_noted_with_that_form(functional):
    # ORCA 6.1.1 stops on the bare keyword and runs LibXC(<name>)
    assert cv._as_functional(functional)
    notes = orca_name_notes({"functional": functional})
    assert len(notes) == 1 and f"functional=LibXC({functional})" in notes[0]


@pytest.mark.parametrize("functional", ["PBEsol", "TASKxc", "B1B95", "LC-B3LYP", "LC-wPBE",
                                        "M06HF", "M08HX", "M08SO", "MN12L", "mPW1B95", "PWB6K"])
def test_listed_functionals_orca_stops_on_are_kept_and_noted(functional):
    # never refused over a functional: the note says what ORCA does
    assert cv._as_functional(functional)
    notes = orca_name_notes({"functional": functional})
    assert len(notes) == 1 and "%method block" in notes[0] and "stops" in notes[0]


@pytest.mark.parametrize("functional", ["B3LYP", "PBE0", "LibXC(SCAN)", "wB97X-D3", "r2SCAN-3c"])
def test_catalog_functionals_get_no_note(functional):
    assert orca_name_notes({"functional": functional}) == []


def test_words_after_the_optimiser_keyword_are_asked():
    notes = orca_name_notes({"geom_opt": "OPT NOTRAHH"})
    assert len(notes) == 1 and "NOTRAHH" in notes[0] and "notrah" in notes[0]
    assert orca_name_notes({"geom_opt": "TIGHTOPT NOTRAH"}) == []
    assert orca_name_notes({"ESD_modul": "yes", "phosp_keywords": "RI-SOMF(1X)"}) == []


def test_tddft_additions_and_addition_s0_are_asked():
    notes = orca_name_notes({"ESD_modul": "yes", "TDDFT_additions": "DoNTO true; Foo 1",
                             "addition_S0": "%elprop Dipol true end"})
    assert any(n.startswith("TDDFT_additions: Foo") for n in notes)
    assert not any("DoNTO" in n for n in notes)
    assert any(n.startswith("addition_S0:") and "Dipol" in n for n in notes)


def test_keys_of_a_module_that_is_off_get_no_note():
    junk = {"addition_S0": "%elprop Dipol true end", "phosp_keywords": "NOPE1",
            "deltaSCF_keywords": "NOPE2", "TROOTSSL": "2", "deltaSCF_maxiter": "0"}
    assert cv.control_value_notes({"ESD_modul": "no", **junk}) == []
    on_tddft = cv.control_value_notes({"ESD_modul": "yes", "ESD_modus": "tddft", **junk})
    assert any(n.startswith("TROOTSSL=") for n in on_tddft)
    assert not any(n.startswith("deltaSCF_") for n in on_tddft)
    on_dscf = cv.control_value_notes({"ESD_modul": "yes", "ESD_modus": "deltaSCF", **junk})
    assert any(n.startswith("deltaSCF_keywords=") for n in on_dscf)
    assert any(n.startswith("deltaSCF_maxiter=") for n in on_dscf)


def test_the_module_tables_name_advisory_keys():
    rows = {row[0] for row in ADVISORY_KEYS}
    assert ESD_ONLY_KEYS <= rows and DELTASCF_ONLY_KEYS <= rows


def test_an_unreadable_catalog_gives_no_note(monkeypatch):
    monkeypatch.setattr(checks, "catalog_is_readable", lambda: False)
    assert orca_name_notes({"functional": "B3LPY", "geom_opt": "OPT NOTRAHH"}) == []


def test_the_notes_are_logged_once_as_warnings_and_the_run_validates(caplog):
    with caplog.at_level(logging.WARNING, logger="delfin.common.control_validator"):
        validated = _validate(functional="B3LPY", print_MOs="true")
        _validate(functional="B3LPY", print_MOs="true")
    text = caplog.text
    assert text.count("functional=B3LPY") == 1 and text.count("print_MOs=true") == 1
    assert validated["functional"] == "B3LPY"


def test_the_shipped_templates_get_no_note():
    for name in ("TEMPLATE", "OLD_TEMPLATE"):
        text = getattr(define, name).replace("[CHARGE]", "0").replace("[SOLVENT]", "water")
        assert get_orca_name_hints(text) == [], name


# --- the keys that had no spec: checked, never changed -----------------------

def test_every_template_key_has_a_spec_now():
    specs = {spec.name for spec in cv.CONTROL_FIELD_SPECS}
    template = parse_control_text(define.OLD_TEMPLATE)
    rows = {row[0] for row in ADVISORY_KEYS}
    newly_known = {"addition_S0", "disp_corr", "temperature", "maxiter", "print_MOs", "TROOTSSL",
                   "pal_jobs", "IMAG", "ESD_LINES", "deltaSCF_maxiter", "qmmm_option"}
    assert newly_known <= rows <= specs
    assert not {key for key in template if key in rows} - specs


def test_no_advisory_key_duplicates_an_existing_spec():
    names = [spec.name for spec in cv.CONTROL_FIELD_SPECS]
    assert len(names) == len(set(names))


@pytest.mark.parametrize("name, check, default, help_text, allowed", ADVISORY_KEYS,
                         ids=[row[0] for row in ADVISORY_KEYS])
def test_every_advisory_row_is_documented_and_its_default_passes(name, check, default,
                                                                 help_text, allowed):
    assert len(help_text) >= 30 and allowed
    if default not in (None, ""):
        check(default)


def test_template_values_pass_the_advisory_checks():
    template = parse_control_text(define.OLD_TEMPLATE)
    specs = {spec.name: spec for spec in cv.CONTROL_FIELD_SPECS if spec.advisory}
    misfits = [cv._advisory_note(specs[key], value) for key, value in template.items()
               if key in specs]
    assert [m for m in misfits if m] == []


@pytest.mark.parametrize("key, value", [("print_MOs", "true"), ("TROOTSSL", "2"),
                                        ("ESD_LINES", "lorenz"), ("maxiter", "12.5"),
                                        ("pal_jobs", "0"), ("DOHT", "yes"),
                                        ("qmmm_option", "XTB")])
def test_a_misfit_is_a_warning_and_the_value_stays_as_written(key, value):
    config = parse_control_text(_template_text(ESD_modul="yes", ESD_modus="tddft", ESD_T1_opt="uks",
                                               **{key: value}))
    before = config[key]
    validated = cv.validate_control_config(dict(config))
    assert validated[key] == before
    notes = cv.control_value_notes(config)
    assert any(n.startswith(f"{key}=") and "the value is used as written" in n for n in notes)


def test_an_unset_advisory_key_is_not_filled():
    config = parse_control_text(_template_text())
    for key in ("temperature", "maxiter", "ESD_LINES", "NACME", "ESD_IC_NROOTS"):
        config.pop(key, None)
    validated = cv.validate_control_config(config)
    for key in ("temperature", "maxiter", "ESD_LINES", "NACME", "ESD_IC_NROOTS"):
        assert key not in validated


def test_an_empty_advisory_key_stays_empty():
    validated = _validate(addition_S0="")
    assert validated.get("addition_S0", "") == ""


def test_asking_an_advisory_key_answers_and_changes_nothing(caplog):
    # before the key had a spec, "temperature=?" reached the configuration
    # as written; it still does, and the question is answered in the log
    config = parse_control_text(_template_text(temperature="?"))
    with caplog.at_level(logging.WARNING, logger="delfin.common.control_validator"):
        validated = cv.validate_control_config(config)
    assert "CONTROL temperature=? ->" in caplog.text
    assert validated["temperature"] == "?" and config["temperature"] == "?"


def test_freq_type_help_names_only_what_it_accepts():
    spec = next(s for s in cv.CONTROL_FIELD_SPECS if s.name == "freq_type")
    assert "Hess=Restart" not in spec.help
    with pytest.raises(ValueError):
        cv._as_freq_type("FREQ(Hess=Restart)")


# --- keyword:/additions: overrides ask the catalog too -----------------------

def test_an_override_keyword_the_catalog_does_not_know_is_a_hint():
    from delfin.common.orca_overrides import findings

    errors, hints = findings('keyword:initial=["VeryTightSCF SlowKonv"]\n')
    assert errors == []
    assert any("SlowKonv is not a keyword ORCA 6.1 knows" in h for h in hints)
    assert not any("VeryTightSCF" in h for h in hints)


def test_an_override_block_option_the_catalog_does_not_know_is_a_hint():
    from delfin.common.orca_overrides import findings

    errors, hints = findings('additions:S1=["%tddft DoNTO true end"]\n'
                             'additions:S0=["%elprop Dipol true end"]\n')
    assert errors == []
    assert any(h.startswith("additions:S0:") and "Dipol" in h for h in hints)
    assert not any(h.startswith("additions:S1:") for h in hints)


def test_known_overrides_get_no_catalog_hint():
    from delfin.common.orca_overrides import findings

    assert findings('keyword:initial=["VeryTightSCF DEFGRID3"]\n') == ([], [])
