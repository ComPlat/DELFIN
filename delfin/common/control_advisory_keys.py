"""CONTROL keys the code reads that the validator had no FieldSpec for: checked, never changed.

Every key below is written by the shipped templates (delfin/define.py) or
read by an ORCA input writer, and until now was handed through without a
look.  delfin.common.control_validator turns each row into a FieldSpec
with ``advisory=True``: the value is checked against what its reader
accepts, and a value that does not fit is a WARNING ("print_MOs=true: ...
anything but yes is no"), never an error.  The value itself is left
exactly as the parser read it and a key the file does not write is not
filled in -- the readers keep their own fallbacks, so every CONTROL file
loads, validates and writes its ORCA inputs as it did before this table.

``default`` is the value a CONTROL that does not write the key runs with
on the CLI path: the old template's (delfin/define.py OLD_TEMPLATE, the
source of the missing-key defaults, delfin.config.CONTROL_TEMPLATE), else
the reader's fallback.  It is shown in the Help tab and answered by
``KEY=?``; it is never written into the configuration.

Rows: (name, check, default, help, allowed).  A check raises ValueError
saying what the reader accepts.
"""
from __future__ import annotations

from typing import Any, Callable, Optional, Tuple


def _value_is_one_of(*choices: str, note: str = "") -> Callable[[Any], None]:
    accepted = {c.lower() for c in choices}

    def _value_check(value: Any) -> None:
        if str(value).strip().lower() not in accepted:
            raise ValueError(f"must be one of: {', '.join(choices)}{note}")
    return _value_check


#: The readers that compare with "yes" alone: anything else is off.
_YES_NO = _value_is_one_of("yes", "no", note=" (DELFIN reads anything but yes as no)")
#: Keys two readers read differently (one compares with yes, one with no).
_ONLY_YES_NO = _value_is_one_of("yes", "no", note=" (DELFIN's readers disagree on any other spelling)")
#: The readers that take yes/true/1/on and no/false/0/off.
_SWITCH = _value_is_one_of("yes", "no", "true", "false", "on", "off", "1", "0")
#: Values written into an ORCA block as they stand (%ESD DOHT TRUE, %scf DOMOM true).
_ORCA_BOOL = _value_is_one_of(
    "true", "false", note=" (ORCA's own spelling: the value is written into the input as given)")


def _as_float_or_refuse(value: Any) -> float:
    if isinstance(value, bool):
        raise ValueError("must be a number")
    try:
        return float(str(value).strip())
    except ValueError:
        raise ValueError("must be a number") from None


def _positive_number(value: Any) -> None:
    if _as_float_or_refuse(value) <= 0:
        raise ValueError("must be a number > 0")


def _whole_number_at_least(lowest: int) -> Callable[[Any], None]:
    def _whole_check(value: Any) -> None:
        number = _as_float_or_refuse(value)
        if number != int(number) or number < lowest or "." in str(value) or "e" in str(value).lower():
            raise ValueError(f"must be a whole number >= {lowest}")
    return _whole_check


_POSITIVE_INT = _whole_number_at_least(1)
_NON_NEGATIVE_INT = _whole_number_at_least(0)


def _auto_or_positive_int(value: Any) -> None:
    if str(value).strip().lower() == "auto":
        return
    try:
        _POSITIVE_INT(value)
    except ValueError:
        raise ValueError("must be auto or a whole number >= 1") from None


def _listed_items(value: Any) -> list:
    if isinstance(value, (list, tuple)):
        return [str(v).strip() for v in value if str(v).strip()]
    return [v.strip() for v in str(value).strip().strip("[]").split(",") if v.strip()]


def _positive_int_list(value: Any) -> None:
    for item in _listed_items(value):
        try:
            _POSITIVE_INT(item)
        except ValueError:
            raise ValueError(f"must be whole numbers >= 1, comma-separated ({item!r} is not)") from None


def _triplet_sublevels(value: Any) -> None:
    for item in _listed_items(value):
        if item not in ("-1", "0", "1", "+1"):
            raise ValueError(f"must be -1, 0 and/or 1, comma-separated ({item!r} is not)")


def _qmmm_keyword(value: Any) -> None:
    if not str(value).strip().upper().startswith("QM/"):
        raise ValueError("must be an ORCA QM/MM keyword such as QM/XTB or QM/PBEH-3c")


def _text_left_to_the_catalog(value: Any) -> None:
    """Free text: what ORCA gets from it is asked of the catalog (control_orca_names)."""


Row = Tuple[str, Callable[[Any], None], Optional[Any], str, str]

_SWITCH_ALLOWED = "yes or no (true/1/on also read as yes; default {})"
_YES_NO_ALLOWED = "yes or no (anything but yes is no; default {})"
_FREE = _text_left_to_the_catalog

ADVISORY_KEYS: Tuple[Row, ...] = (
    # --- Level of theory: the ORCA ! line and the basis assignment ---------
    ("disp_corr", _FREE, "D4",
     "Dispersion correction written on the ORCA ! line after the basis (D4, D3BJ, D3ZERO, ...). "
     "The validator itself refuses a value off its list and hints when the functional has no "
     "parameters for it.",
     "D2, D3, D3BJ, D3ZERO, D30, D3TZ, D4, ABC, ATM, NOVDW, NL, SCNL (VV10), or empty"),
    ("first_coordination_sphere_metal_basisset", _SWITCH, "no",
     "yes gives the atoms bound to a metal the metal basis set too (per-atom NewGTO); in a "
     "relativistic run only the metal atoms get it (SARC is defined for heavy elements only).",
     _SWITCH_ALLOWED.format("no")),
    ("first_coordination_sphere_scale", _positive_number, 1.3,
     "Bond cut-off for the first coordination sphere: an atom is bound to a metal when closer "
     "than this factor times the sum of the covalent radii.",
     "a number > 0 (default 1.3)"),
    ("covalent_radii_source", _value_is_one_of(
        "pyykko2009", "cordero2008", note=" (anything else is read as pyykko2009)"), "pyykko2009",
     "Covalent radii that decide which atoms count as bound to a metal, for the per-atom basis "
     "assignment and the first coordination sphere.",
     "pyykko2009 (default) or cordero2008"),
    ("temperature", _positive_number, 298.15,
     "Temperature in kelvin of the frequency jobs (%freq Temp) and of the ESD rates.",
     "a number > 0 (kelvin; default 298.15)"),
    ("maxiter", _POSITIVE_INT, 125,
     "SCF iteration limit, written as %scf MaxIter into the main ORCA inputs; a value that is "
     "not a whole number writes no limit at all.",
     "a whole number >= 1 (default 125)"),
    ("qmmm_option", _qmmm_keyword, "QM/PBEH-3c",
     "QM/MM keyword put first on the ! line when the input marks a QM/MM split with '$' "
     "(with QM/XTB, CPCM is switched to ALPB).",
     "an ORCA QM/MM keyword, e.g. QM/XTB or QM/PBEH-3c (default QM/PBEH-3c)"),
    ("print_MOs", _YES_NO, "no",
     "yes adds %output print[p_mos] 1 / print[p_basis] 2 to the initial and redox inputs, so "
     "the output lists the molecular orbitals.",
     _YES_NO_ALLOWED.format("no")),
    ("print_Loewdin_population_analysis", _YES_NO, "no",
     "yes adds %output print[P_ReducedOrbPopMO_L] 1 to the initial and redox inputs: the "
     "Loewdin reduced orbital populations per MO.",
     _YES_NO_ALLOWED.format("no")),
    # --- ESD module ----------------------------------------------------------
    ("ESD_modul", _YES_NO, "no",
     "yes runs the excited-state dynamics module (states, ISCs, ICs, emission_rates) after the "
     "ground-state workflow; method=classic only.",
     _YES_NO_ALLOWED.format("no")),
    ("ESD_frequency", _SWITCH, "yes",
     "Whether the ESD state optimisations compute frequencies (the Hessians the ISC, IC and "
     "emission rates need).",
     _SWITCH_ALLOWED.format("yes")),
    ("phosp_IROOT", _positive_int_list, "1,2,3",
     "Which spin-orbit-split triplet roots the phosphorescence job (ESD(PHOSP)) computes, one "
     "subjob per root.",
     "whole numbers >= 1, comma-separated (default 1,2,3)"),
    ("phosp_keywords", _FREE, "",
     "Extra ORCA keywords for the ! line of the phosphorescence jobs, e.g. RI-SOMF(1X); written "
     "as given.",
     "ORCA simple keywords separated by spaces, or empty"),
    ("fluor_keywords", _FREE, "",
     "Extra ORCA keywords for the ! line of the fluorescence jobs (ESD(FLUOR)); written as given.",
     "ORCA simple keywords separated by spaces, or empty"),
    ("TROOTSSL", _triplet_sublevels, "-1,0,1",
     "Triplet sublevels (Ms) the ISC rates are computed for; one ISC job per sublevel.",
     "-1, 0 and/or 1, comma-separated (default -1,0,1)"),
    ("addition_S0", _FREE, "",
     "ORCA input text appended to the S0 job of the ESD module after its blocks (the older way "
     "to ask for a property; the elprop_* keys are the newer one).",
     "ORCA block text, e.g. %elprop Dipole true end, or empty"),
    ("DOHT", _ORCA_BOOL, "TRUE",
     "Herzberg-Teller term of the ESD rate calculations (%ESD DOHT), written as given.",
     "TRUE or FALSE (default TRUE)"),
    ("NACME", _ORCA_BOOL, "TRUE",
     "Non-adiabatic coupling matrix elements of the IC rate jobs (%tddft NACME), written as "
     "given.",
     "TRUE or FALSE (default TRUE)"),
    ("ETF", _ORCA_BOOL, "TRUE",
     "Electron-translation factors of the IC rate jobs (%tddft ETF), written as given.",
     "TRUE or FALSE (default TRUE)"),
    ("ESD_PHOSP_DOSOC", _value_is_one_of("true", "false", "yes", "no", "1", "0"), "TRUE",
     "Whether the phosphorescence jobs include spin-orbit coupling (%tddft DoSOC); the TD-DFT "
     "switch reader refuses a typo instead of reading it as false.",
     "true or false (yes/no and 1/0 also read; default TRUE)"),
    ("ESD_FLUOR_IROOT", _POSITIVE_INT, None,
     "Which singlet root the fluorescence job starts from; unset, the root of the initial "
     "state (S1 gives 1).",
     "a whole number >= 1, or unset (the initial state's root)"),
    ("ESD_IC_NROOTS", _POSITIVE_INT, None,
     "Number of TD-DFT roots of the IC rate jobs; unset, TDDFT_nroots is used.",
     "a whole number >= 1, or unset (TDDFT_nroots)"),
    ("ESD_LINES", _value_is_one_of("DELTA", "LORENTZ", "GAUSS", "VOIGT"), "LORENTZ",
     "Line shape of the ESD spectra and rates (%ESD LINES): DELTA, LORENTZ, GAUSS or VOIGT, the "
     "four of the ORCA 6.1 manual's ESD section.",
     "DELTA, LORENTZ, GAUSS or VOIGT (default LORENTZ)"),
    ("ESD_LINEW", _positive_number, 50,
     "Line width in cm-1 of the ESD line shape (%ESD LINEW).",
     "a number > 0 (cm-1; default 50)"),
    ("ESD_INLINEW", _positive_number, 250,
     "Inhomogeneous (Gaussian) line width in cm-1 of the ESD line shape (%ESD INLINEW).",
     "a number > 0 (cm-1; default 250)"),
    ("ESD_NPOINTS", _auto_or_positive_int, "auto",
     "Points of the ESD time grid (%ESD NPOINTS); auto leaves the grid to ORCA, which fits it "
     "to the line width.",
     "auto (default) or a whole number >= 1"),
    ("ESD_MAXTIME", _auto_or_positive_int, "auto",
     "Length of the ESD time grid (%ESD MAXTIME); auto leaves it to ORCA, which fits it to the "
     "line width.",
     "auto (default) or a whole number >= 1"),
    ("hybrid1_geom_MaxIter", _POSITIVE_INT, 60,
     "Geometry-optimisation cycle limit of the hybrid1 ESD mode's excited-state optimisations.",
     "a whole number >= 1 (default 60)"),
    ("calc_prop_of_interest", _SWITCH, "no",
     "yes appends the property jobs of properties_of_interest (IP, EA) to the inputs of the "
     "classic workflow.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_Dipole", _SWITCH, "no",
     "yes adds Dipole true to the %elprop block of the ESD S0 job.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_Quadrupole", _SWITCH, "no",
     "yes adds Quadrupole true to the %elprop block of the ESD S0 job.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_Hyperpol", _SWITCH, "no",
     "yes adds Hyperpol true (the static hyperpolarizability) to the %elprop block of the ESD "
     "S0 job.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_Polar", _SWITCH, "no",
     "yes adds Polar true (the polarizability) to the %elprop block of the ESD S0 job; the "
     "PolarVelocity, PolarDipQuad and PolarQuadQuad keys act only with it.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_PolarVelocity", _SWITCH, "no",
     "With elprop_Polar=yes, adds PolarVelocity true to the %elprop block of the ESD S0 job.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_PolarDipQuad", _SWITCH, "no",
     "With elprop_Polar=yes, adds PolarDipQuad true to the %elprop block of the ESD S0 job.",
     _SWITCH_ALLOWED.format("no")),
    ("elprop_PolarQuadQuad", _SWITCH, "no",
     "With elprop_Polar=yes, adds PolarQuadQuad true to the %elprop block of the ESD S0 job.",
     _SWITCH_ALLOWED.format("no")),
    # --- deltaSCF ----------------------------------------------------------
    ("deltaSCF_DOMOM", _ORCA_BOOL, "true",
     "Maximum-overlap method of the deltaSCF excited states (%scf DOMOM), written as given.",
     "true or false (default true)"),
    ("deltaSCF_PMOM", _ORCA_BOOL, "false",
     "Projected MOM variant of the deltaSCF excited states (%scf pmom), written as given.",
     "true or false (default false)"),
    ("deltaSCF_keepinitialref", _ORCA_BOOL, "true",
     "Whether MOM keeps the initial reference orbitals (%scf keepinitialref), written as given.",
     "true or false (default true)"),
    ("deltaSCF_keywords", _FREE, "FreezeAndRelease",
     "Extra ORCA keywords for the ! line of the deltaSCF jobs; written as given.",
     "ORCA simple keywords separated by spaces (default FreezeAndRelease), or empty"),
    ("deltaSCF_maxiter", _POSITIVE_INT, 300,
     "SCF iteration limit of the deltaSCF jobs (%scf MaxIter).",
     "a whole number >= 1 (default 300)"),
    ("deltaSCF_SOSCFConvFactor", _positive_number, 500,
     "SOSCF start factor of the deltaSCF jobs (%scf SOSCFConvFactor).",
     "a number > 0 (default 500)"),
    ("deltaSCF_SOSCFMaxStep", _positive_number, 0.1,
     "Largest SOSCF step of the deltaSCF jobs (%scf SOSCFMaxStep).",
     "a number > 0 (default 0.1)"),
    # --- Resources, timeouts, recovery --------------------------------------
    ("input_file", _FREE, "input.txt",
     "The file next to CONTROL.txt that holds the start structure: coordinates or a SMILES.",
     "a file name (default input.txt)"),
    ("parallel_workflows", _value_is_one_of(
        "yes", "no", "true", "false", "on", "off", "1", "0", "auto", "enable", "enabled",
        "disable", "disabled", note=" (anything else is read as auto)"), "yes",
     "Whether independent workflow jobs run side by side (yes), one after another (no), or as "
     "the scheduler decides (auto).",
     "yes, no or auto (enable/disable, true/false, on/off, 1/0 also read; default yes)"),
    ("pal_jobs", _POSITIVE_INT, 4,
     "Most ORCA jobs that run at the same time; the PAL cores are shared between them.",
     "a whole number >= 1 (default 4)"),
    ("enable_job_timeouts", _SWITCH, "no",
     "yes stops an ORCA job whose computing time (CPU time per core) passes its limit, and any "
     "job after ten times its limit in wall-clock time (the only limit where DELFIN cannot see "
     "the job's processes). Not set means off. No job declares its kind yet, so each gets the "
     "largest of the four *_timeout_hours.",
     _SWITCH_ALLOWED.format("no")),
    ("job_timeout_hours", _positive_number, 36,
     "Computing-time limit in hours of an ORCA job that declares no kind (all at present); it "
     "gets the largest of this and the opt/frequency/sp limits (with enable_job_timeouts=yes).",
     "a number > 0 (hours; default 36)"),
    ("opt_timeout_hours", _positive_number, 14,
     "Computing-time limit in hours of a job declared a geometry optimisation; at present it only raises the "
     "limit of undeclared jobs (with enable_job_timeouts=yes).",
     "a number > 0 (hours; default 14)"),
    ("frequency_timeout_hours", _positive_number, 36,
     "Computing-time limit in hours of a job declared a frequency job; at present it only raises the "
     "limit of undeclared jobs (with enable_job_timeouts=yes).",
     "a number > 0 (hours; default 36)"),
    ("sp_timeout_hours", _positive_number, 3,
     "Computing-time limit in hours of a job declared a single point; at present it only raises the "
     "limit of undeclared jobs (with enable_job_timeouts=yes).",
     "a number > 0 (hours; default 3)"),
    ("enable_auto_recovery", _SWITCH, "yes",
     "yes lets DELFIN restart a failed ORCA job with a changed setting instead of giving up.",
     _SWITCH_ALLOWED.format("yes")),
    ("max_recovery_attempts", _NON_NEGATIVE_INT, 3,
     "Most restarts per error type of one failed ORCA job (with enable_auto_recovery=yes).",
     "a whole number >= 0 (default 3)"),
    ("enable_adaptive_parallelism", _SWITCH, "yes",
     "yes lets the job scheduler lower the parallelism when jobs fail often (its failure-rate "
     "check).",
     _SWITCH_ALLOWED.format("yes")),
    ("enable_performance_metrics", _SWITCH, "yes",
     "yes writes performance_metrics_*.txt with the run time of every job.",
     _SWITCH_ALLOWED.format("yes")),
    ("IMAG", _ONLY_YES_NO, "yes",
     "yes takes structures with imaginary frequencies off the saddle (the IMAG_* keys). Two "
     "readers disagree on other spellings, so only yes and no are safe.",
     "yes or no (default yes)"),
    ("IMAG_optimize_candidates", _SWITCH, "no",
     "yes optimises each displaced IMAG candidate instead of computing a single point at it.",
     _SWITCH_ALLOWED.format("no")),
    ("XTB_SOLVATOR", _ONLY_YES_NO, "no",
     "yes surrounds the start structure with explicit solvent molecules (xTB solvator) before "
     "the DFT steps. Two readers disagree on other spellings, so only yes and no are safe.",
     "yes or no (default no)"),
)

#: Keys only the ESD module reads (delfin/esd_input_generator.py): with
#: ESD_modul off they are inert, and a note about them would be noise.
ESD_ONLY_KEYS = frozenset({
    "ESD_frequency", "phosp_IROOT", "phosp_keywords", "fluor_keywords", "TROOTSSL",
    "addition_S0", "DOHT", "NACME", "ETF", "ESD_PHOSP_DOSOC", "ESD_FLUOR_IROOT",
    "ESD_IC_NROOTS", "ESD_LINES", "ESD_LINEW", "ESD_INLINEW", "ESD_NPOINTS", "ESD_MAXTIME",
    "hybrid1_geom_MaxIter", "elprop_Dipole", "elprop_Quadrupole", "elprop_Hyperpol",
    "elprop_Polar", "elprop_PolarVelocity", "elprop_PolarDipQuad", "elprop_PolarQuadQuad",
})

#: Keys only the deltaSCF states of the ESD module read (ESD_modus deltaSCF
#: or hybrid1).
DELTASCF_ONLY_KEYS = frozenset({
    "deltaSCF_DOMOM", "deltaSCF_PMOM", "deltaSCF_keepinitialref", "deltaSCF_keywords",
    "deltaSCF_maxiter", "deltaSCF_SOSCFConvFactor", "deltaSCF_SOSCFMaxStep",
})


def inert_keys(config: Any) -> frozenset:
    """The keys of the two tables above that no job of this CONTROL reads, so get no note."""
    if str(config.get("ESD_modul", "no")).strip().lower() != "yes":
        return ESD_ONLY_KEYS | DELTASCF_ONLY_KEYS
    if str(config.get("ESD_modus", "tddft")).strip().lower() not in ("deltascf", "hybrid1"):
        return DELTASCF_ONLY_KEYS
    return frozenset()


__all__ = ["ADVISORY_KEYS", "ESD_ONLY_KEYS", "DELTASCF_ONLY_KEYS", "inert_keys"]
