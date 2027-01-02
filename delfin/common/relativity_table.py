"""Every scalar-relativistic treatment ORCA 6.1.1 offers, in one table.

One place answers which Hamiltonians exist, the keyword each writes on the
"!" line, which basis family fits it, which CONTROL values are refused and
why, which spin-orbit operators exist, and which bases DELFIN writes when
the CONTROL leaves them at the template. The writers (through
:mod:`delfin.utils`), the CONTROL validator, the run's start check, the
agent lints and the docs read it; nothing else keeps its own list.

Every entry was run through ORCA 6.1.1 (probe IDs in the comments: the
study of 2026-12-26, inventory and inputs kept with the project notes).

Hamiltonians (ORCA manual 6.1, section "Relativistic effects"):

* ZORA, IORA -- zeroth- and infinite-order regular approximation. ORCA has
  no IORA-contracted bases; IORA runs on the ZORA families (probes A02,
  F02, F13, G02 ran on ZORA-def2 / SARC-ZORA).
* DKH (= DKH2), DKH1 -- Douglas-Kroll-Hess to second / first order. DKH2
  writes the keyword DKH, as DELFIN always did. Third order does not exist
  in ORCA 6.1.1 (A17, A27 stop).
* X2C, DLU-X2C -- exact two-component, the second with the diagonal local
  approximation to the unitary decoupling (A07, F05, F14, G06; 0.03 mEh from
  full X2C on [PdCl4]2-). ORCA stops when the one-centre approximation is
  asked for with either (A09, A31, B15).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple


@dataclass(frozen=True)
class Hamiltonian:
    value: str            # the CONTROL value, as stored
    keyword: str          # what goes on the "!" line
    family: str           # basis family: "ZORA", "DKH" or "X2C"
    one_center_ok: bool   # ORCA runs Rel1C with it
    probes: Tuple[str, ...]


HAMILTONIANS: Dict[str, Hamiltonian] = {h.value: h for h in (
    Hamiltonian("ZORA", "ZORA", "ZORA", True, ("A01", "F01", "F06", "G01")),
    Hamiltonian("IORA", "IORA", "ZORA", True, ("A02", "F02", "F13", "G02")),
    Hamiltonian("DKH", "DKH", "DKH", True, ("A03", "F03", "F12", "G03")),
    Hamiltonian("DKH2", "DKH", "DKH", True, ("A05",)),
    Hamiltonian("DKH1", "DKH1", "DKH", True, ("A04", "F09", "F16", "G07")),
    Hamiltonian("X2C", "X2C", "X2C", False, ("A06", "F04", "F07", "F17", "G04")),
    Hamiltonian("DLU-X2C", "DLU-X2C", "X2C", False, ("A07", "F05", "F14", "G06")),
)}

#: Every simple keyword that sets a scalar-relativistic Hamiltonian in ORCA
#: 6.1.1 (DKH2 is a keyword of its own too, A05).
HAMILTONIAN_KEYWORDS = frozenset({h.keyword for h in HAMILTONIANS.values()} | {"DKH2"})

#: The keyword a "!" line names -> the CONTROL value that writes it.
KEYWORD_TO_VALUE = {"ZORA": "ZORA", "IORA": "IORA", "DKH": "DKH", "DKH1": "DKH1",
                    "DKH2": "DKH2", "X2C": "X2C", "DLU-X2C": "DLU-X2C"}

NONE_WORDS = frozenset({"NONE", "NO"})

OFFERED = "none, ZORA, IORA, DKH (= DKH2), DKH1, X2C and DLU-X2C"

_LEGACY_RI = ("This legacy RI variant was removed from ORCA 6; use ZORA or IORA.")
#: Values a CONTROL may hold that ORCA 6.1.1 does not run, with the reason.
REFUSED: Dict[str, str] = {
    "DKH3": "ORCA implements DKH to second order only (DKH3 bases exist, the Hamiltonian "
            "does not).",
    "DKH4": "ORCA implements DKH to second order only.",
    "ZORA/RI": _LEGACY_RI,
    "IORA/RI": _LEGACY_RI,
    "IORAMM/RI": _LEGACY_RI,
    # user decision 8 (2026-12-26): undocumented, refused
    "IORAMM": "IORAmm is not documented in the ORCA 6.1 manual: the keyword is unknown to "
              "ORCA and only an undocumented %rel setting runs it, so DELFIN does not offer "
              "it; use IORA.",
    "NESC": "NESC is not part of ORCA 6 (it stops inside the relativistic module).",
    "RESC": "RESC is not part of ORCA 6.",
}


def refusal_message(value: Any) -> str:
    """The validator's text for a relativity value ORCA 6.1.1 does not offer."""
    text = str(value).strip()
    reason = REFUSED.get(text.upper().replace(" ", ""),
                         "not a relativistic Hamiltonian ORCA knows.")
    return f"relativity={text}: ORCA 6.1.1 offers {OFFERED}. {reason}"


def canonical_relativity(value: Any) -> str:
    """``none`` or a key of HAMILTONIANS; ValueError with the refusal text otherwise."""
    text = "" if value is None else str(value).strip()
    upper = text.upper()
    if not upper or upper in NONE_WORDS:
        return "none"
    if upper in HAMILTONIANS:
        return upper
    raise ValueError(refusal_message(text))


def hamiltonian_of(config: Mapping[str, Any]) -> Optional[Hamiltonian]:
    """The Hamiltonian a configuration asks for; None for none or a value it does not know.

    Lenient on purpose: the validator refuses an unknown value before a run
    starts, and a writer handed one writes no Hamiltonian, as before.
    """
    upper = str(config.get("relativity", "none") or "").strip().upper()
    return HAMILTONIANS.get(upper)


# ---- one-centre approximation (relativity_one_center) -----------------------

#: relativity_one_center value -> keyword after the Hamiltonian (probes A10,
#: A11, G09, G10). Empty: ORCA's own choice (one-centre for gradients and
#: Hessians of ZORA/IORA/DKH, the full treatment for single points).
ONE_CENTER_KEYWORDS = {"on": "Rel1C", "off": "RelFull"}


def canonical_one_center(value: Any) -> str:
    text = "" if value is None else str(value).strip().lower()
    if text in ("", "auto"):
        return ""
    if text in ("on", "yes", "true", "1"):
        return "on"
    if text in ("off", "no", "false", "0"):
        return "off"
    raise ValueError("must be on, off, or empty (ORCA's choice)")


def rel_line_keywords(config: Mapping[str, Any]) -> str:
    """The relativistic words of a "!" line: the Hamiltonian keyword, then
    Rel1C/RelFull when relativity_one_center asks for it ("" without a
    Hamiltonian)."""
    hamiltonian = hamiltonian_of(config)
    if hamiltonian is None:
        return ""
    try:
        one_center = canonical_one_center(config.get("relativity_one_center"))
    except ValueError:
        one_center = ""
    extra = ONE_CENTER_KEYWORDS.get(one_center, "")
    return f"{hamiltonian.keyword} {extra}" if extra else hamiltonian.keyword


# ---- bases a CONTROL did not set follow the Hamiltonian (user decision 1) ----

REL_BASIS_KEYS = ("main_basisset_rel", "metal_basisset_rel", "aux_jk_rel")

#: What the shipped template writes for the *_rel keys (define.py). A value
#: equal to it, or empty, counts as not set.
TEMPLATE_REL_BASES = {"main_basisset_rel": "ZORA-def2-SVP",
                      "metal_basisset_rel": "SARC-ZORA-TZVP",
                      "aux_jk_rel": "SARC/J"}

#: The bases of each family at the template's level (main SVP, metal TZVP).
FAMILY_REL_BASES = {
    "ZORA": {"main_basisset_rel": "ZORA-def2-SVP", "metal_basisset_rel": "SARC-ZORA-TZVP",
             "aux_jk_rel": "SARC/J"},
    "DKH": {"main_basisset_rel": "DKH-def2-SVP", "metal_basisset_rel": "SARC-DKH-TZVP",
            "aux_jk_rel": "SARC/J"},
    "X2C": {"main_basisset_rel": "x2c-SVPall", "metal_basisset_rel": "x2c-TZVPall",
            "aux_jk_rel": "x2c/J"},
}

RELATIVITY_BASIS_VALUES = ("auto", "as_given")


def canonical_relativity_basis(value: Any) -> str:
    text = "" if value is None else str(value).strip().lower().replace("-", "_")
    if text in ("", "auto"):
        return "auto"
    if text in ("as_given", "asgiven"):
        return "as_given"
    raise ValueError("must be auto (bases you did not set follow the Hamiltonian) or as_given")


def rel_basis_is_set(key: str, value: Any) -> bool:
    """A *_rel value the person chose: neither empty nor the template's."""
    text = str(value or "").strip()
    return bool(text) and text.lower() != TEMPLATE_REL_BASES[key].lower()


def rel_bases(config: Mapping[str, Any]) -> Dict[str, str]:
    """The *_rel bases DELFIN writes under the configured Hamiltonian.

    ZORA and IORA: the values as given (byte-identical to before). DKH*,
    X2C*: a value that is empty or the template's follows the Hamiltonian
    (FAMILY_REL_BASES); an empty metal_basisset_rel or aux_jk_rel stays
    empty, as before (the metal then takes the main basis, ORCA's AuxJ
    default applies). relativity_basis=as_given turns this off. An empty
    main_basisset_rel is ZORA-def2-SVP under ZORA, as before.
    """
    hamiltonian = hamiltonian_of(config)
    raw = {key: str(config.get(key, "") or "").strip() for key in REL_BASIS_KEYS}
    family = hamiltonian.family if hamiltonian else "ZORA"
    try:
        mode = canonical_relativity_basis(config.get("relativity_basis"))
    except ValueError:
        mode = "auto"
    out = dict(raw)
    if family != "ZORA" and mode == "auto":
        for key in REL_BASIS_KEYS:
            if rel_basis_is_set(key, raw[key]):
                continue
            if raw[key] or key == "main_basisset_rel":
                out[key] = FAMILY_REL_BASES[family][key]
    if not out["main_basisset_rel"]:
        out["main_basisset_rel"] = FAMILY_REL_BASES["ZORA"]["main_basisset_rel"]
    return out


def matched_bases_note(config: Mapping[str, Any]) -> Optional[str]:
    """One line naming the bases that followed the Hamiltonian, or None."""
    hamiltonian = hamiltonian_of(config)
    if hamiltonian is None or hamiltonian.family == "ZORA":
        return None
    resolved = rel_bases(config)
    changed = [(key, resolved[key]) for key in REL_BASIS_KEYS
               if resolved[key] != str(config.get(key, "") or "").strip()]
    if not changed:
        return None
    label = {"main_basisset_rel": "main", "metal_basisset_rel": "metal", "aux_jk_rel": "aux"}
    names = ", ".join(f"{label[key]} {value}" for key, value in changed)
    # user decision 9 (2026-12-26): say that the template's bases were replaced
    return (f"relativity={hamiltonian.value}: template ZORA bases replaced by "
            f"{hamiltonian.family} bases ({names}); to keep them set "
            f"relativity_basis=as_given")


def basis_family(name: Any) -> Optional[str]:
    """The Hamiltonian family a basis is contracted for: ZORA, DKH, X2C, "def2"
    (the non-relativistic def2 family with its ECP) or None (not known, or an
    auxiliary set that fits several)."""
    upper = str(name or "").strip().upper()
    if not upper or upper in ("AUTOAUX", "SARC/J"):
        return None
    if "ZORA" in upper:
        return "ZORA"
    if ("DKH" in upper or upper.endswith(("-DK", "-DK3")) or upper.startswith("ANO-RCC")):
        return "DKH"
    if upper.startswith("X2C"):
        return "X2C"
    if upper.startswith(("DEF2", "MA-DEF2", "DHF-")):
        return "def2"
    return None


# ---- element coverage (orca_exportbasis, ORCA 6.1.1) -------------------------

_H_KR = (1, 36)
_H_RN = (1, 86)
#: basis-name prefix (upper case) -> covered Z ranges. Read from
#: orca_exportbasis; a name not listed is not judged.
_COVERAGE: Tuple[Tuple[str, Tuple[Tuple[int, int], ...]], ...] = (
    ("SARC2-", ((57, 71),)),                      # SARC2-ZORA/DKH-QZV(P): La-Lu
    ("SARC-ZORA-SVP", ((72, 80),)), ("SARC-DKH-SVP", ((72, 80),)),   # Hf-Hg
    # SARC-ZORA/DKH-TZVP(P): Rb-Lr without Fr and Ra (orca_exportbasis, review)
    ("SARC-", ((37, 86), (89, 103))),
    ("ZORA-DEF2-", (_H_KR,)), ("DKH-DEF2-", (_H_KR,)),
    ("MA-ZORA-DEF2-", (_H_KR,)), ("MA-DKH-DEF2-", (_H_KR,)),
    ("ZORA-", (_H_KR,)), ("DKH-", (_H_KR,)),      # old-ZORA-SVP etc.
    ("X2C-", (_H_RN,)),                           # x2c-*all: H-Rn
    ("ANO-RCC", ((1, 96),)),                      # H-Cm
    ("DEF2-", (_H_RN,)), ("MA-DEF2-", (_H_RN,)),
)
_AUX_COVERAGE = {"SARC/J": ((1, 86), (89, 103)), "X2C/J": (_H_RN,),
                 "DEF2/J": ((1, 103),), "DEF2/JK": ((1, 103),)}


def basis_covers(name: Any, z: int) -> Optional[bool]:
    """Whether ORCA 6.1.1 has ``name`` for element ``z``; None when not known."""
    upper = str(name or "").strip().upper()
    ranges = _AUX_COVERAGE.get(upper)
    if ranges is None:
        ranges = next((rng for prefix, rng in _COVERAGE if upper.startswith(prefix)), None)
    if ranges is None:
        return None
    return any(first <= z <= last for first, last in ranges)


def family_covers(family: str, z: int) -> bool:
    """Whether the family has any orbital basis for element ``z`` in ORCA 6.1.1."""
    if family == "X2C":
        return z <= 86
    if family == "ZORA":
        return z <= 36 or 37 <= z <= 103 and z not in (87, 88)
    if family == "DKH":
        return z <= 103
    return True


#: ECP-fitted auxiliary sets: with an all-electron heavy atom ORCA only warns
#: and the RI-J energy is off by ~190 Eh (probes C04, A37).
ECP_FITTED_AUX = frozenset({"DEF2/J", "DEF2/JK"})


# ---- spin-orbit coupling ------------------------------------------------------

#: soc_operator values (canonical spelling = ORCA keyword, probes E07-E14,
#: E22, E23). Empty: ORCA's default, RI-SOMF(1X) with RI.
SOC_OPERATORS = ("RI-SOMF(1X)", "SOMF(1X)", "RI-SOMF", "SOMF", "RI-SOMF(4X)", "SOMF(4X)",
                 "RI-SOMF(4XS)", "SOMF(4XS)", "VEFF-SOC", "VEFF(-2X)-SOC", "ZEFF-SOC")
_SOC_BY_UPPER = {op.upper(): op for op in SOC_OPERATORS}
REFUSED_SOC = {"AMFI": "soc_operator=AMFI was removed from ORCA (it stops); use RI-SOMF(1X)."}


def canonical_soc_operator(value: Any) -> str:
    text = "" if value is None else str(value).strip()
    if not text:
        return ""
    upper = text.upper()
    if upper in _SOC_BY_UPPER:
        return _SOC_BY_UPPER[upper]
    if upper in REFUSED_SOC:
        raise ValueError(REFUSED_SOC[upper])
    raise ValueError("must be one of " + ", ".join(SOC_OPERATORS) + ", or empty (ORCA's "
                     "default RI-SOMF(1X))")


def soc_keyword(config: Mapping[str, Any]) -> str:
    """The SOC operator keyword of a spin-orbit job, or "" (ORCA's default)."""
    try:
        return canonical_soc_operator(config.get("soc_operator"))
    except ValueError:
        return ""


def soc_words_in(text: Any) -> List[str]:
    """The SOC operator keywords in a free keyword text (phosp_keywords)."""
    return [w for w in str(text or "").split() if w.upper() in _SOC_BY_UPPER or w.upper() == "AMFI"]


# ---- what a CONTROL asks for ---------------------------------------------------

def _truthy(value: Any) -> bool:
    return str(value or "").strip().lower() in ("yes", "true", "1", "on", "y")


def _items(value: Any) -> List[str]:
    if isinstance(value, (list, tuple)):
        return [str(v).strip() for v in value if str(v).strip()]
    text = str(value or "").strip().strip("[]")
    return [t.strip().strip("'\"") for t in text.split(",") if t.strip().strip("'\"")]


def soc_requests(config: Mapping[str, Any]) -> List[str]:
    """What in the CONTROL needs spin-orbit integrals, in words ([] = nothing)."""
    out = []
    if _truthy(config.get("TDDFT_SOC")):
        out.append("TDDFT_SOC=true")
    if _truthy(config.get("ESD_modul")):
        iscs = _items(config.get("ISCs"))
        if iscs:
            out.append("ESD ISC " + ", ".join(iscs))
        rates = [r.lower() for r in _items(config.get("emission_rates"))]
        dosoc = str(config.get("ESD_PHOSP_DOSOC", "TRUE") or "TRUE").strip().lower()
        if "p" in rates and dosoc not in ("false", "no", "0", "off"):
            out.append("ESD phosphorescence (ESD_PHOSP_DOSOC=true)")
    return out


def _uses_soc_operator(config: Mapping[str, Any]) -> bool:
    if not _truthy(config.get("ESD_modul")):
        return False
    rates = [r.lower() for r in _items(config.get("emission_rates"))]
    return bool(_items(config.get("ISCs"))) or "p" in rates


# ---- checks ---------------------------------------------------------------------

def control_findings(config: Mapping[str, Any]) -> Tuple[List[str], List[str]]:
    """(errors, warnings) the CONTROL alone decides, before any geometry is read.

    The values themselves (relativity, relativity_basis, relativity_one_center,
    soc_operator) are coerced by their field specs; this checks how they
    combine.
    """
    errors: List[str] = []
    warnings: List[str] = []
    hamiltonian = hamiltonian_of(config)
    try:
        one_center = canonical_one_center(config.get("relativity_one_center"))
    except ValueError:
        one_center = ""
    if hamiltonian is not None and one_center == "on" and not hamiltonian.one_center_ok:
        errors.append(
            f"relativity_one_center=on with {hamiltonian.value}: ORCA 6.1.1 stops in the property "
            f"integrals (unitary-matrix response is not implemented with the one-centre "
            f"approximation). X2C needs no one-centre approximation: its gradients are analytic.")
    if hamiltonian is not None and one_center == "off" and hamiltonian.one_center_ok:
        warnings.append(
            f"relativity_one_center=off: ORCA still uses the one-centre approximation for "
            f"{hamiltonian.value} gradients and Hessians (OPT, FREQ); only single points run "
            f"without it.")
    soc_free = soc_words_in(config.get("phosp_keywords"))
    if any(w.upper() == "AMFI" for w in soc_free):
        errors.append("phosp_keywords: AMFI was removed from ORCA (it stops); use "
                      "soc_operator=RI-SOMF(1X).")
    if soc_keyword(config) and soc_free:
        # ORCA does not stop on two operators: it runs one of them without a word
        # (review probe P5, RI-SOMF(1X) and VEFF-SOC on one line: VEFF-SOC ran)
        free = " ".join(soc_free)
        errors.append(f"soc_operator={soc_keyword(config)} and phosp_keywords={free} both name "
                      f"a spin-orbit operator; ORCA then uses only one of them and says nothing "
                      f"about the other. Keep soc_operator and remove {free} from "
                      f"phosp_keywords.")
    if soc_keyword(config) and not _uses_soc_operator(config):
        warnings.append(f"soc_operator={soc_keyword(config)}: it is written on the ESD ISC and "
                        f"phosphorescence jobs only, and this CONTROL runs neither.")
    if hamiltonian is None:
        # an actinide named by the CONTROL's SMILES: the run would keep ZORA bases
        # without a Hamiltonian (the start check says it again on the geometry)
        smiles = str(config.get("SMILES", "") or "").strip()
        if smiles:
            from delfin.utils import smiles_transition_metals

            note = none_without_def2_note(smiles_transition_metals(smiles), config)
            if note:
                warnings.append(note)
        return errors, warnings
    if hamiltonian.value == "DKH1":
        warnings.append("relativity=DKH1: first-order DKH lacks the second-order terms; DKH2 "
                        "(relativity=DKH) is the standard.")
    if hamiltonian.value == "IORA":
        warnings.append("relativity=IORA: ORCA has no IORA-contracted bases; the ZORA families "
                        "are used.")
    resolved = rel_bases(config)
    try:
        as_given = canonical_relativity_basis(config.get("relativity_basis")) == "as_given"
    except ValueError:
        as_given = False
    for key in REL_BASIS_KEYS:
        value = resolved[key]
        family = basis_family(value)
        if family in (None, hamiltonian.family):
            continue
        if family == "def2":
            continue   # an ECP basis under a Hamiltonian: the start check (R2) decides
        matched = FAMILY_REL_BASES[hamiltonian.family][key]
        why = (f"It is kept because relativity_basis=as_given; relativity_basis=auto would "
               f"write {matched}." if as_given else
               f"It is kept because CONTROL sets it (relativity_basis=auto replaces only the "
               f"template's ZORA bases); the {hamiltonian.family} basis is {matched}.")
        warnings.append(
            f"{key}={value} is contracted for {family}, the job runs {hamiltonian.value}: "
            f"absolute energies shift by Eh, relative ones are not guaranteed. {why}")
    if hamiltonian.family == "X2C" and resolved["aux_jk_rel"].upper() == "SARC/J":
        warnings.append(f"aux_jk_rel=SARC/J with {hamiltonian.value}: x2c/J is the matching set "
                        f"(0.3 mEh difference in the probe).")
    return errors, warnings


def _z(symbol: str) -> Optional[int]:
    from delfin.utils import _ATOM_ELECTRONS

    return _ATOM_ELECTRONS.get(str(symbol or "").strip().capitalize())


def _family_bases_for(family: str, z: int) -> str:
    if family == "X2C":
        return "x2c-SVPall ... x2c-QZVPPall (H-Rn)"
    if z <= 36:
        return f"{family}-def2-SVP ... {family}-def2-QZVPP (H-Kr)"
    return f"SARC-{family}-TZVP, SARC-{family}-TZVPP (Rb-Lr except Fr and Ra)"


def atom_bases(elements: Iterable[str], metals: Sequence[str],
               config: Mapping[str, Any]) -> Dict[str, str]:
    """element -> the orbital basis DELFIN gives it (the main basis, or the
    per-atom metal basis on a metal), as the writers resolve them."""
    from delfin import utils

    main, metal = utils.set_main_basisset(list(metals), dict(config), log_note=False)
    metal_syms = {str(m).strip().capitalize() for m in metals}
    out = {}
    for element in elements:
        el = str(element).strip().capitalize()
        if el in metal_syms and metal:
            out[el] = utils.metal_basis_for_element(el, metal, list(metals), dict(config))
        else:
            out[el] = main
    return out


def system_findings(elements: Iterable[str], metals: Sequence[str],
                    config: Mapping[str, Any]) -> Tuple[List[str], List[str]]:
    """(errors, warnings) for a CONTROL on a known system, before any input is written.

    ``elements`` are the element symbols of the geometry, ``metals`` the
    transition metals DELFIN found in it (utils.search_transition_metals).
    Each error is a combination ORCA 6.1.1 stops on or silently computes
    wrongly (probe IDs in the comments).
    """
    from delfin import utils

    errors: List[str] = []
    warnings: List[str] = []
    elements = list(dict.fromkeys(str(e).strip().capitalize() for e in elements if str(e).strip()))
    metals = list(metals or [])
    rel_token = utils.select_rel_and_aux(metals, dict(config))[0]
    hamiltonian = hamiltonian_of(config) if rel_token else None
    bases = atom_bases(elements, metals, config)
    ecp_atoms = [el for el, basis in bases.items()
                 if basis_family(basis) == "def2" and (_z(el) or 0) >= 37 and (_z(el) or 0) <= 86]
    if hamiltonian is not None:
        if ecp_atoms:
            # C01-C03: ORCA stops on "Relativistic option & ECP basis found"
            names = ", ".join(f"{el} ({bases[el]})" for el in ecp_atoms)
            errors.append(
                f"{', '.join(ecp_atoms)} would get an ECP ({names}) while the jobs run "
                f"{hamiltonian.value}; ORCA stops on this combination. Under {hamiltonian.value} "
                f"every atom needs an all-electron basis: remove the def2 basis for these atoms "
                f"or use relativity=none.")
        aux = utils.select_rel_and_aux(metals, dict(config))[1]
        heavy_ae = [el for el in elements if (_z(el) or 0) > 36 and el not in ecp_atoms]
        if str(aux).strip().upper() in ECP_FITTED_AUX and heavy_ae:
            fitting = "x2c/J" if hamiltonian.family == "X2C" else "SARC/J"
            errors.append(
                f"aux_jk_rel={aux} is fitted for ECP cores; with all-electron "
                f"{', '.join(heavy_ae)} the RI-J energy is wrong by about 190 Eh (ORCA only "
                f"warns). Use {fitting} or AutoAux.")
        for el in elements:
            z = _z(el)
            if z is None or el in ecp_atoms:
                continue
            basis = bases.get(el, "")
            covered = basis_covers(basis, z)
            if covered is None or covered:
                continue
            if not family_covers(hamiltonian.family, z):
                hint = "" if hamiltonian.family == "X2C" or z > 86 else \
                    "; X2C covers it with x2c-*all"
                errors.append(
                    f"{hamiltonian.value}: ORCA 6.1.1 has no {hamiltonian.family} basis for {el}. "
                    f"DKH covers it with ANO-RCC (H-Cm){hint}.")
                continue
            errors.append(
                f"{hamiltonian.value}: {el} has no basis: {basis} does not cover {el}, and no "
                f"per-atom basis covers it. Bases of the {hamiltonian.family} family that do: "
                f"{_family_bases_for(hamiltonian.family, z)}.")
    else:
        # the same RI-J error without a Hamiltonian (review probe P7: HI with
        # x2c-SVPall, -6910.8657 Eh with def2/J against -6728.9541 Eh with x2c/J).
        # Only atoms whose basis is known to be all-electron are judged, so the
        # default none run (def2 + ECP) and a -PP basis stay silent.
        aux = utils.select_rel_and_aux(metals, dict(config))[1]
        heavy_ae = [el for el in elements if (_z(el) or 0) > 36
                    and basis_family(bases.get(el)) in ("ZORA", "DKH", "X2C")]
        if str(aux).strip().upper() in ECP_FITTED_AUX and heavy_ae:
            key = ("aux_jk_rel" if utils._should_use_rel(metals)
                   and not utils.relativity_none_uses_def2_ecp(metals, dict(config))
                   else "aux_jk")
            x2c = any(basis_family(bases.get(el)) == "X2C" for el in heavy_ae)
            names = ", ".join(f"{el} ({bases[el]})" for el in heavy_ae)
            errors.append(
                f"{key}={aux} is fitted for ECP cores; with all-electron {names} the RI-J "
                f"energy is wrong by about 180 Eh (HI, probe P7; ORCA only warns). Use "
                f"{'x2c/J' if x2c else 'SARC/J'} or AutoAux.")
    requests = soc_requests(config)
    if requests and ecp_atoms:
        heavy = [m for m in metals if m in ecp_atoms]
        why = (f"relativity=none with {', '.join(heavy)}" if heavy
               else f"def2 main basis on {', '.join(ecp_atoms)}")
        what = "; ".join(requests)
        atoms = ", ".join(ecp_atoms)
        main_group = [el for el in ecp_atoms if el not in heavy]
        # the route that works today (user decision 10): a Hamiltonian reaches a
        # system only through a 4d/5d/4f/5f metal, so an ECP on a main-group atom
        # of a metal-free molecule goes away with an all-electron main basis
        if heavy and main_group:
            route = (f"Set relativity=X2C: x2c-SVPall and x2c-TZVPall cover {atoms} "
                     f"all-electron.")
        elif heavy:
            route = "Choose relativity=ZORA, DKH or X2C so every atom is all-electron."
        else:
            # x2c-SVPall needs its own fitting set: def2/J is fitted for ECP cores
            # (review probe P7, about 182 Eh on HI), see the check above
            route = (f"Give {atoms} an all-electron basis: main_basisset=x2c-SVPall with "
                     f"aux_jk=x2c/J (H-Rn) is the route today; relativity applies only to "
                     f"systems with a 4d/5d/4f/5f metal.")
        errors.append(
            f"{what} needs spin-orbit integrals, which ORCA does not have for ECPs; it would "
            f"stop (or, with forceecp, drop the spin-orbit coupling of {atoms}). {atoms} "
            f"{'carries' if len(ecp_atoms) == 1 else 'carry'} an ECP ({why}). {route}")
    note = none_without_def2_note(metals, config)
    if note:
        warnings.append(note)
    return errors, warnings


def none_without_def2_note(metals: Sequence[str], config: Mapping[str, Any]) -> Optional[str]:
    """The warning for relativity=none with a heavy metal def2 has no basis or ECP for
    (the actinides), or None.

    ORCA 6.1.1 has def2 bases and def2-ECPs for H-Rn only. Such a system keeps the
    relativistic bases DELFIN would write under ZORA and runs them without a
    Hamiltonian (the earlier decision "actinides: warn and continue").
    """
    if hamiltonian_of(config) is not None:
        return None
    from delfin import utils

    found = list(metals or [])
    if not utils._should_use_rel(found):
        return None
    missing = [m for m in utils._heavy_metals(found) if not utils._has_def2_ecp(m)]
    if not missing:
        return None
    main, _metal = utils.set_main_basisset(found, dict(config), log_note=False)
    on = atom_bases(missing, found, config)
    kept = ", ".join([main] + [f"{on[m]} on {m}" for m in missing])
    names = ", ".join(missing)
    return (f"relativity=none with {names}: ORCA 6.1.1 has no def2 basis or def2-ECP for "
            f"{'it' if len(missing) == 1 else 'them'}, so DELFIN keeps the relativistic bases "
            f"({kept}) and the run is NOT relativistic. Set relativity=ZORA or DKH for a "
            f"relativistic run.")

