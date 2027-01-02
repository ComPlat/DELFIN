import os
import re
import subprocess
import threading
from pathlib import Path
from typing import List, Tuple, Optional, Dict, Any

from delfin.common import relativity_table
from delfin.common.logging import get_logger
from delfin.common.paths import resolve_path

# ------------------------------------------------------------------------------------
# Transition metals (IUPAC blocks)
# ------------------------------------------------------------------------------------
# Lanthanides (4f, La–Lu) and actinides (5f, Ac–Lr). They are detected as
# metals AND routed through the relativistic path: f-elements REQUIRE a
# scalar-relativistic treatment (ZORA/X2C/DKH) plus a SARC-family basis.
# They were previously absent from every set, so an f-block complex (e.g. a
# Dy3+ system) was seen as "no transition metal" and silently ran
# non-relativistically with a non-relativistic basis — wrong physics. See
# classify_tm_presence / _should_use_rel.
_TM_F = {
    'La','Ce','Pr','Nd','Pm','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm','Yb','Lu',
    'Ac','Th','Pa','U','Np','Pu','Am','Cm','Bk','Cf','Es','Fm','Md','No','Lr',
}

_TM_LIST: List[str] = [
    'Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn',
    'Y','Zr','Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd',
    'Hf','Ta','W','Re','Os','Ir','Pt','Au','Hg','Rf',
    'Db','Sg','Bh','Hs','Mt','Ds','Rg','Cn',
] + sorted(_TM_F)

_TM_D3  = {'Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn'}
_TM_D45 = {'Y','Zr','Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd',
           'Hf','Ta','W','Re','Os','Ir','Pt','Au','Hg',
           'Rf','Db','Sg','Bh','Hs','Mt','Ds','Rg','Cn'}

# Regex: extract an element symbol from a token like "Fe", "Fe(1)", "Fe1"
_ELEM_FROM_TOKEN = re.compile(r'^([A-Za-z]{1,2})(?![A-Za-z])')

logger = get_logger(__name__)


# ------------------------------------------------------------------------------------
# String utilities
# ------------------------------------------------------------------------------------

def normalize_str(value: Any) -> str:
    """Normalize a value to lowercase trimmed string.

    Args:
        value: Any value to normalize

    Returns:
        Lowercase trimmed string representation
    """
    return str(value).strip().lower()


# ------------------------------------------------------------------------------------
# Git version tracking
# ------------------------------------------------------------------------------------
def get_git_commit_info() -> Optional[str]:
    """Get current git commit hash and status for reproducibility tracking.

    Resolution order:
        1. DELFIN_GIT_COMMIT env var (set by SLURM wrapper or user).
        2. git rev-parse on the package install directory.
        3. delfin/_commit.txt baked at install/build time.

    Returns:
        String like "0558f4b" or "0558f4b-dirty" if uncommitted changes,
        or None if no source could resolve a commit hash.
    """
    env_commit = os.environ.get("DELFIN_GIT_COMMIT", "").strip()
    if env_commit:
        return env_commit

    try:
        # The checkout may be a session's workspace: safe_git runs no
        # program its config names (diff-index compares the work tree, so
        # it would run a clean filter or fsmonitor).
        from delfin.agent import safe_git
        delfin_dir = Path(__file__).parent.parent
        result = safe_git.run(["rev-parse", "--short", "HEAD"], delfin_dir,
                              timeout=2)
        if result.returncode == 0:
            commit_hash = result.stdout.strip()
            result = safe_git.run(["diff-index", "--quiet", "HEAD", "--"],
                                  delfin_dir, timeout=2)
            if result.returncode != 0:
                commit_hash += "-dirty"
            return commit_hash
    except (subprocess.TimeoutExpired, FileNotFoundError, Exception):
        pass

    try:
        commit_file = Path(__file__).parent / "_commit.txt"
        if commit_file.is_file():
            baked = commit_file.read_text().strip()
            if baked:
                return baked
    except Exception:
        pass

    return None


# ------------------------------------------------------------------------------------
# Metal detection
# ------------------------------------------------------------------------------------
# A SMILES names a metal only inside a bracket atom: outside brackets only the
# organic subset (B C N O P S F Cl Br I, aromatic b c n o p s) may be written.
# So "CSc1ccccc1" (thioanisole) holds no scandium and "Cn1ccnc1" no copernicium,
# while [Pd], [Pd+2], [Pd-2], [PdH2], [106Pd], [Pd@SP1] all name palladium.
_SMILES_BRACKET_ELEMENT = re.compile(r"\[\d*([A-Z][a-z]?|[a-z]{1,2})")


def smiles_transition_metals(smiles: str) -> List[str]:
    """Transition metals (d- and f-block, as in _TM_LIST) named in a SMILES.

    Reads the element of every bracket atom (isotope prefix skipped), in
    order of first appearance; the same set search_transition_metals reads
    from a geometry, so the relativity and basis policy sees the same metals
    whether the structure arrives as SMILES or as coordinates.
    """
    found: List[str] = []
    for match in _SMILES_BRACKET_ELEMENT.finditer(str(smiles or "")):
        sym = match.group(1)
        if sym in _TM_LIST and sym not in found:
            found.append(sym)
    return found


def search_transition_metals(inputfile: str) -> List[str]:
    """Detect transition metals in molecular geometry file.

    Scans coordinate file for transition metal elements (Sc-Cn)
    and returns unique symbols found. Tolerant to various formats
    including XYZ files and ORCA input blocks.

    Args:
        inputfile: Path to coordinate file (XYZ, ORCA input, etc.)

    Returns:
        List of unique transition metal symbols (e.g., ['Fe', 'Co'])
    """
    try:
        with open(inputfile, 'r', errors="ignore") as f:
            lines = f.readlines()
    except FileNotFoundError:
        logger.error(f"File '{inputfile}' not found.")
        return []

    found: List[str] = []
    seen = set()
    for line in lines:
        ls = line.strip()
        if not ls or ls.startswith('*'):
            continue
        parts = ls.split()
        if not parts:
            continue
        m = _ELEM_FROM_TOKEN.match(parts[0])
        if not m:
            continue
        sym = m.group(1)
        # Normalize case, e.g., 'fe' -> 'Fe'
        sym = sym[0].upper() + (sym[1].lower() if len(sym) > 1 else "")
        if sym in _TM_LIST and sym not in seen:
            seen.add(sym)
            found.append(sym)
    return found


def elements_of_geometry_file(inputfile: str) -> List[str]:
    """Every element of a geometry file (XYZ or a coordinate block), in order.

    A line counts when it starts with an element symbol followed by three
    numbers, so the atom count and the comment line of an XYZ file are not
    read as atoms. [] when the file is missing.
    """
    try:
        with open(inputfile, 'r', errors="ignore") as f:
            lines = f.readlines()
    except (FileNotFoundError, TypeError):
        return []
    found: List[str] = []
    for line in lines:
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            [float(v) for v in parts[1:4]]
        except ValueError:
            continue
        sym = element_of_coordinate_line(line)
        if sym in _ATOM_ELECTRONS and sym not in found:
            found.append(sym)
    return found


def classify_tm_presence(found_metals: List[str]) -> str:
    """Classify transition metal composition for computational policy.

    Determines computational approach based on orbital block:
    - 3d metals: Sc-Zn (typically no relativistic effects needed)
    - 4d/5d metals: Y-Cd, Hf-Hg (require relativistic corrections)
    - 4f/5f metals: La-Lu, Ac-Lr (require relativistic corrections + SARC)

    Args:
        found_metals: List of transition metal symbols

    Returns:
        Classification: 'none', '3d', '4d5d', '4f5f', or 'mixed'
        ('mixed' = a light 3d metal together with a heavy 4d/5d/4f/5f one;
        '4f5f' covers any f-block presence — both route through relativity.)
    """
    if not found_metals:
        return 'none'
    has_3d  = any(m in _TM_D3  for m in found_metals)
    has_d45 = any(m in _TM_D45 for m in found_metals)
    has_f   = any(m in _TM_F   for m in found_metals)
    heavy = has_d45 or has_f
    if has_3d and heavy:
        return 'mixed'
    if has_f:
        return '4f5f'
    if has_d45:
        return '4d5d'
    return '3d'


# ------------------------------------------------------------------------------------
# Relativity policy and basis selection
# d3 metals → non-rel; any 4d/5d (or mixed) → relativistic
# ------------------------------------------------------------------------------------
def _rel_method_token(config: Dict[str, Any]) -> str:
    """The Hamiltonian keyword the relativity setting writes on the "!" line.

    ZORA, IORA, DKH (also for DKH2), DKH1, X2C or DLU-X2C, from the one
    table (delfin.common.relativity_table); '' for none and for a value the
    table does not know (the validator refuses those before a run).
    """
    hamiltonian = relativity_table.hamiltonian_of(config)
    return hamiltonian.keyword if hamiltonian else ""


def _should_use_rel(found_metals: List[str]) -> bool:
    """Determine if relativistic corrections are needed.

    Policy: Apply relativistic methods for 4d/5d transition metals, for
    lanthanides/actinides (4f/5f), or for mixed systems. Pure 3d metal
    systems (and metal-free systems) use non-relativistic methods.

    Args:
        found_metals: List of transition metal symbols

    Returns:
        True if relativistic corrections should be applied
    """
    cls = classify_tm_presence(found_metals)
    return cls in ('4d5d', '4f5f', 'mixed')


# relativity=none with a heavy metal: def2 bases plus def2-ECP.
#
# The *_rel bases (ZORA-def2-*, SARC-ZORA-*, x2c-*, SARC/J) are all-electron
# sets contracted for a scalar-relativistic Hamiltonian. Written without one
# (relativity=none) they give a silently NON-relativistic all-electron run:
# ORCA 6.1.1 accepts ZORA-def2-SVP + SARC-ZORA-TZVP + SARC/J without ZORA and
# prints no warning, and Pt-L bonds came out 0.07 A too long (COD study of
# 13 Ru/Os/Pt complexes, 2026-12-25). For relativity=none DELFIN therefore
# writes the def2 family instead: the non-relativistic main_basisset and
# metal_basisset, the def2-ECP ORCA attaches to every def2 atom from Rb on
# (it carries the scalar-relativistic effects of the core), and def2/J.
#
# ORCA 6.1.1 has def2 orbital bases and def2-ECPs for H-Rn, lanthanides
# included (orca_exportbasis -b def2-TZVP), but none for the actinides or the
# 6d elements; a system with one of those keeps the *_rel bases and is told
# that relativity=none runs it non-relativistically.
#
# ORCA attaches the def2-ECP only through a def2 MAIN basis: a per-atom
# NewGTO "def2-TZVP" under main_basisset=6-31G* runs the metal all-electron
# with an ECP valence basis (Pd: NEL 48, no ECP section). So the def2-ECP is
# written explicitly, NewECP "def2-ECP" end, on every atom that gets a def2
# basis by NewGTO; with a def2 main basis that equals the automatic ECP
# (Ru and Pt single points identical to 1e-12 Eh, ORCA 6.1.1).
_DEF2_ECP_FIRST_Z = 37   # Rb: def2 attaches the def2-ECP from here on
_DEF2_LAST_Z = 86        # Rn: last element with a def2 basis in ORCA 6.1.1
_DEF2_ECP_MAIN_DEFAULT = "def2-SVP"
_DEF2_ECP_METAL_DEFAULT = "def2-TZVP"
_DEF2_ECP_AUX_DEFAULT = "def2/J"
_DEF2_ECP_TAG = 'NewECP "def2-ECP" end'
_RELATIVITY_NOTES_LOGGED: set = set()
_RELATIVITY_NOTES_LOCK = threading.Lock()


def _heavy_metals(found_metals: List[str]) -> List[str]:
    """The 4d/5d/4f/5f metals of ``found_metals``, in their order."""
    return [m for m in found_metals if m in _TM_D45 or m in _TM_F]


def _has_def2_ecp(symbol: str) -> bool:
    """True when ORCA 6.1.1 has a def2 basis with def2-ECP for ``symbol``."""
    z = _ATOM_ELECTRONS.get(symbol)
    return z is not None and _DEF2_ECP_FIRST_Z <= z <= _DEF2_LAST_Z


def _is_relativistic_basis(name: Optional[str]) -> bool:
    """A basis (or aux set) contracted for a scalar-relativistic Hamiltonian.

    ZORA-/DKH-recontracted def2 and old-* sets, SARC/SARC2 (orbital and /J,
    /JK), the x2c family and the Douglas-Kroll cc-*-DK sets.
    """
    upper = str(name or "").strip().upper()
    if not upper:
        return False
    return ("ZORA" in upper or "DKH" in upper or upper.startswith("SARC")
            or upper.startswith("X2C") or upper.endswith("-DK")
            or upper.endswith("-DK3"))


def _is_def2_orbital_basis(name: Optional[str]) -> bool:
    """A non-relativistic def2 orbital basis (def2-SVP, def2-TZVP(-f), ma-def2-*, ...)."""
    upper = str(name or "").strip().upper()
    return "DEF2-" in upper and "/" not in upper and not _is_relativistic_basis(upper)


def def2_basis_brings_ecp(basis: Optional[str], metals: List[str]) -> bool:
    """True when ``basis`` is a def2 orbital basis and every 4d/5d/4f/5f metal
    in ``metals`` has a def2-ECP (Rb-Rn): the quasi-relativistic ECP route.

    The small-core def2-ECPs carry the scalar-relativistic effects of the core;
    on 13 COD Ru/Os/Pt complexes def2 + ECP gave Pt-L bonds within 0.017 A of
    the crystal, ZORA 0.015 A. False without a heavy metal, for an actinide or
    6d element, and for any basis that is not def2 (6-31G*, pcseg-1, ...).
    """
    heavy = _heavy_metals(list(metals or []))
    return (bool(heavy) and _is_def2_orbital_basis(basis)
            and all(_has_def2_ecp(m) for m in heavy))


def def2_ecp_tag(symbol: str, basis: Optional[str], found_metals: List[str],
                 config: Dict[str, Any]) -> str:
    """``NewECP "def2-ECP" end`` for an atom that gets the def2 ``basis`` by
    NewGTO under the relativity=none switch, if ORCA has a def2-ECP for it;
    otherwise "" (no switch, a non-def2 basis, or an element below Rb)."""
    sym = str(symbol or "").strip().capitalize()
    if (_is_def2_orbital_basis(basis) and _has_def2_ecp(sym)
            and relativity_none_uses_def2_ecp(found_metals, config)):
        return _DEF2_ECP_TAG
    return ""


def def2_ecp_tag_for_keywords(symbol: str, basis: Optional[str], keywords: str) -> str:
    """``NewECP "def2-ECP" end`` for an atom a writer gives the def2 ``basis`` by
    NewGTO under the "!" line ``keywords``, when that line's own basis brings
    no ECP; otherwise "".

    ORCA attaches the def2-ECP only through a def2 (or ma-def2) main basis: a
    NewGTO never loads one, so under 6-31G* or pcseg-1 a Pd with NewGTO
    "def2-TZVP" ran all-electron in an ECP valence basis. With a def2 main
    basis the ECP is there already and nothing is added, so those inputs stay
    as they were; with ZORA/X2C/DKH on the line no ECP is added either.
    For writers outside the CONTROL basis policy (CO2 coordinator, agent ORCA
    step); the policy's own writers use metal_basis_tag.
    """
    sym = str(symbol or "").strip().capitalize()
    if not (_is_def2_orbital_basis(basis) and _has_def2_ecp(sym)):
        return ""
    words = str(keywords or "").split()
    if any(w.upper() in _REL_HAMILTONIAN_TOKENS for w in words):
        return ""
    # a 3c composite (r2SCAN-3c, B97-3c, PBEh-3c ...) brings its own def2-mTZVP(P)
    # basis and with it the def2-ECP
    if any(_is_def2_orbital_basis(w) or w.upper().endswith("-3C") for w in words):
        return ""
    return _DEF2_ECP_TAG


# Elements (Z, first and last) each SARC family covers in ORCA 6.1.1, read
# from orca_exportbasis. On an element outside its range ORCA stops: "The
# basis set was either not assigned or not available for this element"
# (probed: SARC-ZORA-TZVP on Fe, Cu, Zn, Ga, Kr; SARC-ZORA-SVP on Ru).
_SARC_COVERAGE_Z = {
    "SARC-ZORA-TZVP": (37, 103), "SARC-DKH-TZVP": (37, 103),   # Rb-Lr
    "SARC-ZORA-TZVPP": (37, 103), "SARC-DKH-TZVPP": (37, 103),
    "SARC-ZORA-SVP": (72, 80), "SARC-DKH-SVP": (72, 80),       # Hf-Hg
    "SARC2-ZORA-QZV": (57, 71), "SARC2-ZORA-QZVP": (57, 71),   # La-Lu
    "SARC2-DKH-QZV": (57, 71), "SARC2-DKH-QZVP": (57, 71),
}
_SARC_OTHER_COVERAGE_Z = (37, 103)   # a SARC name not in the table
_SARC_FIRST_Z = 37                   # below Rb no SARC set exists
# The relativistically recontracted def2 sets of each Hamiltonian cover
# H-Kr at these levels only (ZORA-def2-* and DKH-def2-*: no QZVP, SVPD,
# TZVPD); x2c-TZVPall covers H-Rn.
_RECONTRACTED_DEF2_PREFIX = {"ZORA": "ZORA-", "DKH": "DKH-"}
_RECONTRACTED_DEF2_LEVELS = ("def2-SVP", "def2-TZVP", "def2-TZVP(-f)", "def2-TZVPP",
                             "def2-QZVPP")
_X2C_METAL_BASIS = "x2c-TZVPall"
# metal_basisset's def2 level -> the x2c set of that level (x2c-TZVPall for
# a level without one)
_X2C_LEVELS = {"def2-svp": "x2c-SVPall", "def2-tzvp": "x2c-TZVPall",
               "def2-tzvp(-f)": "x2c-TZVPall", "def2-tzvpp": "x2c-TZVPPall",
               "def2-qzvpp": "x2c-QZVPPall"}
_METAL_BASIS_WARNED: set = set()


def _warn_metal_basis_once(key: Tuple[str, ...], message: str) -> None:
    if key not in _METAL_BASIS_WARNED:
        _METAL_BASIS_WARNED.add(key)
        logger.warning(message)


def metal_basis_for_element(symbol: str, basis: str, found_metals: List[str],
                            config: Dict[str, Any]) -> str:
    """The per-atom basis ``symbol`` gets in place of ``basis``: one that exists for it.

    The metal basis of a job is one name for every metal. With a 4d/5d/4f
    metal under ZORA/X2C/DKH it is metal_basisset_rel, typically a SARC set,
    and each SARC family covers only part of the table (_SARC_COVERAGE_Z):
    the -TZVP sets Rb-Lr, the -SVP sets Hf-Hg, SARC2-ZORA-QZV La-Lu. A metal
    outside its range stopped the run (Fe next to Ru; Ru under SARC-ZORA-SVP).

    - Rb and heavier: the -TZVP set of the same Hamiltonian (SARC-DKH-TZVP
      for a DKH name, else SARC-ZORA-TZVP), with a warning.
    - Lighter (no SARC set exists): the recontracted def2 basis of the job's
      Hamiltonian at metal_basisset's level (ZORA-def2-TZVP under ZORA,
      DKH-def2-TZVP under DKH), x2c-TZVPall under X2C, the def2 basis without
      a Hamiltonian. A level ORCA has no recontracted set for (def2-QZVP,
      def2-SVPD, def2-TZVPD, or no def2 basis) falls back to def2-TZVP, with
      a warning.

    Every other basis, and a SARC set on an element it covers, is returned as is.
    """
    name = str(basis or "").strip()
    if not name.upper().startswith("SARC"):
        return name
    element = str(symbol or "").strip().capitalize()
    z = _ATOM_ELECTRONS.get(element)
    if z is None:
        return name
    coverage = {key.upper(): rng for key, rng in _SARC_COVERAGE_Z.items()}
    first, last = coverage.get(name.upper(), _SARC_OTHER_COVERAGE_Z)
    if first <= z <= last:
        return name
    if z >= _SARC_FIRST_Z:
        heavy = "SARC-DKH-TZVP" if "DKH" in name.upper() else "SARC-ZORA-TZVP"
        _warn_metal_basis_once(("sarc", name, element),
                               f"{name} does not exist for {element} in ORCA; "
                               f"{element} gets {heavy}.")
        return heavy
    # the family of the job's Hamiltonian (IORA -> ZORA, DKH1 -> DKH,
    # DLU-X2C -> X2C); none without one
    family = ""
    if select_rel_and_aux(list(found_metals or []), config)[0]:
        hamiltonian = relativity_table.hamiltonian_of(config)
        family = hamiltonian.family if hamiltonian else ""
    wanted = _def2_or_default(config.get("metal_basisset", ""), _DEF2_ECP_METAL_DEFAULT)
    level = next((lv for lv in _RECONTRACTED_DEF2_LEVELS if lv.lower() == wanted.lower()), "")
    if family == "X2C":
        return _X2C_LEVELS.get(level.lower(), _X2C_METAL_BASIS)
    if not level:
        level = _DEF2_ECP_METAL_DEFAULT
        _warn_metal_basis_once(("level", wanted, family),
                               f"metal_basisset {wanted} has no relativistic "
                               f"{family or 'def2'} counterpart in ORCA for a metal "
                               f"lighter than Rb; {element} gets "
                               f"{_RECONTRACTED_DEF2_PREFIX.get(family, '')}{level}.")
    return _RECONTRACTED_DEF2_PREFIX.get(family, "") + level


def metal_basis_tag(symbol: str, basis: str, found_metals: List[str],
                    config: Dict[str, Any]) -> str:
    """What a coordinate line gets for its per-atom basis: ``NewGTO "b" end``,
    followed by the explicit def2-ECP where def2_ecp_tag asks for it. ``b``
    is a basis that exists for the element (metal_basis_for_element)."""
    basis = metal_basis_for_element(symbol, basis, found_metals, config)
    tag = f'NewGTO "{basis}" end'
    ecp = def2_ecp_tag(symbol, basis, found_metals, config)
    return f"{tag}   {ecp}" if ecp else tag


def element_of_coordinate_line(line: str) -> str:
    """Element symbol at the start of an XYZ / ORCA coordinate line ("" if none)."""
    parts = str(line or "").split()
    if not parts:
        return ""
    match = _ELEM_FROM_TOKEN.match(parts[0])
    return match.group(1).capitalize() if match else ""


def relativity_none_uses_def2_ecp(found_metals: List[str], config: Dict[str, Any]) -> bool:
    """True when DELFIN writes def2 bases + def2-ECP + def2/J for this system.

    That is: a 4d/5d/4f/5f metal is present (``_should_use_rel``), the
    CONTROL asks for no scalar-relativistic Hamiltonian (relativity=none, or
    the key missing), and ORCA has a def2-ECP for every heavy metal present.
    """
    if not _should_use_rel(found_metals) or _rel_method_token(config):
        return False
    return all(_has_def2_ecp(m) for m in _heavy_metals(found_metals))


def relativity_basis_note(found_metals: List[str], config: Dict[str, Any]) -> Optional[str]:
    """One line saying why a heavy-metal system with relativity=none gets the
    bases it gets, or None when relativity is set or no heavy metal is present."""
    if not _should_use_rel(found_metals) or _rel_method_token(config):
        return None
    heavy = ", ".join(_heavy_metals(found_metals))
    if relativity_none_uses_def2_ecp(found_metals, config):
        main = _def2_or_default(config.get("main_basisset", ""), _DEF2_ECP_MAIN_DEFAULT)
        metal = _def2_or_default(config.get("metal_basisset", ""), _DEF2_ECP_METAL_DEFAULT)
        aux = _def2_or_default(config.get("aux_jk", ""), _DEF2_ECP_AUX_DEFAULT)
        tail = ("not the ZORA/SARC bases, which need a relativistic Hamiltonian (set "
                "relativity=ZORA, X2C or DKH for an all-electron relativistic run)")
        if not _is_def2_orbital_basis(metal):
            return (f"relativity=none with a heavy metal ({heavy}): DELFIN writes {main}, "
                    f"{metal} on {heavy} as given and {aux}, {tail}; metal_basisset={metal} "
                    f"is not a def2 basis, so DELFIN adds no def2-ECP: NewGTO loads no ECP, "
                    f"give its ECP explicitly if it needs one")
        return (f"relativity=none with a heavy metal ({heavy}): DELFIN writes {main}, "
                f"{metal} with the def2-ECP on {heavy} and {aux}, {tail}")
    # an actinide: the same words as the validator's and the start check's warning
    return relativity_table.none_without_def2_note(found_metals, config)


def _log_relativity_note(found_metals: List[str], config: Dict[str, Any]) -> None:
    """Log the relativity note once per process and system."""
    _log_note_once(relativity_basis_note(found_metals, config))


def _log_note_once(note: Optional[str]) -> None:
    if not note:
        return
    with _RELATIVITY_NOTES_LOCK:
        if note in _RELATIVITY_NOTES_LOGGED:
            return
        _RELATIVITY_NOTES_LOGGED.add(note)
    logger.warning("[utils] %s", note)


def _def2_or_default(value: Any, default: str) -> str:
    """The configured non-relativistic basis, or ``default`` when it is empty
    or itself a relativistic contraction (that would bring the mismatch back)."""
    text = str(value or "").strip()
    if not text or _is_relativistic_basis(text):
        return default
    return text


def select_rel_and_aux(found_metals: List[str], config: Dict[str, Any]) -> Tuple[str, str, bool]:
    """Select relativity method and auxiliary basis sets based on metal composition.

    Implements intelligent basis set policy:
    - 3d metals only: non-relativistic with standard auxiliary sets
    - 4d/5d metals: relativistic methods with appropriate auxiliary sets
    - 4d/5d metals with relativity=none: no Hamiltonian keyword and the
      non-relativistic aux_jk (default def2/J), see relativity_none_uses_def2_ecp

    Args:
        found_metals: List of transition metal symbols found
        config: Configuration dictionary with basis set settings

    Returns:
        Tuple of (relativity_token, auxiliary_basis, use_relativistic_flag)
    """
    if _should_use_rel(found_metals):
        if relativity_none_uses_def2_ecp(found_metals, config):
            aux = _def2_or_default(config.get("aux_jk", ""), _DEF2_ECP_AUX_DEFAULT)
            return "", aux, True
        # the Hamiltonian keyword (Rel1C/RelFull after it when
        # relativity_one_center asks) and the aux set of its family
        return (relativity_table.rel_line_keywords(config),
                relativity_table.rel_bases(config)["aux_jk_rel"], True)
    return "", str(config.get("aux_jk", "")).strip(), False


def first_sphere_takes_the_metal_basis(found_metals: List[str], config: Dict[str, Any]) -> bool:
    """Whether the first coordination sphere may carry the per-atom metal basis.

    Never when the job carries ZORA/X2C/DKH (a 4d/5d/4f metal under a
    relativistic relativity line, select_rel_and_aux): its metal basis is
    then a SARC-type set, defined for heavy elements only, and ORCA stops on
    a light donor ("no main basis functions"). A 3d-only system is written
    without a Hamiltonian whatever relativity says, and relativity=none
    writes def2; there the sphere follows CONTROL. One rule for the classic,
    OCCUPIER, ESD, CO2 and Fukui writers.
    """
    return not select_rel_and_aux(list(found_metals or []), config)[0]


def set_main_basisset(found_metals: List[str], config: Dict[str, Any], *,
                      log_note: bool = True) -> Tuple[str, Optional[str]]:
    """Select appropriate basis sets based on transition metal composition.

    Implements basis set selection policy:
    - 3d metals: standard basis sets (def2-SVP family)
    - 4d/5d metals: relativistic basis sets (ZORA-def2-SVP family)
    - 4d/5d metals with relativity=none: main_basisset (default def2-SVP)
      and metal_basisset (default def2-TZVP), ORCA adds the def2-ECP
    - No metals: main basis only, no per-atom overrides

    Args:
        found_metals: List of transition metal symbols detected
        config: Configuration with basis set preferences
        log_note: log the relativity=none note (off for checks and indexing
            that read a configuration without writing an input from it)

    Returns:
        Tuple of (main_basisset, metal_basisset_or_None)
    """
    use_rel = _should_use_rel(found_metals)
    if use_rel and log_note:
        _log_relativity_note(found_metals, config)
    if use_rel and relativity_none_uses_def2_ecp(found_metals, config):
        main = _def2_or_default(config.get("main_basisset", ""), _DEF2_ECP_MAIN_DEFAULT)
        metal = _def2_or_default(config.get("metal_basisset", ""), _DEF2_ECP_METAL_DEFAULT)
    elif use_rel:
        # main_basisset_rel / metal_basisset_rel; under DKH or X2C a value
        # left at the template follows the Hamiltonian (relativity_table.rel_bases)
        rel = relativity_table.rel_bases(config)
        main = rel["main_basisset_rel"]
        metal = rel["metal_basisset_rel"] or None
        if log_note:
            _log_note_once(relativity_table.matched_bases_note(config))
    else:
        main  = str(config.get("main_basisset", "")).strip() or "def2-SVP"
        metal = str(config.get("metal_basisset", "")).strip() or None

    if not found_metals:
        metal = None  # no TM → do not attach any per-atom overrides

    # Explicit debug helps to see why Fe (3d) stays non-rel:
    cls = classify_tm_presence(found_metals)
    logger.debug(f"[utils] TM class={cls} → use_rel={use_rel}; main='{main}'; metal='{metal}'")
    return main, metal


def resolve_level_of_theory(
    found_metals: List[str],
    config: Dict[str, Any],
    main_basisset: Optional[str] = None,
    metal_basisset: Optional[str] = None,
) -> Tuple[str, Optional[str], str, str]:
    """Resolve basis and relativity tokens for ORCA input generation.

    An explicit ``main_basisset``/``metal_basisset`` wins, except that with
    relativity=none on a heavy metal (relativity_none_uses_def2_ecp) a
    relativistic contraction handed in is replaced by the def2 choice, so no
    caller can bring ZORA/SARC bases back without their Hamiltonian.
    """
    auto_main, auto_metal = set_main_basisset(found_metals, config)
    if relativity_none_uses_def2_ecp(found_metals, config):
        if _is_relativistic_basis(main_basisset):
            main_basisset = None
        if _is_relativistic_basis(metal_basisset):
            metal_basisset = None
    main = main_basisset or auto_main
    metal = metal_basisset or auto_metal
    rel_token, aux_jk, _ = select_rel_and_aux(found_metals, config)
    return main, metal, rel_token, aux_jk


_REL_HAMILTONIAN_TOKENS = relativity_table.HAMILTONIAN_KEYWORDS
_NEWGTO_ON_LINE = re.compile(r'NewGTO\s+"([^"]+)"', re.IGNORECASE)
_NEWGTO_IN_BLOCK = re.compile(r'NewGTO\s+([A-Za-z]{1,2})\s+"([^"]+)"', re.IGNORECASE)


def _is_orbital_basis_name(word: str) -> bool:
    """A word of a "!" line that names a def2 or relativistic orbital basis
    (not a Hamiltonian, an aux set, a solvation model or a 3c composite)."""
    upper = str(word or "").upper()
    if "/" in upper or "(" in upper or upper in _REL_HAMILTONIAN_TOKENS:
        return False
    return _is_def2_orbital_basis(upper) or _is_relativistic_basis(upper)


def level_of_theory_from_inp(text: str, found_metals: List[str]) -> Optional[Dict[str, str]]:
    """The level of theory an ORCA input DELFIN wrote actually states.

    For a finished run the method is what its input said, not what today's
    policy would choose (an old relativity=none run has ZORA bases in its
    input). Reads the first job only (up to $new_job):
    * rel_token: ZORA/X2C/DKH/... on any of its "!" lines;
    * main: the first def2 or relativistic orbital basis on its "!" lines,
      "" for anything else (a 3c composite, 6-31G*, a solvation keyword), so
      a caller keeps its own value there;
    * aux: the first /J, /JK set or AutoAux;
    * metal: the NewGTO on a metal's coordinate line, else the NewGTO of a
      metal in a %basis block.
    None when there is no "!" line; a part it cannot find is "".
    """
    job = re.split(r"(?im)^\s*\$new_job\b", str(text or ""), maxsplit=1)[0]
    lines = job.splitlines()
    words = [w for ln in lines if ln.strip().startswith("!") for w in ln.strip()[1:].split()]
    if not any(ln.strip().startswith("!") for ln in lines):
        return None
    rel = next((w for w in words if w.upper() in _REL_HAMILTONIAN_TOKENS), "")
    main = next((w for w in words if _is_orbital_basis_name(w)), "")
    aux = next((w for w in words if w.upper().endswith(("/J", "/JK")) or w.upper() == "AUTOAUX"), "")
    metal_syms = {str(m).strip().capitalize() for m in found_metals or []}
    metal = ""
    for line in lines:
        if element_of_coordinate_line(line) in metal_syms:
            match = _NEWGTO_ON_LINE.search(line)
            if match:
                metal = match.group(1)
                break
    if not metal:
        for match in _NEWGTO_IN_BLOCK.finditer(job):
            if match.group(1).capitalize() in metal_syms:
                metal = match.group(2)
                break
    return {"rel_token": rel, "main": main, "aux": aux, "metal": metal}


# a "!"-line Hamiltonian keyword -> the relativity value that writes it
_HAMILTONIAN_RELATIVITY = {kw: value.lower()
                           for kw, value in relativity_table.KEYWORD_TO_VALUE.items()}
_ECP_ON_ATOM_LINE = re.compile(r'NewGTO\s+"[^"]+"\s+end\s+NewECP\s+"def2-ECP"\s+end', re.IGNORECASE)
_ECP_IN_BLOCK = re.compile(r'NewGTO\s+([A-Za-z]{1,2})\s+"[^"]+"\s+end[ \t]*\n[ \t]*'
                           r'NewECP\s+\1\s+"def2-ECP"\s+end', re.IGNORECASE)
_ECP_LEFT = re.compile(r'[ \t]*NewECP\s+(?:[A-Za-z]{1,2}\s+)?"def2-ECP"\s+end', re.IGNORECASE)


def hamiltonian_on_bang_lines(job_text: str) -> str:
    """The scalar-relativistic Hamiltonian a job's "!" lines name ("" if none).

    Whole words only, a "#" comment cut off: ``x2c-TZVPall`` is a basis, not
    X2C, and ``# no DKH here`` is no keyword.
    """
    for line in str(job_text or "").splitlines():
        stripped = line.strip()
        if not stripped.startswith("!"):
            continue
        for word in stripped[1:].split("#", 1)[0].split():
            if word.upper() in _HAMILTONIAN_RELATIVITY:
                return word.upper()
    return ""


# The % block options that set the scalar-relativistic Hamiltonian of a job:
# "%rel method DKH end" and "%method Relativity DKH2 end" (ORCA 6.1 manual).
_HAMILTONIAN_BLOCK_OPTION = {"%rel": "method", "%method": "relativity"}


def hamiltonian_of_job(job_text: str) -> str:
    """The scalar-relativistic Hamiltonian one ORCA job asks for ("" if none).

    The "!" lines (hamiltonian_on_bang_lines), else ``%rel ... method X ... end``
    or ``%method ... Relativity X ... end``, one-line or over several lines.
    Whole words only, every "#" comment cut off; "method = DKH", "method=DKH"
    and method "DKH" are read alike, as ORCA reads them. A %method block
    without Relativity names none.
    """
    found = hamiltonian_on_bang_lines(job_text)
    if found:
        return found
    words = [w for line in str(job_text or "").splitlines()
             if not line.strip().startswith("!")
             for w in line.split("#", 1)[0].replace("=", " ").replace('"', " ")
             .replace("'", " ").split()]
    option = None
    for i, word in enumerate(words):
        low = word.lower()
        if low.startswith("%"):
            option = _HAMILTONIAN_BLOCK_OPTION.get(low)
        elif low == "end":
            option = None
        elif option and low == option and i + 1 < len(words):
            value = words[i + 1].upper()
            if value in _HAMILTONIAN_RELATIVITY:
                return value
    return ""


def bases_for_a_hamiltonian_override(before: str, after: str,
                                     config: Dict[str, Any]) -> Tuple[str, Optional[str]]:
    """One job a CONTROL keyword:/additions: override has just given ZORA, X2C or DKH.

    ``before`` is the job as DELFIN wrote it, ``after`` with the override
    merged (orca._apply_control_overrides_to_input). A job written under the
    relativity=none switch carries def2 bases with the explicit def2-ECP;
    with a relativistic Hamiltonian on top that is a mixture ORCA must not
    get. This job then gets the bases DELFIN writes for that Hamiltonian
    (main_basisset_rel, metal_basisset_rel, aux_jk_rel, as resolve_level_of_theory
    picks them) and loses its def2-ECPs; every other job keeps def2 + ECP.
    Returns (text, note); note is None when nothing had to change.
    """
    hamiltonian = hamiltonian_of_job(after)
    if not hamiltonian or hamiltonian_of_job(before) or not _ECP_LEFT.search(after):
        return after, None
    heavy = []
    for line in after.splitlines():
        if _ECP_ON_ATOM_LINE.search(line):
            heavy.append(element_of_coordinate_line(line))
    heavy += [m.group(1).capitalize() for m in _ECP_IN_BLOCK.finditer(after)]
    heavy = list(dict.fromkeys(h for h in heavy if h))
    if not heavy:
        # an ECP in a form this does not read: never leave it next to the
        # Hamiltonian, and say so
        return (_ECP_LEFT.sub("", after),
                f"it sets {hamiltonian} on a job written for relativity=none; its def2-ECP "
                f"was removed, check that job's bases")
    main, _metal, _rel, aux = resolve_level_of_theory(heavy, config)
    rel_config = dict(config, relativity=_HAMILTONIAN_RELATIVITY[hamiltonian])
    main_rel, metal_rel, _rel_token, aux_rel = resolve_level_of_theory(heavy, rel_config)
    # an empty *_rel key leaves that word as it was rather than write "None"
    swap = {str(old).lower(): new for old, new in ((main, main_rel), (aux, aux_rel)) if old and new}
    lines = []
    for line in after.splitlines(keepends=True):
        if line.strip().startswith("!"):
            body, newline = line.rstrip("\r\n"), line[len(line.rstrip("\r\n")):]
            words = body.split(" ")
            line = " ".join(swap.get(w.lower(), w) if w else w for w in words) + newline
        elif metal_rel:
            line = _ECP_ON_ATOM_LINE.sub(f'NewGTO "{metal_rel}" end', line)
        else:
            # no metal_basisset_rel: the metal takes the job's main basis, as
            # DELFIN writes it under ZORA/X2C/DKH without one
            line = re.sub(r"[ \t]*" + _ECP_ON_ATOM_LINE.pattern, "", line, flags=re.IGNORECASE)
        lines.append(line)
    text = "".join(lines)
    if metal_rel:
        text = _ECP_IN_BLOCK.sub(lambda m: f'NewGTO {m.group(1)} "{metal_rel}" end', text)
    else:
        text = re.sub(r"[ \t]*" + _ECP_IN_BLOCK.pattern + r"[ \t]*\n?", "", text, flags=re.IGNORECASE)
    text = _ECP_LEFT.sub("", text)
    # what the job now says, which an override's own basis may have decided
    written = level_of_theory_from_inp(text, heavy) or {}
    main_now = written.get("main") or "its own main basis"
    aux_now = written.get("aux") or "its own auxiliary basis"
    metal_now = (f"{written['metal']} on {', '.join(heavy)}" if written.get("metal")
                 else f"the main basis on {', '.join(heavy)} (metal_basisset_rel is empty)")
    note = (f"it sets {hamiltonian} on a job written for relativity=none, so this job is "
            f"written with {main_now}, {metal_now} and {aux_now}, without the def2-ECP; "
            f"the other jobs keep the def2 bases with the def2-ECP")
    return text, note


# ------------------------------------------------------------------------------------
# Electron counting (from CONTROL + geometry file)
# ------------------------------------------------------------------------------------
_ATOM_ELECTRONS = {
    "H": 1, "He": 2,
    "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,
    "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18,
    "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30,
    "Ga": 31, "Ge": 32, "As": 33, "Se": 34, "Br": 35, "Kr": 36,
    "Rb": 37, "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41, "Mo": 42, "Tc": 43, "Ru": 44, "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48,
    "In": 49, "Sn": 50, "Sb": 51, "Te": 52, "I": 53, "Xe": 54,
    "Cs": 55, "Ba": 56, "La": 57, "Ce": 58, "Pr": 59, "Nd": 60, "Pm": 61, "Sm": 62, "Eu": 63, "Gd": 64, "Tb": 65, "Dy": 66,
    "Ho": 67, "Er": 68, "Tm": 69, "Yb": 70, "Lu": 71,
    "Hf": 72, "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79, "Hg": 80,
    "Tl": 81, "Pb": 82, "Bi": 83, "Po": 84, "At": 85, "Rn": 86,
    "Fr": 87, "Ra": 88, "Ac": 89, "Th": 90, "Pa": 91, "U": 92, "Np": 93, "Pu": 94, "Am": 95, "Cm": 96, "Bk": 97, "Cf": 98,
    "Es": 99, "Fm": 100, "Md": 101, "No": 102, "Lr": 103,
    "Rf": 104, "Db": 105, "Sg": 106, "Bh": 107, "Hs": 108, "Mt": 109, "Ds": 110, "Rg": 111, "Cn": 112, "Nh": 113,
    "Fl": 114, "Mc": 115, "Lv": 116, "Ts": 117, "Og": 118
}


def _parse_control_for_input_file(control_file_path: str) -> Path:
    """Find 'input_file=...' in CONTROL; fallback to 'input.txt' in the same folder."""
    control_path = resolve_path(control_file_path)
    control_dir = control_path.parent
    candidate = control_dir / "input.txt"
    try:
        with control_path.open("r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.strip().lower().startswith("input_file"):
                    eq = line.split("=", 1)
                    if len(eq) == 2:
                        val = eq[1].strip()
                        if val:
                            return resolve_path(control_dir / val)
    except Exception as e:
        logger.info(f"CONTROL parse fallback (input_file): {e}")
    return resolve_path(candidate)


def _looks_like_xyz(lines: List[str]) -> bool:
    """Return True if first line is an int (Natoms) and there are >= 2 lines."""
    if len(lines) < 2:
        return False
    try:
        int(str(lines[0]).strip().split()[0])
        return True
    except Exception:
        return False


def _sum_atomic_numbers_from_smiles(smiles: str) -> Optional[int]:
    """Return the neutral electron count implied by a SMILES, hydrogens included.

    The count is the sum of the atomic numbers of all parsed atoms plus one
    per hydrogen, written ([CH3]) or implicit (CCO), and is therefore
    independent of any formal charge annotations. This avoids expensive 3D
    conversion when a single-line SMILES is used as DELFIN input. The
    hydrogens are RDKit's: sanitised as calc_policy counts the Submit
    structure (MolFromSmiles + AddHs), else from the valence model of the
    unsanitised molecule. Without RDKit, or for a text RDKit cannot parse,
    the character scan counts the heavy atoms only.
    """
    return _smiles_electrons_with_source(smiles)[0]


def _smiles_the_build_reads(content: str) -> Optional[str]:
    """The SMILES DELFIN builds its structure from, given the input text; None for coordinates.

    The one detector of the parity checks, the detector the build itself
    uses (pipeline.normalize_input_file: is_smiles_string, which accepts a
    SMILES with up to two more lines, e.g. a name line, and turns away a
    line of an element and three numbers). The build hands the first line
    that is no comment to the converter; RDKit reads its first token as the
    SMILES and the rest as a name ("CCO ethanol"), so that token is
    returned. A one-line, one-token text counts as a SMILES as well, as it
    did before (main's rule; [H][H] has no C, N, O ... for is_smiles_string).
    """
    text = str(content or "")
    lines = [line for line in text.splitlines() if line.strip()]
    # One line of one token was read as a SMILES before (main's rule, e.g.
    # [H][H], which is_smiles_string turns away for want of C/N/O...); it stays one.
    is_smiles = len(lines) == 1 and len(lines[0].split()) == 1
    if not is_smiles:
        try:
            from delfin.manta.mol_prep import is_smiles_string
            is_smiles = bool(is_smiles_string(text))
        except Exception:  # noqa: BLE001 - without the SMILES module: the plain rule
            is_smiles = False
    if not is_smiles:
        return None
    for line in text.split("\n"):
        line = line.strip()
        if line and not line.startswith("#") and not line.startswith("*"):
            return line.split()[0]
    return None


def _smiles_electrons_with_source(smiles: str) -> Tuple[Optional[int], str]:
    """(count, source) of _sum_atomic_numbers_from_smiles.

    ``source`` is "smiles" when RDKit read and sanitised the SMILES (its
    hydrogens are counted by a checked valence model), "smiles_unsanitised"
    when RDKit read it only unsanitised (CN(C)(C)C, c1cccc1: hydrogens from
    an unchecked valence, so the count is not exact) and
    "smiles_heavy_atoms" when only the character scan could, which counts
    no implicit hydrogens.
    """
    text = str(smiles or "").strip()
    if not text:
        return None, "smiles"

    try:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(text)
        source = "smiles"
        if mol is None:
            source = "smiles_unsanitised"
            params = Chem.SmilesParserParams()
            params.sanitize = False
            params.removeHs = False
            try:
                params.strictParsing = False
            except AttributeError:  # RDKit 2025.03 no longer offers it
                pass
            mol = Chem.MolFromSmiles(text, params)
            if mol is not None:
                mol.UpdatePropertyCache(strict=False)
        if mol is not None:
            total = sum(int(atom.GetAtomicNum()) + int(atom.GetTotalNumHs())
                        for atom in mol.GetAtoms())
            return (total if total > 0 else None), source
    except Exception:
        pass

    total = 0
    i = 0
    n = len(text)
    organic_subset = {
        "b": "B",
        "c": "C",
        "n": "N",
        "o": "O",
        "p": "P",
        "s": "S",
    }
    two_char = {"Cl", "Br", "Si", "Na", "Li", "Al", "Ca", "Sc", "Ti", "Cr", "Mn", "Fe",
                "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Kr", "Rb", "Sr", "Zr",
                "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te",
                "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
                "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "Re", "Os", "Ir", "Pt",
                "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
                "Pa", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
                "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc",
                "Lv", "Ts", "Og"}

    while i < n:
        ch = text[i]
        if ch == "[":
            end = text.find("]", i + 1)
            if end == -1:
                break
            token = text[i + 1:end]
            m = re.match(r"^([A-Z][a-z]?|[cnopsb])", token)
            if m:
                sym = m.group(1)
                sym = organic_subset.get(sym, sym)
                total += _ATOM_ELECTRONS.get(sym, 0)
            i = end + 1
            continue
        if ch.isupper():
            candidate = text[i:i + 2]
            if candidate in two_char:
                total += _ATOM_ELECTRONS.get(candidate, 0)
                i += 2
                continue
            total += _ATOM_ELECTRONS.get(ch, 0)
        elif ch in organic_subset:
            total += _ATOM_ELECTRONS.get(organic_subset[ch], 0)
        i += 1

    return (total if total > 0 else None), "smiles_heavy_atoms"


def calculate_total_electrons_txt(control_file_path: str, *,
                                  with_source: bool = False,
                                  before_build: bool = False) -> Optional[Tuple[int, ...]]:
    """Calculate total electron count and suggest spin multiplicity.

    Reads molecular geometry from CONTROL-referenced file and sums
    atomic numbers to determine total electron count. Reads charge from
    CONTROL.txt and calculates actual electron count after charge correction.
    Suggests initial spin multiplicity based on even/odd electron number
    AFTER charge correction.

    Whether the input is a SMILES is decided by the build's own detector
    (_smiles_the_build_reads). For a SMILES the built structure in start.txt
    is counted; without one, or ``before_build``, the SMILES itself (its
    first token). A line DELFIN cannot read as an atom of a coordinate input
    ("ammonia" under a lone "N") makes the count inexact; it is never
    counted as if it were coordinates of a SMILES.

    Args:
        control_file_path: Path to CONTROL.txt file
        with_source: also return where the count came from (see Returns)
        before_build: count the SMILES, not an existing start.txt (the run
            start before the build, when start.txt may be a stale one)

    Returns:
        Tuple of (total_electrons_neutral, suggested_multiplicity) or None on error
        Note: total_electrons_neutral is the electron count BEFORE charge correction
        With ``with_source`` a third entry: "coordinates" (a geometry or
        start.txt), "smiles" (a SMILES without a metal, RDKit's hydrogens:
        exact by spin_parity.smiles_count_is_exact), "smiles_with_metal"
        (RDKit's hydrogens next to a metal, not exact), "smiles_unsanitised"
        (RDKit read it only unsanitised, not exact), "smiles_heavy_atoms"
        (RDKit could not read it, no hydrogens) or
        "coordinates_with_unknown_symbols" (a symbol DELFIN cannot count was
        left out, not exact). spin_parity.EXACT_COUNT_SOURCES lists the exact ones.
    """
    result = _total_electrons_with_source(control_file_path, before_build=before_build)
    if result is None or with_source:
        return result
    return result[0], result[1]


def _total_electrons_with_source(control_file_path: str, *,
                                 before_build: bool = False) -> Optional[Tuple[int, int, str]]:
    """calculate_total_electrons_txt with its source, always."""
    # Read charge from CONTROL.txt
    control_path = resolve_path(control_file_path)
    charge = 0
    try:
        with control_path.open("r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.strip().lower().startswith("charge"):
                    eq = line.split("=", 1)
                    if len(eq) == 2:
                        charge_str = eq[1].strip()
                        try:
                            charge = int(charge_str)
                        except ValueError:
                            logger.warning(f"Could not parse charge '{charge_str}', using 0")
                            charge = 0
                        break
    except Exception as e:
        logger.warning(f"Could not read charge from CONTROL.txt: {e}, using 0")

    input_file_path = _parse_control_for_input_file(control_file_path)
    if not input_file_path.exists():
        # Recalc safety net: the geometry named in CONTROL.txt (often input.xyz)
        # may not be present in the run directory (it is a derived file that is
        # not always staged/persisted), but the real coordinates usually survive
        # as input.txt / start.txt. Fall back to a sibling that actually holds
        # coordinates instead of aborting the electron count.
        from delfin import define
        control_dir = resolve_path(control_file_path).parent
        recovered = None
        for sibling in ("input.txt", "start.txt"):
            candidate = control_dir / sibling
            if candidate != input_file_path and define._has_coordinates(candidate):
                recovered = candidate
                break
        if recovered is None:
            logger.error(f"Input file '{input_file_path}' not found.")
            return None
        logger.warning(
            "Input file '%s' not found; using sibling geometry '%s' for electron "
            "count (recalc safety net).", input_file_path.name, recovered.name,
        )
        input_file_path = recovered

    try:
        with input_file_path.open('r', encoding='utf-8', errors="ignore") as input_file:
            file_content = input_file.read()
            lines = file_content.splitlines(keepends=True)
    except Exception as e:
        logger.error(f"Error reading the file '{input_file_path}': {e}")
        return None

    # A SMILES by the build's own detector (pipeline.normalize_input_file).
    source = "coordinates"
    smiles_text = _smiles_the_build_reads(file_content)
    if smiles_text is not None:
        logger.info(f"SMILES detected in {input_file_path.name}")

        # Fast path for DELFIN workflows that already normalized SMILES to
        # start.txt; before the build it may be a stale one, so the SMILES counts.
        start_path = input_file_path.parent / "start.txt"
        start_lines = None
        if start_path.exists() and not before_build:
            try:
                start_lines = start_path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
                logger.debug("Using existing start.txt for electron counting")
            except Exception as e:
                logger.warning(f"Could not read start.txt for electron counting: {e}")
        if start_lines is not None:
            lines = start_lines
        else:
            smiles_electrons, source = _smiles_electrons_with_source(smiles_text)
            if smiles_electrons is not None:
                if source == "smiles":
                    from delfin.common.spin_parity import smiles_count_is_exact
                    if not smiles_count_is_exact(smiles_text):
                        source = "smiles_with_metal"
                total_electrons_actual = smiles_electrons - charge
                multiplicity_guess = 1 if (total_electrons_actual % 2 == 0) else 2
                logger.debug(
                    "Electron count from SMILES: neutral=%d, charge=%d, actual=%d, multiplicity=%d",
                    smiles_electrons,
                    charge,
                    total_electrons_actual,
                    multiplicity_guess,
                )
                return smiles_electrons, multiplicity_guess, source
            source = "smiles_heavy_atoms"
            logger.warning(
                "Could not derive electron count directly from SMILES; falling back to line-based parsing."
            )

    # If XYZ: skip first two lines (natoms + comment)
    coord_lines = lines[2:] if _looks_like_xyz(lines) else lines[:]

    total_electrons_txt = 0
    for line in coord_lines:
        ls = line.strip()
        if not ls or ls == '*':
            continue
        parts = ls.split()
        if not parts:
            continue
        m = _ELEM_FROM_TOKEN.match(parts[0])
        if not m:
            if ls[0].isalpha() and source == "coordinates":
                # A word, not an atom ("ammonia" under a lone "N"): the text
                # is no coordinate block DELFIN can count, so not exact.
                logger.warning(f"Not an atom line: {ls}")
                source = "coordinates_with_unknown_symbols"
            continue
        sym = m.group(1)
        sym = sym[0].upper() + (sym[1].lower() if len(sym) > 1 else "")
        if sym in _ATOM_ELECTRONS:
            total_electrons_txt += _ATOM_ELECTRONS[sym]
        else:
            logger.warning(f"Unknown element '{sym}' in line: {line.strip()}")
            if source == "coordinates":
                # The count leaves this atom out (D, Xx): not exact.
                source = "coordinates_with_unknown_symbols"

    # Calculate actual electron count after charge correction
    total_electrons_actual = total_electrons_txt - charge

    # Determine multiplicity based on ACTUAL electron count (after charge correction)
    multiplicity_guess = 1 if (total_electrons_actual % 2 == 0) else 2

    logger.debug(f"Electron count: neutral={total_electrons_txt}, charge={charge}, "
                 f"actual={total_electrons_actual}, multiplicity={multiplicity_guess}")

    return total_electrons_txt, multiplicity_guess, source
