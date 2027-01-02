"""One folder for every crystal-derived table DELFIN reads.

MANTA, WEDDELL and the ranking read numbers that were measured on crystal
structures. The tables shipped with DELFIN come from the Crystallography Open
Database (COD, CC0). A holder of a Cambridge Structural Database (CSD) licence
can build the same tables from the CSD; those tables are licensed data and are
for CSD licence holders only: they must never be published or committed.

This module puts all such tables into ONE folder::

    <root>/
        manta/      the tables of MANTA and MANTA2 (frame_realism.json, ml_targets_bv.tsv, ...)
        weddell/    WEDDELL's calibration tables (what WEDDELL_CALIBRATION_DIR names)
        ranking/    the crystal-frequency table of the ranking (crystal_frequency.tsv)
        embedded/   overrides of the constants in the code (``table()``; one <name>.tsv each)
        MANIFEST.json   written by ``delfin crystal-tables build``

Where the root is:

1. ``DELFIN_CRYSTAL_TABLES_DIR`` when set (``none`` / ``off`` switches the
   folder off: then only the shipped COD tables and explicit variables count);
2. else ``~/.delfin/crystal_tables`` when that folder exists;
3. else there is no folder, and DELFIN reads the shipped COD tables -- exactly
   the behaviour without this module.

How a table is chosen (per table, first hit wins):

1. its own environment variable (for example ``DELFIN_FRAME_REALISM_TABLE``,
   ``WEDDELL_CALIBRATION_DIR``) -- an explicit variable always wins;
2. the file in the folder;
3. the shipped COD table (or none, for the tables DELFIN does not ship).

The folder works by setting those same environment variables, once, when
``delfin`` is imported (:func:`apply_to_environ`), and only for variables that
are not set. A run with a folder is therefore the same run as one with the
variables pointing at the folder's files; nothing in MANTA or WEDDELL reads
this module. The variables that a folder supplies are inherited by every child
process like any other variable.
"""
from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass
from typing import Dict, List, MutableMapping, Optional

__all__ = [
    "ROOT_ENV",
    "DEFAULT_ROOT",
    "WEDDELL_DIR_ENV",
    "MANIFEST_NAME",
    "TableSlot",
    "SLOTS",
    "AREAS",
    "root_dir",
    "folder_file",
    "weddell_folder",
    "apply_to_environ",
    "resolve_table",
    "resolve_weddell",
    "tables_status",
    "tables_provenance",
    "table_content_sha256",
    "ct_file_sha256",
    "TableOverrideError",
    "MODES",
    "env_alias",
    "all_slots",
    "installed_overrides",
    "check_overrides",
]


class TableOverrideError(ValueError):
    """An installed override of a crystal-derived table cannot be read.

    The message names the slot and the file. Callers that tolerate a failing
    detector (``except Exception``) must let this one through: a broken
    override must stop the run, never switch a detector off in silence.
    """


#: How a folder's embedded table relates to the default: ``replace`` (the
#: file's rows are the table; every key of the default must be present) or
#: ``extend`` (the default's rows, the file's rows on top, new keys added).
MODES = ("replace", "extend")

ROOT_ENV = "DELFIN_CRYSTAL_TABLES_DIR"
DEFAULT_ROOT = os.path.join("~", ".delfin", "crystal_tables")
_OFF = {"none", "off", "0", "no", "false"}
WEDDELL_DIR_ENV = "WEDDELL_CALIBRATION_DIR"
MANIFEST_NAME = "MANIFEST.json"

_PKG = os.path.dirname(os.path.abspath(__file__))
_DELFIN = os.path.dirname(_PKG)
_MANTA_DATA = os.path.join(_DELFIN, "manta", "data")
_WEDDELL_SHIPPED = os.path.join(_DELFIN, "weddell", "calibration")
#: WEDDELL_COD_RECAL's document (counted in a summary only with the switch on) and its per-table slots
_RECAL_DOC_REL = "weddell/_embedded_bands.json"
_RECAL_SLOT_PREFIX = "embedded/cod_recal."


@dataclass(frozen=True)
class TableSlot:
    """One table: where it sits in the folder, the variable that names it, the shipped default."""

    area: str                     # "manta" | "weddell" | "ranking"
    name: str                     # file name inside <root>/<area>/
                                #   ("+" prefix of a scalar: the variable itself)
    env: Optional[str]            # the variable that names this one file (None: reached through WEDDELL_CALIBRATION_DIR)
    shipped: Optional[str]        # the shipped COD table, or None (DELFIN ships none)
    what: str                     # one line: what the table holds and who reads it
    kind: str = "file"              # "file" (path variable) | "weddell_file"
                                     #   (inside WEDDELL_CALIBRATION_DIR) | "embedded"
    merge_key: Optional[str] = None  # the column or JSON path that identifies one row
    generator: Optional[dict] = None  # {"cod": module, "csd": module|None}; None = none exists

    @property
    def rel(self) -> str:
        return f"{self.area}/{self.name}"


#: Every crystal-derived table with a variable of its own. WEDDELL's
#: calibration tables are one folder (WEDDELL_CALIBRATION_DIR), searched file
#: by file before the shipped folder; only the pyramid table has a variable too.
SLOTS: List[TableSlot] = [
    TableSlot("manta", "frame_realism.json", "DELFIN_FRAME_REALISM_TABLE",
              os.path.join(_MANTA_DATA, "frame_realism_cod.json"),
              "frame realism bands per geometric class (frame_realism, switch DELFIN_FRAME_REALISM_RANK)", kind="file", merge_key="all.<class>", generator=None),
    TableSlot("manta", "ml_targets_bv.tsv", "DELFIN_FFFREE_ML_TARGETS_BV_TABLE",
              os.path.join(_MANTA_DATA, "ml_targets_cod.tsv"),
              "bond-valence metal-donor targets (_ml_targets_bv, switch DELFIN_FFFREE_ML_TARGETS_BV)", kind="file", merge_key="Metal|Donor", generator=None),
    TableSlot("manta", "mc_len.tsv", "DELFIN_FFFREE_MC_LEN_TABLE", None,
              "per-metal M-C target lengths (ml_tables, switch DELFIN_FFFREE_MC_LEN_CRYSTAL)", kind="file", merge_key="Metal", generator=None),
    TableSlot("manta", "theta.tsv", "DELFIN_FFREE_THETA_TABLE", None,
              "per-period donor angles and ring angles (_energy_terms, switch DELFIN_FFREE_THETA_SIGNATURE)", kind="file", merge_key="period|donor", generator=None),
    TableSlot("manta", "arom_ratio.tsv", "DELFIN_FFFREE_AROM_RATIO_TABLE", None,
              "element-normalised aromaticity threshold (_arom_criterion)", kind="file", merge_key="element", generator=None),
    TableSlot("manta", "chelate_fold.tsv", "DELFIN_FFFREE_ORIENT_CHELATE_PLANE_TABLE", None,
              "chelate fold windows (ligand_placement, DELFIN_FFFREE_ORIENT_CHELATE_PLANE=3)", kind="file", merge_key="donor|CN", generator=None),
    TableSlot("manta", "ligand_swing.tsv", "DELFIN_FFFREE_ORIENT_SWING_TABLE", None,
              "per-CN donor bending windows (ligand_placement, switch DELFIN_FFFREE_ORIENT_SWING)", kind="file", merge_key="donor|CN", generator=None),
    TableSlot("manta", "ml_me_bands.tsv", "DELFIN_ML_ME_BANDS", None,
              "terminal M=E multiple-bond lengths (ml_tables._ml_me_band)", kind="file", merge_key="Metal|E", generator=None),
    TableSlot("manta", "bond_bands.tsv", "DELFIN_FFREE_BOND_BANDS", None,
              "measured bond bands (_energy_terms, switch DELFIN_FFREE_BOND_BAND)", kind="file", merge_key="Metal|Donor|me", generator=None),
    TableSlot("manta", "angle_bands.tsv", "DELFIN_FFREE_ANGLE_BANDS", None,
              "measured angle bands (_energy_terms, switch DELFIN_FFREE_ANGLE_BAND)", kind="file", merge_key="Metal|Donor", generator=None),
    TableSlot("manta", "md_bands.tsv", "DELFIN_FFREE_MD_BANDS", None,
              "metal-donor bands (polyhedra)", kind="file", merge_key="Metal|Donor", generator=None),
    TableSlot("manta", "dmd_bands.tsv", "DELFIN_FFREE_DMD_BANDS", None,
              "donor-metal-donor bands (assemble_chelate)", kind="file", merge_key="Metal|Donor1|Donor2", generator=None),
    TableSlot("weddell", "_pyramid_env_ceilings.py", "DELFIN_EYE_PYRAMID_TABLE",
              os.path.join(_WEDDELL_SHIPPED, "_pyramid_env_ceilings.py"),
              "Walsh-angle ceilings read with DELFIN_EYE_PYRAMID_TABLE_REBUILT=1 (detectors/_pyramid_table)", kind="weddell_file", merge_key="centre|neighbours|bondclass|hN", generator=None),
    TableSlot("ranking", "crystal_frequency.tsv", "DELFIN_RANKING_TABLE",
              os.path.join(_PKG, "data", "crystal_frequency_cod.tsv"),
              "crystal frequency of every arrangement per coordination pattern (the R2 ranking)", kind="file", merge_key="pattern", generator=None),

    # --- WEDDELL calibration files: each one a slot (loader, merge key,
    #     generator; source COD per the calibration README) ---
    TableSlot("weddell", "_ml_prior.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_ml_prior.json"),
              "metal-ligand length band per metal|donor|kind (find_ml_bond_length.py:277)",
              kind="weddell_file", merge_key="metal|donor|kind",
              generator={"cod": "delfin/weddell/detectors/find_ml_bond_length.py calibrate --cap 100000", "csd": None}),
    TableSlot("weddell", "_ml_multiple_bond_bands.tsv", None,
              os.path.join(_WEDDELL_SHIPPED, "_ml_multiple_bond_bands.tsv"),
              "terminal M=E lengths, shortening mu(me)/mu(sigma) per pair (MANTA ml_tables._ml_me_band)",
              kind="weddell_file", merge_key="metal|donor|kind",
              generator={"cod": "delfin/weddell/tools/calibration/ml_multiple_bond_bands.py --from _ml_prior.json --min-n 50", "csd": None}),
    TableSlot("weddell", "_hydride_prior.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_hydride_prior.json"),
              "M-H / M...B(H) bands per metal, period row and mode (find_hydride_donor.py:123)",
              kind="weddell_file", merge_key="metal|period|mode",
              generator={"cod": "delfin/weddell/detectors/find_hydride_donor.py calibrate --cap 100000", "csd": None}),
    TableSlot("weddell", "_org_bond_prior.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_org_bond_prior.json"),
              "organic bond length band per element pair|order (find_organic_bond_length.py:121)",
              kind="weddell_file", merge_key="pair|order",
              generator={"cod": "delfin/weddell/detectors/find_organic_bond_length.py calibrate --cap 3000", "csd": None}),
    TableSlot("weddell", "_donor_hyb_bands.tsv", None,
              os.path.join(_WEDDELL_SHIPPED, "_donor_hyb_bands.tsv"),
              "donor sigma-angle band per donor element|partners (find_donor_hybridisation)",
              kind="weddell_file", merge_key="donor|partners",
              generator={"cod": "delfin/weddell/detectors/find_donor_hybridisation.py --calibrate 60000", "csd": None}),
    TableSlot("weddell", "_metal_overlap_floor.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_metal_overlap_floor.json"),
              "0.1st percentile of d(M-X)/(rM+rX) per pair and donor (find_metal_atom_overlap.py:133)",
              kind="weddell_file", merge_key="pair|donor",
              generator={"cod": "delfin/weddell/detectors/find_metal_atom_overlap.py --ratios --floors --nmin 200", "csd": None}),
    TableSlot("weddell", "_torsion_landscape.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_torsion_landscape.json"),
              "populated 10-degree torsion bins per bond type (find_torsion.py:308)",
              kind="weddell_file", merge_key="class|bin",
              generator={"cod": "delfin/weddell/detectors/find_torsion.py calibrate --cap 100000", "csd": None}),
    TableSlot("weddell", "_core_p999_bands.py", None,
              os.path.join(_WEDDELL_SHIPPED, "_core_p999_bands.py"),
              "p99.9 stretch/compress band per pair, angle deviation per hybridisation (whole_system_anomaly.py:131, DELFIN_CORE_P999=1)",
              kind="weddell_file", merge_key="pair|bucket",
              generator={"cod": "delfin/weddell/tools/calibration/calibrate_core_p999.py --sample 40000 --seed 0", "csd": None}),
    TableSlot("weddell", "_bond_sig_bands.py", None,
              os.path.join(_WEDDELL_SHIPPED, "_bond_sig_bands.py"),
              "bond length band per two-sided atom signature, 7 aggregation levels (find_env_realism.py:79, DELFIN_EYE_ENV_REALISM=1)",
              kind="weddell_file", merge_key="signature|level",
              generator={"cod": "delfin/weddell/tools/calibration/bond_sig_bands.py --min-n 200", "csd": None}),
    TableSlot("weddell", "_torsion_l1.tsv", None,
              os.path.join(_WEDDELL_SHIPPED, "_torsion_l1.tsv"),
              "pure-single reference length L1 per element pair (torsion_band.py:170, DELFIN_EYE_TORSION_BAND=1)",
              kind="weddell_file", merge_key="pair",
              generator={"cod": "delfin/weddell/tools/calibration/torsion_band_tables.py --min-n 200", "csd": None}),
    TableSlot("weddell", "_torsion_bands.tsv", None,
              os.path.join(_WEDDELL_SHIPPED, "_torsion_bands.tsv"),
              "torsion deviation quantiles per coarse bin (torsion_band.py:187)",
              kind="weddell_file", merge_key="pair|ringclass|shortening|endclasses",
              generator={"cod": "delfin/weddell/tools/calibration/torsion_band_tables.py --min-n 200", "csd": None}),
    TableSlot("weddell", "_torsion_sigbands.tsv", None,
              os.path.join(_WEDDELL_SHIPPED, "_torsion_sigbands.tsv"),
              "torsion deviation quantiles per local signature (torsion_band.py:208)",
              kind="weddell_file", merge_key="signature",
              generator={"cod": "delfin/weddell/tools/calibration/torsion_band_tables.py --min-n 200", "csd": None}),
    TableSlot("weddell", "_cshm_bands.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_cshm_bands.json"),
              "CShM p1..p99 per (CN, best-fit shape) (metric_coord_shape.py:265)",
              kind="weddell_file", merge_key="CN|shape",
              generator={"cod": "delfin/weddell/tools/calibration/cshm_bands.py --sample 15000 --seed 0", "csd": None}),
    TableSlot("weddell", "_embedded_bands.json", None,
              os.path.join(_WEDDELL_SHIPPED, "_embedded_bands.json"),
              "the detectors' embedded statistics re-measured on a corpus, read with WEDDELL_COD_RECAL "
              "(detectors/_cod_recal.py; each table also the embedded slot cod_recal.<table>)",
              kind="weddell_file", merge_key="tables.<table>.values.<key>",
              generator={"cod": "delfin/crystaltables/generators/weddell_embedded.py build --part calib "
                                "--exclude-suffix 0",
                         "csd": "delfin/crystaltables/generators/weddell_embedded.py build"}),
    # --- table variables no slot carried yet: slot only, no behaviour change ---
    TableSlot("manta", "+DELFIN_FFREE_TORSION_L1", "DELFIN_FFREE_TORSION_L1", None,
                                "L1 reference lengths by path (_energy_terms.py:1010)",
              kind="file", merge_key="pair", generator=None),
    TableSlot("manta", "+DELFIN_FFFREE_LIGAND_SWING_CSHM", "DELFIN_FFFREE_LIGAND_SWING_CSHM", None,
                                "ligand swing CShM threshold scalar (joint_declash.py:374)",
              kind="embedded", merge_key="value", generator=None),
    TableSlot("manta", "+DELFIN_FFFREE_LIGAND_SWING_MAX_START_CSHM", "DELFIN_FFFREE_LIGAND_SWING_MAX_START_CSHM", None,
                                "swing start CShM ceiling scalar (joint_declash.py:477)",
              kind="embedded", merge_key="value", generator=None),
    TableSlot("manta", "+DELFIN_FFREE_INVVAR", "DELFIN_FFREE_INVVAR", None,
                                "inversevariance switch in the bond/angle terms (_energy_terms.py:757, 877)",
              kind="embedded", merge_key="value", generator=None),
    TableSlot("weddell", "+DELFIN_CSHM_BANDS", "DELFIN_CSHM_BANDS", None,
                                "names the CShM band file explicitly (metric_coord_shape.py:264)",
              kind="file", merge_key="shape", generator=None),
    TableSlot("weddell", "+DELFIN_RUNTIME_THRESHOLDS_YAML", "DELFIN_RUNTIME_THRESHOLDS_YAML", None,
              "threshold YAML path (calibration_framework.py:678)",
              kind="file", merge_key="detector", generator=None),

    # --- fragment-index variables (metric_cod_fragment_lookup.py:40-56,
    #     geometry_reference.py:32): slot only, no behaviour change. The
    #     licensed backend behind geometry_reference's CSD path
    #     (CSD_LICENCE_FILE / CCDC_API_KEY / CSDHOME, geometry_reference.py:91-93)
    #     is a runtime credential, not a table, and stays unregistered. ---
    TableSlot("weddell", "+COD_FRAGMENT_INDEX", "COD_FRAGMENT_INDEX", None,
              "COD fragment index path, else _config.fragment_index() (metric_cod_fragment_lookup.py:40)",
              kind="file", merge_key="fragment", generator=None),
    TableSlot("weddell", "+CRYSTAL_FRAGMENT_INDEX", "CRYSTAL_FRAGMENT_INDEX", None,
              "optional second index from the user's own corpus (metric_cod_fragment_lookup.py:44)",
              kind="file", merge_key="fragment", generator=None),
    TableSlot("weddell", "+FRAGMENT_INDEX_MODE", "FRAGMENT_INDEX_MODE", None,
              "cod|ccdc|dual|dual_sqlite selector (metric_cod_fragment_lookup.py:45)",
              kind="embedded", merge_key="value", generator=None),
    TableSlot("weddell", "+COD_FRAGMENT_SQLITE", "COD_FRAGMENT_SQLITE", None,
              "open-corpus SQLite for the dual_sqlite mode (metric_cod_fragment_lookup.py:54)",
              kind="file", merge_key="fragment", generator=None),
    TableSlot("weddell", "+WEDDELL_FRAGMENT_SQLITE", "WEDDELL_FRAGMENT_SQLITE", None,
              "legacy alias of COD_FRAGMENT_SQLITE (metric_cod_fragment_lookup.py:55)",
              kind="file", merge_key="fragment", generator=None),
    TableSlot("weddell", "+CRYSTAL_FRAGMENT_SQLITE", "CRYSTAL_FRAGMENT_SQLITE", None,
              "crystal-corpus SQLite for the dual_sqlite mode (metric_cod_fragment_lookup.py:56)",
              kind="file", merge_key="fragment", generator=None),
    TableSlot("weddell", "+DELFIN_FRAGMENT_LIB", "DELFIN_FRAGMENT_LIB", None,
              "geometry_reference.py:32 — names the fragment library explicitly",
              kind="file", merge_key="fragment", generator=None),
    # --- the COD internal-coordinate statistic of the WEDDELL2 likelihood (spec cod_coord_v1):
    #     shipped as gzipped text (COD, CC0); built from COD or from a CSD export ---
    TableSlot("weddell", "cod_coord_q.tsv.gz", "WEDDELL2_COD_COORD_TABLE",
              os.path.join(_WEDDELL_SHIPPED, "cod_coord_q.tsv.gz"),
              "per-coordinate surprise s of ML/LML/MDX/B/A/T (cod_coord_likelihood, switch WEDDELL2_COD_LIKELIHOOD)",
              kind="file", merge_key="type|level|key",
              generator={"cod": "python -m delfin.crystaltables.cod_coord_build COD_DIR OUT_TABLE.tsv.gz",
                         "csd": "python -m delfin.crystaltables.cod_coord_build CSD_EXPORT_DIR [COD_DIR] OUT_TABLE"}),
]

AREAS = ("manta", "weddell", "ranking")


def _ct_abspath(p: str) -> str:
    return os.path.abspath(os.path.expanduser(p))


def _ct_home_relative(p: Optional[str]) -> Optional[str]:
    """A path as a result may record it: the home folder written as ``~``."""
    if not p:
        return p
    home = os.path.expanduser("~")
    ap = os.path.abspath(p)
    if home and home != "/" and (ap == home or ap.startswith(home + os.sep)):
        return "~" + ap[len(home):]
    return ap


def root_dir(environ: Optional[MutableMapping[str, str]] = None) -> Optional[str]:
    """The crystal-tables folder in use, or None (no folder: shipped COD tables only)."""
    env = os.environ if environ is None else environ
    raw = (env.get(ROOT_ENV) or "").strip()
    if raw:
        if raw.lower() in _OFF:
            return None
        return _ct_abspath(raw)
    d = _ct_abspath(DEFAULT_ROOT)
    return d if os.path.isdir(d) else None


def folder_file(slot: TableSlot, root: Optional[str]) -> Optional[str]:
    """The slot's file in the folder when it exists there, else None."""
    if not root:
        return None
    p = os.path.join(root, slot.area, slot.name)
    return p if os.path.isfile(p) else None


def env_alias(var: str) -> str:
    """The shell-safe spelling of a variable name: dots to underscores, upper case.

    An embedded table's variable carries its dotted name
    (``DELFIN_TABLE_FIND_ANGLE_REALISM._P3_CUT``), which bash cannot
    ``export``; ``DELFIN_TABLE_FIND_ANGLE_REALISM__P3_CUT`` is accepted too.
    """
    return var.replace(".", "_").upper()


def slot_env_value(slot: TableSlot, environ: Optional[MutableMapping[str, str]] = None) -> str:
    """The value of the slot's variable, or of its shell-safe alias (the exact name wins)."""
    env = os.environ if environ is None else environ
    if not slot.env:
        return ""
    for name in (slot.env, env_alias(slot.env)):
        val = (env.get(name) or "").strip()
        if val:
            return val
    return ""


def weddell_folder(root: Optional[str]) -> Optional[str]:
    """``<root>/weddell`` when it exists and holds at least one file."""
    if not root:
        return None
    d = os.path.join(root, "weddell")
    try:
        if os.path.isdir(d) and any(os.path.isfile(os.path.join(d, f)) for f in os.listdir(d)):
            return d
    except OSError:
        return None
    return None


def apply_to_environ(environ: Optional[MutableMapping[str, str]] = None) -> Dict[str, str]:
    """Point every UNSET table variable at its file in the folder; return what was set.

    Called once when ``delfin`` is imported. Without a folder nothing is set
    and nothing changes. An explicit variable is never overwritten.
    """
    env = os.environ if environ is None else environ
    root = root_dir(env)
    if not root or not os.path.isdir(root):
        return {}
    applied: Dict[str, str] = {}
    for slot in SLOTS:
        if slot.env is None or env.get(slot.env):
            continue
        p = folder_file(slot, root)
        if p:
            env[slot.env] = p
            applied[slot.env] = p
    wd = weddell_folder(root)
    if wd and not env.get(WEDDELL_DIR_ENV):
        env[WEDDELL_DIR_ENV] = wd
        applied[WEDDELL_DIR_ENV] = wd
    return applied


# ------------------------------------------------------------------------------------------- reading
_SHA_CACHE: Dict[tuple, str] = {}


def table_content_sha256(path: str) -> str:
    """Content checksum of a table: provenance markers and comment lines stripped (the
    definition of WEDDELL's compare_tables), so a rebuild with another label still matches."""
    try:
        st = os.stat(path)
    except OSError:
        return ""
    key = (os.path.abspath(path), st.st_mtime_ns, st.st_size)
    if key not in _SHA_CACHE:
        from delfin.weddell.tools.calibration.compare_tables import content_sha256
        _SHA_CACHE[key] = content_sha256(path)
    return _SHA_CACHE[key]


def ct_file_sha256(path: str) -> str:
    """sha256 of the bytes of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_table(slot: TableSlot, environ: Optional[MutableMapping[str, str]] = None) -> Dict[str, Optional[str]]:
    """``{path, source}`` of the table a run reads for this slot.

    source: ``folder`` (read from the folder), ``env`` (an explicit variable),
    ``shipped`` (the COD table of DELFIN) or ``none`` (no table: the reader
    keeps its built-in rule).
    """
    env = os.environ if environ is None else environ
    if slot.area == "weddell" and slot.name == COD_COORD_SLOT:
        return resolve_cod_coord(env)
    mine = folder_file(slot, root_dir(env))
    if slot.env is None:
        # a weddell calibration file: no variable of its own names it. The
        # order of _config.calibration_file: WEDDELL_CALIBRATION_DIR first (an
        # explicit one, or the folder's weddell/ that apply_to_environ points
        # it at), then the shipped COD table, else nothing.
        wdir = (env.get(WEDDELL_DIR_ENV) or "").strip()
        if wdir:
            p = os.path.join(wdir, slot.name)
            if os.path.isfile(p):
                same = bool(mine) and _ct_abspath(p) == _ct_abspath(str(mine))
                return {"path": p, "source": "folder" if same else "env"}
        elif mine and os.path.isfile(mine):
            return {"path": mine, "source": "folder"}
        if slot.shipped and os.path.isfile(slot.shipped):
            return {"path": slot.shipped, "source": "shipped"}
        return {"path": None, "source": "none"}
    val = slot_env_value(slot, env)
    if val:
        same = bool(mine) and _ct_abspath(val) == _ct_abspath(str(mine))
        return {"path": val, "source": "folder" if same else "env"}
    if mine:
        return {"path": mine, "source": "folder"}
    if slot.shipped and os.path.isfile(slot.shipped):
        return {"path": slot.shipped, "source": "shipped"}
    return {"path": None, "source": "none"}


#: The COD coordinate table of WEDDELL2_COD_LIKELIHOOD: one resolver for the detector that reads it
#: and for this register's record of it, so the record always names the table actually read.
COD_COORD_SLOT = "cod_coord_q.tsv.gz"
#: The names a folder may hold, first hit wins: the text table, then a licence holder's npz.
COD_COORD_NAMES = (COD_COORD_SLOT, "cod_coord_q.npz")  # license-guard: allow -- a user folder's file name, never shipped
COD_COORD_SWITCH = "WEDDELL2_COD_LIKELIHOOD"
#: The table and the line the likelihood reads (the table also with the fine order F, cod_coord_slot_read).
#: Switch off, the table is never read and never recorded
#: (a file of yours in the folder included); the line, an embedded constant, only when overridden.
COD_COORD_RELS = ("weddell/" + COD_COORD_SLOT, "embedded/cod_coord_likelihood.P999.tsv")


def cod_coord_switch_on(environ: Optional[MutableMapping[str, str]] = None) -> bool:
    """Whether the environment turns the COD coordinate likelihood on."""
    env = os.environ if environ is None else environ
    return (env.get(COD_COORD_SWITCH) or "0").strip() == "1"


#: The fine order F of WEDDELL (delfin/weddell/detectors/cod_fine.py) reads the same table, not the line.
FINE_SWITCH = "WEDDELL2_FINE_ORDER"


def cod_coord_slot_read(rel: str, environ: Optional[MutableMapping[str, str]] = None) -> bool:
    """Whether a judge with the environment *environ* reads the COD coordinate slot *rel*: the
    likelihood (WEDDELL2_COD_LIKELIHOOD=1) reads the table and its line, the fine order F
    (WEDDELL2_FINE_ORDER=1) the table alone."""
    env = os.environ if environ is None else environ
    if cod_coord_switch_on(env):
        return True
    return rel == COD_COORD_RELS[0] and (env.get(FINE_SWITCH) or "0").strip() == "1"


def resolve_cod_coord(environ: Optional[MutableMapping[str, str]] = None) -> Dict[str, Optional[str]]:
    """``{path, source}`` of the COD coordinate table, first hit wins: the variable
    WEDDELL2_COD_COORD_TABLE (``none``/``off``: no table, source ``none``); the crystal-tables
    folder, its weddell/ area then its root (``folder``); WEDDELL_CALIBRATION_DIR when it is not
    the folder's weddell/ (``env``); the shipped COD table (``shipped``)."""
    env = os.environ if environ is None else environ
    slot = next(s for s in SLOTS if s.name == COD_COORD_SLOT)
    root = root_dir(env)
    in_folder = None
    if root:
        for d in (os.path.join(root, slot.area), root):
            for name in COD_COORD_NAMES:
                p = os.path.join(d, name)
                if os.path.isfile(p):
                    in_folder = in_folder or p
    val = slot_env_value(slot, env)
    if val:
        if val.lower() in _OFF:
            return {"path": None, "source": "none"}
        same = bool(in_folder) and _ct_abspath(val) == _ct_abspath(str(in_folder))
        return {"path": val, "source": "folder" if same else "env"}
    if in_folder:
        return {"path": in_folder, "source": "folder"}
    wdir = (env.get(WEDDELL_DIR_ENV) or "").strip()
    if wdir:
        for name in COD_COORD_NAMES:
            p = os.path.join(wdir, name)
            if os.path.isfile(p):
                return {"path": p, "source": "env"}
    if slot.shipped and os.path.isfile(slot.shipped):
        return {"path": slot.shipped, "source": "shipped"}
    return {"path": None, "source": "none"}


def cod_coord_source(path: str) -> Optional[str]:
    """The ``source`` a COD coordinate table records (text header or npz meta), or None."""
    try:
        import gzip
        import zipfile
        with open(path, "rb") as fh:
            magic = fh.read(4)
        if magic[:2] == b"\x1f\x8b":
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                for _ in range(8):
                    ln = fh.readline()
                    if ln.startswith("# source:"):
                        return ln[len("# source:"):].strip() or None
            return None
        if magic == b"PK\x03\x04":
            with zipfile.ZipFile(path) as zf, zf.open("meta.npy") as fh:
                import numpy as np
                meta = json.loads(str(np.lib.format.read_array(fh, allow_pickle=False)))
            src = meta.get("source")
            return str(src) if src else None
    except Exception:                                   # noqa: BLE001 - an unreadable file names no source
        return None
    return None


def resolve_weddell(environ: Optional[MutableMapping[str, str]] = None) -> Dict[str, Optional[str]]:
    """``{path, source}`` of WEDDELL's calibration folder (per file the shipped folder is the fallback)."""
    env = os.environ if environ is None else environ
    wd = weddell_folder(root_dir(env))
    val = (env.get(WEDDELL_DIR_ENV) or "").strip()
    if val:
        same = bool(wd) and _ct_abspath(val) == _ct_abspath(str(wd))
        return {"path": val, "source": "folder" if same else "env"}
    if wd:
        return {"path": wd, "source": "folder"}
    return {"path": _WEDDELL_SHIPPED, "source": "shipped"}


_MARKER_CACHE: Dict[tuple, Optional[str]] = {}


def _cached_marker(path: str, key: str, kind: str, read) -> Optional[str]:
    """``read(path)``, remembered by (path, mtime_ns, size, key, kind)."""
    try:
        st = os.stat(path)
    except OSError:
        return None
    ck = (os.path.abspath(path), st.st_mtime_ns, st.st_size, key, kind)
    if ck not in _MARKER_CACHE:
        try:
            _MARKER_CACHE[ck] = read(path)
        except (OSError, ValueError, RecursionError, MemoryError):
            # a broken or hostile table (deep nesting, huge numbers) has no marker;
            # the record must not take the reading down
            _MARKER_CACHE[ck] = None
    return _MARKER_CACHE[ck]


def table_marker(path: str, key: str = "source") -> Optional[str]:
    """The provenance marker (``# source: ...`` or a JSON ``source`` key) of a table.

    Read once per file version (cached by path, mtime_ns and size)."""
    def read(p):
        if p.endswith(".json"):
            with open(p, encoding="utf-8") as fh:
                d = json.load(fh)
            if isinstance(d, dict):
                v = d.get(key) or (d.get("meta") or {}).get(key)
                return str(v) if v else None
            return None
        with open(p, encoding="utf-8", errors="replace") as fh:
            for i, ln in enumerate(fh):
                if i > 60:
                    break
                s = ln.strip()
                if s.lower().startswith(f"# {key}:"):
                    return s.split(":", 1)[1].strip()
        return None
    return _cached_marker(path, key, "full", read)


#: How much of a variable-named file (a fragment index, an SQLite file) the
#: register reads for its marker: the head only, never the whole file.
_HEAD_BYTES = 8192


def head_marker(path: str, key: str = "source") -> Optional[str]:
    """The ``source`` marker in the first few KB of a file, or None.

    For the files a ``+`` slot names (fragment indexes of hundreds of MB,
    SQLite files): a ``# source:`` line or a JSON ``"source": "..."`` near the
    start counts; nothing past the head is read, and the result is cached by
    (path, mtime_ns, size).
    """
    import re

    def read(p):
        with open(p, "rb") as fh:
            head = fh.read(_HEAD_BYTES).decode("utf-8", errors="replace")
        m = re.search(r'"%s"\s*:\s*"((?:[^"\\]|\\.)*)"' % re.escape(key), head)
        if m:
            return m.group(1).strip() or None
        for ln in head.splitlines()[:60]:
            s = ln.strip()
            if s.lower().startswith(f"# {key}:"):
                return s.split(":", 1)[1].strip() or None
        return None
    return _cached_marker(path, key, "head", read)


def _env_first(rel: str) -> Optional[str]:
    """The explicit variable that beats an embedded slot's file (``table(env_first=...)``)."""
    if rel in _EMBEDDED_ENV_FIRST:
        return _EMBEDDED_ENV_FIRST[rel]
    from delfin.crystaltables._embedded_slots import EMBEDDED_ENV_FIRST
    name = rel[len("embedded/"):-len(".tsv")] if rel.startswith("embedded/") else None
    return EMBEDDED_ENV_FIRST.get(name) if name else None


def tables_status(environ: Optional[MutableMapping[str, str]] = None,
                  checksums: bool = True) -> Dict[str, object]:
    """Which table every slot uses right now: the folder, a variable, or the shipped COD table."""
    env = os.environ if environ is None else environ
    root = root_dir(env)
    raw = (env.get(ROOT_ENV) or "").strip()
    if raw:
        root_from = "off" if raw.lower() in _OFF else ROOT_ENV
    else:
        root_from = "default" if root else None
    out: Dict[str, object] = {"root": root, "root_from": root_from}
    manifest = os.path.join(root, MANIFEST_NAME) if root else None
    if manifest and os.path.isfile(manifest):
        try:
            with open(manifest, encoding="utf-8") as fh:
                m = json.load(fh)
            out["manifest"] = {k: m.get(k) for k in ("source", "csd_version", "created", "delfin_version", "mode")}
        except (OSError, ValueError):
            out["manifest"] = {"error": "unreadable"}
    tabs: Dict[str, Dict[str, object]] = {}
    for slot in all_slots():
        r = resolve_table(slot, env)
        first = _env_first(slot.rel) if slot.area == "embedded" else None
        if slot.rel in COD_COORD_RELS and not cod_coord_slot_read(slot.rel, env) and (
                slot.area != "embedded" or (r["source"] in ("shipped", "none") and not (first and first in env))):
            continue                     # off: the table is never read; the line has an entry only when overridden
        rec: Dict[str, object] = dict(r, env=slot.env, what=slot.what)
        p = r["path"]
        plus = slot.name.startswith("+")
        if first and first in env:
            # an explicit variable beats this slot's file (the reader takes it first)
            rec.update(source="env-var", path=None, value=env[first], env=first)
        elif p and os.path.isfile(p) and plus:
            # a file a variable names (a fragment index, an SQLite file, up to
            # hundreds of MB): its size and time, and a marker from its head
            # only; never read whole
            st = os.stat(p)
            rec["size"], rec["mtime_ns"] = st.st_size, st.st_mtime_ns
            rec["marker"] = head_marker(p)
        elif p and os.path.isfile(p):
            rec["marker"] = (cod_coord_source(p) if slot.name == COD_COORD_SLOT and slot.area == "weddell"
                             else table_marker(p))
            if checksums:
                rec["content_sha256"] = table_content_sha256(p)
            if slot.area == "embedded":
                try:
                    rec["mode"] = embedded_mode(slot, p, env)
                except TableOverrideError as exc:
                    # listed, not hidden: the reading itself refuses the file
                    rec["mode"] = "invalid"
                    rec["problem"] = str(exc)
            elif rec["source"] in ("folder", "env"):
                # a file table replaces the shipped one file by file
                rec["mode"] = "replace"
        elif p and slot.kind == "embedded" and plus:
            # a scalar variable: its value is the setting, not a file name
            rec["value"] = p
            rec["path"] = None
        elif p:
            rec["missing"] = True
        tabs[slot.rel] = rec
    w = resolve_weddell(env)
    tabs["weddell/"] = dict(w, env=WEDDELL_DIR_ENV,
                            what="WEDDELL's calibration tables, searched file by file before the shipped COD folder")
    out["tables"] = tabs
    return out


def _override_label(marker: Optional[str]) -> Optional[str]:
    """The corpus a source marker names (its first ``;`` part)."""
    return marker.split(";")[0].strip() if marker else None


def tables_provenance(environ: Optional[MutableMapping[str, str]] = None) -> Dict[str, object]:
    """Compact record of the tables a build or a judge reading used, for its result.

    ``{"root": "~/...", "tables": {rel: source}, "modes": {rel: mode},
    "summary": {...}, "csd_legacy_defaults": n}``; a table from the folder or
    from a variable is recorded as ``folder:<16 hex>`` / ``env:<16 hex>`` (its
    content checksum), a shipped one as ``shipped``, a missing one as
    ``none``, an embedded constant without override as ``default:<label>``,
    one an explicit variable sets as ``env-var:<NAME>``. A file named by a
    ``+`` variable (fragment index, SQLite) is recorded by size and time
    (``env:size=<n>,mtime_ns=<t>``), never read whole; it counts as an
    override of the COD tables only when its head carries a non-COD
    ``source`` marker, or when it is a ``CRYSTAL_*`` variable (the user's own
    corpus by definition).

    The record does not depend on what the calling process imported: the
    embedded slots come from the static list (``_embedded_slots``), and every
    override is found from the folder's files and the variables in
    ``environ``. A parent that never imports a detector (the judge, the MANTA
    CLI) records what its child will read, so a cache keyed on this record
    sees an override as soon as it is installed.

    With ``WEDDELL_COD_RECAL`` on, ``"cod_recal"`` names the switch value, the
    families, the embedded-statistics document (``shipped`` / ``override:<16 hex>``)
    and that document's own ``source`` field; with the switch off the key is absent,
    and the document's slot is listed but left out of the summary (no detector reads it).
    A whole document from the folder or a variable also names the ``cod_recal.<table>``
    slots without an override of their own (its ``folder:`` / ``env:`` checksum).
    """
    env = os.environ if environ is None else environ
    st = tables_status(env, checksums=False)
    tabs: Dict[str, str] = {}
    modes: Dict[str, str] = {}
    labels: List[str] = []
    counted: Dict[str, str] = {}       # the slots the source/mixed arithmetic sees
    n_file_tables = 0                  # file tables read from the folder or a variable
    from delfin.weddell.cod_recal_switch import recal_provenance
    cr = recal_provenance(env)
    for rel, rec in st["tables"].items():          # type: ignore[union-attr]
        src = str(rec["source"])
        p = rec.get("path")
        plus = rel.partition("/")[2].startswith("+")
        if rel == _RECAL_DOC_REL and cr is None:
            # WEDDELL_COD_RECAL off: no detector reads the document, so it is recorded but not counted
            if src in ("folder", "env") and p and os.path.isfile(str(p)):
                src = f"{src}:{table_content_sha256(str(p))[:16]}"
            tabs[rel] = src
            continue
        if src == "env-var":
            src = f"env-var:{rec['env']}"
        elif src in ("folder", "env") and p and plus and "size" in rec:
            src = f"{src}:size={rec['size']},mtime_ns={rec['mtime_ns']}"
            lab = _override_label(rec.get("marker"))
            # a CRYSTAL_* variable names the user's own (non-COD) corpus by
            # definition; any other counts only with a non-COD head marker
            own = rel.partition("/")[2].startswith("+CRYSTAL_")
            if own or (lab and not lab.upper().startswith("COD")):
                counted[rel] = src
                if lab:
                    labels.append(lab)
        elif src in ("folder", "env") and p and os.path.isfile(str(p)):
            src = f"{src}:{table_content_sha256(str(p))[:16]}"
            counted[rel] = src
            if rel.startswith("embedded/"):
                if rec.get("mode"):
                    modes[rel] = str(rec["mode"])
            else:
                n_file_tables += 1
            lab = _override_label(rec.get("marker"))
            if lab:
                labels.append(lab)
        elif rel.startswith("embedded/") and src == "none":
            # no override -> the shipped default is active; the label says
            # what it was measured on (e.g. CSD-legacy), so a summary can
            # count how many CSD-legacy defaults each run reads.
            label = embedded_source(rel)
            if label:
                src = f"default:{label}"
        elif not plus and src in ("shipped", "folder", "env"):
            # a shipped table, or WEDDELL's calibration folder (a directory)
            counted[rel] = src
        tabs[rel] = src
    # the cod_recal.<table> slots hold the values of the document in use: a whole document from the folder or
    # WEDDELL_CALIBRATION_DIR names them by that document's checksum, not by the COD default
    # (a copy of the shipped COD document, e.g. WEDDELL_CALIBRATION_DIR set to the shipped folder, stays COD)
    doc = tabs.get(_RECAL_DOC_REL, "")
    shipped_doc = table_content_sha256(os.path.join(_WEDDELL_SHIPPED, "_embedded_bands.json"))[:16]
    if doc.startswith(("folder:", "env:")) and doc.partition(":")[2] != shipped_doc:
        for rel in tabs:
            if rel.startswith(_RECAL_SLOT_PREFIX) and tabs[rel] == "default:COD":
                tabs[rel] = doc
    manifest = st.get("manifest") or {}
    # A '+' slot (a variable naming a file or holding a value), an embedded
    # constant on its default and a tuning variable that beats a slot are no
    # crystal table of their own: only the slots above count, so a COD
    # fragment index named by COD_FRAGMENT_INDEX leaves a COD machine COD.
    n_folder = sum(1 for v in counted.values() if str(v).startswith("folder"))
    n_env = sum(1 for v in counted.values() if str(v).startswith("env:"))
    n_shipped = sum(1 for v in counted.values() if str(v) == "shipped")
    weddell = resolve_weddell(env)
    csd = manifest.get("csd_version") if isinstance(manifest, dict) else None
    if weddell["source"] != "shipped":
        from delfin.weddell._config import calibration_source
        cod = calibration_source("_ml_prior.json")
        labels.append(cod.split(";")[0].strip() if cod else "CSD")
    if not (n_folder or n_env or weddell["source"] != "shipped"):
        source = "COD"
    else:
        # an override is active (a folder table, an embedded/ or manta/ file,
        # a variable): its own label, never "COD" by default
        found = sorted(set(labels))
        source = f"CSD {csd}" if csd else (found[0] if len(found) == 1 else
                                            ("mixed" if found else "CSD"))
        if n_shipped and (n_folder or n_env):
            source = "mixed"
    # the mode each override was really read with: an embedded table's own
    # (header, manifest entry, manifest folder mode, else replace), a file
    # table's always replace (it replaces the shipped file); no override, no mode
    per_mode = list(modes.values()) + ["replace"] * n_file_tables
    used = sorted(set(per_mode))
    mode = (used[0] if len(used) == 1 else "mixed") if used else None
    summary = {"source": source, "mode": mode, "slots_from_folder": n_folder}
    if used:
        summary["modes"] = {m: per_mode.count(m) for m in used}
    # the CSD-legacy defaults this reading still uses (an overridden slot reads
    # its folder/env file instead and is no longer counted)
    csd_legacy = sum(1 for r in tabs
                     if r.startswith("embedded/") and tabs[r] == "default:CSD-legacy")
    out = {"root": _ct_home_relative(st["root"]), "tables": tabs,
           "summary": summary, "csd_legacy_defaults": csd_legacy}
    if modes:
        out["modes"] = modes
    # WEDDELL_COD_RECAL on: which families read the cod_recal.* slots, and the document's own source
    # (no detector import: the record does not depend on what the caller imported)
    if cr is not None:
        out["cod_recal"] = cr
    return out  # type: ignore[return-value]


def tables_provenance_summary() -> Dict[str, int]:
    """Counts of the embedded constants DELFIN ships, by source label.

    ``{"cod": n, "csd_legacy": n, "literature": n, "total": n}`` over the
    static slot list (``_embedded_slots``) and any slot ``table()`` registered
    beyond it, so the count does not depend on what this process imported.
    Which of them a reading actually used, overrides included, is
    ``tables_provenance()["csd_legacy_defaults"]``.
    """
    counts: Dict[str, int] = {"cod": 0, "csd_legacy": 0, "literature": 0, "total": 0}
    for slot in all_slots():
        if slot.area != "embedded" or slot.name.startswith("+"):
            continue
        label = embedded_source(slot.rel) or "COD"
        key = label.lower().replace("-", "_")
        counts[key] = counts.get(key, 0) + 1
        counts["total"] += 1
    return counts


# ------------------------------------------------------------------------------------------- embedded constants
#: Registered embedded tables, by name (``table(...)`` appends its slot here too).
_EMBEDDED: Dict[str, "TableSlot"] = {}
#: The default object each embedded table returns without an override, by slot rel.
_EMBEDDED_DEFAULTS: Dict[str, object] = {}
#: The source label given at the call: "COD" | "CSD-legacy" | "literature".
_EMBEDDED_SOURCE: Dict[str, str] = {}
#: The older tuning variable that beats a slot's file (``table(env_first=...)``), by slot rel.
_EMBEDDED_ENV_FIRST: Dict[str, str] = {}


def _embedded_slot(name: str, source: str, what: str = "",
                   generator: Optional[dict] = None) -> TableSlot:
    """The slot of embedded constant ``name`` (its file and its variable)."""
    return TableSlot("embedded", f"{name}.tsv", f"DELFIN_TABLE_{name.upper()}", None,
                     what or f"embedded constant override ({source})",
                     kind="embedded", merge_key="key", generator=generator)


_STATIC: Optional[Dict[str, tuple]] = None


def _static_embedded() -> Dict[str, tuple]:
    """``{rel: (slot, source label)}`` of the static list DELFIN ships
    (``_embedded_slots.EMBEDDED_SLOTS``; a test holds it against the registry)."""
    global _STATIC
    if _STATIC is None:
        from delfin.crystaltables._embedded_slots import EMBEDDED_SLOTS
        _STATIC = {}
        for name, source in EMBEDDED_SLOTS:
            slot = _embedded_slot(name, source)
            _STATIC[slot.rel] = (slot, source)
    return _STATIC


def all_slots() -> List[TableSlot]:
    """Every slot: :data:`SLOTS` (with the embedded ones this process registered)
    plus the static embedded list, so a status or a provenance record lists
    the embedded tables whether or not their modules were imported."""
    have = {s.rel for s in SLOTS}
    return list(SLOTS) + [slot for rel, (slot, _src) in _static_embedded().items()
                          if rel not in have]


def embedded_source(rel: str) -> Optional[str]:
    """The source label of an embedded slot (registered, else the static list)."""
    if rel in _EMBEDDED_SOURCE:
        return _EMBEDDED_SOURCE[rel]
    hit = _static_embedded().get(rel)
    return hit[1] if hit else None


_MANIFEST_CACHE: Dict[tuple, dict] = {}


def _read_manifest(root: Optional[str]) -> dict:
    """The folder's MANIFEST.json as a dict ({} when absent or unreadable)."""
    if not root:
        return {}
    p = os.path.join(root, MANIFEST_NAME)
    try:
        st = os.stat(p)
    except OSError:
        return {}
    key = (os.path.abspath(p), st.st_mtime_ns, st.st_size)
    if key not in _MANIFEST_CACHE:
        try:
            with open(p, encoding="utf-8") as fh:
                m = json.load(fh)
        except (OSError, ValueError):
            m = {}
        _MANIFEST_CACHE[key] = m if isinstance(m, dict) else {}
    return _MANIFEST_CACHE[key]


def embedded_mode(slot: TableSlot, path: str,
                  environ: Optional[MutableMapping[str, str]] = None) -> str:
    """How the override file ``path`` of an embedded slot is read: ``replace`` or ``extend``.

    First hit wins: the file's own ``# mode:`` line; for a file inside the
    folder, its entry in MANIFEST.json, then the manifest's folder mode
    (``delfin crystal-tables build --mode``); else ``replace``. A scalar or
    a tuple constant reads the same in both modes.
    """
    env = os.environ if environ is None else environ
    mode = table_marker(path, "mode")
    if not mode:
        root = root_dir(env)
        if root and _ct_abspath(path).startswith(_ct_abspath(root) + os.sep):
            man = _read_manifest(root)
            rel = os.path.relpath(_ct_abspath(path), _ct_abspath(root)).replace(os.sep, "/")
            entry = (man.get("files") or {}).get(rel) if isinstance(man.get("files"), dict) else None
            mode = (entry or {}).get("mode") if isinstance(entry, dict) else None
            mode = mode or man.get("mode")
    mode = (str(mode).strip().lower() if mode else "") or "replace"
    if mode not in MODES:
        raise TableOverrideError(
            f"embedded table {slot.name[:-4]}: {path}: unknown mode '{mode}' "
            f"(one of {', '.join(MODES)})")
    return mode


def installed_overrides(environ: Optional[MutableMapping[str, str]] = None) -> List[tuple]:
    """``[(slot name, path)]`` of every embedded override in reach: each file
    under ``<root>/embedded/`` and each ``DELFIN_TABLE_*`` variable (alias
    spelling included). Empty without a folder and without such variables."""
    env = os.environ if environ is None else environ
    out: List[tuple] = []
    root = root_dir(env)
    if root:
        d = os.path.join(root, "embedded")
        try:
            names = sorted(os.listdir(d)) if os.path.isdir(d) else []
        except OSError:
            names = []
        for f in names:
            p = os.path.join(d, f)
            if f.endswith(".tsv") and not f.startswith(".") and os.path.isfile(p):
                out.append((f[:-4], p))
    known: Optional[Dict[str, TableSlot]] = None
    for var, val in env.items():
        if not var.startswith("DELFIN_TABLE_") or not (val or "").strip():
            continue
        if known is None:
            known = {env_alias(s.env): s for s in all_slots() if s.area == "embedded" and s.env}
        slot = known.get(env_alias(var))
        out.append((slot.name[:-4] if slot else var, val.strip()))
    return out


_CHECKED: set = set()


def check_overrides(environ: Optional[MutableMapping[str, str]] = None) -> int:
    """Read every installed embedded override once; raise :class:`TableOverrideError`
    on the first that cannot be read, naming the slot and the file.

    A detector that fails to import is switched off by the callers that
    tolerate a failing detector; this check runs before them, so a malformed
    override stops the run instead. Without an override it does nothing and
    imports nothing. Returns the number of overrides found.
    """
    env = os.environ if environ is None else environ
    found = installed_overrides(env)
    if not found:
        return 0
    static = _static_embedded()
    for name, path in found:
        if f"embedded/{name}.tsv" not in static and f"embedded/{name}.tsv" not in {
                s.rel for s in SLOTS}:
            raise TableOverrideError(
                f"{path}: no embedded table named '{name}' (delfin crystal-tables status lists them); "
                "an override that nothing reads is refused rather than ignored")
    try:
        sig = tuple((n, p, os.stat(p).st_mtime_ns, os.stat(p).st_size) for n, p in found)
    except OSError as exc:
        raise TableOverrideError(f"embedded override not readable: {exc}") from None
    if sig in _CHECKED:
        return len(found)
    import importlib
    from delfin.crystaltables._embedded_slots import EMBEDDED_MODULES
    for mod in EMBEDDED_MODULES:
        try:
            importlib.import_module(mod)
        except TableOverrideError:
            raise
        except ImportError:
            # a module whose optional dependency is missing reads no table here
            continue
    _CHECKED.add(sig)
    return len(found)


def read_tsv_rows(path: str) -> Dict[str, str]:
    """The ``key<TAB>value`` rows of one table file — the shared row parser.

    `_unshipped_tables.scalar_table` reads the same shape (its own cache and
    silent-skip policy sit around this loop); `table`'s override reader calls
    this so the key<TAB>value format has ONE parser, then applies the stricter
    refusal rules an embedded constant needs (never a silent partial table).
    """
    tbl: Dict[str, str] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            tbl[fields[0].strip()] = fields[1].strip()
    return tbl


def _read_embedded_tsv(path: str, keys, key_of, default) -> Dict[str, str]:
    """``key<TAB>value`` rows of a scalar or tuple constant (read_tsv_rows + refusal).

    ``key_of`` maps a default's key to its TSV key: a scalar constant has one
    row (key ``value``). A malformed or incomplete file is refused: a table
    that silently misses keys would change a detector's verdict without
    anyone noticing.
    """
    tbl = read_tsv_rows(path)
    expected = [key_of(k) for k in keys]
    missing = [k for k in expected if k not in tbl]
    if missing:
        raise TableOverrideError(
            f"{path}: incomplete override table for an embedded constant; "
            f"missing keys: {', '.join(missing)} (every key of the default must be present)")
    unknown = [k for k in tbl if k not in expected]
    if unknown:
        raise TableOverrideError(
            f"{path}: unknown keys {', '.join(sorted(unknown))} not in the default's keys")
    return tbl


def _to_float(v: str, path: str, key: str) -> float:
    """The row's value as a float, refusing one that isn't — naming the file
    and the key, like the incomplete/unknown-key refusals (never a silent
    half-read table)."""
    try:
        return float(v)
    except ValueError:
        raise TableOverrideError(
            f"{path}: value '{v}' for key '{key}' is not a number "
            "(the override table must hold key<TAB>number rows)") from None


def _dict_key_of(k) -> str:
    """A dict key as its TSV key: a tuple pair ``(C, N)`` reads ``C-N`` (the
    ``-`` joined keys of cod_ideals), anything else its ``str``."""
    return "-".join(k) if isinstance(k, tuple) else str(k)


def _new_dict_key(key: str, default: dict, path: str, pair_keys: Optional[str] = None):
    """The key object of a row the default does not have (``extend`` and
    ``replace`` may add rows): the same kind as the default's keys.

    ``pair_keys="sorted"``: the table's reader looks a pair up in sorted
    order (``(min, max)``), so a new pair written the other way round would
    never be read; it is refused with the spelling the reader uses."""
    if not default:
        return key
    sample = next(iter(default))
    if isinstance(sample, tuple):
        parts = tuple(key.split("-"))
        if len(parts) != len(sample) or not all(parts):
            raise TableOverrideError(
                f"{path}: new key '{key}' does not have the shape of the default's keys "
                f"({len(sample)} parts joined by '-')")
        if pair_keys == "sorted" and parts != tuple(sorted(parts)):
            canon = "-".join(sorted(parts))
            raise TableOverrideError(
                f"{path}: key '{key}': this table's reader looks pairs up in sorted order, "
                f"so the row would never be read; write it as '{canon}'")
        return parts
    if isinstance(sample, bool) or not isinstance(sample, (int, str)):
        raise TableOverrideError(
            f"{path}: new key '{key}': this table's keys ({type(sample).__name__}) cannot be extended")
    if isinstance(sample, int):
        try:
            return int(key)
        except ValueError:
            raise TableOverrideError(
                f"{path}: new key '{key}' is not an integer like the default's keys") from None
    return key


def _read_embedded_dict(path: str, default: dict, mode: str, pair_keys: Optional[str] = None) -> dict:
    """A dict constant read from ``key<TAB>v1[<TAB>v2 ...]`` rows.

    Each row carries one number per position of THAT key's default — a band
    row as many as its tuple, a plain-number row exactly one — so a swapped
    band keeps its shape (find_angle_realism._P3_CUT: ``N\t11.6\t28.0``). A
    row the default lacks is added (a CSD table knows more element pairs);
    its width is the default's common tuple width.

    ``replace``: the file's rows are the table and every key of the default
    must be present (a missing row is refused, never dropped in silence).
    ``extend``: the default's rows, the file's rows on top; a partial file
    keeps every default row it does not name.
    """
    shape = {_dict_key_of(k): (len(v) if isinstance(v, tuple) else None)
             for k, v in default.items()}
    widths = set(shape.values())
    new_width = widths.pop() if len(widths) == 1 else "any"
    key_obj = {_dict_key_of(k): k for k in default}
    rows: Dict[str, object] = {}
    with open(path, encoding="utf-8") as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = [f.strip() for f in line.rstrip("\n").split("\t")]
            while fields and not fields[-1]:
                fields.pop()
            if len(fields) < 2:
                raise TableOverrideError(
                    f"{path}: line {n} has no value (key<TAB>number rows expected)")
            key, vals = fields[0], fields[1:]
            if key in rows:
                raise TableOverrideError(f"{path}: key {key} appears twice")
            width = shape[key] if key in shape else (
                (len(vals) if len(vals) > 1 else None) if new_width == "any" else new_width)
            if len(vals) != (width or 1):
                raise TableOverrideError(
                    f"{path}: row for {key} carries {len(vals)} value(s), the "
                    f"default has {width or 1} — refused, never half-read")
            if width is None:
                rows[key] = _to_float(vals[0], path, key)
            else:
                rows[key] = tuple(_to_float(f, path, key) for f in vals)
    if mode == "replace":
        missing = [k for k in shape if k not in rows]
        if missing:
            raise TableOverrideError(
                f"{path}: incomplete override table for an embedded constant; "
                f"missing keys: {', '.join(missing)} (mode replace: every key of the "
                "default must be present; mode extend keeps the default's rows)")
        out = {k: rows[_dict_key_of(k)] for k in default}
    else:
        out = dict(default)
        for k in default:
            if _dict_key_of(k) in rows:
                out[k] = rows[_dict_key_of(k)]
    for key, val in rows.items():
        if key not in key_obj:
            out[_new_dict_key(key, default, path, pair_keys)] = val
    return out


def table(name: str, default, generator: Optional[dict] = None,
          source: str = "COD", what: str = "", env_first: Optional[str] = None,
          pair_keys: Optional[str] = None):
    """The value of an embedded crystal-derived constant, swappable without changing it.

    Without an override this returns EXACTLY ``default`` (identity, not a copy):
    the default behaviour is byte-identical by construction. An override file
    (``<root>/embedded/<name>.tsv``, or the variable ``DELFIN_TABLE_<NAME>``,
    also spelled with dots as underscores) gives the values in the shape of
    ``default``; a dict reads as :func:`_read_embedded_dict` says for the
    file's mode (:func:`embedded_mode`), a scalar or a tuple is replaced in
    either mode. A malformed or incomplete file raises
    :class:`TableOverrideError`, naming the slot, the file and the problem.
    Each call registers an ``embedded`` slot so ``delfin crystal-tables
    status`` lists it and ``tables_provenance`` records it.

    ``env_first``: a scalar's older tuning variable that beats the slot's
    file when set (its value read as the reader always read it; the record
    names it ``env-var:<NAME>``). ``pair_keys="sorted"``: the reader looks
    element pairs up in sorted order, so a new pair must be written sorted.
    """
    slot = _embedded_slot(name, source, what, generator)
    if env_first:
        _EMBEDDED_ENV_FIRST[slot.rel] = env_first
    if slot.name not in _EMBEDDED:
        _EMBEDDED[slot.name] = slot
        SLOTS.append(slot)
        # a snapshot of the default AS REGISTERED: a module that later grows
        # the same dict in place (``_md_cutoff_table.IDEAL_MD`` takes its
        # extension rows after the call) must not export keys its own slot
        # would refuse on reload. The caller still gets ``default`` itself.
        _EMBEDDED_DEFAULTS[slot.rel] = dict(default) if isinstance(default, dict) else default
        _EMBEDDED_SOURCE[slot.rel] = source
    else:
        # A second module calling table("same_name") with a different default
        # would resolve with its own default while the registered slot keeps
        # the first module's — say so loudly instead of silently shadowing.
        first = _EMBEDDED_DEFAULTS[slot.rel]
        if first is not default and first != default:
            import warnings
            warnings.warn(
                f"crystaltables.table('{name}') re-registered with a different "
                f"default than the first call (slot keeps the first: "
                f"{repr(first)[:120]}); rename the table or the first registration",
                UserWarning, stacklevel=2)
    env = os.environ
    if env_first and env_first in env:
        # as the reader always read it (an empty value raises, as before)
        return type(default)(float(env[env_first]))
    var = slot_env_value(slot, env)
    root = root_dir(env)
    override = var or (folder_file(slot, root) if root else None)
    if not override:
        return default
    try:
        return _read_override(name, default, override, embedded_mode(slot, override, env), pair_keys)
    except TableOverrideError as exc:
        raise TableOverrideError(f"embedded table {name}: {exc}") from None
    except (OSError, UnicodeDecodeError) as exc:
        raise TableOverrideError(f"embedded table {name}: {override}: {exc}") from None


def _read_override(name: str, default, override: str, mode: str, pair_keys: Optional[str] = None):
    """The override file's value in the shape of ``default`` (see :func:`table`)."""
    if isinstance(default, dict):
        if any(isinstance(v, dict) for v in default.values()):
            # A nested default has no flat TSV shape: its runtime YAML stays
            # the first override.
            raise TableOverrideError(
                f"{override}: nested embedded default for {name}; "
                "the runtime YAML override (calibration_framework) stays the first")
        return _read_embedded_dict(override, default, mode, pair_keys)
    if isinstance(default, tuple):
        # a tuple scalar: one row, the fields space- or comma-separated (the
        # export writes spaces); arity checked against the default, so a
        # truncated band is refused, not half-read
        tbl = _read_embedded_tsv(override, ["value"], lambda k: "value", default)
        fields = tbl["value"].replace(",", " ").split()
        if len(fields) != len(default):
            raise TableOverrideError(
                f"{override}: tuple band carries {len(fields)} value(s), "
                f"the default has {len(default)} — refused, never half-read")
        return tuple(_to_float(v, override, "value") for v in fields)
    # a scalar: one row, key "value"
    tbl = _read_embedded_tsv(override, ["value"], lambda k: "value", default)
    val = _to_float(tbl["value"], override, "value")
    if isinstance(default, bool):
        if val not in (0.0, 1.0):
            raise TableOverrideError(f"{override}: value '{tbl['value']}' for a switch must be 0 or 1")
        return bool(val)
    if isinstance(default, int):
        if not val.is_integer():
            raise TableOverrideError(
                f"{override}: value '{tbl['value']}' is not an integer; this constant is a count "
                "(refused rather than truncated)")
        return int(val)
    return type(default)(val)


def embedded_defaults_tsv(out_dir: str, environ: Optional[MutableMapping[str, str]] = None) -> list:
    """Write every registered embedded default as its TSV file into ``out_dir``.

    ``delfin crystal-tables export-defaults DIR`` calls this: a user sees the
    exact format an override needs, and a generator has a target. Returns the
    paths written.
    """
    import pathlib
    d = pathlib.Path(out_dir)
    d.mkdir(parents=True, exist_ok=True)
    written = []
    for slot in SLOTS:
        if slot.kind != "embedded" or slot.rel not in _EMBEDDED_DEFAULTS:
            continue
        default = _EMBEDDED_DEFAULTS[slot.rel]
        p = d / slot.name
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(f"# source: {_EMBEDDED_SOURCE.get(slot.rel, 'COD')}\n")
            if isinstance(default, dict):
                if any(isinstance(v, tuple) for v in default.values()):
                    # tuple-valued dict: ``key<TAB>v1<TAB>v2`` rows, exactly
                    # what _read_embedded_dict parses back
                    for k, v in default.items():
                        key = "-".join(k) if isinstance(k, tuple) else str(k)
                        vals = v if isinstance(v, tuple) else (v,)
                        fh.write("\t".join([key] + [repr(float(x)) for x in vals]) + "\n")
                else:
                    for k, v in default.items():
                        key = "-".join(k) if isinstance(k, tuple) else k
                        fh.write(f"{key}\t{float(v)}\n")
            elif isinstance(default, tuple):
                # tuple scalar: one row, the fields space-separated inside the
                # single value field the reader splits back into the band
                fh.write("value\t" + " ".join(repr(float(x)) for x in default) + "\n")
            else:
                fh.write(f"value\t{float(default)}\n")
        written.append(str(p))
    return written
