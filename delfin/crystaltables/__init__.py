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
]

ROOT_ENV = "DELFIN_CRYSTAL_TABLES_DIR"
DEFAULT_ROOT = os.path.join("~", ".delfin", "crystal_tables")
_OFF = {"none", "off", "0", "no", "false"}
WEDDELL_DIR_ENV = "WEDDELL_CALIBRATION_DIR"
MANIFEST_NAME = "MANIFEST.json"

_PKG = os.path.dirname(os.path.abspath(__file__))
_DELFIN = os.path.dirname(_PKG)
_MANTA_DATA = os.path.join(_DELFIN, "manta", "data")
_WEDDELL_SHIPPED = os.path.join(_DELFIN, "weddell", "calibration")


@dataclass(frozen=True)
class TableSlot:
    """One table: where it sits in the folder, the variable that names it, the shipped default."""

    area: str                     # "manta" | "weddell" | "ranking"
    name: str                     # file name inside <root>/<area>/
    env: str                      # the environment variable that names this one file
    shipped: Optional[str]        # the shipped COD table, or None (DELFIN ships none)
    what: str                     # one line: what the table holds and who reads it

    @property
    def rel(self) -> str:
        return f"{self.area}/{self.name}"


#: Every crystal-derived table with a variable of its own. WEDDELL's
#: calibration tables are one folder (WEDDELL_CALIBRATION_DIR), searched file
#: by file before the shipped folder; only the pyramid table has a variable too.
SLOTS: List[TableSlot] = [
    TableSlot("manta", "frame_realism.json", "DELFIN_FRAME_REALISM_TABLE",
              os.path.join(_MANTA_DATA, "frame_realism_cod.json"),
              "frame realism bands per geometric class (frame_realism, switch DELFIN_FRAME_REALISM_RANK)"),
    TableSlot("manta", "ml_targets_bv.tsv", "DELFIN_FFFREE_ML_TARGETS_BV_TABLE",
              os.path.join(_MANTA_DATA, "ml_targets_cod.tsv"),
              "bond-valence metal-donor targets (_ml_targets_bv, switch DELFIN_FFFREE_ML_TARGETS_BV)"),
    TableSlot("manta", "mc_len.tsv", "DELFIN_FFFREE_MC_LEN_TABLE", None,
              "per-metal M-C target lengths (ml_tables, switch DELFIN_FFFREE_MC_LEN_CRYSTAL)"),
    TableSlot("manta", "theta.tsv", "DELFIN_FFREE_THETA_TABLE", None,
              "per-period donor angles and ring angles (_energy_terms, switch DELFIN_FFREE_THETA_SIGNATURE)"),
    TableSlot("manta", "arom_ratio.tsv", "DELFIN_FFFREE_AROM_RATIO_TABLE", None,
              "element-normalised aromaticity threshold (_arom_criterion)"),
    TableSlot("manta", "chelate_fold.tsv", "DELFIN_FFFREE_ORIENT_CHELATE_PLANE_TABLE", None,
              "chelate fold windows (ligand_placement, DELFIN_FFFREE_ORIENT_CHELATE_PLANE=3)"),
    TableSlot("manta", "ligand_swing.tsv", "DELFIN_FFFREE_ORIENT_SWING_TABLE", None,
              "per-CN donor bending windows (ligand_placement, switch DELFIN_FFFREE_ORIENT_SWING)"),
    TableSlot("manta", "ml_me_bands.tsv", "DELFIN_ML_ME_BANDS", None,
              "terminal M=E multiple-bond lengths (ml_tables._ml_me_band)"),
    TableSlot("manta", "bond_bands.tsv", "DELFIN_FFREE_BOND_BANDS", None,
              "measured bond bands (_energy_terms, switch DELFIN_FFREE_BOND_BAND)"),
    TableSlot("manta", "angle_bands.tsv", "DELFIN_FFREE_ANGLE_BANDS", None,
              "measured angle bands (_energy_terms, switch DELFIN_FFREE_ANGLE_BAND)"),
    TableSlot("manta", "md_bands.tsv", "DELFIN_FFREE_MD_BANDS", None,
              "metal-donor bands (polyhedra)"),
    TableSlot("manta", "dmd_bands.tsv", "DELFIN_FFREE_DMD_BANDS", None,
              "donor-metal-donor bands (assemble_chelate)"),
    TableSlot("weddell", "_pyramid_env_ceilings.py", "DELFIN_EYE_PYRAMID_TABLE",
              os.path.join(_WEDDELL_SHIPPED, "_pyramid_env_ceilings.py"),
              "Walsh-angle ceilings read with DELFIN_EYE_PYRAMID_TABLE_REBUILT=1 (detectors/_pyramid_table)"),
    TableSlot("ranking", "crystal_frequency.tsv", "DELFIN_RANKING_TABLE",
              os.path.join(_PKG, "data", "crystal_frequency_cod.tsv"),
              "crystal frequency of every arrangement per coordination pattern (the R2 ranking)"),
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
        if env.get(slot.env):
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
    mine = folder_file(slot, root_dir(env))
    val = (env.get(slot.env) or "").strip()
    if val:
        same = bool(mine) and _ct_abspath(val) == _ct_abspath(str(mine))
        return {"path": val, "source": "folder" if same else "env"}
    if mine:
        return {"path": mine, "source": "folder"}
    if slot.shipped and os.path.isfile(slot.shipped):
        return {"path": slot.shipped, "source": "shipped"}
    return {"path": None, "source": "none"}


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


def table_marker(path: str, key: str = "source") -> Optional[str]:
    """The provenance marker (``# source: ...`` or a JSON ``source`` key) of a table."""
    try:
        if path.endswith(".json"):
            with open(path, encoding="utf-8") as fh:
                d = json.load(fh)
            if isinstance(d, dict):
                v = d.get(key) or (d.get("meta") or {}).get(key)
                return str(v) if v else None
            return None
        with open(path, encoding="utf-8", errors="replace") as fh:
            for i, ln in enumerate(fh):
                if i > 60:
                    break
                s = ln.strip()
                if s.lower().startswith(f"# {key}:"):
                    return s.split(":", 1)[1].strip()
    except (OSError, ValueError):
        return None
    return None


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
            out["manifest"] = {k: m.get(k) for k in ("source", "csd_version", "created", "delfin_version")}
        except (OSError, ValueError):
            out["manifest"] = {"error": "unreadable"}
    tabs: Dict[str, Dict[str, object]] = {}
    for slot in SLOTS:
        r = resolve_table(slot, env)
        rec: Dict[str, object] = dict(r, env=slot.env, what=slot.what)
        p = r["path"]
        if p and os.path.isfile(p):
            rec["marker"] = table_marker(p)
            if checksums:
                rec["content_sha256"] = table_content_sha256(p)
        elif p:
            rec["missing"] = True
        tabs[slot.rel] = rec
    w = resolve_weddell(env)
    tabs["weddell/"] = dict(w, env=WEDDELL_DIR_ENV,
                            what="WEDDELL's calibration tables, searched file by file before the shipped COD folder")
    out["tables"] = tabs
    return out


def tables_provenance(environ: Optional[MutableMapping[str, str]] = None) -> Dict[str, object]:
    """Compact record of the tables a build or a judge reading used, for its result.

    ``{"root": "~/...", "tables": {rel: source}}``; a table from the folder or
    from a variable is recorded as ``folder:<16 hex>`` / ``env:<16 hex>`` (its
    content checksum), a shipped one as ``shipped``, a missing one as ``none``.
    With ``WEDDELL_COD_RECAL`` on, ``"cod_recal"`` names the switch value, the
    families, the embedded-statistics table (``shipped`` / ``override:<16 hex>``)
    and that table's own ``source`` field; with the switch off the key is absent.
    """
    st = tables_status(environ, checksums=False)
    tabs: Dict[str, str] = {}
    for rel, rec in st["tables"].items():          # type: ignore[union-attr]
        src = str(rec["source"])
        p = rec.get("path")
        if src in ("folder", "env") and p and os.path.isfile(str(p)):
            src = f"{src}:{table_content_sha256(str(p))[:16]}"
        tabs[rel] = src
    out: Dict[str, object] = {"root": _ct_home_relative(st["root"]), "tables": tabs}  # type: ignore[arg-type]
    from delfin.weddell.detectors._cod_recal import recal_provenance
    cr = recal_provenance(os.environ if environ is None else environ)
    if cr is not None:
        out["cod_recal"] = cr
    return out
