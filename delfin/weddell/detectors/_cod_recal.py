"""WEDDELL_COD_RECAL: embedded crystal statistics read from a calibration table.

Several detectors keep crystal-measured numbers in their code (element-pair
bond floors, p99.9 torsion windows, hydrogen-geometry tails, metal-ligand
ratios, ...).  The numbers in the code were measured on the project's CSD
corpus.  The calibration table ``_embedded_bands.json`` holds the same
statistics measured on the COD (shipped in ``delfin/weddell/calibration/``,
written by ``delfin.crystaltables.generators.weddell_embedded``); a CSD licence
holder rebuilds it from the CSD into ``WEDDELL_CALIBRATION_DIR`` and WEDDELL
reads that copy instead (``_config.calibration_file``).

``WEDDELL_COD_RECAL`` selects the detector families that read the table:

* unset / ``0`` / ``off`` -- none: every detector keeps its built-in numbers, byte-identical;
* ``1`` / ``all`` -- all families;
* a comma list of families (``bond,torsion,angle,h,ml,rest``) and/or single table names of
  ``_embedded_bands.json`` (e.g. ``conj_type_thr``); an unknown token is ignored with a warning.

The detectors read the switch and the table ONCE, when they are imported: a
change of the switch takes effect in a new process (or after reloading the
detector modules).  ``recal_families`` itself reads the environment at every call.

What a detector gets with its family on (``recal_dict`` / ``recal_scalar``):

* its built-in numbers, with every key the table holds replaced -- a key the table
  lacks, lists as ``thin`` or under ``keep`` keeps the built-in number;
* for a table that feeds a HARD check (``HARD``), never a value tighter than the
  built-in one (for a key the detector has no number for: than its default);
* for the stiff conjugation types (``PINNED``), always the built-in number;
* the built-in numbers unchanged when the table is missing, malformed, of an
  unknown format, or a value is not a finite positive number (logged once, and named in the
  verdict record, see ``recal_provenance``).
"""
from __future__ import annotations

import hashlib
import json
import logging
import math
import os

SWITCH = "WEDDELL_COD_RECAL"
TABLE = "_embedded_bands.json"
FORMATS = frozenset({2})          # table formats this reader understands (generator FORMAT_VERSION)
FAMILIES = ("bond", "torsion", "angle", "h", "ml", "rest")
# Which detector family each table belongs to.
TABLE_FAMILY = {
    "too_short_floors_min": "bond", "too_short_floors_oldmin": "bond", "too_short_floors": "bond",
    "neosilyl_mcsi_max": "bond",
    "conj_type_thr": "torsion", "conj_jag_tol": "torsion",
    "mco_lo": "angle", "pyr_ctx_thr": "angle",
    "h_arom_oop_tol": "h", "h_sp3_collapse_min": "h", "h_methyl_hch_sum_min": "h",
    "xh_m_h_min": "h", "donor_h_fold_deg": "h", "methyl_angle_tol": "h",
    "mba_k_elem": "ml", "mba_sib_ratio": "ml", "mba_trans_ratio": "ml", "coord_angle_flag": "ml",
    "rgn_floor": "rest", "two_coord_linear_flag": "rest", "two_coord_ideal": "rest",
    "two_coord_sharp_flag": "rest",
}
# Tables that feed a HARD check, and which way a value is LOOSER: "max" = a larger value flags less
# (a ceiling), "min" = a smaller value flags less (a floor).  The gated/soft tables (per-shape angle
# flags, two-coordinate bands) and the k_E medians (a centre, not a threshold) are not limited.
HARD = {
    "too_short_floors_min": "min", "too_short_floors_oldmin": "min", "too_short_floors": "min",
    "neosilyl_mcsi_max": "max", "conj_type_thr": "max", "conj_jag_tol": "max",
    "mco_lo": "min", "pyr_ctx_thr": "max", "rgn_floor": "min",
    "h_arom_oop_tol": "max", "h_sp3_collapse_min": "min", "h_methyl_hch_sum_min": "min",
    "methyl_angle_tol": "max", "xh_m_h_min": "min", "donor_h_fold_deg": "min",
    "mba_sib_ratio": "max", "mba_trans_ratio": "max",
}
# Keys that always keep the built-in number: the stiff conjugation types (a partial double bond; a
# reference-free twist or kink there is a defect, a few twisted corpus crystals are no evidence).
PINNED = {"conj_type_thr": frozenset({"amide", "ester"}),
          "conj_jag_tol": frozenset({"amide", "ester", "aryl_nitro"})}
PAIR_TABLES = frozenset({"too_short_floors_min", "too_short_floors_oldmin", "too_short_floors"})
_LOADED: dict = {}
_WARNED: set = set()
# Logged, not warnings.warn: the judge (full_verdict) ignores every Python warning at import.
_LOG = logging.getLogger("delfin.weddell.cod_recal")


def _warn(msg: str) -> None:
    if msg not in _WARNED:
        _WARNED.add(msg)
        _LOG.warning("%s: %s", SWITCH, msg)


def _cr_parse_switch(v) -> frozenset:
    v = str(v if v is not None else "0").strip()
    if v.lower() in ("", "0", "off", "no", "false"):
        return frozenset()
    if v.lower() in ("1", "on", "yes", "true", "all"):
        return frozenset(FAMILIES)
    toks = frozenset(p.strip() for p in v.split(",") if p.strip())
    bad = sorted(t for t in toks if t not in FAMILIES and t not in TABLE_FAMILY)
    if bad:
        _warn(f"unknown token(s) {', '.join(bad)} ignored (families {', '.join(FAMILIES)} or table names)")
    return frozenset(t for t in toks if t in FAMILIES or t in TABLE_FAMILY)


def recal_families() -> frozenset:
    """The families and single tables switched on by ``WEDDELL_COD_RECAL`` (reads the environment at
    every call; the detectors call it once, at import).  A token is a family or a table name."""
    return _cr_parse_switch(os.environ.get(SWITCH, "0"))


def _cr_finite(x) -> bool:
    """A finite, strictly positive number (every embedded statistic is a length, an angle or a ratio)."""
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return False
    try:
        return math.isfinite(float(x)) and float(x) > 0.0
    except OverflowError:                                    # an int too large for a float
        return False


def _valid_table(name: str, t):
    """None when table ``t`` is well formed, else the reason."""
    if not isinstance(t, dict):
        return "is not an object"
    v = t.get("values")
    if not isinstance(v, dict):
        return "has no values object"
    for k, x in v.items():
        if not isinstance(k, str) or not _cr_finite(x):
            return f"value {k!r} is not a finite positive number"
        if name in PAIR_TABLES:
            p = k.split("|")
            if len(p) != 2 or not p[0] or not p[1]:
                return f"pair key {k!r} is not 'A|B'"
    if "keep" in t and not isinstance(t["keep"], dict):
        return "keep is not an object"
    if "thin" in t and not isinstance(t["thin"], (dict, list)):
        return "thin is not an object"
    return None


def _cr_read_doc(path: str):
    """(document, reasons): the validated document at ``path`` ({"source", "tables": {name: table or None}})
    or None, and ``{table: why}`` for every table that keeps its built-in numbers (``"*"`` = all of them)."""
    try:
        with open(path, encoding="utf-8") as fh:
            doc = json.load(fh)
    except (OSError, ValueError, RecursionError, OverflowError, MemoryError) as e:
        return None, {"*": f"unreadable ({type(e).__name__})"}
    if not isinstance(doc, dict) or not isinstance(doc.get("tables"), dict):
        return None, {"*": "not a table document"}
    if type(doc.get("format")) is not int or doc.get("format") not in FORMATS:
        return None, {"*": f"format {str(doc.get('format'))[:20]!r} not in {sorted(FORMATS)}"}
    tables, why = {}, {}
    for name, t in doc["tables"].items():
        w = _valid_table(name, t)
        if w:
            why[str(name)] = w
            t = None
        tables[name] = t
    return {"source": str(doc.get("source") or ""), "tables": tables}, why


def _cr_load_doc(path: str):
    """The validated document at ``path``, or None; every fallback is logged once."""
    try:
        doc, why = _cr_read_doc(path)
    except Exception as e:                                   # never stops a detector import
        doc, why = None, {"*": f"unreadable ({type(e).__name__})"}
    for name, w in sorted(why.items()):
        if name == "*":
            _warn(f"{path}: {w}; built-in numbers")
        else:
            _warn(f"{path}: table {name} {w}; its built-in numbers are kept")
    return doc


def _table_doc():
    """The validated table document (searched like every calibration table), or None."""
    try:
        from delfin.weddell._config import calibration_file
        path = calibration_file(TABLE)
    except Exception:
        path = None
    if not path:
        return None
    if path not in _LOADED:
        _LOADED[path] = _cr_load_doc(path)
    return _LOADED[path]


def recal_values(name: str, family: str):
    """``{key: value}`` of the validated table ``name`` when ``family`` (or the table) is switched on,
    else ``None``.  Raw table values; the detectors use :func:`recal_dict` / :func:`recal_scalar`."""
    try:
        on = recal_families()
        if family not in on and name not in on:
            return None
        t = ((_table_doc() or {}).get("tables") or {}).get(name)
        return None if t is None else {k: float(x) for k, x in t["values"].items()}
    except Exception as e:                                   # never stops a detector import
        _warn(f"table {name}: {type(e).__name__}; built-in numbers")
        return None


def _looser(name: str, x: float, base):
    d = HARD.get(name)
    if d is None or base is None:
        return x
    return max(x, float(base)) if d == "max" else min(x, float(base))


def recal_dict(name: str, family: str, builtin: dict, default=None, pairs: bool = False):
    """The detector's built-in dict with the table's keys replaced, or ``None`` when off / no valid table.
    A key the table lacks keeps the built-in number; a pinned key always does; for a HARD table a value is
    never tighter than the built-in one (a new key: than ``default``, when given)."""
    v = recal_values(name, family)
    if v is None:
        return None
    pin = PINNED.get(name, frozenset())
    out = dict(builtin)
    for k, x in v.items():
        kk = tuple(k.split("|", 1)) if pairs else k
        if kk in pin:
            continue
        out[kk] = _looser(name, x, builtin.get(kk, default))
    return out


def recal_scalar(name: str, family: str, default: float) -> float:
    """The table's single value (key ``*``) of ``name``, or ``default`` (the built-in number) when off,
    absent, thin or malformed -- and for a HARD table never a value tighter than ``default``."""
    v = recal_values(name, family)
    if not v or "*" not in v:
        return default
    return _looser(name, v["*"], default)


def recal_provenance(environ=None):
    """Record of the statistics source for a verdict: ``None`` when the switch is off, else
    ``{"switch", "families", "table", "source", "fallback"}`` -- table ``shipped`` or ``override:<16 hex>``
    (content checksum of the copy in ``WEDDELL_CALIBRATION_DIR``); source = the table's own ``source``
    field (``invalid`` when the document is unusable, ``none`` when there is no table); fallback =
    ``{table: why}`` for every table that keeps its built-in numbers (``"*"``: all of them).  Never raises."""
    env = os.environ if environ is None else environ
    raw = str(env.get(SWITCH, "0"))
    fams = _cr_parse_switch(raw)
    if not fams:
        return None
    rec = {"switch": raw, "families": sorted(fams), "table": "none", "source": "none", "fallback": {}}
    try:
        from delfin.weddell._config import shipped_calibration_dir
        over = env.get("WEDDELL_CALIBRATION_DIR") or ""
        path = os.path.join(over, TABLE) if over else ""
        if path and os.path.isfile(path):
            try:
                with open(path, "rb") as fh:
                    rec["table"] = "override:" + hashlib.sha256(fh.read()).hexdigest()[:16]
            except OSError as e:
                rec["table"] = "override:unreadable"
                rec.update(source="invalid", fallback={"*": f"unreadable ({type(e).__name__})"})
                return rec
        else:
            path, rec["table"] = os.path.join(shipped_calibration_dir(), TABLE), "shipped"
            if not os.path.isfile(path):
                rec["table"] = "none"
                return rec
        doc, why = _cr_read_doc(path)
        rec["source"] = (doc or {}).get("source") or "invalid"
        rec["fallback"] = dict(sorted(why.items()))
    except Exception as e:                                   # the record must never take the verdict down
        rec.update(source="invalid", fallback={"*": f"provenance failed ({type(e).__name__})"})
    return rec
