"""WEDDELL_COD_RECAL without a detector import: the switch, the table list and the verdict record.

``delfin.crystaltables.tables_provenance`` writes the switch into every judge record, and the judge
parent and the MANTA CLI must not import a detector to do it (their record and cache key do not depend
on imports).  So the switch parser, the description of the tables, the validation of the table document
and the record live here; the detectors read the values through ``detectors/_cod_recal.py``, which
serves each table as a ``delfin.crystaltables.table()`` slot.

The tables are the COD statistics of ``calibration/_embedded_bands.json`` (written by
``delfin.crystaltables.generators.weddell_embedded``).  A table's key ``*`` is a single value; the
three bond-floor tables are keyed by sorted element pairs ``A|B``.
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
# Tables of one value (key "*" in the document, row "value" in an embedded override file).
SCALAR_TABLES = frozenset({"mco_lo", "h_arom_oop_tol", "h_sp3_collapse_min", "h_methyl_hch_sum_min",
                           "xh_m_h_min", "donor_h_fold_deg", "methyl_angle_tol", "mba_sib_ratio",
                           "mba_trans_ratio"})
# The crystal-tables slot of table ``t`` is ``SLOT_PREFIX + t`` (file embedded/cod_recal.<t>.tsv,
# variable DELFIN_TABLE_COD_RECAL.<T>).
SLOT_PREFIX = "cod_recal."
_WARNED: set = set()
# Logged, not warnings.warn: the judge (full_verdict) ignores every Python warning while it reads.
_LOG = logging.getLogger("delfin.weddell.cod_recal")


def warn_once(msg: str) -> None:
    if msg not in _WARNED:
        _WARNED.add(msg)
        _LOG.warning("%s: %s", SWITCH, msg)


def parse_switch(v) -> frozenset:
    v = str(v if v is not None else "0").strip()
    if v.lower() in ("", "0", "off", "no", "false"):
        return frozenset()
    if v.lower() in ("1", "on", "yes", "true", "all"):
        return frozenset(FAMILIES)
    toks = frozenset(p.strip() for p in v.split(",") if p.strip())
    bad = sorted(t for t in toks if t not in FAMILIES and t not in TABLE_FAMILY)
    if bad:
        warn_once(f"unknown token(s) {', '.join(bad)} ignored (families {', '.join(FAMILIES)} or table names)")
    return frozenset(t for t in toks if t in FAMILIES or t in TABLE_FAMILY)


def recal_families() -> frozenset:
    """The families and single tables switched on by ``WEDDELL_COD_RECAL`` (reads the environment at
    every call; the detectors call it once, at import).  A token is a family or a table name."""
    return parse_switch(os.environ.get(SWITCH, "0"))


def finite_positive(x) -> bool:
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
        if not isinstance(k, str) or not finite_positive(x):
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


def read_doc(path: str):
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


def recal_provenance(environ=None):
    """Record of the statistics source for a verdict: ``None`` when the switch is off, else
    ``{"switch", "families", "table", "source", "fallback"}`` -- table ``shipped`` or ``override:<16 hex>``
    (content checksum of the copy in ``WEDDELL_CALIBRATION_DIR``); source = the table's own ``source``
    field (``invalid`` when the document is unusable, ``none`` when there is no table); fallback =
    ``{table: why}`` for every table that keeps its built-in numbers (``"*"``: all of them).  An embedded
    override of one table (``embedded/cod_recal.<table>.tsv``) is recorded by the register itself, under
    ``tables``.  Never raises."""
    env = os.environ if environ is None else environ
    raw = str(env.get(SWITCH, "0"))
    fams = parse_switch(raw)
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
        doc, why = read_doc(path)
        rec["source"] = (doc or {}).get("source") or "invalid"
        rec["fallback"] = dict(sorted(why.items()))
    except Exception as e:                                   # the record must never take the verdict down
        rec.update(source="invalid", fallback={"*": f"provenance failed ({type(e).__name__})"})
    return rec
