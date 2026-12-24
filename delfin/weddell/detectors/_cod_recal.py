"""WEDDELL_COD_RECAL: embedded crystal statistics read from a calibration table.

Several detectors keep crystal-measured numbers in their code (element-pair
bond floors, p99.9 torsion windows, hydrogen-geometry tails, metal-ligand
ratios, ...).  The numbers in the code were measured on the project's CSD
corpus.  The calibration table ``_embedded_bands.json`` holds the same
statistics measured with the same procedure on the COD (shipped in
``delfin/weddell/calibration/``, written by
``delfin.crystaltables.generators.weddell_embedded``); a CSD licence holder
rebuilds it from the CSD into ``WEDDELL_CALIBRATION_DIR`` and WEDDELL reads that
copy instead (``_config.calibration_file``).

``WEDDELL_COD_RECAL`` selects the detector families that read the table:

* unset / ``0`` -- none: every detector keeps its built-in numbers, byte-identical;
* ``1`` / ``all`` -- all families;
* a comma list of families (``bond,torsion,angle,h,ml,rest``) and/or single table names of
  ``_embedded_bands.json`` (e.g. ``conj_type_thr``).

A key the table does not carry (fewer observations than the table's minimum,
listed under ``thin``) is absent from the returned dict, so the detector applies
its own rule for an unknown key (its default or its covalent-radii fallback).
"""
from __future__ import annotations

import json
import os

SWITCH = "WEDDELL_COD_RECAL"
TABLE = "_embedded_bands.json"
FAMILIES = ("bond", "torsion", "angle", "h", "ml", "rest")
_LOADED: dict = {}


def recal_families() -> frozenset:
    """The families and single tables switched on by ``WEDDELL_COD_RECAL`` (read at every call).
    A token is a family name or the name of one table of ``_embedded_bands.json``."""
    v = os.environ.get(SWITCH, "0").strip()
    if v.lower() in ("", "0", "off", "no", "false"):
        return frozenset()
    if v.lower() in ("1", "on", "yes", "true", "all"):
        return frozenset(FAMILIES)
    return frozenset(p.strip() for p in v.split(",") if p.strip())


def _table_doc():
    """The parsed table (searched like every calibration table), or None when there is none."""
    try:
        from delfin.weddell._config import calibration_file
        path = calibration_file(TABLE)
    except Exception:
        path = None
    if not path:
        return None
    if path not in _LOADED:
        try:
            with open(path, encoding="utf-8") as fh:
                _LOADED[path] = json.load(fh)
        except (OSError, ValueError):
            _LOADED[path] = None
    return _LOADED[path]


def recal_values(name: str, family: str):
    """``{key: value}`` of table ``name`` when ``family`` is switched on and the table holds it,
    else ``None`` (then the caller keeps its built-in numbers)."""
    on = recal_families()
    if family not in on and name not in on:
        return None
    doc = _table_doc()
    t = (doc or {}).get("tables", {}).get(name)
    if not isinstance(t, dict) or not isinstance(t.get("values"), dict):
        return None
    return dict(t["values"])


def recal_pairs(name: str, family: str):
    """Like :func:`recal_values` with ``"A|B"`` keys turned into ``("A", "B")`` tuples."""
    v = recal_values(name, family)
    if v is None:
        return None
    return {tuple(k.split("|", 1)): float(x) for k, x in v.items()}


def recal_merged(name: str, family: str, builtin: dict, pairs: bool = False):
    """The table's values plus, for every key the table lists under ``keep`` (the generator's rule found
    no evidence against the detector's own number), the detector's built-in value; ``None`` when off.
    A key that is neither a value nor kept is absent (thin): the detector's missing-key rule applies."""
    v = recal_values(name, family)
    if v is None:
        return None
    doc = _table_doc()
    keep = (doc or {}).get("tables", {}).get(name, {}).get("keep", {}) or {}
    conv = (lambda k: tuple(k.split("|", 1))) if pairs else (lambda k: k)
    out = {conv(k): builtin[conv(k)] for k in keep if conv(k) in builtin}
    out.update({conv(k): float(x) for k, x in v.items()})
    return out


def recal_scalar(name: str, family: str, default: float) -> float:
    """The table's single value (key ``*``) of ``name``, or ``default`` when off, absent or thin."""
    v = recal_values(name, family)
    if not v or "*" not in v:
        return default
    return float(v["*"])
