"""WEDDELL_COD_RECAL: embedded crystal statistics read from the crystal-tables register.

Several detectors keep crystal-measured numbers in their code (element-pair
bond floors, p99.9 torsion windows, hydrogen-geometry tails, metal-ligand
ratios, ...).  The numbers in the code were measured on the project's CSD
corpus.  The calibration table ``_embedded_bands.json`` holds the same
statistics measured on the COD (shipped in ``delfin/weddell/calibration/``,
written by ``delfin.crystaltables.generators.weddell_embedded``).

Every table of that document is a slot of the crystal-tables register
(``delfin.crystaltables.table``), named ``cod_recal.<table>`` (for example
``cod_recal.conj_type_thr``), source COD: the slot's default is the shipped
COD table (what ``export-defaults`` writes).  Where a table's values come from,
first hit wins:

1. an embedded override, ``<root>/embedded/cod_recal.<table>.tsv`` or the
   variable ``DELFIN_TABLE_COD_RECAL.<TABLE>``: ``# mode: extend`` puts its rows
   on top of the document in use, ``replace`` makes it the table but must name
   every key of the COD default (else ``TableOverrideError``; a CSD table with
   fewer keys uses ``extend``, which the generator's ``--tsv-out`` writes, from
   the COD or from a CSD export);
2. the document found like every calibration table (``_config.calibration_file``):
   ``WEDDELL_CALIBRATION_DIR/_embedded_bands.json`` (a CSD rebuild, the
   ``weddell/`` folder of ``delfin crystal-tables``; it replaces the COD table
   as a whole, a table it lacks keeps the built-in numbers), else the shipped COD table.

A malformed embedded override raises ``TableOverrideError`` (the register's
rule; ``check_overrides`` reads it before the judge runs).  A malformed
document keeps the built-in numbers (logged once, named in the verdict record).

``WEDDELL_COD_RECAL`` selects the detector families that use the values
(``delfin.weddell.cod_recal_switch``): unset / ``0`` / ``off`` -- none, every
detector keeps its built-in numbers, byte-identical; ``1`` / ``all`` -- all
families; a comma list of families (``bond,torsion,angle,h,ml,rest``) and/or
table names.

The slots are registered, and the document read, when this module is imported;
the detectors read the switch and the values ONCE, at their import: a change
takes effect in a new process (or after reloading this module and the detectors).

What a detector gets with its family on (``recal_dict`` / ``recal_scalar``):

* its built-in numbers, with every key the table holds replaced -- a key the table
  lacks, lists as ``thin`` or under ``keep`` keeps the built-in number;
* for a table that feeds a HARD check (``HARD``), never a value tighter than the
  built-in one (for a key the detector has no number for: than its default);
* for the stiff conjugation types (``PINNED``), always the built-in number.
"""
from __future__ import annotations

import os

from delfin.crystaltables import TableOverrideError
from delfin.crystaltables import table as _ct_table
from delfin.weddell.cod_recal_switch import (FAMILIES, FORMATS, HARD, PAIR_TABLES, PINNED,  # noqa: F401
                                             SCALAR_TABLES, SLOT_PREFIX, SWITCH, TABLE, TABLE_FAMILY,
                                             _WARNED, finite_positive, parse_switch, read_doc,
                                             recal_families, recal_provenance, warn_once)

# The generator of every slot: the same command for the COD and for a CSD export (any output of a
# non-COD corpus is refused inside a git work tree).  --out writes the whole document (a CSD one goes to
# the folder's weddell/ and replaces the COD document); --tsv-out writes each table as
# embedded/cod_recal.<table>.tsv (mode extend: rows on top of the document in use).
GENERATOR = {
    "cod": "python -m delfin.crystaltables.generators.weddell_embedded build --corpus <COD metal xyz> "
           "--ids delfin/weddell/calibration/cod/cod_metal.ids.gz --exclude-suffix 0 --part calib "
           "--source 'COD <date> ...' --out delfin/weddell/calibration/_embedded_bands.json",
    "csd": "python -m delfin.crystaltables.generators.weddell_embedded build --corpus <CSD export> "
           "--source 'CSD <version> ...' --out <folder>/weddell/_embedded_bands.json "
           "[--tsv-out <folder>/embedded]",
}
_WHAT = {
    "too_short_floors_min": "too_short_bonds _FLOORS_MIN measured on the COD (A; sorted pair A-B)",
    "too_short_floors_oldmin": "too_short_bonds _FLOORS_OLDMIN measured on the COD (A; sorted pair A-B)",
    "too_short_floors": "too_short_bonds _FLOORS (p0.1) measured on the COD (A; sorted pair A-B)",
    "neosilyl_mcsi_max": "whole_system_anomaly sp3-donor M-C-X ceiling, p99.9 on the COD (deg)",
    "conj_type_thr": "conjugated_torsion per-type twist window, crystal quota on the COD (deg)",
    "conj_jag_tol": "conjugated_torsion per-type jag window, p99.9 on the COD (deg)",
    "mco_lo": "full_verdict terminal M-CO C-O floor, crystal quota on the COD (A)",
    "pyr_ctx_thr": "full_verdict per-context pyramidalisation ceiling on the COD (deg)",
    "h_arom_oop_tol": "find_h_anomaly AROMATIC_OOP_TOL, crystal quota on the COD",
    "h_sp3_collapse_min": "find_h_anomaly SP3_COLLAPSE_MIN_ANGLE, crystal quota on the COD (deg)",
    "h_methyl_hch_sum_min": "find_h_anomaly METHYL_HCH_SUM_MIN, crystal quota on the COD (deg)",
    "xh_m_h_min": "find_xh_integrity M_H_MIN, p0.1 of the shortest terminal M-H on the COD (A)",
    "donor_h_fold_deg": "find_donor_h_toward_metal FOLD_DEG, p0.1 of the smallest M-X-H on the COD (deg)",
    "methyl_angle_tol": "find_methyl_angle_quality H-C-H tolerance, crystal quota on the COD (deg)",
    "mba_k_elem": "metal_bond_asymmetry k_E median per donor element on the COD",
    "mba_sib_ratio": "metal_bond_asymmetry same-element sibling ratio ceiling on the COD",
    "mba_trans_ratio": "metal_bond_asymmetry same-element trans ratio ceiling on the COD",
    "coord_angle_flag": "find_coord_angle_rmsd per-shape angle-RMSD p95 on the COD (deg)",
    "rgn_floor": "ring_piercing rg_norm p0.1 per bucket on the COD",
    "two_coord_linear_flag": "metric_two_coord_angle linearisation flag per element on the COD (deg)",
    "two_coord_ideal": "metric_two_coord_angle ideal angle per element on the COD (deg)",
    "two_coord_sharp_flag": "metric_two_coord_angle sharp-angle flag per element on the COD (deg)",
}


def _read_document(path):
    """(document or None, {table: why}) at ``path``; never raises."""
    if not path:
        return None, {}
    try:
        return read_doc(path)
    except Exception as e:                                   # never stops a detector import
        return None, {"*": f"unreadable ({type(e).__name__})"}


def _documents():
    """(shipped path, shipped document, path in use, document in use, its fallback reasons).  The document
    in use is found like every calibration table (``_config.calibration_file``: WEDDELL_CALIBRATION_DIR
    first); the shipped COD document gives the slots' defaults."""
    try:
        from delfin.weddell._config import calibration_file, shipped_calibration_dir
        shipped = os.path.join(shipped_calibration_dir(), TABLE)
        used = calibration_file(TABLE)
    except Exception:
        shipped = used = None
    sdoc, swhy = _read_document(shipped if shipped and os.path.isfile(shipped) else None)
    if used and shipped and os.path.realpath(used) == os.path.realpath(shipped):
        return shipped, sdoc, used, sdoc, swhy
    udoc, uwhy = _read_document(used)
    return shipped, sdoc, used, udoc, uwhy


def _slot_values(name: str, doc) -> dict:
    """Table ``name`` of ``doc`` in the key shape of its slot and of an override file (a pair ``(A, B)``,
    written ``A-B``; a single value under ``value``); ``{}`` when the document lacks the table or the table
    is malformed (the detector then keeps its built-in numbers)."""
    t = ((doc or {}).get("tables") or {}).get(name)
    if t is None:
        return {}
    out: dict = {}
    for k, x in sorted(t["values"].items()):
        if name in PAIR_TABLES:
            out[tuple(k.split("|", 1))] = float(x)
        elif name in SCALAR_TABLES and k == "*":
            out["value"] = float(x)
        else:
            out[k] = float(x)
    return out


def _detector_key(name: str, k, strict: bool):
    """A slot key as the detectors look it up: a pair as a tuple, a single value under ``*``.  ``strict``
    (an override file): a pair written in the wrong order or a scalar row not named ``value`` is refused."""
    if name in PAIR_TABLES:
        kk = tuple(k.replace("|", "-").split("-")) if isinstance(k, str) else tuple(k)
        if strict and (len(kk) != 2 or not all(kk)):
            raise TableOverrideError(f"embedded table {SLOT_PREFIX}{name}: key {k!r} is not a pair A-B")
        if strict and kk != tuple(sorted(kk)):
            raise TableOverrideError(f"embedded table {SLOT_PREFIX}{name}: key {k!r}: pairs are looked "
                                     f"up in sorted order, write it as '{'-'.join(sorted(kk))}'")
        return kk
    if name in SCALAR_TABLES:
        if strict and k != "value":
            raise TableOverrideError(f"embedded table {SLOT_PREFIX}{name}: a single value, one row "
                                     f"'value', not {k!r}")
        return "*" if k == "value" else k
    return str(k)


def _as_detector(name: str, vals: dict, strict: bool) -> dict:
    """``vals`` in the detectors' key shape.  ``strict`` (an override file was read): a value that is no
    finite positive number is refused (``TableOverrideError``), never read.  A document's values were
    validated when it was read (a malformed table keeps the built-in numbers instead)."""
    out: dict = {}
    for k, x in vals.items():
        if strict and not finite_positive(x):
            raise TableOverrideError(f"embedded table {SLOT_PREFIX}{name}: value {x!r} for key {k!r} "
                                     "is not a finite positive number")
        out[_detector_key(name, k, strict)] = float(x)
    return out


def _override_file(name: str):
    """(path, mode) of the embedded override of slot ``cod_recal.<name>`` -- found as ``table()`` finds it."""
    import delfin.crystaltables as CT
    rel = f"embedded/{SLOT_PREFIX}{name}.tsv"
    slot = next(s for s in CT.SLOTS if s.rel == rel)
    root = CT.root_dir(os.environ)
    path = CT.slot_env_value(slot, os.environ) or (CT.folder_file(slot, root) if root else None)
    return path, CT.embedded_mode(slot, path, os.environ)


def _rows_on_top(name: str, base: dict, read: dict) -> dict:
    """The override's rows on top of ``base`` (the document in use, in detector keys).  ``read`` is what
    the register read on top of the shipped COD default: under ``replace`` it is the table; under
    ``extend`` only the rows the file names go on top of ``base``."""
    import delfin.crystaltables as CT
    path, mode = _override_file(name)
    if mode == "replace":
        return dict(read)
    named = {_detector_key(name, k, True) for k in CT.read_tsv_rows(path)}
    out = dict(base)
    out.update({k: x for k, x in read.items() if k in named})
    return out


_SHIPPED, _SHIPPED_DOC, _PATH, _DOC, _WHY = _documents()
#: ``{table: {key: value}}`` -- every table as the detectors read it, each through its register slot
#: ``cod_recal.<table>`` (default: the shipped COD table; a whole document in WEDDELL_CALIBRATION_DIR
#: replaces it; an embedded override file goes on top).
SLOTS: dict = {}
for _name in sorted(TABLE_FAMILY):
    _d = _slot_values(_name, _SHIPPED_DOC)
    _v = _ct_table(SLOT_PREFIX + _name, _d, generator=GENERATOR, source="COD",
                   what=_WHAT[_name], pair_keys="sorted" if _name in PAIR_TABLES else None)
    _base = _as_detector(_name, _d if _DOC is _SHIPPED_DOC else _slot_values(_name, _DOC), False)
    if _v is _d:                                             # no embedded override: the document in use
        SLOTS[_name] = _base
    else:
        _read = _as_detector(_name, _v, True)
        SLOTS[_name] = _read if _DOC is _SHIPPED_DOC else _rows_on_top(_name, _base, _read)
del _name, _d, _v, _base


def _warn_fallbacks() -> None:
    for name, w in sorted(_WHY.items()):
        if name == "*":
            warn_once(f"{_PATH}: {w}; built-in numbers")
        else:
            warn_once(f"{_PATH}: table {name} {w}; its built-in numbers are kept")


def recal_values(name: str, family: str):
    """``{key: value}`` of table ``name`` when ``family`` (or the table) is switched on and the table holds
    a value, else ``None``.  Raw slot values; the detectors use :func:`recal_dict` / :func:`recal_scalar`."""
    on = recal_families()
    if family not in on and name not in on:
        return None
    _warn_fallbacks()
    return dict(SLOTS.get(name) or {}) or None


def _looser(name: str, x: float, base):
    d = HARD.get(name)
    if d is None or base is None:
        return x
    return max(x, float(base)) if d == "max" else min(x, float(base))


def recal_dict(name: str, family: str, builtin: dict, default=None, pairs: bool = False):
    """The detector's built-in dict with the table's keys replaced, or ``None`` when off / no value.
    A key the table lacks keeps the built-in number; a pinned key always does; for a HARD table a value is
    never tighter than the built-in one (a new key: than ``default``, when given).  ``pairs``: the keys are
    element pairs (the slot holds them as sorted tuples already)."""
    v = recal_values(name, family)
    if v is None:
        return None
    pin = PINNED.get(name, frozenset())
    out = dict(builtin)
    for kk, x in v.items():
        if kk in pin:
            continue
        out[kk] = _looser(name, x, builtin.get(kk, default))
    return out


def recal_scalar(name: str, family: str, default: float) -> float:
    """The table's single value of ``name``, or ``default`` (the built-in number) when off, absent, thin or
    malformed -- and for a HARD table never a value tighter than ``default``."""
    v = recal_values(name, family)
    if not v or "*" not in v:
        return default
    return _looser(name, v["*"], default)
