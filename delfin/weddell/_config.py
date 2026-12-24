"""Locations of optional data that Weddell can use but does not ship.

Weddell runs reference-free out of the box.  Three kinds of optional input
make it sharper, and all three are configured here through environment
variables so that no path is ever written into the code:

``WEDDELL_CALIBRATION_DIR``
    Folder with locally generated calibration tables (bond-length priors,
    donor-hybridisation bands, collapse floors, percentile band tables).
    A table found here wins over the shipped one.  The package ships a set of
    tables derived from the Crystallography Open Database (COD, CC0) in
    ``delfin/weddell/calibration``; a CSD licensee can rebuild the same tables
    from the CSD with ``delfin/weddell/tools/calibration/rebuild_tables.py``
    into this folder (see ``delfin/weddell/calibration/README.md``).  The
    search order of every loader is: this folder, the shipped ``calibration``
    folder, the package's ``detectors`` folder (the historical location).
    Every loader falls back to its built-in defaults when a table is absent.

``WEDDELL_CRYSTAL_DIR`` (alias ``EYE_CCDC_DIR``)
    Folder of reference crystal structures as ``<id>.xyz`` files, used by the
    crystal-anchored checks (``full``/``coverage``/``inspect`` with a
    reference id).  Without it those checks report ``no-reference``.

``WEDDELL_SMILES_POOL`` (aliases ``EYE_SMILES_POOL``, ``WEDDELL_BATCH``)
    Text file with one ``<id>|<SMILES>`` (or ``<id>;<SMILES>``) line per
    system; lets a reference id stand in for its SMILES on the command line.

``WEDDELL_POOLS_DIR``
    Root folder of historical build archives for the ``ancestry`` command.

``WEDDELL_XTB``
    Path of the ``xtb`` binary for the (optional) energy-realism detector;
    default ``xtb`` on ``PATH``.

``WEDDELL_FRAGMENT_INDEX``
    Optional fragment-geometry index (JSON) built from an open corpus for the
    fragment-lookup metric.
"""
from __future__ import annotations

import os
from delfin.tool_registry import find_tool

_PKG_DIR = os.path.dirname(os.path.abspath(__file__))
_DETECTORS_DIR = os.path.join(_PKG_DIR, "detectors")
# The shipped calibration tables (derived from the open COD corpus).
_SHIPPED_CALIBRATION_DIR = os.path.join(_PKG_DIR, "calibration")


def _env(*names: str) -> str | None:
    for n in names:
        v = os.environ.get(n)
        if v:
            return v
    return None


def package_dir() -> str:
    """Folder of the installed ``weddell`` package."""
    return _PKG_DIR


def shipped_calibration_dir() -> str:
    """Folder of the calibration tables that ship with the package (COD-derived)."""
    return _SHIPPED_CALIBRATION_DIR


def calibration_dir() -> str:
    """Folder searched first for calibration tables, and the folder a
    detector's own ``calibrate`` mode writes to when no output path is given:
    ``WEDDELL_CALIBRATION_DIR`` when set, else the shipped ``calibration``
    folder of the package."""
    return _env("WEDDELL_CALIBRATION_DIR") or _SHIPPED_CALIBRATION_DIR


def calibration_search_path() -> list[str]:
    """Folders searched for a calibration table, most specific first:
    ``WEDDELL_CALIBRATION_DIR`` (when set), the shipped ``calibration`` folder,
    the package's ``detectors`` folder (the historical location)."""
    out = []
    for d in (_env("WEDDELL_CALIBRATION_DIR"), _SHIPPED_CALIBRATION_DIR, _DETECTORS_DIR):
        if d and d not in out:
            out.append(d)
    return out


def calibration_file(name: str) -> str | None:
    """Path of calibration table ``name`` if it exists, else ``None``.

    Looks in ``WEDDELL_CALIBRATION_DIR`` first, in the shipped ``calibration``
    folder second and in the package's ``detectors`` folder third, so a
    locally rebuilt table takes precedence over the shipped one."""
    for d in calibration_search_path():
        p = os.path.join(d, name)
        if os.path.isfile(p):
            return p
    return None


def calibration_source(name: str) -> str | None:
    """The provenance line of calibration table ``name`` (``source: ...``),
    read from its header (``# source: ...`` in a TSV or Python table, the
    ``"source"`` key of a JSON table), or ``None`` when the table is absent or
    carries no marker.  Lets a verdict say which corpus calibrated it."""
    import json

    path = calibration_file(name)
    if not path:
        return None
    try:
        if path.endswith(".json"):
            with open(path, encoding="utf-8") as fh:
                d = json.load(fh)
            v = d.get("source") if isinstance(d, dict) else None
            return str(v) if v else None
        with open(path, encoding="utf-8", errors="replace") as fh:
            for _ in range(40):
                ln = fh.readline()
                if not ln:
                    break
                s = ln.strip().lstrip("#").strip()
                if s.lower().startswith("source:"):
                    return s[len("source:"):].strip()
    except (OSError, ValueError):
        return None
    return None


def load_calibration_module(name: str):
    """Import a locally generated calibration *module* (``<name>.py``) from the
    calibration folder, or return ``None`` when it does not exist.

    Some calibration tables are written as Python modules (band dictionaries).
    They are looked up like the data tables: ``WEDDELL_CALIBRATION_DIR`` first,
    the package's ``detectors`` folder second."""
    import importlib.util

    path = calibration_file(f"{name}.py")
    if not path:
        return None
    spec = importlib.util.spec_from_file_location(f"weddell_calibration.{name}", path)
    if spec is None or spec.loader is None:
        return None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def crystal_dir() -> str | None:
    """Folder of reference crystal ``<id>.xyz`` files, or ``None``."""
    return _env("WEDDELL_CRYSTAL_DIR", "EYE_CCDC_DIR")


def crystal_file(ref_id: str, folder: str | None = None) -> str | None:
    """Path of the reference crystal ``<ref_id>.xyz`` if available."""
    d = folder or crystal_dir()
    if not d or not ref_id:
        return None
    p = os.path.join(d, f"{ref_id}.xyz")
    return p if os.path.isfile(p) else None


def smiles_pool() -> str | None:
    """Path of the ``<id>|<SMILES>`` pool file, or ``None``."""
    return _env("WEDDELL_SMILES_POOL", "EYE_SMILES_POOL", "WEDDELL_BATCH")


def champion_history() -> str | None:
    """Path of the optional champion-best envelope TSV, or ``None``.

    The TSV has a header line and then ``<id>\\t<best_rmsd>`` rows; the eye's
    ``validate()`` uses it for the ``champion`` / ``beats_champion`` columns
    (min-RMSD vs the historical champion envelope, and whether the current
    best matches or beats it).  Without it those columns stay ``None``."""
    return _env("WEDDELL_CHAMPION_HISTORY")


def pools_dir() -> str | None:
    """Root folder of historical build archives, or ``None``."""
    return _env("WEDDELL_POOLS_DIR")


def xtb_binary() -> str | None:
    """Path of the ``xtb`` executable, or ``None`` when it is not available."""
    v = _env("WEDDELL_XTB")
    if v:
        return v
    return find_tool("xtb", scope="path")


def fragment_index() -> str | None:
    """Path of the optional fragment-geometry index, or ``None``."""
    return _env("WEDDELL_FRAGMENT_INDEX")


def strip_cod_prefix(ident: str) -> str:
    """``COD1100249`` -> ``1100249``; any other id unchanged."""
    s = ident.strip()
    for p in ("COD", "cod"):
        if s.startswith(p) and s[len(p):].isdigit():
            return s[len(p):]
    return s


def _same_id(a: str, b: str) -> bool:
    """Identifier match that tolerates the ``COD`` prefix some pool files put
    in front of a numeric Crystallography Open Database id (``COD1100249``
    versus ``1100249.xyz``)."""
    a = a.strip()
    b = b.strip()
    if a == b:
        return True
    for p in ("COD", "cod"):
        if a.startswith(p) and a[len(p):] == b:
            return True
        if b.startswith(p) and b[len(p):] == a:
            return True
    return False


def smiles_for(ref_id: str, pool: str | None = None) -> str | None:
    """SMILES of ``ref_id`` from the pool file (``id|SMILES`` or ``id;SMILES`` lines)."""
    path = pool or smiles_pool()
    if not path or not ref_id or not os.path.isfile(path):
        return None
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                for sep in ("|", ";", "\t"):
                    if sep in line:
                        rid, smi = line.split(sep, 1)
                        if _same_id(rid, ref_id):
                            return smi.strip()
                        break
    except OSError:
        return None
    return None
