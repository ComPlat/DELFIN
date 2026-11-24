"""Which sp2 pyramidalization ceiling table the eye reads (``PYRAMID_ENV_CEILING``).

Both readers (``full_verdict.adapt_pyramidalization`` -> ``pyramidal_sp2``, and
``find_graph_geometry``) import the table from here, so one switch moves both.

``DELFIN_EYE_PYRAMID_TABLE_REBUILT`` (default 0):

* 0 -- the first table ``_pyramid_env_ceilings`` (baked 2026-07-15 from a Walsh dump; the bond
  classifier of ``find_pyramidalization`` has changed since).  Byte-identical to before the switch.
* 1 -- a table rebuilt by ``tools/pyramid_env_ceilings.py`` with today's measurement:
  the module named by ``DELFIN_EYE_PYRAMID_TABLE`` (a file path; a table derived from a licensed
  crystal database lives outside the repository), else the shipped open-data rebuild
  ``calibration/_pyramid_env_ceilings.py`` (COD, CC0).

A selected table that cannot be read stops the process instead of silently falling back to the
coarse per-context ceilings (``SystemExit`` passes the readers' ``except Exception``).
"""
import importlib.util
import os

if os.environ.get("DELFIN_EYE_PYRAMID_TABLE_REBUILT", "0") == "1":
    _path = os.environ.get("DELFIN_EYE_PYRAMID_TABLE", "").strip()
    if not _path:
        # the shipped open-data rebuild (COD, CC0) is the package's calibration table
        _path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             "calibration", "_pyramid_env_ceilings.py")
    try:
        _spec = importlib.util.spec_from_file_location("_pyramid_env_ceilings_rebuilt", _path)
        _mod = importlib.util.module_from_spec(_spec)
        _spec.loader.exec_module(_mod)
        PYRAMID_ENV_CEILING = dict(_mod.PYRAMID_ENV_CEILING)
    except Exception as _e:  # noqa: BLE001
        raise SystemExit(f"DELFIN_EYE_PYRAMID_TABLE_REBUILT=1 but the table {_path!r} is unreadable: {_e}")
    if not PYRAMID_ENV_CEILING:
        raise SystemExit(f"DELFIN_EYE_PYRAMID_TABLE_REBUILT=1 but the table {_path!r} is empty")
    PYRAMID_TABLE_SOURCE = _path
else:
    # The first table is a calibration table (delfin.weddell._config): a locally rebuilt
    # _pyramid_env_ceilings.py first, the shipped COD-derived one second; absent -> empty, and every
    # environment falls back to the coarse per-context ceilings.
    from delfin.weddell import _config as _wcfg

    PYRAMID_ENV_CEILING = dict(getattr(_wcfg.load_calibration_module("_pyramid_env_ceilings"),
                                       "PYRAMID_ENV_CEILING", {}) or {})
    PYRAMID_TABLE_SOURCE = "_pyramid_env_ceilings"
