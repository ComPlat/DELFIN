"""Generators of Weddell's calibration tables.

Every table under ``delfin/weddell/calibration`` is produced by one of the
scripts in this folder (or by the ``calibrate`` mode of the detector that
consumes it), from a folder of single-structure ``<id>.xyz`` files.  The
shipped tables were generated from the Crystallography Open Database (COD,
CC0); a CSD licensee runs ``rebuild_tables.py`` on a CSD export to obtain the
CSD-calibrated tables locally (see ``delfin/weddell/calibration/README.md``).

Every generated file carries a provenance marker (``# source: ...`` in a TSV or
Python table, a ``"source"`` key in a JSON table).  The repository licence
guard refuses files whose marker names the CSD.
"""
