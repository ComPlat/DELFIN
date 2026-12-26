"""Generators of crystal-derived tables that are not built by a detector's own
calibration mode.  Every generator reads a folder of ``<id>.xyz`` crystal
structures (the COD clean-up of ``delfin/weddell/calibration/cod`` or a CSD
export of ``delfin/weddell/tools/calibration/export_csd_corpus.py``) and writes
one table with a provenance marker; the source is an argument, so the same
command rebuilds the table from the CSD for a licence holder (output outside
the repository)."""
