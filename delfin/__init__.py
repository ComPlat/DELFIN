__version__ = "1.4.0"
__all__ = ["__version__"]


def _apply_crystal_tables() -> None:
    """Point the table variables at the crystal-tables folder, when there is one.

    Without a folder (DELFIN_CRYSTAL_TABLES_DIR unset and ~/.delfin/crystal_tables
    absent) nothing is set and DELFIN reads its shipped COD tables. An explicit
    variable is never overwritten. See delfin/crystaltables/__init__.py.
    """
    try:
        from delfin.crystaltables import apply_to_environ
        apply_to_environ()
    except Exception:  # noqa: BLE001 - a broken folder never stops an import
        pass


_apply_crystal_tables()
