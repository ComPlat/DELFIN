"""Review F1/F2: exported defaults must read back, malformed files must be refused.

F1: ``embedded_defaults_tsv`` writes ``{key}\t{v!r}``, but the cr4 readers
expect flat tab-separated floats — so ``export-defaults`` produced files that
crash ``find_angle_realism``, ``full_verdict`` and ``find_h_realism`` on
import (int-keyed dicts, tuple-valued dicts, tuple scalars). The writer and
the readers must agree: whatever is exported reads back to the default's
shape.

F2: a malformed override file must be REFUSED, never half-read — a one-field
band or a wrong-arity tuple scalar raises at read time, not at verdict time
(``_cut()`` indexing ``[1]`` or ``lo, hi = _M_CO_BAND``).
"""

import importlib

import subprocess
import sys

from pathlib import Path

from delfin.crystaltables import embedded_defaults_tsv

import pytest


REPO = Path(__file__).parent.parent


def _fresh_table(name, default, tmp_path, monkeypatch):
    """Call table(name, default) with DELFIN_CRYSTAL_TABLES_DIR pointed at a
    folder holding an exported TSV for that slot, in a clean interpreter."""
    root = tmp_path / "tables"
    root.mkdir()
    (root / "embedded").mkdir()
    embedded_defaults_tsv(str(root / "embedded"))
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(root))
    from delfin.crystaltables import table
    return table(name, default=default, source="CSD-legacy")


@pytest.mark.parametrize("module,constant", [
    ("find_angle_realism", "_THETA_BY_PERIOD"),   # int-keyed dict
    ("find_angle_realism", "_P3_CUT"),            # tuple-valued dict
    ("find_angle_realism", "_ELEV_CUT"),          # tuple-valued dict
    ("find_angle_realism", "_PYR_CUT"),           # tuple-valued dict
    ("full_verdict", "_M_CO_BAND"),               # tuple scalar
    ("full_verdict", "_PYR_AROM_THR"),            # float dict
])
def test_exported_default_reads_back_equal(module, constant, tmp_path, monkeypatch):
    """F1: export -> install -> the detector reads the slot back to the
    default's shape (round trip via table(), not the module import)."""
    import delfin.weddell.detectors as det
    mod = importlib.import_module(f"delfin.weddell.detectors.{module}")
    default = getattr(mod, constant)
    root = tmp_path / "tables"
    (root / "embedded").mkdir(parents=True)
    embedded_defaults_tsv(str(root / "embedded"))
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(root))
    from delfin.crystaltables import table
    value = table(f"{module}.{constant}", default=default, source="CSD-legacy")
    assert value == default, f"{module}.{constant} did not round-trip"


@pytest.mark.parametrize("rows", [
    "N\t11.6\n",                       # one float where the band has two
    "N\t11.6\t28.0\t99.0\n",           # too many fields
])
def test_malformed_tuple_dict_row_is_refused_not_half_read(rows, tmp_path, monkeypatch):
    """F2: a row whose field count does not match the default's arity raises."""
    p = tmp_path / "ov.tsv"
    p.write_text(rows, encoding="utf-8")
    monkeypatch.setenv("DELFIN_TABLE_FIND_ANGLE_REALISM._P3_CUT", str(p))
    from delfin.crystaltables import table
    with pytest.raises(ValueError):
        table("find_angle_realism._P3_CUT", default={"N": (11.6, 28.0), "O": (11.0, 27.0)},
              source="CSD-legacy")


@pytest.mark.parametrize("row", ["value\t0.98\n", "value\t0.98 1.30 99.0\n"])
def test_malformed_tuple_scalar_arity_is_refused(row, tmp_path, monkeypatch):
    """F2: a tuple scalar with the wrong field count raises, never returns a
    band that later crashes ``lo, hi = _M_CO_BAND``."""
    p = tmp_path / "ov.tsv"
    p.write_text(row, encoding="utf-8")
    monkeypatch.setenv("DELFIN_TABLE_FULL_VERDICT._M_CO_BAND", str(p))
    from delfin.crystaltables import table
    with pytest.raises(ValueError):
        table("full_verdict._M_CO_BAND", default=(0.98, 1.30), source="CSD-legacy")


def test_missing_keys_message_survives_int_keys(tmp_path, monkeypatch):
    """F2/F1: the refusal naming missing keys must not itself crash with a
    TypeError join when the default's keys are ints."""
    p = tmp_path / "ov.tsv"
    p.write_text("3\t103.0\n", encoding="utf-8")  # only one of the periods
    monkeypatch.setenv("DELFIN_TABLE_FIND_ANGLE_REALISM._THETA_BY_PERIOD", str(p))
    from delfin.crystaltables import table
    with pytest.raises(ValueError) as ei:
        table("find_angle_realism._THETA_BY_PERIOD",
              default={2: 109.25, 3: 103.75, 4: 102.50}, source="CSD-legacy")
    assert "missing keys" in str(ei.value)
