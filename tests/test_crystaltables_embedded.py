"""table(): embedded constants become swappable without changing their values.

Red-first for the cod-reg-2412/cr3-embedded wave: ``crystaltables.table``
does not exist yet. Every test runs with ``DELFIN_CRYSTAL_TABLES_DIR``
pointed at ``tmp_path`` (never the real home folder) and monkeypatch only,
so no environment variable survives the test.
"""
import pytest

from delfin.crystaltables import SLOTS, table

DEFAULT = {"a": 1.0, "b": 2.0}


def test_identity_without_override(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    obj = table("test_beta_band", default=DEFAULT, generator=None, source="COD")
    assert obj is DEFAULT


def test_env_var_override_changes_value(tmp_path, monkeypatch):
    p = tmp_path / "test_beta_band.tsv"
    p.write_text("a\t3.0\nb\t4.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_BETA_BAND", str(p))
    obj = table("test_beta_band", default=DEFAULT, generator=None, source="COD")
    assert obj == {"a": 3.0, "b": 4.0}
    assert type(obj) is type(DEFAULT)
    assert set(obj.keys()) == set(DEFAULT.keys())


def test_embedded_folder_override(tmp_path, monkeypatch):
    d = tmp_path / "embedded"
    d.mkdir()
    (d / "test_beta_band.tsv").write_text("a\t3.5\nb\t4.5\n")
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    obj = table("test_beta_band", default=DEFAULT, generator=None, source="COD")
    assert obj == {"a": 3.5, "b": 4.5}


def test_incomplete_file_refused_and_names_missing_keys(tmp_path, monkeypatch):
    p = tmp_path / "incomplete.tsv"
    p.write_text("a\t3.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_BETA_BAND", str(p))
    with pytest.raises(ValueError, match="incomplete.tsv") as exc:
        table("test_beta_band", default=DEFAULT, generator=None, source="COD")
    assert "b" in str(exc.value)


def test_new_key_is_added_not_refused(tmp_path, monkeypatch):
    """A row the default lacks is a row the corpus knows more (a CSD table has
    more element pairs): added in either mode; the default's rows must all be
    present under replace (test_incomplete_file_refused_and_names_missing_keys)."""
    p = tmp_path / "unknown.tsv"
    p.write_text("a\t3.0\nb\t4.0\nzz\t9.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_BETA_BAND", str(p))
    got = table("test_beta_band", default=DEFAULT, generator=None, source="COD")
    assert got == {"a": 3.0, "b": 4.0, "zz": 9.0}


def test_call_registers_embedded_slot(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    table("test_beta_band_reg", default={"x": 1.0}, generator=None, source="COD")
    slots = [s for s in SLOTS if s.kind == "embedded" and s.name == "test_beta_band_reg.tsv"]
    assert slots, "table() must register an embedded slot at the call"
    assert slots[0].what and slots[0].env


def test_scalar_default_override(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    d = tmp_path / "embedded"
    d.mkdir()
    (d / "test_scalar.tsv").write_text("value\t0.65\n")
    obj = table("test_scalar", default=0.70, generator=None, source="COD")
    assert obj == 0.65
    assert isinstance(obj, float)


def test_scalar_env_override(tmp_path, monkeypatch):
    p = tmp_path / "scalar.tsv"
    p.write_text("value\t0.65\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SCALAR2", str(p))
    assert table("test_scalar2", default=0.70, generator=None, source="COD") == 0.65


def test_tuple_keys_use_joined_tsv_keys(tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    d = tmp_path / "embedded"
    d.mkdir()
    (d / "test_pairs.tsv").write_text("C-N\t1.40\nC-O\t1.30\n")
    obj = table("test_pairs", default={("C", "N"): 1.360, ("C", "O"): 1.374},
                generator=None, source="COD")
    assert obj[("C", "N")] == 1.40
    assert obj[("C", "O")] == 1.30


def test_export_defaults_round_trip(tmp_path, monkeypatch):
    from delfin.crystaltables import embedded_defaults_tsv
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    d1 = {"a": 1.0, "b": 2.0}
    table("round_trip_a", default=d1, generator=None, source="COD")
    table("round_trip_scalar", default=0.70, generator=None, source="COD")
    out = tmp_path / "export"
    embedded_defaults_tsv(out)
    text = (out / "round_trip_a.tsv").read_text()
    assert "a\t1.0" in text and "b\t2.0" in text
    assert "# source: COD" in (out / "round_trip_scalar.tsv").read_text()
    assert "value\t0.7" in (out / "round_trip_scalar.tsv").read_text()
