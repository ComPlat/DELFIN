"""scripts/redox_benchmark_stats.py names the set that has no usable data.

F7: describe() divided by diff.size and by ss_tot, so a set or column-pair
that yields no rows (or one row / identical experimental values) died with a
bare ZeroDivisionError instead of a clear per-set message naming the set,
dropping the "No data available for {name}" protocol its documented source
(calc_combined_stats.py) keeps.

Driven through the script's public entry point, ``main(argv)``, with a small
temporary statistics directory holding the four CSVs the script reads.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "redox_benchmark_stats.py"

PPRPP_HEADER = (
    "E_red_calc;E_red_exp;E_ox_calc;E_ox_exp;E_00_calc;E_00_exp;"
    "E_red*_calc;E_red*_exp;E_ox*_calc;E_ox*_exp"
)


def _load_script():
    spec = importlib.util.spec_from_file_location("_redox_benchmark_stats_under_test", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_tree(tmp_path: Path, *, pprpp_e00_exp: list[str], qcpas_rows: int = 4) -> Path:
    """Four small CSVs: valid for QCPAS/OROP/OMROP, PPRPP with the given E_00_exp."""
    stats = tmp_path / "statistics"
    for name, header, calc, exp, values in [
        ("QCPAS", "E_ox_calc;E_ox_exp", "E_ox_calc", "E_ox_exp", ["0,11", "0,22", "0,33", "0,44"][:qcpas_rows]),
        ("OROP", "E_ox_calc;E_ox_exp", "E_ox_calc", "E_ox_exp", ["0,51", "0,62", "0,73", "0,84"]),
        ("OMROP", "E_red_calc;E_red_exp", "E_red_calc", "E_red_exp", ["1,01", "1,12", "1,23", "1,34"]),
    ]:
        d = stats / name
        d.mkdir(parents=True)
        lines = [header]
        for i, v in enumerate(values):
            other = f"{float(v.replace(',', '.')) + 0.05:.2f}".replace(".", ",")
            if qcpas_rows == 1 and name == "QCPAS":
                other = v  # one row only
            lines.append(f"{v};{other}" if calc == "E_ox_calc" else f"{other};{v}")
        (d / f"{name}.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    d = stats / "PPRPP"
    d.mkdir(parents=True)
    lines = [PPRPP_HEADER]
    for i in range(4):
        base = f"{0.20 + i * 0.1:.2f}".replace(".", ",")
        shifted = f"{0.25 + i * 0.1:.2f}".replace(".", ",")
        e00 = pprpp_e00_exp[i] if i < len(pprpp_e00_exp) else ""
        lines.append(f"{base};{shifted};{base};{shifted};{base};{e00};{base};{shifted};{base};{shifted}")
    (d / "PPRPP.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return stats


def test_an_empty_pprpp_column_names_the_set_instead_of_dividing_by_zero(
        tmp_path, monkeypatch, capsys):
    module = _load_script()
    monkeypatch.setattr(module, "STATS_DIR", _write_tree(
        tmp_path, pprpp_e00_exp=["", "", "", ""]))
    rc = module.main([])
    out = capsys.readouterr()
    text = out.out + out.err
    assert rc == 1, f"an empty E_00 column was not reported as an error:\n{text}"
    assert "PPRPP E_00" in text, f"the message does not name the empty set:\n{text}"
    assert "no data available for pprpp e_00" in text.lower(), (
        f"an empty set must say there is no data for it, not blame R2:\n{text}")
    assert "r2" not in text.lower(), (
        f"an empty set has no data at all; the R2 wording misdescribes it:\n{text}")


def test_a_single_row_set_names_the_set_instead_of_dividing_by_zero(
        tmp_path, monkeypatch, capsys):
    module = _load_script()
    monkeypatch.setattr(module, "STATS_DIR", _write_tree(
        tmp_path, pprpp_e00_exp=["0,30", "0,31", "0,32", "0,33"], qcpas_rows=1))
    rc = module.main([])
    out = capsys.readouterr()
    text = out.out + out.err
    assert rc == 1, f"a one-row QCPAS set was not reported as an error:\n{text}"
    assert "QCPAS" in text, f"the message does not name the set:\n{text}"


def test_a_complete_tree_still_prints_the_tables_and_succeeds(
        tmp_path, monkeypatch, capsys):
    module = _load_script()
    monkeypatch.setattr(module, "STATS_DIR", _write_tree(
        tmp_path, pprpp_e00_exp=["0,30", "0,31", "0,32", "0,33"]))
    assert module.main([]) == 0
    out = capsys.readouterr().out
    assert "QCPAS" in out and "PPRPP E_00" in out


def test_markdown_mode_prints_the_methodology_tables(
        tmp_path, monkeypatch, capsys):
    """``--markdown`` must print the table markdown, not the text report."""
    module = _load_script()
    monkeypatch.setattr(module, "STATS_DIR", _write_tree(
        tmp_path, pprpp_e00_exp=["0,30", "0,31", "0,32", "0,33"]))
    assert module.main(["--markdown"]) == 0
    out = capsys.readouterr().out
    assert out.lstrip().startswith("| Set | N raw |"), out[:200]
    assert "| QCPAS |" in out, out[:400]
    assert "raw:" not in out, "text report printed instead of the markdown table"


def test_markdown_mode_reports_an_empty_set_as_an_error(
        tmp_path, monkeypatch, capsys):
    """--markdown goes through the same data guard as the text report."""
    module = _load_script()
    monkeypatch.setattr(module, "STATS_DIR", _write_tree(
        tmp_path, pprpp_e00_exp=["", "", "", ""]))
    rc = module.main(["--markdown"])
    out = capsys.readouterr()
    assert rc == 1, f"--markdown ignored the empty set:\n{out.out}{out.err}"
    assert "PPRPP E_00" in (out.out + out.err)
