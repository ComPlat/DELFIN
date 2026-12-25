"""The redox accuracy numbers in docs/methodology.md are the ones the CSVs give.

``scripts/redox_benchmark_stats.py`` recomputes every statistic from the four
tracked benchmark CSVs. This test runs it and fails when

* the table between the ``redox-stats`` markers in ``docs/methodology.md``
  differs from the script's ``--markdown`` output,
* the treated per-set numbers drift from ``statistic_summary_5_outliers.txt``,
  the summary that ``calc_combined_stats.py`` wrote next to the data,
* a range quoted in the prose of the methodology is not the computed one,
* one of the removed unsourced claims comes back.
"""

from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
DOC = REPO / "docs" / "methodology.md"
SUMMARY = REPO / "examples" / "DELFIN_Paper_Calcualtions" / "statistics" / "statistic_summary_5_outliers.txt"


def _load_script():
    spec = importlib.util.spec_from_file_location(
        "redox_benchmark_stats", REPO / "scripts" / "redox_benchmark_stats.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def script():
    return _load_script()


@pytest.fixture(scope="module")
def stats(script):
    return script.compute()


def test_the_documented_table_is_the_script_output(script, stats):
    text = DOC.read_text(encoding="utf-8")
    match = re.search(r"<!-- redox-stats:begin -->\n(.*?)\n<!-- redox-stats:end -->", text, re.S)
    assert match, "docs/methodology.md has lost its redox-stats block"
    assert match.group(1) == script.markdown(stats)


def test_the_treated_numbers_are_the_committed_summary(stats):
    rows = {}
    for line in SUMMARY.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^(QCPAS|OROP|OMROP|PPRPP \(E_red\)|Combined)\s+(\d+)\s+(\S+)\s+(\S+)\s+\S+\s+(\S+)\s+(\S+)", line)
        if m:
            rows[m.group(1)] = (int(m.group(2)), float(m.group(4)), float(m.group(5)), float(m.group(6)))
    assert set(rows) == {"QCPAS", "OROP", "OMROP", "PPRPP (E_red)", "Combined"}
    for label, (n, mad, amax, r2) in rows.items():
        t = stats["treated"]["Pooled" if label == "Combined" else label]
        assert t["N"] == n, label
        assert t["MAE"] == pytest.approx(mad, abs=5e-5), label
        assert t["AMAX"] == pytest.approx(amax, abs=5e-5), label
        assert t["R2"] == pytest.approx(r2, abs=5e-5), label


def test_the_raw_numbers_are_the_ones_the_review_reported(stats):
    raw = stats["raw"]
    assert {k: raw[k]["N"] for k in raw} == {
        "QCPAS": 253, "OROP": 192, "OMROP": 119, "PPRPP (E_red)": 59, "Pooled": 623,
    }
    assert raw["Pooled"]["MAE"] == pytest.approx(0.248, abs=5e-4)
    lo, hi = stats["pooled_raw_mae_ci95"]
    assert lo < raw["Pooled"]["MAE"] < hi


def test_the_prose_ranges_are_the_computed_ones(stats):
    text = DOC.read_text(encoding="utf-8")
    per_set = [stats["raw"][k]["MAE"] for k in ("QCPAS", "OROP", "OMROP", "PPRPP (E_red)")]
    ground = (
        f"raw MAE {min(per_set):.3f}-{max(per_set):.3f} V per set and "
        f"{stats['raw']['Pooled']['MAE']:.3f} V pooled (N = {stats['raw']['Pooled']['N']})"
    )
    assert ground in text
    # E_00 is an optical gap in eV; the excited-state potentials are in V,
    # so the two are stated apart, each with its own unit.
    other = stats["pprpp_other_raw"]
    excited = [other[k]["MAE"] for k in ("PPRPP E_red*", "PPRPP E_ox*")]
    n_pprpp = other["PPRPP E_00"]["N"]
    assert (f"PPRPP only (N = {n_pprpp} raw), raw MAE {other['PPRPP E_00']['MAE']:.3f} eV "
            f"for E₀₀ and {min(excited):.3f}-{max(excited):.3f} V for E_red* and E_ox*") in text


def test_one_millihartree_is_the_documented_shift():
    from delfin.cli_calculations import calculate_redox_potentials

    m1, _, _, _ = calculate_redox_potentials({}, {"0": 0.0, "+1": 0.001}, 0.0)
    assert f"moves a 1-electron potential by {m1['E_ox']:.3f} V" in DOC.read_text(encoding="utf-8")


@pytest.mark.parametrize("claim", [">95%", ">95 %", "RMSD < 1.0", "0.08-0.17", "competitive or superior", "over 600"])
def test_an_unsourced_claim_does_not_come_back(claim):
    assert claim not in DOC.read_text(encoding="utf-8")
