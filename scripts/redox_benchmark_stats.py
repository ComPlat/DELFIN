"""Recompute the redox benchmark statistics from the tracked CSV files.

The four benchmark sets live in
``examples/DELFIN_Paper_Calcualtions/statistics/<SET>/<SET>.csv``
(semicolon separated, decimal comma). Each row holds a calculated and an
experimental potential in V. This script reads those files and nothing
else, writes nothing, and prints two tables:

* **raw** -- every row that has both a calculated and an experimental
  value, no point removed, no offset applied.
* **treated** -- the protocol of ``calc_combined_stats.py`` next to the
  data: per set, the 5 points with the largest absolute error are dropped
  and the mean signed error of the remaining points (an offset fitted on
  the same data) is subtracted from every calculated value. MD is then 0 by
  construction.

The pooled raw MAE carries a percentile bootstrap interval (2000 resamples,
fixed seed, Python's ``random`` so the stream does not depend on the numpy
version).

Row selection per set is the one ``calc_combined_stats.py`` uses:

* QCPAS: ``E_ox_calc`` vs ``E_ox_exp``.
* OROP: ``E_ox`` pair if both values exist, otherwise the ``E_red`` pair
  (one point per compound).
* OMROP: ``E_red_calc`` vs ``E_red_exp``.
* PPRPP: ``E_red_calc`` vs ``E_red_exp`` for the ground-state table; the
  E_00 and excited-state columns are reported separately.

Usage::

    python scripts/redox_benchmark_stats.py             # both tables, text
    python scripts/redox_benchmark_stats.py --markdown  # the block in docs/methodology.md
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
STATS_DIR = REPO / "examples" / "DELFIN_Paper_Calcualtions" / "statistics"
OUTLIERS = 5
BOOTSTRAP_RESAMPLES = 2000
BOOTSTRAP_SEED = 0

# (label, csv, [(calc column, exp column), ...] tried in order per row)
GROUND_STATE_SETS = [
    ("QCPAS", "QCPAS/QCPAS.csv", [("E_ox_calc", "E_ox_exp")]),
    ("OROP", "OROP/OROP.csv", [("E_ox_calc", "E_ox_exp"), ("E_red_calc", "E_red_exp")]),
    ("OMROP", "OMROP/OMROP.csv", [("E_red_calc", "E_red_exp")]),
    ("PPRPP (E_red)", "PPRPP/PPRPP.csv", [("E_red_calc", "E_red_exp")]),
]

PPRPP_OTHER_COLUMNS = [
    ("PPRPP E_ox", [("E_ox_calc", "E_ox_exp")]),
    ("PPRPP E_00", [("E_00_calc", "E_00_exp")]),
    ("PPRPP E_red*", [("E_red*_calc", "E_red*_exp")]),
    ("PPRPP E_ox*", [("E_ox*_calc", "E_ox*_exp")]),
]


def _number(text):
    text = (text or "").strip()
    if not text:
        return None
    return float(text.replace(",", "."))


def load_pairs(csv_path, column_pairs):
    """Return (calc, exp) arrays: one point per row, first complete pair wins."""
    calc, exp = [], []
    with open(csv_path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter=";"):
            for calc_col, exp_col in column_pairs:
                c, e = _number(row.get(calc_col)), _number(row.get(exp_col))
                if c is not None and e is not None:
                    calc.append(c)
                    exp.append(e)
                    break
    return np.array(calc, dtype=float), np.array(exp, dtype=float)


def describe(calc, exp, label=None):
    """N, MD, MAE, RMSE, max |error| and R² of calc against exp."""
    name = label or "this set"
    diff = calc - exp
    if diff.size == 0:
        raise ValueError(f"No data available for {name}")
    ss_res = float(np.sum(diff ** 2))
    ss_tot = float(np.sum((exp - np.mean(exp)) ** 2))
    if ss_tot == 0.0:
        raise ValueError(
            f"No data available for {name} to compute R2: "
            f"the experimental values are identical or there is one point "
            f"(N={diff.size})"
        )
    return {
        "N": int(diff.size),
        "MD": float(np.mean(diff)),
        "MAE": float(np.mean(np.abs(diff))),
        "RMSE": math.sqrt(ss_res / diff.size),
        "AMAX": float(np.max(np.abs(diff))),
        "R2": 1.0 - ss_res / ss_tot,
    }


def treat(calc, exp, outliers=OUTLIERS):
    """Drop the *outliers* largest |errors|, subtract the mean offset of the rest."""
    abs_err = np.abs(calc - exp)
    keep = np.ones(abs_err.size, dtype=bool)
    k = min(outliers, max(abs_err.size - 2, 0))
    if k:
        keep[np.argsort(abs_err)[-k:]] = False
    offset = float(np.mean(calc[keep] - exp[keep]))
    return calc[keep] - offset, exp[keep], offset


def bootstrap_mae(abs_errors, resamples=BOOTSTRAP_RESAMPLES, seed=BOOTSTRAP_SEED):
    """Percentile 95 % interval of the mean of *abs_errors*."""
    rng = random.Random(seed)
    values = [float(x) for x in abs_errors]
    n = len(values)
    means = sorted(
        sum(values[int(rng.random() * n)] for _ in range(n)) / n
        for _ in range(resamples)
    )
    return means[int(0.025 * resamples)], means[int(0.975 * resamples) - 1]


def compute():
    """Every statistic the documentation quotes, as one dict."""
    raw, treated, offsets = {}, {}, {}
    pooled_calc, pooled_exp = [], []
    pooled_treated_calc, pooled_treated_exp = [], []
    for label, rel, pairs in GROUND_STATE_SETS:
        calc, exp = load_pairs(STATS_DIR / rel, pairs)
        raw[label] = describe(calc, exp, label)
        t_calc, t_exp, offset = treat(calc, exp)
        treated[label] = describe(t_calc, t_exp, f"{label} (treated)")
        offsets[label] = offset
        pooled_calc.append(calc)
        pooled_exp.append(exp)
        pooled_treated_calc.append(t_calc)
        pooled_treated_exp.append(t_exp)
    all_calc, all_exp = np.concatenate(pooled_calc), np.concatenate(pooled_exp)
    raw["Pooled"] = describe(all_calc, all_exp, "Pooled")
    treated["Pooled"] = describe(
        np.concatenate(pooled_treated_calc), np.concatenate(pooled_treated_exp),
        "Pooled (treated)")
    ci = bootstrap_mae(np.abs(all_calc - all_exp))

    other_raw, other_treated = {}, {}
    for label, pairs in PPRPP_OTHER_COLUMNS:
        calc, exp = load_pairs(STATS_DIR / "PPRPP" / "PPRPP.csv", pairs)
        other_raw[label] = describe(calc, exp, label)
        t_calc, t_exp, _ = treat(calc, exp)
        other_treated[label] = describe(t_calc, t_exp, f"{label} (treated)")
    return {
        "raw": raw,
        "treated": treated,
        "offsets": offsets,
        "pooled_raw_mae_ci95": ci,
        "pprpp_other_raw": other_raw,
        "pprpp_other_treated": other_treated,
    }


def markdown(stats=None):
    """The tables exactly as they stand in docs/methodology.md."""
    s = stats or compute()
    out = [
        "| Set | N raw | MAE raw (V) | MD raw (V) | RMSE raw (V) | max abs. error raw (V) | R² raw "
        "| N treated | offset removed (V) | MAE treated (V) | R² treated |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for label in [name for name, _, _ in GROUND_STATE_SETS] + ["Pooled"]:
        r, t = s["raw"][label], s["treated"][label]
        offset = s["offsets"].get(label)
        offset_txt = f"{offset:+.3f}" if offset is not None else "per set"
        out.append(
            f"| {label} | {r['N']} | {r['MAE']:.3f} | {r['MD']:+.3f} | {r['RMSE']:.3f} | {r['AMAX']:.2f} "
            f"| {r['R2']:.2f} | {t['N']} | {offset_txt} | {t['MAE']:.3f} | {t['R2']:.2f} |"
        )
    lo, hi = s["pooled_raw_mae_ci95"]
    out.append("")
    out.append(
        f"Pooled raw MAE, 95 % bootstrap interval ({BOOTSTRAP_RESAMPLES} resamples, seed {BOOTSTRAP_SEED}): "
        f"{lo:.3f} to {hi:.3f} V."
    )
    out.append("")
    out.append("| PPRPP column | N raw | MAE raw | R² raw | N treated | MAE treated | R² treated |")
    out.append("|---|---|---|---|---|---|---|")
    for label, _ in PPRPP_OTHER_COLUMNS:
        r, t = s["pprpp_other_raw"][label], s["pprpp_other_treated"][label]
        out.append(
            f"| {label} | {r['N']} | {r['MAE']:.3f} | {r['R2']:.2f} | {t['N']} | {t['MAE']:.3f} | {t['R2']:.2f} |"
        )
    return "\n".join(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--markdown", action="store_true", help="print the tables of docs/methodology.md")
    args = parser.parse_args(argv)
    try:
        if args.markdown:
            print(markdown())
            return 0
        s = compute()
    except ValueError as exc:
        print(f"redox_benchmark_stats: {exc}", file=sys.stderr)
        return 1
    for kind in ("raw", "treated"):
        print(f"{kind}:")
        for label, r in s[kind].items():
            print(
                f"  {label:<14} N={r['N']:<4} MD={r['MD']:+.4f} MAE={r['MAE']:.4f} "
                f"RMSE={r['RMSE']:.4f} AMAX={r['AMAX']:.4f} R2={r['R2']:.4f}"
            )
    lo, hi = s["pooled_raw_mae_ci95"]
    print(f"pooled raw MAE 95% bootstrap: {lo:.4f} .. {hi:.4f}")
    for kind in ("pprpp_other_raw", "pprpp_other_treated"):
        print(f"{kind}:")
        for label, r in s[kind].items():
            print(f"  {label:<14} N={r['N']:<4} MAE={r['MAE']:.4f} R2={r['R2']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
