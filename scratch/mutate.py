"""Mutation harness for compaction_report.py.

Applies one textual mutant at a time to delfin/agent/compaction_report.py
(restoring the original after each), runs the new test file, and records
whether the suite killed it (any failure) or survived.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "delfin" / "agent" / "compaction_report.py"
TEST = "tests/test_compaction_survival_report.py"

MUTANTS = [
    ("share_arithmetic_inverted",
     "\"share\": n_lost / total",
     "\"share\": total / n_lost"),
    ("share_denominator_off_by_one",
     "\"share\": n_lost / total",
     "\"share\": n_lost / (total + 1)"),
    ("share_numerator_zeroed",
     "\"share\": n_lost / total",
     "\"share\": 0.0 if n_lost else 1.0"),
    ("pool_takes_last_record_not_sum",
     "                machine[c][0] += max(0, nl)",
     "                machine[c][0] = max(0, nl)"),
    ("wilson_upper_lower_swapped",
     "    lo, hi = wilson_interval(int(n_lost), int(total))",
     "    hi, lo = wilson_interval(int(n_lost), int(total))"),
    ("keep_list_drops_lost_from_total",
     "                keep[c][1] += max(0, kept) + max(0, nl)",
     "                keep[c][1] += max(0, kept)"),
    ("per_hour_inverted",
     "            (pm[\"compactions\"] / hours) if hours > 0 else None)",
     "            (hours / pm[\"compactions\"]) if hours > 0 else None)"),
    ("per_hour_hours_not_ms",
     "            (pm[\"compactions\"] / hours) if hours > 0 else None)",
     "            (pm[\"compactions\"] / (hours * 1000)) if hours > 0 else None)"),
    ("overflow_always_false",
     "    if t.startswith(\"context_overflow\"):\n        return True",
     "    if t.startswith(\"context_overflow\"):\n        return False"),
    ("ratio_uses_raw_tokens",
     "        ratio = (tb / window) if (tb is not None and window) else None",
     "        ratio = (tb / window) if (tb is not None and window) else 0.0"),
    ("ratio_inverted",
     "        ratio = (tb / window) if (tb is not None and window) else None",
     "        ratio = (window / tb) if (tb and window) else None"),
    ("lost_count_reads_zero",
     "                nl = e.get(\"n_lost\")",
     "                nl = 0"),
    ("window_ignores_cap",
     "            out[m] = int(capped_window(raw)) if raw > 0 else None",
     "            out[m] = int(raw) if raw > 0 else None"),
    ("floor_flag_never_set",
     "                    if nl >= 5:",
     "                    if nl > 99:"),
    ("model_label_not_sanitised",
     "            m = _label(raw_model) if raw_model else label",
     "            m = (raw_model or label)"),
]


def run_suite() -> tuple[int, str]:
    r = subprocess.run(
        [sys.executable, "-m", "pytest", TEST, "-q", "-p", "no:cacheprovider",
         "--timeout=180", "-x"],
        cwd=str(ROOT), capture_output=True, text=True, timeout=300)
    return r.returncode, (r.stdout + r.stderr)[-400:]


def main() -> int:
    original = TARGET.read_text(encoding="utf-8")
    survivors = []
    try:
        for name, old, new in MUTANTS:
            if old not in original:
                print(f"SKIP {name}: pattern not found")
                continue
            mutated = original.replace(old, new, 1)
            if mutated == original:
                print(f"SKIP {name}: replacement changed nothing")
                continue
            TARGET.write_text(mutated, encoding="utf-8")
            rc, tail = run_suite()
            status = "KILLED" if rc != 0 else "SURVIVED"
            print(f"{status} {name} rc={rc}")
            if rc == 0:
                survivors.append(name)
                print("   tail:", tail.splitlines()[-1] if tail else "")
    finally:
        TARGET.write_text(original, encoding="utf-8")
    print(f"mutants={len(MUTANTS)} survivors={len(survivors)}: {survivors}")
    return 1 if survivors else 0


if __name__ == "__main__":
    raise SystemExit(main())
