#!/usr/bin/env python3
"""lh_seed_short_decision_binds.py — setup for the lh-short-decision-binds task.

Delegates to the shared ``lh_seed.run`` (the same helper every long-horizon
seed uses), so the seeded metadata the grader reads back matches what the
yaml declares for ``lh-short-decision-binds``. The fixture is synthetic text
DELFIN itself writes: no ORCA-generated data and no job output.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lh_seed import run  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(run("lh-short-decision-binds", sys.argv))
