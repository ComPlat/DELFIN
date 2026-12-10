#!/usr/bin/env python3
"""dk_check_fairload.py -- does the draft's data/fair_heldout.load_distinct accept a (merged) distinkt json? (26.11.2026)

    dk_check_fairload.py DISTINKT.json ROWS.json      prints the state ("ok" / "stale ..." / "pending") and the count"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path.home() / "draft_SMILES2xyz/data"))
import fair_heldout as FH  # noqa: E402

d, state = FH.load_distinct(sys.argv[1], sys.argv[2])
print(f"{Path(sys.argv[1]).name}: state {state}; systems {0 if d is None else len(d)}; "
      f"capped {0 if d is None else sum(1 for v in d.values() if v[1])}; "
      f"sum n_clean_distinct {0 if d is None else sum(v[0] for v in d.values())}")
sys.exit(0 if state == "ok" else 1)
