"""Run the land gate itself on this branch, and say what it refuses.

Not a certification: the harness runs the gate outside this cage. This
just answers "would the gate refuse this branch, and for what", which is
the one question a lander must not guess at.

    PYTHONPATH=. python3 scratch/zz_gate_check.py
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve()
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT))

from delfin.agent.swarm import land  # noqa: E402

assert ROOT in Path(land.__file__).resolve().parents, land.__file__

ok, why = land.check(ROOT, "origin/land/w186")
print("gate ok :", ok)
print("gate why:", why or "(no refusal)")
sys.exit(0 if ok else 1)
