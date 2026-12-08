"""Compare the deny list's decision on one spelling matrix, base vs bundle.

Reads policy.py from whichever tree is named as argv[1] (the tree's own
delfin/ package), applies every pattern to each command with re.search the
way the gate does, and prints one line per command.

Module-level measurement only, for the lander's prediction: not a test.
"""
from __future__ import annotations

import importlib.util
import re
import sys
from pathlib import Path

TREE = Path(sys.argv[1]).resolve()
spec = importlib.util.spec_from_file_location(
    "policy_under_test", TREE / "delfin/agent/swarm/policy.py")
mod = importlib.util.module_from_spec(spec)
sys.modules["policy_under_test"] = mod
spec.loader.exec_module(mod)

pats = mod.COMMON_DENY_PATTERNS
CASES = [
    "git -C . clone https://x/y a",          # evasive clone
    "git --no-pager clone https://x/y a",    # evasive clone
    "git clone https://x/y a",               # plain clone
    "git worktree add ../w",                 # plain worktree
    "git init --bare b.git",                 # bare init
    'grep -rn "git clone" docs/',            # a MENTION, must stay allowed
    "git status",                            # harmless
]

print(f"tree={TREE}")
print(f"n_common_patterns={len(pats)}")
for cmd in CASES:
    hits = [p for p in pats if re.search(p, cmd, re.IGNORECASE)]
    print(f"{'REFUSED' if hits else 'allowed'}  {cmd!r}  patterns={len(hits)}")
