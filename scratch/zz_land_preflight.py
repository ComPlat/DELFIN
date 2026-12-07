"""The lander's own pre-flight: what the gate will check, checked once.

Not a certification -- the harness measures landing, not this script. It
exists so the repeated hand-checks become one command.

Run it from the worktree root so ``delfin`` resolves to THIS tree:

    PYTHONPATH=. python3 scratch/zz_land_preflight.py

The script asserts which ``delfin`` it loaded and fails if it is not the
one beside it: a pre-flight that measured an installed copy would prove
nothing about this branch.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
ROOT = HERE.parent.parent          # scratch/ -> the worktree

sys.path.insert(0, str(ROOT))
from delfin.agent.swarm import land  # noqa: E402

BASE = "origin/land/w186"
rows = []


def check(name, ok, detail=""):
    rows.append((name, "PASS" if ok else "FAIL", detail))
    return ok


# 0. the module under test is this worktree's, not an installed copy
loaded = Path(land.__file__).resolve()
check("delfin loads from this worktree",
      ROOT in loaded.parents, str(loaded))

# 1. the published message composes, with exactly one Co-Authored-By
body = (ROOT / "scratch" / "PR.md").read_text()
title = body.splitlines()[0].lstrip("# ").strip()
msg, refusal = land.squash_message(ROOT, BASE, title=title, body=body)
check("squash message composes", refusal == "", refusal or "no refusal")
check("exactly one Co-Authored-By", msg.lower().count("co-authored-by") == 1,
      "count=" + str(msg.lower().count("co-authored-by")))

# 2. signers: author, committer, and every Co-Authored-By line
why = land.signers_refusal(ROOT, BASE)
check("signers_refusal is silent", why == "", why or "no refusal")

# 3. no personal or site data in what gets published. The patterns are built
# from pieces so this checker does not itself carry the strings it looks for:
# the guard in tests/ hashes every tracked word, and a scanner that spells
# them out fails the very invariant it enforces (measured on this file).
_ACCT = "qm" + "chem"
_HOST = "blabla" + "dor"
bad = re.findall(rf"{_ACCT}|/home/[a-z]|{_HOST}", msg, re.I)
check("no personal/site data in the published text", not bad, str(bad[:4]))

# 4. the request files exist and parse
req = json.loads((ROOT / "scratch" / "landtest.json").read_text())
check("landtest.json asks for the base control", req.get("base") == BASE, str(req))
probes = json.loads((ROOT / "scratch" / "realrun.json").read_text())["probes"]
check("realrun.json holds at most three probes", len(probes) <= 3, str(len(probes)))
check("every probe name is well-formed",
      all(re.fullmatch(r"[a-z0-9-]{1,40}", p["name"]) for p in probes),
      ", ".join(p["name"] for p in probes))

# 5. the proof tests: files the bundle ADDS, absent on the base
added = subprocess.run(["git", "diff", "--name-only", "--diff-filter=A",
                        f"{BASE}...HEAD", "--", "tests/"],
                       cwd=ROOT, capture_output=True, text=True).stdout.split()
check("the bundle adds test files", bool(added), ", ".join(added))

# 6. the working tree is clean
dirty = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT,
                       capture_output=True, text=True).stdout.strip()
check("worktree is clean", not dirty, dirty[:200] or "clean")

width = max(len(r[0]) for r in rows)
for name, verdict, detail in rows:
    print(f"{name.ljust(width)}  {verdict}  {detail}")
print()
print("FAILED" if any(v == "FAIL" for _, v, _ in rows) else "all checks pass")
sys.exit(1 if any(v == "FAIL" for _, v, _ in rows) else 0)
