#!/usr/bin/env python3
"""add_curated.py KEY ENTRY.json -- append (or replace) one entry of data/curated_numbers.json of the draft by
text insertion before the final brace, leaving every other byte of the file unchanged (24.11.2026)."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import json
import sys

P = _paper_path("draft_SMILES2xyz/data/curated_numbers.json")
key, ent = sys.argv[1], json.load(open(sys.argv[2]))
txt = open(P).read()
if key in json.loads(txt):
    sys.exit(f"{key} already present; edit by hand")
body = txt.rstrip()
assert body.endswith("}")
new = body[:-1].rstrip() + ",\n\n " + json.dumps(key) + ": " + json.dumps(ent, ensure_ascii=False) + "\n}\n"
json.loads(new)
open(P, "w").write(new)
print("added", key)
