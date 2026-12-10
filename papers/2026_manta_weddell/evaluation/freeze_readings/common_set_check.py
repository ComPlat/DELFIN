#!/usr/bin/env python3
"""common_set_check.py -- which readings make the common set of the fair comparison 12 528 or 12 530 (23.11.2026).

    common_set_check.py INPUTS.yaml PRIVATE_DIR OUT.json [tool=rowsfile ...]

Runs the draft's own data/fair_heldout.analysis_stage1_fair with the inputs file INPUTS.yaml, the private root
replaced by PRIVATE_DIR (digest caches and fair_sets.json go there, never into the real fair_cache), and stops
right after the subsets are formed (the bootstrap is not run, nothing is written into the draft).  tool=rowsfile
forces a tool's rows file (reading 'main', provisional).  Writes the subset lists to OUT.json (refcodes only)."""
import json
import os
import sys

DRAFT = os.path.expanduser("~/draft_SMILES2xyz/data")
sys.path.insert(0, DRAFT)
import fair_heldout as FH  # noqa: E402
import paper_inputs as PI  # noqa: E402


class SubsetsFormed(Exception):
    pass


class SetOnlyNumbers:
    def __init__(self):
        self.d = {}

    def drop_prefix(self, p):
        pass

    def put(self, key, value, *a, **k):
        self.d[key] = value


def halt_before_bootstrap(*a, **k):
    raise SubsetsFormed()


def main(argv):
    if len(argv) < 4:
        print(__doc__); return 2
    inp, priv, out = argv[1:4]
    force = dict(x.split("=", 1) for x in argv[4:])
    cfg = PI.load_paper_inputs(inp)
    cfg["roots"]["private"] = priv
    os.makedirs(os.path.join(priv, "fair_cache"), exist_ok=True)
    orig = FH.rows_choice

    def rows_choice(results, label, provisional_ok, partial=None):
        for t, p in force.items():
            if cfg["stage1_fair"]["tools"][t]["label"] == label:
                return p, "main"
        return orig(results, label, provisional_ok, partial)

    FH.rows_choice = rows_choice
    FH.PB.compare_tools = halt_before_bootstrap
    N = SetOnlyNumbers()
    try:
        FH.analysis_stage1_fair(cfg, N, type("T", (), {})(), lambda *a, **k: None, priv)
    except SubsetsFormed:
        pass
    sets = json.load(open(os.path.join(priv, "fair_cache", "fair_sets.json")))
    json.dump(sets, open(out, "w"), sort_keys=True)
    print({k: v for k, v in N.d.items() if k.startswith("si.fair.status.") and k.endswith(".reading")})
    print("common", len(sets["common"]), "common_strict", len(sets["common_strict"]),
          "unread_any", N.d.get("si.fair.n_unread_any"), "formula", N.d.get("si.fair.n_formula_mismatch"))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
