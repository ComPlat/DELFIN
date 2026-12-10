#!/usr/bin/env python3
"""null_gate_terms.py -- the never-worse gate of the loop on the MANTA null run (two identical builds of
the champion, null6k_a / null6k_b, read by the same WEDDELL version: RV_null6k_a / RV_null6k_b).

Calls harness/loop.py per_system_never_worse (the function behind --compare) in both directions and
prints every blocking term with its size (lists -> length, bools -> 0/1). Only aggregates are written.

usage: null_gate_terms.py BASE_LABEL CAND_LABEL OUT.json
"""
import io
import json
import sys
from contextlib import redirect_stdout
from pathlib import Path

H = Path.home() / "agent_workspace/MANTA2/harness"
sys.path.insert(0, str(H))
import loop  # noqa: E402

TAILS = ("_lost", "_regressed", "_increased", "_failed", "_blind")
EXTRA = ("battery_blind", "realism_pillar_failed", "isomers_unverifiable", "realism_unverifiable",
         "poly_became_unassessable", "build_unscored", "nondeterministic_seen", "axis_confound",
         "eye_mismatch", "build_lost", "good_regressions", "quality_agg_regressed")


def _gate_term_size(v):
    if isinstance(v, bool):
        return int(v)
    if isinstance(v, int):
        return v
    if isinstance(v, (list, tuple, set, dict)):
        return len(v)
    return None


def _gate_terms(nw):
    out = {}
    for k, v in sorted(nw.items()):
        if k.endswith("_refs"):
            continue
        if k.endswith(TAILS) or k in EXTRA:
            c = _gate_term_size(v)
            if c is not None:
                out[k] = c
    return out


def _one_direction(a, b):
    buf = io.StringIO()
    with redirect_stdout(buf):
        nw = loop.per_system_never_worse(a, b)
    t = _gate_terms(nw)
    return {"base": a, "cand": b, "n": nw.get("n"),
            "never_worse_ok": nw.get("never_worse_ok"), "never_worse_ok_strict": nw.get("never_worse_ok_strict"),
            "topology_floor_ok": nw.get("topology_floor_ok"),
            "netto_bilanz": nw.get("netto_bilanz"),
            "n_terms": len(t), "nonzero_terms": {k: c for k, c in t.items() if c},
            "all_terms": t,
            "other_keys": sorted(k for k in nw if k not in t and not k.endswith("_refs")),
            "scalars": {k: nw.get(k) for k in ("roundtrip_axis_measured", "n_intersection", "build_lost_timeout_n",
                                               "build_lost_hard_n", "n_good_regressions", "n_severe_regression")}}


a, b, out = sys.argv[1], sys.argv[2], sys.argv[3]
res = {"forward": _one_direction(a, b), "reverse": _one_direction(b, a)}
json.dump(res, open(out, "w"), indent=1, default=str)
for d in ("forward", "reverse"):
    r = res[d]
    print(d, r["base"], "->", r["cand"], "n", r["n"], "never_worse_ok", r["never_worse_ok"],
          "strict", r["never_worse_ok_strict"], r["scalars"], "terms", r["n_terms"], "nonzero", r["nonzero_terms"])
