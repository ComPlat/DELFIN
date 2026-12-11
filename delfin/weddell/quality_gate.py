#!/usr/bin/env python3
"""quality_gate.py — THE quality verdict + never-worse comparator for Weddell.  HARD-CODED so it
can NEVER regress to RMSD again.

WHY THIS EXISTS: main silently got WORSE for a long time because we measured/gated quality with
RMSD — the WORST metric (a point-cloud distance after optimal permutation; it is BLIND to
topology/connectivity).  Every "never-worse on RMSD" change was free to regress the real quality
(topology, coordination polyhedron, bonds) as long as the point cloud stayed close.  Classic
Goodhart: the metric became the target and stopped measuring quality — and the RMSD-based eye
could not SEE the regression.

THE FIX IS STRUCTURAL, NOT A MEMORY RULE: the ONLY way to compare two builds is `is_better()`,
which ranks by the WHOLE BATTERY — Tier-1 gates (topology ∧ polyhedron ∧ no-clash ∧ no-torn),
then Tier-2 (bond/angle/realism), and **RMSD ONLY as the very last tie-breaker**.  RMSD can NEVER
make a Tier-1-worse build "win".  A self-test (`assert_gate_intact`) runs on import and encodes the
exact Goodhart failure mode; if anyone ever rewires this to RMSD-primary, the import raises.
"""
from __future__ import annotations


def verdict(topology_ok, polyhedron_ok, no_clash, no_torn,
            bond_dev=None, angle_dev=None, realism=None, rmsd=None):
    """Build one build's quality verdict.  `quality_key` is the sort key — RMSD is DELIBERATELY not
    in it (it is a separate tie-breaker field), so quality can never be traded for RMSD."""
    tier1 = bool(topology_ok and polyhedron_ok and no_clash and no_torn)
    # higher key = better.  Tier-1 dominates; then lower bond/angle/realism deviation is better.
    quality_key = (
        1 if tier1 else 0,
        1 if topology_ok else 0,
        1 if polyhedron_ok else 0,
        -(bond_dev if bond_dev is not None else 9.0),
        -(angle_dev if angle_dev is not None else 99.0),
        -(realism if realism is not None else 99.0),
    )
    return {"tier1": tier1, "topology_ok": bool(topology_ok), "polyhedron_ok": bool(polyhedron_ok),
            "no_clash": bool(no_clash), "no_torn": bool(no_torn),
            "bond_dev": bond_dev, "angle_dev": angle_dev, "realism": realism,
            "rmsd": rmsd,  # <-- TIE-BREAKER ONLY. Never a primary quality signal.
            "quality_key": quality_key}


def is_better(a, b) -> bool:
    """True iff verdict `a` is BETTER-OR-EQUAL to `b` by QUALITY (the whole battery).
    RMSD is consulted ONLY when the full quality key is identical — it can never overturn a
    topology/polyhedron/clash/bond/angle difference.  This is the single never-worse comparator;
    the loop's never-worse gate and the winner-per-class selection both go through here."""
    ka, kb = a["quality_key"], b["quality_key"]
    if ka != kb:
        return ka > kb
    ra = a.get("rmsd"); rb = b.get("rmsd")
    return (ra if ra is not None else 9.0) <= (rb if rb is not None else 9.0)


def assert_gate_intact():
    """THE Goodhart failure mode, hard-asserted: a topology-WRONG build that is RMSD-CLOSE (0.3 A)
    must LOSE to a topology-CORRECT build that is RMSD-FAR (2.0 A).  If this ever fails, the gate
    has regressed to RMSD-primary — exactly what silently broke main — so we raise on import."""
    wrong_but_rmsd_close = verdict(topology_ok=False, polyhedron_ok=False, no_clash=True,
                                   no_torn=True, bond_dev=0.05, angle_dev=2.0, realism=0.1, rmsd=0.30)
    right_but_rmsd_far = verdict(topology_ok=True, polyhedron_ok=True, no_clash=True,
                                 no_torn=True, bond_dev=0.10, angle_dev=5.0, realism=0.5, rmsd=2.00)
    if not is_better(right_but_rmsd_far, wrong_but_rmsd_close):
        raise AssertionError("QUALITY GATE BROKEN: an RMSD-close but topology-WRONG build won — "
                             "the gate has regressed to RMSD-primary (this is what broke main).")
    if is_better(wrong_but_rmsd_close, right_but_rmsd_far):
        raise AssertionError("QUALITY GATE BROKEN: topology-wrong build deemed better-or-equal.")
    # and: among two Tier-1-EQUAL builds, RMSD may break the tie (that is its ONLY allowed role)
    a = verdict(True, True, True, True, 0.1, 5.0, 0.5, 1.0)
    b = verdict(True, True, True, True, 0.1, 5.0, 0.5, 2.0)
    if not is_better(a, b) or is_better(b, a):
        raise AssertionError("QUALITY GATE BROKEN: RMSD tie-break among equal-quality frames failed.")


# ENFORCED ON IMPORT — any regression to RMSD-primary raises here, loudly, everywhere Weddell loads.
assert_gate_intact()


if __name__ == "__main__":
    assert_gate_intact()
    print("quality_gate: intact — Tier-1 (topology∧polyhedron∧no-clash∧no-torn) > Tier-2 > RMSD(tiebreaker only).")
    print("RMSD can NEVER outrank topology/quality. main can never silently regress on RMSD again.")
