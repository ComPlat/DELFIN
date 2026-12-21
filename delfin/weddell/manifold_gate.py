"""manifold_gate.py — STRUCTURAL enforcement of the whole-manifold, three-axis eye
(user 2026-07-04, stated three times: "you have always measured over the whole manifold, not
only the first structure"; "how else would you see whether all isomers are built, all Polya
counts and so on, all in good quality — HARDEN, your eye must look at the whole manifold"; "you
also need the group-theoretic view and the view of the whole, not only quality").

The eye must ALWAYS judge the WHOLE MANIFOLD across ALL THREE axes — never frame0 alone,
never one axis alone:

  (1) WHOLE-MANIFOLD COVERAGE   — the best-VALID frame is chosen by scanning EVERY frame
      (not frame0); the product (frame0) is reported SEPARATELY, never confused with it.
  (2) GROUP-THEORETIC COMPLETENESS — MolBar-distinct isomers BUILT vs Polya THEORY, and
      whether the crystal isomer is built ANYWHERE in the manifold (topo_correct_frame).
  (3) QUALITY — bonds, angles, polyhedron, realism (RMSD LAST, per quality_gate).

Mirrors quality_gate.py: ``assert_manifold_intact()`` runs on import and CRASHES if the
whole-manifold scan is ever reduced to frame0, or if a verdict drops any axis. So this
discipline is FIX — it cannot be silently forgotten in a future edit.
"""
from __future__ import annotations

# --- the keys every whole-manifold verdict MUST carry, grouped by axis ----------------
WHOLE_MANIFOLD_AXIS = ("n_frames", "frame0_rmsd", "best_valid_rmsd",
                       "topo_correct_frame", "rmsd_best_raw")
GROUP_THEORETIC_AXIS = ("n_isomers_built", "n_isomers_theory")
QUALITY_AXIS = ("frame0_realism", "bond_dev", "angle_dev", "poly_match")
REQUIRED_AXES = WHOLE_MANIFOLD_AXIS + GROUP_THEORETIC_AXIS + QUALITY_AXIS


def broken_cut_inclusive() -> bool:
    """A9 (30.09.2026, DELFIN_EYE_BROKEN_CUT_INCLUSIVE, default 0).  eye.py's convention is
    broken iff g >= 3.0 (n_broken_frames, broken_frac, the validity set of the isomer / MolBar /
    pucker axes: reals < 3.0).  best_valid_over_manifold excluded only g > 3.0 and eye.manifold()
    counted broken as g > 3.0, so a frame at exactly 3.000 was a valid best frame and a broken frame
    at once.  With the switch every place uses g >= cut; off, byte-identical."""
    import os
    return os.environ.get("DELFIN_EYE_BROKEN_CUT_INCLUSIVE", "0") == "1"


def best_valid_over_manifold(rmsds, reals, is_topo_ok, realism_cut: float = 3.0):
    """THE single whole-manifold frame selector.  Scans EVERY frame (sorted by RMSD) and
    returns the index of the min-RMSD frame that is BOTH realistic (realism <= cut) AND
    topology-correct (``is_topo_ok(k)`` True).  Returns None if no frame qualifies (a real
    construction gap — the crystal isomer is built NOWHERE).  Pure / deterministic.

    Keeping the scan in ONE function is what makes the discipline enforceable: the import
    self-test proves this visits frames beyond frame0, so a future edit that silently
    biases the eye to the product frame cannot pass.  ``is_topo_ok`` is a callback so the
    caller can lazily compute (and cap) expensive MolBar barcodes."""
    order = sorted(range(len(rmsds)), key=lambda i: rmsds[i])
    _incl = broken_cut_inclusive()       # A9: g == cut is broken, as everywhere else in eye.py
    for k in order:
        if reals[k] > realism_cut or (_incl and reals[k] >= realism_cut):
            continue
        if is_topo_ok(k):
            return k
    return None


def assert_verdict_complete(row: dict) -> None:
    """Every non-error validate row MUST carry all three axes.  Raises if an axis key was
    dropped — i.e. if someone reduces the eye to quality-only or coverage-only."""
    if str(row.get("status", "")).startswith("err"):
        return
    missing = [k for k in REQUIRED_AXES if k not in row]
    if missing:
        raise AssertionError(
            "manifold_gate: verdict dropped axis key(s) %r — the eye MUST always report "
            "WHOLE-MANIFOLD + GROUP-THEORETIC + QUALITY together, never one axis alone." % missing)


def assert_manifold_intact() -> None:
    """Import-time self-test (mirrors quality_gate.assert_gate_intact).  Proves the eye
    still judges the WHOLE manifold across all three axes; crashes the import otherwise."""
    # (1) WHOLE-MANIFOLD: frame0 is the WORST + wrong-topology; the crystal-correct frame is
    #     the min-RMSD frame at the END.  A frame0-biased scan would return 0 and fail here.
    rmsds = [2.5, 1.9, 1.2, 0.4]
    reals = [0.0, 0.0, 0.0, 0.0]
    topo_ok = {3}
    k = best_valid_over_manifold(rmsds, reals, lambda i: i in topo_ok)
    assert k == 3, ("manifold_gate REGRESSED: whole-manifold scan returned %r, expected 3 "
                    "(the eye collapsed toward frame0 / stopped scanning all frames)." % k)

    # (2) QUALITY-before-RMSD: an unrealistic min-RMSD frame must be REJECTED, not chosen.
    k2 = best_valid_over_manifold([0.10, 0.50], [9.0, 0.0], lambda i: True)
    assert k2 == 1, "manifold_gate: an unrealistic min-RMSD frame must not win (quality gates RMSD)."

    # (3) real construction gap: no realistic+topo-correct frame anywhere -> None (an ALARM),
    #     never a silent frame0 fallback.
    k3 = best_valid_over_manifold([0.2, 0.3], [0.0, 0.0], lambda i: False)
    assert k3 is None, "manifold_gate: a manifold with NO valid frame must report None (ALARM), not frame0."

    # (4) THREE-AXIS contract: a quality-only verdict must be caught.
    try:
        assert_verdict_complete({"bond_dev": 0.1, "angle_dev": 2.0, "poly_match": True,
                                 "frame0_realism": 0.1})   # missing whole-manifold + group axes
        raise RuntimeError("manifold_gate: assert_verdict_complete failed to catch a single-axis verdict.")
    except AssertionError:
        pass

    # (5) a full three-axis verdict must PASS the contract.
    ok = {k: None for k in REQUIRED_AXES}
    assert_verdict_complete(ok)   # must not raise


# enforce on import — the loop's whole-manifold discipline is now FIX
assert_manifold_intact()
