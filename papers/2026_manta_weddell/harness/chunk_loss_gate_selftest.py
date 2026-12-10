#!/usr/bin/env python
"""SELF-TEST: does it refuse `--compare` when eye chunks have died? (#84)

THE GAP this test closes.  `_arm_row_skew` compares the two arms AGAINST EACH
OTHER.  If the same three chunks die in BOTH arms, the skew is exactly ZERO --
the gate said "ok", and the verdict computed on a silently shortened population.
`build_lost` is a HARD veto term; it then fired on systems that did build and
were only never scored.

⚠️ SYMMETRIC LOSS IS LESS VISIBLE THAN ASYMMETRIC, NOT HARMLESS.
   That is exactly why the skew alone is not enough as a criterion, and exactly
   why case 3 below is the real test.

FOUR CASES
   1  both arms clean (0 lost chunks)           -> ok
   2  ONE arm loses chunks                      -> REFUSED
   3  BOTH arms lose the SAME NUMBER of chunks  -> REFUSED  <- the core
      (skew zero, row counts identical -- the old gate said ok)
   4  stamp without the key (run before 27 Aug.) -> ok, NOT retroactively
      suspected.  Ignorance is no proof.

⚠️ THE REAL FUNCTION FROM loop.py IS CALLED, not a rebuilt one.  A rebuilt gate
   tests itself.  For that, real stamp and rows files are created under ONE
   throwaway prefix and removed afterwards -- existing results are NEVER touched.

Usage:  python harness/chunk_loss_gate_selftest.py
"""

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
import os
import sys
from pathlib import Path

H = _paper_path("MANTA2/harness", workspace=True)
RES = Path(_paper_path("MANTA2/results", workspace=True))
sys.path.insert(0, H)

os.environ.setdefault("LOOP_SELFTEST", "1")

try:
    import importlib.util
    _spec = importlib.util.spec_from_file_location("_loopmod", os.path.join(H, "loop.py"))
    _loop = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_loop)
except SystemExit:
    print("loop.py exits on import -- test not possible")
    raise
except Exception as exc:                                   # pragma: no cover
    print("Import of loop.py failed: %s" % exc)
    sys.exit(2)

PRE = "ZZselbsttest_chunkverlust"
ARME = (PRE + "_off", PRE + "_on")


def _lege_an(label, n_zeilen, chunks_failed):
    """One arm: rows file with n rows, stamp with (or without) the loss count."""
    # ⚠️ `manifold_gate` MUST be set.  The gate counts as "valid" exactly the rows
    #    with `manifold_gate is not None` (loop.py:3153).  Without that field, 500
    #    rows are ZERO rows to the gate -- it reported `empty_arm` then, and the
    #    test would have checked its own dummy instead of the gate.  The first
    #    version of this script failed on exactly that.
    zeilen = [{"refcode": "SYS%04d" % i, "n_frames": 3, "n_isomers_built": 1,
               "manifold_gate": 1.0}
              for i in range(n_zeilen)]
    (RES / ("rows_%s.json" % label)).write_text(json.dumps(zeilen))
    stempel = {"eye_version": "selbsttest"}
    if chunks_failed is not None:
        stempel["eye_chunks"] = 8
        stempel["eye_chunks_failed"] = chunks_failed
        stempel["eye_systems_lost"] = chunks_failed * 100
    (RES / ("eyever_%s.json" % label)).write_text(json.dumps(stempel))


def _raeum_auf():
    for label in ARME:
        for muster in ("rows_%s.json", "eyever_%s.json", "axis_%s.json",
                       "build_%s.json"):
            p = RES / (muster % label)
            if p.exists():
                try:
                    p.unlink()
                except Exception:
                    pass


def _fall(name, a_failed, b_failed, n_a=500, n_b=500, erwartet_ok=True):
    _lege_an(ARME[0], n_a, a_failed)
    _lege_an(ARME[1], n_b, b_failed)
    d = _loop._arm_row_skew(ARME[0], ARME[1])
    got = bool(d.get("ok"))
    gut = (got == erwartet_ok)
    print("  %-52s ok=%-5s erwartet=%-5s  %s"
          % (name, got, erwartet_ok, "OK" if gut else "FAILED"))
    if not gut:
        print("     %s" % {k: d.get(k) for k in
                           ("n_gated_base", "n_gated_cand", "skew", "skewed",
                            "chunk_loss", "chunks_failed_base",
                            "chunks_failed_cand", "empty_arm",
                            "scope_comparable")})
    return gut


def main() -> int:
    print("Gate: _arm_row_skew from %s" % os.path.join(H, "loop.py"))
    print()
    alles = True
    try:
        alles &= _fall("1  beide Arme sauber", 0, 0, erwartet_ok=True)
        alles &= _fall("2  EIN Arm verliert Chunks", 3, 0, erwartet_ok=False)
        # ---- THE CORE: same row count, same losses, skew ZERO ----------------
        alles &= _fall("3  BEIDE Arme verlieren gleich viel (Schieflage 0)",
                      3, 3, n_a=500, n_b=500, erwartet_ok=False)
        alles &= _fall("4  Stempel ohne Schluessel (Lauf vor 27.08.)",
                      None, None, erwartet_ok=True)
    finally:
        _raeum_auf()

    print()
    print("SELF-TEST %s" % ("4/4 PASSED" if alles else "FAILED"))
    print()
    print("⚠️ Case 3 is the reason for this test: the row counts are")
    print("   IDENTICAL (500 against 500), the skew is exactly zero, and the")
    print("   old gate would have said 'ok' -- on a population missing the same")
    print("   300 systems in both arms.")
    return 0 if alles else 1


if __name__ == "__main__":
    raise SystemExit(main())
