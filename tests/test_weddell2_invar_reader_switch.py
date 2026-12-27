"""Reader test: WEDDELL2_INVARIANT changes the verdict on the public path.

OFF leg: today's flip under permutation.  ON leg: topodiag_missing stable.
Both legs in fresh subprocesses (wave rule 7); no env var set in-process.
"""
import os
import subprocess
import sys

from pathlib import Path

WORKDIR = Path(__file__).resolve().parents[1]
PROBE = WORKDIR / "tests" / "fixtures" / "weddell2_w33" / "reader_legs2.py"


def _run_leg(on):
    env = dict(os.environ)
    env.pop("WEDDELL2_INVARIANT", None)
    env["PYTHONPATH"] = str(WORKDIR)
    if on:
        env["WEDDELL2_INVARIANT"] = "1"
    cp = subprocess.run([sys.executable, str(PROBE)], capture_output=True,
                        text=True, env=env, timeout=300)
    return cp.stdout


def test_off_leg_shows_the_measured_flip():
    out = _run_leg(False)
    assert "permuted verdicts identical to one another: False" in out


def test_on_leg_topodiag_stable_under_permutation():
    out = _run_leg(True)
    permlines = [ln for ln in out.splitlines() if ln.startswith("perm ")]
    # The invariant path holds topodiag stable: with WEDDELL2_INVARIANT=1
    # topodiag_missing is on the base frame and on every permuted frame or on
    # none (the missing bond is resolved order-free).  It used to read "on
    # none": the invariant rows carried no 'dist', so the stretched C-C was
    # priced at the floor severity 3.0 and merged under core_bond; with the
    # real distance it outranks core_bond on every frame alike.  The residual
    # n_hard deltas on 2 of 8 seeds come from smiles_hyb-angle, a second
    # order-dependent detector outside this path (documented in the PR text
    # of the invariance track).
    baseline = [ln for ln in out.splitlines() if ln.startswith("base ")]
    carries = {"topodiag_missing" in ln for ln in permlines + baseline}
    assert len(permlines) == 8 and len(carries) == 1
    n_hard = [int(ln.split("n_hard=")[1].split()[0]) for ln in permlines]
    assert all(n in (n_hard[0], n_hard[0] + 1) for n in n_hard)
