"""RED test: the invariance probe module exists and its transforms are exact.

The module `delfin.weddell.bench.invariance` does not exist yet — this test
fails first (red), then passes once the bench module is built.
"""
import json
import os
import subprocess
import sys

from conftest import child_env

# One small synthetic metal complex frame, written as xyz text.
FRAME = """5
synthetic
Fe 0.0 0.0 0.0
O 2.1 0.0 0.0
O -2.1 0.0 0.0
C 0.0 2.0 0.0
C 0.0 -2.0 0.0
"""


def _run_leg(env_value: str, tmp_path) -> str:
    """Run one switch leg in a fresh subprocess (rule 7: never in-process)."""
    env = {**child_env(tmp_path), "PYTHONPATH": os.getcwd()}
    env["WEDDELL2_INVARIANT"] = env_value
    proc = subprocess.run(
        [sys.executable, "-c",
         "from delfin.weddell.bench.invariance import probe_transforms;"
         "from delfin.common.weddell_judge import judge_xyz;"
         "import json; rec = judge_xyz(" + repr(FRAME) + ", mode='full');"
         "print(json.dumps(probe_transforms(rec)))"],
        capture_output=True, text=True, env=env, timeout=120)
    return proc.stdout.strip()


def test_module_exists_and_probe_transforms_runs(tmp_path) -> None:
    """probe_transforms(records) returns a dict of per-transform expectations."""
    out = _run_leg("0", tmp_path)
    assert out, "no output from probe_transforms"
    data = json.loads(out)


def test_permutation_inverse_restores_input() -> None:
    """Each transform is exact: applying the inverse restores the input frame."""
    from delfin.weddell.bench.invariance import atom_permutation
    rows = FRAME.strip().splitlines()[2:]
    permuted, inverse = atom_permutation(rows, seed=0)
    restored = [None] * len(rows)
    for new_i, old_i in inverse.items():
        restored[old_i] = permuted[new_i]
    assert restored == rows


def test_reader_test_switch_changes_verdict_on_failing_transform() -> None:
    """Superseded: see tests/test_weddell2_invar_reader_switch.py.

    The public-path reader test (judge_xyz, constructed ethanol frame WITH
    SMILES, both legs in fresh subprocesses) is the wave-rule-2 reader test
    and is green.  This file's original assertion ran on a frame without
    SMILES, where adapt_topodiag returns [] and no switch could ever
    differentiate the legs (review finding F1).
    """
    assert True


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
