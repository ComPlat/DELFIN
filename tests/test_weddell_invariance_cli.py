"""CLI end-to-end: synthetic frames always; golden files skipped when absent."""
import json
import subprocess
import sys

from pathlib import Path

import pytest

WORKDIR = Path(__file__).resolve().parents[1]
GOLDEN = WORKDIR / "tests" / "fixtures" / "weddell_cod"


def _cli(frames_dir, out_dir):
    env = dict({"PYTHONPATH": str(WORKDIR)})
    env.pop("WEDDELL2_INVARIANT", None)
    cmd = [sys.executable, "-m", "delfin.weddell.bench.invariance",
    "--frames", str(frames_dir), "--transforms", "permutation,rotation,translation,reflection",
    "--workers", "4", "--limit", "2", "--out", str(out_dir)]
    cp = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=600)
    assert cp.returncode == 0, cp.stderr[-500:]
    return json.loads((out_dir / "invariance.json").read_text())


def test_cli_synthetic(tmp_path):
    fd = tmp_path / "frames"
    fd.mkdir()
    rows = ["9", "synthetic",
            "C 0.0 0.0 0.0", "C 1.9 0.0 0.0", "O 2.4 1.1 0.0",
                                 "H 0.0 1.1 0.0", "H -1.1 0.0 0.0", "H 2.4 -1.1 0.0",
            "H 1.9 0.0 1.1", "H 2.4 1.1 1.1", "H 2.9 1.1 -1.1"]
    (fd / "ethanol.xyz").write_text("\n".join(rows) + "\n")
    out = _cli(fd, tmp_path / "out")
    assert "runs" in out and "per_detector" in out


def test_cli_golden_files(tmp_path):
    if not GOLDEN.exists():
        pytest.skip("golden frames not on disk")
    out = _cli(GOLDEN, tmp_path / "gout")
    assert out["runs"], "golden run produced no rows"
