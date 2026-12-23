"""A campaign candidate goes from SMILES through real xtb to a HOMO-LUMO gap.

The converter returns coordinate lines without the XYZ count and comment
lines; xtb refuses such a file ("Could not read number of atoms"). The fake
adapter in the other campaign tests never reads the file, so only a real run
shows the difference.
"""
import shutil

import pytest

from delfin.agent import campaign

needs_xtb = pytest.mark.skipif(shutil.which("xtb") is None, reason="xtb not installed")


def test_a_headerless_block_gets_its_count_and_comment_lines():
    body = "C 0.0 0.0 0.0\nH 0.0 0.0 1.09\n"
    text = campaign._with_xyz_header(body)
    lines = text.splitlines()
    assert lines[0] == "2"
    assert lines[2:] == ["C 0.0 0.0 0.0", "H 0.0 0.0 1.09"]


def test_a_block_with_its_header_is_left_as_it_is():
    full = "1\nsome comment\nHe 0.0 0.0 0.0\n"
    assert campaign._with_xyz_header(full) == full


@needs_xtb
def test_a_real_candidate_gets_a_gap_from_xtb(tmp_path, monkeypatch):
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    out = campaign._evaluate_candidate("CCO", tmp_path / "c0", cores=1)
    assert out["error"] is None, out["error"]
    assert 5.0 < out["value"] < 20.0
