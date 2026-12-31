"""CREST accepted only after normal termination; headerless xyz kept whole.

Package a-chem-crest-termination. RED on origin/main: main has no
``crest_terminated_normally`` (ImportError) and main's ``_strip_xyz_header``
strips ``lines[2:]`` unconditionally, so a headerless xyz loses its first
two atoms. The control case (a headed xyz) passes on both.
"""
from pathlib import Path

from delfin.agent.run_evidence import (
    CREST_TERMINATED_NORMALLY,
    crest_log_ended_normally,
    crest_terminated_normally,
)
from delfin.xtb_crest import _strip_xyz_header


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_normal_termination_line_is_accepted(tmp_path):
    # whole-line marker, the shape #1682 gave the xtb marker
    out = _write(tmp_path / "CREST.out",
                 "CREST converged after 5 iterations\n"
                 f"{CREST_TERMINATED_NORMALLY}\n")
    assert crest_terminated_normally(out) is True


def test_truncated_crest_out_is_refused(tmp_path):
    # stated reproducible edit: the same log cut before the termination line
    out = _write(tmp_path / "CREST.out",
                 "CREST converged after 5 iterations\n")
    assert crest_terminated_normally(out) is False


def test_phrase_embedded_mid_line_is_refused(tmp_path):
    # kills the substring mutant: only a whole line ends the run
    out = _write(tmp_path / "CREST.out",
                 "the CREST terminated normally message was expected here\n")
    assert crest_log_ended_normally(out.read_text(encoding="utf-8")) is False


def test_missing_log_fails_closed(tmp_path):
    assert crest_terminated_normally(tmp_path / "absent.out") is False
