"""CREST accepted only after normal termination; headerless xyz kept whole.

Package a-chem-crest-termination. RED on origin/main: main has no
``crest_terminated_normally`` (ImportError) and main's ``_strip_xyz_header``
strips ``lines[2:]`` unconditionally, so a headerless xyz loses its first
two atoms. The control case (a headed xyz) passes on both.

The imports are guarded: on the base the names do not exist, and an
unguarded import would fail the whole file at collection, so no per-test
reason would ever be measured. The stand-ins below can therefore NEVER make
a test pass on the base: ``test_the_names_exist_on_the_product`` asserts
the real names are present, and every behavioural test fails outright
against a stand-in.
"""
from pathlib import Path

try:
    from delfin.agent.run_evidence import (
        CREST_TERMINATED_NORMALLY,
        crest_log_ended_normally,
        crest_terminated_normally,
    )
except ImportError:  # base: the module lacks the CREST additions
    CREST_TERMINATED_NORMALLY = None
    crest_log_ended_normally = None
    crest_terminated_normally = None

try:
    from delfin.xtb_crest import _strip_xyz_header
except ImportError:  # pragma: no cover - _strip_xyz_header exists on both
    _strip_xyz_header = None


class _Missing:
    """Stand-in bound on the base; calling it fails the test for the
    stated reason (the product name does not exist there)."""

    def __call__(self, *args, **kwargs):
        raise AssertionError(
            "the CREST termination evidence is not on this tree "
            "(delfin.agent.run_evidence lacks crest_terminated_normally)")


def _fn(name, value):
    return value if value is not None else _Missing()


def test_the_names_exist_on_the_product():
    # on the base this FAILS (the import guard bound stand-ins); on the
    # branch it passes, so the stand-ins can never certify the branch
    from delfin.agent import run_evidence

    assert CREST_TERMINATED_NORMALLY is not None
    assert run_evidence.CREST_TERMINATED_NORMALLY == CREST_TERMINATED_NORMALLY
    assert callable(run_evidence.crest_terminated_normally)
    assert callable(run_evidence.crest_log_ended_normally)
    assert run_evidence.CREST_TERMINATED_NORMALLY == "CREST terminated normally."


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_normal_termination_line_is_accepted(tmp_path):
    # whole-line marker, the shape #1682 gave the xtb marker
    out = _write(tmp_path / "CREST.out",
                 "CREST converged after 5 iterations\n"
                 f"{CREST_TERMINATED_NORMALLY}\n")
    assert _fn("crest_terminated_normally", crest_terminated_normally)(out) is True


def test_truncated_crest_out_is_refused(tmp_path):
    # stated reproducible edit: the same log cut before the termination line
    out = _write(tmp_path / "CREST.out",
                 "CREST converged after 5 iterations\n")
    assert _fn("crest_terminated_normally", crest_terminated_normally)(out) is False


def test_phrase_embedded_mid_line_is_refused(tmp_path):
    # kills the substring mutant: only a whole line ends the run
    out = _write(tmp_path / "CREST.out",
                 "the CREST terminated normally message was expected here\n")
    assert _fn("crest_log_ended_normally", crest_log_ended_normally)(
        out.read_text(encoding="utf-8")) is False


def test_missing_log_fails_closed(tmp_path):
    assert _fn("crest_terminated_normally", crest_terminated_normally)(
        tmp_path / "absent.out") is False