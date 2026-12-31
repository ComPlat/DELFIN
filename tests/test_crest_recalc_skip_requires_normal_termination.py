"""The recalc skip in ``run_crest_workflow`` fires only on a normal end.

Package a-chem-crest-termination. RED on origin/main: main's skip condition
is ``_recalc_on() and crest_best.exists() and crest_out.exists()`` — no
termination check — so a truncated CREST.out is accepted as a result to
reuse (test_recalc_skip_refuses_a_truncated_crest_out) and the marker is
not needed at all (test_normal_end_without_marker_reruns_crest). Both drive
the product function ``delfin.xtb_crest.run_crest_workflow`` with the tool
dispatcher stood in, so the decision the skip branch makes is what is
measured, not a helper called directly.
"""
from __future__ import annotations

from pathlib import Path

from delfin import xtb_crest

_CREST_NORMAL_END = "CREST terminated normally"


class _CrestStandIn:
    """Stands in for the tool dispatcher: no real CREST is run."""

    def __init__(self):
        self.crest_calls = 0

    def find_tool_executable(self, name):
        return f"/stand-in/{name}"

    def run_tool(self, name, args, *, check=False, env=None, cwd=None,
                 stdout=None, stderr=None, **kwargs):
        assert name == "crest"
        self.crest_calls += 1
        stdout.write("stand-in crest\n")  # NO termination marker
        return 0


def _seed_finished_run(work: Path, log_text: str) -> None:
    """A finished CREST run the recalc skip may or may not accept."""
    work.mkdir(parents=True, exist_ok=True)
    (work / "crest_best.xyz").write_text(
        "3\nseeded\nO 0 0 0\nH 0.9 0 0\nH -0.9 0 0\n", encoding="utf-8")
    (work / "CREST.out").write_text(log_text, encoding="utf-8")


def _run_workflow(tmp_path: Path, monkeypatch) -> Path:
    monkeypatch.setattr(xtb_crest, "find_tool_executable",
                        _CrestStandIn().find_tool_executable)
    monkeypatch.setattr(xtb_crest, "run_tool",
                        _CrestStandIn().run_tool)
    monkeypatch.setenv("DELFIN_RECALC", "1")
    source = tmp_path / "start.txt"
    source.write_text("3\nmol\nO 0 0 0\nH 0.9 0 0\nH -0.9 0 0\n",
                      encoding="utf-8")
    xtb_crest.run_crest_workflow(1, "water", 0, 1, str(source), "CREST")
    return tmp_path / "CREST" / "CREST.out"


def test_recalc_skip_refuses_a_truncated_crest_out(tmp_path, monkeypatch):
    """RED on main: the log is cut before the termination line, so the
    skip must NOT fire — CREST runs again."""
    _seed_finished_run(tmp_path / "CREST",
                       "CREST converged after 5 iterations\n")
    log = _run_workflow(tmp_path, monkeypatch)
    # the stand-in re-ran CREST: the truncated run was not accepted
    assert "stand-in crest" in log.read_text(), (
        "a truncated CREST.out was accepted as a finished result on recalc"
    )


def test_normal_end_is_kept_on_recalc(tmp_path, monkeypatch):
    """Control: a normal end is accepted — the skip fires, CREST does not
    run again."""
    _seed_finished_run(tmp_path / "CREST",
                       "CREST converged after 5 iterations\n"
                       f"{_CREST_NORMAL_END}\n")
    log = _run_workflow(tmp_path, monkeypatch)
    assert "stand-in crest" not in log.read_text(), (
        "a normally terminated CREST.out must be kept on recalc"
    )


def test_negated_skip_condition_reruns_crest(tmp_path, monkeypatch):
    """Kills ``negate_condition`` on the skip line in either direction:
    with a truncated log the skip must not fire, with a normal end it
    must — the branch decision itself is asserted both ways."""
    work = tmp_path / "CREST"
    _seed_finished_run(work, "CREST converged after 5 iterations\n")
    log = _run_workflow(tmp_path, monkeypatch)
    truncated_behaviour = "stand-in crest" in log.read_text()
    assert truncated_behaviour is True, (
        "the skip fired on a truncated log — the termination check was "
        "negated or dropped"
    )
    _seed_finished_run(work, "CREST converged after 5 iterations\n"
                       f"{_CREST_NORMAL_END}\n")
    log2 = _run_workflow(tmp_path, monkeypatch)
    assert "stand-in crest" not in log2.read_text(), (
        "the skip did not fire on a normal end — the condition was negated"
    )
