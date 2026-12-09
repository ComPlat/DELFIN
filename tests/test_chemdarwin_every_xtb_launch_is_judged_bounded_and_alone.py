"""Every xTB launch of ChemDarwin is judged by the calculation policy, killed
at its wall bound, run in its own directory -- and a machine that cannot
measure stops the run as such.

Each case was measured on the branch before this file (second review of
#1051):

* ``delfin chemdarwin run --oracle xtb_gap --budget N`` started up to N real
  xTB runs that no policy check saw;
* the ``oracle`` verb's 900 s bound only abandoned a waiting thread: with a
  2 s bound and an xtb that sleeps, the call returned after 2.2 s and the
  process was still alive;
* the verb refused only ``calculation and not admit``, so a form the policy
  did not recognise went through, and a geometry path with a space was
  refused as "input a does not exist";
* every candidate ran in one shared directory, so xTB restarted from the
  previous molecule (CC(C)O after CCCO 12.432272 eV, fresh 12.432251 eV);
* without xTB the GA exited 0 with ``stopped: "no_valid_offspring"`` --
  "this machine cannot measure" reported as "the operators ran dry";
* ``top10_mean`` averaged distinct VALUES, 15.5 on onemax L=20 for any arm
  that reached the optimum.

No real xTB is needed: the stand-ins have the adapter's call shape, and the
kill case runs a real process through the real adapter with a fake ``xtb``.
"""
from __future__ import annotations

import io
import json
import os
import stat
import time
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import pytest

from delfin.agent import calc_policy
from delfin.agent import cli as agent_cli
from delfin.agent.chemdarwin import oracle as seam
from delfin.chemdarwin import registry
from delfin.chemdarwin.oracles import XtbGapOracle
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import Candidate, OracleUnavailable
from delfin.cli import main as delfin_main
from delfin.tools._types import StepResult, StepStatus


def _recording_runner(calls: list, value: float = 3.0):
    def runner(work_dir, *, geometry, cores, charge, mult, method, timeout=None):
        calls.append({"work_dir": Path(work_dir), "geometry": Path(geometry),
                      "timeout": timeout})
        return StepResult(step_name="xtb_sp", status=StepStatus.SUCCESS,
                          data={"homo_lumo_gap_eV": value})
    return runner


@pytest.fixture
def xtb_gap_with(monkeypatch):
    """Register ``xtb_gap`` with a recording runner for the run CLI."""
    calls: list = []

    class _Recording(XtbGapOracle):
        def __init__(self, **kwargs):
            super().__init__(runner=_recording_runner(calls), **kwargs)

    monkeypatch.setitem(registry.ORACLES, "xtb_gap", _Recording)
    return calls


def _run(out: Path, budget: int = 3) -> int:
    return delfin_main(["chemdarwin", "run", "--oracle", "xtb_gap",
                        "--budget", str(budget), "--seed", "1", "--out", str(out)])


@pytest.mark.parametrize("verdict", [
    calc_policy.Verdict(calculation=True, admit=False, summary="", reason="no cores"),
    calc_policy.Verdict(calculation=False, admit=True, summary=""),
])
def test_the_run_command_asks_the_policy_before_every_launch(
        tmp_path, monkeypatch, xtb_gap_with, verdict):
    """Fails if a refused -- or unrecognised -- xTB run is launched by
    ``delfin chemdarwin run``; the run stops as "oracle_unavailable", exit 3."""
    monkeypatch.setattr(calc_policy, "judge_command",
                        lambda *a, **k: verdict)
    out = tmp_path / "run"
    assert _run(out) == 3
    assert xtb_gap_with == [], "xTB was launched without an admitting verdict"
    record = json.loads((out / "run.json").read_text())
    assert record["stopped"] == "oracle_unavailable"
    assert record["budget_used"] == 0


def test_an_admitted_run_is_bounded_and_each_candidate_runs_alone(
        tmp_path, monkeypatch, xtb_gap_with):
    """Fails if the wall bound is not handed to the runner (which kills at
    it), or if two candidates share a working directory."""
    monkeypatch.setattr(calc_policy, "judge_command", lambda *a, **k:
                        calc_policy.Verdict(calculation=True, admit=True, summary=""))
    assert _run(tmp_path / "run", budget=3) == 0
    assert len(xtb_gap_with) == 3
    assert {c["timeout"] for c in xtb_gap_with} == {seam.XTB_WALL_LIMIT_S}
    dirs = [c["work_dir"] for c in xtb_gap_with]
    assert len(set(dirs)) == len(dirs), f"candidates shared a directory: {dirs}"
    for c in xtb_gap_with:
        assert c["geometry"].parent == c["work_dir"]


def test_a_machine_without_xtb_stops_the_run_and_writes_nothing(tmp_path,
                                                                monkeypatch):
    """Fails if a node without xTB reports "no valid offspring", spends
    budget, or leaves a geometry behind for a run that never happened."""
    monkeypatch.setenv("PATH", str(tmp_path / "empty-bin"))
    oracle = XtbGapOracle(work_root=tmp_path / "w")
    with pytest.raises(OracleUnavailable):
        oracle.score(Candidate("CCO", ("seed",)))
    assert not (tmp_path / "w").exists()
    out = tmp_path / "run"
    record = Run(RunConfig(seed=1, budget=4, oracle="xtb_gap",
                           seeds=["CCO", "CCCO"], work_root=out)).execute()
    assert record["stopped"] == "oracle_unavailable"
    assert record["budget_used"] == 0


def _agent(argv):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = agent_cli.main(argv)
        except SystemExit as exc:
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


def _h2(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("2\nH2\nH 0 0 0\nH 0 0 0.74\n", encoding="utf-8")
    return path


def test_the_oracle_verb_refuses_a_form_the_policy_did_not_recognise(
        tmp_path, monkeypatch):
    """Fail closed: ``calculation=False`` is not an admission."""
    monkeypatch.setattr(calc_policy, "judge_command", lambda *a, **k:
                        calc_policy.Verdict(calculation=False, admit=True, summary=""))
    code, _out, err = _agent(["chemdarwin", "oracle", str(_h2(tmp_path / "h2.xyz")),
                              "--workspace", str(tmp_path)])
    assert code == 2 and "REFUSED" in err


def test_a_geometry_path_with_a_space_is_judged_as_one_file(tmp_path,
                                                            monkeypatch):
    """The real policy is asked; the path is quoted, so it is one input that
    exists, not "input a does not exist"."""
    calls: list = []
    real = seam.XtbOracle

    class Fake(real):
        def __init__(self, **kwargs):
            super().__init__(runner=_recording_runner(calls, 2.5), **kwargs)

    monkeypatch.setattr(seam, "XtbOracle", Fake)
    geom = _h2(tmp_path / "with space" / "h2.xyz")
    code, out, err = _agent(["chemdarwin", "oracle", str(geom),
                             "--workspace", str(tmp_path)])
    assert code == 0, err
    assert "2.5" in out
    assert calls and calls[0]["timeout"] == seam.XTB_WALL_LIMIT_S


def test_the_wall_bound_kills_xtb(tmp_path, monkeypatch):
    """Through the REAL adapter, with a fake ``xtb`` that records its pid and
    sleeps: the measurement answers FAILED near the bound and the process is
    gone -- not abandoned while it runs on."""
    if seam._default_runner is None:  # pragma: no cover - registry shape
        pytest.skip("no adapter")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    pidfile = tmp_path / "xtb.pid"
    fake = bin_dir / "xtb"
    fake.write_text(f"#!/bin/sh\necho $$ > {pidfile}\nexec sleep 30\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}/usr/bin{os.pathsep}/bin")
    oracle = seam.XtbOracle(timeout_s=2)
    t0 = time.monotonic()
    result = oracle.measure(tmp_path / "w", geometry=_h2(tmp_path / "h2.xyz"))
    took = time.monotonic() - t0
    assert result.status is StepStatus.FAILED, result
    assert took < 10, f"the bound did not hold: {took:.1f} s"
    pid = int(pidfile.read_text())
    deadline = time.monotonic() + 3
    while Path(f"/proc/{pid}").exists() and time.monotonic() < deadline:
        time.sleep(0.05)
    assert not Path(f"/proc/{pid}").exists(), "xtb was still running after its bound"


def test_top10_is_over_distinct_candidates():
    """On onemax L=20 every arm that reached the optimum read 15.5 =
    mean(20..11): distinct VALUES, not candidates. Fails while it does."""
    from delfin.agent.chemdarwin import benchmark
    row = benchmark.run_arm(benchmark.Onemax(length=20),
                            benchmark.RandomMutationStrategy(), budget=200, seed=1)
    assert row.top10_mean is not None and row.top10_mean > 15.5
