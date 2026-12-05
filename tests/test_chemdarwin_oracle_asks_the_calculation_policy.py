"""The xTB launch behind ``chemdarwin oracle`` passes the calculation policy.

Measured on the base: ``_run_chemdarwin_subcommand`` built an ``XtbOracle``
and called ``measure`` straight away. That is a real xTB single point, and
``calc_policy._parse_run`` recognised only the bare ``xtb`` form and a closed
set of ``delfin <subcommand>`` forms -- so a model-driven bash turn running
``delfin-agent chemdarwin oracle big.xyz`` started a calculation that the
setup, charge/spin and resource checks never saw.

The contract now: before measuring, the handler asks
``calc_policy.judge_command`` about the xTB invocation it is about to make,
and refuses unless the verdict admits it. The test drives the refusal through
``delfin.agent.cli.main``, because that is the entry point a model's bash turn
reaches.

Machine-independent in the sense that matters: no xTB is required for the
refusal, and the admitted case uses a FAKE runner, so neither branch depends
on what this host has installed. The refusal is asserted on its own exit code
and message, which is what a script reads.
"""

from __future__ import annotations

import io
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import pytest

from delfin.agent import calc_policy
from delfin.agent import cli as agent_cli


def _agent(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = agent_cli.main(argv)
        except SystemExit as exc:
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


def _geometry(tmp_path: Path) -> Path:
    path = tmp_path / "c.xyz"
    path.write_text("1\nH\nH 0 0 0\n", encoding="utf-8")
    return path


def test_the_policy_is_asked_before_x_tb_is_started(tmp_path, monkeypatch):
    """The handler consults ``judge_command`` and refuses a refused verdict.

    Fails on the base: ``judge_command`` was never called from this path, so
    the recording list stays empty -- the assertion names that directly.
    """
    asked: list = []

    def refusing(segments, cwd, segment_allowed, **kwargs):
        asked.append({"segments": list(segments), "cwd": str(cwd)})
        return calc_policy.Verdict(
            calculation=True, admit=False,
            reason="the policy refused this one (test)")

    monkeypatch.setattr(calc_policy, "judge_command", refusing)

    code, out, err = _agent(["chemdarwin", "oracle", str(_geometry(tmp_path)),
                             "--workspace", str(tmp_path)])

    assert asked, (
        "the xTB launch never asked the calculation policy; the handler ran "
        "measure directly")
    # The segment it asks about is an xtb invocation, which is what the
    # policy can judge.
    assert any("xtb" in seg for seg in asked[0]["segments"]), asked
    assert code != 0, f"a refused calculation exited {code}: out={out!r}"
    assert "refused" in err.lower(), (
        f"the refusal must carry the policy's reason; stderr={err!r}")


def test_an_admitted_calculation_still_measures(tmp_path, monkeypatch):
    """The control: an admitting verdict does not block the measurement.

    Passes on the base as well (which never asked at all) and on the branch,
    so the refusal above is about the verdict and not about the verb.
    """
    def admitting(segments, cwd, segment_allowed, **kwargs):
        return calc_policy.Verdict(calculation=True, admit=True,
                                   summary="admitted (test)")

    monkeypatch.setattr(calc_policy, "judge_command", admitting)

    from delfin.agent.chemdarwin import oracle as seam
    from delfin.tools._types import StepResult, StepStatus

    def fake_runner(work_dir, *, geometry, cores, charge, mult, method,
                    timeout=None):
        return StepResult(step_name="xtb_sp", status=StepStatus.SUCCESS,
                          data={"homo_lumo_gap_eV": 2.5})

    real = seam.XtbOracle

    class Fake(real):
        # The runner goes in through the constructor, as a caller passes one:
        # overriding _resolve_runner left measure()'s "is xtb on PATH" check
        # live, so this control failed on every host without xTB.
        def __init__(self, **kwargs):
            super().__init__(runner=fake_runner, **kwargs)

    monkeypatch.setattr(seam, "XtbOracle", Fake)

    code, out, err = _agent(["chemdarwin", "oracle", str(_geometry(tmp_path)),
                             "--workspace", str(tmp_path)])

    assert code == 0, f"an admitted run exited {code}: out={out!r} err={err!r}"
    assert "2.5" in out, f"the measured value is not reported: {out!r}"


def test_a_geometry_outside_the_workspace_is_not_refused_as_missing(
        tmp_path, monkeypatch):
    """The judged input is the real file, not a name resolved under workspace.

    Measured while fixing this: the first version judged ``xtb water.xyz``
    with the workspace as its cwd, so a geometry anywhere else answered
    "input does not exist" or "could not be read" -- the policy's message
    replaced the seam's, which is the defect the policy was added to remove.
    Fails on that version; passes when the absolute path and the geometry's
    own directory are judged.
    """
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    geom = elsewhere / "water.xyz"
    geom.write_text("3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n",
                    encoding="utf-8")
    workspace = tmp_path / "ws"
    workspace.mkdir()

    seen: list = []

    def recording(segments, cwd, segment_allowed, **kwargs):
        seen.append({"segments": list(segments), "cwd": str(cwd)})
        return calc_policy.Verdict(calculation=True, admit=False,
                                   reason="refused for this test")

    monkeypatch.setattr(calc_policy, "judge_command", recording)

    code, out, err = _agent(["chemdarwin", "oracle", str(geom),
                             "--workspace", str(workspace)])

    assert seen, "the policy was never asked"
    judged = seen[0]["segments"][0]
    assert str(geom.resolve()) in judged, (
        f"the judged segment does not carry the real path: {judged!r}")
    assert "could not be read" not in err, (
        f"the policy could not see the geometry: {err!r}")
    assert judged.startswith("timeout "), (
        f"a local run on a login node needs a wall-time bound: {judged!r}")
    assert code != 0
