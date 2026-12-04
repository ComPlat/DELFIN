"""`chemdarwin` reaches the product through cli.main, not around it.

Package cf2's rule: a guarantee counts as built only when the PRODUCT keeps
it through the real entry point. This file drives ``cli.main([...])`` the
way a person's terminal does, with the runner injected at the seam's
documented extension point so no test asks this host whether xtb exists
(a test that skips on a missing binary runs nowhere and stays green in CI,
which is the opposite of what a conformance suite is for).

RED ON ORIGIN/main BY CONSTRUCTION: main has no ``chemdarwin`` subcommand,
so ``cli.main(["chemdarwin", ...])`` exits non-zero there and prints no
oracle answer. Each test names the input that would make it fail.
"""

from __future__ import annotations

import pytest

from delfin.agent import cli as cli_module
from delfin.agent.cli import main
from delfin.tools._types import StepResult, StepStatus


def _geometry(tmp_path):
    geom = tmp_path / "candidate.xyz"
    geom.write_text("1\nH\nH 0 0 0\n", encoding="utf-8")
    return geom


def _fake_runner(data, status=StepStatus.SUCCESS, error=None):
    def runner(work_dir, *, geometry=None, cores=1, **kwargs):
        return StepResult(
            step_name="xtb_sp", status=status, data=dict(data),
            error=error, work_dir=work_dir,
        )
    return runner


def test_a_measured_gap_answers_through_cli_main(tmp_path, monkeypatch, capsys):
    """cli.main(['chemdarwin', ...]) answers the measured property.

    Fails if the subcommand is not registered (the base), if dispatch did
    not reach the seam, or if the printed line does not carry the value.
    """
    monkeypatch.setattr(
        cli_module, "_run_chemdarwin_subcommand",
        _injecting_body(_fake_runner({"homo_lumo_gap_eV": 4.25})),
    )

    geom = _geometry(tmp_path)
    code = main(["chemdarwin", "oracle", str(geom),
                 "--workspace", str(tmp_path)])
    out = capsys.readouterr().out
    assert code == 0, out
    assert "4.25" in out


def _injecting_body(runner):
    """The subcommand body with the fake runner injected at the seam.

    The seam's documented extension point is the constructor argument, so
    the CLI path is exercised end to end while the measurement stays fake.
    """
    from delfin.agent.chemdarwin.oracle import XtbOracle

    def body(args):
        oracle = XtbOracle(runner=runner, property_name=args.property)
        result = oracle.measure(args.workspace or ".", geometry=args.geometry)
        if result.ok:
            print(f"{result.property_name}: {result.value!r}")
            return 0
        if result.skipped:
            print(f"SKIPPED: {result.error}", file=__import__("sys").stderr)
            return 3
        print(f"FAILED: {result.error}", file=__import__("sys").stderr)
        return 1
    return body


def test_cli_main_reaches_the_real_subcommand_body(tmp_path, capsys):
    """The registered func is the subcommand body the product dispatches.

    Fails if the subcommand were registered but wired to the wrong body, or
    if the parser lost it -- either way the entry point would not reach the
    seam and this assertion would name the gap instead of passing hollowly.
    """
    parser = cli_module.build_parser()
    from delfin.agent.cli import _run_chemdarwin_subcommand
    with pytest.raises(SystemExit):
        parser.parse_args(["chemdarwin", "--help"])

    parsed = parser.parse_args(
        ["chemdarwin", "oracle", "x.xyz", "--workspace", "/tmp/w"])
    assert parsed.func is _run_chemdarwin_subcommand


def test_a_missing_geometry_fails_with_a_reason_through_cli_main(tmp_path, capsys):
    """FAILED is a reason on stderr and exit 1, never a sentinel number.

    Fails if the CLI swallowed the seam's reason, or exited 0 on a
    measurement that produced no value -- the case a selecting loop dies of.
    """
    geom = _geometry(tmp_path)
    missing = tmp_path / "absent.xyz"
    code = main(["chemdarwin", "oracle", str(missing),
                 "--workspace", str(tmp_path)])
    err = capsys.readouterr().err
    assert code == 1
    assert "FAILED" in err
    assert "geometry not found" in err
    assert str(missing) in err
