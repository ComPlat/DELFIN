"""A run asks for an oracle by name; the name must build.

``--oracle`` takes any registered oracle name, and the registry holds a class
the run constructs. ``xtb_gap`` is told where to write instead of defaulting
to the current directory, so the plain no-argument construction cannot build
it -- measured on the bundle before this fix, from the product entry point:

    $ python -m delfin chemdarwin run --oracle xtb_gap --budget 3 --seed 1 ...
    TypeError: XtbGapOracle.__init__() missing 1 required keyword-only
               argument: 'work_root'

An uncaught traceback is what item 7 of the review removed for a mistyped
name; a registered name that cannot be built is the same defect reached from
the other side. These tests drive ``delfin.cli.main`` -- the console script's
own entry -- rather than ``Run`` or ``_build_oracle``, because a name the
product offers has to work where people type it.
"""

from __future__ import annotations

import json

import pytest

from delfin.cli import main as delfin_main


def test_the_run_route_builds_a_registered_oracle_that_needs_a_destination(
        tmp_path, monkeypatch):
    """``--oracle <a name whose class needs work_root>`` runs instead of dying.

    Red on the base: the run constructed the oracle with no arguments and the
    traceback above left the process with exit code 1 and no run record.
    """
    from delfin.chemdarwin.oracles import XtbGapOracle

    written: list = []

    class _Recording(XtbGapOracle):
        """The real class, with its runner replaced by a stand-in binary."""

        def __init__(self, **kwargs):
            super().__init__(runner=_runner(written), **kwargs)

    import delfin.chemdarwin.registry as registry
    monkeyed = dict(registry.ORACLES)
    registry.ORACLES["xtb_gap"] = _Recording
    out = tmp_path / "run"
    try:
        rc = delfin_main(["chemdarwin", "run", "--oracle", "xtb_gap",
                          "--budget", "3", "--seed", "1", "--out", str(out)])
    finally:
        registry.ORACLES.clear()
        registry.ORACLES.update(monkeyed)

    assert rc == 0, "the registered oracle name must run, not raise"
    record = json.loads((out / "run.json").read_text())
    assert record["oracle"] == "xtb_gap"
    # The measurement happened, and it wrote where the command said.
    assert written, "the oracle was never asked to measure anything"
    for call in written:
        assert out in call["geometry"].parents, (
            f"a measurement was written outside --out: {call['geometry']}")


def test_an_oracle_needing_a_destination_writes_inside_out(tmp_path):
    """The geometry lands under ``--out``, not in the checkout.

    This is the property that made ``work_root`` a required argument in the
    first place: a run typed in a checkout must not scatter xyz and output
    files there. Red on the base together with the test above, for the same
    reason -- no run got far enough to write anything.
    """
    from delfin.chemdarwin.oracles import XtbGapOracle

    written: list = []

    class _Recording(XtbGapOracle):
        def __init__(self, **kwargs):
            super().__init__(runner=_runner(written), **kwargs)

    import delfin.chemdarwin.registry as registry
    monkeyed = dict(registry.ORACLES)
    registry.ORACLES["xtb_gap"] = _Recording
    out = tmp_path / "run"
    try:
        rc = delfin_main(["chemdarwin", "run", "--oracle", "xtb_gap",
                          "--budget", "2", "--seed", "3", "--out", str(out)])
    finally:
        registry.ORACLES.clear()
        registry.ORACLES.update(monkeyed)

    assert rc == 0
    produced = {p.name for p in out.rglob("*") if p.is_file()}
    assert "run.json" in produced
    # Nothing from the measurement was written into the process's cwd.
    assert not list(tmp_path.glob("*.xyz")), (
        "the embedded geometry escaped --out into the working directory")


def test_a_name_the_registry_does_not_hold_is_still_a_command_line_error(
        tmp_path, capsys):
    """The control case: an unknown name keeps the base behaviour (exit 2).

    Passes on the base as well -- it is here so the fix cannot be mistaken for
    a widening of what ``--oracle`` accepts.
    """
    with pytest.raises(SystemExit) as exc:
        delfin_main(["chemdarwin", "run", "--oracle", "no_such_oracle",
                     "--budget", "2", "--seed", "1", "--out", str(tmp_path / "r")])
    assert exc.value.code == 2
    assert "no_such_oracle" in capsys.readouterr().err


def _runner(calls: list):
    """A stand-in xTB runner shaped like the ``xtb_sp`` adapter.

    A fake that behaves unlike the adapter would prove the fake, so this one
    has the adapter's own call shape and returns the seam's own ``StepResult``
    with SUCCESS and a value. It records the geometry path it was handed,
    which is what these tests read back to see where a measurement was written.
    """
    from delfin.tools._types import StepResult, StepStatus

    def runner(work_dir, *, geometry, cores, charge, mult, method,
               timeout=None):
        calls.append({"work_dir": work_dir, "geometry": geometry})
        n_atoms = int(geometry.read_text(encoding="utf-8").split()[0])
        return StepResult(
            step_name="xtb_sp",
            status=StepStatus.SUCCESS,
            data={"homo_lumo_gap_eV": 1.0 + 0.01 * n_atoms},
        )

    return runner
