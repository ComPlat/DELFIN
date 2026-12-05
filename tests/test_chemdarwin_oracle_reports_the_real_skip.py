"""The seam says SKIPPED for the way the REAL runner actually reports a missing xTB.

Measured on the base (draft #1051): ``XtbOracle`` answered SKIPPED for a runner
that *raised* ``FileNotFoundError`` and for a runner that *returned*
``StepStatus.SKIPPED``, but the shipped ``xtb_sp`` adapter does neither.  Its
guard is ``shutil.which("xtb") is None`` and it returns
``StepResult(FAILED, error="xtb binary not found on PATH")``
(``delfin/tools/adapters/xtb_native.py:217-218``).  Through the seam that came
back FAILED, so ``delfin-agent chemdarwin oracle`` exited 1 on a node with no
xTB -- "every candidate is bad" instead of "this node cannot measure".

These tests run the REAL adapter object (``delfin.tools._registry.get("xtb_sp")``)
and never ask the host what it has installed: PATH is replaced by an empty
directory, so ``shutil.which`` answers None on every machine, with or without
xTB.  That is what makes the assertion the same in CI as on a cluster -- a
skip guarded on whether this host has ``xtb`` would run nowhere and stay green.

The control case at the bottom passes on the base as well as on the branch: it
shows the empty-PATH setup did not turn every measurement into a skip.
"""

from __future__ import annotations

import shutil

import pytest

from delfin.agent.chemdarwin import oracle as ora
from delfin.tools._registry import get as get_adapter
from delfin.tools._types import StepResult, StepStatus


def _geometry(tmp_path):
    geom = tmp_path / "candidate.xyz"
    geom.write_text("3\nwater\nO 0 0 0\nH 0.76 0.59 0\nH 0.76 -0.59 0\n",
                    encoding="utf-8")
    return geom


@pytest.fixture()
def no_xtb_on_path(tmp_path, monkeypatch):
    """A PATH with no xTB in it, on every host and whatever it installed.

    ``shutil.which`` searches PATH and nothing else, so pointing PATH at an
    empty directory makes "xtb is absent" a property of the test rather than of
    the machine.  Returns the directory so a caller can show it is empty.
    """
    empty = tmp_path / "empty-bin"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))
    assert shutil.which("xtb") is None, "the empty PATH still resolves xtb"
    return empty


def test_the_real_adapter_without_the_binary_is_skipped(tmp_path, no_xtb_on_path):
    """No runner injected, no xTB: the seam must answer SKIPPED, not FAILED.

    Fails on the base with ``FAILED ... 'xtb binary not found on PATH'`` -- the
    exact regression this fixes.  It is not a fake: no runner is passed, so
    ``XtbOracle`` resolves the registered ``xtb_sp`` adapter itself and calls
    its real ``execute``.
    """
    oracle = ora.XtbOracle(property_name="homo_lumo_gap_eV")

    result = oracle.measure(tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.SKIPPED, (
        f"the real adapter answered {result.status} ({result.error!r}); a "
        "node without xTB was reported as a bad candidate"
    )
    assert result.skipped is True
    assert result.ok is False
    assert result.value is None, "a skip must not carry a number"


def test_a_real_adapter_result_reporting_a_missing_binary_is_skipped(
        tmp_path, no_xtb_on_path):
    """The adapter's own FAILED "not found on PATH" is re-read as SKIPPED.

    This test is about ``_interpret`` alone, so it injects the real adapter's
    bound ``execute`` as the runner: the StepResult is produced by shipped DELFIN
    code, not by a fake, and the only thing under test is how the seam maps it.

    Fails on the base, where a non-SUCCESS status was folded into FAILED
    regardless of what it said.
    """
    adapter = get_adapter("xtb_sp")
    assert adapter is not None, "the xtb_sp building block must be registered"
    real_execute = type(adapter).execute.__get__(adapter)

    result = ora.XtbOracle(runner=real_execute).measure(
        tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.SKIPPED, (
        f"the adapter said {result.status} ({result.error!r}); the seam must "
        "read 'no binary' as 'nothing to measure with'"
    )
    assert "xtb" in (result.error or "").lower()


def test_a_real_failure_is_still_a_failure_with_an_empty_path(
        tmp_path, no_xtb_on_path):
    """The control: a genuine measurement failure is NOT turned into a skip.

    Passes on the base and on the branch, and is here so the two tests above
    cannot be satisfied by a seam that skips whatever it cannot do.  A geometry
    the adapter refuses for a reason unrelated to the binary stays FAILED.
    """
    def failing_runner(work_dir, *, geometry=None, cores=1, **kwargs):
        return StepResult(
            step_name="xtb_sp", status=StepStatus.FAILED,
            error="xtb single point failed", work_dir=work_dir,
        )

    result = ora.XtbOracle(runner=failing_runner).measure(
        tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.FAILED
    assert result.skipped is False
    assert "not found on PATH" not in (result.error or "")
