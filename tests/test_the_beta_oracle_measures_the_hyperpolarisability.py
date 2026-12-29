"""The beta oracle: a measured hyperpolarisability, or a reason.

Every test here but the last uses a FAKE runner, so what they say is the
same on a laptop, on CI and on this host: they pin the mapping from the
workflow's answer onto the GA's contract, which is where a search loop gets
silently poisoned. The last one is the anchor -- the real chain, on the
molecules whose beta is in the literature -- and it skips with a reason
where the binaries are not installed.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.chemdarwin.oracles import BetaHrsOracle, OracleFailure
from delfin.chemdarwin.types import Candidate

BENZENE = "c1ccccc1"
PNA = "Nc1ccc([N+](=O)[O-])cc1"
DANS = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"


def _points(*, static=0.5, dynamic=42.0, wavelength=1063.9999478333314,
            drop=()):
    """Response points shaped like the workflow's own."""
    static_point = {"energy_ev": 0.0, "wavelength_nm": float("inf"),
                    "is_static": True, "beta_hrs_au": 1.0,
                    "beta_hrs_esu_30": static}
    dynamic_point = {"energy_ev": 1.165, "wavelength_nm": wavelength,
                     "is_static": False, "beta_hrs_au": 2.0,
                     "beta_hrs_esu_30": dynamic}
    for key in drop:
        dynamic_point.pop(key, None)
    return [static_point, dynamic_point]


def _runner(recorded, *, points=None, raises=None):
    def run(entry, **kwargs):
        recorded.append({"entry": entry, **kwargs})
        if raises is not None:
            raise raises
        return SimpleNamespace(
            response_points=_points() if points is None else points)
    return run


def test_work_root_is_required(tmp_path):
    """The reason it is required: a default would write into the checkout."""
    with pytest.raises(ValueError, match="work_root is required"):
        BetaHrsOracle(work_root=None)


def test_the_requested_wavelength_is_what_comes_back(tmp_path):
    recorded: list = []
    oracle = BetaHrsOracle(work_root=tmp_path, runner=_runner(recorded))
    assert oracle.score(Candidate(PNA, ("seed",))) == pytest.approx(42.0)
    assert len(recorded) == 1
    assert recorded[0]["wavelengths_nm"] == [1064.0]
    assert recorded[0]["engine"] == "std2"
    assert recorded[0]["preopt"] == "xtb"
    # One thread by default: the response is nondeterministic above one.
    assert recorded[0]["cores"] == 1


def test_the_static_limit_is_its_own_request(tmp_path):
    """`wavelength_nm=None` asks for the zero-frequency point.

    The static beta is the one a comparison across wavelengths needs, and it
    is a different number -- 0.5 against 42.0 in this fake, 75 against 232 on
    the real stilbene -- so asking for it must select it, not the first point
    that happens to be there.
    """
    recorded: list = []
    oracle = BetaHrsOracle(work_root=tmp_path, wavelength_nm=None,
                           runner=_runner(recorded))
    assert oracle.score(Candidate(PNA, ("seed",))) == pytest.approx(0.5)
    assert recorded[0]["wavelengths_nm"] == []


def test_a_wavelength_the_response_did_not_produce_is_a_failure(tmp_path):
    """Not a zero, and not the nearest point: a failure naming what came."""
    oracle = BetaHrsOracle(work_root=tmp_path, wavelength_nm=800.0,
                           runner=_runner([]))
    with pytest.raises(OracleFailure) as caught:
        oracle.score(Candidate(PNA, ("seed",)))
    assert "800.0 nm" in str(caught.value)
    assert "1063.9999" in str(caught.value), (
        "the reason must say what the response did produce")


def test_a_point_without_the_property_is_a_failure_not_a_zero(tmp_path):
    """The defect that would quietly select the broken candidate.

    A loop that reads a missing key as 0.0 scores "the measurement did not
    answer" as "beta is zero" -- survivable for a maximiser, fatal for a
    minimiser, and in both cases a lie in the archive.
    """
    oracle = BetaHrsOracle(
        work_root=tmp_path,
        runner=_runner([], points=_points(drop=("beta_hrs_esu_30",))))
    with pytest.raises(OracleFailure) as caught:
        oracle.score(Candidate(PNA, ("seed",)))
    assert "beta_hrs_esu_30" in str(caught.value)


def test_a_response_that_produced_nothing_is_a_failure(tmp_path):
    oracle = BetaHrsOracle(work_root=tmp_path, runner=_runner([], points=[]))
    with pytest.raises(OracleFailure, match="no points at all"):
        oracle.score(Candidate(PNA, ("seed",)))


def test_a_raising_workflow_is_a_failure_with_its_reason(tmp_path):
    """The real one of these: std2 found no CSFs in the window."""
    oracle = BetaHrsOracle(
        work_root=tmp_path,
        runner=_runner([], raises=RuntimeError(
            "std2 found no CSFs in the requested response window")))
    with pytest.raises(OracleFailure, match="no CSFs"):
        oracle.score(Candidate(PNA, ("seed",)))


def test_a_missing_binary_is_unavailable_not_a_bad_candidate(tmp_path):
    """SKIPPED, never FAILED: the candidate is not what went wrong.

    Folding this into a failure is how a search on a node without the
    chemistry stack silently starts penalising every molecule it sees.
    """
    from delfin.chemdarwin.oracles import OracleUnavailable

    oracle = BetaHrsOracle(
        work_root=tmp_path,
        runner=_runner([], raises=FileNotFoundError("xtb4stda")))
    with pytest.raises(OracleUnavailable):
        oracle.score(Candidate(PNA, ("seed",)))


def test_something_that_is_not_a_molecule_never_reaches_the_binaries(tmp_path):
    recorded: list = []
    oracle = BetaHrsOracle(work_root=tmp_path, runner=_runner(recorded))
    with pytest.raises(OracleFailure, match="not a molecule"):
        oracle.score(Candidate("not a molecule at all", ("seed",)))
    assert recorded == [], "a non-molecule was handed to the workflow"


def test_the_calculation_policy_can_refuse_a_run(tmp_path):
    """The gate the CLI fills with the policy, and what it records.

    A refusal is `OracleUnavailable` -- no measurement happened -- and the
    decision is kept per molecule, so the evidence record can say whether a
    policy admitted the run or was never asked.
    """
    from delfin.chemdarwin.oracles import OracleUnavailable

    recorded: list = []
    oracle = BetaHrsOracle(work_root=tmp_path, runner=_runner(recorded),
                           gate=lambda geometry, work_dir: "over the budget")
    with pytest.raises(OracleUnavailable, match="over the budget"):
        oracle.score(Candidate(PNA, ("seed",)))
    assert recorded == [], "the policy refused and the run happened anyway"
    decision = next(iter(oracle.policy_decisions.values()))
    assert decision["admitted"] is False
    assert "over the budget" in decision["reason"]


def test_an_admitted_run_says_so_and_a_run_with_no_policy_says_nothing(
        tmp_path):
    recorded: list = []
    admitted = BetaHrsOracle(work_root=tmp_path, runner=_runner(recorded),
                             gate=lambda geometry, work_dir: "")
    admitted.score(Candidate(PNA, ("seed",)))
    assert next(iter(admitted.policy_decisions.values()))["admitted"] is True

    unasked = BetaHrsOracle(work_root=tmp_path, runner=_runner(recorded))
    unasked.score(Candidate(PNA, ("seed",)))
    assert unasked.policy_decisions == {}, (
        "an empty record is how a reader tells 'admitted' from 'never asked'")


def test_the_geometry_is_written_under_work_root(tmp_path, monkeypatch):
    """Nothing is scattered into the directory the caller happened to be in."""
    elsewhere = tmp_path / "cwd"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    root = tmp_path / "runs"
    recorded: list = []
    oracle = BetaHrsOracle(work_root=root, runner=_runner(recorded))
    oracle.score(Candidate(PNA, ("seed",)))
    written = [p for p in root.rglob("*.xyz")]
    assert len(written) == 1
    assert not list(elsewhere.iterdir()), (
        f"the run wrote into the working directory: "
        f"{list(elsewhere.iterdir())}")
    # The workflow was told to run in the geometry's own directory.
    assert Path(recorded[0]["workdir"]) == written[0].parent


def test_one_molecule_is_embedded_once(tmp_path):
    """The embedding is cached per oracle; the score cache is `BudgetedOracle`."""
    recorded: list = []
    oracle = BetaHrsOracle(work_root=tmp_path, runner=_runner(recorded))
    oracle.score(Candidate(PNA, ("seed",)))
    oracle.score(Candidate(PNA, ("seed",)))
    assert len({call["entry"].xyz_path for call in recorded}) == 1
    assert len(list(Path(tmp_path).rglob("*.xyz"))) == 1


def test_an_unknown_property_or_engine_is_refused_at_construction(tmp_path):
    with pytest.raises(ValueError, match="unknown property"):
        BetaHrsOracle(work_root=tmp_path, property_name="beta_made_up")
    with pytest.raises(ValueError, match="unknown response engine"):
        BetaHrsOracle(work_root=tmp_path, engine="turbomole")


@pytest.mark.real_qm_tools_root
def test_the_anchor_molecules_come_back_in_the_published_order(tmp_path):
    """The measurement this oracle exists to make, where the tools are.

    Marked `real_qm_tools_root`: the suite shadows the host's tool root for
    every other test, and this one is the exception that must see it.

    What is asserted is what a sTDA-level beta can be held to:

    * benzene is centrosymmetric -- its beta is zero by symmetry, and a
      method that answered otherwise would be answering noise;
    * p-nitroaniline against the EFISH value in dioxane, ~16.9e-30 esu,
      within a factor of two;
    * the stilbene far above it -- the published ordering, and the one a
      selector needs to get right.

    Measured 2026-12-26 on this host: 0.00, 16.48 and 232.20e-30 esu, in
    0.3 s, 0.5 s and 1.3 s.
    """
    pytest.importorskip("rdkit")
    from delfin.agent.chemdarwin.oracle import HyperpolOracle

    why = HyperpolOracle().unavailable()
    if why:
        pytest.skip(why)

    oracle = BetaHrsOracle(work_root=tmp_path)
    benzene = oracle.score(Candidate(BENZENE, ("anchor",)))
    pna = oracle.score(Candidate(PNA, ("anchor",)))
    dans = oracle.score(Candidate(DANS, ("anchor",)))

    assert benzene < 0.5, (
        f"benzene is centrosymmetric and answered {benzene}")
    assert 8.0 < pna < 34.0, (
        f"p-nitroaniline answered {pna}, off the measured 16.9e-30 esu by "
        f"more than a factor of two")
    assert dans > 5.0 * pna, (
        f"the stilbene ({dans}) must come out far above p-nitroaniline "
        f"({pna}); that ordering is what a selector acts on")

def test_the_command_line_builds_and_runs_this_oracle(tmp_path):
    """`chemdarwin run --oracle beta_hrs` constructs, runs and records.

    The regression this pins: the command line hands an oracle that writes
    files both a policy gate and a wall limit, and the hyperpolarisability
    chain takes no timeout, so the run died with `TypeError:
    BetaHrsOracle.__init__() got an unexpected keyword argument 'timeout_s'`
    -- a registered oracle the product offered by name and could not build.
    A fake runner keeps the test off the host's binaries; what is asserted
    is the wiring, not the chemistry.
    """
    import json

    import delfin.chemdarwin.registry as registry
    from delfin.cli import main as delfin_main

    recorded: list = []

    class _Recording(BetaHrsOracle):
        def __init__(self, **kwargs):
            super().__init__(runner=_runner(recorded), **kwargs)

    kept = dict(registry.ORACLES)
    registry.ORACLES["beta_hrs"] = _Recording
    out = tmp_path / "run"
    try:
        rc = delfin_main(["chemdarwin", "run", "--oracle", "beta_hrs",
                          "--budget", "3", "--seed", "1", "--out", str(out)])
    finally:
        registry.ORACLES.clear()
        registry.ORACLES.update(kept)

    assert rc == 0, "the registered oracle name must run, not raise"
    record = json.loads((out / "run.json").read_text())
    assert record["oracle"] == "beta_hrs"
    assert record["property_name"] == "beta_hrs_esu_30", (
        "the record must name the property the score is a measurement of")
    assert recorded, "the oracle was never asked to measure anything"
    for call in recorded:
        assert out in Path(call["workdir"]).parents or \
            Path(call["workdir"]) == out, (
            f"a measurement was written outside --out: {call['workdir']}")
