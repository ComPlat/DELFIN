"""A measurement refuses what its own method cannot describe.

The response chain of this package is a perturbative estimate on a
semi-empirical ground state, and it diverges as the frontier gap closes. So
the molecule with the largest number is not always the best chromophore: it
can be the one where the method stopped applying. Measured on the mutation
space of DANS, the cis imine with its nitrogen on the donor ring answers
beta_HRS 1824 -- eight times the seed -- at a gap of 0.151 eV, one rule and
one bond assignment from the seed. An objective that maximises the response
alone therefore has a reachable maximum that is an artefact.

:class:`delfin.chemdarwin.oracles.DomainGuardedOracle` is the answer: the
cheap guard runs first and a candidate under the floor never reaches the
expensive property. These tests use arithmetic stand-ins for both oracles,
so they need no xTB and run on every machine; what they pin is the
behaviour, not the numbers.

What would make each test fail: scoring a candidate the guard refused,
measuring the property before the guard, turning a refusal into a number (or
into a zero, which is a number), swallowing a guard that could not be
measured at all, a floor nobody chose, or a record that claims a guard the
run never built.
"""

from __future__ import annotations

import math

import pytest

from delfin.chemdarwin.oracles import BudgetedOracle, DomainGuardedOracle
from delfin.chemdarwin.registry import ORACLES
from delfin.chemdarwin.run import GAP_ORACLE_NAME, Run, RunConfig
from delfin.chemdarwin.types import Candidate, OracleFailure, OracleUnavailable

ARTEFACT = "CN(C)c1ccc(/N=C\\c2ccc([N+](=O)[O-])cc2)cc1"
SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"


class Measured:
    """A property oracle that counts how often it was really asked."""

    name = "beta_hrs"
    quantity_words = ("beta",)
    method_words = ("std2",)

    def __init__(self, value: float = 42.0) -> None:
        self.value = value
        self.calls: list[str] = []

    def score(self, candidate: Candidate) -> float:
        self.calls.append(candidate.smiles)
        return self.value


class Gap:
    """A guard that answers a value per molecule, or raises for one."""

    name = "xtb_gap"

    def __init__(self, values: dict[str, float],
                 raises: Exception | None = None) -> None:
        self.values = values
        self.raises = raises
        self.calls: list[str] = []

    def score(self, candidate: Candidate) -> float:
        self.calls.append(candidate.smiles)
        if self.raises is not None:
            raise self.raises
        return self.values[candidate.smiles]


def guarded(values, *, floor=0.25, value=42.0, raises=None):
    """The wrapper under test, over the two stand-ins."""
    measured = Measured(value)
    gap = Gap(values, raises)
    return DomainGuardedOracle(measured, guard=gap, floor=floor), measured, gap


def test_a_candidate_over_the_floor_is_measured():
    """The guard is a filter, not a second objective: it changes no number."""
    oracle, measured, _gap = guarded({SEED: 0.983})
    assert oracle.score(Candidate(smiles=SEED)) == 42.0
    assert measured.calls == [SEED]


def test_a_candidate_under_the_floor_is_refused_with_both_numbers():
    """A refusal a person cannot read is a refusal nobody can act on."""
    oracle, _measured, _gap = guarded({ARTEFACT: 0.151})
    with pytest.raises(OracleFailure) as exc:
        oracle.score(Candidate(smiles=ARTEFACT))
    message = str(exc.value)
    assert "0.151" in message and "0.250" in message, message
    assert "unmeasured" in message, message


def test_the_property_is_never_measured_for_a_refused_candidate():
    """The point of the order: the cheap question saves the expensive one."""
    oracle, measured, gap = guarded({ARTEFACT: 0.151})
    with pytest.raises(OracleFailure):
        oracle.score(Candidate(smiles=ARTEFACT))
    assert gap.calls == [ARTEFACT], "the guard was not asked first"
    assert measured.calls == [], (
        "the property was measured for a candidate the guard refused")


def test_the_guard_records_what_every_accepted_candidate_passed_at():
    """A reported champion must be able to state the gap it was accepted at."""
    oracle, _measured, _gap = guarded({SEED: 0.983})
    oracle.score(Candidate(smiles=SEED))
    assert oracle.passed == {SEED: 0.983}


def test_a_refused_candidate_is_not_recorded_as_having_passed():
    """The record would otherwise name a gap the candidate never cleared."""
    oracle, _measured, _gap = guarded({ARTEFACT: 0.151})
    with pytest.raises(OracleFailure):
        oracle.score(Candidate(smiles=ARTEFACT))
    assert oracle.passed == {}


@pytest.mark.parametrize("error", [OracleFailure("xtb did not converge"),
                                   OracleUnavailable("no xtb on this host")])
def test_a_guard_that_cannot_be_measured_raises_in_its_own_words(error):
    """An unmeasurable guard is not a pass: it is the guard's own failure."""
    oracle, measured, _gap = guarded({}, raises=error)
    with pytest.raises(type(error)) as exc:
        oracle.score(Candidate(smiles=SEED))
    assert str(error) in str(exc.value)
    assert measured.calls == [], (
        "the property was measured although the guard never answered")


@pytest.mark.parametrize("answer", [float("nan"), float("inf"), None, "0.4"])
def test_an_answer_that_is_not_a_number_is_refused_not_compared(answer):
    """nan < floor is False: an unchecked nan would pass the guard silently."""
    oracle, measured, _gap = guarded({SEED: answer})
    with pytest.raises(OracleFailure):
        oracle.score(Candidate(smiles=SEED))
    assert measured.calls == []


@pytest.mark.parametrize("floor", [float("nan"), float("inf")])
def test_a_floor_that_cannot_be_compared_is_refused_at_construction(floor):
    """A guard that refuses everything or nothing is not a guard."""
    with pytest.raises(ValueError):
        DomainGuardedOracle(Measured(), guard=Gap({}), floor=floor)


def test_the_name_and_the_manifest_words_are_the_measurements_own():
    """A campaign manifest that names the measurement still matches."""
    oracle, measured, _gap = guarded({SEED: 1.0})
    assert oracle.name == measured.name == "beta_hrs"
    assert oracle.quantity_words == ("beta",)
    assert oracle.method_words == ("std2",)


def test_the_registry_holds_the_oracle_the_guard_measures_with():
    """--gap-floor builds its guard by this name; a build without it refuses."""
    assert GAP_ORACLE_NAME in ORACLES, sorted(ORACLES)


def test_a_run_counts_a_refused_candidate_and_never_places_it():
    """OracleFailure is the package's word for unmeasured, and the run obeys it.

    The oracle is swapped in rather than registered: the registry refuses a
    duplicate name and offers no way to take one back, so a test that
    registered a stand-in would leave it in the process for every test after
    it.
    """
    config = RunConfig(seed=1, budget=4, oracle="qed", seeds=[SEED])
    run = Run(config)
    oracle, measured, _gap = guarded({SEED: 0.983, ARTEFACT: 0.151})
    run.oracle = BudgetedOracle(oracle, config.budget)
    assert run._evaluate(Candidate(smiles=SEED)) is True
    assert run._evaluate(Candidate(smiles=ARTEFACT)) is False
    assert [pair[0].smiles for pair in run.population] == [SEED], (
        "the refused candidate reached the population")
    assert any("0.151" in failure["reason"] for failure in run.failures), (
        f"the refusal is not in the failures: {run.failures}")
    assert measured.calls == [SEED]


def test_the_record_states_the_floor_and_what_passed():
    """A guarded run must be readable as guarded, with the floor it used."""
    config = RunConfig(seed=1, budget=4, oracle="qed", seeds=[SEED])
    run = Run(config)
    oracle, _measured, _gap = guarded({SEED: 0.983})
    run.oracle = BudgetedOracle(oracle, config.budget)
    run._evaluate(Candidate(smiles=SEED))
    section = run.record()["domain_guard"]
    assert section["floor"] == 0.25
    assert section["unit"] == "eV"
    assert section["measured_with"] == GAP_ORACLE_NAME
    assert section["passed_at"] == {SEED: 0.983}


def test_a_run_without_a_floor_has_no_guard_section():
    """Absent must not be readable as a guard that refused nothing."""
    config = RunConfig(seed=1, budget=2, oracle="qed", seeds=[SEED])
    record = Run(config).record()
    assert "domain_guard" not in record, record.get("domain_guard")
    assert config.gap_floor_ev is None


@pytest.mark.parametrize("floor", [0.0, -1.0])
def test_a_floor_of_zero_or_less_is_refused_by_the_config(floor):
    """It would refuse nothing and still be reported as a guard."""
    with pytest.raises(ValueError):
        RunConfig(seed=1, budget=2, oracle="qed", seeds=[SEED],
                  gap_floor_ev=floor)


def test_the_command_line_hands_the_floor_to_the_run():
    """A flag the run does not read is a control that lies."""
    from delfin.chemdarwin.cli import build_parser

    args = build_parser().parse_args(
        ["run", "--oracle", "beta_hrs", "--budget", "4", "--seed", "1",
         "--out", "out", "--gap-floor", "0.25"])
    assert args.gap_floor == 0.25
    config = RunConfig(seed=args.seed, budget=args.budget, oracle=args.oracle,
                       seeds=[SEED], gap_floor_ev=args.gap_floor)
    assert config.gap_floor_ev == 0.25


def test_a_run_that_named_a_floor_builds_the_guard_around_its_oracle(tmp_path):
    """The wiring, end to end: the config asks, _build_oracle wraps."""
    from delfin.chemdarwin.run import _build_oracle

    config = RunConfig(seed=1, budget=2, oracle="beta_hrs", seeds=[SEED],
                       work_root=tmp_path, gap_floor_ev=0.25)
    built = _build_oracle(config)
    assert isinstance(built, DomainGuardedOracle)
    assert built.floor == 0.25
    assert built.name == "beta_hrs"
    assert type(built.guard).__name__ == "XtbGapOracle"
    assert not math.isnan(built.floor)


class MeasuredWithRecord(Measured):
    """A measurement that carries what the record reads off it."""

    property_name = "beta_hrs_esu_30"

    def __init__(self, value: float = 42.0) -> None:
        super().__init__(value)
        self.policy_decisions = {
            SEED: {"admitted": True, "reason": "admitted by the policy"}}


def test_the_record_of_a_guarded_run_still_names_the_property_measured():
    """The record reads the property off the wrapped oracle: it must pass through."""
    config = RunConfig(seed=1, budget=4, oracle="qed", seeds=[SEED])
    run = Run(config)
    measured = MeasuredWithRecord()
    run.oracle = BudgetedOracle(
        DomainGuardedOracle(measured, guard=Gap({SEED: 0.983}), floor=0.25),
        config.budget)
    run._evaluate(Candidate(smiles=SEED))
    record = run.record()
    assert record["property_name"] == "beta_hrs_esu_30", (
        "a guarded run reports no property: the evidence derives the score "
        "from this field, and a number alone does not say what was measured")


def test_a_policy_decision_the_measurement_recorded_reaches_the_record():
    """Guarding must not hide which launches the calculation policy admitted."""
    config = RunConfig(seed=1, budget=4, oracle="qed", seeds=[SEED])
    run = Run(config)
    run.oracle = BudgetedOracle(
        DomainGuardedOracle(MeasuredWithRecord(), guard=Gap({SEED: 0.983}),
                            floor=0.25),
        config.budget)
    run._evaluate(Candidate(smiles=SEED))
    decisions = run.record()["policy_decisions"]
    assert decisions[SEED]["admitted"] is True, decisions


def test_the_guard_is_not_given_the_objectives_choice_of_property(tmp_path):
    """A property option belongs to the objective; the guard measures the gap.

    Forwarded, it made the guard compare a total energy in hartrees against a
    floor in eV and call the result a gap -- or made the guard
    unconstructible, when the objective's property was one only the response
    chain answers.
    """
    from delfin.chemdarwin.run import GAP_PROPERTY_NAME, _build_oracle

    config = RunConfig(seed=1, budget=2, oracle="beta_hrs", seeds=[SEED],
                       work_root=tmp_path, gap_floor_ev=0.25,
                       oracle_options={"property_name": "beta_hrs_au",
                                       "cores": 2})
    built = _build_oracle(config)
    assert built.guard.property_name == GAP_PROPERTY_NAME
    assert built.oracle.property_name == "beta_hrs_au"
    assert built.property_name == "beta_hrs_au", (
        "the record would read the guard's property as the measurement's")


def test_the_gap_objective_is_measured_once_and_not_twice(tmp_path):
    """Two runs of one binary in one directory straddled the floor by 1e-5 eV."""
    from delfin.chemdarwin.run import _build_oracle

    config = RunConfig(seed=1, budget=2, oracle="xtb_gap", seeds=[SEED],
                       work_root=tmp_path, gap_floor_ev=0.25)
    built = _build_oracle(config)
    assert built.guard is built.oracle, (
        "the gap objective is guarded by a second copy of itself")
    counted = Measured(value=1.75)
    once = DomainGuardedOracle(counted, guard=counted, floor=0.25)
    assert once.score(Candidate(smiles=SEED)) == 1.75
    assert counted.calls == [SEED], (
        f"the measurement ran {len(counted.calls)} times for one candidate")
    assert once.passed == {SEED: 1.75}


@pytest.mark.parametrize("answer", [True, False])
def test_a_boolean_is_not_a_measured_value(answer):
    """bool is an int in Python: True would pass any floor under 1.0 as 1.0."""
    oracle, measured, _gap = guarded({SEED: answer})
    with pytest.raises(OracleFailure):
        oracle.score(Candidate(smiles=SEED))
    assert measured.calls == []
    assert oracle.passed == {}


def test_the_budget_meters_the_objective_and_not_the_guard():
    """Stated, not discovered: the budget caps the measurements it was set for."""
    oracle, _measured, gap = guarded({SEED: 0.983})
    budgeted = BudgetedOracle(oracle, 1)
    assert budgeted.score(Candidate(smiles=SEED)) == 42.0
    assert budgeted.used == 1
    assert gap.calls == [SEED], "the guard did not run at all"
