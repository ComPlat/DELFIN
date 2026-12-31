"""An ensemble of conformers, and the spread it is allowed to hide.

Every beta in this package was measured on ONE embedded conformer. For a
rigid chromophore that is the molecule (measured: DANS keeps a single
conformer out of twelve embeddings at any pruning threshold), and for a
flexible one it is one sample of a number that depends on the geometry.
This suite pins the ensemble that measures several and says, in the record,
how far apart they were.

The runs use a FAKE runner, so the suite says the same thing on a node with
xTB and on one without. The fake answers a value derived from the conformer
directory it was handed, which is what makes "the highest of three" and
"the mean of three" distinguishable without a binary.
"""

from __future__ import annotations

import pytest

from delfin.chemdarwin.conformers import (COMBINATIONS, combine,
                                          embed_conformers, xyz_block)
from delfin.chemdarwin.oracles import BudgetedOracle, XtbGapOracle
from delfin.chemdarwin.run import Run, RunConfig, _ensemble_record
from delfin.chemdarwin.types import (Candidate, OracleFailure,
                                     OracleUnavailable)
from delfin.tools._types import StepResult, StepStatus

#: 4-dimethylamino-4'-nitrostilbene: the seed every measured table starts
#: from, and the molecule this suite calls rigid.
DANS = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

#: The same chromophore with two butyl chains on the donor: the flexible
#: case, kept short enough to embed in a test.
FLEXIBLE = "CCCCN(CCCC)c1ccccc1"


def _rank_of(geometry) -> int:
    """The conformer number from a geometry path, 0 for a lone geometry."""
    name = geometry.parent.name
    if name.startswith("conformer_"):
        return int(name.split("_")[1])
    return 0


def _runner(calls: list, *, values=None, fails=(), status=None):
    """A runner shaped like the xtb_sp adapter, answering per conformer.

    *values* maps a conformer number to the gap it answers; *fails* names
    the conformer numbers that answer FAILED. A conformer not named gets
    its own number as its value, so an ensemble of three answers 1.0, 2.0,
    3.0 and the combination is readable in the assertion.
    """

    def runner(work_dir, *, geometry, cores, charge, mult, method,
               timeout=None):
        rank = _rank_of(geometry)
        calls.append({"geometry": geometry, "rank": rank})
        if status is not None:
            return StepResult(step_name="xtb_sp", status=status,
                              error="the method did not run here")
        if rank in fails:
            return StepResult(step_name="xtb_sp", status=StepStatus.FAILED,
                              error=f"conformer {rank} did not converge")
        value = (values or {}).get(rank, float(rank) or 1.0)
        return StepResult(step_name="xtb_sp", status=StepStatus.SUCCESS,
                          data={"homo_lumo_gap_eV": value})

    return runner


# -- the module: several geometries, deterministically ------------------

@pytest.mark.parametrize("how,expected", [("max", 5.0), ("min", 1.0),
                                          ("mean", 3.0), ("median", 3.0)])
def test_every_combination_answers_what_its_name_says(how, expected):
    """Each rule is a different question about the same ensemble."""
    assert combine([1.0, 3.0, 5.0], how) == expected
    assert how in COMBINATIONS


def test_an_unknown_combination_is_refused_by_name():
    """Including the one a reader would reach for first.

    A Boltzmann average is what a chemist expects here, and this package
    cannot do it: the seam returns the property, not the energy of the
    conformer it was measured on. Refusing the name is honest; accepting it
    silently as "mean" would not be.
    """
    with pytest.raises(ValueError) as exc:
        combine([1.0, 2.0], "boltzmann")
    assert "boltzmann" in str(exc.value)
    assert "max" in str(exc.value) and "median" in str(exc.value)


def test_an_empty_ensemble_has_nothing_to_combine():
    """Measured nothing is not measured zero."""
    with pytest.raises(ValueError):
        combine([], "max")


def test_an_ensemble_needs_at_least_one_conformer(tmp_path):
    with pytest.raises(ValueError):
        embed_conformers(DANS, tmp_path, "dans", count=0)


def test_a_string_that_is_not_a_molecule_fails_the_embedding(tmp_path):
    with pytest.raises(OracleFailure):
        embed_conformers("not-a-molecule", tmp_path, "x", count=2)


def test_each_conformer_gets_its_own_directory(tmp_path):
    """One directory per conformer, for the reason structures have one.

    xtb writes its restart and output files into the directory it runs in.
    Two conformers of one molecule in a shared directory would have the
    second start from the first one's restart file -- the effect already
    measured across molecules (CC(C)O after CCCO: 12.432272 eV against
    12.432251 eV fresh).
    """
    paths = embed_conformers(FLEXIBLE, tmp_path, "flex", count=4,
                             prune_rms=0.1)
    assert len(paths) >= 2, (
        "a molecule with two butyl chains has more than one conformer at "
        f"0.1 angstrom: {paths}")
    assert len({path.parent for path in paths}) == len(paths)
    for position, path in enumerate(paths, start=1):
        assert path.parent.name == f"conformer_{position:02d}"
        assert path.name == "flex.xyz"
        assert int(path.read_text(encoding="utf-8").split()[0]) > 0


def test_the_same_molecule_embeds_to_the_same_geometries_twice(tmp_path):
    """A measurement nobody can repeat measures nothing."""
    first = embed_conformers(FLEXIBLE, tmp_path / "a", "flex", count=3,
                             prune_rms=0.1)
    second = embed_conformers(FLEXIBLE, tmp_path / "b", "flex", count=3,
                              prune_rms=0.1)
    assert len(first) == len(second)
    assert ([path.read_text(encoding="utf-8") for path in first]
            == [path.read_text(encoding="utf-8") for path in second])


def test_a_rigid_molecule_costs_one_conformer_however_many_are_asked_for(
        tmp_path):
    """MEASURED: DANS keeps 1 of 12 embeddings at 0.5, 0.25 and 0.1.

    This is the honest answer to "was one conformer enough for the seed":
    for this seed, yes -- and the ensemble says so by costing one run
    instead of twelve. The cost of an ensemble is a property of the
    molecule, not a setting.
    """
    for prune in (0.5, 0.25, 0.1):
        paths = embed_conformers(DANS, tmp_path / str(prune), "dans",
                                 count=12, prune_rms=prune)
        assert len(paths) == 1, (
            f"DANS kept {len(paths)} conformers at {prune} angstrom")


def test_the_writer_writes_the_conformer_it_was_asked_for(tmp_path):
    """Two conformers of one molecule are two different xyz files."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(FLEXIBLE))
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=4, params=params))
    assert len(ids) >= 2
    assert xyz_block(mol, ids[0]) != xyz_block(mol, ids[1])


# -- the oracle: one conformer by default, several on request -----------

def test_one_conformer_is_the_measurement_it_always_was(tmp_path):
    """The default path is unchanged, down to the file it writes.

    Every number in the design doc was measured on this path. If asking for
    one conformer took the ensemble path instead, those numbers would stop
    being comparable with the ones a later run makes.
    """
    calls: list = []
    oracle = XtbGapOracle(runner=_runner(calls), work_root=tmp_path)
    assert oracle.conformers == 1
    oracle.score(Candidate("CCO"))
    assert len(calls) == 1
    assert calls[0]["rank"] == 0, (
        "a single-conformer measurement writes the geometry directly under "
        f"the structure directory: {calls[0]['geometry']}")
    assert oracle.conformer_values == {}


def test_an_ensemble_measures_every_conformer_and_keeps_the_highest(
        tmp_path):
    """Three conformers, three measurements, the best one scored."""
    calls: list = []
    oracle = XtbGapOracle(runner=_runner(calls), work_root=tmp_path,
                          conformers=3, conformer_prune_rms=0.1)
    value = oracle.score(Candidate(FLEXIBLE))
    assert len(calls) >= 2
    ranks = [call["rank"] for call in calls]
    assert ranks == sorted(ranks) and min(ranks) == 1
    assert value == float(max(ranks))
    key = next(iter(oracle.conformer_values))
    assert oracle.conformer_values[key] == [float(rank) for rank in ranks]
    assert oracle.conformer_failures == {}


@pytest.mark.parametrize("how,expected", [("max", 9.0), ("min", 1.0),
                                          ("mean", 4.0), ("median", 2.0)])
def test_the_combination_decides_which_number_the_run_sees(
        tmp_path, how, expected):
    """The same three measurements, four different answers."""
    calls: list = []
    oracle = XtbGapOracle(
        runner=_runner(calls, values={1: 1.0, 2: 2.0, 3: 9.0}),
        work_root=tmp_path, conformers=3, conformer_combine=how,
        conformer_prune_rms=0.1)
    assert oracle.score(Candidate(FLEXIBLE)) == expected


def test_a_conformer_that_fails_leaves_the_rest_measured(tmp_path):
    """A score from two of three conformers says so in the record.

    Dropping the molecule because one conformer did not converge would
    throw away a measured number; scoring it without saying which
    conformers answered would hide how the number was made.
    """
    calls: list = []
    oracle = XtbGapOracle(
        runner=_runner(calls, values={1: 1.0, 2: 2.0, 3: 3.0}, fails=(2,)),
        work_root=tmp_path, conformers=3, conformer_prune_rms=0.1)
    value = oracle.score(Candidate(FLEXIBLE))
    key = next(iter(oracle.conformer_values))
    assert 2.0 not in oracle.conformer_values[key]
    assert value == max(oracle.conformer_values[key])
    assert any("conformer 2" in reason
               for reason in oracle.conformer_failures[key])


def test_an_ensemble_whose_conformers_all_fail_is_a_failure(tmp_path):
    """No number is a failure, not a zero."""
    calls: list = []
    oracle = XtbGapOracle(
        runner=_runner(calls, fails=(1, 2, 3, 4, 5)),
        work_root=tmp_path, conformers=3, conformer_prune_rms=0.1)
    with pytest.raises(OracleFailure) as exc:
        oracle.score(Candidate(FLEXIBLE))
    assert "conformer 1" in str(exc.value)


def test_a_method_that_cannot_run_here_stays_unavailable(tmp_path):
    """SKIPPED is "not measured", and it is not a failed conformer."""
    calls: list = []
    oracle = XtbGapOracle(
        runner=_runner(calls, status=StepStatus.SKIPPED),
        work_root=tmp_path, conformers=3, conformer_prune_rms=0.1)
    with pytest.raises(OracleUnavailable):
        oracle.score(Candidate(FLEXIBLE))


def test_the_policy_judges_every_conformer_launch(tmp_path):
    """Each conformer is its own launch, and each is judged.

    An ensemble that asked the calculation policy once and then ran five
    programs would be running four launches nobody judged.
    """
    calls: list = []
    seen: list = []

    def gate(geometry, work_dir):
        seen.append(geometry)
        return ""

    oracle = XtbGapOracle(runner=_runner(calls), work_root=tmp_path,
                          conformers=3, conformer_prune_rms=0.1, gate=gate)
    oracle.score(Candidate(FLEXIBLE))
    assert len(seen) == len(calls)
    decision = next(iter(oracle.policy_decisions.values()))
    assert decision["admitted"] is True
    assert decision["launches"] == len(calls)


def test_a_refused_conformer_names_itself_in_the_refusal(tmp_path):
    """The run has to be able to say WHICH launch the policy stopped."""
    calls: list = []

    def gate(geometry, work_dir):
        return "" if _rank_of(geometry) == 1 else "over the wall limit"

    oracle = XtbGapOracle(runner=_runner(calls), work_root=tmp_path,
                          conformers=3, conformer_prune_rms=0.1, gate=gate)
    with pytest.raises(OracleUnavailable) as exc:
        oracle.score(Candidate(FLEXIBLE))
    assert "conformer 2" in str(exc.value)
    decision = next(iter(oracle.policy_decisions.values()))
    assert decision["admitted"] is False
    assert decision["conformer"] == 2


def test_an_ensemble_costs_the_budget_one_candidate(tmp_path):
    """The budget counts molecules measured, not programs run.

    A budget that counted conformers would make --budget mean something
    different depending on --conformers, and a run asking for five
    conformers would measure a fifth of the molecules it was told to.
    """
    calls: list = []
    oracle = BudgetedOracle(
        XtbGapOracle(runner=_runner(calls), work_root=tmp_path,
                     conformers=3, conformer_prune_rms=0.1),
        budget=2)
    oracle.score(Candidate(FLEXIBLE))
    assert oracle.used == 1
    assert len(calls) >= 2
    before = len(calls)
    oracle.score(Candidate(FLEXIBLE))
    assert oracle.used == 1 and oracle.hits == 1
    assert len(calls) == before, "a cached repeat re-measured the ensemble"


@pytest.mark.parametrize("kwargs", [
    {"conformers": 0},
    {"conformers": 3, "conformer_combine": "boltzmann"},
    {"conformers": 3, "conformer_prune_rms": -1.0},
])
def test_an_impossible_ensemble_is_refused_at_construction(tmp_path, kwargs):
    """Before the run spends an hour measuring with the wrong one."""
    with pytest.raises(ValueError):
        XtbGapOracle(runner=_runner([]), work_root=tmp_path, **kwargs)


# -- the record: the spread the combination hid -------------------------

def test_the_record_states_the_spread_of_every_ensemble(tmp_path):
    """What the run measured, not only what it kept."""
    import delfin.chemdarwin.registry as registry

    calls: list = []
    oracle = XtbGapOracle(
        runner=_runner(calls, values={1: 1.0, 2: 2.0, 3: 4.0}),
        work_root=tmp_path, conformers=3, conformer_prune_rms=0.1)
    monkeyed = dict(registry.ORACLES)
    registry.ORACLES["xtb_gap"] = oracle
    try:
        record = Run(RunConfig(seed=1, budget=2, oracle="xtb_gap",
                               seeds=[FLEXIBLE])).execute()
    finally:
        registry.ORACLES.clear()
        registry.ORACLES.update(monkeyed)
    ensemble = record["conformer_ensemble"]
    assert ensemble["conformers"] == 3
    assert ensemble["combine"] == "max"
    assert ensemble["prune_rms_angstrom"] == 0.1
    measured = next(iter(ensemble["measured"].values()))
    assert measured["conformers"] >= 2
    assert measured["highest"] >= measured["lowest"]
    assert measured["spread_percent"] > 0.0


def test_a_single_conformer_run_has_no_ensemble_section(tmp_path):
    """An absent section must never be read as an ensemble of one."""
    import delfin.chemdarwin.registry as registry

    oracle = XtbGapOracle(runner=_runner([]), work_root=tmp_path)
    monkeyed = dict(registry.ORACLES)
    registry.ORACLES["xtb_gap"] = oracle
    try:
        record = Run(RunConfig(seed=1, budget=2, oracle="xtb_gap",
                               seeds=["CCO"])).execute()
    finally:
        registry.ORACLES.clear()
        registry.ORACLES.update(monkeyed)
    assert "conformer_ensemble" not in record
    assert _ensemble_record(oracle) == {}


def test_the_guard_and_the_ensemble_are_refused_together(tmp_path):
    """Not silently mismatched: refused, with the reason.

    The guard judges a molecule by one geometry while the ensemble measures
    several, so a molecule whose best conformer is the artefact and whose
    others are sound would be judged on a geometry its score was not taken
    from. Guarding each conformer is the next step; until it is built, the
    pair is refused.
    """
    with pytest.raises(ValueError) as exc:
        Run(RunConfig(seed=1, budget=2, oracle="xtb_gap", seeds=["CCO"],
                      work_root=tmp_path, gap_floor_ev=0.5,
                      oracle_options={"conformers": 3}))
    assert "--gap-floor" in str(exc.value)
    assert "--conformers" in str(exc.value)


def test_the_command_line_hands_the_ensemble_to_the_oracle():
    """The flags exist and reach the oracle options."""
    from delfin.chemdarwin.cli import build_parser

    args = build_parser().parse_args(
        ["run", "--seed", "1", "--budget", "2", "--out", "/tmp/cd-ensemble",
         "--oracle", "qed", "--conformers", "5",
         "--conformer-combine", "median", "--conformer-rms", "0.2"])
    assert args.conformers == 5
    assert args.conformer_combine == "median"
    assert args.conformer_rms == 0.2
