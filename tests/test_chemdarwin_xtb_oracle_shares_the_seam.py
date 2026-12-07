"""An xTB oracle reaches the GA through the seam it advertises.

The advertised sentence (``delfin/chemdarwin/oracles.py``: "register the
scoring function, inherit the guarantees") was unshown on the base: the only
registered oracles were two RDKit descriptors, and nothing in the tree
satisfied ``types.Oracle.score(candidate)`` by measuring with xTB. The two
packages also did not meet at all -- ``XtbOracle.measure(work_dir,
geometry=...)`` answers ``OracleResult`` for a *file*, while the GA hands an
oracle a *candidate* -- so a contributor had no example of the glue between
SMILES and a geometry.

``oracles.XtbGapOracle`` is that glue and nothing more: embed the canonical
SMILES into an xyz with RDKit, hand the file to :class:`XtbOracle`, map the
three-outcome answer onto the GA's contract (a number, or
``OracleFailure``). It inherits the budget and the cache from
``BudgetedOracle`` because it is registered like any other oracle.

The runs below use a FAKE runner -- no binary is invoked, so the test says the
same thing on a node with xTB and on one without. The fake answers a property
value derived from the candidate's geometry, so a cached repeat is
distinguishable from a re-measurement.
"""

from __future__ import annotations

import pytest

from delfin.agent.chemdarwin.oracle import XtbOracle
from delfin.chemdarwin.molecule import canonical
from delfin.chemdarwin.oracles import XtbGapOracle
from delfin.chemdarwin.registry import get_oracle
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import Candidate, OracleFailure
from delfin.tools._types import StepResult, StepStatus


def _fake_runner(calls: list) -> object:
    """A runner shaped like the ``xtb_sp`` adapter, without invoking xTB."""

    def runner(work_dir, *, geometry, cores, charge, mult, method,
               timeout=None):
        calls.append({"geometry": geometry, "cores": cores,
                      "charge": charge, "mult": mult, "method": method})
        # A deterministic "measurement" that depends on the file it was
        # given, so a second candidate cannot be answered from the first.
        text = geometry.read_text(encoding="utf-8")
        n_atoms = int(text.split()[0])
        return StepResult(
            step_name="xtb_sp",
            status=StepStatus.SUCCESS,
            data={"homo_lumo_gap_eV": 1.0 + 0.01 * n_atoms},
        )

    return runner


def test_the_oracle_registry_holds_an_xtb_oracle(tmp_path):
    """``xtb_gap`` is a registered oracle the run can ask for by name.

    Fails on the base with ``KeyError: "no ChemDarwin oracle 'xtb_gap'"``.

    ``get_oracle`` constructs the class with no arguments, which is right for
    the cheap oracles and deliberately refused by this one: an oracle that
    runs a binary must be told where to write. So the registry holds the
    class, and the construction is the caller's decision.
    """
    from delfin.chemdarwin.registry import ORACLES

    assert "xtb_gap" in ORACLES
    assert ORACLES["xtb_gap"] is XtbGapOracle

    # The class refuses to be built without a destination, rather than
    # defaulting to the current directory (measured: the cwd default drove a
    # real xTB run into the checkout).
    with pytest.raises(TypeError):
        XtbGapOracle()

    oracle = XtbGapOracle(runner=_fake_runner([]), work_root=tmp_path)
    assert isinstance(oracle, XtbGapOracle)
    assert oracle.name == "xtb_gap"


def test_the_xtb_oracle_scores_a_smiles_candidate(tmp_path):
    """A candidate goes in, a number comes out -- the seam the GA needs.

    Fails on the base with ``ImportError``: there was no such class, because
    nothing bridged SMILES to the geometry ``XtbOracle.measure`` takes.
    """
    calls: list = []
    oracle = XtbGapOracle(runner=_fake_runner(calls), work_root=tmp_path)

    value = oracle.score(Candidate("CCO", ("seed",)))

    assert isinstance(value, float)
    assert value == pytest.approx(1.09), (
        "the runner's value must reach the caller, not be swallowed")
    assert len(calls) == 1
    # The geometry handed to xTB is a real xyz with the candidate's atoms.
    written = calls[0]["geometry"]
    assert written.is_file()
    lines = written.read_text(encoding="utf-8").splitlines()
    assert lines[0].strip() == "9", f"expected ethanol's 9 atoms: {lines[0]!r}"


def test_a_candidate_goes_to_the_runner_as_a_geometry_not_a_smiles(tmp_path):
    """The glue is the point: xTB is given coordinates.

    Fails on the base, where nothing wrote an xyz from a Candidate at all.
    """
    calls: list = []
    oracle = XtbGapOracle(runner=_fake_runner(calls), work_root=tmp_path)
    oracle.score(Candidate("c1ccccc1", ("seed",)))

    body = calls[0]["geometry"].read_text(encoding="utf-8")
    element_lines = [ln for ln in body.splitlines()[2:] if ln.strip()]
    assert len(element_lines) == 12, (
        f"benzene has 12 atoms; the file has {len(element_lines)}:\n{body}")
    # Three float columns per atom: coordinates, not a SMILES string.
    for line in element_lines:
        parts = line.split()
        assert parts[0].isalpha()
        assert len(parts) == 4


def test_the_budget_and_cache_are_inherited_through_the_run(tmp_path):
    """A run over ``xtb_gap`` spends one call per molecule, not per sighting.

    This is the advertised inheritance, shown through the product path: the
    run wraps whatever ``get_oracle`` returns in ``BudgetedOracle``, so the
    xTB oracle gets the same budget and cache as the RDKit ones without
    implementing either.

    Fails on the base with the ``KeyError`` above.
    """
    calls: list = []
    oracle = XtbGapOracle(runner=_fake_runner(calls), work_root=tmp_path)
    # Registered under the name the run asks for, without touching the global
    # registry: the run resolves through get_oracle, and this test supplies
    # the instance the same way a registered class would.
    import delfin.chemdarwin.registry as registry
    monkeyed = dict(registry.ORACLES)
    registry.ORACLES["xtb_gap"] = oracle
    try:
        record = Run(RunConfig(
            seed=1, budget=4, oracle="xtb_gap",
            seeds=["CCO", "CCCO", "CCCO"],  # one duplicate on purpose
        )).execute()
    finally:
        registry.ORACLES.clear()
        registry.ORACLES.update(monkeyed)

    assert record["oracle"] == "xtb_gap"
    assert record["cache_hits"] == 1, (
        "the duplicate seed must be a cache hit, not a second measurement: "
        f"cache_hits={record['cache_hits']}, budget_used={record['budget_used']}")
    # One measurement per distinct canonical seed; whatever the breeding adds
    # is measured on top of the two, never the repeat.
    measured = [c["smiles"] for c in record["oracle_calls"] if not c["cached"]]
    assert len(measured) == len(set(measured)), (
        f"a molecule was measured twice: {record['oracle_calls']}")
    assert len(calls) == len(measured), (
        "every non-cached call is one runner call and no more: "
        f"runner={len(calls)}, measured={len(measured)}")


def test_a_missing_measurement_is_a_failure_not_a_zero(tmp_path):
    """When the seam answers SKIPPED, the GA records no score for it.

    A number would be worse than nothing here: the loop would rank the
    candidate that could not be measured. Fails on the base for the same
    reason as the tests above.
    """
    def skipping_runner(work_dir, *, geometry, cores, charge, mult, method):
        return StepResult(step_name="xtb_sp", status=StepStatus.SKIPPED,
                          error="xTB is not installed: xtb is not on PATH")

    oracle = XtbGapOracle(runner=skipping_runner, work_root=tmp_path)

    with pytest.raises(OracleFailure) as caught:
        oracle.score(Candidate("CCO", ("seed",)))

    assert "not installed" in str(caught.value)


def test_an_unparseable_smiles_never_reaches_the_runner(tmp_path):
    """A candidate that is not a molecule fails before any compute is spent.

    Fails on the base (no such oracle), and would fail on a version of this
    class that embedded first and validated never.
    """
    calls: list = []
    oracle = XtbGapOracle(runner=_fake_runner(calls), work_root=tmp_path)

    with pytest.raises(OracleFailure):
        oracle.score(Candidate("not-a-molecule", ("seed",)))

    assert calls == [], f"a runner was called for an invalid candidate: {calls}"


def test_the_same_candidate_twice_reuses_one_geometry(tmp_path):
    """The embedding is reused, so a repeat does not re-write the xyz.

    The *answer* cache belongs to ``BudgetedOracle`` (that is the seam's
    division of labour), but embedding is this class's own work and a repeat
    must not redo it. Fails on the base (no such class); fails on a version
    that re-embeds on every call, because a new file is written each time.
    """
    calls: list = []
    oracle = XtbGapOracle(runner=_fake_runner(calls), work_root=tmp_path)
    candidate = Candidate("CCO", ("seed",))

    first = oracle.score(candidate)
    written = calls[0]["geometry"]
    mtime = written.stat().st_mtime_ns
    second = oracle.score(candidate)

    assert first == second
    assert len(calls) == 2, "both calls are real measurements of one file"
    assert calls[1]["geometry"] == written, (
        "the second call embedded a different file for the same molecule: "
        f"{calls[0]['geometry']} vs {calls[1]['geometry']}")
    assert written.stat().st_mtime_ns == mtime, (
        "the geometry was re-written for a candidate already embedded")
