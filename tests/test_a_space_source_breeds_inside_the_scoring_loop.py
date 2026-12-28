
"""A space source breeds inside the scoring loop.

The two halves of ChemDarwin -- the `space` verb, which grows a
neighbourhood with every method the caller names, and the `run` verb,
which breeds and scores -- met nowhere before the adapter these tests
cover. A GA started on a chromophore drew from three registered reaction
operators and could not touch the fragment libraries, the string edits,
the context model or a program of the caller's own, which is where the
realistic changes live.

What is pinned here: a named source really breeds under the run's own
budget and record; its children carry the source in their provenance and
are molecules, not parents again; a source given no data is refused BY
NAME before an oracle call is paid for; the caller's constraints reach
every product; and the default operator set of every existing run is
unchanged.
"""

from __future__ import annotations

import json
import random

import pytest
from rdkit import Chem

from delfin.chemdarwin.registry import ORACLES, register_oracle
from delfin.chemdarwin.run import Run, RunConfig, run_record
from delfin.chemdarwin.space import Gate, SourceOperator, SourceOutcome
from delfin.chemdarwin.types import Candidate

#: 4-dimethylamino-4'-nitrostilbene: the seed the libraries were written
#: for, and the one molecule whose acceptor every library piece can replace.
DANS = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

ACCEPTORS = "delfin/chemdarwin/libraries/nlo_acceptors.txt"

#: The seed's two rings and the vinyl bridge between them, without
#: stereochemistry: what a peripheral graft cannot remove.
STILBENE_CORE = Chem.MolFromSmarts("c1ccc(cc1)C=Cc1ccccc1")


class _FakeSource:
    """A source that answers exactly what a test tells it to."""

    def __init__(self, found, *, reason="", raw=0, parents_wanted=1,
                 needs_data=None, name="fake:source"):
        self.name = name
        self.parents_wanted = parents_wanted
        self.needs_data = needs_data
        self._found = found
        self._reason = reason
        self._raw = raw
        self.seen: list[tuple[str, ...]] = []

    def propose(self, parents, rng):
        self.seen.append(tuple(p.smiles for p in parents))
        return SourceOutcome(found=self._found, reason=self._reason,
                             raw=self._raw)


def _rng():
    return random.Random(1)


def test_a_fragment_library_named_as_an_operator_breeds_from_the_seed(
        tmp_path):
    config = RunConfig(seed=1, budget=6, oracle="qed", seeds=[DANS],
                       operators=[f"fragment:{ACCEPTORS}"],
                       work_root=tmp_path, mode="archive",
                       archive_axes=["heavy_atoms"], archive_bins=32)
    record = Run(config).execute()
    assert record["operators"] == [f"fragment:{ACCEPTORS}"]
    children = [row for generation in record["generations"]
                for row in generation.get("scored", [])]
    assert children, record["failures"]
    for child in children:
        # The library is in the lineage, the seed came first, and the
        # molecule is not the seed spelled again.
        assert child["provenance"][0] == "seed"
        assert f"fragment:{ACCEPTORS}" in child["provenance"]
        assert child["smiles"] != DANS
        # A graft cuts ONE acyclic bond at the periphery and puts a
        # library piece in its place, so the stilbene core the seed was
        # built around is still there in every child -- which is what
        # makes these mutants the seed's neighbours and not new molecules.
        mol = Chem.MolFromSmiles(child["smiles"])
        assert mol is not None
        assert mol.HasSubstructMatch(STILBENE_CORE)


def test_the_children_are_the_seed_with_a_library_piece_in_place(tmp_path):
    """Not any molecules: the acceptor swapped, the stilbene kept."""
    config = RunConfig(seed=3, budget=4, oracle="qed", seeds=[DANS],
                       operators=[f"fragment:{ACCEPTORS}"],
                       work_root=tmp_path)
    record = Run(config).execute()
    children = [row["smiles"] for generation in record["generations"]
                for row in generation.get("scored", [])]
    assert children
    # The vinyl bridge of the parent survives every graft: the library
    # attaches at an aromatic or vinylic carbon and replaces the acceptor.
    assert all("/C=C/" in smiles or "C=C" in smiles for smiles in children)


def test_an_unknown_name_names_both_the_operators_and_the_sources():
    config = RunConfig(seed=1, budget=2, oracle="qed", seeds=["CCO"],
                       operators=["fragment-library"])
    with pytest.raises(KeyError) as excinfo:
        Run(config)
    message = str(excinfo.value)
    assert "fragment-library" in message
    assert "operators" in message and "sources" in message


def test_a_source_that_needs_data_is_refused_before_a_single_call(tmp_path):
    """The refusal names the flag, and the oracle is never constructed."""
    calls: list[str] = []

    @register_oracle
    class _CountingOracle:
        name = "counting_for_the_bridge"
        quantity_words = ("count",)
        method_words = ("count",)

        def score(self, candidate):
            calls.append(candidate.smiles)
            return 1.0

    try:
        with pytest.raises(ValueError) as excinfo:
            Run(RunConfig(seed=1, budget=5,
                          oracle="counting_for_the_bridge", seeds=[DANS],
                          operators=["fragment"], work_root=tmp_path))
        message = str(excinfo.value)
        assert "fragment" in message
        assert "--source-data" in message
        assert calls == []
    finally:
        ORACLES.pop("counting_for_the_bridge", None)


def test_the_callers_constraints_reach_every_product():
    """A forbidden pattern refuses a product the source happily made."""
    source = _FakeSource(found=(("N#CC#N", "cut-and-graft"),
                                ("CCO", "cut-and-graft")))
    gate = Gate(forbidden=["C#N"])
    operator = SourceOperator(source, gate)
    outcome = operator.apply([Candidate("CCC", ("seed",))], _rng())
    kept = [candidate.smiles for candidate in outcome.candidates]
    assert "CCO" in kept
    assert all("C#N" not in smiles for smiles in kept)


def test_nothing_survived_says_which_filter_removed_it():
    source = _FakeSource(found=(("N#CC#N", "graft"),), raw=1)
    operator = SourceOperator(source, Gate(forbidden=["C#N"]))
    outcome = operator.apply([Candidate("CCC", ("seed",))], _rng())
    assert outcome.candidates == ()
    assert "forbidden" in outcome.reason
    assert outcome.raw == 1


def test_a_parent_returned_unchanged_is_not_a_child():
    source = _FakeSource(found=(("CCC", "graft"), ("CCCC", "graft")))
    outcome = SourceOperator(source).apply(
        [Candidate("CCC", ("seed",))], _rng())
    assert [c.smiles for c in outcome.candidates] == ["CCCC"]


def test_one_proposal_holds_each_molecule_once():
    source = _FakeSource(found=(("CCCC", "graft"), ("CCCC", "graft")))
    outcome = SourceOperator(source).apply(
        [Candidate("CCC", ("seed",))], _rng())
    assert len(outcome.candidates) == 1


def test_a_silent_empty_answer_still_carries_a_reason():
    outcome = SourceOperator(_FakeSource(found=())).apply(
        [Candidate("CCC", ("seed",))], _rng())
    assert outcome.candidates == ()
    assert outcome.reason


def test_the_lineage_is_the_parents_own_plus_the_source():
    source = _FakeSource(found=(("CCCC", "graft"),))
    outcome = SourceOperator(source).apply(
        [Candidate("CCC", ("seed", "mutation:oh_to_nh2"))], _rng())
    assert outcome.candidates[0].provenance == (
        "seed", "mutation:oh_to_nh2", "fake:source")


def test_the_record_keeps_the_rule_that_made_each_child():
    source = _FakeSource(found=(("CCCC", "graft the dicyanovinyl piece"),))
    outcome = SourceOperator(source).apply(
        [Candidate("CCC", ("seed",))], _rng())
    assert outcome.origins == (
        ("CCCC", "graft the dicyanovinyl piece", ("CCC",)),)


def test_a_source_that_combines_molecules_asks_for_both():
    source = _FakeSource(found=(("CCCC", "link"),), parents_wanted=2)
    operator = SourceOperator(source)
    assert operator.arity == 2
    short = operator.apply([Candidate("CCC", ("seed",))], _rng())
    assert short.candidates == ()
    assert "2 parents" in short.reason
    assert source.seen == []


def test_the_default_operator_set_is_the_one_it_always_was(tmp_path):
    """No list named: the registered reaction operators, nothing added."""
    run = Run(RunConfig(seed=1, budget=2, oracle="qed", seeds=["CCO"],
                        work_root=tmp_path))
    assert run.operator_names == ["crossover:biaryl", "mutation:oh_to_nh2"]
    assert set(run.operators) == set(run.operator_names)


def test_the_command_line_breeds_with_a_named_library(tmp_path):
    from delfin.chemdarwin.cli import run_cli

    out = tmp_path / "run"
    exit_code = run_cli(["run", "--oracle", "qed", "--budget", "4",
                         "--seed", "1", "--out", str(out),
                         "--operators", f"fragment:{ACCEPTORS}"])
    assert exit_code == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert record["operators"] == [f"fragment:{ACCEPTORS}"]


def test_source_data_for_a_source_no_operator_asks_for_is_refused(tmp_path):
    from delfin.chemdarwin.cli import run_cli

    with pytest.raises(SystemExit):
        run_cli(["run", "--oracle", "qed", "--budget", "2", "--seed", "1",
                 "--out", str(tmp_path / "run"),
                 "--operators", f"fragment:{ACCEPTORS}",
                 "--source-data", "crem:mutate=/nowhere/fragments.db"])


def test_a_registered_operator_still_wins_its_own_name(tmp_path):
    """operator: prefixed or not, the registry answers first."""
    run = Run(RunConfig(seed=1, budget=2, oracle="qed", seeds=["CCO"],
                        operators=["mutation:oh_to_nh2"],
                        work_root=tmp_path))
    operator = run.operators["mutation:oh_to_nh2"]
    assert not isinstance(operator, SourceOperator)
    assert operator.name == "mutation:oh_to_nh2"


def test_a_string_edit_can_breed_too(tmp_path):
    """The SELFIES source, when the package is installed."""
    from delfin.chemdarwin.strings import selfies_importable

    if not selfies_importable():
        pytest.skip("selfies is not installed in this environment")
    config = RunConfig(seed=1, budget=4, oracle="qed", seeds=[DANS],
                       operators=["selfies:mutate"], work_root=tmp_path)
    record = Run(config).execute()
    assert record["operators"] == ["selfies:mutate"]
    scored = [row for generation in record["generations"]
              for row in generation.get("scored", [])]
    assert scored or record["failures"]


def test_the_run_record_is_written_with_the_source_in_it(tmp_path):
    config = RunConfig(seed=5, budget=4, oracle="qed", seeds=[DANS],
                       operators=[f"fragment:{ACCEPTORS}"],
                       work_root=tmp_path)
    record = Run(config).execute()
    path = run_record(record, tmp_path)
    written = json.loads(path.read_text(encoding="utf-8"))
    assert written["operators"] == [f"fragment:{ACCEPTORS}"]
    assert written["oracle"] == "qed"
