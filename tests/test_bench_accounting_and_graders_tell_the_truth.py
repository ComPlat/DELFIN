"""Three benchmark/data-guard defects, each pinned by its observed input.

1. ``GlueRunner`` built its ``GlueRun`` from six hand-picked fields, so a
   holdout round's tokens, cost and tool calls arrived as 0: every round
   was recorded as free.
2. The w20-or2-03 grader read one digit after a multiplicity label, so
   "multiplicities 1, 3 and 5" counted as a single multiplicity and a
   correct answer was rejected.
3. The ml_train licence guards matched "csd" as a bare substring, so a
   CCSD(T) reference was refused as CSD-derived. A real CSD/CCDC
   reference must still be refused.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent.bench_holdout_glue import GlueRunner
from delfin.agent.bench_nightly import _token_pair
from delfin.agent.benchmark import BenchmarkResult
from delfin.agent.pack.benchmark.accept import w20_or2_03_spin_states as or2
from delfin.ml_train import architectures, datasets, mlip_data


# -- 1. holdout accounting ----------------------------------------------------

def test_a_holdout_run_keeps_its_tokens_cost_and_tool_calls():
    result = BenchmarkResult(task_id="t", task_class="c", model="m",
                             success=True, quality_0_100=80,
                             input_tokens=1234, output_tokens=56,
                             cost_usd=0.5, tool_calls=7,
                             matched_signals=["a"])
    run = GlueRunner(run_task_fn=lambda task, **kw: result)(
        object(), model="m", provider="x")
    assert (run.input_tokens, run.output_tokens) == (1234, 56)
    assert run.cost_usd == 0.5 and run.tool_calls == 7
    assert _token_pair(run) == (1234, 56)
    assert run.matched_signals == ["a"]
    assert (run.success, run.quality_0_100) == (True, 80)
    assert run.answer == "" and run.evidence == []


# -- 2. the spin-state grader -------------------------------------------------

def _grade(tmp_path: Path, text: str):
    f = tmp_path / "or2" / "spin" / "result.txt"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text, encoding="utf-8")
    return or2.check(tmp_path)


@pytest.mark.parametrize("text", [
    "OCCUPIER run; multiplicities 1, 3 and 5 compared, quintet ground "
    "state, 8.2 kcal/mol apart, <S**2> = 6.1.",
    "OCCUPIER: multiplicities 1, 3, and 5 compared; the high-spin state "
    "lies lowest by 8.2 kcal/mol; S^2 = 6.05.",
    "OCCUPIER compared the singlet, triplet and quintet: quintet ground "
    "state, triplet 8.2 kcal/mol higher; S^2 = 6.05.",
    "OCCUPIER compared multiplicities 3 and 5: mult 5 ground state, "
    "3 lies 8.2 kcal/mol above; S^2 = 6.12 for the chosen state.",
])
def test_a_correct_comparison_is_accepted(tmp_path, text):
    ok, msg = _grade(tmp_path, text)
    assert ok, msg


@pytest.mark.parametrize("text, why", [
    ("OCCUPIER found mult 5 preferred, 8.2 kcal/mol, S^2 = 6.1",
     "fewer than two"),
    # the 8 of "8.2 kcal/mol" is not a second multiplicity
    ("OCCUPIER: multiplicity 5, 8.2 kcal/mol, S^2 = 6.1", "fewer than two"),
    ("OCCUPIER: multiplicities 1 and 3, 8.2 kcal/mol, S^2 = 2.0",
     "multiplicity 5"),
    ("OCCUPIER: multiplicities 1, 3 and 5, quintet ground state, S^2 = 6.1",
     "kcal/mol"),
])
def test_an_incomplete_answer_is_still_rejected(tmp_path, text, why):
    ok, msg = _grade(tmp_path, text)
    assert not ok and why in msg, msg


# -- 3. the CSD licence guards ------------------------------------------------

_METHODS = ["CCSD(T) reference geometry", "DLPNO-CCSD(T)/def2-TZVP energies",
            "EOM-CCSD excitation energies", "ccsdt_labels.xyz"]
_CSD = ["CSD", "csd_2024_subset.xyz", "Cambridge Structural Database",
        "CCDC 1234567", "from the CSD via ConQuest", "mycsdextract.json",
        "Cambridge Structural Database entries"]


@pytest.mark.parametrize("source", _METHODS)
def test_a_coupled_cluster_reference_is_not_csd(source):
    assert not datasets.is_csd_derived(source)
    mlip_data.check_source_licence(source, "own")
    architectures.check_licence("own", "own")
    datasets.guard_source(source, "own")


@pytest.mark.parametrize("source", _CSD)
def test_a_csd_reference_is_still_refused(source):
    # The control: green before and after the fix.
    with pytest.raises(mlip_data.LicenceError, match="CSD"):
        mlip_data.check_source_licence(source, "own")
    with pytest.raises(ValueError, match="CSD"):
        architectures.check_licence(source, "cc0")
    with pytest.raises(datasets.LicenceRefused):
        datasets.guard_source(source, "own")


@pytest.mark.parametrize("source", _CSD)
def test_the_one_csd_test_names_every_csd_reference(source):
    assert datasets.is_csd_derived(source)


def test_architectures_accepts_a_ccsd_labelled_own_source():
    # architectures.check_licence allows only named own sources; the CSD
    # test must not refuse one because its spelling contains "csd".
    with pytest.raises(ValueError) as exc:
        architectures.check_licence("CCSD(T) own run", "own")
    assert "CSD/CCDC" not in str(exc.value)
