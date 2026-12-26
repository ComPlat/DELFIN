"""The land gate's mutation proof and a program's main block.

Two defects, measured on 2026-12-25 in two runs whose proof could never stand:

* ``landcheck.mutants`` negated every added ``if``, ``if __name__ ==
  "__main__":`` included. A test module that imports such a module at top
  level then ran ``main()`` with pytest's own argv during collection;
  argparse exited, pytest exited 3, and the mutant had no verdict. That
  landed in ``mutants_unmeasured`` and the proof answered "the mutation gate
  did not run whole" whatever the tests did. The main block (guard and body)
  runs only as a program, so it yields no mutant now; every other added
  decision still does;
* a mutant with no verdict was never named to the builder:
  ``proof_steps.fixable`` dropped the line, so the member read only "the
  mutation gate did not run whole", with no file:line. A crashed mutant is
  now served with its file:line, its kind, its reason and one sentence of
  guidance; a timeout (the host's load) stays unmeasured.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_a_refactor_lands_on_its_mutation_proof import _verdict_pytest  # noqa: E402
from test_the_harness_runs_the_landers_self_check import Repo  # noqa: E402

from delfin.agent.swarm import builder_proof, landcheck, proof_steps  # noqa: E402


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


#: A program: one decision, then a main block (lines 11-12).
CLI = '''\
import argparse


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=3)
    if ap.parse_args(argv).limit > 5:
        return 1
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
'''

#: Imports the program at top level, as the two refused runs did.
CLI_TEST = '''\
from delfin.cli import main


def test_a_limit_above_five_is_refused():
    assert main(["--limit", "6"]) == 1


def test_a_limit_of_five_passes():
    assert main(["--limit", "5"]) == 0
'''

GUARD = (11, 12)


@pytest.mark.parametrize("guard", ['__name__ == "__main__"', "'__main__' == __name__"])
def test_the_main_block_yields_no_mutant_and_other_ifs_still_do(repo, guard):
    """Red on main: a negate_condition mutant on line 11 and a drop_raise on
    line 12, neither of which a test that imports the module can observe."""
    repo.change("delfin/cli.py", CLI.replace('__name__ == "__main__"', guard))
    repo.change("tests/test_cli.py", CLI_TEST)
    repo.commit()
    got = landcheck.mutants(repo.wt, repo.base)
    lines = {m["line"] for m in got if m["file"] == "delfin/cli.py"}
    assert not lines & set(GUARD), got
    kinds = {m["kind"] for m in got if m["line"] == 7}
    assert {"negate_condition", "swap_operator"} <= kinds, got


def test_a_bundle_with_a_main_block_gets_a_whole_mutation_run(repo):
    """Red on main: the negated guard crashed collection (no verdict) and the
    dropped ``raise SystemExit(main())`` survived; now every mutant drawn is
    killed and none is unmeasured."""
    repo.change("delfin/cli.py", CLI)
    repo.change("tests/test_cli.py", CLI_TEST)
    repo.commit()
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_verdict_pytest,
                           cage=(True, ""))
    assert not result.get("mutants_unmeasured"), result.get("mutants_unmeasured")
    assert not result.get("survived"), result.get("survived")
    assert result["mutants_applied"] >= 2 and len(result["killed"]) == \
        result["mutants_applied"], result["killed"]


def _shape(why: str) -> dict:
    return {"added_tests": ["tests/test_a.py::test_x"],
            "tests": ["tests/test_a.py::test_x"], "added_not_green_on_head": [],
            "own": [], "not_red": [], "survived": [], "red_on_base": "missing",
            "killed": [{"file": "delfin/a.py", "line": n} for n in (1, 2, 3)],
            "mutants_applied": 4,
            "mutants_unmeasured": [{"file": "delfin/a.py", "line": 4,
                                    "kind": "negate_condition", "why": why}]}


def test_a_crashed_mutant_is_served_to_the_builder_with_its_file_and_line(
        tmp_path, monkeypatch):
    """Red on main: ``fixable`` was empty, so ``_serve`` let the final through
    with "proof not measured" and the member never saw delfin/a.py:4."""
    result = _shape("mutant: pytest exited 3, which is not a finished run")
    fixable = proof_steps.fixable(result)
    named = [f for f in fixable if "delfin/a.py:4 negate_condition" in f]
    assert named and "pytest exited 3" in named[0], fixable
    assert proof_steps.CRASHED_MUTANT_HINT in fixable, fixable
    assert not any("delfin/a.py:4" in f for f in proof_steps.unmeasured(result))

    notes: list[str] = []
    monkeypatch.setattr(builder_proof.wave, "run_dir", lambda run: tmp_path)
    monkeypatch.setattr(builder_proof.wave, "_member_file", lambda wt, rel: False)
    monkeypatch.setattr(builder_proof.wave, "record", lambda *a, **k: None)
    monkeypatch.setattr(builder_proof.wave, "resume",
                        lambda run, tid, note, **_: notes.append(note) or
                        {"resumed": True})
    monkeypatch.setattr(builder_proof, "_wait_s", lambda: 1.0)
    row, _ = builder_proof._serve("r", "arm-1", tmp_path,
                                  {"fixable": fixable, "unmeasured": []}, "")
    assert row and row["did"] == "builder proof findings", row
    assert len(notes) == 1 and "delfin/a.py:4 negate_condition" in notes[0], notes
    assert "moves into the test function" in notes[0], notes[0]


def test_a_timed_out_mutant_stays_unmeasured_not_the_builders():
    """A timeout measures the host's load: it is not served as fixable, and
    the proof still does not stand on it."""
    result = _shape("mutant: the run did not finish within its 300 s")
    assert proof_steps.fixable(result) == []
    assert any("delfin/a.py:4" in f for f in proof_steps.unmeasured(result))
