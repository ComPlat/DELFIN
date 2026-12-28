"""A model is a space source through a CONTRACT, not through an import.

Red on the base ``wave/cd-w6/zz-land`` (b563afe0a) and on the commit before
this one: there is no :mod:``delfin.chemdarwin.models`` and
``get_source("model:command")`` raises ``KeyError``.

Scaffold decoration, linker design, flow networks and sequence models all
answer the question a rule answers -- given a molecule, propose related ones
-- and all of them carry weights whose licence is decided per file, not per
package. DELFIN therefore embeds none of them. The caller names a PROGRAM
and DELFIN runs it:

    <command> --smiles <SMILES> --count <N> --seed <INT> [--weights <PATH>]

one SMILES per line on stdout, exit 0. Nothing is downloaded, no model file
is read here, and the record carries the command and its digest beside the
weights path and ITS digest -- so a space says which model produced it.

The whole suite runs against programs it writes itself: a model source must
be testable without a GPU, a checkpoint or a network, or it is a seam
nobody can check. What the tests pin is the contract and the guards: argv
and never a shell, no credential in the child's environment, a bounded time
and a bounded output, and every proposal through the same gate as a rule's.
"""
from __future__ import annotations

import json
import random
import sys

import pytest

pytest.importorskip("rdkit", reason="the space canonicalises with RDKit")

SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
OTHER = "CN(C)c1ccc(/C=C/c2ccc(C#N)cc2)cc1"


def _program(tmp_path, body: str, name: str = "model.py"):
    """A model program the test writes, run by this interpreter."""
    path = tmp_path / name
    path.write_text(f"#!{sys.executable}\n" + body, encoding="utf-8")
    path.chmod(0o755)
    return path


def _space_module():
    from delfin.chemdarwin import space
    return space


def _candidate(smiles: str):
    from delfin.chemdarwin.space import Candidate
    return Candidate(smiles=smiles, provenance=("seed",))


def _build(source, gate=None, seed: str = SEED):
    space = _space_module()
    return space.build_space([seed], [source], space.get_strategy("exhaustive"),
                             depth=1, rng=random.Random(0), gate=gate)


def test_a_source_without_a_command_is_refused_before_any_work():
    space = _space_module()
    source = space.get_source("model:command")
    assert "model:command" in space.source_names()
    assert source.needs_data and "--source-data" in source.needs_data
    with pytest.raises(ValueError) as caught:
        _build(source)
    assert "model:command" in str(caught.value)


def test_a_command_that_is_not_an_executable_file_is_refused_at_selection(
        tmp_path):
    """The definition's mistake is answered by the definition, with the path."""
    space = _space_module()
    missing = tmp_path / "nowhere.py"
    with pytest.raises(ValueError) as caught:
        space.get_source("model:command",
                         {"model:command": str(missing)})
    assert "is not a file" in str(caught.value)
    plain = tmp_path / "plain.py"
    plain.write_text("print('CCO')\n", encoding="utf-8")
    plain.chmod(0o644)
    with pytest.raises(ValueError) as caught:
        space.get_source("model:command", {"model:command": str(plain)})
    assert "not executable" in str(caught.value)


def test_the_program_proposes_and_the_record_names_what_ran(tmp_path):
    space = _space_module()
    program = _program(tmp_path, f"print({OTHER!r})\nprint('CCO')\n")
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    built = _build(source)
    assert OTHER in built.entries, sorted(built.entries)
    origin = built.entries[OTHER]["origin"]
    assert origin.source == "model:command"
    assert origin.rule.startswith("model model.py @seed "), origin.rule
    row = space.space_record(built, {})["sources"][0]
    assert row["file"] == str(program)
    assert len(row["sha256"]) == 64
    assert row["weights"] is None
    assert "--smiles" in row["contract"]


def test_the_weights_path_is_handed_over_and_recorded_with_its_digest(
        tmp_path):
    """DELFIN never opens the weights: it passes the path and hashes the
    bytes, so the record says WHICH model ran without reading the model."""
    space = _space_module()
    weights = tmp_path / "prior.ckpt"
    weights.write_bytes(b"not a real checkpoint, but real bytes")
    seen = tmp_path / "argv.json"
    program = _program(tmp_path, (
        "import json, sys\n"
        f"open({str(seen)!r}, 'w').write(json.dumps(sys.argv[1:]))\n"
        f"print({OTHER!r})\n"))
    source = space.get_source("model:command",
                              {"model:command": str(program),
                               "model:weights": str(weights)})
    built = _build(source)
    assert OTHER in built.entries
    argv = json.loads(seen.read_text(encoding="utf-8"))
    assert "--weights" in argv
    assert argv[argv.index("--weights") + 1] == str(weights)
    assert argv[argv.index("--smiles") + 1] == SEED, (
        "the parent is one argv item, whatever characters it carries")
    assert "--seed" in argv and "--count" in argv
    row = space.space_record(built, {})["sources"][0]
    assert row["weights"] == str(weights)
    assert len(row["weights_sha256"]) == 64


def test_the_program_never_sees_a_credential(monkeypatch, tmp_path):
    """A model program is not a place for an API key.

    The child keeps what it needs to run (PATH) and loses every variable
    whose name looks like a credential.
    """
    space = _space_module()
    monkeypatch.setenv("DELFIN_TEST_API_KEY", "secret-value")
    monkeypatch.setenv("DELFIN_TEST_SESSION", "secret-session")
    monkeypatch.setenv("DELFIN_TEST_PLAIN", "ordinary")
    seen = tmp_path / "env.json"
    program = _program(tmp_path, (
        "import json, os, sys\n"
        f"open({str(seen)!r}, 'w').write(json.dumps(sorted(os.environ)))\n"
        f"print({OTHER!r})\n"))
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    _build(source)
    names = json.loads(seen.read_text(encoding="utf-8"))
    assert "DELFIN_TEST_API_KEY" not in names
    assert "DELFIN_TEST_SESSION" not in names
    assert "DELFIN_TEST_PLAIN" in names, (
        "an ordinary variable is kept; a model needs its environment")
    assert "PATH" in names


def test_a_program_that_exits_non_zero_is_a_named_refusal(tmp_path):
    space = _space_module()
    program = _program(tmp_path, (
        "import sys\n"
        "sys.stderr.write('no checkpoint found\\n')\n"
        "sys.exit(3)\n"))
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    outcome = source.propose([_candidate(SEED)], random.Random(0))
    assert not outcome.found
    assert "exited 3" in outcome.reason, outcome.reason
    assert "no checkpoint found" in outcome.reason


def test_a_program_that_does_not_finish_is_bounded_by_the_timeout(tmp_path):
    """A hung model is a refusal with a number in it, not a hung build."""
    from delfin.chemdarwin.space import ModelSource

    program = _program(tmp_path, "import time\ntime.sleep(30)\n")
    source = ModelSource("command", str(program), timeout_s=1)
    outcome = source.propose([_candidate(SEED)], random.Random(0))
    assert not outcome.found
    assert "did not finish within 1 s" in outcome.reason, outcome.reason


def test_a_program_that_prints_nothing_is_a_refusal_naming_the_contract(
        tmp_path):
    space = _space_module()
    program = _program(tmp_path, "pass\n")
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    outcome = source.propose([_candidate(SEED)], random.Random(0))
    assert not outcome.found
    assert "printed nothing" in outcome.reason
    assert "--smiles" in outcome.reason, "the refusal quotes the contract"


def test_what_a_model_proposes_passes_the_same_gate_as_everything_else(
        tmp_path):
    """A model is not trusted more than a rule: the caller's constraints
    apply to its output, and the record counts what they removed."""
    space = _space_module()
    program = _program(tmp_path, (
        f"print({OTHER!r})\n"
        "print('CN(C)c1ccc(/C=C/c2ccc(C(F)(F)F)cc2)cc1')\n"))
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    built = _build(source, gate=space.Gate(forbidden=["[#6]-[F]"]))
    assert OTHER in built.entries
    assert "CN(C)c1ccc(/C=C/c2ccc(C(F)(F)F)cc2)cc1" not in built.entries
    row = space.space_record(built, {})["sources"][0]
    assert row["blocked"] == 1, row


def test_a_sentence_that_starts_like_a_molecule_is_not_a_molecule(tmp_path):
    """MEASURED 2026-12-26, and the reason the contract is parsed at all.

    A program that printed "I could not sample anything" put IODINE into
    the space: SMILES allows a title after the molecule, so RDKit read the
    first token as the molecule and the rest as its name. A line that is
    not one token does not answer the contract and is dropped, which is the
    only place the difference between a molecule and a sentence that starts
    like one can be told.
    """
    space = _space_module()
    program = _program(tmp_path, (
        "print('I could not sample anything')\n"
        f"print({OTHER!r})\n"))
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    built = _build(source)
    assert set(built.entries) == {SEED, OTHER}, (
        "the sentence is not in the space, under any reading")


def test_a_program_that_only_prints_prose_is_a_refusal_naming_the_contract(
        tmp_path):
    space = _space_module()
    program = _program(tmp_path, "print('no samples today, sorry')\n")
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    outcome = source.propose([_candidate(SEED)], random.Random(0))
    assert not outcome.found
    assert "none of them one SMILES" in outcome.reason, outcome.reason

def test_a_seed_that_is_a_sentence_is_refused_rather_than_read_as_iodine(
        tmp_path):
    """The same reading the model contract guards against, at the seed.

    SMILES allows a title after the molecule, so "I could not sample
    anything" parses as iodine, and a space would be built around iodine
    without a word about it. A seed is a molecule, not a molecule and a
    label.
    """
    space = _space_module()
    program = _program(tmp_path, f"print({OTHER!r})\n")
    source = space.get_source("model:command",
                              {"model:command": str(program)})
    with pytest.raises(ValueError) as caught:
        space.build_space(["I could not sample anything"], [source],
                          space.get_strategy("exhaustive"), depth=1,
                          rng=random.Random(0))
    assert "whitespace" in str(caught.value)
    assert "first token" in str(caught.value)
