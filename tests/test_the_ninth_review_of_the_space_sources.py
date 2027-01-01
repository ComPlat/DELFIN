"""The ninth review of the ChemDarwin sources: six defects, one file.

Each test here is RED on the tree this file arrived with: the defect it
names was found by review of the source bridge (the sources as operators,
the model contract, the sampling strategy) and the production fix is in the
same commit. Where a fix is a one-line precedence change, the test says
which mutation of the production code brings it back.

The order is the order of severity the review gave: a record that can name
the wrong parent or the wrong bytes first, a refusal that hides a working
feature second, a bound that does not bind third.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import pytest

from delfin.chemdarwin.cli import run_cli
from delfin.chemdarwin.space import (
    FragmentSource,
    Gate,
    RandomSampleStrategy,
    RuleSetSource,
    SourceOperator,
    build_space,
    get_source,
)
from delfin.chemdarwin.types import Candidate


def _rule_file(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "rules.txt"
    path.write_text(text, encoding="utf-8")
    return path


DANS = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
ACCEPTORS = "delfin/chemdarwin/libraries/nlo_acceptors.txt"


# --- 3. the record names the method and the constraints --------------------

def test_the_run_record_names_the_data_and_the_constraints(tmp_path: Path):
    """A scored child must be traceable to the bytes that made it.

    The run carried the source's path, its digest and the caller's
    constraints into execution and into nothing else: the record named
    ``fragment:<path>`` and no digest, so a reader could not tell which
    library a measured molecule came from once the file had moved on, nor
    what the run forbade.

    Mutation that brings the defect back: dropping the ``sources`` or
    ``constraints`` keys from ``Run.record``.
    """
    import hashlib

    from delfin.chemdarwin.run import Run, RunConfig

    config = RunConfig(seed=1, budget=6, oracle="qed", seeds=[DANS],
                       operators=[f"fragment:{ACCEPTORS}"],
                       forbidden=["[F]"], protected=["[N;X3]"],
                       work_root=tmp_path, mode="archive",
                       archive_axes=["heavy_atoms"], archive_bins=32)
    record = Run(config).execute()
    provenance = record["sources"][f"fragment:{ACCEPTORS}"]
    assert provenance["file"] == ACCEPTORS
    assert provenance["sha256"] == hashlib.sha256(
        Path(ACCEPTORS).read_bytes()).hexdigest()
    assert record["constraints"] == {"forbidden": ["[F]"],
                                     "protected": ["[N;X3]"]}


def test_a_scored_child_names_the_transformation_that_made_it(
        tmp_path: Path):
    """The operator name is the method; the rule is what it did.

    Mutation that brings the defect back: dropping the ``rule`` key from
    the scored child, which leaves the record with the library's name and
    no way to say which piece was grafted where.
    """
    from delfin.chemdarwin.run import Run, RunConfig

    config = RunConfig(seed=1, budget=6, oracle="qed", seeds=[DANS],
                       operators=[f"fragment:{ACCEPTORS}"],
                       work_root=tmp_path, mode="archive",
                       archive_axes=["heavy_atoms"], archive_bins=32)
    record = Run(config).execute()
    children = [row for generation in record["generations"]
                for row in generation.get("scored", [])]
    assert children, record["failures"]
    assert any(child.get("rule") for child in children), (
        f"no scored child names its transformation: "
        f"{[sorted(child) for child in children]}")


def test_a_run_without_sources_records_neither_key(tmp_path: Path):
    """CONTROL. The two keys above are absent where there is nothing to say.

    A record that grew two empty keys for every existing run would change
    the bytes of every record this package has ever written.
    """
    from delfin.chemdarwin.run import Run, RunConfig

    record = Run(RunConfig(seed=1, budget=2, oracle="qed", seeds=["CCO"],
                           work_root=tmp_path)).execute()
    assert "sources" not in record
    assert "constraints" not in record


# --- 1. the parents a two-parent rule reports ------------------------------

def test_a_two_parent_rule_names_the_molecule_it_was_applied_to():
    """The engine reports the PARTNER; the seed took part as well.

    Mutation that brings the defect back: dropping ``seed.smiles`` from the
    participants in ``RuleSetSource.propose``.
    """
    # built in the test body so the file is self-contained
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path = _rule_file(Path(tmp), "[O;H1:1].[N;H2:2]>>[O:1][N:2]\n")
        source = RuleSetSource(path)
        parents = (Candidate(smiles="CCO"), Candidate(smiles="CN"))
        outcome = source.propose(parents, random.Random(1))
        assert outcome.found, outcome.reason
        for entry in outcome.found:
            assert len(entry) == 3, entry
            took_part = entry[2]
            assert "CCO" in took_part, (
                f"{entry[0]} was made from CCO and {took_part} does not say "
                f"so; the record would name the partner as the only parent")


def test_a_protected_group_of_the_primary_parent_is_checked():
    """The gate must ask the molecule the operator was applied to.

    Mutation that brings the defect back: gating on ``took_part[0]``
    (the source's own answer) instead of the primary parent.
    """
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path = _rule_file(Path(tmp), "[O;H1:1].[N;H2:2]>>[O:1][N:2]\n")
        operator = SourceOperator(RuleSetSource(path),
                                  Gate(forbidden=(), protected=("[O;H1]",)))
        outcome = operator.apply(
            (Candidate(smiles="CCO"), Candidate(smiles="CN")),
            random.Random(1))
        assert not outcome.candidates, (
            f"{[c.smiles for c in outcome.candidates]} consumed the "
            f"protected alcohol of CCO and the gate admitted it")
        assert "[O;H1]" in (outcome.reason or ""), outcome.reason


# --- 2. the digest is of the bytes the pieces came from --------------------

def test_a_fragment_library_is_read_once(tmp_path: Path, monkeypatch):
    """Pieces, directive and digest from ONE read, not three.

    Mutation that brings the defect back: constructing the source from
    ``load_fragment_file`` + ``load_attachment_pattern`` +
    ``fragment_file_digest``, which read the path three times and can see
    three different files.
    """
    library = tmp_path / "pieces.txt"
    library.write_text("# attach: [c]\n[*:1]F\n", encoding="utf-8")
    reads: list[str] = []
    real_bytes = Path.read_bytes
    real_text = Path.read_text

    def counting_bytes(self, *a, **k):
        if self == library:
            reads.append("bytes")
        return real_bytes(self, *a, **k)

    def counting_text(self, *a, **k):
        if self == library:
            reads.append("text")
        return real_text(self, *a, **k)

    monkeypatch.setattr(Path, "read_bytes", counting_bytes)
    monkeypatch.setattr(Path, "read_text", counting_text)
    source = FragmentSource(library)
    assert reads == ["bytes"], (
        f"the library was read {len(reads)} times ({reads}); the digest in "
        f"the record can then name bytes the pieces never came from")
    digest = source.record_provenance["sha256"]
    import hashlib
    assert digest == hashlib.sha256(
        real_bytes(library)).hexdigest()


def test_a_fragment_library_line_is_bounded(tmp_path: Path):
    """An unbounded line is an unbounded parse (measured past 8 GiB).

    Mutation that brings the defect back: removing the length check from
    the library parser, which the rule loader has carried since the review
    that measured it.
    """
    from delfin.chemdarwin.fragments import FragmentFileError
    from delfin.chemdarwin.rules import MAX_RULE_LINE_BYTES

    library = tmp_path / "huge.txt"
    library.write_text("[*:1]" + "C" * (MAX_RULE_LINE_BYTES + 1) + "\n",
                       encoding="utf-8")
    with pytest.raises(FragmentFileError) as caught:
        FragmentSource(library)
    assert "huge.txt:1" in str(caught.value), caught.value
    assert str(MAX_RULE_LINE_BYTES) in str(caught.value), caught.value


# --- 5. the output bound binds the read, not the aftermath -----------------

def test_an_over_long_model_output_is_refused_without_being_read(
        tmp_path: Path):
    """The bound stops the READ; it is not a measurement after the fact.

    The program prints more than the contract allows and then sleeps far
    past the call's own timeout. A reader that buffers everything first
    (``capture_output=True``) waits for the whole sleep and holds what was
    printed; a bounded read refuses as soon as the limit is passed.

    Mutation that brings the defect back: reading the program's output with
    ``subprocess.run(..., capture_output=True)`` and checking the length
    afterwards.
    """
    import time

    from delfin.chemdarwin.models import MAX_OUTPUT_BYTES, run_model

    program = tmp_path / "flood.py"
    program.write_text(
        f"#!{sys.executable}\n"
        f"import sys, time\n"
        f"sys.stdout.write('C' * {MAX_OUTPUT_BYTES + 1000})\n"
        f"sys.stdout.flush()\n"
        f"time.sleep(120)\n", encoding="utf-8")
    program.chmod(0o755)
    started = time.monotonic()
    lines, dropped, reason = run_model(
        str(program), "CCO", count=1, seed=1, timeout_s=60)
    elapsed = time.monotonic() - started
    assert lines == [] and dropped == 0
    assert "printed more than" in reason, reason
    assert elapsed < 20, (
        f"the refusal took {elapsed:.1f} s: the output was buffered to the "
        f"end instead of read up to the limit")


def test_a_loud_standard_error_does_not_break_the_contract(tmp_path: Path):
    """A program may warn at length; the reason quotes a bounded head.

    Mutation that brings the defect back: capturing standard error into
    this process instead of a file, which holds everything the program
    printed before the first line can be quoted.
    """
    from delfin.chemdarwin.models import MAX_STDERR_BYTES, run_model

    program = tmp_path / "loud.py"
    program.write_text(
        f"#!{sys.executable}\n"
        f"import sys\n"
        f"sys.stderr.write('x' * 1000001)\n"
        f"print('CCN')\n", encoding="utf-8")
    program.chmod(0o755)
    lines, dropped, reason = run_model(
        str(program), "CCO", count=1, seed=1, timeout_s=60)
    assert lines == ["CCN"], (lines, reason)
    assert reason == ""
    program.write_text(
        f"#!{sys.executable}\n"
        f"import sys\n"
        f"sys.stderr.write('y' * 1000001)\n"
        f"sys.exit(3)\n", encoding="utf-8")
    program.chmod(0o755)
    lines, dropped, reason = run_model(
        str(program), "CCO", count=1, seed=1, timeout_s=60)
    assert lines == []
    assert "exited 3" in reason, reason
    assert len(reason) < MAX_STDERR_BYTES + 500, len(reason)


# --- 4. a sampled build says it sampled ------------------------------------

def test_a_sampled_build_that_runs_dry_still_says_it_sampled():
    """``no_new_molecules`` must not overwrite the incompleteness.

    Mutation that brings the defect back: removing the ``sampled`` branch
    from the empty-frontier stop.
    """
    space = build_space(
        seeds=["CC", "CCO"],
        sources=[get_source("operator:mutation:oh_to_nh2")],
        depth=2,
        strategy=RandomSampleStrategy(1),
        rng=random.Random(1),
    )
    assert space.stopped == "sampled", (
        f"the build drew 1 of a 2-molecule shell and stopped as "
        f"{space.stopped!r}; a sampled space is never a complete one")


# --- 6. the model source through the command line --------------------------

def test_the_space_verb_reaches_a_model_source(tmp_path: Path):
    """``model:weights`` is a DATA key, never a source to construct.

    Mutation that brings the defect back: adding the weights key to the
    list the loop constructs sources from.
    """
    program = tmp_path / "model.sh"
    program.write_text(
        f"#!{sys.executable}\nimport sys\nsys.stdin.read()\n"
        f"print('CCN')\n", encoding="utf-8")
    program.chmod(0o755)
    out = tmp_path / "space"
    rc = run_cli(["space", "--seed", "CCO",
                  "--source", "model:command",
                  "--source-data", f"model:command={program}",
                  "--out", str(out), "--depth", "1"])
    assert rc == 0, "the model source is advertised and cannot be reached"
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    assert "model:command" in json.dumps(record)
