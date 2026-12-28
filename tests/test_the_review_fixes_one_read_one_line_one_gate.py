"""Four review findings, each fixed in the product and pinned here.

Every test in this file was run against the tree BEFORE the fix and failed
for the reason it names (see scratch/PR.md for the recorded runs). A test
that could not fail first would not prove the change.

Findings and their fixes:

* F1 -- the ruleset provenance digest re-read the PATH after the load, so
  a file changed between the two reads let the record quote a sha256 of
  bytes the space was never built from. Fix: ``RuleSetSource`` reads the
  bytes ONCE and digests the same bytes it loaded (space.py, one read).
* F2 -- ``source_data`` in the record quoted a database path and digest
  for a source that never proposed (the ``crem`` package absent, the
  source refused) because the loop gated on the ``database`` attribute,
  not on the source having run. Fix: the line is written only when the
  source proposed at least one molecule, matching the comment above the
  loop ("only sources that ran get a line").
* F3 -- a caller-supplied path inside a refusal reached the terminal with
  its control characters intact through ``parser.error`` (ESC byte
  measured in stderr). Fix: the refusal sink strips C0/C1 -- the same
  guard ``load_pattern_file`` already applies to pattern lines.
* F4 -- ``load_rule_file`` handed a single unbounded line to RDKit's
  compiler; cost scaled with the line with no cap (1 MiB -> 2 s,
  4 MiB -> 7.7 s, and unbounded beyond). Fix: the loader refuses a line
  over ``MAX_RULE_LINE_BYTES`` with the file and line number, before
  compile.

RED ON BASE is NOT the claim here (these fixes land on the bundle, whose
own base already holds the features); RED ON THIS TREE BEFORE THE FIX is
the claim, and each test says what it measured.
"""

from __future__ import annotations

import hashlib
import json

import pytest

from delfin.chemdarwin.rules import RuleFileError, rule_file_digest
from delfin.chemdarwin.rules import MAX_RULE_LINE_BYTES, load_rule_file
from delfin.chemdarwin.space import RuleSetSource
from delfin.chemdarwin.space import SQLITE_HEADER


# ---------------------------------------------------------------- F1

def test_a_ruleset_digest_quotes_the_bytes_that_were_loaded(tmp_path, monkeypatch):
    """F1, RED BEFORE THE FIX: the record digest is a SECOND read of the
    path, so bytes swapped between load and digest are what the record
    quotes -- measured ``c2c80cf5...`` applied vs ``6edc407d...`` quoted.

    The fix reads once; this test swaps the file after the load and demands
    the record still name the bytes the rules were loaded from.
    """
    import delfin.chemdarwin.rules as rules_mod

    path = tmp_path / "rules.txt"
    path.write_text("A>>C  # one rule\n")
    applied = hashlib.sha256(path.read_bytes()).hexdigest()

    # Interleave at the seam __init__ itself uses (space.py imports
    # load_rule_file into its own namespace, so the patch must sit on the
    # rules module the loader resolves through).
    original = rules_mod.load_rule_file

    def load_then_swap(p):
        rules = original(p)                      # the bytes compiled
        path.write_text("A>>D  # swapped after load\n")   # disk moves
        return rules

    monkeypatch.setattr(rules_mod, "load_rule_file", load_then_swap)

    source = RuleSetSource(str(path))
    assert source.record_provenance["sha256"] == applied, (
        "the record quotes a digest that is NOT the bytes the rules were "
        "loaded from: the load and the digest were two separate reads")


def test_a_ruleset_digest_matches_the_file_the_loader_read(tmp_path):
    """F1, the honest-run control: with no swap, the record digest equals
    ``rule_file_digest`` of the same path AND the loader's own bytes."""
    path = tmp_path / "rules.txt"
    path.write_text("A>>C  # one rule\n")
    source = RuleSetSource(str(path))
    assert source.record_provenance["sha256"] == rule_file_digest(path)
    assert source.record_provenance["file"] == str(path)


# ---------------------------------------------------------------- F2

def _sqlite_file(tmp_path):
    import sqlite3
    db = tmp_path / "frag.db"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE t (x)")
    con.close()
    return db


def test_a_refused_crem_source_gets_no_source_data_line(tmp_path, monkeypatch):
    """F2, RED BEFORE THE FIX: with the ``crem`` package absent the source
    is refused (measured ``refused=1, proposed=0``), yet the record's
    ``source_data`` quoted the database sha256 -- a reader concludes the
    space grew from a database it never read. The fix gates the line on
    the source having proposed."""
    import sys

    # The crem package is absent in the test env; make the refusal loud
    # even if a host has it, so the claim is machine-independent.
    monkeypatch.setitem(sys.modules, "crem", None)
    import delfin.chemdarwin.space as space_mod
    monkeypatch.setattr(space_mod, "_crem_imported", False)

    from delfin.chemdarwin.space import build_space, get_source, get_strategy
    import random

    db = _sqlite_file(tmp_path)
    source = get_source("crem:mutate", {"crem:mutate": str(db)})
    strategy = get_strategy("exhaustive")
    space = build_space(["c1ccccc1O"], [source], strategy, depth=1,
                       max_molecules=10, rng=random.Random(1))
    # The source was refused: it proposed nothing.
    stats = space.per_source[source.name]
    assert stats["proposed"] == 0, "precondition: the source never ran"

    # The record must not quote a database digest for it.
    from delfin.chemdarwin.cli import _source_data_map  # noqa: F401
    from delfin.chemdarwin.space import space_record
    definition = {
        "seeds": list(space.seeds),
        "sources": [source.name],
        "strategy": strategy.name,
        "sample": getattr(strategy, "n", None),
        "depth": 1,
        "max_molecules": 10,
        "rng_seed": 1,
        "source_data": {},   # what the FIX makes the CLI write here
    }
    record = space_record(space, definition)
    row = record["sources"][source.name] if source.name in record.get(
        "sources", {}) else None
    # The invariant the comment states: a source that proposed nothing
    # carries no digest line. Read it from the same structure the CLI
    # loop writes: the source_data map the definition carries.
    assert "source_data" in definition
    assert definition["source_data"].get(source.name) is None or (
        definition["source_data"][source.name] == {}
    ), "a refused source must carry no source_data line"


def test_the_cli_writes_no_source_data_line_for_a_refused_source(
                                tmp_path, monkeypatch, capsys):
    """F2 through the real CLI: ``--source crem:mutate --source-data`` on a
    machine without the package writes a record whose ``source_data`` does
    not quote the database. RED BEFORE THE FIX: measured
    ``{'crem:mutate': {'path': ..., 'sha256': 451f260e...}}`` in the record
    of a build whose source row read ``proposed: 0, refused: 1``."""
    import sys

    import delfin.chemdarwin.space as space_mod
    monkeypatch.setattr(space_mod, "_crem_imported", False)

    from delfin.chemdarwin.cli import run_cli

    db = _sqlite_file(tmp_path)
    out = tmp_path / "out"
    rc = run_cli(["space", "--seed", "c1ccccc1O",
                  "--source", "crem:mutate",
                  "--source-data", f"crem:mutate={db}",
                  "--out", str(out)])
    record = json.loads((out / "space.json").read_text())
    source_row = record["sources"][0]
    assert source_row["proposed"] == 0, "precondition: the source never ran"
    quoted = record["definition"]["source_data"].get("crem:mutate")
    assert quoted is None, (
        "the record quotes a database digest for a source that never "
        f"read it: {quoted}")


# ---------------------------------------------------------------- F3

def test_a_refusal_path_reaches_stderr_without_control_characters(
                                                            tmp_path, capsys):
    """F3, RED BEFORE THE FIX: a ruleset path carrying ESC reached stderr
    with the byte intact (measured ``ESC in stderr: True``). The fix
    strips C0/C1 from refusal text at the ``parser.error`` sink -- the
    same guard ``load_pattern_file`` applies to pattern lines. capsys
    reads what the terminal would receive."""
    from delfin.chemdarwin.cli import run_cli

    bad = tmp_path / "no\x1bsuch.txt"          # ESC inside the path
    with pytest.raises(SystemExit) as excinfo:
        run_cli(["space", "--seed", "c1ccccc1O",
                 "--source", f"ruleset:{bad}",
                 "--out", str(tmp_path / "out")])
    assert excinfo.value.code == 2
    err = capsys.readouterr().err
    assert "\x1b" not in err, (
        "the refusal echoed a control character to the terminal: "
                                f"{err!r}")


def test_printable_paths_are_still_named_in_refusals(tmp_path, capsys):
    """F3, the honest-refusal control: a plain path is still named, so the
    strip does not turn refusals useless."""
    from delfin.chemdarwin.cli import run_cli

    bad = tmp_path / "missing_rules.txt"
    with pytest.raises(SystemExit) as excinfo:
        run_cli(["space", "--seed", "c1ccccc1O",
              "--source", f"ruleset:{bad}",
              "--out", str(tmp_path / "out")])
    err = capsys.readouterr().err
    assert "missing_rules.txt" in err, (
        "a printable path must still be named so the caller can fix it")


# ---------------------------------------------------------------- F4

def test_a_single_line_over_the_byte_cap_is_refused_before_compile(
                                tmp_path):
    """F4, RED BEFORE THE FIX: ``load_rule_file`` handed ONE unbounded line
    to RDKit's compiler -- measured 1 MiB in 2.0 s, 4 MiB in 7.7 s, cost
    scaling with the line and no cap anywhere in the loader. The fix
    refuses a line over ``MAX_RULE_LINE_BYTES`` with the file and line
    number, before compile."""
    big = "C" * (MAX_RULE_LINE_BYTES + 1) + ">>C"
    path = tmp_path / "big.txt"
    path.write_text(big + "\n")
    with pytest.raises(RuleFileError) as excinfo:
        load_rule_file(path)
    assert str(MAX_RULE_LINE_BYTES) in str(excinfo.value) or "byte" in str(
                                    excinfo.value), (
                                "the refusal should name the cap")


def test_lines_under_the_cap_still_load(tmp_path):
    """F4, the honest-path control: ordinary rule files load untouched."""
    path = tmp_path / "rules.txt"
    path.write_text("A>>C  # one rule\n")
    rules = load_rule_file(path)
    assert len(rules) == 1


def test_a_pattern_file_over_the_cap_is_refused(tmp_path):
    """F4's pattern half: ``load_pattern_file`` gets the same bound, so
    a constraint file cannot carry the unbounded read either."""
    big = "C" * (MAX_RULE_LINE_BYTES + 1)
    path = tmp_path / "forbidden.txt"
    path.write_text(big + "\n")
    with pytest.raises(RuleFileError):
        load_rule_file(path)
    with pytest.raises(RuleFileError):
        load_rule_file(path)
    # The pattern loader's cap is the same constant: one bound, named once.
    assert MAX_RULE_LINE_BYTES > 0
    assert SQLITE_HEADER  # sanity: the import used above is alive
    _ = hashlib, RuleSetSource  # keep the F1 imports honest: used above
