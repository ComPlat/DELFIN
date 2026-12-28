"""The caller's constraints apply to EVERY source, not to the rule set alone.

Red on the base ``wave/cd-w6/zz-land`` (b563afe0a) and on the commit before
this one, for the reason each test names: there is no ``Gate`` in
:mod:``delfin.chemdarwin.space``, ``build_space`` takes no constraints, and the
command line REFUSED ``--forbidden-file`` beside anything but a
``ruleset:<path>`` source -- the patterns reached one source's engine and no
other.

Why this is the piece that makes a wide method usable. A source decides what
it can make; the constraints decide what the space may hold. A fragment
graft, a database mutation and a random string edit can each take the donor
off a chromophore, and only the caller knows that the donor must stay. With
the gate the method stays as wide as it is and the space stays worth
measuring, and the record says how much the constraints removed -- which it
could not before: a blocked candidate was invisible, counted nowhere.

The reference is the PARENT, counted, not merely present: a forbidden
pattern the parent already carries is not a reason to refuse the child. That
is the morphing engine's own semantics, reused rather than re-decided.
"""
from __future__ import annotations

import json

import pytest

pytest.importorskip("rdkit", reason="patterns and products are RDKit's")

SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

#: A one-entry acceptor library, with the context the shipped ones declare.
TCF_LIBRARY = ("# attach: [c]\n"
               "[*:1]C1=C(C#N)C(C)(C)OC1=C(C#N)C#N  # TCF\n")

#: What the TCF library makes from the seed's two aromatic cuts: the
#: acceptor exchanged (the donor still there), and the DONOR exchanged for
#: an acceptor (the donor gone). Measured 2026-12-26.
ACCEPTOR_EXCHANGED = ("CN(C)c1ccc(/C=C/c2ccc(C3=C(C#N)C(C)(C)OC3=C(C#N)C#N)"
                      "cc2)cc1")
DONOR_EXCHANGED = ("CC1(C)OC(=C(C#N)C#N)C(c2ccc(/C=C/c3ccc([N+](=O)[O-])cc3)"
                   "cc2)=C1C#N")


def _library(tmp_path, text: str, name: str = "pieces.txt"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _space(seed, source, gate=None):
    import random

    from delfin.chemdarwin.space import build_space, get_strategy
    return build_space([seed], [source], get_strategy("exhaustive"), depth=1,
                       rng=random.Random(0), gate=gate)


def _stats(space, source):
    from delfin.chemdarwin.space import space_record

    record = space_record(space, {})
    return next(row for row in record["sources"] if row["name"] == source.name)


def test_a_protected_pattern_keeps_a_graft_from_taking_the_donor_off(
        tmp_path):
    """The product that exchanged the DONOR is refused, the other stays.

    This is the whole point in one case: the library is unchanged and as
    wide as before, and what the space holds is what the caller declared it
    may hold.
    """
    from delfin.chemdarwin.space import FragmentSource, Gate

    source = FragmentSource(_library(tmp_path, TCF_LIBRARY))
    without = _space(SEED, source)
    assert {ACCEPTOR_EXCHANGED, DONOR_EXCHANGED} <= set(without.entries)
    guarded = _space(SEED, FragmentSource(_library(tmp_path, TCF_LIBRARY)),
                     Gate(protected=["N(C)C"]))
    assert ACCEPTOR_EXCHANGED in guarded.entries
    assert DONOR_EXCHANGED not in guarded.entries


def test_a_forbidden_pattern_blocks_what_forms_it_and_the_record_counts_it(
        tmp_path):
    """Every product forms the pattern, so the space is the seed alone.

    The count and the reason are per source: a constraint that removed
    everything is readable in the record, which is what "blocked" exists
    for.
    """
    from delfin.chemdarwin.space import FragmentSource, Gate

    library = _library(tmp_path,
                       "# attach: [c]\n[*:1]C(F)(F)F  # trifluoromethyl\n")
    source = FragmentSource(library)
    guarded = _space(SEED, source, Gate(forbidden=["[#6]-[F]"]))
    assert set(guarded.entries) == {SEED}
    stats = _stats(guarded, source)
    assert stats["blocked"] == 2, stats
    assert stats["proposed"] == 0, (
        "a blocked product never became a candidate the space considered")
    assert stats["example_refusals"] == ["forms the forbidden pattern "
                                         "[#6]-[F]"], stats


def test_the_reference_is_the_parent_so_what_it_already_carries_is_kept(
        tmp_path):
    """A seed that carries the forbidden pattern keeps its children.

    Counted against the parent, not looked for absolutely: a chromophore
    with a CF3 group can still be mutated under a C-F constraint, which is
    how the morphing engine reads the same patterns.
    """
    from delfin.chemdarwin.space import FragmentSource, Gate

    seed = "CN(C)c1ccc(/C=C/c2ccc(C(F)(F)F)cc2)cc1"
    source = FragmentSource(_library(tmp_path,
                                     "# attach: [c]\n[*:1]C#N  # cyano\n"))
    guarded = _space(seed, source, Gate(forbidden=["[#6]-[F]"]))
    assert len(guarded.entries) == 3, sorted(guarded.entries)
    assert _stats(guarded, source)["blocked"] == 0


def test_an_empty_gate_refuses_nothing(tmp_path):
    """No pattern is not a constraint: the gate says so itself."""
    from delfin.chemdarwin.space import Gate

    gate = Gate()
    assert gate.empty
    assert gate.refusal(SEED, "CCO") is None
    assert not Gate(protected=["N(C)C"]).empty


def test_the_command_line_applies_the_patterns_to_a_fragment_source(
        tmp_path):
    """End to end: the flags that were refused beside a fragment source now
    reach it, and space.json carries the constraints they were built with."""
    from delfin.chemdarwin.cli import run_cli

    library = _library(tmp_path, TCF_LIBRARY)
    protected = tmp_path / "protected.txt"
    protected.write_text("# the donor must survive\nN(C)C\n",
                         encoding="utf-8")
    out = tmp_path / "out"
    code = run_cli(["space", "--seed", SEED,
                    "--source", f"fragment:{library}",
                    "--protected-file", str(protected),
                    "--out", str(out)])
    assert code == 0
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    assert record["definition"]["constraints"]["protected"] == ["N(C)C"]
    assert (record["definition"]["constraints"]["protected_file"]
            == str(protected))
    assert record["definition"]["constraints"]["forbidden"] == []
    molecules = {entry["smiles"] for entry in record["molecules"]}
    assert ACCEPTOR_EXCHANGED in molecules
    assert DONOR_EXCHANGED not in molecules
    source_row = record["sources"][0]
    assert source_row["blocked"] == 1, source_row


def test_a_pattern_file_the_loader_refuses_stops_the_command_before_work(
        tmp_path):
    """The same loader as a rule file's own: the line number, not a silent
    drop, and no space.json left behind."""
    from delfin.chemdarwin.cli import run_cli

    library = _library(tmp_path, TCF_LIBRARY)
    broken = tmp_path / "broken.txt"
    broken.write_text("N(C)C\n[c\n", encoding="utf-8")
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as caught:
        run_cli(["space", "--seed", SEED,
                 "--source", f"fragment:{library}",
                 "--forbidden-file", str(broken),
                 "--out", str(out)])
    assert caught.value.code == 2
    assert not (out / "space.json").exists()
