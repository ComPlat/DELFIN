"""Mined matched pairs: the transformations a series already made.

``ruleset:<path>`` offers what the literature wrote down. ``mmp:<path>``
offers what a SET OF MOLECULES did -- matched molecular pair analysis over
the user's own series, which is where the replacements nobody published
live. This suite pins the mining, the support floor that keeps the space
worth measuring, and the source contract around both.

No host dependency and no binary: RDKit fragments and rejoins the
molecules, and every number below is a count of molecules.
"""

from __future__ import annotations

import hashlib
import random

import pytest

from delfin.chemdarwin.matched_pairs import (MatchedPairError,
                                             apply_transformations,
                                             load_molecules_with_digest,
                                             mine_transformations)
from delfin.chemdarwin.molecule import canonical
from delfin.chemdarwin.space import (MatchedPairSource, build_space,
                                     get_source, get_strategy, mmp_path,
                                     source_names)
from delfin.chemdarwin.types import Candidate

#: Five push-pull chromophores that differ in two places: the donor
#: (dimethylamino / diethylamino) and the acceptor (nitro / nitrile /
#: formyl). A matched-pair miner must find exactly those changes.
SERIES = [
    "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
    "CN(C)c1ccc(/C=C/c2ccc(C#N)cc2)cc1",
    "CN(C)c1ccc(/C=C/c2ccc(C=O)cc2)cc1",
    "CCN(CC)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
    "CCN(CC)c1ccc(/C=C/c2ccc(C#N)cc2)cc1",
]


def _series_file(tmp_path, molecules=None, extra=""):
    path = tmp_path / "series.smi"
    body = "\n".join(molecules if molecules is not None else SERIES)
    path.write_text(body + "\n" + extra, encoding="utf-8")
    return path


# -- the reader ---------------------------------------------------------

def test_the_reader_keeps_the_nitriles_it_is_given(tmp_path):
    """A bare hash is a triple bond, not a comment.

    Measured on the isostere campaign's own output: splitting each line at
    the first "#" truncated every nitrile in the file, and the third line
    -- a benzonitrile -- was refused as "not a molecule". The separator is
    a SPACE and a hash, the same convention the rule files use.
    """
    path = _series_file(tmp_path, extra="# a comment line\nCC#N  # a name\n")
    molecules, _digest = load_molecules_with_digest(path)
    assert canonical("CC#N") in molecules
    assert all(molecule for molecule in molecules)


def test_the_reader_answers_the_digest_of_the_bytes_it_read(tmp_path):
    """The record must name WHAT was mined, not a path read again later."""
    path = _series_file(tmp_path)
    _molecules, digest = load_molecules_with_digest(path)
    assert digest == hashlib.sha256(path.read_bytes()).hexdigest()


def test_a_duplicate_molecule_is_read_once(tmp_path):
    """Twice in the file must not be twice in the evidence."""
    path = _series_file(tmp_path, molecules=SERIES + [SERIES[0]])
    molecules, _digest = load_molecules_with_digest(path)
    assert len(molecules) == len(set(molecules)) == len(SERIES)


def test_a_line_that_is_not_a_molecule_is_refused_with_its_number(tmp_path):
    """A file read half-silently is a mined table nobody can trace."""
    path = tmp_path / "bad.smi"
    path.write_text(SERIES[0] + "\nnot-a-molecule\n", encoding="utf-8")
    with pytest.raises(MatchedPairError) as exc:
        load_molecules_with_digest(path)
    assert ":2:" in str(exc.value)


def test_a_file_with_no_molecule_is_refused(tmp_path):
    path = tmp_path / "empty.smi"
    path.write_text("# only a comment\n\n", encoding="utf-8")
    with pytest.raises(MatchedPairError):
        load_molecules_with_digest(path)


def test_a_path_that_is_not_a_file_is_refused_by_name(tmp_path):
    with pytest.raises(MatchedPairError) as exc:
        load_molecules_with_digest(tmp_path / "missing.smi")
    assert "missing.smi" in str(exc.value)


# -- the mining ---------------------------------------------------------

def test_the_miner_finds_the_changes_the_series_made():
    """Both substitutions, in both directions, and nothing invented."""
    mined = mine_transformations([canonical(s) for s in SERIES])
    assert mined.molecules == 5
    assert mined.pairs == 6, mined.table
    assert mined.table["CN(C)[*:1]"] == (("CCN(CC)[*:1]", 2),)
    assert mined.table["CCN(CC)[*:1]"] == (("CN(C)[*:1]", 2),)
    assert ("O=[N+]([O-])[*:1]", 2) in mined.table["N#C[*:1]"]


def test_the_support_floor_is_what_keeps_the_space_worth_measuring():
    """MEASURED on the isostere campaign's 27 molecules: 102, 26, 6, 4.

    A transformation seen in ONE context is an observation about one
    molecule. At a floor of one the same 27 molecules offer 102
    transformations; at two, 26; at three, 6; at five, 4. The floor is the
    difference between a mined space and a pile of single observations,
    and this suite pins its DIRECTION on a set it carries itself.
    """
    molecules = [canonical(s) for s in SERIES]
    counts = [mine_transformations(molecules, min_support=floor).pairs
              for floor in (1, 2, 3)]
    assert counts[0] > counts[1] >= counts[2]
    assert counts[1] == 6


def test_a_variable_part_bigger_than_the_bound_is_not_indexed():
    """Beyond the bound the "transformation" is the whole molecule."""
    molecules = [canonical(s) for s in SERIES]
    tight = mine_transformations(molecules, max_variable_heavy=2)
    wide = mine_transformations(molecules, max_variable_heavy=13)
    assert tight.pairs < wide.pairs


def test_a_support_floor_below_one_is_refused():
    with pytest.raises(ValueError):
        mine_transformations([canonical(SERIES[0])], min_support=0)


# -- applying the table -------------------------------------------------

def test_the_table_transfers_to_a_molecule_outside_the_series():
    """The point of mining: knowledge that travels.

    The donor ladder mined from a stilbene series applies to a
    thiophene-bridged chromophore that is not in the series, which is the
    difference between a mined table and a lookup of what was measured.
    """
    mined = mine_transformations([canonical(s) for s in SERIES])
    target = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])s2)cc1"
    products, attempted, omitted = apply_transformations(
        target, mined, max_products=50)
    assert products and attempted >= len(products)
    assert omitted == 0
    known = {canonical(s) for s in SERIES} | {canonical(target)}
    assert all(canonical(product) == product for product, _r, _s in products)
    assert all(product not in known for product, _r, _s in products)


def test_the_parent_is_never_offered_back_to_itself():
    """The identity replacement is nothing new."""
    mined = mine_transformations([canonical(s) for s in SERIES])
    parent = canonical(SERIES[0])
    products, _attempted, _omitted = apply_transformations(
        parent, mined, max_products=50)
    assert parent not in [product for product, _r, _s in products]


def test_the_cap_counts_what_it_stopped():
    """A source that truncated in silence makes an incomplete space."""
    mined = mine_transformations([canonical(s) for s in SERIES])
    products, _attempted, omitted = apply_transformations(
        canonical(SERIES[0]), mined, max_products=1)
    assert len(products) <= 1
    assert omitted >= 1


# -- the source contract ------------------------------------------------

def test_the_source_is_offered_by_name_and_asks_for_its_file():
    """An unconfigured source names the file a caller must supply."""
    assert "mmp:<path>" in source_names()
    source = get_source("mmp")
    assert source.needs_data
    assert "SMILES" in source.needs_data
    assert mmp_path("mmp:/tmp/series.smi") == "/tmp/series.smi"
    assert mmp_path("mmp") is None and mmp_path("ruleset:x") is None


def test_the_source_mines_at_selection_and_records_what_it_read(tmp_path):
    """The digest is of the bytes the transformations came from."""
    path = _series_file(tmp_path)
    source = get_source(f"mmp:{path}")
    assert isinstance(source, MatchedPairSource)
    provenance = source.record_provenance
    assert provenance["file"] == str(path)
    assert provenance["sha256"] == hashlib.sha256(
        path.read_bytes()).hexdigest()
    assert provenance["molecules"] == 5
    assert provenance["min_support"] == 2
    assert provenance["transformations"] == 6


def test_an_unreadable_file_is_refused_before_the_build_starts(tmp_path):
    """At selection time, with the line -- not mid-build."""
    path = tmp_path / "bad.smi"
    path.write_text("CCO\nnope\n", encoding="utf-8")
    with pytest.raises(MatchedPairError) as exc:
        get_source(f"mmp:{path}")
    assert ":2:" in str(exc.value)


def test_the_rule_the_record_keeps_carries_the_support(tmp_path):
    """A replacement seen twice must be tellable from one seen twenty."""
    path = _series_file(tmp_path)
    source = get_source(f"mmp:{path}")
    outcome = source.propose([Candidate(canonical(SERIES[0]))],
                             random.Random(1))
    assert outcome.found
    assert all("support" in row[1] for row in outcome.found)


def test_a_molecule_the_table_does_not_reach_is_explained(tmp_path):
    """An empty answer with no reason is a source that failed silently."""
    path = _series_file(tmp_path)
    source = get_source(f"mmp:{path}")
    outcome = source.propose([Candidate("CCO")], random.Random(1))
    assert not outcome.found
    assert "applies to" in outcome.reason


def test_the_source_builds_a_space_and_the_record_names_the_file(tmp_path):
    """End to end: a mined table is a space source like any other."""
    path = _series_file(tmp_path)
    space = build_space([canonical(SERIES[0])], [get_source(f"mmp:{path}")],
                        get_strategy("exhaustive"), depth=1,
                        max_molecules=50, rng=random.Random(3))
    assert len(space.molecules()) > 1
    stats = space.per_source[f"mmp:{path}"]
    assert stats["provenance"]["file"] == str(path)
    assert stats["new"] >= 1


# -- the fifteenth review ------------------------------------------------

def test_a_long_chain_molecule_is_not_dropped_by_the_fragmenter_bound():
    """RDKit answers NOTHING for a molecule over its cut-bond bound.

    The bound defaults to 20, which a C21 chain already exceeds -- and the
    answer is not "the cuts up to the bound" but no cuts at all. Measured
    before the bound was set explicitly: a series of C21/C22 alcohols and
    amines mined to ZERO transformations while every variable part was one
    atom.
    """
    from delfin.chemdarwin.matched_pairs import _one_cut_pairs

    assert len(_one_cut_pairs("C" * 21 + "O")) == 20
    series = [canonical("C" * n + end) for n in (21, 22) for end in "ON"]
    mined = mine_transformations(series)
    assert mined.pairs > 0, "the long-chain series mined nothing"
    assert mined.uncut == 0


def test_a_molecule_no_cut_reaches_is_counted_not_hidden():
    """Contributed nothing is not the same as never read."""
    mined = mine_transformations([canonical("c1ccccc1"), canonical("CCO")])
    assert mined.molecules == 2
    assert mined.uncut == 1


def test_the_cap_counts_only_the_products_it_really_stopped():
    """A cap that stopped nothing must not claim a truncated space.

    Measured before the fix: the cap was checked before the product was
    built, so a rule application that would only have repeated a product
    already found still raised "omitted" -- and a cap of two over a
    two-product answer reported one omission that never existed.
    """
    mined = mine_transformations([canonical(s) for s in SERIES])
    parent = canonical(SERIES[0])
    whole, _attempted, no_cap = apply_transformations(parent, mined,
                                                      max_products=50)
    exact, _attempted, at_the_edge = apply_transformations(
        parent, mined, max_products=len(whole))
    assert len(exact) == len(whole)
    assert no_cap == 0 and at_the_edge == 0, (
        "a cap equal to the answer stopped nothing and must say so")
    tight, _attempted, stopped = apply_transformations(parent, mined,
                                                       max_products=1)
    assert len(tight) == 1 and stopped == len(whole) - 1


def test_a_cap_of_zero_is_refused_at_construction(tmp_path):
    """Not answered as "nothing applies", which is a different statement."""
    path = _series_file(tmp_path)
    with pytest.raises(ValueError) as exc:
        MatchedPairSource(path, max_products=0)
    assert "at least one" in str(exc.value)


@pytest.mark.parametrize("replacement", ["N", "N[*:2]", "[*:1]N[*:1]"])
def test_a_replacement_without_one_attachment_makes_no_product(replacement):
    """molzip does not raise on a label mismatch -- it hands back both.

    Measured on a hand-built table whose replacement carried no attachment
    point: ethanol plus "N" was reported as the product ``CC[*:1].N``, a
    disconnected pair of fragments with the attachment point still in it,
    which canonicalises cleanly and is not a molecule anybody asked for.
    """
    from delfin.chemdarwin.matched_pairs import Transformations

    table = Transformations({"O[*:1]": ((replacement, 2),)}, molecules=2,
                            contexts=2, min_support=2,
                            max_variable_heavy=13)
    products, attempted, _omitted = apply_transformations(
        "CCO", table, max_products=5)
    assert attempted == 1 and products == []


def test_the_two_attachment_checks_are_each_pinned():
    """One guards the rule, the other guards the result.

    They overlap on purpose: the first refuses a replacement that cannot
    be joined, the second refuses a join that did not take. Mutating
    either alone leaves the other catching the case, so each is asserted
    here directly -- otherwise a later cleanup could drop one of them and
    no test would notice until a table built elsewhere met it.
    """
    from rdkit import Chem

    from delfin.chemdarwin.matched_pairs import (_joined_cleanly,
                                                 _one_attachment)

    assert _one_attachment(Chem.MolFromSmiles("[*:1]C#N"))
    assert not _one_attachment(Chem.MolFromSmiles("N"))
    assert not _one_attachment(Chem.MolFromSmiles("N[*:2]"))
    assert not _one_attachment(Chem.MolFromSmiles("[*:1]N[*:1]"))
    assert _joined_cleanly(Chem.MolFromSmiles("CCN"))
    assert not _joined_cleanly(Chem.MolFromSmiles("CC[*:1].N"))
    assert not _joined_cleanly(Chem.MolFromSmiles("CCO.N"))
