"""A fragment library declares WHERE its pieces belong: ``# attach: <SMARTS>``.

Red on the base ``wave/cd-w6/zz-land`` (b563afe0a) and on the commit before
this one: there is no ``ATTACH_DIRECTIVE``, no ``load_attachment_pattern`` and
no ``cut_attaches_to``, so the imports here fail and the space keeps every
cut.

Why a library needs this. A cut is offered wherever the parent has an
acyclic single bond that passes the size constraint, and that includes the
bond from a dialkylamino donor's nitrogen to one of its methyls. Grafting a
conjugated end group there is a molecule nobody would make: an N-cyanamide,
an N-nitramine, a quaternary adduct. Published fragment replacement decides
this from the chemical context a fragment was OBSERVED in (Polishchuk,
*J. Cheminform.* 12, 28 (2020)); a curated library has no observations, so
it declares its context in the file and the source enforces it.

Measured on 4-dimethylamino-4'-nitrostilbene (2026-12-26): the three shipped
NLO libraries reach 211 molecules when every cut is offered and 99 when the
declared context is enforced.
"""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit", reason="the pattern and the cut are RDKit's")

#: 4-dimethylamino-4'-nitrostilbene: a donor whose nitrogen carries two
#: methyls, so the cutter offers a bond no chromophore chemist would cut.
SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

#: What grafting a cyano group onto the DONOR'S NITROGEN makes, measured.
#: It is a molecule RDKit accepts, which is exactly why the size constraint
#: alone does not keep it out.
N_CYANAMIDE = "CN(C#N)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

#: The same library on the two AROMATIC cuts: the donor replaced by cyano,
#: and the acceptor replaced by cyano. Both stay under every setting.
DONOR_REPLACED = "N#Cc1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
ACCEPTOR_REPLACED = "CN(C)c1ccc(/C=C/c2ccc(C#N)cc2)cc1"


def _library(tmp_path, lines: str, name: str = "pieces.txt"):
    path = tmp_path / name
    path.write_text(lines, encoding="utf-8")
    return path


def _space(seed, source):
    import random

    from delfin.chemdarwin.space import build_space, get_strategy
    return build_space([seed], [source], get_strategy("exhaustive"), depth=1,
                       rng=random.Random(0))


def _shipped(name: str):
    from pathlib import Path

    import delfin.chemdarwin as package
    return Path(package.__file__).parent / "libraries" / name


def test_a_library_that_declares_no_context_offers_every_cut(tmp_path):
    """The default is unchanged: no directive, every cut, the N-cyanamide.

    This is the measurement the directive answers, kept as a test so the
    reason stays visible: without a declared context the space holds a
    product grafted onto the donor's nitrogen.
    """
    from delfin.chemdarwin.fragments import load_attachment_pattern
    from delfin.chemdarwin.space import FragmentSource

    path = _library(tmp_path, "[*:1]C#N  # cyano\n")
    assert load_attachment_pattern(path) is None
    source = FragmentSource(path)
    assert source.attach_smarts is None
    space = _space(SEED, source)
    assert N_CYANAMIDE in space.entries, sorted(space.entries)
    assert DONOR_REPLACED in space.entries


def test_the_declared_context_keeps_the_piece_off_the_donor_nitrogen(
        tmp_path):
    """The same library, one header line: the nitrogen cut is not offered.

    The two aromatic products stay -- the filter removes the cut, not the
    library.
    """
    from delfin.chemdarwin.space import FragmentSource

    path = _library(tmp_path, "# attach: [c]\n[*:1]C#N  # cyano\n")
    source = FragmentSource(path)
    assert source.attach_smarts == "[c]"
    space = _space(SEED, source)
    assert N_CYANAMIDE not in space.entries, (
        "a conjugated end group on the donor's nitrogen is what the "
        "declared context exists to refuse")
    assert DONOR_REPLACED in space.entries
    assert ACCEPTOR_REPLACED in space.entries


def test_a_two_point_cut_needs_both_of_its_ends_to_match(tmp_path):
    """A bridge joins two ends, so one end matching is not enough.

    The seed carries an isopropyl group on one side of its vinylene: with
    ``[c]`` declared, the bridge cut exposes an sp3 carbon on that side and
    the cut is not offered at all.
    """
    from delfin.chemdarwin.space import FragmentSource

    seed = "CC(C)/C=C/c1ccc([N+](=O)[O-])cc1"
    product = "CC(C)C#Cc1ccc([N+](=O)[O-])cc1"
    open_path = _library(tmp_path, "[*:1]C#C[*:2]  # ethynylene\n",
                         "open.txt")
    assert product in _space(seed, FragmentSource(open_path)).entries
    closed_path = _library(tmp_path,
                           "# attach: [c]\n[*:1]C#C[*:2]  # ethynylene\n",
                           "closed.txt")
    closed = _space(seed, FragmentSource(closed_path))
    assert product not in closed.entries
    assert set(closed.entries) == {seed}, (
        "nothing else could be proposed, so the space is the seed alone")


def test_a_pattern_rdkit_cannot_read_is_refused_by_line(tmp_path):
    from delfin.chemdarwin.fragments import (FragmentFileError,
                                             load_attachment_pattern)

    path = _library(tmp_path, "# a library\n# attach: [c\n[*:1]C#N  # cyano\n")
    with pytest.raises(FragmentFileError) as caught:
        load_attachment_pattern(path)
    assert ":2:" in str(caught.value), str(caught.value)
    assert "attachment pattern" in str(caught.value)


def test_a_directive_without_a_pattern_is_refused_by_line(tmp_path):
    from delfin.chemdarwin.fragments import (FragmentFileError,
                                             load_attachment_pattern)

    path = _library(tmp_path, "# attach:\n[*:1]C#N  # cyano\n")
    with pytest.raises(FragmentFileError) as caught:
        load_attachment_pattern(path)
    assert ":1:" in str(caught.value), str(caught.value)
    assert "names no pattern" in str(caught.value)


def test_a_second_and_different_pattern_is_refused(tmp_path):
    """Two contexts in one file: which one holds is not for the reader to
    guess, so the file is refused with the line that disagrees."""
    from delfin.chemdarwin.fragments import (FragmentFileError,
                                             load_attachment_pattern)

    path = _library(tmp_path,
                    "# attach: [c]\n[*:1]C#N  # cyano\n# attach: [N]\n")
    with pytest.raises(FragmentFileError) as caught:
        load_attachment_pattern(path)
    assert ":3:" in str(caught.value), str(caught.value)
    repeated = _library(tmp_path, "# attach: [c]\n[*:1]C#N\n# attach: [c]\n",
                        "repeated.txt")
    assert load_attachment_pattern(repeated) == "[c]", (
        "the SAME pattern written twice says the same thing")


def test_the_record_names_the_context_the_space_was_built_with(tmp_path):
    """A space built with a context and one built without are different
    spaces, so the record carries the pattern beside the digest."""
    from delfin.chemdarwin.space import FragmentSource

    path = _library(tmp_path, "# attach: [c]\n[*:1]C#N  # cyano\n")
    record = FragmentSource(path).record_provenance
    assert record["attach"] == "[c]"
    assert record["file"] == str(path)
    assert record["sha256"]
    open_path = _library(tmp_path, "[*:1]C#N  # cyano\n", "open.txt")
    assert FragmentSource(open_path).record_provenance["attach"] is None


def test_the_shipped_libraries_declare_a_context_and_hold_distinct_pieces():
    """The data that ships: every file names where its pieces belong, and
    no file carries the same molecule twice under two names."""
    from rdkit import Chem

    from delfin.chemdarwin.fragments import (load_attachment_pattern,
                                             load_fragment_file)

    for name in ("nlo_acceptors.txt", "nlo_donors.txt", "nlo_bridges.txt",
                 "nlo_ring_systems.txt",
                 "tadf_donors.txt", "tadf_acceptors.txt"):
        path = _shipped(name)
        pattern = load_attachment_pattern(path)
        assert pattern is not None, f"{name} declares its context"
        assert Chem.MolFromSmarts(pattern) is not None
        seen: dict[str, str] = {}
        for fragment in load_fragment_file(path):
            canonical = Chem.MolToSmiles(Chem.MolFromSmiles(fragment.smiles))
            assert canonical not in seen, (
                f"{name}:{fragment.line_number}: {fragment.comment!r} is the "
                f"same molecule as {seen.get(canonical)!r}")
            seen[canonical] = fragment.comment
