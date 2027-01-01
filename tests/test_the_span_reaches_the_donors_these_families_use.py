"""The span finds the donor a published chromophore actually uses.

The earlier donor definition was one family wide: a neutral, non-aromatic,
non-ring nitrogen, oxygen or sulfur carrying an alkyl group. Measured
against seventeen published chromophores it returned a number for six of
them and refused eleven, and it refused every emitter of the thermally
activated delayed fluorescence family, whose donors are carbazoles,
phenoxazines and dihydroacridines -- the axis could not place the molecules
the archive exists to compare. This file is the measurement that the
widened definition keeps every number the old one produced and adds the
rest.

What each test would make fail:

* test_the_span_of_every_published_chromophore -- a donor family dropped, a
  family added that should not be one (an amide, a thiophene bridge), or a
  changed aggregation: each molecule carries its own number here.
* test_the_six_spans_measured_before_the_widening_are_unchanged -- any
  widening that moved a span the old definition already produced. The
  archive is binned on this axis; a shifted number silently rebins it.
* test_an_amide_is_not_a_donor -- the old definition reported a span of 2
  for N,N-dimethylformamide.
* test_a_weak_donor_does_not_stand_in_for_a_strong_one -- dropping the
  family tier, which let the acetal oxygen of a TCF acceptor answer for an
  amine that is cut off from the acceptor.
* test_a_bridging_chalcogen_is_not_a_donor_end -- counting the oxygen of a
  phenoxazine as the donor, which reports the span from the bridge (10)
  instead of from the nitrogen (7).
* test_the_widest_pair_wins_not_the_narrowest -- the opposite aggregation.
* test_the_span_does_not_depend_on_the_atom_order -- a tie broken by
  whatever order RDKit happens to hand the atoms over in.
"""

from __future__ import annotations

import random

import pytest

rdkit = pytest.importorskip("rdkit")

from rdkit import Chem  # noqa: E402

from delfin.chemdarwin.descriptors import (  # noqa: E402
    backbone_twist,
    conjugated_span,
)

#: Published chromophores and the span each one measures, by the family it
#: stands for. The same seventeen molecules the screen is measured on; the
#: two isomer-prone SMILES (4CzIPN, DCM) are the connectivity-checked ones.
CHROMOPHORES = {
    "p-nitroaniline": ("Nc1ccc([N+](=O)[O-])cc1", 4, ["amine"]),
    "2-methyl-4-nitroaniline": ("Cc1cc([N+](=O)[O-])ccc1N", 4, ["amine"]),
    "DANS": ("CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1", 10, ["amine"]),
    "disperse red 1": (
        "CCN(CCO)c1ccc(/N=N/c2ccc([N+](=O)[O-])cc2)cc1", 10, ["amine"]),
    "methyl orange (acid form)": (
        "CN(C)c1ccc(/N=N/c2ccc(S(=O)(=O)O)cc2)cc1", 10, ["amine"]),
    "DAST cation": (
        "C[n+]1ccc(/C=C/c2ccc(N(C)C)cc2)cc1", 10, ["amine"]),
    "a julolidine nitrostilbene": (
        "O=[N+]([O-])c1ccc(/C=C/c2cc3CCCN4CCCc(c34)c2)cc1", 10, ["amine"]),
    "a dicyanovinyl thiophene": (
        "CN(C)c1ccc(-c2ccc(/C=C(\\C#N)C#N)s2)cc1", 9, ["amine"]),
    "a Brooker merocyanine": (
        "C[n+]1ccc(/C=C/c2ccc([O-])cc2)cc1", 10, ["anionic"]),
    "a TCF chromophore": (
        "CN(C)c1ccc(/C=C/C2=C(C#N)C(C)(C)OC2=C(C#N)C#N)cc1", 8, ["amine"]),
    "DCM": (
        "CC1=CC(=C(C#N)C#N)C=C(O1)/C=C/c1ccc(N(C)C)cc1", 10, ["amine"]),
    "4CzIPN": (
        "N#Cc1c(-n2c3ccccc3c3ccccc32)c(C#N)c(-n2c3ccccc3c3ccccc32)"
        "c(-n2c3ccccc3c3ccccc32)c1-n1c2ccccc2c2ccccc21",
        4, ["aromatic amine"]),
    "DMAC-TRZ": (
        "CC1(C)c2ccccc2N(c2ccc(-c3nc(-c4ccccc4)nc(-c4ccccc4)n3)cc2)"
        "c2ccccc21", 7, ["amine"]),
    "a phenoxazine triazine emitter": (
        "Cc1ccc(-c2nc(-c3ccccc3)nc(-c3ccc(N4c5ccccc5Oc5ccccc54)cc3)n2)cc1",
        7, ["amine"]),
    "2CzPN": (
        "N#Cc1ccc(-n2c3ccccc3c3ccccc32)c(-n2c3ccccc3c3ccccc32)c1C#N",
        4, ["aromatic amine"]),
    "ACRSA": (
        "O=S1(=O)c2ccccc2C2(c3ccccc31)c1ccccc1N(c1ccccc1)c1ccccc12",
        None, []),
    "a boron-nitrogen emitter core": (
        "CN1c2ccccc2B(c2ccccc2)c2ccccc21", 3, ["amine"]),
}

#: What the definition shipped before this change returned for the same
#: seventeen. Six numbers, eleven refusals.
SPANS_BEFORE_THE_WIDENING = {
    "DANS": 10,
    "disperse red 1": 10,
    "methyl orange (acid form)": 10,
    "a dicyanovinyl thiophene": 9,
    "a TCF chromophore": 8,
    "DCM": 10,
}


@pytest.mark.parametrize("name", sorted(CHROMOPHORES))
def test_the_span_of_every_published_chromophore(name):
    """Each molecule's span and donor family, one test per molecule."""
    smiles, expected, families = CHROMOPHORES[name]
    result = conjugated_span(smiles)
    assert result.value == expected, (
        f"{name}: span {result.value!r} ({result.reason})")
    if expected is None:
        assert "interrupted" in result.reason
    else:
        assert result.evidence["donor_families"] == families


def test_sixteen_of_the_seventeen_are_measurable_and_the_refusal_is_the_spiro():
    """The count the widening is claimed on, and the one molecule left out.

    ACRSA is not a gap in the definition: its dihydroacridine donor and its
    sulfone acceptor are on either side of a spiro carbon, which is
    saturated. There is no conjugated path to measure and the module says
    so rather than measuring the ring it can reach.
    """
    measured = {name for name, (smiles, _expected, _f) in CHROMOPHORES.items()
                if conjugated_span(smiles).value is not None}
    assert len(measured) == 16
    assert set(CHROMOPHORES) - measured == {"ACRSA"}


def test_the_six_spans_measured_before_the_widening_are_unchanged():
    """No number the old definition produced has moved.

    The span is an archive axis. A widening that shifted an existing value
    would rebin every record already written under the old one, so this is
    the condition the whole change had to be built around: new donor
    families may only fill refusals.
    """
    for name, expected in SPANS_BEFORE_THE_WIDENING.items():
        smiles = CHROMOPHORES[name][0]
        assert conjugated_span(smiles).value == expected, name


# -- the donor families, one probe each ------------------------------------

@pytest.mark.parametrize("smiles,span,family", [
    ("CN(C)c1ccc([N+](=O)[O-])cc1", 4, "amine"),
    ("Nc1ccc([N+](=O)[O-])cc1", 4, "amine"),
    ("O=[N+]([O-])c1ccc(-c2ccc3c(c2)CCCN3)cc1", 8, "amine"),
    ("O=[N+]([O-])c1ccc(-c2cc3CCCN4CCCc(c34)c2)cc1", 8, "amine"),
    ("N#Cc1ccc(-n2c3ccccc3c3ccccc32)cc1", 5, "aromatic amine"),
    ("N#Cc1ccc(-n2cccc2)cc1", 5, "aromatic amine"),
    ("Oc1ccc([N+](=O)[O-])cc1", 4, "ether"),
    ("COc1ccc([N+](=O)[O-])cc1", 4, "ether"),
    ("C[n+]1ccc(/C=C/c2ccc([O-])cc2)cc1", 10, "anionic"),
])
def test_each_donor_family_reaches_an_acceptor(smiles, span, family):
    """One molecule per family, with the number the family produces."""
    result = conjugated_span(smiles)
    assert result.value == span, result.reason
    assert result.evidence["donor_families"] == [family]


@pytest.mark.parametrize("smiles,span", [
    ("CN(C)c1ccc(-c2nc(-c3ccccc3)nc(-c3ccccc3)n2)cc1", 6),
    ("CN(C)c1ccc(-c2ccncc2)cc1", 8),
    ("CN(C)c1ccc(B(c2ccccc2)c2ccccc2)cc1", 4),
    ("CN(C)c1ccc(P(=O)(c2ccccc2)c2ccccc2)cc1", 4),
    ("CN(C)c1ccc(C#N)cc1", 4),
])
def test_each_acceptor_family_is_found(smiles, span):
    """The acceptors the emitter families use, including the three new ones.

    A triazine, a triarylborane and a phosphine oxide all returned "no
    acceptor attachment point found" before this change.
    """
    result = conjugated_span(smiles)
    assert result.value == span, result.reason


def test_a_pyridine_nitrogen_is_an_acceptor_and_a_pyrrole_nitrogen_a_donor():
    """The same element, two connections apart, on opposite sides.

    The attachment point of a ring acceptor is the nitrogen itself; the
    attachment point of an aromatic donor is likewise the nitrogen, since
    both sit in the pi system rather than hanging off it.
    """
    result = conjugated_span("N#Cc1ccc(-n2cccc2)cc1")
    evidence = result.evidence
    mol = Chem.MolFromSmiles("N#Cc1ccc(-n2cccc2)cc1")
    donor = mol.GetAtomWithIdx(evidence["donor_attachment"])
    assert donor.GetSymbol() == "N" and donor.GetIsAromatic()

    ring = conjugated_span("CN(C)c1ccc(-c2ccncc2)cc1")
    mol2 = Chem.MolFromSmiles("CN(C)c1ccc(-c2ccncc2)cc1")
    acceptor = mol2.GetAtomWithIdx(ring.evidence["acceptor_attachment"])
    assert acceptor.GetSymbol() == "N" and acceptor.GetIsAromatic()


# -- what is deliberately not a donor --------------------------------------

@pytest.mark.parametrize("smiles,reason_part", [
    ("CN(C)C=O", "no donor"),
    ("CC(=O)OC", "no donor"),
    ("CC(=O)N(C)c1ccc(C#N)cc1", "no donor"),
    ("N#Cc1ccc(S(=O)(=O)O)cc1", "no donor"),
    ("c1ccsc1", "no donor"),
])
def test_a_heteroatom_beside_a_withdrawing_group_is_not_a_donor(smiles,
                                                                reason_part):
    """An amide, an ester, a sulfonate: they donate into the group, not out.

    Without this condition the module reported a span for
    N,N-dimethylformamide, which is not a push-pull chromophore at all.
    """
    result = conjugated_span(smiles)
    assert result.value is None
    assert reason_part in result.reason


def test_an_amide_is_not_a_donor():
    """The case that named the condition, pinned on its own."""
    assert conjugated_span("CN(C)C=O").value is None


def test_a_thiophene_sulfur_is_a_bridge_and_leaves_the_amine_the_donor():
    """A donor end on the thiophene would shorten a measured chromophore.

    The dicyanovinyl thiophene measures 9 from its dimethylamino group. The
    ring sulfur sits four bonds from the acceptor; counted as a donor end
    with the narrowest-pair rule it would have answered 5.
    """
    smiles = CHROMOPHORES["a dicyanovinyl thiophene"][0]
    result = conjugated_span(smiles)
    assert result.value == 9
    assert result.evidence["donor_families"] == ["amine"]
    assert len(result.evidence["donor_acceptor_pairs"]) == 1


def test_a_bridging_chalcogen_is_not_a_donor_end():
    """The phenoxazine oxygen is a bridge; the span is counted from the N."""
    smiles = CHROMOPHORES["a phenoxazine triazine emitter"][0]
    result = conjugated_span(smiles)
    assert result.value == 7
    assert result.evidence["donor_families"] == ["amine"]
    mol = Chem.MolFromSmiles(smiles)
    donor = mol.GetAtomWithIdx(result.evidence["donor_attachment"])
    assert donor.GetSymbol() == "N"


def test_a_non_aromatic_chalcogen_bridge_alone_is_not_a_donor_end():
    """DCM without its amine: a pyran oxygen and an acceptor, and no span.

    The oxygen sits between two pi carbons, two bonds from the
    dicyanomethylene. The family tier hides this in DCM itself, where an
    amine outranks it; with no amine in the molecule the rule that a
    chalcogen between two pi systems is a bridge is all that stands between
    the axis and a span of 3 read off a ring oxygen.
    """
    result = conjugated_span("CC1=CC(=C(C#N)C#N)C=C(O1)c1ccccc1")
    assert result.value is None
    assert "no donor" in result.reason


def test_a_weak_donor_does_not_stand_in_for_a_strong_one():
    """A cut-off amine is a refusal, not a span read off an acetal oxygen.

    The acceptor half of this molecule carries a TCF acetal oxygen one bond
    from the dicyanomethylene, and the amine is separated from the acceptor
    by a saturated two-carbon linker. Without the family tier the module
    answered 2.
    """
    smiles = "CN(C)c1ccc(CCC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1"
    result = conjugated_span(smiles)
    assert result.value is None
    assert "interrupted" in result.reason


# -- the aggregation -------------------------------------------------------

def test_the_widest_pair_wins_not_the_narrowest():
    """Four carbazoles, two nitriles: the axis is the widest of the pairs."""
    smiles = CHROMOPHORES["4CzIPN"][0]
    result = conjugated_span(smiles)
    pairs = result.evidence["donor_acceptor_pairs"]
    assert len(pairs) == 4
    spans = sorted(pair["span"] for pair in pairs)
    assert spans[0] == 3 and spans[-1] == 4
    assert result.value == max(spans)


def test_every_donor_that_reaches_an_acceptor_is_in_the_record():
    """The alternatives are evidence, so a run can see what was not taken."""
    result = conjugated_span(CHROMOPHORES["2CzPN"][0])
    pairs = result.evidence["donor_acceptor_pairs"]
    assert len(pairs) == 2
    for pair in pairs:
        assert set(pair) == {"donor_attachment", "donor_families",
                             "acceptor_attachment", "span", "tied_acceptors"}
        assert pair["donor_families"] == ["aromatic amine"]


@pytest.mark.parametrize("name", ["4CzIPN", "DMAC-TRZ", "DANS", "2CzPN"])
def test_the_span_does_not_depend_on_the_atom_order(name):
    """Renumbering the atoms must not move the value.

    With several donors and several acceptors the answer rests on a
    tie-break; a tie-break that reads whatever order the atoms arrive in
    would make the axis depend on how a SMILES was written.
    """
    smiles = CHROMOPHORES[name][0]
    mol = Chem.MolFromSmiles(smiles)
    expected = conjugated_span(smiles).value
    rng = random.Random(11)
    for _round in range(5):
        order = list(range(mol.GetNumAtoms()))
        rng.shuffle(order)
        shuffled = Chem.RenumberAtoms(mol, order)
        assert conjugated_span(Chem.MolToSmiles(shuffled)).value == expected
        assert conjugated_span("", shuffled).value == expected


def test_the_twist_reaches_the_junction_a_carbazole_donor_makes():
    """The donor-ring bond of a carbazole is a measurable junction.

    One embedding, on the smallest molecule that has the junction: the
    twist between a carbazole and the ring it donates into is the angle the
    emitter family is designed around, and before the widening no molecule
    with a carbazole donor had a backbone at all.
    """
    result = backbone_twist("N#Cc1ccc(-n2c3ccccc3c3ccccc32)cc1")
    assert result.value is not None, result.reason
    assert result.value > 10.0
    assert result.evidence["junctions"]
