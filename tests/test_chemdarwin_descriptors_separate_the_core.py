"""Two descriptors that separate chromophores by how they work, not how heavy.

``delfin/chemdarwin/descriptors.py`` is a new module with two pure functions
over a SMILES string (or an RDKit mol): ``conjugated_span`` and
``backbone_twist``. Both return a value AND the evidence it rests on, and a
descriptor that cannot be computed returns a reason, never a number.

RED ON ORIGIN/main BY CONSTRUCTION: neither ``delfin.chemdarwin.descriptors``
nor the ``delfin chemdarwin describe`` verb exists there, so every test below
fails there -- for the reason each one names.

What each test would make fail, stated so no assertion is vacuous:

* ``test_the_descriptor_refuses_with_a_reason_and_never_a_number`` -- a
  descriptor that returned 0 or None-with-empty-reason for a molecule with no
  backbone would fail the value/VALUE-IS-NONE + reason check.
* ``test_an_interrupted_path_is_a_reason`` -- a width over the shortest path
  of a disconnected graph, or "0" for no path, would fail.
* ``test_two_acceptors_at_the_same_distance_agree_on_the_span`` -- a
  refusal where the two candidates give the same number, or a number
  without the tie in the evidence, would fail.
* ``test_span_counts_pi_backbone_atoms_and_not_alkyl_carbons`` -- counting all
  heavy atoms, or the longest path, or including alkyl carbons, fails.
* ``test_alkyl_pairs_do_not_separate_on_either_axis`` -- a descriptor that
  changed span or changed twist by more than the seed spread when an alkyl
  chain is extended fails.
* ``test_bridge_length_pairs_separate_on_span`` -- a span that did not move
  by the number of bridge atoms added fails.
* ``test_twisting_substituent_pairs_separate_on_twist`` -- a twist that did
  not move when a bridge methyl was added fails.
* ``test_same_input_same_seed_same_value_to_the_last_digit`` -- any hidden
  entropy (a default seed, set iteration, dict order) fails.
* ``test_the_describe_verb_reaches_the_product_entry_point`` -- driving
  ``delfin.cli.main`` / ``delfin.main.main``, so a module that exists but has
  no product caller fails.
* ``test_no_dashboard_import_and_no_xtb`` -- an import of the dashboard or a
  subprocess to xTB fails.

No skip, no host dependency, no network: RDKit only.
"""

from __future__ import annotations

import ast
import json
import subprocess
import sys

import pytest
from rdkit import Chem


class _LazyDescriptors:
    """The module under test, imported when a test runs, not at collection.

    On origin/main ``delfin.chemdarwin.descriptors`` does not exist; a
    module-level import makes the whole file a collection ERROR there, which
    records the base run as not-measured instead of each case red on its own
    terms. Every attribute access imports the module and, when it is absent,
    fails the test with a message naming what is missing.
    """

    def __getattr__(self, name):
        if name.startswith("__"):
            # pytest probes dunders while collecting the module; answering
            # them with a failure turned each case red into a collection error
            raise AttributeError(name)
        try:
            from delfin.chemdarwin import descriptors
        except ImportError as exc:
            pytest.fail(
                f"delfin.chemdarwin.descriptors is absent on this tree: {exc}")
        return getattr(descriptors, name)


D = _LazyDescriptors()

#: The four seeds in delfin/chemdarwin/run.py's CLI route and the four
#: chromophore seeds from the project's push-pull family.
GA_SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]
CHROMOPHORES = [
    "CCN(CC)c1ccc(C=CC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1",
    "CCN(CC)c1ccc(C=CC=CC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1",
    "CCN(CC)c1ccc(C=Cc2ccc(C=CC3=C(C#N)C(=C(C#N)C#N)OC3(C)C)s2)cc1",
    "CCN(CC)c1ccc(C=Cc2ccc(C=CC3=C(C#N)C(=C(C#N)C#N)OC3(c3ccccc3)C(F)(F)F)s2)cc1",
]

S1, S2, S3, S4 = CHROMOPHORES
S1_ALKYL = "CCCN(CCC)c1ccc(C=CC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1"
S3_ALKYL = "CCCN(CCC)c1ccc(C=Cc2ccc(C=CC3=C(C#N)C(=C(C#N)C#N)OC3(C)C)s2)cc1"
S1_METHYL = "CCN(CC)c1ccc(C(C)=CC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1"
S3_METHYL = "CCN(CC)c1ccc(C(C)=Cc2ccc(C=CC3=C(C#N)C(=C(C#N)C#N)OC3(C)C)s2)cc1"
S3_METHYL_DONOR = "CN(C)c1ccc(C=Cc2ccc(C=CC3=C(#N)C(=C(C#N)C#N)OC3(C)C)s2)cc1"
S3_EXT = "CCN(CC)c1ccc(C=CC=Cc2ccc(C=CC3=C(C#N)C(=C(C#N)C#N)OC3(C)C)s2)cc1"


def _mol(smiles):
    m = Chem.MolFromSmiles(smiles)
    assert m is not None, f"fixture SMILES no longer parses: {smiles}"
    return m


def test_control_the_fixture_molecules_parse_without_the_descriptors():
    """Control: passes on origin/main and on the branch alike.

    The eight fixture molecules parse with RDKit on both sides, so a red
    case here is the descriptors' absence, not a broken fixture. Does not
    touch ``delfin.chemdarwin.descriptors`` at all.
    """
    for smiles in CHROMOPHORES:
        assert _mol(smiles).GetNumAtoms() in (27, 29, 34, 42)
    for smiles in GA_SEEDS:
        assert _mol(smiles).GetNumAtoms() >= 2


# ---------------------------------------------------------------------------
# documented definition: conformer count and force field are part of it
# ---------------------------------------------------------------------------

def test_the_documented_conformer_count_and_force_field_are_the_constants():
    """The docstring states the conformer count and force field, and the
    evidence carries them. Fails on a docstring that leaves them out, or an
    evidence dict that dropped them.
    """
    doc = D.backbone_twist.__doc__ or ""
    assert str(D.CONFORMER_COUNT) in doc, (
        "the docstring does not state the conformer count it measures over")
    assert D.FORCE_FIELD in doc, (
        "the docstring does not state the force field it measures with")
    assert D.CONFORMER_COUNT == 64
    assert D.FORCE_FIELD == "MMFF94s"
    result = D.backbone_twist(S3, seed=D.DEFAULT_SEED)
    conf = result.evidence["conformers"]
    assert conf["count"] == D.CONFORMER_COUNT
    assert conf["force_field"] == D.FORCE_FIELD
    assert conf["seed"] == D.DEFAULT_SEED
    assert "conformer_twists_deg" in result.evidence


# ---------------------------------------------------------------------------
# documented definition: how the two ends are found
# ---------------------------------------------------------------------------

def test_span_counts_pi_backbone_atoms_and_not_alkyl_carbons():
    """Span of the four chromophores is the conjugated atom count.

    A molecule whose donor alkyl chain is longer has the SAME span (alkyl
    carbons are sp3 and never count). Counting heavy atoms would make S1
    and its dipropyl analogue differ by 4; including the alkyl carbons on
    the path would make S1 12 instead of 8.
    """
    assert D.conjugated_span(S1).value == 8
    assert D.conjugated_span(S2).value == 10
    assert D.conjugated_span(S3).value == 13
    assert D.conjugated_span(S4).value == 13
    assert D.conjugated_span(S1_ALKYL).value == 8
    assert D.conjugated_span(S3_ALKYL).value == 13

    evidence = D.conjugated_span(S1).evidence
    assert evidence["donor_attachment"] != evidence["acceptor_attachment"]
    assert len(evidence["path"]) == 8
    assert evidence["path"][0] == evidence["donor_attachment"]
    assert evidence["path"][-1] == evidence["acceptor_attachment"]
    assert evidence["path_symbols"][0] == "C"
    assert evidence["shortest_paths"] >= 1


def test_the_path_is_the_shortest_pi_path_and_the_evidence_is_an_rdkit_mol_too():
    """Passing an RDKit mol gives the same value as passing the SMILES."""
    mol = _mol(S1)
    assert D.conjugated_span(S1, mol).value == D.conjugated_span(S1).value
    assert D.conjugated_span("").value is None
    assert D.conjugated_span("not a molecule").value is None


# ---------------------------------------------------------------------------
# a descriptor that cannot be computed returns a reason, never a number
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("smiles,reason_part", [
    ("CCO", "no donor"),
    ("c1ccccc1", "no donor"),
    ("CC(=O)O", "no donor"),
    ("CCCO", "no donor"),
    ("CCN(CC)c1ccccc1", "no acceptor"),
    ("CN(C)c1ccc(CCC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1", "interrupted"),
    ("CN(C)C=O", "no donor"),
])
def test_the_descriptor_refuses_with_a_reason_and_never_a_number(smiles, reason_part):
    """Every unclear backbone returns value=None and a reason naming the case.

    A descriptor that returned 0, None-with-empty-reason, or a plausible
    number for a dead path fails here. The GA's own four seeds are in this
    list: neither descriptor can measure them, and neither pretends to.
    """
    span = D.conjugated_span(smiles)
    twist = D.backbone_twist(smiles)
    for result in (span, twist):
        assert result.value is None, (
            f"{result.name} returned {result.value!r} for {smiles!r}, a "
            f"molecule that has no single well-defined backbone")
        assert result.reason, f"{result.name} refused without a reason"
        assert reason_part in result.reason, (
            f"{result.name} reason {result.reason!r} does not name "
            f"{reason_part!r}")


def test_an_interrupted_path_is_a_reason():
    """A CH2-CH2 linker breaks conjugation: no path, no number."""
    smiles = "CN(C)c1ccc(CCC2=C(C#N)C(=C(C#N)C#N)OC2(C)C)cc1"
    span = D.conjugated_span(smiles)
    assert span.value is None
    assert "interrupted" in span.reason
    assert span.evidence == {}


def test_two_acceptors_at_the_same_distance_agree_on_the_span():
    """Two nitriles ortho to the amine: the tie does not change the number.

    Both candidates sit one bond from the donor attachment point, so either
    path is two atoms long and the span is the same whichever is taken. The
    module used to refuse this molecule as an ambiguous acceptor; a tie in
    WHICH path is not a tie in HOW LONG it is, and the refusal cost the map
    a cell it could fill. The tie itself stays in the evidence.
    """
    smiles = "CN(C)c1c(C#N)cccc1C#N"
    span = D.conjugated_span(smiles)
    assert span.value == 2
    assert span.reason == ""
    pair = span.evidence["donor_acceptor_pairs"][0]
    assert pair["tied_acceptors"] == [4, 10]
    assert span.evidence["acceptor_attachment"] == 4


def test_a_second_donor_no_longer_refuses_the_molecule():
    """A TCF with a second dimethylamino arm: the conjugated arm is measured.

    The second amine hangs off the acetal carbon, which is saturated, so no
    acceptor is reachable from it; the module used to refuse the whole
    molecule for the ambiguity alone. Every donor that reaches an acceptor
    is in the evidence, and the widest of them is the value.
    """
    smiles = ("CN(C)c1ccc(C=CC2=C(C#N)C(=C(C#N)C#N)OC2(c2ccc(N(C)C)cc2)C)"
              "cc1")
    span = D.conjugated_span(smiles)
    assert span.value == 8
    assert span.evidence["donor_families"] == ["amine"]
    assert len(span.evidence["donor_acceptor_pairs"]) == 1


# ---------------------------------------------------------------------------
# MATCHED PAIRS: the acceptance table, computed on the real module
# ---------------------------------------------------------------------------

_TWIST_CACHE: dict[tuple[str, int], float] = {}


def _twist(smiles, seed):
    """backbone_twist(smiles, seed), cached per test session.

    One 64-conformer embedding costs seconds; the matched-pair tests read
    the same molecules several times. Only the VALUE is cached, so a
    descriptor that changed between calls would be caught by the dedicated
    determinism and evidence tests, which call it directly.
    """
    key = (smiles, seed)
    if key not in _TWIST_CACHE:
        _TWIST_CACHE[key] = D.backbone_twist(smiles, seed=seed).value
    return _TWIST_CACHE[key]


def _twists(smiles):
    return (_twist(smiles, 42), _twist(smiles, 123))


def test_alkyl_pairs_do_not_separate_on_either_axis():
    """Extending the donor alkyl chain changes neither descriptor.

    Measured spread between the two embedding seeds is the yardstick: a
    difference smaller than the spread is not a separation. A span that
    counted alkyl carbons, or a twist that responded to the alkyl chain,
    would fail.
    """
    for a, b in [(S1, S1_ALKYL), (S3, S3_ALKYL)]:
        span_a, span_b = D.conjugated_span(a).value, D.conjugated_span(b).value
        assert span_a == span_b, (
            f"alkyl extension moved span: {span_a} -> {span_b}")
        va = _twists(a)
        vb = _twists(b)
        spread_a = abs(va[0] - va[1])
        spread_b = abs(vb[0] - vb[1])
        diff = abs(sum(va) / 2 - sum(vb) / 2)
        assert diff <= max(spread_a, spread_b, 0.5), (
            f"alkyl extension moved twist by {diff:.3f} deg "
            f"(seed spreads {spread_a:.3f}, {spread_b:.3f})")


def test_bridge_length_pairs_separate_on_span():
    """One more C=C in the bridge adds two atoms to the span."""
    assert D.conjugated_span(S2).value - D.conjugated_span(S1).value == 2
    assert D.conjugated_span(S3_EXT).value - D.conjugated_span(S3).value == 2


def test_twisting_substituent_pairs_separate_on_twist():
    """A bridge methyl twists the backbone well beyond the seed spread."""
    for a, b in [(S1, S1_METHYL), (S3, S3_METHYL)]:
        va = _twists(a)
        vb = _twists(b)
        spread = max(abs(va[0] - va[1]), abs(vb[0] - vb[1]))
        diff = min(vb) - max(va)
        assert diff > 5.0, (
            f"the twisting substituent separated twist by only {diff:.3f} deg")
        assert diff > spread, (
            f"twist separation {diff:.3f} deg is not beyond the seed spread "
            f"{spread:.3f} deg")
        assert D.conjugated_span(a).value == D.conjugated_span(b).value


def test_the_s3_s4_pair_is_not_reported_as_a_twist_separation():
    """The pair expected to come out wrong: S4 vs S3.

    S4 carries a phenyl and a CF3 where S3 has gem-dimethyl on the acceptor
    ring. The twist difference on the default seed is a fraction of a
    degree -- far below the 5 deg that
    ``test_twisting_substituent_pairs_separate_on_twist`` requires of a
    real separation -- so the pair is reported as NOT separated by twist in
    scratch/PR.md, and the span is identical by construction.

    The criterion is that 5 deg threshold and nothing else. An earlier
    version also demanded that the difference stay inside the two-seed
    spread; that spread is a few hundredths of a degree and both numbers
    move with the RDKit build (measured here: a 0.197 deg difference
    against a 0.039 deg spread, which the branch's cage did not see), so
    the pair counted as "separated" by 0.2 deg in one environment and not
    in the other. The physical verdict -- two tenths of a degree is no
    separation -- is the same in both.
    """
    v3 = _twists(S3)
    v4 = _twists(S4)
    # The gap between the two sets in WHICHEVER direction they separate:
    # min(v4) - max(v3) alone passed for any separation the other way,
    # so S3 at 60 deg against S4 at 10 deg would have read as "not
    # separated" with a gap of -50.
    diff = max(min(v4) - max(v3), min(v3) - max(v4))
    assert D.conjugated_span(S3).value == D.conjugated_span(S4).value == 13
    assert diff < 5.0, (
        f"the S3/S4 pair now separates by twist by {diff:.3f} deg; if that "
        "is a real fix, update this test and scratch/PR.md together")

# ---------------------------------------------------------------------------
# STABILITY and DETERMINISM
# ---------------------------------------------------------------------------

def test_two_embedding_seeds_disagree_by_less_than_the_pair_distance():
    """The twist on the default seed and a second seed agree closely.

    A descriptor whose value moved more between seeds than between a
    matched pair's members would be unfit for binning. On S1 and S1_METHYL
    the seed spread is below 0.05 deg and the pair distance above 20 deg.
    """
    for smiles in (S1, S1_METHYL, S3):
        first = _twist(smiles, 42)
        second = _twist(smiles, 123)
        assert abs(first - second) < 1.0, (
            f"{smiles}: twist moved {abs(first - second):.3f} deg between "
            f"seeds 42 and 123")


def test_same_input_same_seed_same_value_to_the_last_digit():
    """Byte-identical JSON for the same SMILES and seed, twice."""
    a = D.backbone_twist(S1, seed=7)
    b = D.backbone_twist(S1, seed=7)
    assert a.value == b.value
    assert repr(a.value) == repr(b.value)
    assert json.dumps(a.as_dict(), sort_keys=True) == json.dumps(
        b.as_dict(), sort_keys=True)
    span_a = D.conjugated_span(S1)
    span_b = D.conjugated_span(S1)
    assert span_a.value == span_b.value
    assert json.dumps(span_a.as_dict(), sort_keys=True) == json.dumps(
        span_b.as_dict(), sort_keys=True)


def test_only_low_energy_conformers_are_kept():
    """Every kept conformer is within the documented kcal/mol window.

    What this asserts is the contract: the reported twist is the smallest
    junction departure among the conformers the window keeps, the evidence
    counts exactly those, and the conformer named in the evidence is one of
    them. The window RULE is proven separately, on fabricated rows, by
    ``test_the_energy_window_decides_which_conformers_a_twist_may_come``.

    It is proven there and not here because the earlier version of this
    test asserted that a conformer OUTSIDE the window had a smaller
    departure than the one reported (S1_METHYL was measured with a ~50 deg
    conformer at about +10 kcal/mol). Whether an ensemble contains such a
    member is a property of the RDKit build: in a plain shell on the same
    host every conformer outside the window departs FURTHER (68.9 deg)
    than the one reported (64.05 deg), so that assertion failed there
    while passing where the branch was built. A number that is an accident
    of the force field cannot carry the proof.
    """
    result = D.backbone_twist(S1_METHYL, seed=42)
    rows = result.evidence["conformer_twists_deg"]
    lowest = min(row["energy_kcal"] for row in rows)
    kept = D._conformers_within_window(rows)
    outside = [row for row in rows if row["conformer"] not in
               {r["conformer"] for r in kept}]
    assert kept, "no conformer survived the window"
    assert outside, (
        "the S1_METHYL conformer set has no member outside the window, so "
        "this test cannot see that the window removes anything")
    assert result.evidence["conformers"]["kept"] == len(kept)
    for row in kept:
        assert row["departure_deg"] is not None
        assert row["energy_kcal"] - lowest <= D.LOW_ENERGY_WINDOW_KCAL
    assert result.value == min(row["departure_deg"] for row in kept)
    assert result.evidence["chosen_conformer"] in {
        row["conformer"] for row in kept}


def test_the_energy_window_decides_which_conformers_a_twist_may_come_from():
    """The window rule, on rows this test writes, so it holds anywhere.

    The decisive case is the third row: a conformer far above the minimum
    whose departure is SMALLER than every low-energy one. A descriptor
    that ignored the energy window would report that one. The mutant that
    drops the window comparison keeps it here and fails; so does the
    mutant that stops dropping rows without a measurable dihedral.
    """
    rows = [
        {"conformer": 0, "energy_kcal": 10.0, "departure_deg": 64.0},
        {"conformer": 1, "energy_kcal": 14.9, "departure_deg": 70.0},
        {"conformer": 2, "energy_kcal": 20.0, "departure_deg": 50.0},
        {"conformer": 3, "energy_kcal": 10.5, "departure_deg": None},
    ]
    kept = D._conformers_within_window(rows)
    assert [row["conformer"] for row in kept] == [0, 1]
    assert min(row["departure_deg"] for row in kept) == 64.0
    # The window is a parameter, not a constant buried in the loop: widen
    # it and the 50 deg conformer becomes eligible.
    wide = D._conformers_within_window(rows, window=15.0)
    assert [row["conformer"] for row in wide] == [0, 1, 2]
    assert D._conformers_within_window([]) == []

def test_the_seed_reaches_the_embedding():
    """Two seeds give two different conformer ensembles, as documented.

    A descriptor that ignored its seed parameter would give identical
    evidence for every seed. The value may still agree closely -- that is
    the stability claim -- but the embedded energies must differ.
    """
    first = D.backbone_twist(S3, seed=42)
    second = D.backbone_twist(S3, seed=123)
    e1 = sorted(row["energy_kcal"] for row in first.evidence["conformer_twists_deg"])
    e2 = sorted(row["energy_kcal"] for row in second.evidence["conformer_twists_deg"])
    assert e1 != e2, (
        "both seeds embedded the identical conformer set; the seed parameter "
        "never reached RDKit")
    assert first.evidence["conformers"]["seed"] == 42
    assert second.evidence["conformers"]["seed"] == 123


def test_a_non_carbon_donor_neighbour_is_not_a_donor():
    """An N/N or O/N dialkyl-like heteroatom is not a donor.

    The donor rule requires *carbon* neighbours; a nitrogen whose second
    neighbour is another nitrogen traces a hydrazine, not an aniline donor.
    """
    for smiles in ("CN(N)c1ccc(C#N)cc1", "CN(O)c1ccc(C#N)cc1"):
        result = D.conjugated_span(smiles)
        assert result.value is None
        assert "no donor" in result.reason


def test_the_two_descriptors_share_the_backbone_path():
    """backbone_twist measures junctions on the path conjugated_span found."""
    span = D.conjugated_span(S3)
    twist = D.backbone_twist(S3)
    assert twist.evidence["path"] == span.evidence["path"]
    junctions = twist.evidence["junctions"]
    assert junctions, "the backbone path carries no junction"
    path = span.evidence["path"]
    for junction in junctions:
        i1, i2 = junction["bond"]
        assert i1 in path and i2 in path
        assert abs(path.index(i1) - path.index(i2)) == 1


# ---------------------------------------------------------------------------
# CONSUMERS: no dashboard import, no xTB, and a product entry point
# ---------------------------------------------------------------------------

def _descriptors_path():
    """Path of the module under test, imported now (fails on the base)."""
    import delfin.chemdarwin.descriptors as module
    return module.__file__


def test_no_dashboard_import_and_no_xtb():
    """The module imports neither the dashboard nor anything that runs xTB."""
    path = _descriptors_path()
    text = open(path, encoding="utf-8").read()
    source = ast.parse(text)
    imported = set()
    for node in ast.walk(source):
        if isinstance(node, ast.Import):
            imported.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module)
    assert not any(name.startswith("delfin.dashboard") for name in imported), (
        f"descriptors imports the dashboard: {sorted(imported)}")
    assert not any("xtb" in name.lower() for name in imported), (
        f"descriptors imports an xTB module: {sorted(imported)}")
    assert "subprocess" not in text, (
        "descriptors must cost no external process")


def test_the_describe_verb_reaches_the_product_entry_point(capsys):
    """``delfin chemdarwin describe`` reaches both descriptors via cli.main.

    A new module with no caller in the product path is dead code. This drives
    the console script's own function (``delfin.main.main`` re-exports
    ``delfin.cli.main``) with a measured molecule and with one that has no
    backbone, and reads the JSON it prints.
    """
    from delfin.main import main

    code = main(["chemdarwin", "describe", "--smiles", S1,
                 "--smiles", "CCO", "--seed", "42"])
    out = capsys.readouterr().out
    assert code == 0, out[-500:]
    records = json.loads(out)
    assert len(records) == 2
    measured, refused = records
    assert measured["smiles"] == S1
    assert measured["conjugated_span"]["value"] == 8
    assert measured["backbone_twist"]["value"] == D.backbone_twist(S1).value
    assert measured["backbone_twist"]["reason"] == ""
    assert refused["smiles"] == "CCO"
    assert refused["conjugated_span"]["value"] is None
    assert refused["conjugated_span"]["reason"]
    assert refused["backbone_twist"]["value"] is None
    assert refused["backbone_twist"]["reason"]


def test_the_describe_verb_is_a_registered_subcommand():
    """The verb is in the chemdarwin parser, not a private helper only."""
    from delfin.chemdarwin.cli import build_parser

    parser = build_parser()
    with pytest.raises(SystemExit) as excinfo:
        parser.parse_args(["describe", "--help"])
    assert excinfo.value.code == 0


def test_the_describe_verb_says_nothing_when_no_smiles_is_given():
    """--smiles is required; a bare describe is a command line error."""
    from delfin.chemdarwin.cli import build_parser

    parser = build_parser()
    with pytest.raises(SystemExit) as excinfo:
        parser.parse_args(["describe"])
    assert excinfo.value.code == 2


def test_the_module_runs_without_the_dashboard(tmp_path):
    """Importing the descriptors in a fresh interpreter exposes no dashboard."""
    from conftest import child_env
    code = ("import sys; import delfin.chemdarwin.descriptors as d; "
            "print(any(n.startswith('delfin.dashboard') for n in sys.modules))")
    proc = subprocess.run([sys.executable, "-c", code],
                          capture_output=True, text=True, check=True,
                          env=child_env(tmp_path))
    assert proc.stdout.strip() == "False", (
        f"importing descriptors pulled the dashboard in: {proc.stdout!r}")


# ---------------------------------------------------------------------------
# land-gate round 1: kill the surviving mutants at descriptors.py:97, 180,
# 182, 185, 186. Each test asserts the exact branch the mutant flips, driven
# through conjugated_span so the assertion is on the product path.
# ---------------------------------------------------------------------------

def _span_value(smiles):
    """The computed span, or None with the reason for the refusal case."""
    r = D.conjugated_span(smiles)
    return r.value, r.reason


def test_a_sulfur_donor_is_found_so_the_donor_constant_is_exactly_these():
    """Mutant: descriptors.py:97 drop_constant_element.

    A dimethyl-thioether donor (S in _DONOR_SYMBOLS) must be found. If the
    constant drops "S", the donor search finds nothing here and the span
    refuses instead of measuring. The nitrile acceptor fixes the acceptor
    side so the donor side is the only thing under test.
    """
    value, reason = _span_value("CSc1ccc(C#N)cc1")
    assert value is not None, reason
    assert value >= 4

    # If the constant dropped "N" the plain amine-backed molecule refuses;
    # both must hold, so dropping ANY element is caught.
    value_n, reason_n = _span_value("CN(C)c1ccc(C#N)cc1")
    assert value_n is not None, reason_n

    # "O" drop: an anisole-type O donor must also be found. The mutant
    # drops one element at a time, so each of the three symbols needs a
    # molecule whose only donor is that symbol.
    value_o, reason_o = _span_value("COc1ccc(C#N)cc1")
    assert value_o is not None, reason_o


def test_a_difluoro_carbon_is_an_ewg_so_the_f_count_comparison_is_exact():
    """Mutant: descriptors.py:180 swap_operator (the >= 2 F-count test).

    Asserted on the product path: ``_is_ewg`` is what ``_acceptor_attachments``
    calls (descriptors.py:204), so the branch value is what the descriptor
    reads. A carbon carrying two F must be an EWG; a carbon carrying one must
    not. Swapping ``>= 2`` to ``< 2`` or ``== 1`` flips both answers.
    """
    from rdkit import Chem as _Chem
    m_two = _Chem.MolFromSmiles("FC(F)C")
    assert D._is_ewg(m_two.GetAtomWithIdx(1)) is True
    m_one = _Chem.MolFromSmiles("FCC")
    # Atom 1, the carbon carrying the single F -- atom 0 of "FCC" is the
    # FLUORINE, and asking about it left the rule untested: changing the
    # EWG rule from two fluorines to one kept both assertions passing.
    assert D._is_ewg(m_one.GetAtomWithIdx(1)) is False


def test_a_carbonyl_adjacent_pi_atom_is_an_ewg_so_the_c_equals_o_branch_fires():
    """Mutant: descriptors.py:182 flip_return (the C=O return True).

    The carbonyl carbon of acetaldehyde carries a double-bonded O, so the
    ``symbol == "C"`` / C=O branch must return True. Dropping or flipping
    the return makes it False and the acceptor search loses every carbonyl.
    """
    from rdkit import Chem as _Chem
    m = _Chem.MolFromSmiles("CC=O")
    assert D._is_ewg(m.GetAtomWithIdx(1)) is True
    # and the negative: a carbon with no double-bonded O is not an EWG.
    m_plain = _Chem.MolFromSmiles("CC")
    assert D._is_ewg(m_plain.GetAtomWithIdx(0)) is False


def test_a_nitrile_nitrogen_is_an_ewg_so_the_triple_bond_branch_fires():
    """Mutant: descriptors.py:185 flip_return (the C#N return True).

    The nitrile carbon carries a triple-bonded N, so the branch must return
    True. Flipping it makes every nitrile-backed acceptor disappear — the
    fixture family's acceptor is a nitrile, so this is the branch the whole
    matched-pair table rests on.
    """
    from rdkit import Chem as _Chem
    m = _Chem.MolFromSmiles("CC#N")
    assert D._is_ewg(m.GetAtomWithIdx(1)) is True
    # negative control: the nitrile nitrogen itself is not an EWG atom.
    assert D._is_ewg(m.GetAtomWithIdx(2)) is False


def test_a_sulfonyl_sulfur_is_an_ewg_so_the_s_branch_dispatch_fires():
    """Mutant: descriptors.py:186 negate_condition (the S dispatch).

    A sulfone S carries two double-bonded O; the ``elif symbol == "S"``
    dispatch must reach that branch and return True. Negating the condition
    (or dispatching away) loses every sulfonyl and sulfoxide acceptor.
    """
    from rdkit import Chem as _Chem
    m = _Chem.MolFromSmiles("CS(=O)(=O)C")
    assert D._is_ewg(m.GetAtomWithIdx(1)) is True
    # negative control: a plain thioether S without the two double O.
    m_thio = _Chem.MolFromSmiles("CSC")
    assert D._is_ewg(m_thio.GetAtomWithIdx(1)) is False
