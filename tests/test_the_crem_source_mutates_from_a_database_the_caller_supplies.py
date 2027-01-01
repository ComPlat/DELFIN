"""The CReM sources: fragment replacement from a database the CALLER owns.

CReM (DrrDom/crem, BSD-3-Clause, reviewed in
``docs/design/chemdarwin-licence-audit.md``) replaces a fragment by
fragments that occur in the SAME CHEMICAL CONTEXT in a reference
database -- a different KIND of method from a curated reaction rule,
which is why it counts as a second source for the record's "found by no
other source" number.

Two constraints the whole suite is built around:

* DELFIN neither ships nor installs the ``crem`` package and never
  downloads the database. The import is guarded; a missing package is
  refused BY NAME, naming the package AND the data flag it needs. The
  database path is the caller's (``--source-data crem:mutate=<path>``)
  and its sha256 goes into the record.
* Every test runs WITHOUT the package and WITHOUT a real database: the
  refusal paths need nothing, and the proposal paths run against a fake
  ``crem.crem`` module in ``sys.modules`` plus a tiny REAL SQLite file
  the test writes. A test that needed a multi-gigabyte ChEMBL fragment
  database would never run in CI.

The upstream contract these fakes answer (crem.readthedocs.io, "Mutate,
grow and link", read 2026-12-25): ``crem.crem.mutate_mol(mol,
db_name=<path>)``, ``grow_mol(mol, db_name=<path>)`` and
``link_mols(mol_a, mol_b, db_name=<path>)``, each a GENERATOR of SMILES.
DELFIN hands CReM the PATH of the SQLite database and deserialises nothing
from it: a fake that accepted an unpickled object instead would pin a
contract the real package does not have.

RED ON THE BASE (``land/cd-space-verb``, the branch of PR #1413) FOR THE
REASON EACH TEST NAMES: on the base ``delfin/chemdarwin/space.py`` has no
CReM source at all, so ``get_source("crem:mutate")`` raises ``KeyError``
("no ChemDarwin space source"), the verb's parser has no ``--source-data``
flag (argparse refuses with exit 2 and the wrong message), and the record
carries no ``source_data`` field. The import is guarded and raised inside
each test, never at module level -- a collection error is not a verdict.

CONTROLS that pass on the base AND on this branch, so a failure here is
the CReM change and not the environment: the operator-only space verb
still builds, still records, and its ``source_data`` claim is checked
where it exists.
"""

from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import io
import json
import random
import sqlite3
import sys
import types
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

_cdl_spec = importlib.util.spec_from_file_location(
    "check_dependency_licences_crem", REPO / "scripts" / "check_dependency_licences.py")
CDL = importlib.util.module_from_spec(_cdl_spec)
sys.modules[_cdl_spec.name] = CDL
_cdl_spec.loader.exec_module(CDL)

try:
    import delfin
    from delfin.cli import main as delfin_main
except ImportError:  # pragma: no cover - the product is always importable
    delfin = None
    delfin_main = None

MUTATE = "crem:mutate"
GROW = "crem:grow"
LINK = "crem:link"
BENZENE = "c1ccccc1"
OPERATOR_SOURCE = "operator:mutation:oh_to_nh2"


def _space_module():
    """The module under test, imported inside the test and never at import.

    On the base it exists but has no CReM names; the helpers below turn
    each missing name into a NAMED test failure, never a collection error.
    """
    try:
        from delfin.chemdarwin import space
    except ImportError as exc:  # pragma: no cover - the base's path
        pytest.fail(f"delfin.chemdarwin.space is absent on this tree: {exc}")
    return space


def _crem_source(space, kind="mutate", database=None):
    maker = getattr(space, "CReMSource", None)
    if maker is None:
        pytest.fail("delfin.chemdarwin.space has no CReMSource: the CReM "
                    "space sources are not in this tree")
    return maker(kind, database)


def _delfin(argv: list[str]) -> tuple[int, str, str]:
    """Run the ``delfin`` console script's entry point, in process."""
    assert delfin_main is not None, "the delfin entry point is importable"
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = delfin_main(argv)
        except SystemExit as exc:          # argparse's refusal
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


def _build(tmp_path, *args: str, out: str = "space") -> tuple[int, dict, str]:
    """Run the verb and read its record; the record is {} when none exists."""
    target = tmp_path / out
    code, _, err = _delfin(["chemdarwin", "space", "--out", str(target),
                            *args])
    path = target / "space.json"
    record = json.loads(path.read_text()) if path.is_file() else {}
    return code, record, err


def _fake_crem(monkeypatch, results):
    """A stand-in ``crem.crem`` module answering the UPSTREAM contract.

    ``mutate_mol(mol, db_name=...)``, ``grow_mol(mol, db_name=...)`` and
    ``link_mols(mol_a, mol_b, db_name=...)``, each returning a generator
    of SMILES as upstream does. Installed into ``sys.modules`` and paired
    with a forced-True ``crem_importable`` so the guarded import resolves
    without the real package; the test proves the seam, not the upstream
    engine.

    Every call is recorded as ``(operation, smiles per molecule, db_name,
    hydrogens_explicit)``. The last two are what a guessed contract got
    wrong: the database goes in as a PATH (nothing in it is read into
    Python), and ``mutate_mol`` can only replace a hydrogen when the
    hydrogens are explicit.
    """
    from rdkit import Chem

    space = _space_module()
    calls: list[tuple] = []

    def _record(operation, mols, db_name):
        calls.append((
            operation,
            tuple(Chem.MolToSmiles(Chem.RemoveHs(mol)) for mol in mols),
            db_name,
            any(atom.GetSymbol() == "H" for mol in mols
                for atom in mol.GetAtoms()),
        ))
        return (smiles for smiles in results)

    def mutate_mol(mol, db_name=None, **kwargs):
        return _record("mutate_mol", [mol], db_name)

    def grow_mol(mol, db_name=None, **kwargs):
        return _record("grow_mol", [mol], db_name)

    def link_mols(mol_a, mol_b, db_name=None, **kwargs):
        return _record("link_mols", [mol_a, mol_b], db_name)

    package = types.ModuleType("crem")
    module = types.ModuleType("crem.crem")
    module.mutate_mol = mutate_mol
    module.grow_mol = grow_mol
    module.link_mols = link_mols
    package.crem = module
    monkeypatch.setitem(sys.modules, "crem", package)
    monkeypatch.setitem(sys.modules, "crem.crem", module)
    monkeypatch.setattr(space, "crem_importable", lambda: True)
    return calls


def _database(tmp_path, name="fragments.db"):
    """A tiny REAL SQLite file standing in for the fragment database.

    Real, because the source reads the SQLite header to refuse a wrong
    file before it hashes something that may be gigabytes -- a pickle is
    refused there, as it should be. No row of it is ever read: CReM would
    read them, and CReM is the part being faked.
    """
    path = tmp_path / name
    connection = sqlite3.connect(str(path))
    try:
        connection.execute("CREATE TABLE radius3 (core_smi TEXT)")
        connection.execute("INSERT INTO radius3 VALUES ('[*:1]C')")
        connection.commit()
    finally:
        connection.close()
    return path


def _digest(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# The names and the refusals -- testable with nothing installed at all
# ---------------------------------------------------------------------------

def test_the_crem_sources_are_offered_by_name_with_the_arity_each_needs():
    """get_source answers crem:mutate/grow/link with the right arity.

    ``link_mols`` joins TWO molecules through a linker from the database,
    so that source asks for two parents; ``mutate`` and ``grow`` transform
    one. A link source that claimed one parent would be called with a
    missing argument at the first proposal.

    Red on the base: ``get_source("crem:mutate")`` raises KeyError there,
    listing only operator: sources, because the base's space.py has no
    CReM names.
    """
    space = _space_module()
    names = space.source_names()
    for name in (MUTATE, GROW, LINK):
        assert name in names, f"{name} is not offered: {names}"
        source = space.get_source(name)
        assert source.name == name
        assert source.parents_wanted == (2 if name == LINK else 1), (
            f"{name} asks for {source.parents_wanted} parent(s)")
        # Named so build_space refuses it before any work when the caller
        # gave no data -- the source never answers with a silent empty
        # space.
        assert source.needs_data is not None
        assert "--source-data" in source.needs_data and name in (
            source.needs_data)


def test_a_crem_source_without_its_database_is_refused_by_name_before_work(
        tmp_path):
    """build_space refuses the source UPTHE FRONT, naming it and the flag.

    Red on the base: the source itself does not exist there, so the
    refusal this test reads cannot be produced.

    Control in the same test: an operator source (needs no data) passes
    the same build_space check on base and branch alike.
    """
    space = _space_module()
    source = space.get_source(MUTATE)
    with pytest.raises(ValueError) as excinfo:
        space.build_space([BENZENE], [source],
                          space.ExhaustiveStrategy(), depth=1)
    message = str(excinfo.value)
    assert MUTATE in message, message
    assert "--source-data" in message, message

    control = space.get_source(OPERATOR_SOURCE)
    built = space.build_space([BENZENE], [control],
                              space.ExhaustiveStrategy(), depth=1,
                              rng=random.Random(1))
    assert built.stopped == "depth_reached"


def test_a_database_path_that_is_not_a_file_is_refused_at_selection(
        tmp_path):
    """A typo in --source-data is answered at selection, not mid-build.

    Red on the base: no CReM source, and the verb has no --source-data
    flag at all, so the message this test reads cannot appear; on the
    base the command already dies with argparse's "unknown
    --source-data" before any path check.
    """
    space = _space_module()
    missing = str(tmp_path / "does-not-exist.db")
    with pytest.raises(ValueError) as excinfo:
        space.get_source(MUTATE, {MUTATE: missing})
    assert "not a file" in str(excinfo.value)
    assert missing in str(excinfo.value)

    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", MUTATE,
                               "--source-data", f"{MUTATE}={missing}")
    assert code == 2, f"exit {code}"
    assert record == {}, "a refused command must leave no record behind"
    assert "not a file" in err and MUTATE in err, err


def test_the_source_data_flag_refuses_a_name_no_source_was_given(
        tmp_path):
    """--source-data for an unrequested source is refused, by name.

    A typo in the source name would otherwise silently WITHHOLD the data
    from the source that needed it. Red on the base: --source-data does
    not exist there.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", OPERATOR_SOURCE,
                               "--source-data", "crem:mutate=whatever.db")
    assert code == 2, f"exit {code}"
    assert record == {}
    assert "crem:mutate" in err and "no --source" in err, err


def test_a_malformed_source_data_pair_is_refused(tmp_path):
    """NAME without =PATH is an argument mistake, not a half-supplied run.

    Red on the base for the same reason as the other --source-data tests.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", MUTATE,
                               "--source-data", MUTATE)
    assert code == 2, f"exit {code}"
    assert record == {}
    assert "NAME=PATH" in err, err


def test_a_missing_crem_package_refuses_naming_package_and_database(
        tmp_path, monkeypatch):
    """With a real database but no package, the refusal names BOTH halves.

    Red on the base: no CReMSource to refuse with. This is the wave's
    first requirement: nothing is shipped, nothing is installed, and the
    refusal says which package and which data the machine still needs.
    The host without the package takes exactly this path.
    """
    space = _space_module()
    database = _database(tmp_path)
    source = _crem_source(space, "mutate", str(database))
    monkeypatch.setattr(space, "crem_importable", lambda: False)

    outcome = source.propose(
        [space.Candidate(smiles=BENZENE, provenance=("seed",))],
        random.Random(0))
    assert outcome.found == ()
    assert "'crem'" in outcome.reason, outcome.reason
    assert "neither ships nor installs" in outcome.reason, outcome.reason
    assert "--source-data crem:mutate=" in outcome.reason, outcome.reason
    # The refusal must not have hashed the (possibly gigabyte) database
    # it is refusing to use: with the package absent the digest stays
    # uncomputed.
    assert source._digest is None, (
        "the refusal hashed the database before refusing the package")


def test_the_cli_records_the_refusal_and_still_writes_a_honest_space(
        tmp_path, monkeypatch):
    """Through the verb: no package -> exit 0, refused+example in record.

    A source that cannot run is counted as refused with its reason
    quoted, never dropped, and the record says so -- an empty space and a
    refusal are two different answers. Red on the base: the verb refuses
    the source name itself (KeyError -> exit 2), so this exit-0-with-
    refusal record cannot be produced there.
    """
    space = _space_module()
    monkeypatch.setattr(space, "crem_importable", lambda: False)
    database = _database(tmp_path)
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", MUTATE,
                               "--source-data", f"{MUTATE}={database}")
    assert code == 0, f"exit {code}; stderr={err!r}"
    row = {s["name"]: s for s in record["sources"]}[MUTATE]
    assert row["new"] == 0
    assert row["refused"] >= 1
    assert any("'crem'" in example for example in row["example_refusals"]), \
        row["example_refusals"]


# ---------------------------------------------------------------------------
# The proposal seam -- a fake package + a tiny pickle, no installs
# ---------------------------------------------------------------------------

def test_a_crem_source_proposes_from_a_database_the_caller_supplies(
        tmp_path, monkeypatch):
    """With package and data, propose returns sorted canonical proposals.

    Red on the base: no CReMSource. The fake package is installed into
    sys.modules only; nothing is downloaded or installed on disk.
    """
    space = _space_module()
    database = _database(tmp_path)
    calls = _fake_crem(monkeypatch, ["CCN", "CCO"])
    source = _crem_source(space, "mutate", str(database))
    assert source.needs_data is None, (
        "with the data supplied the source must not ask for it again")

    outcome = source.propose(
        [space.Candidate(smiles=BENZENE, provenance=("seed",))],
        random.Random(0))
    # The database goes in as the PATH the caller named, and the molecule
    # carries explicit hydrogens so mutate_mol may replace one.
    assert calls == [("mutate_mol", (BENZENE,), str(database), True)], calls
    digest12 = _digest(database)[:12]
    assert [f[0] for f in outcome.found] == ["CCN", "CCO"]
    assert all(f[1] == f"crem:mutate@{digest12}" for f in outcome.found), \
        "the rule must pin the operation to the exact database digest"
    assert outcome.reason == ""


def test_grow_is_called_without_added_hydrogens_and_link_takes_two(
        tmp_path, monkeypatch):
    """Each CReM operation is called the way upstream documents it.

    ``grow_mol`` adds the hydrogens itself and must NOT be handed an
    ``AddHs`` molecule; ``link_mols`` takes two molecules. One call shape
    per operation, read off the fake's record -- the defect this pins is a
    source that calls one invented function for all three kinds.

    Red on the base: no CReMSource at all.
    """
    space = _space_module()
    database = _database(tmp_path)
    seed = space.Candidate(smiles=BENZENE, provenance=("seed",))
    other = space.Candidate(smiles="CCO", provenance=("seed",))

    calls = _fake_crem(monkeypatch, ["CCN"])
    grown = _crem_source(space, "grow", str(database)).propose(
        [seed], random.Random(0))
    assert [f[0] for f in grown.found] == ["CCN"], grown.reason
    assert calls == [("grow_mol", (BENZENE,), str(database), False)], calls

    calls = _fake_crem(monkeypatch, ["CCN"])
    linked = _crem_source(space, "link", str(database)).propose(
        [seed, other], random.Random(0))
    assert [f[0] for f in linked.found] == ["CCN"], linked.reason
    assert calls == [("link_mols", (BENZENE, "CCO"), str(database),
                      False)], calls


def test_a_link_source_offered_one_molecule_refuses_by_name(
        tmp_path, monkeypatch):
    """One parent is not enough for a linker, and the refusal says so.

    Without this the upstream call would be made with a missing argument
    and the TypeError would read as a broken database. Red on the base:
    no CReMSource.
    """
    space = _space_module()
    database = _database(tmp_path)
    calls = _fake_crem(monkeypatch, ["CCN"])
    outcome = _crem_source(space, "link", str(database)).propose(
        [space.Candidate(smiles=BENZENE, provenance=("seed",))],
        random.Random(0))
    assert outcome.found == ()
    assert LINK in outcome.reason and "2 parent" in outcome.reason, (
        outcome.reason)
    assert calls == [], "the upstream call must not be attempted at all"


def test_the_source_never_deserialises_the_callers_database(tmp_path):
    """The module reads the database's header and hashes its bytes -- it
    never turns the file into Python objects.

    A fragment database is a file the caller supplies, and a source that
    unpickled it would execute whatever the file carried. The guard is
    stated as an invariant over the module text because the behaviour it
    forbids has no safe input to test with. Red on the base: the base has
    no CReM source, so the module under test is the branch's.
    """
    space = _space_module()
    source_text = Path(space.__file__).read_text()
    assert "pickle" not in source_text, (
        "delfin/chemdarwin/space.py names pickle: a caller's data file "
        "must never be deserialised")
    assert "db_name=" in source_text, (
        "the database must reach CReM as a path (db_name=...), which is "
        "the only way it is read at all")


def test_proposals_are_sorted_so_the_record_is_database_order_independent(
        tmp_path, monkeypatch):
    """Two different database iteration orders give the SAME proposals.

    Red on the base: no CReMSource. The input that would break the
    unsorted mutant: two calls returning the same fragments in opposite
    orders -- without the sort the two outcomes differ and the record
    would not be reproducible.
    """
    space = _space_module()
    database = _database(tmp_path)
    parent = [space.Candidate(smiles=BENZENE, provenance=("seed",))]

    _fake_crem(monkeypatch, ["CCCO", "CCN", "CCO"])
    first = _crem_source(space, "mutate", str(database)).propose(
        parent, random.Random(0))
    _fake_crem(monkeypatch, ["CCO", "CCN", "CCCO"])
    second = _crem_source(space, "mutate", str(database)).propose(
        parent, random.Random(0))
    assert first.found == second.found
    assert [f[0] for f in first.found] == sorted(f[0] for f in first.found)


def test_an_unreadable_database_refuses_with_its_path_not_an_empty_answer(
        tmp_path, monkeypatch):
    """A corrupt database file is refused BY PATH, never read as "no
    products". Red on the base: no CReMSource.
    """
    space = _space_module()
    path = tmp_path / "corrupt.db"
    path.write_bytes(b"this is not an SQLite database of anything")
    _fake_crem(monkeypatch, ["CCO"])
    source = _crem_source(space, "mutate", str(path))
    outcome = source.propose(
        [space.Candidate(smiles=BENZENE, provenance=("seed",))],
        random.Random(0))
    assert outcome.found == ()
    assert str(path) in outcome.reason, outcome.reason
    assert "SQLite" in outcome.reason, outcome.reason
    # NOT hashed: the header refusal comes BEFORE the digest, so refusing a
    # wrong file never costs a gigabyte-scale read of it.
    assert _digest(path)[:12] not in outcome.reason, outcome.reason


def test_answers_rdkit_cannot_read_are_dropped_with_a_count(
        tmp_path, monkeypatch):
    """Junk from the engine is dropped and SAID, never trusted or silent.

    Red on the base: no CReMSource.
    """
    space = _space_module()
    database = _database(tmp_path)
    _fake_crem(monkeypatch, ["not a molecule", "CCN"])
    source = _crem_source(space, "mutate", str(database))
    outcome = source.propose(
        [space.Candidate(smiles=BENZENE, provenance=("seed",))],
        random.Random(0))
    assert [f[0] for f in outcome.found] == ["CCN"]
    assert outcome.raw == 2, "raw counts what the engine returned"
    assert "unreadable" in outcome.reason, outcome.reason


def test_the_crem_source_conforms_to_the_source_seam(tmp_path, monkeypatch):
    """isinstance against the runtime-checkable Source protocol.

    Red on the base: no CReMSource. A class that forgot propose,
    parents_wanted or needs_data would fail here, not at the first build.
    """
    space = _space_module()
    database = _database(tmp_path)
    source = _crem_source(space, "mutate", str(database))
    assert isinstance(source, space.Source), (
        "CReMSource does not carry the Source seam's attributes")
    with pytest.raises(KeyError):
        _crem_source(space, "digest")


# ---------------------------------------------------------------------------
# Through the product entry point, with the fake package
# ---------------------------------------------------------------------------

def test_the_space_record_names_the_database_by_path_and_sha256(
        tmp_path, monkeypatch):
    """``delfin chemdarwin space --source crem:mutate --source-data ...``
    writes a record whose definition quotes the database by path AND
    sha256, and whose molecules carry that digest in their rule.

    Red on the base: no --source-data flag and no source_data field --
    the KeyError the verb's own record never carries. This is the real
    caller: cli.main, the verb, the record file.
    """
    _fake_crem(monkeypatch, ["CCN", "CCO"])
    database = _database(tmp_path)
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", MUTATE,
                               "--source-data", f"{MUTATE}={database}",
                               "--depth", "1")
    assert code == 0, f"exit {code}; stderr={err!r}"
    entry = record["definition"]["source_data"][MUTATE]
    assert entry["path"] == str(database)
    assert entry["sha256"] == _digest(database)
    molecules = {m["smiles"]: m for m in record["molecules"]}
    assert "CCN" in molecules and "CCO" in molecules
    origin = molecules["CCN"]["origin"]
    assert origin["source"] == MUTATE
    digest12 = _digest(database)[:12]
    assert origin["rule"] == f"crem:mutate@{digest12}", origin
    assert origin["parents"] == [BENZENE]
    assert molecules["CCN"]["found_by"] == [MUTATE]
    row = {s["name"]: s for s in record["sources"]}[MUTATE]
    assert row["new"] == 2 and row["refused"] == 0


def test_an_operator_only_space_records_an_empty_source_data(tmp_path):
    """CONTROL, green on the base too -- but stated as a record field this
    branch adds, so on the base the KEY is missing:

    the claim is ``record["definition"]["source_data"] == {}``: a run
    without caller-supplied data records an empty mapping, not a missing
    field. On the base this fails with KeyError on the key, naming that
    the field is new here; on the branch it passes.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", OPERATOR_SOURCE)
    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["definition"]["source_data"] == {}


def test_the_operator_route_is_unchanged_by_the_crem_sources(tmp_path):
    """The existing operator verb still builds AND records the new field.

    Red on the base for a named reason: the base's definition has no
    ``source_data`` key, so the last assertion fails there with a
    KeyError -- the field is what this change adds to every record, an
    empty mapping when no source was given data. The rest of the test is
    the never-worse half: the same run on the branch must behave exactly
    as it does on the base (same stop reason, same growth, same source
    names); only the new key may differ.
    """
    code, record, err = _build(tmp_path, "--seed", "CCO",
                               "--source", OPERATOR_SOURCE, "--depth", "1")
    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["stopped"] == "depth_reached"
    assert record["counts"]["molecules"] > 1
    assert {s["name"] for s in record["sources"]} == {OPERATOR_SOURCE}
    assert record["definition"]["source_data"] == {}, (
        "an operator-only run must record an empty source_data mapping, "
        "not a missing field")


def test_the_same_source_data_name_twice_is_refused_by_the_verb(tmp_path):
    """``--source-data crem:mutate=A --source-data crem:mutate=B`` -> exit 2.

    The silent alternative is worse than the refusal: the second path
    would overwrite the first, and the record would quote a database the
    caller did not mean the run to read. Red on the base: the base's
    argparse rejects the FLAG itself (stderr names "unrecognized
    arguments"), so the message assertion can only pass on a tree that
    parses the pairs and refuses the duplicate.
    """
    database = _database(tmp_path)
    code, _, err = _build(tmp_path, "--seed", BENZENE,
                          "--source", MUTATE,
                          "--source-data", f"{MUTATE}={database}",
                          "--source-data", f"{MUTATE}={database}")
    assert code == 2, f"exit {code}; stderr={err!r}"
    assert "more than once" in err and MUTATE in err, err


def test_the_real_import_guard_reports_an_importable_package(monkeypatch):
    """``crem_importable()`` itself, with no monkeypatch on the guard.

    Every other test monkeypatches the guard and so never runs its body;
    this drives the real cached-import logic: with a package present in
    ``sys.modules`` (what ``import crem`` consults first) and the cache
    cleared, it must answer True -- and keep answering True from the
    cache after the package is taken away again, which is what the
    ``is None`` cache check is for. Red on the base: no such function
    there, named by the failure.
    """
    space = _space_module()
    guard = getattr(space, "crem_importable", None)
    if guard is None:
        pytest.fail("delfin.chemdarwin.space has no crem_importable: the "
                    "guarded package check is not in this tree")
    package = types.ModuleType("crem")
    submodule = types.ModuleType("crem.crem")
    submodule.mutate_mol = lambda *args, **kwargs: iter(())
    package.crem = submodule
    monkeypatch.setitem(sys.modules, "crem", package)
    monkeypatch.setitem(sys.modules, "crem.crem", submodule)
    monkeypatch.setattr(space, "_crem_imported", None)
    assert guard() is True, ("a package that imports must be reported "
                             "importable; the guard answered otherwise")
    # None in sys.modules makes a re-import fail (CPython halts it), so the
    # second call can only answer True from the cache the function keeps.
    monkeypatch.setitem(sys.modules, "crem", None)
    monkeypatch.setitem(sys.modules, "crem.crem", None)
    assert guard() is True, "the cached answer was not used on the next call"


def test_an_unreadable_database_refuses_with_its_path_not_a_quiet_none(
        tmp_path, monkeypatch):
    """A database that cannot be READ refuses with path and cause.

    The hashing itself is covered by the record test; what the wrapper
    exists for is the failure SHAPE: an OSError becomes a ValueError
    naming the file, never a swallowed ``None`` digest that the record
    would then quote as a real sha256. The I/O fault is injected at the
    external boundary (``sha256_file``, the repository's own checker's
    dependency); the conversion is the code under test.
    """
    space = _space_module()
    database = _database(tmp_path)
    source = _crem_source(space, "mutate", str(database))

    def _boom(path):
        raise OSError("simulated read failure")

    monkeypatch.setattr(space, "sha256_file", _boom)
    with pytest.raises(ValueError) as excinfo:
        source.digest()
    assert "could not be read" in str(excinfo.value)
    assert str(database) in str(excinfo.value)
    assert source._digest is None


def test_a_source_without_its_database_refuses_to_digest(tmp_path):
    """``digest()`` on a source with NO database refuses by naming the flag.

    Without the guard the call would run into ``Path(None)`` -- a bare
    TypeError with no advice -- or, worse on another mutation, hash
    nothing and hand the record a None digest. This is the digest-path
    half of the data refusal; the propose-path half is the next test.
    """
    space = _space_module()
    source = _crem_source(space, "mutate", None)
    with pytest.raises(ValueError) as excinfo:
        source.digest()
    assert "--source-data crem:mutate=" in str(excinfo.value)
    assert source._digest is None


def test_a_missing_database_is_refused_before_the_package_is_blamed(
        monkeypatch):
    """With BOTH halves missing, the data refusal comes first.

    A caller who passed no ``--source-data`` and lacks the package must
    be told about the database they can hand over right now, not about
    an install -- and the ORDER is what this pins: on the branch the
    data check in ``_load`` fires before the import check; a version
    that checks the package first answers with the install text and this
    assertion catches it by its words.
    """
    space = _space_module()
    source = _crem_source(space, "mutate", None)
    monkeypatch.setattr(space, "crem_importable", lambda: False)
    outcome = source.propose(
        [space.Candidate(smiles=BENZENE, provenance=("seed",))],
        random.Random(0))
    assert outcome.found == ()
    assert "needs the CReM fragment database" in outcome.reason, (
        outcome.reason)
    assert "Python package" not in outcome.reason, (
        "the data refusal must precede the package refusal: "
        f"reason was {outcome.reason!r}")


# ---------------------------------------------------------------------------
# The licence register entry -- recorded, not installed
# ---------------------------------------------------------------------------

def test_crem_is_in_the_licence_register_and_says_it_is_not_installed():
    """scripts/dependency_licences.toml carries a reviewed crem entry.

    Red on the base: no crem entry exists there. The entry records the
    reviewed BSD-3-Clause terms of DrrDom/crem for the operator who
    installs it, and its own reason states that the package is NOT a
    DELFIN dependency and NOT installed by this change -- so a reader of
    the register cannot mistake the entry for an install.

    The checker's own rule is asserted too: BSD classifies as passing,
    which is exactly why this entry can sit in the file without the
    licence job ever needing it, and an absent package is only ever a
    note, never a failure.
    """
    import tomllib

    path = REPO / "scripts" / "dependency_licences.toml"
    entry = CDL.load_allowlist(path)["crem"]
    assert entry["spdx"] == "BSD-3-Clause"
    assert "not installed" in entry["reason"].lower()
    assert "delfin/chemdarwin/space.py" in entry["reason"]
    # BSD passes the policy on its own; the entry records the review, it
    # does not license an exception.
    assert CDL.classify("BSD License") == "pass"
    failures, notes = CDL.check([], {"crem": entry})
    assert failures == [], failures
    assert any("crem" in note and "not installed" in note for note in notes)

    # The register is valid TOML with every required field, parsed by the
    # checker's own loader (a malformed entry would raise there).
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    names = [p["name"] for p in data["package"]]
    assert names.count("crem") == 1


def test_the_design_doc_documents_the_crem_sources_and_the_data_flag():
    """docs/design/chemdarwin.md names the CReM sources and --source-data.

    Red on the base: the doc names neither there. A contributor who reads
    the doc must learn from it that the CReM sources exist, that they
    need a caller-supplied database path (nothing is downloaded), and
    that the sha256 lands in the record -- the three things they cannot
    guess and the command-line help states only in one line each.
    """
    text = (REPO / "docs" / "design" / "chemdarwin.md").read_text(
        encoding="utf-8")
    assert "crem:mutate" in text
    assert "--source-data" in text
    assert "sha256" in text
    assert "neither ships nor installs" in text.lower()
