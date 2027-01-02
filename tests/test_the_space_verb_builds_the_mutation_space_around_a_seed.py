"""The space verb builds the mutation space around a seed, with provenance.

ChemDarwin's second question: not "which molecule scores best" but "what is
reachable from this system at all". The verb under test applies every
requested SOURCE to every molecule a STRATEGY hands it and records where each
molecule came from.

RED ON THE BASE FOR THE REASON IT NAMES: ``delfin/chemdarwin/space.py`` does
not exist on origin/main and the command line has no ``space`` subcommand, so
the verb tests fail with argparse's refusal (exit 2) and the library tests
with ``ModuleNotFoundError: No module named 'delfin.chemdarwin.space'``. The
import is guarded and raised inside each test, never at module level: a
collection error is not a verdict, and the land gate reads a per-test result.

Each test names the input that would make it pass hollowly:

* provenance: a non-seed molecule must name the rule AS APPLIED (a reaction
  SMARTS, not the source name) and the parents it came from, with a control
  that the space holds non-seed molecules at all;
* de-duplication and attribution: two sources that find the same molecule
  leave it ONCE with both names in ``found_by`` and its first origin intact;
* the molecule cap stops the build and is recorded as the reason, so a
  truncated space is never read as a finished one;
* a source that needs data it was not given is refused BY NAME before any
  work, with a control that the same source is accepted once it needs none;
* the partner enumeration: a coupling that only fires between two copies of
  the seed is reached (benzene makes biphenyl), which the mutant that pairs
  the frontier with only its first partner fails;
* source order does not reach the record: the same two sources given in
  either order give the same bytes.

No binary, no network, no oracle: a space costs RDKit time and no
evaluations, which is the point of building it before measuring anything.
"""

from __future__ import annotations

import io
import json
import random
from contextlib import redirect_stderr, redirect_stdout

import pytest

from delfin.main import main as delfin_main


def _space_module():
    """The module under test, imported inside a test and never at import.

    On origin/main it does not exist; a module-level import would make the
    whole FILE a collection error (pytest exit 4), which records the base run
    as not measured instead of each case red on its own terms.
    """
    try:
        from delfin.chemdarwin import space
    except ImportError as exc:  # pragma: no cover - the base's path
        pytest.fail(f"delfin.chemdarwin.space is absent on this tree: {exc}")
    return space


def _delfin(argv: list[str]) -> tuple[int, str, str]:
    """Run the ``delfin`` console script's entry point, in process."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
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


BENZENE = "c1ccccc1"
ETHANOL = "CCO"
BIPHENYL = "c1ccc(-c2ccccc2)cc1"
COUPLING = "operator:crossover:biaryl"
MUTATION = "operator:mutation:oh_to_nh2"


def test_the_verb_writes_a_space_record_through_the_product_entry_point(
        tmp_path):
    """``delfin chemdarwin space`` builds a space and writes space.json.

    Red on the base: the subcommand does not exist there, so argparse
    refuses with exit 2 and writes no record.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE, "--seed", ETHANOL,
                               "--source", MUTATION, "--source", COUPLING,
                               "--depth", "2")

    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["schema_version"] == 1
    assert record["definition"]["strategy"] == "exhaustive"
    assert record["definition"]["seeds"] == [BENZENE, ETHANOL]
    assert record["stopped"] == "depth_reached"
    assert record["counts"]["seeds"] == 2
    assert record["counts"]["rounds_run"] == 2
    # The space is bigger than its seeds -- otherwise every assertion below
    # about molecules would be about nothing.
    assert record["counts"]["molecules"] > 2
    assert len(record["molecules"]) == record["counts"]["molecules"]


def test_every_molecule_says_which_rule_made_it_and_from_what(tmp_path):
    """A non-seed molecule names the rule as applied and its parents.

    The mutant that records the source name instead of the rule fails on the
    ``>>`` assertion; the mutant that drops the origin fails on the first.
    The seeds are the control: they carry no origin, because nothing in this
    package made them.
    """
    _, record, _ = _build(tmp_path, "--seed", BENZENE, "--seed", ETHANOL,
                          "--source", MUTATION, "--source", COUPLING,
                          "--depth", "2")

    made = [m for m in record["molecules"] if not m["is_seed"]]
    seeds = [m for m in record["molecules"] if m["is_seed"]]
    assert made, "the space holds nothing but its seeds"
    assert len(seeds) == 2
    for molecule in seeds:
        assert molecule["origin"] is None
        assert molecule["round"] == 0
        assert molecule["found_by"] == []
    for molecule in made:
        origin = molecule["origin"]
        assert origin is not None, molecule
        assert origin["source"] in (MUTATION, COUPLING), origin
        assert ">>" in origin["rule"], (
            "the rule must be the reaction AS APPLIED, not the source name: "
            f"{origin!r}")
        assert origin["parents"], origin
        assert origin["round"] == molecule["round"] >= 1
        assert molecule["found_by"], molecule


def test_a_coupling_between_two_copies_of_the_seed_is_reached(tmp_path):
    """Benzene makes biphenyl: the seed is offered as its own partner.

    The decisive case for ``_parent_sets``. A two-parent source needs a
    partner, and the mutant that hands it only the first partner from the
    seed list -- or only a partner DIFFERENT from the molecule -- finds
    nothing at all from a single aromatic seed, because this coupling fires
    between two aromatic CH positions. That mutant leaves the space at one
    molecule and fails here.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", COUPLING, "--depth", "1")

    assert code == 0, f"exit {code}; stderr={err!r}"
    found = [m["smiles"] for m in record["molecules"]]
    assert BIPHENYL in found, found
    biphenyl = [m for m in record["molecules"] if m["smiles"] == BIPHENYL][0]
    assert biphenyl["origin"]["parents"] == [BENZENE, BENZENE]


def test_a_molecule_the_space_made_can_couple_with_itself(tmp_path):
    """Round two coupling two copies of a round-one product.

    The seed is offered as its own partner by the seed list alone, so the
    case above does not yet prove that a molecule the SPACE made gets the
    same chance. Here it must: from benzene at depth 2, some molecule has
    biphenyl on both sides. The mutant that builds the partner list from the
    seeds only finds no such molecule -- biphenyl would pair with benzene
    and nothing else -- and fails here.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", COUPLING, "--depth", "2",
                               "--max-molecules", "80")

    assert code == 0, f"exit {code}; stderr={err!r}"
    self_coupled = [m for m in record["molecules"]
                    if m["origin"] and m["origin"]["parents"] == [BIPHENYL,
                                                                  BIPHENYL]]
    assert self_coupled, (
        "no molecule was made from two copies of a product of round one")


def test_the_same_definition_twice_is_the_same_bytes(tmp_path):
    """Determinism, and a changed seed molecule changes the record.

    Sorted keys, no timestamp, molecules in canonical order: the same
    definition is the same bytes. The second half is the control -- a record
    that never changed would satisfy the first half trivially.
    """
    args = ("--seed", BENZENE, "--source", COUPLING, "--depth", "2",
            "--max-molecules", "40")
    assert _build(tmp_path, *args, out="a")[0] == 0
    assert _build(tmp_path, *args, out="b")[0] == 0
    assert _build(tmp_path, "--seed", "c1ccncc1", "--source", COUPLING,
                  "--depth", "2", "--max-molecules", "40", out="c")[0] == 0

    # The FILES, not the parsed objects: comparing two records that were
    # re-serialised with sorted keys would pass on any whitespace or key
    # order the writer happened to produce, which is not what the name of
    # this test claims.
    first = (tmp_path / "a" / "space.json").read_bytes()
    second = (tmp_path / "b" / "space.json").read_bytes()
    other = (tmp_path / "c" / "space.json").read_bytes()
    assert first == second
    assert first != other


def test_the_order_the_sources_are_given_in_does_not_reach_the_record(
        tmp_path):
    """Sources are applied in sorted name order, whatever the order given.

    Part of the determinism guarantee, and the mutant that iterates the
    sources as handed in fails here: with two sources the first one to reach
    a molecule owns its ``origin``, so the order would otherwise be visible
    in the record.
    """
    code_one, one, err_one = _build(tmp_path, "--seed", BENZENE,
                                    "--seed", ETHANOL, "--source", MUTATION,
                                    "--source", COUPLING, "--depth", "2",
                                    out="one")
    code_two, two, err_two = _build(tmp_path, "--seed", BENZENE,
                                    "--seed", ETHANOL, "--source", COUPLING,
                                    "--source", MUTATION, "--depth", "2",
                                    out="two")

    # Both runs must have HAPPENED: two empty records compare equal, which
    # is how this test passed on a base that has no space verb at all.
    assert code_one == 0 and code_two == 0, (err_one, err_two)
    assert one["counts"]["molecules"] > 2
    assert json.dumps(one, sort_keys=True) == json.dumps(two, sort_keys=True)


def test_the_molecule_cap_stops_the_build_and_is_recorded_as_the_reason(
        tmp_path):
    """A capped space says it is capped, and holds exactly the cap.

    The mutant that drops the cap check runs to the depth it was given and
    reports ``depth_reached`` with more molecules than the cap, failing both
    assertions. Without a cap this definition reaches five figures: the
    coupling re-enters every product it makes.
    """
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", COUPLING, "--depth", "4",
                               "--max-molecules", "12")

    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["stopped"] == "max_molecules"
    assert record["counts"]["molecules"] == 12


def test_two_sources_that_find_one_molecule_leave_it_once_with_both_names(
        tmp_path):
    """De-duplication and attribution are two different answers.

    Measured with the same operator behind two source names: every molecule
    is found twice, so the space must hold each ONCE, with both names in
    ``found_by``, the first origin intact, and ``rediscovered`` counted for
    the second source. The mutant that overwrites the entry on a second
    find, and the one that forgets to add the later name, both fail here.
    """
    space = _space_module()
    from delfin.chemdarwin.registry import get_operator

    class Twin(space.OperatorSource):
        """The same operator under a second name."""

        def __init__(self) -> None:
            super().__init__(get_operator("crossover:biaryl"))
            self.name = "twin:crossover:biaryl"

    # Handed in REVERSE name order on purpose: the build applies sources in
    # sorted name order, so the first path to a molecule -- and therefore
    # its origin -- must not depend on the order the caller passed. The
    # mutant that iterates the list as given reports "twin:..." as the
    # origin of every molecule and fails below.
    sources = [Twin(), space.OperatorSource(get_operator("crossover:biaryl"))]
    built = space.build_space([BENZENE], sources,
                              space.ExhaustiveStrategy(), depth=1,
                              rng=random.Random(1))
    record = space.space_record(built, {"seeds": [BENZENE]})

    made = [m for m in record["molecules"] if not m["is_seed"]]
    assert made, "nothing was produced, so attribution proves nothing"
    assert len(record["molecules"]) == len({m["smiles"]
                                           for m in record["molecules"]})
    for molecule in made:
        assert molecule["found_by"] == ["operator:crossover:biaryl",
                                        "twin:crossover:biaryl"], molecule
        assert molecule["origin"]["source"] == "operator:crossover:biaryl", (
            "the origin must stay the FIRST path that reached the molecule")
    by_name = {s["name"]: s for s in record["sources"]}
    assert by_name["operator:crossover:biaryl"]["new"] == len(made)
    assert by_name["twin:crossover:biaryl"]["new"] == 0
    assert by_name["twin:crossover:biaryl"]["rediscovered"] == len(made)
    # Nothing is unique to either source: both found everything.
    assert by_name["operator:crossover:biaryl"]["unique"] == 0
    assert by_name["twin:crossover:biaryl"]["unique"] == 0


def test_the_record_counts_what_only_one_source_found(tmp_path):
    """The contribution number: molecules NO other source reached.

    This is the reason to carry several methods at all, so it is measured
    rather than asserted. With the two shipped operators on two seeds the
    sets are disjoint -- an aromatic coupling and an alcohol-to-amine
    mutation cannot produce the same molecule -- so every molecule is unique
    to its finder, and the two unique counts add up to the non-seed total.
    """
    _, record, _ = _build(tmp_path, "--seed", BENZENE, "--seed", ETHANOL,
                          "--source", MUTATION, "--source", COUPLING,
                          "--depth", "2")

    made = [m for m in record["molecules"] if not m["is_seed"]]
    by_name = {s["name"]: s for s in record["sources"]}
    assert sorted(by_name) == [COUPLING, MUTATION]
    assert by_name[MUTATION]["unique"] >= 1
    assert by_name[COUPLING]["unique"] >= 1
    assert (by_name[MUTATION]["unique"] + by_name[COUPLING]["unique"]
            == len(made))
    # Every refusal keeps an example, so a source that found nothing can be
    # read without re-running the build.
    for stats in record["sources"]:
        if stats["refused"]:
            assert stats["example_refusals"], stats


def test_a_source_that_needs_data_it_was_not_given_is_refused_by_name():
    """A source without its data is named, before any work is done.

    A reaction collection, a fragment database or a set of model weights is
    supplied by the caller, never shipped. A source that silently produces
    nothing is indistinguishable from a space with nothing in it, so the
    build refuses and names both the source and what it needs. The mutant
    that skips the check builds a space that looks finished.

    The control is the same class with nothing to need: it is accepted and
    its molecules enter, so the refusal is about the missing data and not
    about the source being a stranger.
    """
    space = _space_module()
    from delfin.chemdarwin.registry import get_operator

    class NeedsAFile(space.OperatorSource):
        def __init__(self, needs: str | None) -> None:
            super().__init__(get_operator("crossover:biaryl"))
            self.name = "collection:needs-a-file"
            self.needs_data = needs

    with pytest.raises(ValueError) as excinfo:
        space.build_space([BENZENE], [NeedsAFile("a path to its reactions")],
                          space.ExhaustiveStrategy(), depth=1)
    message = str(excinfo.value)
    assert "collection:needs-a-file" in message
    assert "a path to its reactions" in message

    built = space.build_space([BENZENE], [NeedsAFile(None)],
                              space.ExhaustiveStrategy(), depth=1,
                              rng=random.Random(1))
    assert len(built.entries) > 1, "the control source produced nothing"


def test_an_unknown_source_is_refused_with_the_available_names(tmp_path):
    """A mistyped source is an argument error that lists what exists."""
    code, record, err = _build(tmp_path, "--seed", BENZENE,
                               "--source", "operator:nope")

    assert code == 2, f"exit {code}"
    assert record == {}, "a refused command must leave no record behind"
    assert "operator:nope" in err
    assert MUTATION in err and COUPLING in err, (
        "the refusal must name the sources that do exist, not only the one "
        f"that does not: {err!r}")


def test_a_seed_rdkit_cannot_read_is_refused_by_name(tmp_path):
    """An unreadable seed is named, never silently dropped."""
    code, record, err = _build(tmp_path, "--seed", "not a molecule",
                               "--source", MUTATION)

    assert code == 2, f"exit {code}"
    assert record == {}
    assert "not a molecule" in err


def test_each_shell_is_expanded_once_and_the_rounds_say_so(tmp_path):
    """Round n expands exactly what round n-1 found.

    The strategy's contract, read from the record: the molecules expanded in
    round k are the ones whose round is k-1. The mutant that re-expands the
    whole space each round reports a larger ``expanded`` than the shell it
    was given and fails here.
    """
    _, record, _ = _build(tmp_path, "--seed", BENZENE, "--seed", ETHANOL,
                          "--source", MUTATION, "--source", COUPLING,
                          "--depth", "3", "--max-molecules", "60")

    per_round: dict[int, int] = {}
    for molecule in record["molecules"]:
        per_round[molecule["round"]] = per_round.get(molecule["round"], 0) + 1
    assert record["rounds"], "no round ran"
    for row in record["rounds"]:
        shell = per_round.get(row["round"] - 1, 0)
        if record["stopped"] == "max_molecules" and row is record["rounds"][-1]:
            # The capped round stopped part way through its shell.
            assert row["expanded"] <= shell
        else:
            assert row["expanded"] == shell, (row, per_round)


def test_control_the_ga_run_still_writes_its_record(tmp_path):
    """The control: the run verb is untouched by the new one.

    Passes on the base and on the branch alike, so a failure above is about
    the space verb and not about the command line as a whole.
    """
    out_dir = tmp_path / "ga"
    code, _, err = _delfin(["chemdarwin", "run", "--oracle", "qed",
                            "--budget", "3", "--seed", "1",
                            "--out", str(out_dir)])

    assert code == 0, f"exit {code}; stderr={err!r}"
    assert (out_dir / "run.json").is_file()


def test_control_the_sources_are_whatever_the_registry_holds():
    """The control: the verb offers the registered operators, no more.

    Green on both sides. It is here so that a red test above is not read as
    "the operators are gone": the sources this verb offers ARE the registered
    operators, and which ones exist is not this change's business. That the
    verb offers exactly them is asserted by the refusal test above, which
    reads the names out of the command line's own error.

    The list is three since the morphing engine was lifted out of the
    dashboard tab and registered as an operator: the space verb reaches it
    without a line of its own, which is what the seam is for.
    """
    import delfin.chemdarwin.operators  # noqa: F401 -- registers them
    from delfin.chemdarwin.registry import OPERATORS

    assert {"crossover:biaryl", "morphing:ruleset",
            "mutation:oh_to_nh2"} <= set(OPERATORS)
    # The claim is the mapping, not a fixed list: a rule file registers its
    # own operators into the same registry (and, run in one session with the
    # rule-file tests, leaves them there), so pinning three names would make
    # this control fail on test ORDER rather than on the seam it guards.
    # CReM sources are a second KIND of name the same function serves; the
    # mapping claim holds per kind. A curated rule file became a source
    # family with the ruleset package (ruleset:<path> is a source the moment
    # it is named), so the non-operator half is the three CReM kinds, the
    # string level's one kind, the model family's one kind, and the two
    # file-family markers (a rule set and a fragment library) -- not one
    # entry per file on disk, which source_names() cannot know. The third
    # file family is a mined one: mmp:<path> reads a set of molecules and
    # offers the transformations that set already made.
    names = _space_module().source_names()
    assert sorted(n for n in names if n.startswith("operator:")) == [
        "operator:" + name for name in sorted(OPERATORS)]
    assert {"crem:mutate", "crem:grow",
            "crem:link"} <= set(names), (
        "the CReM sources are offered whether or not the package is "
        "importable, so the refusal can name them back to the caller")
    assert [n for n in names if not n.startswith("operator:")] == sorted([
        "crem:mutate", "crem:grow", "crem:link", "selfies:mutate",
        "brics:build", "crossover:graph", "model:command", "ruleset:<path>",
        "stereo:enumerate", "stereo:flip",
        "fragment:<path>", "mmp:<path>"])


def test_a_seed_a_source_re_proposes_is_not_its_unique_contribution(tmp_path):
    """A source that hands back a starting molecule has found nothing new.

    With CCO and CCN as seeds the alcohol mutation answers CCN, which is
    already a seed: the space is unchanged, and crediting the source with a
    unique contribution reported a widening that did not happen.
    """
    space = _space_module()
    source = space.get_source(MUTATION)
    built = space.build_space([ETHANOL, "CCN"], [source],
                              space.get_strategy("exhaustive"), depth=1,
                              rng=random.Random(1))

    assert built.molecules() == sorted({ETHANOL, "CCN"})
    assert built.unique_to(source.name) == []
    assert built.per_source[source.name]["new"] == 0
    assert built.per_source[source.name]["unique"] == 0
    # The control: the same source DOES get credit for a molecule that was
    # not already there.
    grown = space.build_space([ETHANOL], [source],
                              space.get_strategy("exhaustive"), depth=1,
                              rng=random.Random(1))
    assert grown.unique_to(source.name) == ["CCN"]


def test_the_cap_is_a_bound_the_space_never_crosses(tmp_path):
    """A hard cap is hard: the space holds at most that many molecules.

    The cap was checked only after a molecule had been inserted, so one seed
    and a cap of 1 left a space of two molecules -- the cap named by the
    caller, exceeded by the build that promised to honour it. A cap below
    the number of seeds is refused instead of silently dropping a seed.
    """
    space = _space_module()
    source = space.get_source(MUTATION)
    strategy = space.get_strategy("exhaustive")

    built = space.build_space([ETHANOL], [source], strategy, depth=1,
                              max_molecules=1, rng=random.Random(1))
    assert built.molecules() == [ETHANOL]
    assert built.stopped == "max_molecules"

    with pytest.raises(ValueError) as refusal:
        space.build_space([ETHANOL, "CCN"], [source], strategy, depth=1,
                          max_molecules=1, rng=random.Random(1))
    assert "smaller than the 2 seed molecules" in str(refusal.value)


def test_a_capped_round_still_counts_what_the_source_proposed(tmp_path):
    """The cap bounds the space, not the accounting of a proposal.

    Self-coupling biphenyl returns several distinct products in ONE
    proposal. Stopping at the first molecule over the cap left the rest of
    that proposal uncounted, so a capped build reported fewer proposals
    than the source had actually made -- the number a capped comparison of
    two sources is read from.
    """
    space = _space_module()
    source = space.get_source(COUPLING)
    strategy = space.get_strategy("exhaustive")
    full = space.build_space([BIPHENYL], [source], strategy, depth=1,
                             rng=random.Random(1))
    capped = space.build_space([BIPHENYL], [source], strategy, depth=1,
                               max_molecules=2, rng=random.Random(1))

    assert capped.stopped == "max_molecules"
    assert len(capped.molecules()) == 2
    assert (capped.per_source[source.name]["proposed"]
            == full.per_source[source.name]["proposed"])
    assert capped.per_source[source.name]["over_cap"] > 0
    assert full.per_source[source.name]["over_cap"] == 0


def test_expanded_counts_the_molecules_the_round_really_expanded(tmp_path):
    """``expanded`` is work done, ``shell`` is work offered.

    When the cap stops a round in the middle of its shell, the molecules
    after the stop are never expanded. Reporting the whole shell as expanded
    claimed work that did not happen, and a reader comparing rounds could
    not see where the build was cut off.
    """
    space = _space_module()
    source = space.get_source(MUTATION)
    strategy = space.get_strategy("exhaustive")
    built = space.build_space([ETHANOL, "CCCO", "CCCCO"], [source], strategy,
                              depth=1, max_molecules=4,
                              rng=random.Random(1))

    assert built.stopped == "max_molecules"
    assert len(built.molecules()) == 4
    row = built.rounds[0]
    assert row["shell"] == 3           # three molecules were offered
    assert row["expanded"] == 2        # the third was never reached
    assert row["over_cap"] == 1


def test_the_same_source_twice_is_refused_rather_than_counted_twice(tmp_path):
    """Two instances of one source would add their counts under one name.

    The accounting is kept per NAME while the build iterates every instance,
    so the same source handed in twice proposed twice and recorded the
    second pass as a rediscovery of the first: a number about the caller,
    not about the chemistry. The command line de-duplicates its --source
    names; the library now refuses the collision instead of counting it.
    """
    space = _space_module()
    source = space.get_source(MUTATION)
    with pytest.raises(ValueError) as refusal:
        space.build_space([ETHANOL], [source, space.get_source(MUTATION)],
                          space.get_strategy("exhaustive"), depth=1,
                          rng=random.Random(1))
    assert MUTATION in str(refusal.value)
    assert "more than once" in str(refusal.value)


def test_the_sources_are_there_when_the_library_is_reached_first(tmp_path):
    """Importing this module alone must offer the shipped sources.

    The registry is filled by import side effect. Measured before the fix:
    a fresh interpreter that imported only ``delfin.chemdarwin.space``
    answered ``source_names() == []`` and refused every operator name with
    ``available: []`` -- the command line worked only because it imports the
    run route, and through it the operators, first.
    """
    import subprocess
    import sys

    probe = (
        "from delfin.chemdarwin.space import get_source, source_names\n"
        "names = source_names()\n"
        "assert names, 'no sources in a fresh interpreter'\n"
        "operators = [n for n in names if n.startswith('operator:')]\n"
        "assert operators, 'no operator sources in a fresh interpreter'\n"
        "source = get_source(operators[0])\n"
        "missing = [k for k in ('crem:mutate', 'crem:grow', 'crem:link')\n"
        "           if k not in names]\n"
        "assert not missing, ('a fresh interpreter offers no CReM source '\n"
        "                     f'{missing}; names were {names}')\n"
        "crem_source = get_source('crem:mutate')\n"
        "assert crem_source.name == 'crem:mutate'\n"
        "print(len(names), source.name)\n"
    )
    from conftest import child_env

    done = subprocess.run([sys.executable, "-c", probe],
                          capture_output=True, text=True, timeout=300,
                          env=child_env(tmp_path))
    assert done.returncode == 0, done.stderr
    count, first = done.stdout.split()
    assert int(count) >= 2
    assert first.startswith("operator:")


def test_the_partner_rule_is_visible_in_what_the_space_does_not_hold():
    """The documented bound, measured: no seven-ring product from benzene.

    A round offers a combining source the molecule itself and each SEED as
    its partner, never every pair of molecules found so far -- that is what
    makes the build finish rather than grow quadratically. The consequence is
    checkable: at depth 3 the biaryl coupling from benzene reaches molecules
    with 1 to 6 and 8 rings and none with 7, because a seven-ring product
    needs a three-ring and a four-ring partner and neither is a seed.

    The test exists so the bound stays a STATED property: a strategy that
    starts pairing what the space already holds has to change this test, and
    with it the paragraph in docs/design/chemdarwin.md that promises it.
    """
    from rdkit import Chem

    space = _space_module()
    built = space.build_space([BENZENE], [space.get_source(COUPLING)],
                              space.get_strategy("exhaustive"), depth=3,
                              max_molecules=2000, rng=random.Random(1))
    assert built.stopped == "depth_reached"

    def _rings(smiles):
        # FastFindRings initialises RingInfo whatever sanitisation the
        # session left behind: under pytest a bare GetRingInfo() raised
        # "RingInfo not initialized" while the same call in a fresh
        # interpreter did not.
        mol = Chem.MolFromSmiles(smiles)
        Chem.FastFindRings(mol)
        return mol.GetRingInfo().NumRings()

    rings = {_rings(smiles) for smiles in built.molecules()}
    assert rings == {1, 2, 3, 4, 5, 6, 8}
    assert len(built.molecules()) == 428
