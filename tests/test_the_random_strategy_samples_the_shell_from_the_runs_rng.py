"""The random strategy samples the shell from the run's RNG, and says so.

Exhaustive enumeration is unusable with a source that costs real time per
proposal (a fragment-database lookup, a model call). ``RandomSampleStrategy``
is the same seam with the other answer: ``frontier(space, round)`` returns at
most N molecules of the last shell, drawn from the RNG ``build_space`` passes
in -- never from the ``random`` module's state, never from a re-seed inside
the strategy. The record gains ``drawn`` per round beside ``shell``, and a
build that ever drew fewer than its shell stops as ``"sampled"``: a sampled
space is never read as a complete one.

RED ON THE BASE (land/cd-space-verb) FOR THE REASON EACH TEST NAMES: the
strategy name ``random`` is not in ``STRATEGIES`` (``get_strategy`` raises
KeyError), round rows carry no ``drawn`` key, a sampled build stops as
``depth_reached``, and the space verb has no ``--sample`` flag. Every import
of the module under test is guarded and raised INSIDE the test -- a
collection error is not a verdict. Each test also carries a control
assertion that passes on the base and on the branch: the exhaustive
strategy, unchanged, still expands whole shells and stops as
``depth_reached``.

Mutants this file exists to kill, named with the test that kills it:
* reseeds inside ``frontier`` (``rng = random.Random(0)`` or
  ``rng.seed(...)``) -- the different-seed and rng-state tests;
* takes a sorted prefix instead of drawing (``shell[:n]``) -- the
  expansion-order test and the different-seed test;
* draws through the module ``random`` state -- the rng-state test;
* sorts the draw after sampling -- the expansion-order test;
* never sets ``sampled`` -- the accounting tests and the ``--sample`` verb
  test.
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

    On a tree without this wave the strategy names are absent; a
    module-level failure would make the whole FILE a collection error
    (pytest exit 4), which records the base run as not measured instead of
    each case red on its own terms.
    """
    try:
        from delfin.chemdarwin import space
    except ImportError as exc:  # pragma: no cover - the base's path
        pytest.fail(f"delfin.chemdarwin.space is absent on this tree: {exc}")
    return space


def _strategy(name: str, **kwargs):
    """A strategy by name, failing BY NAME when the tree has none."""
    space = _space_module()
    try:
        maker = space.STRATEGIES[name]
    except KeyError:
        pytest.fail(f"strategy {name!r} is absent on this tree: "
                    f"available {sorted(space.STRATEGIES)}")
    return maker(**kwargs)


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


MUTATION = "operator:mutation:oh_to_nh2"
# Three alcohols whose mutation products are three amines: the round-0
# shell has exactly three molecules, so n=2 demonstrably draws.
SEEDS = ["CCO", "CCCO", "CCCCO"]


class _Recorder:
    """A scripted single-parent source: maps every parent to one product.

    A source is a Protocol, not a class -- implementing it with the
    documented attributes (``name``, ``parents_wanted``, ``needs_data``,
    ``propose``) drives the real driver, which calls it exactly as it calls
    an operator source. ``visits`` records the order the driver really
    expanded the frontier in, which is the observable the sort-after-draw
    and reseed mutants change.
    """

    def __init__(self) -> None:
        self.name = "scripted:one-product"
        self.parents_wanted = 1
        self.needs_data = None
        self.visits: list[str] = []

    def propose(self, parents, rng):
        space = _space_module()
        smiles = parents[0].smiles
        self.visits.append(smiles)
        # Every parent yields the SAME product, so the product's recorded
        # parent names the molecule expanded FIRST -- the expansion order
        # is readable from the record, not only from visits.
        return space.SourceOutcome(found=(("CCN", "always:CCN"),),
                                   reason="", raw=1)


def test_random_is_a_shipped_strategy_and_exhaustive_stays():
    """``random`` joins the seam's registry; ``exhaustive`` is untouched.

    Red on the base: STRATEGIES holds only ``exhaustive`` there, so the
    lookup below fails by name. The control -- exhaustive still resolves
    and still expands every round-0 molecule -- passes on both trees.
    """
    space = _space_module()
    strategy = _strategy("random", n=2)
    assert strategy.name == "random"
    assert strategy.n == 2
    assert "random" in space.STRATEGIES

    # Control (passes on the base): the exhaustive strategy is unchanged.
    exhaustive = space.get_strategy("exhaustive")
    built = space.build_space(SEEDS, [space.get_source(MUTATION)],
                              exhaustive, depth=1, rng=random.Random(7))
    assert built.rounds[0]["shell"] == 3
    assert built.stopped == "depth_reached"


def test_a_sampled_round_records_its_shell_and_its_draw_and_stops_sampled():
    """The record tells shell and drawn apart, and says the space is sampled.

    Red on the base for two reasons: the strategy name is absent, and even
    with any strategy a row there has no ``drawn`` key and a finished build
    stops as ``depth_reached``. A sampled space that stopped as
    ``depth_reached`` would read as complete -- that is the defect.
    """
    space = _space_module()
    built = space.build_space(SEEDS, [space.get_source(MUTATION)],
                              _strategy("random", n=2), depth=1,
                              rng=random.Random(7))

    row = built.rounds[0]
    assert row["shell"] == 3, "the shell is everything the round could expand"
    assert row["drawn"] == 2, "the draw is what it chose to expand"
    assert row["expanded"] == 2
    assert built.stopped == "sampled"
    # Control (passes on the base): with exhaustive, drawn equals shell
    # and nothing was sampled.
    plain = space.build_space(SEEDS, [space.get_source(MUTATION)],
                              space.get_strategy("exhaustive"), depth=1,
                              rng=random.Random(7))
    assert plain.stopped == "depth_reached"


def test_a_sample_that_draws_the_whole_shell_is_not_marked_sampled():
    """``sampled`` fires on an actual draw, not on the strategy's name.

    n at or above the shell leaves nothing to drop, so the whole shell is
    expanded and the space stops as ``depth_reached`` like a complete one.
    Red on the base only through the missing strategy name; the
    ``depth_reached`` assertion is the control that also passes there via
    the exhaustive build below.
    """
    space = _space_module()
    built = space.build_space(SEEDS, [space.get_source(MUTATION)],
                              _strategy("random", n=3), depth=1,
                              rng=random.Random(7))
    assert built.rounds[0]["drawn"] == 3 == built.rounds[0]["shell"]
    assert built.stopped == "depth_reached"
    # Control (passes on the base): exhaustive with the same input.
    plain = space.build_space(SEEDS, [space.get_source(MUTATION)],
                              space.get_strategy("exhaustive"), depth=1,
                              rng=random.Random(7))
    assert plain.stopped == "depth_reached"


def test_the_same_seed_draws_the_same_molecules():
    """Same definition, same rng seed: byte-identical records.

    Red on the base: the strategy is absent. The mutant that reseeds
    inside frontier with a value that depends on nothing passes this one;
    the different-seed test is the one that catches a FIXED reseed, and
    the interleaved-state test catches a module-state draw.
    """
    space = _space_module()

    def once(seed: int) -> str:
        built = space.build_space(SEEDS, [space.get_source(MUTATION)],
                                  _strategy("random", n=2), depth=2,
                                  rng=random.Random(seed))
        return json.dumps(space.space_record(built, {"seeds": SEEDS}),
                          sort_keys=True)

    assert once(7) == once(7)
    # Control (passes on the base): exhaustive is seed-independent.
    assert (json.dumps(space.space_record(space.build_space(
                SEEDS, [space.get_source(MUTATION)],
                space.get_strategy("exhaustive"), depth=1),
                {}), sort_keys=True)
            == json.dumps(space.space_record(space.build_space(
                SEEDS, [space.get_source(MUTATION)],
                space.get_strategy("exhaustive"), depth=1),
                {}), sort_keys=True))


def test_a_different_seed_draws_different_molecules():
    """Different rng seeds must actually move the draw.

    A strategy that reseeds itself to a fixed value, or takes the sorted
    prefix ``shell[:n]``, answers every seed with the same molecules and
    fails here. Red on the base: the strategy is absent. The control (same
    on both): two exhaustive builds at different rng seeds are identical,
    because exhaustive draws nothing -- so this difference is the draw's,
    not the machinery's.
    """
    space = _space_module()

    def drawn(seed: int):
        built = space.build_space(SEEDS, [space.get_source(MUTATION)],
                                  _strategy("random", n=2), depth=1,
                                  rng=random.Random(seed))
        return built.rounds[0], built.molecules()

    # Across several seed pairs at least one pair must differ; a single
    # lucky pair would prove nothing about the generator.
    results = [drawn(seed) for seed in range(1, 13)]
    subsets = {tuple(mol) for _, mol in results}
    assert len(subsets) > 1, (
        "every rng seed drew the same molecules: the draw is not coming "
        "from the RNG the caller passed")
    # Control (passes on the base): exhaustive ignores the RNG entirely.
    a = space.build_space(SEEDS, [space.get_source(MUTATION)],
                          space.get_strategy("exhaustive"), depth=1,
                          rng=random.Random(1))
    b = space.build_space(SEEDS, [space.get_source(MUTATION)],
                          space.get_strategy("exhaustive"), depth=1,
                          rng=random.Random(2))
    assert a.molecules() == b.molecules()


def test_the_draw_order_is_the_expansion_order_and_comes_from_the_rng():
    """The frontier order the strategy returns IS what the driver expands.

    The scripted source records every parent it was called with. Expected
    order is recomputed here from the documented contract -- one draw of
    n from the sorted shell through ``random.Random(seed).sample``. The
    mutant that sorts after drawing (``tuple(sorted(rng.sample(...)))``)
    expands in canonical order instead and fails on the order; the mutant
    that takes ``shell[:n]`` fails too. Red on the base: strategy absent.
    Control (passes on the base): exhaustive expands in canonical order.
    """
    space = _space_module()
    source = _Recorder()
    rng = random.Random(7)
    built = space.build_space(SEEDS, [source], _strategy("random", n=2),
                              depth=1, rng=rng)

    shell = sorted(SEEDS)
    expected = random.Random(7).sample(shell, 2)
    assert source.visits == expected, (
        "the expansion order must be the drawn order, not a sorted one")
    # The record agrees: the shared product names the FIRST expanded
    # parent, read from the round's own accounting -- the driver stopped
    # after the cap-free round, so CCN's origin parent is visits[0].
    entry = built.entries["CCN"]
    assert entry["origin"].parents == (source.visits[0],)
    # Control (passes on the base): exhaustive offers the shell in
    # canonical order.
    plain = _Recorder()
    space.build_space(SEEDS, [plain], space.get_strategy("exhaustive"),
                      depth=1, rng=random.Random(7))
    assert plain.visits == shell


def test_the_module_random_state_changes_nothing():
    """Drawing must consume the run's RNG, never ``random.<method>``.

    Between two identical builds the module's global state is re-seeded
    and advanced. A draw through ``random.sample(...)`` changes with it
    and fails here; a draw from the passed ``Random(7)`` does not. Red on
    the base: strategy absent. Control (passes on the base): exhaustive
    builds are likewise unaffected, because they draw nothing at all.
    """
    space = _space_module()

    def once() -> list[str]:
        return space.build_space(
            SEEDS, [space.get_source(MUTATION)], _strategy("random", n=2),
            depth=2, rng=random.Random(7)).molecules()

    first = once()
    random.seed(999)                    # poison the module state
    _ = [random.random() for _ in range(50)]
    assert once() == first
    # Control (passes on the base): exhaustive, same poisoning.
    plain_a = space.build_space(SEEDS, [space.get_source(MUTATION)],
                                space.get_strategy("exhaustive"),
                                depth=1).molecules()
    random.seed(1234)
    plain_b = space.build_space(SEEDS, [space.get_source(MUTATION)],
                                space.get_strategy("exhaustive"),
                                depth=1).molecules()
    assert plain_a == plain_b


def test_the_sample_flag_runs_the_random_strategy_through_the_verb(tmp_path):
    """``--sample N`` is reachable from ``delfin chemdarwin space``.

    Red on the base: the flag does not exist, argparse refuses with exit
    2 and writes no record. This is the product caller: the strategy is
    not only in the registry, the command line reaches it. Control inside
    the same test (passes on the base): the identical command WITHOUT the
    flag keeps the exhaustive default and stops as ``depth_reached``.
    """
    code, record, err = _build(tmp_path, "--seed", SEEDS[0], "--seed",
                               SEEDS[1], "--seed", SEEDS[2], "--source",
                               MUTATION, "--sample", "2", "--depth", "2",
                               "--rng-seed", "7", out="sampled")
    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["definition"]["strategy"] == "random"
    assert record["definition"]["sample"] == 2
    assert record["stopped"] == "sampled"
    assert record["rounds"][0]["drawn"] == 2
    assert record["rounds"][0]["shell"] == 3

    # Control (passes on the base): no flag, no sampling.
    code, plain, err = _build(tmp_path, "--seed", SEEDS[0], "--seed",
                              SEEDS[1], "--seed", SEEDS[2], "--source",
                              MUTATION, "--depth", "2", "--rng-seed", "7",
                              out="plain")
    assert code == 0, f"exit {code}; stderr={err!r}"
    assert plain["definition"]["strategy"] == "exhaustive"
    assert plain["stopped"] == "depth_reached"


def test_sample_and_a_contradictory_strategy_are_refused_by_name(tmp_path):
    """``--sample`` with ``--strategy exhaustive`` refuses, exit 2.

    Both flags cannot be honoured -- one expands the whole shell, the
    other draws from it -- and silently preferring one would build
    something other than what was asked. Red on the base FOR THE MESSAGE:
    exit code 2 alone is green there too (argparse refuses the unknown
    flag), so the assertion names the contradiction text. Control
    (passes on the base): the same command without --sample runs.
    """
    code, _, err = _build(tmp_path, "--seed", "CCO", "--source", MUTATION,
                          "--strategy", "exhaustive", "--sample", "2",
                          out="clash")
    assert code == 2
    assert "cannot be combined" in err, err
    # Control (passes on the base).
    code, record, err = _build(tmp_path, "--seed", "CCO", "--source",
                               MUTATION, "--strategy", "exhaustive",
                               out="fine")
    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["definition"]["strategy"] == "exhaustive"


def test_a_sample_below_one_is_refused_by_the_parser(tmp_path):
    """``--sample 0`` draws nothing: refused before any work, exit 2.

    A zero-size draw would silently build a space of just its seeds and
    record it as a finished round. Red on the base for the MESSAGE (the
    exit code 2 is what the unknown flag answers there too). Control
    (passes on the base): ``--sample 1`` is accepted -- on the branch;
    on the base the control is the flag-free command, which runs.
    """
    code, _, err = _build(tmp_path, "--seed", "CCO", "--source", MUTATION,
                          "--sample", "0", out="zero")
    assert code == 2
    assert "at least one" in err, err
    code, record, err = _build(tmp_path, "--seed", "CCO", "--source",
                               MUTATION, out="one")
    assert code == 0, f"exit {code}; stderr={err!r}"
    assert record["stopped"] == "depth_reached"


def test_the_random_strategy_drawn_from_no_rng_refuses_instead_of_guessing():
    """Calling ``frontier`` without an RNG refuses; it never reseeds.

    The mutant this kills reseeds inside frontier: it would happily
    answer with a fixed draw. Red on the base: strategy absent. Control
    (passes on the base): exhaustive needs no RNG and answers fine.
    """
    space = _space_module()
    built = space.build_space(SEEDS, [space.get_source(MUTATION)],
                              space.get_strategy("exhaustive"), depth=1)
    with pytest.raises(ValueError):
        _strategy("random", n=2).frontier(built, 0)
    # Control (passes on the base): exhaustive needs no RNG and returns
    # the full shell.
    assert space.get_strategy("exhaustive").frontier(built, 0) == tuple(
        sorted(SEEDS))
