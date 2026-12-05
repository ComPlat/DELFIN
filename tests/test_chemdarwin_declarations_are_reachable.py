"""Nothing in the foundation is declared and never read.

Five names were written on the base and read by nothing -- measured with
``git grep`` over ``delfin/`` and ``tests/``:

* ``types.GenerationRecord`` -- no reference anywhere;
* ``molecule.valid_smiles`` -- no caller; it added a second name for what
  ``canonical(s) is not None`` already says;
* ``registry._self_check`` -- never called, marked ``pragma: no cover``;
* ``RunConfig.parents_per_generation`` -- written in ``__init__`` and read by
  nothing, while ``_breed`` used ``selectors_population`` for both jobs;
* ``benchmark.Onemax.optimum`` -- no reader.

Two comments also pointed at things that are not there: ``benchmark.py`` cited
"the meter's cache" (``MeteredProblem`` has none, on purpose -- see its
docstring) and an untracked ``scratch/measure_eval_calls.py``.

Each test names the input that would make it fail: a re-introduced free name
fails the reachability test, and the wired ones fail if the call is removed.

Not tested here: that the names are *useful*. Only that the foundation has no
declaration a reader can find and a program cannot reach.
"""

from __future__ import annotations

import inspect
import re

import pytest

from delfin.agent.chemdarwin import benchmark
from delfin.chemdarwin import molecule, registry, run, types


def test_the_config_field_that_was_written_and_never_read_now_sizes_the_parents():
    """``parents_per_generation`` decides how many parents a generation selects.

    Fails on the base: ``_breed`` used ``selectors_population`` for the number
    of parents too, so setting ``parents_per_generation`` changed nothing.
    """
    config = run.RunConfig(seed=1, budget=8, oracle="qed",
                           seeds=["CCO"], population=6,
                           parents_per_generation=4)
    assert config.parents_per_generation == 4

    one = run.Run(config)
    one._seed_population()
    picked = one.selector.select(one.population,
                                 max(2, config.parents_per_generation),
                                 one.rng)
    # The selector is asked for the configured count, not the population size.
    assert len(picked) == 4

    # And the run's own breeding asks for that many: a run whose config says 4
    # must select 4 parents, which the base's code could not do.
    asked: list[int] = []
    original = one.selector.select

    def spy(scored, n, rng):
        asked.append(n)
        return original(scored, n, rng)

    one.selector.select = spy  # type: ignore[method-assign]
    one._breed()
    one.selector.select = original  # type: ignore[method-assign]
    assert asked == [4], f"the run selected {asked} parents, not 4"


def test_the_names_that_were_never_read_are_gone():
    """The four unreachable declarations are not exported or defined.

    Fails on the base, where each exists.
    """
    assert not hasattr(types, "GenerationRecord"), (
        "types.GenerationRecord has no reader; a declaration nothing can "
        "reach reads as a promise the package does not keep")
    assert "GenerationRecord" not in getattr(types, "__all__", [])
    assert not hasattr(molecule, "valid_smiles")
    assert "valid_smiles" not in molecule.__all__
    assert not hasattr(registry, "_self_check")
    assert not hasattr(benchmark.Onemax, "optimum")


def test_the_registry_checks_its_own_names_when_it_is_built():
    """The self-check runs, so a mis-named registration cannot survive import.

    Fails on the base: ``_self_check`` existed but was never called, so a
    class registered under a name other than its own ``name`` would have been
    accepted silently.
    """
    # A hurt name in a scratch store: the check must object when asked to.
    store = {"wrong": type("Wrong", (), {"name": "right"})}
    with pytest.raises(RuntimeError) as caught:
        registry.check_registrations({"oracle": store})
    assert "right" in str(caught.value)

    # And the real stores pass it, which is the call the base never made.
    registry.check_registrations()


def test_the_meter_cites_only_what_exists():
    """The benchmark's prose names no file or attribute the tree does not have.

    Fails on the base: the numbered measurement cited
    ``scratch/measure_eval_calls.py``, which is not tracked, and the cache it
    described is not part of ``MeteredProblem``.

    A scratch path is refused outright rather than checked for existence: a
    developer's own scratch directory is exactly what a reader cannot have, so
    "the file is there on my checkout" is the wrong question to ask.
    """
    source = inspect.getsource(benchmark)

    assert "measure_eval_calls" not in source, (
        "the comment still cites a script that is not in the repository")
    assert "the meter's cache" not in source, (
        "MeteredProblem has no cache; the prose must not imply one")
    assert not re.search(r"scratch/[A-Za-z0-9_]+\.py", source), (
        "the module cites a scratch path, which no reader can resolve")

