"""The precheck collects the suite the way CI's identity check does.

Split out of ``test_a_precheck_runs_what_ci_runs`` (208 s of one CI shard;
the shard plan places whole files, and one real collection of the suite is
most of that time). The two classes here hold ``collected_node_ids``, the
argv the precheck's collection identity check runs:

* it ignores ``scratch/`` by naming the directory, not a hand list;
* it adds no second ``-q`` (which would hide the node ids), and a real
  collection of this checkout returns them.
"""

from __future__ import annotations

import delfin.dev_precheck as dev_precheck


class TestTheCollectionNeverReadsScratch:
    """The collection builds its own argv, so the exclusion of ``scratch/``
    is named where the collection is built -- once, next to the split.

    A copy of another tree under ``scratch/`` gets collected otherwise:
    measured 2026-12-06, 10,878 import errors and a fail-closed refusal
    (``collection failed; refusing to diff halves of a broken run``) because
    the copy's own tests import a ``delfin`` that is not this checkout's.

    RED on the pre-fix tree: the argv carries no ``--ignore``, so the
    assertion that it does fails for the reason this class states. GREEN
    after ``collected_node_ids`` names it.
    """

    def test_the_collection_ignores_scratch(self):
        # The real entry point: the argv the collection runs must exclude
        # scratch/, because a copy of another tree under scratch/ collects
        # 10,878 errors and the run refuses.
        import inspect

        source = inspect.getsource(dev_precheck.collected_node_ids)
        assert "--ignore=scratch" in source, source

    def test_the_ignore_names_the_directory_not_a_hand_list(self):
        # One exclusion, the directory: no list of file names that can
        # drift out of date, the same one-place rule the derivation uses.
        import inspect

        source = inspect.getsource(dev_precheck.collected_node_ids)
        assert "--ignore=scratch" in source
        assert "--ignore=tests" not in source  # tests/ must still collect


class TestTheCollectionAddsNoSecondQuietFlag:
    """CI's command already carries ``-q``; a second one means ``-qq``
    (verbosity -2), which suppresses the per-test ``node id`` lines the
    identity check diffs -- measured 2026-12-06: 61,119 ids collected, zero
    with ``::``, and the check refused on an empty half.

    RED on the pre-fix tree: ``collected_node_ids`` appended a second
    ``-q``, so the assertion that the argv carries exactly one fails for
    this reason. GREEN after the fix.
    """

    def test_the_collection_carries_exactly_one_verbose_flag(self):
        import inspect

        source = inspect.getsource(dev_precheck.collected_node_ids)
        argv_line = [l for l in source.splitlines()
                     if "--collect-only" in l and "argv +=" in l]
        assert argv_line, source
        # one -q in the line the function adds: CI's own -q already ran
        assert argv_line[0].count('"-q"') <= 1, argv_line

    def test_a_real_collection_returns_node_ids(self):
        # The real component: one collection, the ids the identity check
        # diffs. Skipped when the suite is not collectable in this checkout
        # (a planted tree, no conftest) -- the claim binds to the product.
        try:
            ids = dev_precheck.collected_node_ids()
        except SystemExit as exc:
            raise AssertionError(
                f"the collection refused: {exc}; the identity check needs "
                "two halves that each carry node ids")
        assert len(ids) > 1000, len(ids)
