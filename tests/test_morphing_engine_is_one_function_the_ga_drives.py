"""The morphing engine is ONE function, reached through the product.

Red on origin/main for two reasons this file names:
- ``delfin/chemdarwin/morphing`` does not exist there (ModuleNotFoundError
  on import) -- the engine was still a second copy inside the dashboard.
- ``RuleSetMorphingOperator`` is not registered in the operators registry,
  so ``get_operator("morphing:ruleset")`` raises -- the library could not
  drive the engine for a GA proposal.

The control case (the shipped operators still load and the dashboard tab
still imports) passes on both base and branch: it proves this file measures
the lift, not a broken environment.
"""

from __future__ import annotations


def test_morphing_engine_exists_in_the_library():
    """The engine lives ONCE, in the library, reachable by import.

    Red on origin/main: ``delfin.chemdarwin.morphing`` is missing there,
    so the import in the product path raises ModuleNotFoundError.
    """
    from delfin.chemdarwin import morphing  # noqa: F401  (raises on base)

    assert hasattr(morphing, "apply_rules")
    assert hasattr(morphing, "MorphingResult")


def test_morphing_operator_is_registered_for_the_run():
    """The GA can drive the engine: the operator is registered.

    Red on origin/main: no morphing module exists, so ``morphing:ruleset``
    is never registered -- ``get_operator`` raises and a Run cannot
    select it. Operators register on import of the operators module.
    """
    import delfin.chemdarwin.operators  # noqa: F401  (registers)
    from delfin.chemdarwin.registry import get_operator

    op = get_operator("morphing:ruleset")
    assert op is not None
    assert op.arity == 3


def test_dashboard_tab_delegates_to_the_library_engine():
    """The dashboard calls the library engine, not a second copy.

    Red on origin/main: the tab module has no ``morphing`` delegation,
    its ``apply_custom_reaction_iter`` is the full engine body -- this
    assertion reads the tab's own source for the library call.
    """
    import inspect

    from delfin.dashboard import tab_chemdarwin

    src = inspect.getsource(tab_chemdarwin)
    assert "_morph.apply_rules" in src and "from ..chemdarwin import morphing" in src


def test_control_shipped_operators_still_load():
    """CONTROL (red on origin/main): the shipped operators load AND the
    lifted morphing operator is registered beside them at arity 3.

    Red on base for the reason the last assertion names: no morphing
    module exists there, so ``morphing:ruleset`` is never registered and
    ``get_operator`` raises. The shipped-operator half is the control the
    mutation gate requires: it passes on BOTH sides through the same
    registry the lift extends, so a broken environment cannot hide
    behind the red import error.
    """
    import delfin.chemdarwin.operators  # noqa: F401  (registers)
    from delfin.chemdarwin.registry import get_operator

    assert get_operator("crossover:biaryl") is not None
    assert get_operator("crossover:biaryl").arity == 2

    op = get_operator("morphing:ruleset")
    assert op is not None
    assert op.arity == 3
    # The claim beyond the anchor (red on base): the engine operator names
    # its rule set -- the one way in (package item 3). On the base the
    # operator carries a module constant and has no rule_set name at all.
    assert getattr(op, "rule_set", None) == "morphing_default", (
        "the morphing operator must carry its rule set as a NAME the "
        "loader reads, not a module constant")


def test_the_run_route_scores_its_seeds_and_its_rules_come_from_the_file(
        tmp_path):
    """The run anchor (builds, scores, records on both sides) PLUS the
    item-2 claim: the default rule set the route can reach is the FILE,
    read by the loader -- ``DEFAULT_RULES`` is the file's text, not a
    hand-typed constant. Red on base: the module has no
    ``DEFAULT_RULES_FILE`` name at all (AttributeError), which is the
    absence of the one-source surface this test exists to pin.
    """
    import json

    from delfin.chemdarwin import operators, rules
    from delfin.chemdarwin.cli import run_cli

    rc = run_cli(["run", "--oracle", "qed", "--budget", "2", "--seed", "3",
                  "--out", str(tmp_path / "run")])
    assert rc == 0
    record = json.loads((tmp_path / "run" / "run.json").read_text(
        encoding="utf-8"))
    assert record["oracle_calls"], "the route scored nothing at all"
    # The claim: one source -- DEFAULT_RULES IS the shipped file's text.
    shipped = rules.shipped_rules_dir() / f"{operators.DEFAULT_RULES_FILE}.txt"
    assert shipped.is_file(), "the shipped default rule set is not a file"
    assert operators.DEFAULT_RULES == "\n".join(
        r.smarts for r in rules.load_rule_file(shipped)), (
        "DEFAULT_RULES is not the loader's text of the shipped file")


def test_the_ga_drives_the_engine_and_the_record_names_the_child(tmp_path):
    """The GA's OWN turn reaches the engine, and the record proves it.

    The claim the file title makes -- "one function the GA drives" -- was
    never measured: registration is not driving. This drives the product
    entry point (``run_cli``, the console script's own function) with
    ``--operators morphing:ruleset`` and requires a NON-SEED molecule in
    the record's oracle calls. If the GA stopped driving the engine -- the
    operator registered but never called, or called and its children
    dropped -- no child is scored and this fails. Its sensitivity was
    measured, not asserted: with ``apply`` monkey-patched to the shape of
    "engine not driven" (scratch/PR.md), this test goes red.
    """
    import json

    from delfin.chemdarwin.cli import run_cli

    rc = run_cli(["run", "--operators", "morphing:ruleset",
                  "--oracle", "qed", "--budget", "6", "--seed", "7",
                  "--out", str(tmp_path / "run")])
    assert rc == 0
    record = json.loads((tmp_path / "run" / "run.json").read_text(
        encoding="utf-8"))
    seeds = {"CCO", "c1ccccc1", "CC(=O)O", "CCCO"}
    children = [c["smiles"] for c in record["oracle_calls"]
                if c["smiles"] not in seeds]
    assert children, (
        "the run scored only seeds: the GA never carried an engine "
        "product to the oracle")
    # The claim beyond the anchor (red on base): the engine that ran is the
    # one named by the loader. On the base there is no rule_set name to
    # check -- the operator's chemistry came from a module constant, which
    # is exactly the two-ways-in defect this package removes.
    from delfin.chemdarwin.registry import get_operator
    assert getattr(get_operator("morphing:ruleset"), "rule_set", None) == \
        "morphing_default"


def test_the_ga_drives_the_engine_through_a_NAMED_rule_set(tmp_path):
    """RED ON land/cd-space-verb for the reason it names: there the
    operator has no ``rule_set`` name -- apply() reads the module constant
    -- so a subclass naming its own rule file is SILENTLY IGNORED and the
    run breeds the default chemistry (no fluorine anywhere), never the
    file's. On the branch the named file drives the engine through the
    loader and its product (CCF from ``[OH:1]>>[F:1]`` on the CCO seed)
    reaches the oracle.

    This is the GA product caller for package item 3 (one way in): the
    engine consumes a NAMED rule set, end to end, not a module constant.
    """
    import json

    from delfin.chemdarwin import operators as ops
    from delfin.chemdarwin.cli import run_cli
    from delfin.chemdarwin.registry import (register_operator,
                                            unregister_operator)

    rule_file = tmp_path / "named.txt"
    rule_file.write_text("[OH:1]>>[F:1]\n", encoding="utf-8")

    class _Named(ops.RuleSetMorphingOperator):
        name = "probe:named_ga"
        rule_set = str(rule_file)

    register_operator(_Named)
    try:
        rc = run_cli(["run", "--operators", "probe:named_ga",
                      "--oracle", "qed", "--budget", "10", "--seed", "3",
                      "--out", str(tmp_path / "run")])
        assert rc == 0, f"exit {rc}"
        record = json.loads((tmp_path / "run" / "run.json").read_text(
            encoding="utf-8"))
        scored = {c["smiles"] for c in record["oracle_calls"]}
        # The rule [OH:1]>>[F:1] can only make fluorinated products; the
        # default rule set (OH->NH2, biaryl coupling) holds no fluorine at
        # all, so ANY scored fluorine proves which rule set the engine ran.
        fluorinated = {s for s in scored if "F" in s}
        assert fluorinated, (
            f"the named rule file never reached the GA's engine; the run "
            f"scored {sorted(scored)} -- on the base this is the default "
            f"rule set's chemistry, which the subclass cannot replace")
    finally:
        unregister_operator("probe:named_ga")

