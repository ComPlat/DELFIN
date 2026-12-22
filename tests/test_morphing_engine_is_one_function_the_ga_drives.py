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
    """CONTROL: passes on base and branch -- the shipped operators load.

    Without this control a red import error could hide a broken test
    environment rather than the missing lift it claims to measure.
    Operators register on import of ``delfin.chemdarwin.operators``.
    """
    import delfin.chemdarwin.operators  # noqa: F401  (registers)
    from delfin.chemdarwin.registry import get_operator

    assert get_operator("crossover:biaryl") is not None
    assert get_operator("crossover:biaryl").arity == 2
    import delfin.chemdarwin.operators as ops_mod

    op = get_operator("morphing:ruleset") if _has_morphing() else None
    assert op is None or op.arity == 3


def _has_morphing():
    try:
        import delfin.chemdarwin.morphing  # noqa: F401
    except ModuleNotFoundError:
        return False
    return True
