"""Red tests for the registry contract (review round 2, blocker N1).

The shared constructor file (tests/test_architector_and_molsimplify_are_constructors.py)
parameterises over every registered tool and pins two invariants etkdg broke:

1. ``eb.tool_python(tool)`` answers for EVERY registered tool without
   raising -- an in-process tool runs in this interpreter.
2. Both dashboard tabs hand out a ``<tool>_button`` for every registered
   tool, so a build can be pressed from the UI.

These tests pin the etkdg legs of that contract directly.
"""
import delfin.common.external_builders as eb


def test_tool_python_answers_for_in_process_tools():
    # was: KeyError 'python_env' from own_env's TOOLS entry.
    python = eb.tool_python("etkdg")
    assert python, "tool_python returned nothing for etkdg"
    assert python != "", python


def test_etkdg_button_exported_by_the_editor():
    import inspect
    from delfin.dashboard import structure_editor as se
    text = inspect.getsource(se.Editor.exported.fget)
    assert "etkdg_button" in text, "the editor does not export etkdg_button"
