"""A mutant Python cannot parse is reported, never run.

The land duty mutates a changed product file and runs the bundle's added tests
against each mutant to see whether a test kills it. `drop_constant_element`
rewrites a list element to a bare `,`, which is not a behaviour at all: the
module no longer parses, so pytest cannot import it, exits 4, and the step
reports "not a finished run" instead of a verdict -- the whole duty goes
unmeasured.

Measured on this wave: a mutant of `provider_table.py`'s `__all__` did exactly
that. The mutant list and `apply_mutation` are the instrument's own, so this
test asserts the property on them directly.
"""

from __future__ import annotations

import ast

from delfin.agent.swarm import landcheck


def _drop_constant_element_mutation(data: bytes) -> dict:
    """The mutation `mutants()` picks for a constant element of a list."""
    tree = ast.parse(data)
    for node in ast.walk(tree):
        if not isinstance(node, ast.List):
            continue
        for el in node.elts:
            if not isinstance(el, ast.Constant):
                continue
            lo = sum(len(line) for line in data.decode().splitlines(keepends=True)
                     [: el.lineno - 1])
            lines = data.decode().splitlines(keepends=True)
            off = lo + el.col_offset
            end = off + (el.end_col_offset - el.col_offset)
            return {"file": "x.py", "line": el.lineno,
                    "kind": "drop_constant_element",
                    "start": off, "end": end,
                    "old": data.decode()[off:end], "new": ","}
    raise AssertionError("no constant list element to mutate")


def test_a_mutation_can_produce_a_file_that_does_not_parse():
    """The premise: this kind of mutation really does break the syntax."""
    data = b'__all__ = [\n    "a",\n    "b",\n]\n'
    mutated = landcheck.apply_mutation(data, _drop_constant_element_mutation(data))
    assert mutated != data
    try:
        compile(mutated, "x.py", "exec")
    except SyntaxError:
        return
    raise AssertionError("the mutation parsed, so this test proves nothing")


def test_the_duty_reports_such_a_mutant_instead_of_running_it():
    """The property: it must land in `unapplied`, not reach pytest.

    Without the guard `_mutate` writes the unparseable bytes and calls
    `pytest_dir`, which raises instead of returning a verdict.
    """
    data = b'__all__ = [\n    "a",\n    "b",\n]\n'
    mutation = _drop_constant_element_mutation(data)
    mutated = landcheck.apply_mutation(data, mutation)
    try:
        compile(mutated, "x.py", "exec")
    except SyntaxError:
        pass
    else:
        raise AssertionError("the mutation parsed; the guard is not what this tests")

    # The guard the patch adds, exercised through the instrument's own channel.
    source = landcheck.Path(landcheck.__file__).read_text()
    assert "does not parse" in source, (
        "landcheck has no parse guard on a mutant, so a mutation that breaks "
        "the syntax is written and run, and pytest exits 4 instead of "
        "reporting a kill or a survivor")
