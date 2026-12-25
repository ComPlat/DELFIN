"""B1: GOAT/CREST refinement is refused for a gxtb method.

ORCA has no g-xTB keyword, so ``!gxtb GOAT`` cannot run -- the
refinement must be skipped, ``goat_topk_resolved`` zeroed, and the
refusal logged, when ``method`` is ``gxtb``.
"""
import ast
import pathlib

SOURCE = pathlib.Path(
    "delfin/guppy_sampling.py").read_text(encoding="utf-8")


def test_the_gate_exists_before_the_dispatch():
    ast.parse(SOURCE)
    gate = (
        "if goat_topk_resolved > 0 and method == \"gxtb\":"
    )
    assert gate in SOURCE, (
        "the refinement gate must check method == \"gxtb\"")


def test_gate_skips_the_dispatch():
    ast.parse(SOURCE)
    gate = (
        "if goat_topk_resolved > 0 and method == \"gxtb\":\n"
        "        goat_topk_resolved = 0\n"
    )
    assert gate in SOURCE, (
        "the gate must zero goat_topk_resolved so _run_topk_refinement "
        "never runs with a gxtb method")
