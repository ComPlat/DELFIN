"""Named application outputs must be read from the step they name.

``_label_result_map`` zipped the pipeline's declarative specs against the
flat result list.  ``Pipeline.run`` does not append one row per spec:
``add_reactive`` extends the list with one row per INSERTED step (and one
``_reactive`` row when it inserts nothing), so every later spec is paired
one slot off, and an OutputSpec reading a step after a reactive insertion
silently reads the wrong step's data.

The test drives the pairing through ``extract_outputs`` — the function the
product calls from ``_runtime`` (both the local and the compute-node path)
and from ``platform.py`` — on a real pipeline run whose reactive callback
inserts one step.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Any, Optional

import pytest

from delfin.tools._application import Application, OutputSpec, extract_outputs
from delfin.tools._base import StepAdapter
from delfin.tools._types import StepResult, StepStatus
from delfin.tools.pipeline import Pipeline


class EchoAdapter(StepAdapter):
    """Echoes its marker kwarg into data so each step's result is identifiable."""

    name = "f4_echo"
    description = "echo marker"
    produces_geometry = False

    def execute(self, work_dir: Path, *, geometry: Optional[Path] = None,
                cores: int = 1, **kwargs: Any) -> StepResult:
        return self._make_result(
            self.name, StepStatus.SUCCESS, work_dir, time.monotonic(),
            data={"marker": kwargs.get("marker", "")},
        )


@pytest.fixture(autouse=True)
def _fake_registry(monkeypatch):
    from delfin.tools import _registry
    old_reg, old_disc = dict(_registry._REGISTRY), _registry._DISCOVERED
    _registry._DISCOVERED = True
    _registry._REGISTRY.clear()
    _registry.register(EchoAdapter())
    yield
    _registry._REGISTRY.clear()
    _registry._REGISTRY.update(old_reg)
    _registry._DISCOVERED = old_disc


def _app_with_output_on(step_label: str, key: str, out_name: str) -> Application:
    return Application(
        name="f4_app",
        outputs=(OutputSpec(name=out_name, step=step_label, key=key),),
    )


def test_output_after_a_reactive_insertion_reads_its_own_step(tmp_path):
    """Reactive inserts TWO steps for its one spec: results has one row more
    than specs, so the positional zip pairs 'last' with the second inserted
    row, not with the 'last' step itself."""
    p = Pipeline("f4", base_dir=tmp_path)
    p.add("f4_echo", label="first", marker="A")

    def insert_two(results, last, ins):
        ins.add("f4_echo", label="fixer1", marker="INS1")
        ins.add("f4_echo", label="fixer2", marker="INS2")

    p.add_reactive(insert_two)
    p.add("f4_echo", label="last", marker="B")

    result = p.run(cores=1)
    assert result.ok, [r.error for r in result.results]

    app = _app_with_output_on("last", "marker", "value")
    got = extract_outputs(app, p, result)
    assert got["value"] == "B", (
        "output 'last' must read step 'last' (marker B); the zip pairing "
        f"read slot {list(r.step_name for r in result.results)!r} instead: "
        f"got {got['value']!r}"
    )


def test_output_on_the_step_before_still_reads_it(tmp_path):
    """Control: the pairing must keep working for a step BEFORE the reactive
    spec too — passes on the base and after the fix."""
    p = Pipeline("f4c", base_dir=tmp_path)
    p.add("f4_echo", label="first", marker="A")

    def insert_none(results, last, ins):
        pass  # inserts nothing -> one '_reactive' row

    p.add_reactive(insert_none)
    p.add("f4_echo", label="last", marker="B")

    result = p.run(cores=1)
    assert result.ok
    got = extract_outputs(_app_with_output_on("first", "marker", "value"), p, result)
    assert got["value"] == "A"
