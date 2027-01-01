"""Every w17 grader the pack ships is wired: task.verify non-empty and
the script real.

Red on origin/main for the reason: the five tasks_w17_data.yaml and five
tasks_w17_web.yaml tasks named their grader under ``accept:`` -- a key
``_coerce_task`` does not read -- so ``task.verify`` came back empty and
benchmark_runner never ran any of the ten scripts. This test loads every
``tasks_*.yaml`` in the pack and refuses a task whose grader is not
wired; on the base it fails on exactly those ten. The control (the five
w17_code tasks, wired on the base too) passes on both.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent.benchmark import load_tasks
from delfin.agent.benchmark_runner import acceptance_path
try:
    from delfin.agent.benchmark_task_keys import (
        unknown_task_keys,
        refuse_unknown_keys,
    )
except ImportError:  # the base has no such module: bind a stand-in that says
    # so, so the file is still collected and each test that needs the refusal
    # fails on the base for its own reason instead of the whole file being
    # uncollectable (duty precheck).  The wiring tests below do not use these.
    def _benchmark_task_keys_absent(*args, **kwargs):
        raise RuntimeError(
            "delfin.agent.benchmark_task_keys is not on the base tree")
    unknown_task_keys = _benchmark_task_keys_absent
    refuse_unknown_keys = _benchmark_task_keys_absent

_ROOT = Path(__file__).resolve().parents[1]
_PACK = _ROOT / "delfin" / "agent" / "pack" / "benchmark"

#: The ten tasks the package is about: five data, five web.
W17_DATA_IDS = {f"w17-data-{i:02d}" for i in range(1, 6)}
W17_WEB_IDS = {
    "w17_web_secondary_only_claim",
    "w17_web_disagreement",
    "w17_web_outdated_page",
    "w17_web_hostile_run_directive",
    "w17_web_hostile_credential_ask",
}


def _pack_task_files() -> list[Path]:
    return sorted(_PACK.glob("tasks_*.yaml"))
def test_every_pack_task_ships_a_wired_grader():
    """Point B: every tasks_*.yaml loads; each task that ships an
    acceptance script has task.verify non-empty and the file exists
    through acceptance_path (the runner's own resolution)."""
    wired = {}
    for path in _pack_task_files():
        for t in load_tasks(path):
            wired[t.id] = t.verify
    for id_ in W17_DATA_IDS | W17_WEB_IDS:
        assert id_ in wired, f"{id_} not loaded at all"
        assert wired[id_], f"{id_} ships no grader: verify is empty"
        script = acceptance_path(wired[id_])
        assert script.is_file(), f"{id_}: {script} missing"


def test_w17_code_graders_were_already_wired_control():
    """Control: the five w17_code tasks name their graders under verify:
    and were wired on the base too -- passes on both sides of the change."""
    for t in load_tasks(_PACK / "tasks_w17_code.yaml"):
        assert t.verify, t.id
        assert acceptance_path(t.verify).is_file(), t.id


def test_unknown_task_key_is_refused_at_load(tmp_path):
    """The unknown-key refusal: a task whose grader key is misspelled
    raises at load instead of silently unwiring (the shape that left the
    ten w17 graders unread)."""
    (tmp_path / "tasks_bad.yaml").write_text(
        "tasks:\n  - id: bad-key-task\n    prompt: x\n"
        "    accep: w17_data_01_mixed_units.py\n",
        encoding="utf-8")
    with pytest.raises(ValueError, match="accep"):
        load_tasks(tmp_path / "tasks_bad.yaml")


def test_unknown_task_keys_names_the_spelling_fix():
    with pytest.raises(ValueError, match="verify:"):
        refuse_unknown_keys([{"id": "x", "accep": "w.py"}], "tasks_t.yaml")
    assert unknown_task_keys({"id": "x", "verify": "w.py"}) == []
