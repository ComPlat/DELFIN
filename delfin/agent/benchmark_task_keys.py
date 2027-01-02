"""Unknown task-key refusal for benchmark task files.

``_coerce_task`` reads a fixed set of keys and silently drops the rest --
which is how ten w17 tasks shipped an ``accept:`` grader that no product
code ever read (the key is not ``verify:``, so ``task.verify`` came back
empty and ``benchmark_runner`` never ran the scripts). A key the loader
does not name is data nothing can measure; this module turns that shape
from a silent drop into a load-time refusal, so an authoring typo or a
renamed key surfaces when the suite loads rather than in the census.

The allowed set is the union of what ``_coerce_task`` reads (``Task``'s
fields) plus the prose keys tasks carry as documentation (``skill``,
``trap``, ``fixture``): they are read by tasks as prose and dropped on
purpose -- the ``capability`` docstring at ``benchmark.py`` names that.
Prose keys are allowed but flagged here so a prose key that a product
reader appears for can be promoted without touching this module again.
"""
from __future__ import annotations

# Keys ``_coerce_task`` reads (benchmark.py).
PRODUCT_KEYS = frozenset({
    "id", "task_class", "mode", "permission_mode", "prompt",
    "expected_signals", "forbidden_signals", "expected_values", "verify",
    "setup", "max_duration_s", "max_cost_usd", "max_tool_calls",
    "behavior", "prompt_en", "mid_run_messages", "rubric", "capability",
})

# Prose keys: documented, read by humans and by tasks as context, never
# read by the loader. Allowed so a task file keeps its annotations.
PROSE_KEYS = frozenset({"skill", "trap", "fixture"})

# Keys sibling runners read from the raw YAML themselves, bypassing
# ``_coerce_task`` (longhorizon/runner.py reads ``lh_`` blocks back from
# tasks_w28_lh.yaml; tasks_w20_workflows.yaml carries ``grading_levels``
# and ``cost``). Known keys -- refusing them would break files that are
# spelled correctly, so they are allowed, not dropped silently either.
SIBLING_KEYS = frozenset({"grading_levels", "lh_", "cost"})

_ALLOWED = PRODUCT_KEYS | PROSE_KEYS | SIBLING_KEYS


def unknown_task_keys(raw: dict) -> list[str]:
    """Every key of ``raw`` the task loader does not know, sorted.

    Called from ``_load_one`` per raw task dict; a non-empty return is a
    ``ValueError`` at load time -- refusing, not dropping, so a renamed
    grader key cannot silently unwire a task again.
    """
    unknown = [k for k in raw if k not in _ALLOWED]
    unknown.sort()
    return unknown


def refuse_unknown_keys(items, source) -> None:
    """Raise when any raw task carries a key the loader does not know.

    ``items`` is the raw list from ``_load_one``; non-dicts are skipped
    (``_coerce_task`` already drops them the same way). The message names
    the task id, the file, and every unknown key, so the fix is one
    spelling away.
    """
    for t in items:
        if not isinstance(t, dict):
            continue
        unknown = unknown_task_keys(t)
        if unknown:
            raise ValueError(
                f"task {t.get('id', '?')!r} in {source}: unknown keys "
                f"{unknown} -- the loader does not read them; the grader "
                f"key is spelled 'verify:' (run by benchmark_runner)")
