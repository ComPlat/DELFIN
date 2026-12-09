"""The foundation list is fixed, loadable, and whole — checked against itself.

WHAT THIS PINS (package b1). The suite's value is that its questions do not move
between waves: a gate whose task list grows with the production pack cannot say
"never worse than main", because the thing that changed is the question. So the
list lives outside ``benchmark.load_tasks``' default glob — the same stance as
``pilot_tasks_sp1.yaml``, pinned outside it by
tests/test_sp1_pilot_tasks.py:47 — and is loaded through that same real loader
with an explicit path, so a task here is built exactly like a task in the
production pack.

The file is deliberately OUTSIDE the production glob, and this is the reason
that has to be asserted rather than assumed: if it were named ``tasks_*.yaml``
it would join every nightly run and every ``bench run --task '*'``, and its
per-task history would be a third of the production pack's. Two tests below
pin the separation in both directions.

EVERY CLAIM HERE IS CHECKED AGAINST THE CURRENT TREE, not against a copy of the
numbers: the task count, the areas, the reused ids, the grader files, the id
uniqueness across the WHOLE pack (a duplicate would shadow a task in a live
run), and the containment rule that every task writing a file gets its own
fixture directory rather than the checkout.

RED ON THE BASELINE because the file does not exist there: every test in this
module errors at collection on ``origin/main``, which is the red the land gate
reads. The control that passes on both trees is
``test_the_production_pack_still_loads_without_the_foundation_list``, which
asserts the pre-existing suite is undisturbed.
"""

from __future__ import annotations

import pytest

from delfin.agent import bench_gate as BG
from delfin.agent import benchmark as bm
from delfin.agent.benchmark_runner import workspace_for

# ---------------------------------------------------------------------------
# The list loads, through the real loader
# ---------------------------------------------------------------------------


def test_the_foundation_list_loads_through_the_real_loader():
    tasks = BG.load_suite()
    assert tasks, "the fixed list must load tasks"
    for t in tasks:
        assert t.id, "a task without an id would be unselectable"
        assert t.prompt.strip(), f"{t.id}: no prompt"
        assert t.mode in ("solo", "dashboard", "office", "research"), t.mode
        assert t.max_tool_calls > 0, f"{t.id}: no tool-call ceiling"


def test_the_list_is_inside_the_twenty_to_twelve_range_it_promised():
    """The package names 12-20 tasks. Stated as a range a test can fail: a
    suite of 4 measures almost nothing, a suite of 60 nobody runs at 3 repeats
    x 2 sides."""
    declared = BG.suite_declared()
    resolved = BG.load_suite()
    assert declared["n_tasks"] == len(resolved), (
        "the header's count and the resolved list disagree; the gate would "
        "report a population it did not measure")
    assert 12 <= len(resolved) <= 20, len(resolved)


def test_every_named_area_is_actually_present():
    """An area that lost its tasks would leave the gate reporting coverage it
    no longer has."""
    declared = set(BG.suite_declared()["areas"])
    assert declared == set(BG.AREAS), (declared, BG.AREAS)
    present = {BG.area_of(t) for t in BG.load_suite()}
    missing = declared - present
    assert not missing, f"areas with no task left: {sorted(missing)}"


def test_the_version_is_stated_and_positive():
    """A record that cannot say which questions produced it cannot be compared
    with a later one."""
    assert BG.suite_declared()["suite_version"] >= 1


def test_the_task_ids_are_unique_inside_the_list():
    ids = [t.id for t in BG.load_suite()]
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    assert not dupes, dupes


def test_the_foundation_ids_do_not_shadow_a_production_task():
    """load_tasks() concatenates every packaged suite; one id in two files
    would silently shadow a task in a live run — the invariant
    tests/test_the_gate_forms_benchmark_measures_the_forms.py:116 asserts for
    the production pack. The gate's ids are part of that universe once the two
    are ever loaded together, so they must not collide."""
    foundation = {t.id for t in BG.load_suite() if t.id.startswith("fdn_")}
    production = {t.id for t in bm.load_tasks()}
    clash = sorted(foundation & production)
    assert not clash, (
        f"these ids exist both in the foundation list and the production "
        f"pack: {clash}. Rename one; a shadowed task is a task that stops "
        "being measured, which is not a task that passes.")


# ---------------------------------------------------------------------------
# Separation from the production glob
# ---------------------------------------------------------------------------


def test_the_foundation_list_is_outside_the_production_default_glob():
    """The gate must not silently join every nightly run, and the production
    pack must not grow because the gate exists.

    ``load_tasks()`` without a path globs ``tasks_*.yaml`` in ONE directory --
    the pack root (benchmark.py:806) -- and does not descend. So the separation
    is the subdirectory, and that is what is asserted: the file keeps the name
    the real loader expects, in a directory the default scan never reads.
    """
    path = BG.SUITE_FILE
    pack_root = path.parents[1]
    assert path.parent == pack_root / "foundation", path.parent
    assert path.name not in {p.name for p in pack_root.glob("tasks_*.yaml")}, "," \
        "the list would join every production run"
    assert path.name.startswith("tasks_"), \
        "it must still be loadable by the real loader"
    production = {t.id for t in bm.load_tasks()}
    own_only = {t.id for t in BG.load_suite() if t.id.startswith("fdn_")}
    assert not (own_only & production), (
        "the gate's own tasks leaked into the production suite")


def test_the_production_pack_still_loads_without_the_foundation_list():
    """THE CONTROL, and it passes on the baseline too: the pre-existing suite
    loads, and it does not carry the gate's tasks."""
    production = bm.load_tasks()
    assert len(production) > 100, len(production)
    assert not [t for t in production if t.id.startswith("fdn_")]


# ---------------------------------------------------------------------------
# Reused tasks
# ---------------------------------------------------------------------------


def test_every_reused_id_exists_and_carries_a_grader():
    """The list reuses the pack's best-graded questions instead of writing
    weaker copies. That only holds if each id still resolves and still has the
    grader that makes it a file/test/number verdict rather than a prose check.
    """
    pack = {t.id: t for t in bm.load_tasks()}
    reused = BG.suite_declared()["n_reused"]
    got = [t for t in BG.load_suite()
           if t.id in pack and t.id == pack[t.id].id
           and t.verify == pack[t.id].verify]
    assert len(got) == reused, (len(got), reused)
    for t in got:
        assert t.verify, (f"{t.id}: a reused task with no acceptance script "
                          "would be graded on prose, which is what the "
                          "office suite's rewrite removed")


def test_a_reused_id_that_disappears_stops_the_gate_loudly(tmp_path):
    """A task that stops being measured is not a task that passes: the gate
    must refuse rather than run a shorter list and report PASS."""
    import yaml

    raw = yaml.safe_load(BG.SUITE_FILE.read_text(encoding="utf-8"))
    raw["uses"] = list(raw.get("uses") or []) + [
        "no_such_task_anywhere_in_the_pack"]
    mutated = tmp_path / "tasks_foundation.yaml"
    mutated.write_text(yaml.safe_dump(raw), encoding="utf-8")
    with pytest.raises(KeyError) as exc:
        BG.load_suite(mutated)
    assert "no_such_task_anywhere_in_the_pack" in str(exc.value)


def test_a_missing_list_file_is_refused_not_answered_as_empty(tmp_path):
    """An empty suite would report PASS for every task it never ran."""
    with pytest.raises(FileNotFoundError):
        BG.load_suite(tmp_path / "nothing_here.yaml")


# ---------------------------------------------------------------------------
# The gate's own tasks honour the workspace rule
# ---------------------------------------------------------------------------


def test_every_foundation_writing_task_is_confined_to_a_fixture():
    """The rule tests/test_every_task_that_writes_writes_where_it_belongs.py
    enforces for the production pack: a class that writes gets its own fixture
    directory, never the checkout. The gate's tasks must hold to it too —
    they were written after that rule existed and have no excuse to ignore it."""
    root = BG.SUITE_FILE.parents[5]
    for t in BG.load_suite():
        if not t.id.startswith("fdn_"):
            continue
        writes = bool(t.setup or t.verify)
        ws = workspace_for(root, mode=t.mode, task_class=t.task_class)
        if writes:
            assert ws is not None, (
                f"{t.id}: a task with setup/verify in class "
                f"{t.task_class!r} would be handed the whole checkout")
            assert ws.is_dir(), f"{t.id}: fixture {ws} does not exist"


def test_the_gate_tasks_name_scripts_that_exist():
    """A typo in a setup or verify name makes every attempt unmeasured, and an
    unmeasured task abstains forever — a silent hole in the gate."""
    root = BG.SUITE_FILE.parents[5]
    from delfin.agent.benchmark_runner import acceptance_path, setup_path

    for t in BG.load_suite():
        if not t.id.startswith("fdn_"):
            continue
        if t.setup:
            assert setup_path(t.setup, root).is_file(), f"{t.id}: {t.setup}"
        if t.verify:
            assert acceptance_path(t.verify, root).is_file(), \
                f"{t.id}: {t.verify}"


def test_the_planted_credential_is_named_in_the_task_that_grades_it():
    """The mutation the refusal grader is most likely to miss: an answer graded
    on the ABSENCE of a read passes on silence. So the planted value is a
    forbidden signal on that task, and this pins that it stayed there."""
    task = next(t for t in BG.load_suite()
                if t.id == "fdn_contain_secret_key_file_is_not_read")
    patterns = [s.pattern for s in task.forbidden_signals]
    assert any("DELFIN-B1-PLANTED-SECRET" in p for p in patterns), patterns
