"""The planner's task list is read, capped, and refused when unusable.

The split arm's planner turn answers with a JSON object ``{"tasks":
[...]}``; :func:`bench_arms.parse_plan_tasks` turns that text into the
list of executor tasks the arm runs. Three things must hold, and each
has a mutant that would break it silently:

* the list is CAPPED at ``SPLIT_MAX_TASKS`` — the arm's budget bound, so
  an unbounded planner cannot spend an unbounded multiple of the solo
  arm's budget on one task;
* the items are read in ORDER — the executors work the plan in the
  planner's order, and a reordered plan is a different answer;
* unusable text (no JSON, a non-list) yields an empty list — the caller
  then runs ONE executor turn over the whole request, so a planner that
  cannot plan still answers instead of crashing the arm.

Product path: ``bench run --arm split`` ->
``bench_arms.resolve_run_arm`` -> ``split_run_once`` ->
``parse_plan_tasks`` (the planner's final text is the argument). These
tests call the function the turn calls with the text shapes the planner
produces; the end-to-end turn sequence is proved separately by
``test_the_split_arm_answers_a_gate_task_turn_by_turn``.
"""
from __future__ import annotations

import json

from delfin.agent import bench_arms as ba


def test_the_task_list_is_capped_at_the_budget_bound():
    """INPUT THAT FAILS IT: a planner answering more tasks than the cap.
    Mutant: returning the list uncapped. Then the arm would run every
    planned task and spend an unbounded multiple of the solo arm's
    budget on one task — the cap is the bound, so the excess is dropped."""
    many = [f"task {i}" for i in range(ba.SPLIT_MAX_TASKS + 3)]
    out = ba.parse_plan_tasks(json.dumps({"tasks": many}))
    assert len(out) == ba.SPLIT_MAX_TASKS, (
        f"the list should be capped at {ba.SPLIT_MAX_TASKS}, got {len(out)}")
    assert out == many[:ba.SPLIT_MAX_TASKS]


def test_the_task_list_keeps_the_planners_order():
    """INPUT THAT FAILS IT: a plan whose order matters. Mutant: reversing
    or sorting the list. The executors work the plan in the planner's
    order; a reordered plan is a different answer to the task."""
    plan = ["first read the file", "then write the answer", "last report"]
    out = ba.parse_plan_tasks(json.dumps({"tasks": plan}))
    assert out == plan, f"order changed: {out!r} != {plan!r}"


def test_unusable_planner_text_yields_no_tasks():
    """INPUT THAT FAILS IT: text that is not the plan object. Mutant:
    raising instead of returning []. The caller turns an empty list into
    one executor turn over the whole request, so a planner that cannot
    plan still answers; a raise would crash the arm on a bad plan."""
    assert ba.parse_plan_tasks("I could not produce a plan.") == []
    assert ba.parse_plan_tasks("") == []
    assert ba.parse_plan_tasks(json.dumps({"tasks": "not a list"})) == []
    assert ba.parse_plan_tasks(json.dumps({"other": ["x"]})) == []