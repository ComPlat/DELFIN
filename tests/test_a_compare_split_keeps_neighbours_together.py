"""The comparison's task set is cut into compare, selection and vault parts
with no neighbours across them.

A harness that improves itself on a task set overfits it; a winner is only
confirmed on tasks its loop never saw. ``tasks.split`` therefore keeps in
ONE part every task of the same landing merge and of the same fix commit
(a shared file is reported, ``tasks.file_overlap``, not joined), places a task an arm has already
been run on in ``compare``, and is deterministic for a fixed salt.
"""
from __future__ import annotations

from delfin.agent.bench_compare import tasks


def _rows(n):
    rows, landing = [], {}
    for i in range(n):
        rows.append({"id": f"pr{i}", "fix": f"f{i}", "difficulty": "easy",
                     "source_files": [f"delfin/m{i}.py"]})
        landing[f"pr{i}"] = f"main{i // 3}"      # three tasks per batch merge
    rows[10]["source_files"].append("delfin/m20.py")   # pr10 and pr20 share a file
    return rows, landing


def _part_of(parts):
    return {r["id"]: name for name, rows in parts.items() for r in rows}


def test_no_batch_fix_or_file_is_in_two_parts():
    rows, landing = _rows(60)
    parts = tasks.split(rows, landing, salt="s")
    where = _part_of(parts)
    assert len(where) == 60
    for r in rows:
        mates = [o for o in rows if landing[o["id"]] == landing[r["id"]]]
        assert {where[o["id"]] for o in mates} == {where[r["id"]]}
    over = tasks.file_overlap(parts)
    if where["pr10"] != where["pr20"]:
        key = [k for k in over if set(k.split("/")) == {where["pr10"], where["pr20"]}][0]
        assert over[key] == ["delfin/m20.py"]
    sizes = {k: len(v) for k, v in parts.items()}
    assert sizes["compare"] > sizes["selection"] > sizes["vault"] > 0, sizes


def test_an_exposed_task_and_its_group_stay_in_compare():
    rows, landing = _rows(30)
    where = _part_of(tasks.split(rows, landing, salt="s", exposed=["pr4"]))
    assert where["pr3"] == where["pr4"] == where["pr5"] == "compare"


def test_the_split_is_fixed_by_its_salt():
    rows, landing = _rows(40)
    a = tasks.split(rows, landing, salt="x")
    b = tasks.split(list(reversed(rows)), landing, salt="x")
    assert {k: tasks.list_digest(v) for k, v in a.items()} == \
        {k: tasks.list_digest(v) for k, v in b.items()}
