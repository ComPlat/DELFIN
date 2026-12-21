"""Which members' scratch/ a swarm member gets at each start and resume.

Why a module and not lines in ``wave.py``: ``swarm/wave.py`` is a
containment path with a size budget; the rule lives here and ``wave._launch``
calls it.
"""
from __future__ import annotations


def collected_refs(run: str, task: dict, state: dict) -> list[str]:
    """The ``run/tid`` members whose scratch/ this member gets, in order.

    The task's own ``collect``, then the pair rule: a member also gets the
    scratch/ of every member it waits for (``after``, a ``.final`` ref
    read as its member) and of every member of this run that waits for
    it. A builder and its reviewer are such a pair. Each member's worktree
    is outside the other's cage, so a review written in the reviewer's
    scratch/REVIEW_<x>.md was unreadable to the builder it was about, and
    the builder's report to its reviewer (2026-12-19/20, waves
    funnel-gxtb-1912 and dash-funnel-1912: three resumes, no commit). A
    resume runs through :func:`_launch` too, so the copy is fresh at every
    resume: the review that a reviewer wrote after the builder started
    reaches the builder when it is resumed with it."""
    tid = str(task.get("id") or "")
    me = f"{run}/{tid}"
    refs: list[str] = list(task.get("collect") or [])
    for ref in task.get("after") or []:
        ref = str(ref)
        refs.append(ref[:-len(".final")] if ref.endswith(".final") else ref)
    for otid, a in sorted((state.get("agents") or {}).items()):
        waits = (a.get("task") or {}).get("after") or []
        if any(str(r) in (me, me + ".final") for r in waits):
            refs.append(f"{run}/{otid}")
    out: list[str] = []
    for ref in refs:
        if "/" in ref and ref != me and ref not in out:
            out.append(ref)
    return out
