"""A builder and its reviewer read each other's scratch/.

Input: two members of one run in their own worktrees, a builder and a
reviewer whose task waits for it (``after``). The reviewer writes
``scratch/REVIEW_<builder>.md`` in its own worktree, and the builder
wrote ``scratch/PR.md`` in its own.

Output: what ``wave.collected_refs`` names for each side, and the files
that ``wave._copy_in`` puts under ``scratch/arms/<other>/`` for each of
them, as ``wave._launch`` does at every start and resume.

Semantics under test. Each worktree is outside the other member's cage.
Before the pair rule, a review was written where the builder it was
about could not read it, and the builder's report likewise for its
reviewer (2026-12-19/20, waves funnel-gxtb-1912 and dash-funnel-1912:
three resumes and no commit; the members said the file was "outside my
sandbox"). The rule only adds copies, so an explicit ``collect`` keeps
its order, a ``.final`` ref is read as its member, and a member never
collects itself.
"""
from __future__ import annotations

from delfin.agent.swarm import wave

RUN = "pairrun"


def _state():
    return {"agents": {
        "b1": {"task": {"id": "b1", "after": []}},
        "r1": {"task": {"id": "r1", "after": [f"{RUN}/b1"]}},
        "lander": {"task": {"id": "lander", "after": [f"{RUN}/b1.final"],
                            "collect": ["other/x"]}},
        "solo": {"task": {"id": "solo"}},
    }}


def test_the_builder_collects_the_reviewer_that_waits_for_it():
    st = _state()
    got = wave.collected_refs(RUN, st["agents"]["b1"]["task"], st)
    assert f"{RUN}/r1" in got, got
    assert f"{RUN}/lander" in got, "a .final waiter is a reader of b1 too"


def test_the_reviewer_collects_the_builder_it_waits_for():
    st = _state()
    assert wave.collected_refs(RUN, st["agents"]["r1"]["task"], st) == [f"{RUN}/b1"]


def test_an_explicit_collect_keeps_its_place_and_a_final_ref_is_its_member():
    st = _state()
    got = wave.collected_refs(RUN, st["agents"]["lander"]["task"], st)
    assert got == ["other/x", f"{RUN}/b1"], got


def test_an_unpaired_member_collects_nothing_and_never_itself():
    st = _state()
    st["agents"]["solo"]["task"]["after"] = [f"{RUN}/solo"]
    assert wave.collected_refs(RUN, st["agents"]["solo"]["task"], st) == []


def test_the_review_lands_in_the_builders_worktree_and_back(tmp_path, monkeypatch):
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    b = tmp_path / RUN / "b1"
    r = tmp_path / RUN / "r1"
    (b / "scratch").mkdir(parents=True)
    (r / "scratch").mkdir(parents=True)
    (b / "scratch" / "PR.md").write_text("builder report\n")
    (r / "scratch" / "REVIEW_b1.md").write_text("REVIEW: rework, line 12\n")
    st = _state()
    for me, wt in (("b1", b), ("r1", r)):
        for ref in wave.collected_refs(RUN, st["agents"][me]["task"], st):
            orun, _, otid = ref.partition("/")
            wave._copy_in(wave.run_dir(orun) / otid, wt, f"scratch/arms/{otid}")
    assert (b / "scratch/arms/r1/REVIEW_b1.md").read_text() == "REVIEW: rework, line 12\n"
    assert (r / "scratch/arms/b1/PR.md").read_text() == "builder report\n"
