"""The wave learns the six escape classes that beat four reviewers on 2026-12-17.

On 2026-12-17 a human-tier review found 5-6 blocking defects in EVERY pull
request that land check and the four swarm reviewers had passed (#1262,
#1266, #1270, #1271, #1253-#1255). The escapes fell in six classes the old
REVIEW_FOCUS and build rules never asked about. This suite pins the fix from
the PRODUCT entry point -- ``compose.compose`` -- not from the constants:
a focused wave brief that exists but is never composed measures nothing, and
a rule in the dictionary that reaches no brief is prose.

RED ON THE BASE for the reason each test names: on the base there is no
"adversary" focus (reviewer_brief raises WaveError), no rule M, and no
zz-rev-adversary task in a composed wave. The control test -- the four old
roles still carry their one shared brief unchanged in shape -- is green on
both trees.
"""
from __future__ import annotations

import pytest

from delfin.agent.swarm import compose, land, wave

_M = {"glm": {"provider": "blablador", "model": "alias-glm-5.3-flash"},
      "ds": {"provider": "kit", "model": "kit.deepseek-v4-flash"}}

_PK = [{"id": "p1", "title": "one", "body": "do one"},
       {"id": "p2", "title": "two", "body": "do two"}]


def _composed(run: str = "w1", **kw) -> dict:
    """One wave composed through the product's own entry, by task id."""
    spec = dict(arms=[_M["glm"], _M["ds"]], integrator=_M["ds"], lander=_M["ds"],
                reviewer=_M["glm"], fixer=_M["ds"], base="origin/main")
    spec.update(kw)
    return {t["id"]: t for t in compose.compose(run, list(_PK), **spec)}


# -- (a) the adversary reviewer, composed into every product wave ----------------

def test_the_product_wave_runs_an_adversary_reviewer():
    """A composed wave carries zz-rev-adversary beside the four old roles.

    Red on the base: compose loops REVIEW_FOCUS, and the base's four keys
    produce no adversary task -- the id set is missing 'zz-rev-adversary'.
    """
    by = _composed()
    assert "zz-rev-adversary" in by, sorted(t for t in by if t.startswith("zz-rev-"))
    adv = by["zz-rev-adversary"]
    assert adv["base"] == "wave/w1/zz-land"
    assert adv["after"] == ["w1/zz-land.final"], "the adversary reviews the bundle"
    assert set(adv["collect"]) == {"w1/zz-land", "w1/p1-int", "w1/p2-int"}, \
        "the adversary reads the integrators' reports too, like the old roles"


def test_the_adversary_brief_carries_all_six_escape_classes():
    """The adversary's shared brief names all six classes and orders RUNNING them.

    Red on the base: reviewer_brief("adversary") raises WaveError -- the role
    does not exist, which is exactly what recall measured against a role the
    wave never runs.
    """
    text = compose.reviewer_brief("adversary", run="w1", land_ref="w1/zz-land",
                                  base="origin/main")
    for phrase in ("WITHOUT its intent", "who creates it, who clears it",
                   "BEFORE the act it records", "OSC 52",
                   "PRODUCT caller", "bounded CPU"):
        assert phrase in text, phrase
    # The instruction is to RUN each attack, not to reason about it.
    assert "RUN it" in text and "do not reason about it" in text


def test_the_adversary_is_asked_the_same_question_the_wave_asks_it():
    """The recall measurement and the wave issue ONE text (the shared-brief
    rule extended to the fifth role): measure() sends reviewer_brief verbatim.

    Red on the base: review_recall.role_brief("adversary") raises.
    """
    from delfin.agent.swarm import review_recall
    base = "0" * 40
    assert review_recall.role_brief("adversary", base) == compose.reviewer_brief(
        "adversary", run=f"recall-{base[:12]}", land_ref=f"recall-{base[:12]}",
        base=base)
    assert "adversary" in review_recall.roles()


# -- (b) the build rule reaches every brief that writes code ---------------------

def test_the_build_rule_reaches_every_builder_and_lander_brief():
    """Rule M's heading is in the COMPOSED text of every stage that writes
    code -- arms, integrator, lander, fixer, and the adversary checks it.

    Red on the base: the heading is in no brief; it cannot be, the base has
    twelve rules and none of them is the six final-tier questions.
    """
    by = _composed()
    writers = [t for t in by if t.endswith(("-a1", "-a2", "-int"))
               or t in ("zz-land", "zz-fix", "zz-rev-adversary")]
    assert len(writers) >= 8, writers
    for tid in writers:
        assert "THE SIX FINAL-TIER QUESTIONS" in by[tid]["brief"], tid
    # The other four reviewers CHECK the bundle against it (BUILD_RULES is
    # what every reviewer brief pastes), so the class list is one text.
    for tid in ("zz-rev-behaviour", "zz-rev-tests", "zz-rev-safety", "zz-rev-claims"):
        assert "THE SIX FINAL-TIER QUESTIONS" in by[tid]["brief"], tid


def test_the_rule_is_data_not_prose_welded_into_one_brief():
    """M is a keyed rule the briefs pick a subset from, and its absence-cost
    is stated. Red on the base: no key "M" exists."""
    assert "M" in compose.LANDING_RULES
    assert "M" in compose.BUILD_RULES and "M" in compose.FIXER_RULES
    assert compose.LANDER_RULES[-1] == "M", "the lander carries every rule"
    text = compose.LANDING_RULES["M"]
    assert "2026-12-17" in text or "final tier" in text.lower()


# -- the brief token budget, measured not assumed --------------------------------

def test_the_new_briefs_stay_inside_the_reviewers_brief_budget():
    """Every composed reviewer brief fits the budget the review prompt pays
    from (land.MAX_REVIEW_BRIEF), and the growth the change adds is bounded.

    Red on the base: the base has no adversary role, so the caps lookup
    raises KeyError before any budget is read. On the branch it is the
    budget proof: no focus text may cross the cap -- a reviewer silently
    given a cut brief while a person read the full one is the defect. The
    spread assertions fail if any one role's brief grew out of line.
    """
    by = _composed()
    caps = {}
    for key in compose.REVIEW_FOCUS:
        n = len(by[f"zz-rev-{key}"]["brief"])
        assert n < land.MAX_REVIEW_BRIEF, (key, n, land.MAX_REVIEW_BRIEF)
        caps[key] = n
    assert "adversary" in caps, f"the wave runs no adversary: {sorted(caps)}"
    old = [n for k, n in caps.items() if k != "adversary"]
    assert max(old) - min(old) < 2500, f"one role's brief grew out of line: {caps}"
    assert caps["adversary"] - max(old) < 4000, caps


# -- CONTROL (green on both trees): the old four keep their one shared brief -----

def test_the_old_roles_still_get_exactly_their_own_shared_briefs():
    """CONTROL: each zz-rev-* brief equals reviewer_brief(role) verbatim, and
    a role the wave does not run is still refused. Green on the base and the
    branch: the change must not have disturbed what already worked."""
    by = _composed()
    for key in ("behaviour", "tests", "safety", "claims"):
        want = compose.reviewer_brief(key, run="w1", land_ref="w1/zz-land",
                                      base="origin/main")
        assert by[f"zz-rev-{key}"]["brief"] == want
    with pytest.raises(wave.WaveError) as err:
        compose.reviewer_brief("performanz", run="w1", land_ref="w1/zz-land",
                               base="origin/main")
    assert "no reviewer focus" in str(err.value)
