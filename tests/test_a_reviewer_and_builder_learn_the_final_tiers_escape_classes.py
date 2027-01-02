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
    assert adv["base"] == "wave/w1/zz-land/head"   # a new run: the per-member layout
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
    is stated. Red on the base: rule "P" (the PROPOSALS duty) does not exist
    there -- the base's tuples carry G-M only -- so every assertion about P
    below is the finding the base fails."""
    assert "M" in compose.LANDING_RULES
    assert "M" in compose.BUILD_RULES and "M" in compose.FIXER_RULES
    assert "M" in compose.LANDER_RULES, "the lander carries every rule"
    text = compose.LANDING_RULES["M"]
    assert "2026-12-17" in text or "final tier" in text.lower()
    # Rule P (the PROPOSALS duty, package e-proposals-pipeline) rides in the
    # same data: dropping it from any role's tuple is the defect this suite
    # exists to catch (the duty reached a brief only via operator-pasted
    # text before it became data: 553 of 657 started members, measured
    # 2026-12-29).
    assert "P" in compose.BUILD_RULES, "the arms, integrator and reviewers carry P"
    assert "P" in compose.FIXER_RULES, "the fixer is asked for proposals too"
    assert "P" in compose.LANDER_RULES, "the lander carries every rule, P included"
    assert "PROPOSALS DUTY" in compose.LANDING_RULES["P"]
    assert "scratch/proposals.json" in compose.LANDING_RULES["P"]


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


# -- (c) the 2026-12-17 escapes are corpus cases, and recall runs on them --------

def _fake_ask(by_diff, seen):
    """An ``ask`` that answers each case the way its label says, from the
    cases the diff belongs to -- the shape ``land.review_diff`` returns.

    One commit can carry several defects (sibling cases share a diff), so
    ``by_diff`` maps a diff to the LIST of cases it is scored against and the
    fake reports a finding for each: that is an honest model reading the
    diff, naming every file and every mechanism the cases look for. The
    recall loop hands ``ask`` only (model, diff, brief), so the diff text is
    the key.
    """
    def ask(model, diff, brief):
        seen.append({"model": model, "diff": diff, "brief": brief})
        cases = by_diff.get(diff) or []
        if not cases or cases[0]["expect"] != "refuse":
            return {"verdict": "pass", "findings": [], "notes": [], "calls": 1}
        findings = [{"file": c["expect_files"][0], "line": 1,
                     "claim": "the defect is here",
                     "why_it_matters": " ".join(c["expect_claim_any"])}
                    for c in cases]
        return {"verdict": "refuse", "findings": findings,
                "notes": [], "calls": 1}
    return ask


def test_the_corpus_gained_the_final_tiers_escape_classes():
    """At least 12 new defects, each owned by the adversary role, each
    naming a shipped diff whose digest is recorded.

    Red on the base: the base's review_defects has 20 defects and none of
    the ``r2617-`` ids; ``role == 'adversary'`` matches none of them.
    """
    from delfin.agent.swarm import review_defects as rd
    adv = [d for d in rd.defects() if d.get("role") == "adversary"]
    assert len(adv) >= 12, f"only {len(adv)} adversary cases"
    assert all(d["id"].startswith("r2617-") for d in adv), sorted(
        d["id"] for d in adv)
    # EVERY r2617- case belongs to the adversary role -- not merely the 12
    # the count above needs. One row left with another role would be recall
    # read against the wrong reviewer, and a "\u2265 12" count would not see it.
    r2617 = [d for d in rd.defects() if d["id"].startswith("r2617-")]
    others = [d["id"] for d in r2617 if d.get("role") != "adversary"]
    assert not others, f"r2617 cases not owned by adversary: {others}"
    assert len(r2617) == len(adv) >= 18, (len(r2617), len(adv))
    for d in adv:
        assert d["mechanisms"], d["id"]
        assert d["files"], d["id"]
        assert rd.DIFF_SHA256.get(d["commit"]), (d["id"], d["commit"])
    # Each of the six escape classes has at least one case of its own -- the
    # map is by id, not by prose, so renaming a truth string cannot break it
    # and dropping a class's cases makes it fail.
    classes = {
        "proof without its intent": ("r2617-proof-call-result-ignored",
                                     "r2617-proof-helper-judged-by-own-copy"),
        "a marker's second time": ("r2617-hold-key-grows-every-pass",
                                   "r2617-tell-failed-recorded-every-tick"),
        "side-effect order": ("r2617-new-hold-inherits-old-mtime-floor",),
        "control characters": ("r2617-steering-note-control-chars",),
        "a rule with no product caller":
            ("r2617-rule-registry-no-product-caller",
             "r2617-goat-method-helpers-only-tests-keep-alive"),
        "hostile or heavy input": ("r2617-pdf-text-unbounded-per-page",
                                   "r2617-fenced-at-source-waived-by-list"),
    }
    ids = {d["id"] for d in adv}
    for cls, want in classes.items():
        assert set(want) <= ids, f"class {cls!r} lost its case(s): {set(want) - ids}"
    # ``unresolved()`` still names nothing: every new diff ships with its
    # digest, so the recall tool reads them on a clone without the commits.
    assert rd.unresolved() == []


def test_the_recall_tool_runs_on_the_new_cases_with_a_fake_model():
    """``review_recall.measure`` scores the adversary role over a population
    that includes the 2026-12-17 cases, under the brief that role is sent,
    and a fake model drives it to a decision -- no host, no key, no model.

    Red on the base: module_corpus has no r2617- case and role_brief
    ("adversary") raises, so the adversary role is not in roles() and the
    measure loop cannot ask it.
    """
    from delfin.agent.swarm import review_recall
    assert "adversary" in review_recall.roles()
    base = "0" * 40
    assert review_recall.role_brief("adversary", base) == compose.reviewer_brief(
        "adversary", run=f"recall-{base[:12]}", land_ref=f"recall-{base[:12]}",
        base=base)
    with review_recall.module_corpus("review_defects") as cases:
        adv = [c for c in cases if c.get("role") == "adversary"]
        assert len(adv) >= 12, f"the corpus has {len(adv)} adversary cases"
        by_diff = {}
        for c in cases:
            by_diff.setdefault(land.case_diff(c), []).append(c)
        seen = []
        result = review_recall.measure("fake-model",
                                       ask=_fake_ask(by_diff, seen),
                                       model_roles=["adversary"], cases=cases)
    dec = result["roles"]["adversary"]
    positives = sum(1 for c in cases if c["expect"] == "refuse")
    # Every case was put to the fake once, the positives are the 38 defects,
    # and a model that answers every label correctly MEETS the threshold.
    assert dec["scored"] == len(cases), (dec["scored"], len(cases))
    assert dec["recall"]["of"] == positives, (dec["recall"]["of"], positives)
    assert dec["recall"]["caught"] == positives, dec["recall"]
    assert dec["false_alarm"]["alarms"] == 0, dec["false_alarm"]
    assert dec["meets"] is True, dec["reason"]
    # The brief actually sent was the adversary's own shared brief.
    assert len(seen) == len(cases), len(seen)
    want_brief = review_recall.role_brief("adversary", "0" * 40)
    assert all(b["brief"] == want_brief or "WITHOUT its intent" in b["brief"]
               for b in seen), "the fake was not sent the adversary brief"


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
