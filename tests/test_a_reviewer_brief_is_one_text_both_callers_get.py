"""The reviewer's instruction is one text, and both callers get that one.

``compose.reviewer_brief`` exists for one reason: the wave's reviewers and a
measurement of those reviewers must be asked the SAME question.  Before it, the
instruction was assembled inline inside ``compose()``, so anything that wanted
to ask a reviewer the wave's question had to copy the text -- and a measurement
of a copy measures the copy.

This test holds the two properties that make the shared text worth sharing, and
it drives the product entry point (``compose.compose``, which writes the task
list ``wave.start`` runs) rather than the helper it is checking:

* the brief the composed ``zz-rev-<role>`` task carries IS
  ``reviewer_brief(role, ...)`` -- not a re-assembly that happens to look alike
  today and can drift tomorrow;
* that one text carries the role's own focus and the base it was filled with,
  so the roles stay distinguishable and the question is about the branch being
  reviewed.

The second half is the part a copy cannot pass: it asks a role the wave does
not run and requires a refusal, so a measurement cannot quietly score a role
that no longer exists.
"""
from __future__ import annotations

import pytest

from delfin.agent.swarm import compose, wave

_PACKAGES = [{"id": "p1", "title": "a package", "body": "do the thing"}]
_MODELS = {"provider": "kit", "model": "kit.glm-5.3-flash"}


def _tasks(**kw):
    return compose.compose("r1", _PACKAGES, arms=[_MODELS],
                           integrator={"provider": "kit", "model": "kit.mistral-large-3"},
                           lander={"provider": "kit", "model": "kit.deepseek-v4"},
                           reviewer=_MODELS,
                           fixer={"provider": "kit", "model": "kit.qwen-3.5"},
                           **kw)


def test_every_composed_reviewer_carries_the_one_shared_brief():
    """Each zz-rev task's brief is what reviewer_brief() returns, verbatim."""
    tasks = {t["id"]: t for t in _tasks()}
    reviewers = [tid for tid in tasks if tid.startswith("zz-rev-")]
    assert reviewers, "the composed wave runs no reviewers; nothing to measure"

    for tid in reviewers:
        role = tid[len("zz-rev-"):]
        want = compose.reviewer_brief(role, run="r1", land_ref="r1/zz-land",
                                      base="origin/main")
        assert tasks[tid]["brief"] == want, (
            f"{tid} carries a brief that is not the shared text: the wave and "
            "any measurement of it would be asking different questions")


def test_the_shared_brief_names_its_role_and_the_base_it_was_filled_with():
    """The text stays role-specific and about the branch under review."""
    for role in compose.REVIEW_FOCUS:
        text = compose.reviewer_brief(role, run="r1", land_ref="r1/zz-land",
                                      base="wave/main-of-record")
        assert f"REVIEWER ({role})" in text
        # The base is filled into the focus text, so a reviewer compares
        # against the branch it was told to, not a default.
        assert "wave/main-of-record" in text
        # The role's own focus is present: the roles must not be the same text.
        focus = compose.REVIEW_FOCUS[role].split("{base}")[0][:40]
        assert focus in text, f"{role}'s focus text is missing from its brief"


def test_a_role_the_wave_does_not_run_is_refused_not_improvised():
    """A measurement cannot score a role the wave no longer has."""
    with pytest.raises(wave.WaveError) as err:
        compose.reviewer_brief("performanz", run="r1", land_ref="r1/zz-land",
                               base="origin/main")
    assert "no reviewer focus" in str(err.value)
    # And the refusal names what does exist, so the caller can fix its call.
    assert "behaviour" in str(err.value)
