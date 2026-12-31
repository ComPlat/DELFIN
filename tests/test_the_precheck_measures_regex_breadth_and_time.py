"""The pre-check measures a bundle's regex changes for breadth and time.

#1702 (a password rule widened to letters-only strings in third-party
code) and #1708 (a URL-password pattern at 42 s on 100 KB, a role marker
at 385 s) were each caught by a person reading the pattern, never by a
check. This file pins the check that answers them mechanically, through
the product entry the land stage runs (``landcheck.run``) -- the same
pre-check seam as ``test_the_land_check_answers_review_classes_before_any_review``:

* ``regex-broader``      a widened pattern hits more than twice the places
                         the one it replaced hit over the negative corpus,
                         with no ``## Regex breadth`` row in ``PR.md``;
* ``regex-superlinear``  a nested-quantifier shape (what
                         ``delfin/agent/read_around`` refuses), or a
                         timing subprocess that cannot finish inside
                         ``TIME_LIMIT_S`` -- a timeout is the finding,
                         never a pass;
* controls               an unchanged pattern, a narrowed one and a mild
                         (under 2x) growth name no finding.

RED on the base: ``delfin/agent/swarm/precheck_regex.py`` is this bundle's
own module -- on the base ``prechecks.run`` measures no regex class, so
every finding assertion below fails there with the reason the test names;
the control tests pass on both.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck

try:
    from delfin.agent.swarm import precheck_regex
except ImportError:  # the module is this bundle's own: a base tree has none
    precheck_regex = None

from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    Repo, _git)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _result(repo) -> dict:
    return landcheck.run(repo.wt, repo.base, cage=(False, "no cage on this host"),
                        budget_s=60.0)


def _regex_findings(result) -> list[dict]:
    """The pre-check rows of the two regex classes."""
    return [f for f in result.get("prechecks") or []
            if f["cls"] in ("regex-broader", "regex-superlinear")]


def _measured(result: dict) -> None:
    """``prechecks`` RAN: "no finding" then means checked, not skipped."""
    assert "prechecks" in result, sorted(result)
    assert not any(w.startswith("prechecks:")
                    for w in result.get("classes_not_measured") or []), result


BASE_PAT = 'PASSWORD_RE = "[0-9]{8}"\n'
WIDened_PAT = 'PASSWORD_RE = "[A-Za-z]+"\n'


def _seed_base(repo, base_pat: str) -> None:
    """Put ``base_pat`` on CURRENT MAIN (the base the bundle is diffed
    against), so the bundle's change has a base side to pair with."""
    repo.advance_main("delfin/pat.py", base_pat)


def test_a_widened_password_pattern_without_a_claim_is_a_finding(repo):
    """#1702: the password rule widened so that it matches letters-only
    strings -- the head pattern hits far more places over the corpus and
    ``PR.md`` claims none of them."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree: "
                    "the base measures no regex breadth")
    _seed_base(repo, BASE_PAT)
    repo.change("delfin/pat.py", WIDened_PAT)
    repo.commit("widen the password rule")
    result = _result(repo)
    _measured(result)
    got = [f for f in _regex_findings(result)
           if f["cls"] == "regex-broader" and f["file"] == "delfin/pat.py"]
    assert got, result["prechecks"]
    assert got[0]["blocking"] is True
    assert "negative corpus" in got[0]["text"]


def test_a_nested_quantifier_pattern_is_the_time_finding(repo):
    """#1708's shape: a nested quantifier (a quantified group whose body
    is itself quantified) is refused by ``read_around``'s shape test -- the
    pre-check refuses it here too, before any timing subprocess runs."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree: "
                    "the base measures no regex time")
    _seed_base(repo, BASE_PAT)
    repo.change("delfin/pat.py",
                'PASSWORD_RE = "[0-9]{8}"\nROLE_RE = "(a+)+b"\n')
    repo.commit("add the nested-quantifier pattern")
    result = _result(repo)
    _measured(result)
    got = [f for f in _regex_findings(result)
           if f["cls"] == "regex-superlinear" and f["file"] == "delfin/pat.py"]
    assert got, result["prechecks"]
    assert got[0]["blocking"] is True
    # The catastrophic shape is caught by read_around's refusal or, when the
    # shape test misses the spelling, by the timing subprocess's timeout --
    # both are the same finding, fail closed either way.
    assert ("nested quantifier" in got[0]["text"]
            or "did not finish" in got[0]["text"])


def test_an_unchanged_pattern_is_no_finding(repo):
    """Control: the bundle touches the file but not the pattern -- the
    pair is equal, so no finding. RED on the base: ``precheck_regex``
    is this bundle's own module -- the base measures no regex class, so
    the guard fails there with this reason."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree: "
                    "the base measures no regex breadth")
    _seed_base(repo, BASE_PAT)
    repo.change("delfin/pat.py", BASE_PAT + "# a comment, pattern same\n")
    repo.commit("touch the file, not the pattern")
    result = _result(repo)
    _measured(result)
    assert _regex_findings(result) == [], result["prechecks"]


def test_a_narrowed_pattern_is_no_finding(repo):
    """Control: the head pattern hits FEWER places over the corpus (only
    8-digit runs, against every digit run) -- the breadth rule fires on
    growth, never on a tightening."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    _seed_base(repo, 'PASSWORD_RE = "[0-9]+"\n')
    repo.change("delfin/pat.py", 'PASSWORD_RE = "[0-9]{8}"\n')
    repo.commit("narrow the password rule")
    result = _result(repo)
    _measured(result)
    assert _regex_findings(result) == [], result["prechecks"]


def test_mild_growth_without_a_claim_is_no_finding(repo):
    """The threshold is 2x: a pattern that grows but stays under twice the
    base hits is not a finding. This control is what kills the mutants of
    the threshold and of the base comparison -- a widened pattern judged
    NEW (base dropped) would find here."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    _seed_base(repo, 'TAG_RE = "ZXQTOKEN"\n')
    repo.change("delfin/pat.py", 'TAG_RE = "ZXQTOKEN|ZXQOTHER"\n')
    repo.commit("a mild widening")
    result = _result(repo)
    _measured(result)
    assert _regex_findings(result) == [], result["prechecks"]


def test_a_claimed_pattern_is_no_finding(repo):
    """A ``## Regex breadth`` row naming the pattern and why the hits are
    intended keeps ``regex-broader`` silent -- the review wants the claim
    written down, not the hits hidden."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    _seed_base(repo, BASE_PAT)
    repo.change("delfin/pat.py", WIDened_PAT)
    repo.change("scratch/PR.md",
                "## Regex breadth\n\n"
                "`[A-Za-z]+` is the intended widening: the gate now holds "
                "for letters-only passwords, and the extra corpus hits are "
                "the point of the change.\n")
    repo.commit("widen, and claim the hits")
    _git("add", "-f", "scratch/PR.md", cwd=repo.wt)
    repo.commit("commit the claim")
    result = _result(repo)
    _measured(result)
    assert _regex_findings(result) == [], result["prechecks"]


def test_a_linear_pattern_times_in_no_finding(repo):
    """The timing measure scales the input (10 KB -> 100 KB) and takes the
    best of repeats; a pattern whose hit surface does not widen (same
    class, longer run) names no breadth finding and finishes in linear
    time -- so no finding appears. No assertion on a sub-millisecond
    timing: the outcome asserted is the finding's absence, not a number
    of seconds."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    _seed_base(repo, BASE_PAT)
    repo.change("delfin/pat.py", 'PASSWORD_RE = "[0-9]{9}"\n')
    repo.commit("a linear pattern, the same class")
    result = _result(repo)
    _measured(result)
    assert _regex_findings(result) == [], result["prechecks"]


def test_a_timing_that_cannot_finish_is_the_finding(repo):
    """Fail closed: a pattern whose timing subprocess cannot finish inside
    ``TIME_LIMIT_S`` is the finding, never a pass. Drives ``_one_timing``
    directly -- the changed line -- with a genuinely catastrophic pattern
    at the scaled 100 KB input."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    assert precheck_regex._one_timing("(a+)+b",
                                      precheck_regex.TIME_LARGE) is None


def test_the_negative_corpus_holds_the_tree_and_the_interpreter(repo):
    """The corpus is built at run time and committed nowhere: the tree's
    own ``delfin/**`` text and the interpreter's standard library sources.
    A corpus that missed either would miss the hits #1702 measured."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    _seed_base(repo, BASE_PAT)
    corpus = precheck_regex._corpus(repo.wt, repo.base)
    assert "PASSWORD_RE" in corpus          # the tree's own text
    assert "def " in corpus                 # the interpreter's library text
