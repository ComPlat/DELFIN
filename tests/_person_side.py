"""``person_side``: the tests whose child process acts as the person.

A test marked ``@pytest.mark.person_side`` (and every test that starts a
private agent service through ``tests/tui_service.py``) starts a child that
answers an approval, stops the service, signs with the account key, opens a
share -- as the person. Where an agent's shell started the suite, that child
is the agent's descendant and is refused, by design
(``approval_guard.started_by_an_agent``): no exemption a child could be
given is one an agent could not give itself. So those tests:

* are SKIPPED, with :data:`REASON`, where the suite's parent chain carries
  ``DELFIN_AGENT_SESSION`` (a swarm member, an agent's shell);
* FAIL where that happens in CI (``GITHUB_ACTIONS=true``): CI starts
  no agent, so a skip there would be coverage gone without a red line.

Elsewhere they run as every other test.
"""
from __future__ import annotations

import os

import pytest

MARKER_NAME = "person_side"
REASON = ("person_side: an agent's shell started this suite, so a child "
          "it starts as the person is refused by design; this test runs in "
          "CI and in a person's terminal")

_ANSWER: list = []


def suite_started_by_an_agent() -> bool:
    """Whether this suite process, or one of its parents, started with the
    marker: the walk from this pid, without the suite's own exemption."""
    if not _ANSWER:
        from delfin.agent import approval_guard
        _ANSWER.append(bool(approval_guard.started_by_an_agent(os.getpid())))
    return _ANSWER[0]


def in_ci(env=None) -> bool:
    """GitHub Actions, where this repository's CI runs. Not the generic
    ``CI``, which other harnesses set too."""
    env = os.environ if env is None else env
    return str(env.get("GITHUB_ACTIONS", "")).strip().lower() == "true"


def decide(marked: bool, ci: bool) -> str:
    """"run", "skip" or "fail" for a person_side test."""
    if not marked:
        return "run"
    return "fail" if ci else "skip"


def skip_if_an_agent_started_the_suite() -> None:
    """Skip (or, in CI, fail) the running test as :mod:`_person_side` says."""
    verdict = decide(suite_started_by_an_agent(), in_ci())
    if verdict == "fail":
        pytest.fail("a person_side test would be skipped in CI: the suite's "
                    "parent chain carries DELFIN_AGENT_SESSION", pytrace=False)
    if verdict == "skip":
        pytest.skip(REASON)


class _Plugin:
    @staticmethod
    @pytest.hookimpl(tryfirst=True)
    def pytest_runtest_setup(item):
        if item.get_closest_marker(MARKER_NAME) is not None:
            skip_if_an_agent_started_the_suite()


def install(config) -> None:
    config.addinivalue_line(
        "markers", f"{MARKER_NAME}: a child of this test acts as the person; "
        "skipped where an agent's shell started the suite, a failure if that "
        "happens in CI (tests/_person_side.py)")
    if not config.pluginmanager.has_plugin("delfin-person-side"):
        config.pluginmanager.register(_Plugin(), "delfin-person-side")


#: A line that makes a test person_side, however it is spelled: the mark
#: (``@pytest.mark.person_side``, ``from pytest import mark`` +
#: ``@mark.person_side``, an alias, ``pytest.param(..., marks=…)``), a call of
#: the skip, an import of this module, or the agent-service harness.
#: Kept identical to ``PERSON_SIDE_NAMES`` in .github/ci/pr_hygiene.py (a
#: test compares them; CI's hygiene step sees only .github/ci).
NAMES_RE = (r"mark\.person_side\b|skip_if_an_agent_started_the_suite"
            r"|\b_person_side\b|tui_service")


def census(tests_dir) -> dict:
    """How many places make a test person_side: ``lines`` naming it
    (:data:`NAMES_RE`) and the ``files`` that hold them, over every test
    file but this module and the harness. Pinned in
    tests/fixtures/person_side_count.txt."""
    import re
    from pathlib import Path
    counts = {"lines": 0, "files": 0}
    for path in sorted(Path(tests_dir).rglob("*.py")):
        if path.name in ("_person_side.py", "tui_service.py"):
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        n = len(re.findall(r"^.*(?:" + NAMES_RE + r").*$", text, re.M))
        counts["lines"] += n
        counts["files"] += bool(n)
    return counts
