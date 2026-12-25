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


#: A test marked person_side, or a file that runs its own agent service.
DECORATOR_RE = r"^\s*(?:@pytest\.mark\.person_side\b|pytestmark\b.*\bperson_side\b)"
SERVICE_RE = (r"^\s*(?:from (?:tests\.)?tui_service import"
              r"|import (?:tests\.)?tui_service\b)")


def census(tests_dir) -> dict:
    """How many tests are person_side: ``markers`` (decorator or
    ``pytestmark`` lines) and ``service_files`` (files that start a private
    agent service through tests/tui_service.py). Pinned in
    tests/fixtures/person_side_count.txt."""
    import re
    from pathlib import Path
    counts = {"markers": 0, "service_files": 0}
    for path in sorted(Path(tests_dir).rglob("*.py")):
        if path.name in ("_person_side.py", "tui_service.py"):
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        counts["markers"] += len(re.findall(DECORATOR_RE, text, re.M))
        counts["service_files"] += bool(re.search(SERVICE_RE, text, re.M))
    return counts
