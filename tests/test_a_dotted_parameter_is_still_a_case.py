"""A pytest case whose parameter contains a dot is still a case.

``subtree_case`` decides whether a test that ran has a row in the JUnit
report. A pytest parameter is part of the case NAME and may contain a dot of
its own -- ``[pytest.ini]``, ``[.github/workflows/ci.yml]``, ``[1.2.3]`` -- so
splitting the name on the last dot before stripping the bracket reads
``ini]`` and never recovers the function.

Measured consequence, before the fix: a case that RAN and passed was reported
as "no case in the report", which the duty turns into a refusal; and a case
that RAN and FAILED was reported as unmeasured rather than red, which is the
fail-open direction this whole gate exists to refuse.
"""

from __future__ import annotations

from delfin.agent.swarm import landcheck


def _report(name: str, value: str) -> dict[str, str]:
    """One JUnit case, keyed the way the reader builds it.

    The classname is the file as a dotted module and the name is the function
    together with its pytest parameter, joined by a dot.
    """
    return {f"tests.test_thing.{name}": value}


NODE = "tests/test_thing.py::test_the_thing"


def test_a_dotted_parameter_is_still_found() -> None:
    got = _report("test_the_thing[pytest.ini]", "ok")
    assert landcheck.subtree_case(got, NODE) == "ok"


def test_a_dotted_path_parameter_is_still_found() -> None:
    got = _report("test_the_thing[.github/workflows/ci.yml]", "ok")
    assert landcheck.subtree_case(got, NODE) == "ok"


def test_a_failing_dotted_parameter_is_reported_as_failing() -> None:
    """The fail-closed half: a red case must not read as "no case".

    Reading it as unmeasured is what lets a red test be counted as a missing
    one, so this assertion is the one that matters most.
    """
    got = _report("test_the_thing[pytest.ini]", "fail")
    assert landcheck.subtree_case(got, NODE) == "fail"


def test_a_plain_parameter_is_still_found() -> None:
    """Control: a parameter with no dot worked before the fix and still does."""
    got = _report("test_the_thing[plain]", "ok")
    assert landcheck.subtree_case(got, NODE) == "ok"


def test_an_unrelated_test_is_still_not_found() -> None:
    """Control: the fix must not make the reader match any name it is given."""
    got = _report("test_another_thing[pytest.ini]", "ok")
    assert landcheck.subtree_case(got, NODE) == ""
