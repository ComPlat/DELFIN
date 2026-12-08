"""A reason for a parametrized case whose parameter contains a dot.

The land gate asks ``subtree_case`` whether a node id has a case in the
JUnit report. A pytest parameter is part of the case NAME and may contain
dots of its own -- a file name (``pytest.ini``), a dotted path
(``.github/workflows/ci.yml``), a version (``1.2.3``). Splitting the tail
on ``.`` before stripping the bracket read ``test_x[pytest.ini]`` as
``ini]``, so the case was reported as absent: the duty then refused with
"no case in the report, so they did not run" for a test that had run and
passed, and a FAILING dotted case was reported as no case at all.

The report here holds only per-test entries, which is what pytest writes
for a module that collects cleanly. A file-level entry (a collection-time
skip or raise) is a separate shape and is not used here: it answers for
the whole module and would mask the per-test match under test.
"""

from delfin.agent.swarm import landcheck


def _report(name: str) -> dict[str, str]:
    return {f"tests.test_mod.{name}": "ok"}


def test_a_dotted_parameter_is_still_found():
    assert landcheck.subtree_case(
        _report("test_x[pytest.ini]"), "tests/test_mod.py::test_x") == "ok"


def test_a_dotted_path_parameter_is_still_found():
    assert landcheck.subtree_case(
        _report("test_x[.github/workflows/ci.yml]"),
        "tests/test_mod.py::test_x") == "ok"


def test_a_failing_dotted_parameter_is_reported_as_failing():
    got = {"tests.test_mod.test_x[1.2.3]": "fail"}
    assert landcheck.subtree_case(got, "tests/test_mod.py::test_x") == "fail"


def test_a_plain_parameter_is_still_found():
    assert landcheck.subtree_case(
        _report("test_x[plain]"), "tests/test_mod.py::test_x") == "ok"


def test_an_unrelated_test_is_still_not_found():
    assert landcheck.subtree_case(
        _report("test_y[1.2.3]"), "tests/test_mod.py::test_x") == ""
