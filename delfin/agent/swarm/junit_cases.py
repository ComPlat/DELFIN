"""How the land duty reads a JUnit report: one state per case, the state of
one pytest node id in it, and whether a report is a verdict at all
(``report_verdict``, with the collection failures of a run that is not).

Moved out of ``delfin.agent.swarm.landcheck`` (which re-exports these names)
to keep that module inside its size budget; the duty, its tests and ``land``
read them through ``landcheck`` as before.
"""

from __future__ import annotations

import os
from pathlib import Path


def cases(report) -> dict[str, str]:
    """A JUnit report as ``{classname.name: "ok" | "fail" | "skip"}``.

    A case with a ``failure`` OR an ``error`` child is ``fail``: a test that
    ERRORS at import on the base -- a name main does not have -- is red, which
    is exactly what "this test needed the change" means.

    ``skip`` is its own state, not ``ok``: a skipped test did NOT pass, it did
    not run (a module-level guard is a shape 12+ test files here use). Folding
    it into ``ok`` made the red-on-base check report a test that never executed
    as evidence that the change was not needed.

    The REPORT is opened the way :func:`delfin.agent.swarm.land._junit_counts`
    opens one -- ``O_NOFOLLOW``, a regular file, a size bound -- because the
    tree that writes it is the bundle's: a report replaced by a link to a file
    of the harness's, or by a report whose ``tests`` count does not match the
    cases it lists, is not a verdict and raises here instead of being read as
    one (item 13). The count check IS ``land._junit_counts``, called first.
    """
    root = _root(report)
    got: dict[str, str] = {}
    for tc in root.iter("testcase"):
        if tc.find("failure") is not None or tc.find("error") is not None:
            state = "fail"
        elif tc.find("skipped") is not None:
            # A skip is not a pass: the test did not run. Kept distinct so the
            # red-on-base check can say "skipped on the base" instead of
            # treating the absence of an execution as evidence.
            state = "skip"
        else:
            state = "ok"
        got[f"{tc.get('classname', '')}.{tc.get('name', '')}"] = state
    return got


def _root(report):
    """The report's XML root, opened as :func:`cases` describes (or RuntimeError)."""
    import errno
    import stat
    import xml.etree.ElementTree as ET

    from . import land
    counts, why = land._junit_counts(Path(report))
    if counts is None:
        raise RuntimeError(why)
    try:
        fd = os.open(str(report), os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
    except FileNotFoundError:
        raise RuntimeError(f"no JUnit report at {report}")
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            raise RuntimeError("the JUnit report is a symbolic link, not a file the run wrote")
        raise
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise RuntimeError("the JUnit report is not a regular file")
        if st.st_size > 16 * 1024 * 1024:
            raise RuntimeError("the JUnit report is too large to be one")
        with os.fdopen(fd, "rb") as fh:
            fd = -1
            root = ET.parse(fh).getroot()
    except ET.ParseError as exc:
        raise RuntimeError(f"the JUnit report cannot be read ({exc})")
    finally:
        if fd >= 0:
            os.close(fd)
    return root


def _file_of(case: str) -> str:
    """The test FILE a JUnit ``classname.name`` case (or a pytest node id
    ``tests/dir/test_x.py::TestC::test_y``) belongs to.

    A classname is the module path with dots (``tests.dir.test_x``), plus the
    class for a test inside one (``tests.dir.test_x.TestC``); this turns it
    back into the path reading order uses (``tests/dir/test_x.py``) so it can
    be compared with a diff's file names. Pytest collects a class only when its
    name starts with ``Test`` (no ``python_classes`` override here), so the
    trailing segments that start with an upper-case letter are classes, nested
    ones included; kept, they made ``tests/dir/test_x/TestC.py``, a path no
    diff holds, and a failing class case of an added file was classified
    nowhere. A parametrized name keeps its id (``test_y[1.5]``) out of the
    split. A COLLECTION-time case (``subtree_case``) has the package as its
    classname, with a leading dot, and the module as its name
    (``.tests.test_new``): there the name is the file, not a function.
    """
    if "::" in case:
        return case.split("::", 1)[0]
    parts = case.split("[", 1)[0].split(".")
    parts = parts[1:] if case.startswith(".") else parts[:-1]
    while len(parts) > 1 and parts[-1][:1].isupper():
        parts.pop()
    return "/".join(parts) + ".py"


def subtree_case(got: dict[str, str], node: str) -> str:
    """The JUnit state of pytest node id ``node`` in ``got``, or "".

    A node id is ``tests/dir/test_x.py::TestC::test_y``; the JUnit case is
    ``classname.name``, where the classname is the file as a dotted module plus
    the class. Matching on the bare function NAME would collide across files,
    so the whole dotted path is reconstructed and compared with the module the
    node id names.

    Two shapes the report actually uses, both measured on real pytest output:

    * a function: classname ``tests.test_new``, name ``test_y`` (and
      ``test_y[1]`` for a parametrized case -- the bracket suffix is part of the
      NAME, so it is stripped before comparing);
    * a COLLECTION-time outcome (a module-level ``raise`` or ``pytest.skip``):
      pytest records ONE case for the file, and its classname is the package
      (``.tests`` -- with a leading dot) while its name is the module
      (``test_new``). No function-level case exists in that report, so the
      function the node id names was never collected: the module's own state is
      what happened to every test in it.

    Before this, a parametrized case never matched (its name kept the bracket)
    and a module-level skip matched nothing at all, so a skipped test was
    invisible rather than reported as skipped.
    """
    file_part, _, rest = node.strip().partition("::")
    wanted = file_part.replace("/", ".").removesuffix(".py").lstrip(".")
    if not rest:
        return ""
    func = rest.rsplit("::", 1)[-1].split("[")[0]
    state = ""
    for key, value in got.items():
        full = key.lstrip(".")
        if full == wanted or full == ".".join(wanted.split(".")[-2:]):
            # A whole-file, collection-time outcome: classname is the package
            # (".tests") and name is the module ("test_old"), so the key is the
            # file's dotted path WITHOUT leading directories
            # ("tests.test_old" -> "test_old" loses the package, so the last two
            # segments are what a top-level tests/ file gives).
            if value == "fail":
                return "fail"
            state = state or value
            continue
        if not full.startswith(wanted + "."):
            continue
        tail = full[len(wanted) + 1:]
        # The pytest parameter comes off BEFORE the dot split: a parameter of
        # its own may contain a dot (``[pytest.ini]``, ``[1.2.3]``), and
        # splitting first read such a case as ``ini]`` -- so a case that had
        # run was reported as no case at all, and a FAILING one was reported
        # as unmeasured rather than red.
        if tail.split("[")[0].rsplit(".", 1)[-1] != func:
            continue
        if value == "fail":
            return "fail"
        state = value
    return state


# -- is a report a verdict (moved from landcheck, which re-exports it) --------

#: pytest's exit codes that come with a complete report: 0 all passed, 1 some
#: test failed or errored. 2 (interrupted), 3 (internal error), 4 (usage) and 5
#: (nothing collected) leave the selection unmeasured.
_PYTEST_COMPLETE = frozenset({0, 1})


class NoVerdict(RuntimeError):
    """A run whose report is not a verdict. ``collection`` holds, for an
    unfinished run, each collection failure the report names (``{case:
    error text}``), so a caller can tell an import of something the tree
    lacks from any other breakage (``land_base.absent_on_base``)."""

    def __init__(self, message: str, collection: dict | None = None):
        super().__init__(message)
        self.collection = dict(collection or {})


def collection_errors(report) -> dict[str, str]:
    """``{case: error text}`` for each COLLECTION failure in the report
    (pytest writes one case per file it could not import, with the error
    message ``collection failure``). Read through :func:`cases`' own checks
    first; a report that is not readable answers ``{}``."""
    import xml.etree.ElementTree as ET
    try:
        root = _root(report)
    except (RuntimeError, OSError, ET.ParseError):
        return {}
    out: dict[str, str] = {}
    for tc in root.iter("testcase"):
        err = tc.find("error")
        if err is not None and err.get("message") == "collection failure":
            out[f"{tc.get('classname', '')}.{tc.get('name', '')}"] = (err.text or "")[:8000]
    return out


def report_verdict(got: dict[str, str], returncode, tests, *,
                   tag: str = "run", report=None) -> dict[str, str]:
    """``got`` when the report and pytest's exit code agree, else NoVerdict
    (a ``RuntimeError``).

    Three disagreements, each measured or shown possible on 2026-12-06:

    * a NON-EMPTY selection with no case at all (``python_functions =
      nope_*`` in a ``.pytest.ini``: pytest exits 5 and the report is empty,
      and an empty report read as "nothing failed");
    * an exit code other than 0 or 1 (interrupted, internal error, usage);
      with ``report`` given, the error carries the report's collection
      failures (:class:`NoVerdict`) -- they are still no verdict here;
    * an exit code that contradicts the cases: 0 with a failing case, or 1
      with none -- one of the two is not what happened.

    A test module that rewrites the report from inside the same process
    (pytest's own junitxml hooks) and keeps the exit code consistent is NOT
    caught here; that needs a report written outside the run's process.
    """
    if tests and not got:
        raise NoVerdict(f"{tag}: the report has no test case for a selection "
                        f"of {len(list(tests))} (exit {returncode}); nothing "
                        f"was measured")
    if returncode is None:
        return got
    if returncode not in _PYTEST_COMPLETE:
        raise NoVerdict(f"{tag}: pytest exited {returncode}, which is not a "
                        f"finished run; its report is not a verdict",
                        collection_errors(report) if report is not None else None)
    failing = any(state == "fail" for state in got.values())
    if failing != (returncode == 1):
        raise NoVerdict(f"{tag}: pytest exited {returncode} but its report "
                        f"lists {'a' if failing else 'no'} failing case; the two "
                        f"disagree, so neither is a verdict")
    return got
