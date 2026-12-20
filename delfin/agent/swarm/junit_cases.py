"""How the land duty reads a JUnit report: one state per case, and the
state of one pytest node id in it.

Moved out of ``delfin.agent.swarm.landcheck`` (which re-exports all three
names) to keep that module inside its size budget; the duty, its tests and
``land`` read them through ``landcheck`` as before.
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


def _file_of(case: str) -> str:
    """The test FILE a JUnit ``classname.name`` case belongs to.

    A classname is the module path with dots (``tests.dir.test_x``); this turns
    it back into the path reading order uses (``tests/dir/test_x.py``) so it can
    be compared with a diff's file names.
    """
    module, _, _name = case.rpartition(".")
    return module.lstrip(".").replace(".", "/") + ".py"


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
