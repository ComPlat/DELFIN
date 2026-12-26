"""A JUnit case of a test inside a class maps back to its test FILE.

The land check classifies a failure on the merged tree as the bundle's own
when its file is one the bundle adds (``_file_of(case) in added_files``).
A case inside a class has the class in its classname
(``tests.test_new.TestA``), and the old mapping made that
``tests/test_new/TestA.py`` -- a path no diff holds -- so a class case that
failed in an added file landed in neither ``own``, ``pre_existing`` nor
``unmeasured_on_base``. The keys below come from a real pytest run.
"""
from __future__ import annotations

import subprocess
import sys

from conftest import child_env

from delfin.agent.swarm.junit_cases import _file_of, cases


def _report(tmp_path):
    tests = tmp_path / "tests"
    tests.mkdir()
    (tests / "test_new.py").write_text(
        "import pytest\n\n\n"
        "class TestA:\n"
        "    def test_x(self):\n        assert False\n\n"
        "    class TestInner:\n"
        "        def test_y(self):\n            pass\n\n\n"
        "@pytest.mark.parametrize('v', [1.5])\n"
        "def test_p(v):\n    pass\n\n\n"
        "def test_plain():\n    pass\n", encoding="utf-8")
    (tests / "test_broken.py").write_text("raise ImportError('no')\n",
                                          encoding="utf-8")
    xml = tmp_path / "r.xml"
    subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         "--continue-on-collection-errors", "--rootdir", str(tmp_path),
         f"--junitxml={xml}", "tests"],
        cwd=tmp_path, env=child_env(tmp_path), capture_output=True,
        timeout=120)
    return cases(xml)


def test_every_case_of_a_real_report_names_its_file(tmp_path):
    got = _report(tmp_path)
    assert any(".TestA." in k for k in got), got
    files = {k: _file_of(k) for k in got}
    assert {f for k, f in files.items() if "broken" not in k} \
        == {"tests/test_new.py"}, files
    assert {f for k, f in files.items() if "broken" in k} \
        == {"tests/test_broken.py"}, files


def test_a_node_id_still_names_its_file():
    assert _file_of("tests/test_x.py::TestC::test_y") == "tests/test_x.py"
    assert _file_of("tests/test_x.py::test_y[1.5]") == "tests/test_x.py"
    assert _file_of("tests.dir.test_x.TestC.test_y") == "tests/dir/test_x.py"
