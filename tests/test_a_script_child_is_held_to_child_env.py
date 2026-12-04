"""A child started as ``[sys.executable, <repo script>]`` is DELFIN's code.

The guard in ``test_a_child_process_writes_into_no_real_home.py`` found a
child by looking for ``-m delfin`` / ``import delfin`` in the text around
the start call. A child started as a SCRIPT PATH under the repository has
neither near the call -- the import lives inside the script -- so the guard
answered 0 (measured 2026-12-03: planted
``subprocess.run([sys.executable, str(ROOT / "scripts" / "x.py")])`` -> 0),
and a test that passed the full ``os.environ`` to such a child ran DELFIN's
own code against the operator's real ``~/.delfin``.

This file drives the real predicate the suite's scan uses
(``_delfin_children``, imported from the guard's own module -- the same
function ``test_every_delfin_child_start_passes_child_env`` calls over every
test file), with the planted offender that was blind, the module shape that
already worked as the control, and the tmp_path control that must stay
unflagged on both sides.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "_child_guard", _HERE / "test_a_child_process_writes_into_no_real_home.py")
_guard = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_guard)
_delfin_children = _guard._delfin_children

_OFFENDER = '''import subprocess, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def test_runs_a_repo_script():
    subprocess.run([sys.executable, str(ROOT / "scripts" / "x.py")], check=True)
'''

_MODULE_SHAPE = '''import subprocess, sys
def test_runs_a_module():
    subprocess.run([sys.executable, "-m", "delfin.agent.cli"], check=True)
'''

_TMP_SCRIPT = '''import subprocess, sys
def test_runs_a_tmp_script(tmp_path):
    subprocess.run([sys.executable, str(tmp_path / "probe.py")], check=True)
'''

_BENCH_CONST = '''import subprocess, sys
from pathlib import Path
BENCH = Path("delfin/agent/pack/benchmark")
def test_runs_a_bench_script():
    subprocess.run([sys.executable, "sleep", "1"], check=True)
'''


def test_a_repo_script_child_is_flagged():
    """The defect: the exact shape the base answered 0 for. A child whose
    argv names a script under ROOT is DELFIN's own code; the predicate must
    return its line, not 0."""
    line = _delfin_children(Path("planted.py"), _OFFENDER)
    assert line == 5, (
        "a [sys.executable, str(ROOT / ...)] child is invisible to the "
        f"guard (answered {line}); the script it runs imports delfin and "
        "resolves the ~/.delfin sinks against the real home")


def test_the_module_shape_still_works():
    """Control that passes on BOTH sides: the shape the guard always saw
    stays seen -- the extension may not trade the old rule away."""
    assert _delfin_children(Path("planted.py"), _MODULE_SHAPE) == 3


def test_a_tmp_path_script_child_is_not_flagged():
    """Control that passes on BOTH sides: a child running a script the test
    wrote under tmp_path is not repository code. A rule that flags this is
    wrong: it would exempt nothing and teach nobody."""
    assert _delfin_children(Path("planted.py"), _TMP_SCRIPT) == 0


def test_a_repo_name_appearing_only_in_a_constant_is_not_flagged():
    """Control: the name of a module-level constant that happens to mention
    a repository path does not make an unrelated child (here a sleep) a
    DELFIN child -- only the argv of the start call is read."""
    assert _delfin_children(Path("planted.py"), _BENCH_CONST) == 0


_FILE_RELATIVE = '''import subprocess, sys
from pathlib import Path
def test_runs_a_sibling_script():
    subprocess.run([sys.executable, str(Path(__file__).resolve().parent / "x.py")], check=True)
'''

_LITERAL_PATH = '''import subprocess, sys
def test_runs_a_literal_script():
    subprocess.run([sys.executable, "scripts/x.py"], check=True)
'''


def test_a_script_next_to_the_test_file_is_flagged():
    """The argv names a script by ``Path(__file__)`` and no ROOT/REPO
    name: still a file of this repository, still DELFIN's code."""
    assert _delfin_children(Path("planted.py"), _FILE_RELATIVE) == 4


def test_a_literal_repository_path_is_flagged():
    """The argv names a script by a literal ``scripts/`` path."""
    assert _delfin_children(Path("planted.py"), _LITERAL_PATH) == 3
