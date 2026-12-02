"""A dashboard module a test loads by PATH must load with no package at all.

``tests/test_molecule_viewer_settings.py`` loads ``delfin/dashboard/
molecule_viewer.py`` with ``importlib.util.spec_from_file_location`` and does
NOT register ``delfin`` / ``delfin.dashboard`` first. A module loaded that way
has no parent package, so any module-scope ``from . import x`` in it raises

    ImportError: attempted relative import with no known parent package

and pytest aborts the WHOLE session on a collection error -- every test after
it in that run never runs. The bundle that added the init-cell Output guard
put ``from . import output_guard`` at the top of ``molecule_viewer.py`` and
turned a file that passes 21 tests on main into a session-wide collection
error, which is how it was found (the land stage's consuming-test selection
stops at the first collection error).

The fix keeps the guard where it is USED (``render_fukui_panel`` imports it
locally, the same way that function already imports ``json`` and
``ipywidgets``), so the module loads with no package and the panel is still
built through the guard. Both halves are pinned below; neither may be
satisfied by dropping the guard.

The load runs in a fresh interpreter so the answer does not depend on what
this pytest process already imported -- the sibling test's failure *is* that
its process state differs.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

_ROOT = pathlib.Path(__file__).resolve().parents[1]
_MODULE = _ROOT / "delfin" / "dashboard" / "molecule_viewer.py"

#: Load it the way tests/test_molecule_viewer_settings.py does: by path, with
#: no package registered for it.
_LOAD_BY_PATH = """
import importlib.util
import sys
spec = importlib.util.spec_from_file_location("molecule_viewer_by_path", {path!r})
assert spec is not None and spec.loader is not None
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
print("loaded", module.__name__)
"""


def test_molecule_viewer_loads_by_path_with_no_package_registered():
    result = subprocess.run(
        [sys.executable, "-c", _LOAD_BY_PATH.format(path=str(_MODULE))],
        cwd=str(_ROOT), capture_output=True, text=True, timeout=180,
    )
    assert result.returncode == 0, (
        "molecule_viewer.py no longer loads by path with no package "
        "registered, so tests/test_molecule_viewer_settings.py fails at "
        "collection and aborts the whole pytest session:\n"
        + (result.stderr or result.stdout)[-2000:]
    )
    assert "loaded molecule_viewer_by_path" in result.stdout


def test_the_dashboard_guard_is_still_reached_through_the_fukui_panel():
    """The other direction: suiting the by-path loader must not drop the guard.

    ``render_fukui_panel`` imports the guard locally and builds its viewer box
    with it. If a later change removes either half, this tab is back to a bare
    Output and the init-cell race returns for it alone.
    """
    source = _MODULE.read_text(encoding="utf-8")
    assert "output_guard.guarded_output(" in source, (
        "render_fukui_panel no longer builds its viewer through the guard")
    assert "from . import output_guard" in source, (
        "the guard import left molecule_viewer.py entirely")
