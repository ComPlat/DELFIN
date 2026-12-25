"""The script-free static viewer left ``molecule_viewer.py`` and nothing changed.

``static_viewer_html`` and the five ``ts_goat_viewer_*_js`` builders now live in
``delfin/dashboard/static_viewer.py``. ``molecule_viewer`` re-exports them
through its PEP 562 ``__getattr__`` (it is also loaded by path, without a
package, so a module-scope relative import is not an option there).

What is held here:

* every moved name read through ``molecule_viewer`` IS the object the new
  module holds, and ``molecule_viewer.py`` no longer defines any of them;
* the new module imports nothing from ``molecule_viewer`` (that would be an
  import-time cycle);
* ``molecule_viewer.py`` still loads by path and still serves the names;
* each builder returns byte for byte what the ``origin/main`` copy returned
  for the same arguments, each side run in its own interpreter on its own tree;
* the two pages that build these viewers, the Gibbs profile tab and the
  calculations browser, render the same widget tree as on ``origin/main``.
"""

import ast
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from conftest import child_env
from tests.support.render_equality import _context, _repo, render, renders_identical

REF = "origin/main"
_DASHBOARD = Path(__file__).resolve().parents[1] / "delfin" / "dashboard"
MOVED = (
    "static_viewer_html",
    "ts_goat_viewer_bootstrap_js",
    "ts_goat_viewer_highlights_js",
    "ts_goat_viewer_center_js",
    "ts_goat_viewer_step_js",
    "ts_goat_viewer_frames_js",
)


def test_the_old_path_serves_the_new_objects():
    from delfin.dashboard import molecule_viewer as old
    from delfin.dashboard import static_viewer as new
    for name in MOVED:
        assert getattr(old, name) is getattr(new, name), name


def test_molecule_viewer_no_longer_defines_them():
    tree = ast.parse((_DASHBOARD / "molecule_viewer.py").read_text())
    defined = {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}
    assert not defined & set(MOVED), sorted(defined & set(MOVED))


def test_the_new_module_does_not_import_molecule_viewer():
    tree = ast.parse((_DASHBOARD / "static_viewer.py").read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            names = [node.module or ""] + [a.name for a in node.names]
        elif isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        else:
            continue
        assert not any(n.endswith("molecule_viewer") for n in names), names


def test_the_by_path_load_still_serves_the_names(tmp_path):
    code = (
        "import importlib.util, sys\n"
        f"spec = importlib.util.spec_from_file_location('mv_by_path', "
        f"{str(_DASHBOARD / 'molecule_viewer.py')!r})\n"
        "mod = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(mod)\n"
        f"for name in {MOVED!r}:\n"
        "    assert callable(getattr(mod, name)), name\n"
        "print('served')\n")
    done = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, env=child_env(tmp_path), timeout=300)
    assert done.returncode == 0 and "served" in done.stdout, done.stderr[-1500:]


#: Each builder called with the arguments that reach its branches; the output
#: of every call is compared as text between the two trees.
_CALLS = r'''
import json, sys
sys.path.insert(0, sys.argv[1])
from delfin.dashboard import molecule_viewer as mv
xyz = "3\nwater\nO 0 0 0\nH 0 0.96 0\nH 0.93 -0.24 0\n"
frames = xyz + xyz.replace("0.96", "1.01")
out = {
    "html_plain": mv.static_viewer_html(xyz, viewer_id="v1"),
    "html_full": mv.static_viewer_html(
        xyz, width=500, height=300, highlight_indices=[0, 2],
        viewer_id="v2", arrows=[[0, 0, 0, 1, 1, 1]], frames=frames),
    "html_default_id": mv.static_viewer_html("<b>" + xyz),
    "boot_plain": mv.ts_goat_viewer_bootstrap_js("v1"),
    "boot_full": mv.ts_goat_viewer_bootstrap_js(
        "v2", width=500, height=300, click_sync_css=".x-sync",
        arrows=[[0, 0, 0, 1, 1, 1]], mode_vector=[[0.1, 0, 0]] * 3),
    "highlights": mv.ts_goat_viewer_highlights_js("v1", [0, 2]),
    "highlights_none": mv.ts_goat_viewer_highlights_js("v1", []),
    "center": mv.ts_goat_viewer_center_js("v1"),
    "step_prev": mv.ts_goat_viewer_step_js("v1", -1),
    "step_next": mv.ts_goat_viewer_step_js("v1", 1),
    "frames_on": mv.ts_goat_viewer_frames_js("v1", True),
    "frames_off": mv.ts_goat_viewer_frames_js("v1", False),
    "frames_pause": mv.ts_goat_viewer_frames_js("v1", "pause"),
}
print(json.dumps(out, sort_keys=True))
'''


def _outputs(tree: Path, work: Path) -> str:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env.update(PYTHONPATH="", PYTHONHASHSEED="0")
    probe = work / "calls.py"
    probe.write_text(_CALLS)
    done = subprocess.run([sys.executable, str(probe), str(tree)], cwd=work,
                          capture_output=True, text=True, env=env, timeout=600)
    assert done.returncode == 0, done.stderr[-1500:]
    return done.stdout


def test_every_builder_returns_what_main_returned():
    from delfin.agent import quality
    with tempfile.TemporaryDirectory(prefix="delfin-static-viewer-") as tmp:
        base = quality.export_rev(_repo(None), REF, Path(tmp) / "from-ref")
        (Path(tmp) / "a").mkdir()
        (Path(tmp) / "b").mkdir()
        left = _outputs(base, Path(tmp) / "a")
        right = _outputs(Path.cwd(), Path(tmp) / "b")
    a, b = json.loads(left), json.loads(right)
    assert a.keys() == b.keys()
    for key in a:
        assert a[key] == b[key], key


def test_the_gibbs_profile_page_renders_identically():
    same, why = renders_identical(ref=REF, tree=Path.cwd(),
                                  module="delfin.dashboard.tab_gibbs_profile")
    assert same, why


_SCOPE = re.compile(r"calc-scope-\d+")


# The Calc NMR panel, which changed on purpose after this move (charge and
# multiplicity fields); the browser builds no static viewer there.
_CALC_NMR_PANEL = "/2:HBox/2:VBox/19:VBox"


def _without_calc_nmr_panel(raw: str) -> list:
    return [row for row in json.loads(raw)
            if not row["path"].startswith(_CALC_NMR_PANEL)]


def test_the_calculations_browser_renders_identically():
    """``calc_scope_id`` is built from ``id(state)``, a per-interpreter address,
    so it alone is normalised (as in the alignment move's render test). The
    Calc NMR panel is left out of the comparison: it gained two fields after
    this move, and the move did not touch it."""
    from delfin.agent import quality
    with tempfile.TemporaryDirectory(prefix="delfin-render-pair-") as tmp:
        base = quality.export_rev(_repo(None), REF, Path(tmp) / "from-ref")
        ctx = _context(Path(tmp))
        shared = Path(tmp) / "cwd"
        shared.mkdir()
        sides = [_without_calc_nmr_panel(_SCOPE.sub(
                    "calc-scope-<volatile>",
                    render(str(t), module="delfin.dashboard.tab_calculations_browser",
                           factory="create_tab", ctx=ctx, cwd=str(shared))))
                 for t in (base, Path.cwd())]
    assert sides[0], "the page rendered no rows"
    assert sides[0] == sides[1]
