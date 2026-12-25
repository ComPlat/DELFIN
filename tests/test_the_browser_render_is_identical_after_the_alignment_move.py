"""The alignment move renders the same page: widget-tree equality, base vs branch.

The RMSD section the calculations browser shows must be identical after the
alignment code moved into ``tab_calculations_browser_alignment.py``. The
helper renders that section of ``tab_calculations_browser.create_tab`` twice -- once from the
base commit (exported, never the working tree) and once from this tree -- in
separate interpreters, and compares the normalised widget trees.

ONE volatile token is normalised before comparison, and the control that
justifies it is measured, not assumed: ``calc_scope_id`` is built from
``abs(id(state))`` (tab line 355), a per-interpreter memory address, so two
renders of the SAME commit differ in ``_dom_classes`` alone. That is the same
class of runtime artifact as the widget ``model_id`` the helper already
canonicalises into widget paths. Everything else -- every string, label,
child order, class, layout and style trait -- is compared unmodified, so a
move that adds a widget, reorders children or changes a label still fails.

RED ON THE BASE: on origin/main ``tab_calculations_browser_alignment`` does
not exist, and this file is not on the base either -- a finished red run
there is the ImportError each test raises when the tree under test lacks
the moved module.
"""

import json
import re
from pathlib import Path

import pytest

from tests.support.render_equality import render, _context, _repo

REF = "origin/main"
MODULE = "delfin.dashboard.tab_calculations_browser"
FACTORY = "create_tab"
SCOPE_RE = re.compile(r"calc-scope-\d+")
#: The RMSD/alignment section of the page (right pane, child 11): the part
#: the move touched. The rest of the page may change on purpose in a later
#: commit (the Calc NMR panel gained Charge/Mult fields) without the move
#: having changed anything.
SECTION = "2/2/11"


def _render_normalized(repo: Path, work: Path) -> str:
    """Render one side and normalise the per-process scope id.

    ``_dom_classes`` carries ``calc-scope-<id(state)>``; the address is
    volatile per interpreter, so it is replaced by a stable token before
    comparison. Nothing else is touched.
    """
    ctx = _context(Path(work))
    shared = Path(work) / "cwd"
    shared.mkdir()
    raw = render(str(repo), module=MODULE, factory=FACTORY, ctx=ctx,
                 cwd=str(shared), section=SECTION)
    return SCOPE_RE.sub("calc-scope-<volatile>", raw)


def test_the_browser_page_renders_identically_after_the_alignment_move():
    """Base render vs worktree render, equal after normalising the scope id.

    The claim under test: lifting the alignment code into its own module
    changed no widget the page builds. A differing label, child, order or
    trait fails here; only the measured volatile token is normalized.
    """
    import tempfile

    from delfin.agent import quality

    with tempfile.TemporaryDirectory(prefix="delfin-render-pair-") as tmp:
        base = quality.export_rev(_repo(None), REF, Path(tmp) / "from-ref")
        left = _render_normalized(base, Path(tmp) / "base")
        right = _render_normalized(Path.cwd(), Path(tmp) / "tree")
        assert left == right, _first_difference(left, right)


def _first_difference(left: str, right: str, limit: int = 4) -> str:
    """The first rows that differ, for a person reading the failure."""
    a, b = json.loads(left), json.loads(right)
    out = []
    for row, other in zip(a, b):
        if row != other:
            out.append(f"  at {row.get('path') or '/'} ({row.get('type')}):")
            for key in sorted(set(row.get("state", {})) | set(other.get("state", {}))):
                mine, theirs = row.get("state", {}).get(key), other.get("state", {}).get(key)
                if mine != theirs:
                    out.append(f"    {key}: {json.dumps(mine)[:300]}")
                    out.append(f"    {' ' * len(key)}  -> {json.dumps(theirs)[:300]}")
            if len(out) >= limit:
                break
    if len(a) != len(b):
        out.append(f"  the trees hold {len(a)} and {len(b)} rows")
    return "\n".join(out)


def test_the_move_does_not_change_the_page_when_the_module_is_the_same(tmp_path_factory):
    """Control: the SAME commit rendered twice, normalised, is identical.

    This is the never-worse case: if the base commit is rendered against
    itself, the volatile scope id is the only difference, and after
    normalisation the two renders are equal. A failure here means the
    normalisation is wrong, not the move.
    """
    import tempfile

    from delfin.agent import quality

    with tempfile.TemporaryDirectory(prefix="delfin-render-self-") as tmp:
        base = quality.export_rev(_repo(None), REF, Path(tmp) / "from-ref")
        first = _render_normalized(base, Path(tmp) / "one")
        second = _render_normalized(base, Path(tmp) / "two")
        assert first == second
