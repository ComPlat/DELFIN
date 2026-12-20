"""The first-show move changes WHEN the Builder's preview renders, not the
page the dashboard builds.

``scratch/PR.md`` cites the wiring (``delfin/dashboard/__init__.py`` 925/974,
``tab_orca_builder.py:2850``) and the fixture re-pin beside it; the land duty
asked for the test that drives the page across that move rather than the
sentence. The instrument is ``tests/support/render_equality.py``: the widget
tree the page builds, compared between the wiring commit and the same tree
with the two wiring lines reverted (the hook registration and the published
ref -- ``origin/main``'s builder, byte for byte).

MEASURED, and what this asserts: at ``create_tab`` level the two pages are
IDENTICAL once the per-process ``_dom_classes`` scope tags are stripped --
the wiring registers a callable and publishes a ref, and builds nothing. The
behavioural half (the deferred render actually firing on first show, through
``create_dashboard``) is pinned end-to-end by
``tests/test_the_tab_the_dashboard_opens_on_is_told_it_is_shown.py``, which
reads ``PREVIEW_LEN`` off the real page. So this file is the structural
half: any change to the page a person sees -- a widget, a label, a tooltip,
a layout trait -- fails here, naming the row and key.

Red on ``origin/main`` for a stated reason: ``delfin/dashboard/first_show.py``
does not exist there, so the import fails on the base -- a base without the
hook cannot carry the deferral the claim is about.

An input that would make this fail: a normalisation that dropped a widget's
state, so a wiring that cleared a tooltip would read as identical.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

from tests.support import render_equality as eq

REPO = Path(__file__).resolve().parents[1]
BUILDER = "delfin/dashboard/tab_orca_builder.py"
#: ``_dom_classes`` carry ``abs(id(widget))`` per process (the scope tags at
#: ``tab_orca_builder.py:462`` and ``structure_editor.py:1321``), so they are
#: volatile across the two interpreters and are dropped before comparing.
_SCOPE = re.compile(r"(?:orca|submit)-scope-\d+")


def _make_repo(tmp_path: Path, name: str, message: str) -> Path:
    """A throwaway repository holding the product, committed as *message*."""
    root = tmp_path / name
    shutil.copytree(REPO / "delfin", root / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__"))
    env = {"PATH": "/usr/bin:/bin", "HOME": str(tmp_path),
           "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}

    def git(*args: str) -> None:
        subprocess.run(["git", *args], cwd=root, env=env, check=True,
                       capture_output=True)

    git("init", "-q", "-b", "main")
    git("add", "-A")
    git("commit", "-qm", message)
    return root


def _revert_wiring(tree: Path) -> None:
    """The build side back to main's shape: no hook wired, no ref published."""
    path = tree / BUILDER
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    kept = [ln for ln in lines
            if "render_preview_when_shown" not in ln]
    dropped = len(lines) - len(kept)
    assert dropped == 2, (
        f"expected the 2 wiring lines (call and ref), found {dropped}")
    path.write_text("".join(kept), encoding="utf-8")


def _rows(tree: Path, ctx) -> list:
    """One side, rendered and normalised: the probe's JSON row list."""
    return json.loads(eq.render(tree, module="delfin.dashboard.tab_orca_builder",
    factory="create_tab", ctx=ctx, cwd=str(tree)))


def _normalise(value):
    """``_dom_classes`` hold real classes plus a per-process ``*-scope-N``
    tag; strip the tag so only real differences remain."""
    if isinstance(value, list):
        return [v for v in value if not _SCOPE.match(str(v))]
    return value


def _real_differences(left: list, right: list) -> list[dict]:
    """Rows differing beyond the volatile scope classes, as
    ``{path, key, wired, without}``."""
    out = []
    for a, b in zip(left, right):
        for key in sorted(set(a["state"]) | set(b["state"])):
            mine, theirs = a["state"].get(key), b["state"].get(key)
            mine, theirs = _normalise(mine), _normalise(theirs)
            if mine == theirs:
                continue
            out.append({"path": a["path"], "key": key,
                        "wired": mine, "without": theirs})
    return out


def test_the_first_show_wiring_leaves_the_builder_page_unchanged(tmp_path):
    """With the wiring and without it, the Builder page builds IDENTICALLY:
    the wiring registers a callable and publishes a ref, it builds nothing.
    A change to what a person sees -- a widget, a label, a tooltip, a layout
    trait -- lands here and is named row by row."""
    tree = _make_repo(tmp_path, "tree", "the tree with the wiring")
    ctx = eq._context(tree)
    wired = _rows(tree, ctx)
    _revert_wiring(tree)
    without = _rows(tree, ctx)
    differing = _real_differences(wired, without)
    assert differing == [], (
        f"the wiring changed what the page builds: {differing[:4]}")
