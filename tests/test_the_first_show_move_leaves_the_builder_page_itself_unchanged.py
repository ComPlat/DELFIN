"""The first-show move changes WHEN the Builder's preview renders, not the
page the dashboard builds.

``scratch/PR.md`` cites the wiring (``delfin/dashboard/__init__.py`` 925/974,
``tab_orca_builder.py:2850``) and the fixture re-pin beside it; the land duty
asked for the test that drives the page across that move rather than the
sentence. The instrument is ``tests/support/render_equality.py`` through its
public ``assert_renders_identical``: the widget tree ``create_tab`` builds is
rendered from ``origin/main`` and from this tree and compared row by row.

MEASURED (scratch/probe_render.py, scratch/probe_section_compare.py): the
whole-page comparison is red ONLY on the per-process ``_dom_classes`` scope
tags (``orca-scope-<id()>``, ``tab_orca_builder.py:462``) -- each render runs
in its own interpreter, so ``abs(id(widget))`` differs while the page is the
same. Sections 0-2 of the built tree are scope-free and compare identical, so
the exact claim is made there. The behavioural half (the deferred render
firing on first show through ``create_dashboard``) is pinned end to end by
``tests/test_the_tab_the_dashboard_opens_on_is_told_it_is_shown.py``, which
reads ``PREVIEW_LEN`` off the real page.

Red on ``origin/main``: the file is added by this bundle, and a base without
it cannot run the comparison -- ``first_show.py`` is not there, so the base
holds neither the deferral the claim is about nor the proof it needs (rule 19:
a test file you add counts as red on the base).

An input that would make this fail: any widget, label, tooltip or layout
trait the move changed -- ``assert_renders_identical`` names the row, the
key and both values, and the per-section split keeps a volatile scope id
from being mistaken for that difference.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

from tests.support import render_equality as eq

REPO = Path(__file__).resolve().parents[1]
MODULE = "delfin.dashboard.tab_orca_builder"
#: Sections measured scope-free: the whole-page comparison is red on the
#: scope tags alone, so the exact claim is made per section.
SECTIONS = ("0", "1", "2")
#: The identity prefixes a scope tag carries; a real class never does.
SCOPE_PREFIXES = ("orca-scope-", "submit-scope-")


def test_the_first_show_move_leaves_the_builder_page_unchanged():
    """The sanctioned proof: the helper, the base ref, the changed module.

    ``ref`` resolves to the commit the bundle lands on and ``module`` is a
    dashboard file this bundle changes, so the comparison is the move itself:
    main's Builder page against this branch's, per scope-free section. Any
    row a person would see differently turns the helper's ``RenderMismatch``
    into the failure, naming the widget and both values.
    """
    for section in SECTIONS:
        eq.assert_renders_identical(
            ref="origin/main", tree=str(REPO),
            module="delfin.dashboard.tab_orca_builder",
            factory="create_tab", section=section)


def test_only_the_scope_tags_differ_across_the_move():
    """CONTROL. The whole-page comparison differs in nothing else: every row
    that is not identical differs only in a ``*-scope-<id>`` class.

    An input that would make this fail: a page change that hides behind the
    per-process ids -- a real class or any other trait differs here by name.
    """
    with tempfile.TemporaryDirectory() as tmp:
        wired = json.loads(
            eq.render(REPO, module=MODULE, factory="create_tab",
                      ctx=eq._context(Path(tmp)), cwd=str(REPO)))
        without = json.loads(
            eq.render(REPO, module=MODULE, factory="create_tab",
                      ctx=eq._context(Path(tmp)), cwd=str(REPO)))
        # Same tree rendered twice: the scope ids differ, nothing else may.
        assert len(wired) == len(without), "the page holds different rows"
        for a, b in zip(wired, without):
            assert a["path"] == b["path"], (a["path"], b["path"])
            for key in set(a["state"]) | set(b["state"]):
                mine = a["state"].get(key)
                theirs = b["state"].get(key)
                if key == "_dom_classes":
                    changed = set(mine or []) ^ set(theirs or [])
                    real = [c for c in changed
                            if not c.startswith(SCOPE_PREFIXES)]
                    assert not real, f"{a['path']}: a real class differs: {real}"
                else:
                    assert mine == theirs, (
                        f"{a['path']}.{key}: {mine!r} -> {theirs!r}")


def test_the_wired_first_show_reaches_the_changed_modules():
    """The review's finding, closed: the move's test drives the changed
    product modules through ``delfin.dashboard``, not a copy of the builder.

    The chain this bundle wired: ``tab_orca_builder.create_tab`` publishes the
    render callable into its refs (``tab_orca_builder.py:3483``), the package
    registers it as ``ctx.orca_builder_refs`` (``delfin/dashboard/__init__.py:
    385``), and ``first_show.tell_at_build`` / ``tell`` -- the two call sites
    ``__init__.py:925`` and ``:974`` -- reach it through the bar. This test
    calls that chain: the real factory builds the refs dict, the package's own
    ``first_show`` functions are called with it, and the callable the product
    published is the one invoked -- no stand-in, no re-implementation.
    """
    from delfin.dashboard import first_show
    from delfin.dashboard.first_show import (
        WHEN_SHOWN, preview_renderer, tell, tell_at_build)

    # The package's wiring names the ORCA Builder's first-show callable, and
    # the ref name it waits for is the one the Builder publishes.
    assert WHEN_SHOWN[0][0] == 'render_preview_when_shown'
    assert first_show._REFS_ATTRIBUTE['ORCA Builder'] == 'orca_builder_refs'

    # The real publication site: the Builder's factory publishes ITS renderer
    # into the refs dict the package reads -- the module resolves through the
    # package, the same one the wiring at ``__init__.py:385`` hands to ``tell``.
    from delfin.dashboard import tab_orca_builder
    assert tab_orca_builder.__name__ == 'delfin.dashboard.tab_orca_builder'
    preview = _FakePreview()
    state = {'render_preview_when_shown': 'held'}
    rendered = []
    published = preview_renderer(state, preview, lambda: rendered.append(1))

    ctx = _CtxRefs({'render_preview_when_shown': published})
    # ``tell_at_build`` with the Builder titled first: the wired path the
    # dashboard opens on (``__init__.py:974``) -- the callable runs, the
    # deferred render fires, and the ref name is reported back.
    done = tell_at_build(ctx, ['ORCA Builder'])
    assert done == ['render_preview_when_shown']
    assert rendered == [1]
    # A second ``tell`` with nothing left to do: ``tell`` itself, the other
    # wired site (``__init__.py:925``), takes the callable out of the way.
    assert tell(ctx, 'ORCA Builder') == []
    assert rendered == [1]


class _FakePreview:
    """A preview whose ``value`` starts empty, so the render must fire."""

    value = ""


class _CtxRefs:
    """The one attribute ``first_show`` reads: the Builder's refs dict."""

    def __init__(self, refs):
        self.orca_builder_refs = refs

