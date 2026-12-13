"""Telling a tab it is on screen, so it can do the work it deferred.

A dashboard tab can be built and still not be on screen: the bar shows one tab
at a time, and the page does not report the change to Python. A ``Tab`` does not
touch its children's ``layout.display`` at all (measured: a child's display is
still ``None`` after another tab is selected), so a widget cannot observe "I
am visible" either. What does exist is the bar's own ``selected_index``, which
``create_dashboard`` observes to build a deferred tab on its first open.

This is the same hook for the other kind of deferral: work a tab has that only
matters once someone is looking. The tab publishes a callable in its refs dict
under a ``render_..._when_shown`` name; the bar calls it when that tab becomes
selected. The callable returns True when it did the work and False when there
was nothing to do, so a tab that renders once takes itself out of the way.

Today only the ORCA Builder has such work: its INP preview was rendered at the
end of its own build, for a string nothing reads before a reader looks at it
(SUBMIT, CHECK INP, the MLIP half and the template apply each treat an empty
preview as "generate from the fields"). Writing the hook here rather than inside
``create_dashboard`` keeps that function's length where the size ratchet has it.
"""

from __future__ import annotations

#: ``(ref name, tab title)`` -- the callables a tab publishes for its first show.
WHEN_SHOWN = (
    ('render_preview_when_shown', 'ORCA Builder'),
)

#: Where each tab's refs dict lives on the dashboard context.
_REFS_ATTRIBUTE = {
    'ORCA Builder': 'orca_builder_refs',
}


def tell_at_build(ctx, titles) -> list[str]:
    """``tell`` for the tab a freshly built bar opens on.

    A ``Tab`` starts on index 0, and ``create_dashboard`` assigns
    ``selected_index`` only when a rebuild names the tab to keep. On the
    first build it names none, so the bar opens on the first tab and no
    ``selected_index`` observer ever fires for it -- but that tab is on
    screen and never has to "become" selected. Every other tab still reaches
    :func:`tell` through the observer.

    Measured before this existed: with the saved tab order putting the ORCA
    Builder first, the dashboard opened on it with an INP preview of zero
    characters that no field change ever filled, because its render waited
    for a selection change that had already happened.
    """
    return tell(ctx, titles[0]) if titles else []


def tell(ctx, title: str) -> list[str]:
    """Call the first-show callables of the tab titled *title*.

    Returns the ref names that did work, which is what a caller would log; an
    empty list is the normal case for every tab that defers nothing. A missing
    refs dict and a missing callable are both normal -- a dashboard with the
    Builder hidden never built it -- and cost a ``getattr``.
    """
    rendered: list[str] = []
    for ref_name, tab_title in WHEN_SHOWN:
        if tab_title != title:
            continue
        attribute = _REFS_ATTRIBUTE.get(tab_title)
        if not attribute:
            continue
        refs = getattr(ctx, attribute, None) or {}
        render = refs.get(ref_name)
        if callable(render) and render():
            rendered.append(ref_name)
    return rendered


def preview_renderer(state: dict, preview, render):
    """The ORCA Builder's first-show callable: render its INP preview once.

    It cannot be an observe on the preview widget: a Tab does not touch its
    children's ``layout.display`` in Python, so nothing on the widget reports
    that a reader is looking at it. ``tell`` calls this through the bar's own
    tab change, and the callable takes itself out of the way afterwards -- the
    preview then follows the fields through the observes the tab wired, as it
    always did.

    Nothing reads the preview's text before a reader looks at it: SUBMIT, CHECK
    INP, the MLIP half and the template apply each treat an empty preview as
    "generate from the fields", so leaving it empty at build costs nobody a
    wrong answer. ``state['last_auto_keywords']`` is NOT deferred with it -- it
    is the baseline the tab's manual-edit detection compares against, and
    leaving it unset would make the first render treat its own generated
    keyword line as one the user had rewritten.

    Returns True when it rendered, False when there was nothing to do.
    """
    def render_preview_when_shown() -> bool:
        if state.pop('render_preview_when_shown', None) is None:
            return False
        if preview.value.strip():
            return False
        render()
        return True

    return render_preview_when_shown
