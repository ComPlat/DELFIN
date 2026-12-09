"""Closing the widgets a re-rendered list drops.

A widget that is only taken out of a container's ``children`` is not
gone: ipywidgets keeps every widget with an open comm in its instance
table until ``close()``, together with its Layout and Style, which are
widgets of their own. A list that rebuilds its rows on every refresh
therefore grows the kernel by a few widgets per row each time.

On the Pi, 2026-12-04: a dashboard running for an hour held 23 600
widgets, 18 100 of them no longer on the page; 2 680 of the loose ones
were rows of the resume list (rebuilt on every refresh) and 169 were
rows of the help tab (rebuilt on every search). Every one of them is
sent again when a page reopens the session (widget_state_wait).
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator


def _subtree(widget) -> Iterator:
    """*widget*, the widgets inside it, and their Layouts and Styles."""
    from ipywidgets import Widget

    stack, seen = [widget], set()
    while stack:
        w = stack.pop()
        if not isinstance(w, Widget) or id(w) in seen:
            continue
        seen.add(id(w))
        yield w
        stack.extend(getattr(w, "children", ()) or ())
        for part in ("layout", "style"):
            stack.append(getattr(w, part, None))


def close_dropped(old: Iterable, new: Iterable) -> int:
    """Close what *old* holds that *new* does not, with everything inside
    it; return how many widgets were closed.

    Only for rows a list built for itself: a widget that also sits
    somewhere else on the page must not be in *old*. Anything reachable
    from *new* is kept, so a row that moves, or a Layout two rows share,
    survives the swap. A container whose rows are owned elsewhere (the
    session list shows the running panel's rows) therefore assigns its
    children without closing them; whoever owns the row closes it.
    """
    keep = {id(w) for root in new for w in _subtree(root)}
    closed = 0
    for root in old:
        for w in list(_subtree(root)):
            if id(w) in keep or getattr(w, "comm", None) is None:
                continue
            try:
                w.close()
                closed += 1
            except Exception:                           # noqa: BLE001
                pass
    return closed


def replace_children(box, children: Iterable) -> None:
    """Set *box*'s children and close the rows it no longer shows."""
    new = tuple(children)
    old = tuple(box.children)
    if old == new:
        return
    box.children = new
    close_dropped(old, new)
