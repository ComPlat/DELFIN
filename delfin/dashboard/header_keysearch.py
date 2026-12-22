"""Global CONTROL-key search in the dashboard header.

A small search box left of the HOME-usage chip: type part of a key name
or help text, a dropdown of suggestions appears, picking one shows an
explanation card (summary, details, where, default, allowed) directly
under the bar.  Entries come from ``delfin.dashboard.lookup`` -- the
registry whose providers are generated from ``CONTROL_FIELD_SPECS`` and
the tab guide, so they cannot drift from the code.  Kind chips above the
suggestion list filter the results by kind; every result carries a kind
badge (🔑 key, 📁 Tab).
"""

from __future__ import annotations

from html import escape as _h
from typing import Any

import ipywidgets as W

from delfin.dashboard.lookup import entries_by_kind
from delfin.dashboard.lookup import search as registry_search
from delfin.dashboard.widget_lifecycle import replace_children

#: Kind badges for the suggestion rows, one per known kind.  A kind
#: without a badge entry shows its plain name instead.
_BADGES = {"key": "🔑", "tab": "📁"}

#: The kind chips shown above the suggestion list, in this order.
#: ``None`` first means "everything"; a chip whose kind has no entries
#: is not shown.
_CHIP_ORDER: tuple[str | None, ...] = (None, "key", "tab")


def _specs() -> list[dict[str, str]]:
    """One entry per CONTROL key: name, help, allowed, default, required.

    Same shape the existing tests read; the data now comes from the
    lookup registry's ``key`` provider (generated from
    ``CONTROL_FIELD_SPECS``, so it cannot drift).
    """
    out = []
    for e in entries_by_kind("key"):
        out.append({
            "name": e.name,
            "help": e.details,
            "allowed": e.allowed,
            "default": e.default,
            "required": "required" if e.required else "",
        })
    return sorted(out, key=lambda d: d["name"].lower())


def _tab_entries() -> list[dict[str, str]]:
    """One entry per dashboard tab, from the registry's ``tab`` provider."""
    return [{"name": e.name, "purpose": e.summary}
            for e in entries_by_kind("tab")]


def build_key_search(
    max_suggestions: int = 12,
    on_open_key: Any = None,
    on_open_tab: Any = None,
) -> W.DOMWidget | None:
    """Build the header search box with suggestion dropdown + explanation.

    ``on_open_key(name)`` is optional: when given, picking a key suggestion
    also switches the dashboard to the Help tab pre-filtered to that key
    (in addition to the inline card).  ``on_open_tab(name)`` is the same
    for tab suggestions: it switches to that tab itself, not to Help.
    The dashboard passes both when the Help tab is registered; without
    them picking just shows the card.
    """
    entries = _specs()
    names = [e["name"] for e in entries]
    tab_entries = _tab_entries()
    tab_names = [e["name"] for e in tab_entries]
    # Active kind filter; None means "everything".  The chips row above
    # the dropdown carries the filter; a click rebuilds the suggestions.
    state = {"kind": None}

    search = W.Text(
        placeholder="🔍 search keys…",
        layout=W.Layout(width="180px"),
    )
    # Dropdown and card are fixed overlays via CSS CLASS, not Layout: this
    # ipywidgets (8.1.8) silently drops Layout(position=...) -- there is no
    # position trait -- which is why earlier Layout-based fixes never took
    # effect and the page kept stretching.  The CSS block below sets
    # position:fixed on the classes; here only visibility is controlled.
    _overlay_css = W.HTML(
        "<style>"
        ".delfin-keysearch { position: relative; }"
        ".delfin-keysearch-dropdown { position: absolute; top: 100%; right: 0;"
        " width: 460px; max-height: 300px; overflow-y: auto; z-index: 10000;"
        " background: #fff; border: 1px solid #ccc; border-radius: 4px;"
        " padding: 2px; box-shadow: 0 2px 8px rgba(0,0,0,.15); }"
        ".delfin-keysearch-card { position: absolute; top: 100%; right: 0;"
        " width: 500px; z-index: 10001; margin-top: 4px;"
        " background: #fff; border: 1px solid #bbb; border-radius: 6px;"
        " padding: 10px 12px; box-shadow: 0 4px 16px rgba(0,0,0,.2); }"
        "</style>"
    )
    dropdown = W.VBox(layout=W.Layout(
        display="none", max_height="300px", overflow_y="auto", width="460px",
    ))
    card = W.VBox(
        layout=W.Layout(display="none", width="500px"),
    )
    wrapper = W.VBox(
        [_overlay_css, search, dropdown, card],
        layout=W.Layout(width="180px"),
    )
    wrapper.add_class("delfin-keysearch")
    dropdown.add_class("delfin-keysearch-dropdown")
    card.add_class("delfin-keysearch-card")

    close_btn = W.Button(
        description="\u2715", button_style="",
        tooltip="Hide this explanation",
        layout=W.Layout(width="26px", height="22px", padding="0",
                        margin="0 0 4px 0"),
    )

    def _close(_b=None) -> None:
        dropdown.layout.display = "none"

    def _badge(kind: str) -> str:
        return _BADGES.get(kind, kind)

    def _pick(name: str) -> None:
        """Show the explanation card for a CONTROL key (default/allowed)."""
        entry = entries[names.index(name)]
        allowed = entry["allowed"] or "— (free-form; see the help text)"
        req = entry["required"]
        # Picking another entry replaces this card's contents; the widgets
        # the previous one left behind are closed, so picking keys all day
        # does not grow the kernel by a card each time.
        replace_children(card, (close_btn, W.HTML(
            "<div class='delfin-keycard'>"
            f"<div>🔑 <code style='font-weight:700'>{name}</code>"
            f"{' — ' + req if req else ''}"
            f" &nbsp; default: <code>{entry['default'] or '—'}</code></div>"
            f"<div style='margin-top:2px'>{entry['help']}</div>"
            "<div style='margin-top:2px; color:#555'>"
            f"<b>Allowed:</b> {allowed}</div>"
            "<div style='margin-top:2px; color:#888; font-size:12px'>"
            "In CONTROL.txt write <code>KEY=?</code> for this text; "
            "full reference in the <b>Help</b> tab.</div>"
            "</div>"
        )))
        card.layout.display = ""
        _close()
        if on_open_key is not None:
            # Route to the Help tab pre-filtered to this key as well; the
            # inline card stays open so the explanation is visible either way.
            try:
                on_open_key(name)
            except Exception:
                pass
        search.value = ""

    def _pick_tab(name: str) -> None:
        """Switch to the named dashboard tab itself (not Help)."""
        if on_open_tab is not None:
            try:
                on_open_tab(name)
            except Exception:
                pass
        _close()
        search.value = ""

    def _pick_entry(e) -> None:
        """Show the card for any registry entry (summary/details/where)."""
        if e.kind == "key":
            _pick(e.name)
            return
        allowed = e.allowed or ""
        replace_children(card, (close_btn, W.HTML(
            "<div class='delfin-keycard'>"
            f"<div>{_badge(e.kind)} "
            f"<code style='font-weight:700'>{_h(e.name)}</code>"
            f" <span style='color:#0066cc'>[{_h(e.kind)}]</span></div>"
            f"<div style='margin-top:2px'>{_h(e.summary)}</div>"
            + (f"<div style='margin-top:4px'>{_h(e.details)}</div>"
               if e.details else "")
            + (f"<div style='margin-top:2px; color:#555'>"
               f"<b>Allowed:</b> {_h(allowed)}</div>" if allowed else "")
            + f"<div style='margin-top:2px; color:#888; font-size:12px'>"
            f"<b>Where:</b> {_h(e.where)}</div>"
            + (f"<div style='margin-top:1px; color:#aaa; font-size:11px'>"
               f"source: <code>{_h(e.source)}</code></div>" if e.source else "")
            + "</div>"
        )))
        card.layout.display = ""
        _close()
        if e.kind == "tab" and on_open_tab is not None:
            _pick_tab(e.name)

    def _close_card(_b=None) -> None:
        card.layout.display = "none"

    close_btn.on_click(_close_card)

    def _chip_clicked(kind) -> None:
        """Set the active kind filter and rebuild the suggestion list."""
        state["kind"] = kind
        _refresh()

    def _refresh() -> None:
        q = (search.value or "").strip().lower()
        if not q:
            _close()
            return
        # Ranked search over the registry (exact > alias/prefix > word >
        # substring), cached there; the chip filter narrows the kinds.
        hits = registry_search(
            q, kinds=(state["kind"],) if state["kind"] else None)
        if not hits:
            # A suggestion list is rebuilt on every keystroke; the buttons
            # the previous one showed are closed, or each letter of a
            # query left a whole list of them in the kernel.
            replace_children(dropdown, (
                W.HTML("<div style='padding:4px 8px; color:#999'>no key "
                       "or tab matches</div>"),
            ))
        else:
            # Kind chips first in the list (above the results): plain
            # Buttons so they share the dropdown's children list -- no
            # extra wrapper child, which keeps wrapper.children at 4.
            chip_widgets = []
            for kind in _CHIP_ORDER:
                if kind is not None and not entries_by_kind(kind):
                    continue
                label = "all" if kind is None else _BADGES.get(kind, kind)
                # A plain Button, not ToggleButton: ToggleButton has no
                # on_click in ipywidgets 8.1.8.  The active chip is
                # marked with button_style instead of a value trait.
                chip = W.Button(
                    description=label, button_style=(
                        "primary" if kind == state["kind"] else ""),
                    layout=W.Layout(margin="0 2px"),
                )
                chip.on_click(lambda _b, _k=kind: _chip_clicked(_k))
                chip_widgets.append(chip)
            # Chip row first, then the suggestion buttons.
            for e in hits[:max_suggestions]:
                snippet = (e.summary or e.details or "")[:80]
                label = f"{_badge(e.kind)} {e.name}"
                btn = W.Button(
                    description=label, button_style="", tooltip=snippet,
                    layout=W.Layout(
                        width="100%", border="none", text_align="left",
                        padding="2px 8px", background="none",
                    ),
                )
                btn.on_click(lambda _b, _e=e: _pick_entry(_e))
                chip_widgets.append(btn)
            replace_children(dropdown, tuple(chip_widgets))
        dropdown.layout.display = ""

    search.observe(lambda ch: _refresh(), names="value")
    # No blur-close: ipywidgets Text has no reliable blur trait, and a timer
    # hack races the suggestion click.  The dropdown closes when a key is
    # picked (or the query is cleared), which is the only way forward anyway.

    return wrapper


def build_and_register(
    on_open_key=None,
    on_open_tab=None,
) -> W.DOMWidget | None:
    """Build the widget; returns None where specs are unavailable."""
    try:
        return build_key_search(
            on_open_key=on_open_key, on_open_tab=on_open_tab)
    except Exception:
        return None
