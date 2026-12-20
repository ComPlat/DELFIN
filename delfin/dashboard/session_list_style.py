"""The session list's own presentation: how one row is named, dotted and marked.

The session list draws every row from what this module answers -- the name a
session is shown under, the dot that says whether it needs you, the marks
beside a kept or background session, the sidebar CSS, and the page scripts the
rows, the working-directory box and the splitter are driven by. These were the
top of ``delfin/dashboard/agent_sessions.py``, under the tab builder; they are
a section of their own because they read no session state and write none. What
is here is a constant or a function of its arguments.

It sits beside the tab it belongs to, as a sibling, and imports nothing from
``agent_sessions``: that module imports these names, so the import runs one way
only. Two modules importing each other at import time is what breaks an
import, and ``tests/test_the_import_time_cycle_set_only_shrinks.py`` keeps the
set of such cycles from growing.

The old path, and a patch on it
-------------------------------
Every name here is still reachable as
``delfin.dashboard.agent_sessions.<name>``, because that is the path the tab
builder and the tests drive the list through (``AS.session_label``,
``AS._SIDEBAR_CSS``, ``AS._register_init_js``). A re-export like that keeps a
CALL working but not a PATCH: once the function lives here it resolves its
names in this module's globals, so a value monkeypatched onto the old module is
never read and the patched test quietly stops testing what it says -- the
hazard ``delfin/agent/dev_map.py`` names in its monkeypatch rule ("A
compatibility re-export keeps a CALL working; it does not keep a patch
working").

The three places where that would happen are read through :func:`_own`, on
every call: ``_DOT_CLASSES`` in :func:`session_dot`, ``_LABEL_MAX`` in
:func:`session_label`, and ``_REGISTERED_INIT_JS`` in
:func:`_register_init_js`. A value the old module holds wins; this module's
own is the fallback for the case where the old module is not loaded.
"""

from __future__ import annotations

import re
import sys
from typing import Any


def _own(name: str, default: Any) -> Any:
    """``name`` as the old module holds it, else ``default``.

    ``delfin.dashboard.agent_sessions`` is where a caller or a test patches
    these values, so its value wins while that module is loaded. Read on every
    call, never bound at import: a patch applied later must still be seen.

    No cycle: ``agent_sessions`` imports this module, so by the time anything
    here runs it is in ``sys.modules``. This module imports nothing from it,
    and an unbindable name falls back to the value defined here.
    """
    old = sys.modules.get("delfin.dashboard.agent_sessions")
    if old is not None:
        missing = object()
        value = getattr(old, name, missing)
        if value is not missing:
            return value
    return default


#: Ids of contexts whose splitter init script is already registered. The
#: dashboard builds the agent tab once, but a settings change can rebuild a
#: tab on the same context; without the guard the drag script would be
#: emitted twice into the one keep_js() payload.
_REGISTERED_INIT_JS = set()

def _self_running_html(*scripts: str) -> str:
    """HTML that runs *scripts* when the browser shows it -- the agent
    tab's own way (its chat tags): an <img> whose load fails runs its
    onerror. Each script sits as raw text in an inert
    ``<script type="text/x-delfin">`` beside it (raw text: no '<' in the
    code is read as a tag), so nothing is escaped into an attribute. Each
    guards itself against running twice and runs on its own, so one that
    throws stops no other.

    Why not only the init-js payload: a tab built after the page was out
    sent its scripts as one block, and one that threw (MathJax) ended it.
    """
    out = []
    for script in scripts:
        body = str(script).replace("</script", "<\\/script")
        out.append('<script type="text/x-delfin" class="delfin-sessions-js">'
                   + body + "</script>")
    out.append('<img src="" alt="" style="display:none" onerror="'
               "this.parentNode.querySelectorAll('script.delfin-sessions-js')"
               ".forEach(function(t){try{(0,eval)(t.textContent)}"
               "catch(e){console.error('DELFIN sessions script',e)}});"
               '">')
    return "".join(out)

def _register_init_js(ctx: Any, script: str) -> None:
    """Add ``script`` to a context's init-js payload, at most once per
    script. (Keyed on the context alone, the first script registered was
    the only one: the rename, folder and suggestion keys never arrived.)"""
    add = getattr(ctx, "add_init_js", None)
    if not callable(add):
        return
    registered = _own("_REGISTERED_INIT_JS", _REGISTERED_INIT_JS)
    key = (id(ctx), hash(script))
    if key in registered:
        return
    registered.add(key)
    try:
        add(script)
    except Exception:
        registered.discard(key)

# The session list, in the agent tab's own palette (tab_agent._AGENT_CSS):
# system font, slate greys, the chat's light blue for the session on screen.
# Everything is border-box and the column clips horizontally -- widgets set
# to 100% width plus their padding made it scroll sideways.
_SIDEBAR_CSS = """<style>
.delfin-session-shell { width: 100%; align-items: flex-start; overflow-x: clip; }
.delfin-sessions {
    /* Stays on screen while a long chat scrolls: sticky against the page.
       The shell clips with `clip`, not `hidden` -- `hidden` makes the
       shell a scroll box and a sticky child sticks to that, not the page. */
    position: sticky; top: 8px; align-self: flex-start;
    /* The drag writes --delfin-sessions-w on the shell and this rule
       reads it. It cannot write `flex` directly: the declaration below is
       `!important` (widget stylesheets override a plain one), and a
       stylesheet !important beats an inline declaration -- so the handler
       on this branch set sidebar.style.flex on every move and the column
       never changed width. A custom property is read by the !important
       rule itself, so the drag wins without the rule being weakened. */
    box-sizing: border-box;
    flex: 0 0 var(--delfin-sessions-w, 236px) !important;
    width: var(--delfin-sessions-w, 236px);
    margin: 0; padding: 8px 8px 10px; gap: 6px;
    background: #f8fafc; border: 1px solid #e5e7eb; border-radius: 10px;
    overflow: hidden;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
}
.delfin-sessions * { box-sizing: border-box; }
.delfin-sessions .widget-html, .delfin-sessions .widget-html-content {
    margin: 0; line-height: normal; }
.delfin-sessions .jupyter-button { margin: 0; box-shadow: none; }
.delfin-session-head { align-items: center; justify-content: space-between;
    padding: 0 2px 0 6px; }
.delfin-session-heading { font-size: 11px; font-weight: 600;
    letter-spacing: 0.06em; text-transform: uppercase; color: #6b7280; }
.delfin-session-add { width: 26px !important; height: 26px !important;
    padding: 0 !important; border: 0; border-radius: 7px;
    background: transparent !important; color: #475569; font-size: 18px;
    line-height: 26px; }
.delfin-session-add:hover { background: #e2e8f0 !important; color: #0f172a; }
.delfin-session-list { gap: 2px; max-height: calc(100vh - 320px);
    overflow-y: auto !important; overflow-x: hidden !important; }
.delfin-session-item { width: 100%; align-items: center; gap: 2px;
    padding: 5px 4px 5px 8px; border-radius: 8px; }
.delfin-session-item:hover { background: #eef2f7; }
.delfin-session-item.delfin-session-active { background: #dbeafe; }
.delfin-session-text { flex: 1 1 auto; min-width: 0; overflow: hidden; }
.delfin-session-title { width: 100% !important; height: 20px !important;
    padding: 0 !important; border: 0; background: transparent !important;
    text-align: left; font-size: 13px; font-weight: 500; color: #1f2937;
    line-height: 20px; white-space: nowrap; overflow: hidden;
    text-overflow: ellipsis; cursor: pointer; }
.delfin-session-title:focus-visible { outline: 2px solid #93c5fd;
    outline-offset: 1px; border-radius: 4px; }
.delfin-session-active .delfin-session-title { font-weight: 600; color: #0f172a; }
.delfin-session-path { font-size: 11px; color: #6b7280; line-height: 15px;
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
/* One list, every session once. The dot before a name is its state:
   green running (pulsing while it works), orange when it needs you, blue
   when it finished while another chat was on screen, a grey ring when it
   is not running. Later rules win: running < unseen < busy < needs. */
.delfin-session-title::before { content: ""; display: inline-block;
    width: 8px; height: 8px; margin: 0 7px 1px 1px; border-radius: 50%;
    vertical-align: middle; box-sizing: border-box; background: transparent; }
.delfin-state-running .delfin-session-title::before { background: #22c55e; }
.delfin-state-stopped .delfin-session-title::before {
    border: 1.5px solid #9ca3af; background: transparent; }
.delfin-state-stopped .delfin-session-title { color: #6b7280; font-weight: 400; }
.delfin-session-unseen .delfin-session-title::before { background: #3b82f6; }
.delfin-session-busy .delfin-session-title::before { background: #16a34a;
    animation: delfin-session-pulse 1.4s ease-in-out infinite; }
@keyframes delfin-session-pulse { 50% { opacity: 0.35; } }
.delfin-session-needs .delfin-session-title::before { background: #f97316; }
@media (prefers-reduced-motion: reduce) {
    .delfin-session-busy .delfin-session-title::before { animation: none; } }
.delfin-kept-pill { display: inline-block; margin-right: 5px; padding: 0 6px;
    border-radius: 8px; font-size: 10px; line-height: 15px; font-weight: 600;
    background: #dcfce7; color: #166534; vertical-align: 1px; }
.delfin-bg-tag { display: inline-block; margin-right: 5px; padding: 0 6px;
    border-radius: 8px; font-size: 10px; line-height: 15px; font-weight: 600;
    background: #e2e8f0; color: #475569; vertical-align: 1px; }
.delfin-close-ask { flex-wrap: wrap; gap: 4px; align-items: center; padding: 4px 0 2px; }
.delfin-close-ask .widget-html-content { font-size: 11px; color: #334155; }
.delfin-close-ask .jupyter-button { width: auto !important; height: 22px !important;
    padding: 0 8px !important; font-size: 11px; border-radius: 6px; }
.delfin-close-ask-end { color: #b91c1c !important; }
.delfin-list-divider { font-size: 10px; font-weight: 600; letter-spacing: .06em;
    text-transform: uppercase; color: #94a3b8; padding: 10px 8px 3px; }
.delfin-session-list .delfin-session-path .delfin-state-word { color: #475569; }
.delfin-session-item.delfin-running-needs .delfin-state-word { color: #c2410c;
    font-weight: 600; }
.delfin-session-item.delfin-running-headless .delfin-session-title { color: #475569; }
/* The keep switch in a session's control row (agent tab and live view). */
.jupyter-button.delfin-keep-session { position: relative; width: auto !important;
    flex: 0 0 auto; height: 28px; padding: 0 10px 0 40px !important;
    border-radius: 999px; border: 1px solid #d1d5db; background: #ffffff !important;
    color: #1f2937; font-size: 13px; white-space: nowrap; box-shadow: none; }
.jupyter-button.delfin-keep-session::before { content: ""; position: absolute;
    left: 9px; top: 50%; width: 24px; height: 14px; margin-top: -7px;
    border-radius: 999px; background: #d1d5db; transition: background .15s; }
.jupyter-button.delfin-keep-session::after { content: ""; position: absolute;
    left: 11px; top: 50%; width: 10px; height: 10px; margin-top: -5px;
    border-radius: 50%; background: #ffffff; transition: left .15s; }
.jupyter-button.delfin-keep-session.mod-active::before { background: #22c55e; }
.jupyter-button.delfin-keep-session.mod-active::after { left: 21px; }
.jupyter-button.delfin-keep-session:disabled { opacity: .55; }
.jupyter-button.delfin-keep-session i { display: none; }
/* New window: a link (the person's own click opens it, so no popup blocker
   stops it) drawn as the button beside Keep session -- same height, border
   and type, with the "opens elsewhere" icon. */
.delfin-agent-own-window-cell, .delfin-agent-own-window-cell .widget-html-content {
    margin: 0; flex: 0 0 auto; display: flex; align-items: center; }
a.delfin-agent-own-window { display: inline-flex; align-items: center; gap: 6px;
    height: 28px; padding: 0 12px; box-sizing: border-box; border-radius: 999px;
    border: 1px solid #d1d5db; background: #ffffff; color: #1f2937;
    font: 13px -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    line-height: 26px; white-space: nowrap; text-decoration: none;
    transition: background .15s, border-color .15s; }
a.delfin-agent-own-window svg { color: #475569; flex: 0 0 auto; }
a.delfin-agent-own-window:hover { background: #f1f5f9; border-color: #94a3b8;
    color: #0f172a; }
a.delfin-agent-own-window:focus-visible { outline: 2px solid #93c5fd;
    outline-offset: 1px; }
/* Open a saved session: a search field whose list pops over the page
   and closes after a choice or Esc. _RESUME_KEYS_JS moves the list to the
   page's body while it is shown: inside the agent tab a fixed element is
   still clipped by the tab panel. */
.delfin-resume-combo { width: 100%; gap: 0; margin: 2px 0 2px !important; }
.delfin-session-resume input { font-size: 12px; border-radius: 6px;
    padding-left: 28px !important; background: #ffffff url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' width='12' height='12' fill='none' stroke='%2394a3b8' stroke-width='2'%3E%3Ccircle cx='5' cy='5' r='4'/%3E%3Cpath d='M8 8l3 3'/%3E%3C/svg%3E") no-repeat 9px center; }
.delfin-resume-pop { display: none !important; position: fixed; z-index: 10001;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    flex-direction: column; gap: 1px; padding: 4px; min-width: 240px;
    max-height: 380px; overflow-y: auto !important; overflow-x: hidden !important;
    background: #ffffff; border: 1px solid #e5e7eb; border-radius: 10px;
    box-shadow: 0 12px 32px rgba(15, 23, 42, 0.18); }
.delfin-resume-pop.delfin-resume-shown { display: flex !important; }
.delfin-resume-row { width: 100% !important; height: 28px !important;
    flex: 0 0 28px !important; margin: 0 !important; padding: 0 8px !important;
    border: 0; border-radius: 6px; background: transparent !important;
    text-align: left; font-size: 12.5px; line-height: 28px; color: #1f2937;
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.delfin-resume-row:hover, .delfin-resume-row.delfin-resume-active {
    background: #dbeafe !important; color: #0f172a; }
.delfin-resume-pop:not(:has(.delfin-resume-active)) .delfin-resume-row:first-of-type {
    background: #eff6ff !important; }
.delfin-resume-row.delfin-resume-background { color: #64748b; }
.delfin-resume-group { font-size: 10px; font-weight: 600; letter-spacing: .06em;
    text-transform: uppercase; color: #94a3b8; padding: 8px 8px 2px; }
.delfin-resume-empty { font-size: 12px; color: #6b7280; padding: 6px 8px; }
.delfin-session-close { flex: 0 0 22px; width: 22px !important;
    height: 22px !important; padding: 0 !important; border: 0;
    border-radius: 6px; background: transparent !important; color: #9ca3af;
    font-size: 15px; line-height: 22px; opacity: 0; }
.delfin-session-item:hover .delfin-session-close,
.delfin-session-active .delfin-session-close,
.delfin-session-close:focus-visible { opacity: 1; }
.delfin-session-close:hover { background: #cbd5e1 !important; color: #1f2937; }
.delfin-session-form { gap: 6px; padding: 8px; background: #ffffff;
    border: 1px solid #e5e7eb; border-radius: 8px; overflow: hidden; }
/* The Combobox renders as .widget-text; without the width rule it kept
   its default width, 4 px wider than the card, and the card (overflow
   auto by default) grew a sideways scrollbar (user, 2026-09-16). */
.delfin-session-form .widget-combobox, .delfin-session-form .widget-text,
.delfin-session-form .widget-checkbox {
    width: 100% !important; max-width: 100%; margin: 0; }
.delfin-session-form input[type="text"] { font-size: 12px; border-radius: 6px; }
.delfin-session-label { font-size: 11px; color: #6b7280; }
.delfin-session-hint { font-size: 11px; color: #475569; line-height: 1.35; }
.delfin-session-actions { gap: 6px; justify-content: flex-end; }
.delfin-session-actions .jupyter-button { width: auto !important;
    height: 26px !important; padding: 0 12px !important; border-radius: 6px;
    font-size: 12px; }
.delfin-session-start { background: #2563eb !important; color: #ffffff !important; }
.delfin-session-start:hover { background: #1d4ed8 !important; }
.delfin-session-cancel { background: transparent !important; color: #475569; }
.delfin-session-cancel:hover { background: #f1f5f9 !important; }
.delfin-session-notice { font-size: 11px; color: #b45309; padding: 0 6px; }
.delfin-session-resume { width: 100% !important; margin: 2px 0 0 !important; }
.delfin-session-resume select { font-size: 12px; color: #475569;
    border-radius: 6px; }
.delfin-session-stage { flex: 1 1 0% !important; min-width: 0 !important; }
.delfin-session-elsewhere { font-size: 11px; color: #475569; padding: 4px 6px 0; }
.delfin-session-stopall { width: 100% !important; margin: 8px 0 0 !important;
    background: transparent !important; color: #b91c1c !important;
    border: 1px solid #fca5a5 !important; border-radius: 6px; font-size: 12px; }
.delfin-session-stopall.delfin-armed { background: #b91c1c !important;
    color: #ffffff !important; }
/* Draggable divide between the sidebar and the chat, mirroring the calc
   browser's .calc-splitter. The shell aligns items at flex-start (the
   sidebar keeps its own height); the divider alone stretches over the
   whole column, from the control row to the Details bar. */
.delfin-session-shell { align-items: flex-start; }
/* The gap belongs to the SPLITTER, equally on both sides, and not to the
   sidebar. It was the sidebar's `margin-right: 12px`, which put the whole
   gap on one side: 12px between column and bar, nothing between bar and
   chat, so the handle sat flush against the chat with a wide empty strip
   behind it. One margin here is symmetric by construction -- there is no
   second number that can drift away from the first. */
.delfin-splitter-host { align-self: stretch; display: flex;
    flex-direction: column;
    margin: 0 var(--delfin-splitter-gap, 10px); }
/* The length is the column's, in CSS. It was measured by a script from the
   shell's top to the Send row's bottom and re-measured only when the Send
   row or the window changed size: its top sat 10 px below the column's,
   and anything that moved the Send row without resizing it left the
   length stale. The column fits the window since the agent tab's height
   script, so the full column is no longer the full transcript. */
.delfin-session-splitter { width: 8px;
    flex: 1 1 auto; min-height: 160px;
    cursor: col-resize; touch-action: none;
    background: linear-gradient(to right, #d6d6d6, #f2f2f2, #d6d6d6);
    border-radius: 4px; z-index: 10; pointer-events: auto; }
.delfin-session-splitter:hover { background: linear-gradient(
    to right, #b0b0b0, #e0e0e0, #b0b0b0); }
/* The working-directory list (the box's suggestions). */
.delfin-path-suggest { gap: 0; max-height: 220px; overflow-y: auto !important;
    overflow-x: hidden !important; border: 1px solid #e5e7eb;
    border-radius: 6px; background: #ffffff; }
.delfin-path-suggest:empty { display: none; }
.delfin-path-option { width: 100% !important; height: 24px !important;
    flex: 0 0 24px !important; min-height: 24px;
    margin: 0 !important; padding: 0 8px !important; border: 0;
    background: transparent !important; text-align: left; font-size: 12px;
    line-height: 24px; color: #1f2937; white-space: nowrap; overflow: hidden;
    text-overflow: ellipsis; font-family: 'SF Mono', 'Consolas', monospace; }
.delfin-path-suggest { max-height: 300px; }
.delfin-path-option:hover, .delfin-path-option.delfin-path-active {
    background: #dbeafe !important; color: #0f172a; }
/* The folder browser under the box: quick access, path bar with "up"
   and "Open", the sub-folders of the folder it is in (click or the arrow
   keys select; double-click, Enter or a second tap goes in; Backspace or
   Alt+Up goes up) and what Start uses. */
.delfin-folder-quick-row { gap: 4px; flex-wrap: wrap; align-items: center; }
.delfin-folder-quick-label { font-size: 10px; color: #94a3b8; margin-right: 2px; }
.delfin-folder-quick { width: auto !important; max-width: 100%;
    height: 22px !important; padding: 0 8px !important; margin: 0 !important;
    border: 1px solid #e5e7eb; border-radius: 11px;
    background: #f8fafc !important; color: #334155; font-size: 11px;
    overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
.delfin-folder-quick:hover { background: #dbeafe !important; }
.delfin-folder-bar { gap: 2px; align-items: center; flex-wrap: wrap;
    border: 1px solid #e5e7eb; border-radius: 6px; padding: 2px 4px;
    background: #f8fafc; }
.delfin-folder-up { width: 24px !important; height: 22px !important;
    padding: 0 !important; margin: 0 4px 0 0 !important; border: 0;
    background: transparent !important; color: #334155; font-size: 13px; }
.delfin-folder-up:hover:not([disabled]) { background: #e2e8f0 !important; }
.delfin-folder-crumb { width: auto !important; height: 22px !important;
    padding: 0 4px !important; margin: 0 !important; border: 0;
    background: transparent !important; color: #1d4ed8; font-size: 12px;
    font-family: 'SF Mono', 'Consolas', monospace; }
.delfin-folder-crumb:hover { background: #e2e8f0 !important; }
.delfin-folder-sep { color: #94a3b8; font-size: 12px; }
.delfin-folder-list { gap: 0; max-height: 220px; overflow-y: auto !important;
    overflow-x: hidden !important; border: 1px solid #e5e7eb;
    border-radius: 6px; background: #ffffff; }
.delfin-folder-row { width: 100% !important; height: 24px !important;
    flex: 0 0 24px !important; margin: 0 !important; padding: 0 8px !important;
    border: 0; background: transparent !important; text-align: left;
    font-size: 12px; line-height: 24px; color: #1f2937; white-space: nowrap;
    overflow: hidden; text-overflow: ellipsis; user-select: none; }
.delfin-folder-row:hover { background: #f1f5f9 !important; }
.delfin-folder-row.delfin-folder-selected { background: #dbeafe !important;
    color: #0f172a; box-shadow: inset 3px 0 0 #2563eb; }
/* The folder one came up out of (up, a crumb): marked, and scrolled to. */
.delfin-folder-row.delfin-folder-reveal:not(.delfin-folder-selected) {
    box-shadow: inset 3px 0 0 #93c5fd; }
.delfin-folder-row:focus-visible, .delfin-folder-crumb:focus-visible,
.delfin-folder-up:focus-visible, .delfin-folder-quick:focus-visible {
    outline: 2px solid #93c5fd; outline-offset: -2px; }
.delfin-folder-empty { font-size: 11px; color: #6b7280; padding: 4px 8px; }
/* Why a folder could not be opened, where the person is looking: under
   the list (rows above it do not move); hidden while there is none. */
.delfin-folder-status { font-size: 11px; color: #b45309; line-height: 1.35;
    padding: 0 2px; }
.delfin-folder-status .widget-html-content,
.delfin-folder-target .widget-html-content { height: auto !important;
    line-height: 1.35; white-space: normal; }
/* What Start uses. */
.delfin-folder-target { flex: 1 1 auto !important; min-width: 0;
    font-size: 11px; color: #475569; overflow: hidden; }
.delfin-folder-target code { font-family: 'SF Mono', 'Consolas', monospace;
    font-size: 11px; color: #0f172a; white-space: nowrap; overflow: hidden;
    text-overflow: ellipsis; display: inline-block; max-width: 100%;
    vertical-align: bottom; }
/* Rename in place: the field takes the name's place and size. */
.delfin-session-rename { width: 100%; margin: 0; }
.delfin-session-rename-input { width: 100% !important; margin: 0 !important; }
.delfin-session-rename-input input { height: 22px !important; padding: 0 6px;
    font-size: 13px; font-weight: 500; color: #0f172a; border: 1px solid #93c5fd;
    border-radius: 5px; box-shadow: 0 0 0 2px rgba(147, 197, 253, 0.35);
    background: #ffffff; outline: none; }
.delfin-session-item { overflow: hidden; }
/* Suggestions above the message box (_COMPLETE_JS). */
.delfin-complete-pop { position: fixed; z-index: 10000; max-height: 260px;
    overflow-y: auto; background: #ffffff; border: 1px solid #e5e7eb;
    border-radius: 10px; box-shadow: 0 8px 24px rgba(15, 23, 42, 0.14);
    padding: 4px; font-family: 'SF Mono', 'Consolas', monospace; font-size: 12px; }
.delfin-complete-item { display: flex; justify-content: space-between; gap: 12px;
    padding: 4px 8px; border-radius: 6px; cursor: pointer; color: #1f2937; }
.delfin-complete-item:hover, .delfin-complete-active { background: #dbeafe; color: #0f172a; }
.delfin-complete-label { white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.delfin-complete-kind { color: #94a3b8; font-size: 11px; flex: 0 0 auto; }
/* "Newest" at the foot of the visible chat, also in a short chat. The
   button is the transcript's last child; sticky keeps it at the foot only
   once the chat scrolls, so in a new session it sat under the last
   message. margin-top:auto pushes it to the end of the (min 100 % high)
   column, the negative bottom margin into the 84 px foot reserve; with a
   working line it stays above that line (the sticky offset of the agent
   tab's own rule). */
.delfin-agent-chat-host > .delfin-agent-chat > .delfin-chat-jump {
    margin-top: auto !important; margin-bottom: -78px !important; }
.delfin-agent-chat-frame:has(> .delfin-agent-working-slot .delfin-agent-working)
    .delfin-agent-chat > .delfin-chat-jump { margin-bottom: 0 !important; }
/* A narrow window: the session list goes above the chat instead of beside
   it, a few rows high, and the chat keeps the full width -- beside a
   236 px column it was squeezed to a 50 px strip at phone width. There is
   nothing for the splitter to divide, so it is not shown. */
@media (max-width: 800px) {
    .delfin-session-shell { flex-direction: column !important;
        align-items: stretch !important; }
    .delfin-sessions { position: static; flex: 0 0 auto !important;
        width: 100% !important; }
    .delfin-session-list { max-height: 30vh; }
    .delfin-splitter-host { display: none !important; }
    .delfin-session-stage { flex: 0 0 auto !important; width: 100%; }
}
</style>"""

#: Drag the sessions column to a width. Runs once per shell (data-bound
#: guard) after the page is assembled, along every tab's init script in the
#: one keep_js() call from the dashboard. The widths it writes override the
#: 236px CSS default on the sidebar, so a drag sticks and a refresh keeps
#: the choice. Mirrors the calc browser's .calc-splitter handler.
#: Esc in a rename box cancels it, in the session list as in the running
#: list (live_tab binds the same key for its own view; bound once here so
#: the list does not depend on a service view having been opened).
#: Folders shown under the working-directory box at once (the list
#: scrolls; workspace_choices bounds what is read at _PICKER_MAX).
_SUGGEST_SHOWN = 40

#: Keys of the working-directory box (Tab, Up/Down, Enter opens the typed
#: folder, Ctrl+Enter starts, Esc) and the folder browser under it
#: (double-click read from its two presses, Up/Down/Home/End, Enter,
#: Backspace and Alt+Up; scroll and focus after a listing; list-box roles).
_PATH_KEYS_JS = """\
(function () {
    if (window.__delfinPathKeys) return;
    window.__delfinPathKeys = true;
    function opts(form) {
        return Array.prototype.slice.call(
            form.querySelectorAll('.delfin-path-suggest .delfin-path-option'));
    }
    function mark(list, i) {
        list.forEach(function (b, j) {
            b.classList.toggle('delfin-path-active', j === i);
            if (j === i && b.scrollIntoView) b.scrollIntoView({block: 'nearest'});
        });
    }
    // -- the folder browser of the form ------------------------------------
    // The kernel learns of a folder gone into through the form's hidden
    // field (ipywidgets buttons know only single clicks).
    function send(form, path) {
        var q = form && form.querySelector('.delfin-folder-open input');
        if (!q || !path) return false;
        q.value = JSON.stringify({path: path, at: Date.now()});
        q.dispatchEvent(new Event('input', {bubbles: true}));
        return true;
    }
    function rowsOf(form) {
        return Array.prototype.slice.call(
            form.querySelectorAll('.delfin-folder-list .delfin-folder-row'));
    }
    // After a navigation by keyboard the focus goes back into the list
    // (the rows it was on are gone).
    function keepFocus(form) { if (form) form.__delfinFolderFocus = Date.now(); }
    function openRow(e, b) {
        var form = b && b.closest('.delfin-session-form');
        if (send(form, b.getAttribute('title') || '')) e.preventDefault();
    }
    // Scroll the list, never the page, so that *row* is in view.
    function inView(list, row, centre) {
        var r = row.getBoundingClientRect(), l = list.getBoundingClientRect();
        if (centre) {
            list.scrollTop += (r.top - l.top) - (list.clientHeight - r.height) / 2;
        } else if (r.top < l.top) {
            list.scrollTop -= l.top - r.top;
        } else if (r.bottom > l.bottom) {
            list.scrollTop += r.bottom - l.bottom;
        }
    }
    // Roles for assistive technology: a list box of folder options.
    function decorate(list) {
        list.setAttribute('role', 'listbox');
        list.setAttribute('aria-label', 'Folders');
        rowsOf(list).forEach(function (r) {
            r.setAttribute('role', 'option');
            r.setAttribute('aria-selected',
                r.classList.contains('delfin-folder-selected') ? 'true' : 'false');
        });
    }
    // A new listing (the rows replaced) starts at its top, or, coming up
    // out of a folder, with that folder's row (delfin-folder-reveal) in
    // the middle; a selection (a class change) scrolls nothing. The rows
    // of a listing arrive one by one, the old ones leave after them: the
    // list settles once they are all in.
    function settle(list, form) {
        decorate(list);
        var reveal = list.querySelector('.delfin-folder-reveal');
        if (reveal) inView(list, reveal, true); else list.scrollTop = 0;
        var asked = form.__delfinFolderFocus;
        if (asked && Date.now() - asked < 4000) {
            var to = reveal || list.querySelector('.delfin-folder-row');
            if (to) to.focus({preventScroll: true});
        }
    }
    function settleSoon(list, form) {
        clearTimeout(list.__delfinFolderSettle);
        list.__delfinFolderSettle = setTimeout(function () { settle(list, form); }, 40);
    }
    // Bound per list element, when the form is first used: a re-render
    // brings a new element, which is bound on its first use in turn.
    function watch(form) {
        var list = form && form.querySelector('.delfin-folder-list');
        if (!list || list.__delfinFolderWatch) return;
        list.__delfinFolderWatch = true;
        decorate(list);
        new MutationObserver(function (changes) {
            var listing = changes.some(function (c) {
                return c.type === 'childList' && c.target === list; });
            if (listing) settleSoon(list, form); else decorate(list);
        }).observe(list, {childList: true, subtree: true,
                          attributes: true, attributeFilter: ['class']});
    }
    function formOf(e) {
        var t = e.target;
        return t && t.closest ? t.closest('.delfin-session-form') : null;
    }
    document.addEventListener('focusin', function (e) { watch(formOf(e)); }, true);
    document.addEventListener('mouseover', function (e) { watch(formOf(e)); }, true);
    // A double-click is read from its two presses, the way the
    // calculations browser reads one (two presses on one entry), not from
    // the browser's dblclick: whatever the first click changes on the page
    // before the second one (the suggestion list closing above the rows
    // was one) moves the rows under the pointer, and the second click and
    // its dblclick then land on another element. The first press remembers
    // its row; the second press of the double-click (the press count the
    // browser gives it, or, without one, a press close in time and place)
    // goes into THAT row wherever the pointer now is, and the click it
    // ends in is swallowed, so it selects nothing else.
    var press = {path: '', form: null, t: 0, x: 0, y: 0, swallow: 0, opened: 0};
    document.addEventListener('mousedown', function (e) {
        if (e.button != null && e.button !== 0) return;
        var form = formOf(e);
        press.swallow = 0;
        if (form) form.__delfinFolderFocus = 0;
        if (!form) { press.path = ''; return; }
        watch(form);
        var now = Date.now();
        var x = e.clientX || 0, y = e.clientY || 0;
        var second = press.path && press.form === form && now - press.t < 800
            && (e.detail >= 2 || (!e.detail && now - press.t < 500
                && Math.abs(x - press.x) <= 8 && Math.abs(y - press.y) <= 8));
        if (second) {
            var path = press.path;
            press.path = '';
            if (send(form, path)) {
                press.swallow = now + 1000;
                press.opened = now;
                e.preventDefault();
                e.stopPropagation();
            }
            return;
        }
        var row = e.target.closest('.delfin-folder-row');
        press.path = row ? (row.getAttribute('title') || '') : '';
        press.form = form;
        press.t = now;
        press.x = x;
        press.y = y;
    }, true);
    document.addEventListener('click', function (e) {
        if (!press.swallow) return;
        var live = press.swallow > Date.now();
        press.swallow = 0;
        if (live && formOf(e)) { e.preventDefault(); e.stopPropagation(); }
    }, true);
    // A dblclick that came without its two presses (a pen, an assistive
    // tool); after the presses went in, the same dblclick is not a second.
    document.addEventListener('dblclick', function (e) {
        var b = e.target && e.target.closest && e.target.closest('.delfin-folder-row');
        if (b && Date.now() - press.opened > 1000) openRow(e, b);
    }, true);
    // Keys in the browser, as in a file manager: Up/Down/Home/End move the
    // selection, Enter goes in, Backspace or Alt+Up goes up.
    function browserKeys(e, t) {
        var form = t.closest('.delfin-session-form');
        var inBrowser = form && t.closest('.delfin-folder-list, .delfin-folder-bar');
        if (!inBrowser) return false;
        watch(form);
        if (e.key === 'Backspace' || (e.key === 'ArrowUp' && e.altKey)) {
            var up = form.querySelector('.delfin-folder-up');
            e.preventDefault();
            if (up && !up.disabled) { keepFocus(form); up.click(); }
            return true;
        }
        var row = t.closest('.delfin-folder-row');
        if (!row) return false;
        if (e.key === 'Enter') { keepFocus(form); openRow(e, row); return true; }
        var rows = rowsOf(form), i = rows.indexOf(row), j = -1;
        if (e.key === 'ArrowDown') j = Math.min(rows.length - 1, i + 1);
        else if (e.key === 'ArrowUp') j = Math.max(0, i - 1);
        else if (e.key === 'Home') j = 0;
        else if (e.key === 'End') j = rows.length - 1;
        if (j < 0) return false;
        e.preventDefault();
        if (j !== i && rows[j]) {
            rows[j].focus({preventScroll: true});
            inView(rows[j].closest('.delfin-folder-list'), rows[j], false);
            rows[j].click();
        }
        return true;
    }
    document.addEventListener('keydown', function (e) {
        var t = e.target;
        if (t && t.closest && t.tagName !== 'INPUT' && browserKeys(e, t)) return;
        if (!t || !t.closest || t.tagName !== 'INPUT') return;
        var host = t.closest('.delfin-path-input');
        var form = host && t.closest('.delfin-session-form');
        if (!form) return;
        var list = opts(form);
        var at = list.findIndex(function (b) {
            return b.classList.contains('delfin-path-active'); });
        if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
            if (!list.length) return;
            e.preventDefault();
            at = e.key === 'ArrowDown' ? Math.min(list.length - 1, at + 1)
                                       : Math.max(0, at - 1);
            mark(list, at);
        } else if (e.key === 'Tab' && !e.shiftKey && list.length) {
            e.preventDefault();
            (list[at >= 0 ? at : 0]).click();
            setTimeout(function () { t.focus(); }, 0);
        } else if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) {
            // Ctrl+Enter (Cmd+Enter) starts, as it sends a form elsewhere.
            e.preventDefault();
            var start = form.querySelector('.delfin-session-start');
            // Let the typed value reach the kernel before Start reads it.
            if (start) setTimeout(function () { start.click(); }, 120);
        } else if (e.key === 'Enter') {
            // Enter opens the typed folder, as an explorer's address bar
            // does: the kernel shows it, or says why it cannot.
            e.preventDefault();
            if (at >= 0) { list[at].click(); setTimeout(function () { t.focus(); }, 0); return; }
            var q = form.querySelector('.delfin-folder-open input');
            // The path goes along: the box's own last update may still be
            // held back by the page (the kernel keeps the opened folder).
            if (q) {
                q.value = JSON.stringify({path: t.value, typed: true, at: Date.now()});
                q.dispatchEvent(new Event('input', {bubbles: true}));
            }
        } else if (e.key === 'Escape') {
            var cancel = form.querySelector('.delfin-session-cancel');
            if (cancel) { e.preventDefault(); cancel.click(); }
        }
    }, true);
    document.addEventListener('click', function (e) {
        var b = e.target && e.target.closest && e.target.closest('.delfin-path-option');
        var form = b && b.closest('.delfin-session-form');
        var input = form && form.querySelector('.delfin-path-input input');
        if (input) setTimeout(function () { input.focus(); }, 0);
    }, true);
})();
"""

#: Suggestions in the message box (delfin.dashboard.completion): for a
#: `!command` and for a word that starts like a path. The box sends what is
#: typed up to the caret to a hidden field; the kernel answers in a hidden
#: HTML; a popup above the box shows the answer. Tab takes the highlighted
#: (or first) suggestion, Up/Down move, Enter takes one only when one was
#: highlighted (otherwise it sends, as always), Esc closes. Keys are taken
#: on `window` in the capture phase, ahead of the box's own Enter-to-send.
_COMPLETE_JS = """\
(function () {
    if (window.__delfinComplete) return;
    window.__delfinComplete = true;
    var st = {seq: 0, items: [], start: 0, at: -1, ta: null, timer: null, pop: null, lastRaw: null};
    function pop() {
        if (!st.pop) {
            st.pop = document.createElement('div');
            st.pop.className = 'delfin-complete-pop';
            st.pop.style.display = 'none';
            document.body.appendChild(st.pop);
            st.pop.addEventListener('mousedown', function (e) {
                var row = e.target.closest('.delfin-complete-item');
                if (!row) return;
                e.preventDefault();
                take(parseInt(row.getAttribute('data-i'), 10));
            });
        }
        return st.pop;
    }
    function hide() { st.items = []; st.at = -1; if (st.pop) st.pop.style.display = 'none'; }
    function wanted(before) {
        var line = before.slice(before.lastIndexOf('\\n') + 1);
        if (before.indexOf('\\n') < 0 && line.charAt(0) === '!' && line.length > 1) return true;
        var word = line.split(/\\s/).pop();
        return /^(\\/|~\\/|~$|\\.\\/|\\.\\.\\/)/.test(word);
    }
    function ask(ta) {
        var before = ta.value.slice(0, ta.selectionStart);
        if (!wanted(before)) { hide(); return; }
        var q = document.querySelector('.delfin-complete-query input');
        if (!q) return;
        st.ta = ta;
        st.seq += 1;
        q.value = JSON.stringify({text: before, seq: st.seq});
        q.dispatchEvent(new Event('input', {bubbles: true}));
    }
    function render() {
        var p = pop();
        if (!st.items.length || !st.ta) { hide(); return; }
        var r = st.ta.getBoundingClientRect();
        p.innerHTML = '';
        st.items.forEach(function (it, i) {
            var row = document.createElement('div');
            row.className = 'delfin-complete-item' + (i === st.at ? ' delfin-complete-active' : '');
            row.setAttribute('data-i', String(i));
            var lab = document.createElement('span');
            lab.className = 'delfin-complete-label';
            lab.textContent = it.label;
            var kind = document.createElement('span');
            kind.className = 'delfin-complete-kind';
            kind.textContent = it.kind;
            row.appendChild(lab); row.appendChild(kind);
            p.appendChild(row);
        });
        p.style.left = Math.max(8, r.left) + 'px';
        p.style.width = Math.min(Math.max(320, r.width * 0.6), 640) + 'px';
        p.style.bottom = (window.innerHeight - r.top + 6) + 'px';
        p.style.display = 'block';
        var act = p.querySelector('.delfin-complete-active');
        if (act && act.scrollIntoView) act.scrollIntoView({block: 'nearest'});
    }
    function take(i) {
        var it = st.items[i], ta = st.ta;
        if (!it || !ta) return;
        var caret = ta.selectionStart;
        var v = ta.value.slice(0, st.start) + it.insert + ta.value.slice(caret);
        ta.value = v;
        var pos = st.start + it.insert.length;
        ta.setSelectionRange(pos, pos);
        ta.dispatchEvent(new Event('input', {bubbles: true}));
        ta.focus();
        hide();
        if (/\\/$/.test(it.insert)) ask(ta);   // a folder: go on into it
    }
    document.addEventListener('input', function (e) {
        var t = e.target;
        if (!t || t.tagName !== 'TEXTAREA' || !t.closest || !t.closest('.delfin-agent-input')) return;
        clearTimeout(st.timer);
        st.timer = setTimeout(function () { ask(t); }, 110);
    }, true);
    window.addEventListener('keydown', function (e) {
        if (!st.items.length || !st.ta || e.target !== st.ta) return;
        if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
            e.preventDefault(); e.stopImmediatePropagation();
            var n = st.items.length;
            st.at = e.key === 'ArrowDown' ? (st.at + 1) % n : (st.at <= 0 ? n - 1 : st.at - 1);
            render();
        } else if (e.key === 'Tab' && !e.shiftKey) {
            e.preventDefault(); e.stopImmediatePropagation();
            take(st.at >= 0 ? st.at : 0);
        } else if (e.key === 'Enter' && !e.shiftKey && st.at >= 0) {
            e.preventDefault(); e.stopImmediatePropagation();
            take(st.at);
        } else if (e.key === 'Escape') {
            e.preventDefault(); e.stopImmediatePropagation();
            hide();
        }
    }, true);
    document.addEventListener('focusout', function (e) {
        if (e.target === st.ta) setTimeout(hide, 150);
    }, true);
    // Only an answer that is new is shown. The popup itself changes the
    // page, so an observer that re-rendered on any change fed on its own
    // drawing and froze the page (measured 11.11.); mutations inside the
    // popup are ignored and the same answer is never shown twice.
    new MutationObserver(function (muts) {
        if (st.pop && muts.every(function (m) { return st.pop.contains(m.target); })) return;
        var el = document.querySelector('.delfin-complete-result [data-json]');
        if (!el) return;
        var raw = el.getAttribute('data-json');
        if (raw === st.lastRaw) return;
        st.lastRaw = raw;
        var data;
        try { data = JSON.parse(raw); } catch (_e) { return; }
        if (!data || data.seq !== st.seq) return;
        st.items = data.items || []; st.start = data.start || 0; st.at = -1;
        render();
    }).observe(document.documentElement, {childList: true, subtree: true, characterData: true});
})();
"""

#: "Open a saved session…": a search field with a list that pops over the
#: page, as a command palette does. The kernel filters the rows as the
#: field changes; this script places the list under the field (fixed: the
#: sidebar clips what overflows it), opens it on focus and typing, moves a
#: highlight with Up/Down, opens the highlighted (or first) row on Enter,
#: and closes on Esc, a click outside or a choice. Taken in the capture
#: phase on the field only.
_RESUME_KEYS_JS = """\
(function () {
    if (window.__delfinResumeKeys) return;
    window.__delfinResumeKeys = true;
    function combo(el) {
        if (!el || !el.closest) return null;
        var c = el.closest('.delfin-resume-combo');
        if (c) return c;
        var pop = el.closest('.delfin-resume-pop');
        return pop ? pop.__delfinCombo || null : null;
    }
    function popOf(c) {
        var pop = c.__delfinPop || c.querySelector('.delfin-resume-pop');
        if (pop) { c.__delfinPop = pop; pop.__delfinCombo = c; }
        return pop;
    }
    function field(c) { return c.querySelector('.delfin-session-resume input'); }
    function rows(c) {
        var pop = popOf(c);
        return pop ? Array.prototype.slice.call(pop.querySelectorAll('.delfin-resume-row')) : [];
    }
    function place(c) {
        var input = field(c), pop = popOf(c);
        if (!input || !pop) return;
        var r = input.getBoundingClientRect();
        var left = Math.max(8, r.left);
        pop.style.left = left + 'px';
        pop.style.top = (r.bottom + 4) + 'px';
        pop.style.width = Math.max(240, Math.min(Math.max(r.width, 380),
                                                 window.innerWidth - left - 12)) + 'px';
        pop.style.maxHeight = Math.max(140, Math.min(380, window.innerHeight - r.bottom - 16)) + 'px';
    }
    function open(c) {
        var pop = popOf(c);
        if (!pop) return;
        // Out of the tab panel, which clips even a fixed element.
        if (pop.parentNode !== document.body) document.body.appendChild(pop);
        c.classList.add('delfin-resume-open');
        pop.classList.add('delfin-resume-shown');
        place(c);
    }
    function close(c) {
        var pop = popOf(c);
        c.classList.remove('delfin-resume-open');
        if (pop) pop.classList.remove('delfin-resume-shown');
        rows(c).forEach(function (b) { b.classList.remove('delfin-resume-active'); });
    }
    function mark(list, i) {
        list.forEach(function (b, j) {
            b.classList.toggle('delfin-resume-active', j === i);
            if (j === i && b.scrollIntoView) b.scrollIntoView({block: 'nearest'});
        });
    }
    function inField(e) {
        var t = e.target, c = combo(t);
        return c && t.tagName === 'INPUT' && t === field(c) ? c : null;
    }
    document.addEventListener('focusin', function (e) { var c = inField(e); if (c) open(c); }, true);
    document.addEventListener('input', function (e) { var c = inField(e); if (c) open(c); }, true);
    document.addEventListener('keydown', function (e) {
        var c = inField(e);
        if (!c) return;
        var list = rows(c);
        var at = list.findIndex(function (b) { return b.classList.contains('delfin-resume-active'); });
        if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
            e.preventDefault(); e.stopPropagation();
            open(c);
            if (!list.length) return;
            var n = list.length;
            at = e.key === 'ArrowDown' ? (at + 1) % n : (at <= 0 ? n - 1 : at - 1);
            mark(list, at);
        } else if (e.key === 'Enter') {
            e.preventDefault(); e.stopPropagation();
            var t = e.target;
            // The rows follow what was typed through the kernel: give the
            // last keystroke's filter a moment before taking the first row.
            setTimeout(function () {
                var now = rows(c);
                var i = now.findIndex(function (b) { return b.classList.contains('delfin-resume-active'); });
                var pick = now[i >= 0 ? i : 0];
                if (!pick) return;
                close(c); t.blur(); pick.click();
            }, at >= 0 ? 0 : 160);
        } else if (e.key === 'Escape') {
            e.preventDefault(); e.stopPropagation();
            close(c); e.target.blur();
        } else if (e.key === 'Tab') {
            close(c);
        }
    }, true);
    document.addEventListener('mousedown', function (e) {
        document.querySelectorAll('.delfin-resume-combo.delfin-resume-open').forEach(function (c) {
            var pop = popOf(c);
            if (!c.contains(e.target) && !(pop && pop.contains(e.target))) close(c);
        });
    }, true);
    document.addEventListener('click', function (e) {
        var b = e.target && e.target.closest && e.target.closest('.delfin-resume-row');
        var c = combo(b);
        if (c) setTimeout(function () { close(c); }, 0);
    }, true);
    function replace() {
        document.querySelectorAll('.delfin-resume-combo.delfin-resume-open').forEach(place);
    }
    window.addEventListener('resize', replace);
    document.addEventListener('scroll', replace, true);
})();
"""

_RENAME_KEYS_JS = """\
(function () {
    if (window.__delfinRenameKeys) return;
    window.__delfinRenameKeys = true;
    document.addEventListener('keydown', function (e) {
        var t = e.target;
        if (!t || !t.closest || e.key !== 'Escape') return;
        var box = t.closest('.delfin-live-rename');
        var cancel = box && box.querySelector('.delfin-live-rename-cancel');
        if (cancel) { e.preventDefault(); e.stopPropagation(); cancel.click(); }
    }, true);
    function focusField(item) {
        var tries = 0;
        (function go() {
            var input = item && item.querySelector('.delfin-session-rename-input input');
            if (input && input.offsetParent) { input.focus(); input.select(); return; }
            if (tries++ < 20) setTimeout(go, 50);
        })();
    }
    document.addEventListener('dblclick', function (e) {
        var title = e.target && e.target.closest && e.target.closest('.delfin-session-title');
        var item = title && title.closest('.delfin-session-item');
        var pencil = item && item.querySelector('.delfin-session-rename-btn');
        if (pencil) { e.preventDefault(); pencil.click(); focusField(item); }
    }, true);
    document.addEventListener('click', function (e) {
        var pencil = e.target && e.target.closest && e.target.closest('.delfin-session-rename-btn');
        if (pencil) focusField(pencil.closest('.delfin-session-item'));
    }, true);
})();
"""

_SPLITTER_INIT_JS = """\
(function () {
    // The agent tab's DOM may not exist when this runs. ipywidgets Tab
    // renders the SELECTED child only, and the dashboard sends every
    // tab's init script once the page is assembled -- so if the agent tab
    // is not the one in front, querySelectorAll finds no shell, the loop
    // body never executes, and nothing is ever bound. That is why the
    // handle could not be dragged even after the width was made
    // overridable: the handler was never attached in the first place.
    //
    // Every other tab with a splitter retries (tab_literature: 40 tries;
    // tab_calculations_browser: 400). This one ran once. It now retries
    // AND keeps watching, because a session opened minutes later brings
    // its own shell, and a bounded retry that has already expired would
    // leave that one dead.
    function bindAll() {
        var shells = document.querySelectorAll('.delfin-session-shell');
        var bound = 0;
        for (var i = 0; i < shells.length; i++) {
            if (bind(shells[i])) bound += 1;
        }
        return bound;
    }
    function bind(shell) {
            var bound = false;
            if (!shell || shell.dataset.delfinSplitterBound) return false;
            var splitter = shell.querySelector('.delfin-session-splitter');
            var sidebar = shell.querySelector('.delfin-sessions');
            var host = shell.querySelector('.delfin-splitter-host');
            // Not marked until the parts are really there. Marking first
            // meant a shell seen half-built was written off for good.
            if (!splitter || !sidebar || !host) return false;
            shell.dataset.delfinSplitterBound = '1';
            var MIN = 170, MAX = 420;
            // Read and write the one custom property the stylesheet's
            // !important rule consumes. Writing sidebar.style.flex cannot
            // work against that rule, and writing it anyway is what made
            // the drag look dead on the real page while a DOM test that
            // models no cascade reported it working.
            function current() {
                var v = shell.style.getPropertyValue('--delfin-sessions-w');
                var n = parseFloat(v);
                return isNaN(n) ? 236 : n;
            }
            function apply(w) {
                w = Math.max(MIN, Math.min(MAX, Math.round(w)));
                if (Math.abs(w - current()) < 1) return;
                shell.style.setProperty('--delfin-sessions-w', w + 'px');
            }
            function onMove(e) {
                var box = host.parentElement.getBoundingClientRect();
                apply(e.clientX - box.left);
            }
            function onUp(e) {
                if (e && e.pointerId != null) {
                    try { splitter.releasePointerCapture(e.pointerId); }
                    catch (err) { /* already released */ }
                }
                document.removeEventListener('pointermove', onMove);
                document.removeEventListener('pointerup', onUp);
                document.removeEventListener('pointercancel', onUp);
            }
            splitter.addEventListener('pointerdown', function (e) {
                e.preventDefault();
                try { splitter.setPointerCapture(e.pointerId); }
                catch (err) { /* document listeners carry it */ }
                document.addEventListener('pointermove', onMove);
                document.addEventListener('pointerup', onUp);
                document.addEventListener('pointercancel', onUp);
            });
            bound = true;

            return bound;
    }

    // Try now, then keep trying: the tab may be rendered later, and a
    // session opened later brings a shell of its own. Bounded polling
    // first (fast, for the ordinary "tab not in front yet" case), then a
    // MutationObserver, which costs nothing while nothing changes and
    // catches a shell that appears long after the polling gave up.
    bindAll();
    var tries = 0;
    (function poll() {
        tries += 1;
        bindAll();
        if (tries < 60) setTimeout(poll, tries < 20 ? 100 : 500);
    })();
    try {
        var seen = new MutationObserver(function () { bindAll(); });
        seen.observe(document.body, {childList: true, subtree: true});
    } catch (err) { /* no observer: the polling above did what it could */ }
})();
"""

#: The row class for each dot; at most one is set at a time.
_DOT_CLASSES = {
    "needs": "delfin-session-needs",
    "busy": "delfin-session-busy",
    "unseen": "delfin-session-unseen",
}

#: The mark beside a session that runs on after its dashboard closes.
KEPT_PILL = ('<span class="delfin-kept-pill" title="Keep session is on: it keeps '
             'running after this dashboard closes">kept</span>')

#: The mark of a run nobody started by hand: a swarm, a schedule, a
#: headless start (a worktree checkout of one).
BACKGROUND_TAG = ('<span class="delfin-bg-tag" title="A background run: started by a '
                  'swarm, a schedule or headless, not in a window">background</span>')

#: Markup a title may open with that says nothing about the session.
_LABEL_STRIP = re.compile(r"^[\s>#*`\-=|)\]]+")

#: Only backticks and asterisks. NOT `_` or `~`: markdown uses them for
#: emphasis, and this domain uses them in names -- stripping `_` turned
#: the title "test_calc.py schlaegt fehl" into "testcalc.py", a file
#: that does not exist. An emphasis mark lost is cosmetic; a filename
#: altered is a wrong answer.
_LABEL_MARKS = re.compile(r"[`*]+")

#: How long a label may be before it is cut. Wide enough for a sentence
#: a person wrote, short enough that three of them fit the hint.
_LABEL_MAX = 40

def session_label(title: Any, session_id: Any = "") -> str:
    """A readable name for a session, from the text it opened with.

    Input: the stored ``title`` (the user's first message) and the
    session id. Output: a single line, at most ~40 characters plus an
    ellipsis, never empty.

    A title is a prompt, not a name. Of the 52 sessions on the machine
    this was written on, 38 were unusable as a label: multi-line,
    markdown headings, code fences, cut off mid-word. They are shown in
    the Resume dropdown and in the hint warning that another session
    already works in this repository -- so the control that exists to
    keep two sessions out of one checkout was unreadable exactly where
    it had to be read.

    Truncation alone does not help: the first 40 characters of a
    handover briefing are "# Übergabe: Sechs Arbeitszweige prüfen, z".
    The FIRST LINE, with its markup removed and cut on a word boundary,
    is a name. Falls back to a short form of the id, because a row with
    no label cannot be told from the row above it.
    """
    limit = int(_own("_LABEL_MAX", _LABEL_MAX))
    for raw in str(title or "").splitlines():
        line = _LABEL_MARKS.sub("", _LABEL_STRIP.sub("", raw)).strip()
        line = " ".join(line.split())
        if not line:
            continue
        if len(line) <= limit:
            return line
        # Cut on a word boundary: a label that ends mid-word reads as a
        # different word, and three of them in one sentence read as noise.
        cut = line[:limit].rsplit(" ", 1)[0].rstrip(" ,;:.")
        # ...unless that leaves almost nothing. A title that opens with a
        # long path ("Bau in tests/fixtures/user_project_workspace/ ein
        # kleines Modul ...") has no space inside the budget, and the
        # word boundary reduces it to "Bau in" -- which names no session.
        # Below half the budget the character cut says more.
        if len(cut) < limit // 2:
            cut = line[:limit].rstrip()
        return cut + "\u2026"
    sid = str(session_id or "").strip()
    return f"Session {sid[:8]}" if sid else "Untitled session"

def needs_you(state: dict) -> bool:
    """Whether a session is waiting for the user: an approval dialog, an
    open question, or a plan to accept. Never raises."""
    try:
        broker = state.get("_kit_confirm_broker")
        if broker is not None and getattr(broker, "_pending", None):
            return True
        ev = state.get("_ask_user_event")
        if ev is not None and not ev.is_set():
            return True
        return bool(state.get("_pending_plan_body"))
    except Exception:
        return False

def session_dot(*, busy: bool, needs: bool, unseen: bool) -> str:
    """The row class for one session: orange when it needs you, green while
    it works, grey when it finished while you were in another chat."""
    classes = _own("_DOT_CLASSES", _DOT_CLASSES)
    if needs:
        return classes["needs"]
    if busy:
        return classes["busy"]
    if unseen:
        return classes["unseen"]
    return ""

