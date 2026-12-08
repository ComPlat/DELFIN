"""The DELFIN Agent tab: sessions listed on the left, the open one on the right.

Each session is a whole agent tab (``tab_agent.create_tab``) with its own
engine, settings, chat and bug report. They run side by side and the list
shows one at a time. A session picks its working directory when it starts
(where delfin-voila was launched, by default), and the sessions that were
open come back when the dashboard starts again.

DELFIN.md and memory are files every session reads; the conversation is
each session's own.
"""

from __future__ import annotations

import html
import json
import logging
import os
import re
import threading
import time
import uuid
from pathlib import Path
from typing import Any, Callable, Optional

import ipywidgets as widgets

from delfin.dashboard import agent_window as _agent_window
from delfin.dashboard.widget_lifecycle import close_dropped, replace_children

_OPEN_SESSIONS_PATH = Path.home() / ".delfin" / "agent_open_sessions.json"
# Each open session is a full agent tab with its own engine and timers.
_MAX_OPEN = 8

#: Agent sessions a dashboard on a cluster login node may run (issue #640):
#: as many as the tab holds (the person, 11.11.: several sessions as
#: before), unless the user setting ``hpc.login_node_sessions`` names fewer:
#: the login node is shared; its sessions' tests and builds go to SLURM
#: either way (calc_policy.login_node_heavy), and further sessions run on a
#: compute node (``delfin-voila --job``, or a swarm).
LOGIN_NODE_SESSIONS = _MAX_OPEN


def login_node_sessions(settings: Optional[dict] = None) -> int:
    """The limit: ``hpc.login_node_sessions`` (1.._MAX_OPEN), else _MAX_OPEN."""
    if settings is None:
        try:
            from delfin.hpc_guard import _read_user_settings
            settings = _read_user_settings()
        except Exception:
            settings = {}
    hpc = settings.get("hpc") if isinstance(settings, dict) else None
    try:
        n = int((hpc or {}).get("login_node_sessions") or LOGIN_NODE_SESSIONS)
    except (TypeError, ValueError):
        n = LOGIN_NODE_SESSIONS
    return max(1, min(_MAX_OPEN, n))


def login_node_refusal(open_here: int, *, kind: Optional[str] = None,
                       on_host: Optional[int] = None,
                       limit: Optional[int] = None) -> str:
    """Why one more agent session may not open here, or "".

    ``open_here``: this dashboard's open sessions; ``on_host``: the open
    sessions presence knows on this host (other dashboards and terminals
    included; default: asked). Only a login node limits.
    """
    if kind is None:
        try:
            from delfin.agent.calc_policy import host_kind
            kind = host_kind()
        except Exception:
            return ""
    if kind != "login_node":
        return ""
    if on_host is None:
        try:
            import socket

            from delfin.agent import session_presence
            me = socket.gethostname().split(".")[0]
            on_host = sum(1 for r in session_presence.open_sessions()
                          if str(r.get("host") or "").split(".")[0] == me)
        except Exception:
            on_host = 0
    limit = login_node_sessions() if limit is None else int(limit)
    if max(int(open_here), int(on_host)) < limit:
        return ""
    return (f"A cluster login node runs {limit} agent session"
            f"{'' if limit == 1 else 's'} here (hpc.login_node_sessions; "
            "issue #640) and that many are open. More sessions run on a "
            "compute node: start the dashboard there with "
            "`delfin-voila --job` (your sessions come along), or a swarm. "
            "Not a shared login node? Set DELFIN_HOST_KIND=workstation "
            "(or hpc.host_kind in the settings).")
_REFRESH_S = 3.0

#: How long a kept session on its way back into a dashboard may be on
#: record nowhere (a hand-over between its claim and the service's list)
#: before its row reads as an ordinary one that does not run.
_HAND_OVER_SETTLE_S = 20.0
# Reading the saved sessions parses every session file, so the resume list
# is rebuilt on open/close and at this interval, not on every refresh.
_RESUME_REFRESH_S = 60.0
# How long the first click on "Stop all agents" waits for the second.
_STOP_ARM_S = 8.0
# How often, at most, a dashboard whose agent service went away tries to
# reach it again (on the refresh tick; no loop of its own).
_RECONNECT_S = 10.0

#: Ids of contexts whose splitter init script is already registered. The
#: dashboard builds the agent tab once, but a settings change can rebuild a
#: tab on the same context; without the guard the drag script would be
#: emitted twice into the one keep_js() payload.
_REGISTERED_INIT_JS = set()

#: The stop of every running refresh loop, keyed by ``id(ctx)`` of the
#: context whose session list started it. A list rebuilt on the same
#: context stops the previous loop; ``stop_refresh_loops`` stops them all.
_REFRESH_LOOPS: dict[int, Callable[[], None]] = {}
_REFRESH_LOOPS_LOCK = threading.Lock()


def stop_refresh_loops() -> int:
    """Stop every session list's refresh loop in this process.

    Output: how many loops were stopped. Each stop cancels the pending
    timer and waits for a tick already running to finish, so nothing a
    loop writes lands after this returns. Used at the end of a test, where
    a loop started by one test would otherwise keep writing presence
    records and the open-sessions file into the next test's redirected
    home; a dashboard kernel ends its loops by ending."""
    with _REFRESH_LOOPS_LOCK:
        stops = list(_REFRESH_LOOPS.values())
        _REFRESH_LOOPS.clear()
    for stop in stops:
        try:
            stop()
        except Exception:
            pass
    return len(stops)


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
    key = (id(ctx), hash(script))
    if key in _REGISTERED_INIT_JS:
        return
    _REGISTERED_INIT_JS.add(key)
    try:
        add(script)
    except Exception:
        _REGISTERED_INIT_JS.discard(key)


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
   keys select; double-click, Enter or "Open" goes in; Backspace or
   Alt+Up goes up), what Start uses and "Use this folder". */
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
.delfin-folder-go { width: auto !important; height: 22px !important;
    padding: 0 10px !important; margin: 0 0 0 auto !important;
    border: 1px solid #cbd5e1; border-radius: 4px;
    background: #ffffff !important; color: #1d4ed8; font-size: 11px; }
.delfin-folder-go:hover:not([disabled]) { background: #dbeafe !important; }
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
.delfin-folder-up:focus-visible, .delfin-folder-go:focus-visible,
.delfin-folder-use:focus-visible, .delfin-folder-quick:focus-visible {
    outline: 2px solid #93c5fd; outline-offset: -2px; }
.delfin-folder-empty { font-size: 11px; color: #6b7280; padding: 4px 8px; }
/* Why a folder could not be opened, where the person is looking: under
   the list (rows above it do not move); hidden while there is none. */
.delfin-folder-status { font-size: 11px; color: #b45309; line-height: 1.35;
    padding: 0 2px; }
.delfin-folder-status .widget-html-content,
.delfin-folder-target .widget-html-content { height: auto !important;
    line-height: 1.35; white-space: normal; }
/* What Start uses, and the action that makes it the folder shown. */
.delfin-folder-target-row { gap: 6px; align-items: center; }
.delfin-folder-target { flex: 1 1 auto !important; min-width: 0;
    font-size: 11px; color: #475569; overflow: hidden; }
.delfin-folder-target code { font-family: 'SF Mono', 'Consolas', monospace;
    font-size: 11px; color: #0f172a; white-space: nowrap; overflow: hidden;
    text-overflow: ellipsis; display: inline-block; max-width: 100%;
    vertical-align: bottom; }
.delfin-folder-use { flex: 0 0 auto !important; width: auto !important;
    height: 22px !important; padding: 0 8px !important; margin: 0 !important;
    border: 1px solid #cbd5e1; border-radius: 4px;
    background: #ffffff !important; color: #1d4ed8; font-size: 11px; }
.delfin-folder-use:hover:not([disabled]) { background: #dbeafe !important; }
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
    for raw in str(title or "").splitlines():
        line = _LABEL_MARKS.sub("", _LABEL_STRIP.sub("", raw)).strip()
        line = " ".join(line.split())
        if not line:
            continue
        if len(line) <= _LABEL_MAX:
            return line
        # Cut on a word boundary: a label that ends mid-word reads as a
        # different word, and three of them in one sentence read as noise.
        cut = line[:_LABEL_MAX].rsplit(" ", 1)[0].rstrip(" ,;:.")
        # ...unless that leaves almost nothing. A title that opens with a
        # long path ("Bau in tests/fixtures/user_project_workspace/ ein
        # kleines Modul ...") has no space inside the budget, and the
        # word boundary reduces it to "Bau in" -- which names no session.
        # Below half the budget the character cut says more.
        if len(cut) < _LABEL_MAX // 2:
            cut = line[:_LABEL_MAX].rstrip()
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
    if needs:
        return _DOT_CLASSES["needs"]
    if busy:
        return _DOT_CLASSES["busy"]
    if unseen:
        return _DOT_CLASSES["unseen"]
    return ""

def keep_session_refusal() -> str:
    """Why Keep session cannot be switched on here, or "". It needs the
    agent service, which a strict login-node policy refuses."""
    try:
        from delfin.hpc_guard import LoginNodeRefused, refuse_on_login_node
        refuse_on_login_node("the agent service")
    except LoginNodeRefused:
        return ("The agent service may not run on this login node, so a session "
                "cannot outlive this dashboard here. Keep the dashboard instead "
                "(Keep dashboard, top right), or run it as a job: "
                "delfin-voila --job.")
    except Exception:
        return ""
    return ""


#: What the Keep session switch says, by where the session runs and its
#: state. One switch, one meaning: on, the session runs on after this
#: dashboard closes; off, it ends with it (saved either way).
KEEP_TIPS = {
    ("kernel", True): ("Keep session is on: when this dashboard closes, this session "
                       "moves to the agent service and keeps running there; any "
                       "dashboard, the terminal (delfin-agent tui) and the phone can "
                       "open it. Click to let it end with this dashboard."),
    ("kernel", False): ("Keep session is off: this session ends when this dashboard "
                        "closes (it stays saved; resume it from the list). Click to "
                        "keep it running after the dashboard closes."),
    ("service", True): ("Keep session is on: this session runs in the agent service "
                        "and keeps running after this dashboard closes. Click to let "
                        "it end with the windows that have it open."),
    ("service", False): ("Keep session is off: this session ends (saved) when the last "
                         "window that has it open closes -- this dashboard included. "
                         "Click to keep it running."),
    # Runs in this dashboard's kernel, held by the agent service: every
    # dashboard, the terminal and the phone have it open alike.
    ("hosted", True): ("Keep session is on: this session keeps running after every "
                       "window closes -- when this dashboard closes it goes on in the "
                       "agent service. Click to let it end with its last window."),
    ("hosted", False): ("Keep session is off: this session ends (saved) when its last "
                        "window closes -- this dashboard, another dashboard or the "
                        "terminal that has it open. Click to keep it running."),
}


def keep_settings() -> dict:
    """The start settings a kept session is resumed with in the agent
    service: the agent tab's saved choices, without Dashboard mode (it
    works on this page's tabs, which the service does not have)."""
    out = dict(dashboard_session_settings() or {})
    out.pop("_bypass", None)
    if str(out.get("mode") or "") == "dashboard":
        out.pop("mode", None)
    return out


def _give_emergency_stop() -> None:
    """Give the emergency stop from a process of its own.

    The kernel this runs in ends with the stop within seconds; the stop's
    direct end of the other kernels on this machine must not end with it.
    """
    import subprocess
    import sys

    subprocess.Popen(
        [sys.executable, "-m", "delfin.agent.cli", "stop-all", "--yes",
         "--reason", "dashboard button"],
        stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL, start_new_session=True)


class _SessionContext:
    """The dashboard context as one session sees it.

    Everything is the shared context except what belongs to the session: its
    working directory and the conversation it opens with, its engine and
    state (the shared ones are set to the session on screen, for the
    Activity tab), its status chip, and whether it adds page scripts (the
    first session does; the others' scripts are the same ones).
    """

    OWN = frozenset({
        "agent_workspace", "initial_session_id", "sessions_managed",
        "session_open_elsewhere", "agent_engine", "agent_state",
        "agent_status_html", "add_init_js", "presence_key",
    })

    def __init__(self, base: Any, **own: Any) -> None:
        object.__setattr__(self, "_base", base)
        object.__setattr__(self, "_own", dict(own))

    def __getattr__(self, name: str) -> Any:
        own = object.__getattribute__(self, "_own")
        if name in own:
            return own[name]
        return getattr(object.__getattribute__(self, "_base"), name)

    def __setattr__(self, name: str, value: Any) -> None:
        if name in self.OWN:
            object.__getattribute__(self, "_own")[name] = value
        else:
            setattr(object.__getattribute__(self, "_base"), name, value)


# ---------------------------------------------------------------------------
# What is remembered
# ---------------------------------------------------------------------------

def load_open_sessions() -> list[dict]:
    """The sessions that were open: ``[{"session_id", "workspace"}]``."""
    try:
        data = json.loads(_OPEN_SESSIONS_PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    rows = data.get("sessions") if isinstance(data, dict) else None
    out: list[dict] = []
    here = _host()
    for row in rows or []:
        if not (isinstance(row, dict) and str(row.get("session_id") or "").strip()):
            continue
        # The home directory is shared by every login node. A session left
        # open on node A must not be reopened by a dashboard on node B --
        # two views would save over one conversation. Rows from before the
        # field carry no host and are restored as before.
        host = str(row.get("host") or "")
        if host and host != here:
            continue
        item = {"session_id": str(row["session_id"]).strip(),
                "workspace": str(row.get("workspace") or "")}
        if row.get("live"):
            # Ran in the agent service: reopened as a view on it.
            item["live"] = True
        if row.get("front"):
            # The one on screen when the dashboard closed: in front again.
            item["front"] = True
        out.append(item)
    return out[:_MAX_OPEN]


def _host() -> str:
    try:
        import socket
        return socket.gethostname()
    except Exception:
        return ""


def save_open_sessions(rows: list[dict]) -> None:
    """Remember which sessions are open, whole and with this host's name.

    Never raises. Written atomically: a torn write of this file is the
    whole list of open sessions gone on the next start.

    The file the next start reads back is this one, so a store this
    process could not read is not simply replaced: the damaged file is
    moved aside (its bytes kept for the person to look at) and the
    message names where it went.
    """
    try:
        from delfin.agent import state_file
        from delfin.agent.state_paths import ensure_dir, write_text_atomic
        ensure_dir(_OPEN_SESSIONS_PATH.parent)
        _ignore, moved = state_file.read_json_for_write(_OPEN_SESSIONS_PATH)
        if moved:
            logging.getLogger(__name__).warning(
                "%s could not be read and was moved to %s; the list of "
                "open sessions starts over, and what it held is in the "
                "file kept aside", _OPEN_SESSIONS_PATH.name, moved.name)
        here = _host()
        stamped = [{**row, "host": row.get("host") or here}
                   for row in rows if isinstance(row, dict)]
        write_text_atomic(_OPEN_SESSIONS_PATH,
                          json.dumps({"sessions": stamped}, indent=2) + "\n")
    except Exception:
        pass


def _saved_session(session_id: str) -> Optional[dict]:
    try:
        from delfin.agent.session_store import load_session
        return load_session(session_id)
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Where a session works
# ---------------------------------------------------------------------------

def default_workspace(ctx: Any) -> str:
    """Where a new session works unless told otherwise.

    The directory delfin-voila was started in, by the rule the agent tab
    applies to it (inside a DELFIN tree, that tree), and the agent workspace
    when that is the home directory or above it.
    """
    from delfin.dashboard.tab_agent import _agent_workspace_from_launch
    repo = getattr(ctx, "repo_dir", None) or Path.cwd()
    workspace = str(_agent_workspace_from_launch(
        os.environ.get("DELFIN_LAUNCH_CWD", ""), repo))
    try:
        from delfin.agent.api_client import _is_forbidden_workspace_root
        agent_dir = getattr(ctx, "agent_dir", None)
        if agent_dir and _is_forbidden_workspace_root(workspace):
            return str(agent_dir)
    except Exception:
        pass
    return workspace


_PICKER_MAX = 200


def _known_dirs(ctx: Any) -> list[str]:
    """DELFIN's own directories the dashboard names: the default, the
    agent workspace, the calculations and the DELFIN checkout."""
    out: list[str] = []
    for d in (default_workspace(ctx), getattr(ctx, "agent_dir", None),
              getattr(ctx, "calc_dir", None), getattr(ctx, "repo_dir", None)):
        text = str(d or "").strip()
        if text and text not in out:
            out.append(text)
    return out


def working_boundary(ctx: Any):
    """Where a session of this person may work: one rule for the folder
    browser, the Tab completion and the Start button
    (delfin.dashboard.folder_browser.Boundary)."""
    from delfin.dashboard.folder_browser import Boundary
    return Boundary(known=_known_dirs(ctx))


def workspace_choices(ctx: Any, typed: str = "") -> list[str]:
    """Directories offered for a new session.

    First the four the dashboard knows -- the default, the agent workspace,
    the calculations and the DELFIN checkout -- then the folders a person
    can pick the way an editor's open dialog lets them: with nothing typed,
    the folders in the home directory; with a path typed, the folders in
    it (when it ends with a slash or is a directory) or those of its parent
    that start with what was typed. Hidden folders only when the typed
    name starts with a dot. Asked on every keystroke, so bounded and
    never raising.

    A directory inside a session worktree that is held -- see
    ``_worktree_hold_reason`` -- is NOT offered: starting there nests a
    worktree-of-a-worktree. A worktree whose session is gone stays offered.
    When the typed path is a held tree, ``_suggest_worktree`` says why it
    is missing from the list.

    Cost: the presence directory is read at most once per call, and the
    decision is made once per sidecar -- the subfolders of one worktree all
    find the same record (measured before: 199 presence reads for 200
    entries, 200 ms per keystroke).

    A folder outside ``working_boundary`` -- another account's home, the
    directory of the homes, another person's folder in people mode -- is
    never offered.
    """
    rows: list = []
    decided: dict = {}
    try:
        boundary = working_boundary(ctx)
    except Exception:
        return []

    def _offer(text: str) -> bool:
        text = str(text or "").strip()
        if not text or not boundary.allows(text):
            return False
        try:
            side = read_worktree_sidecar(text)
        except Exception:
            return True
        if side is None:
            return True
        key = str(side.get("path") or text)
        if key not in decided:
            if not rows:
                rows.append(_open_session_rows())
            try:
                decided[key] = not _worktree_hold_reason(
                    key, side, sessions=rows[0])
            except Exception:
                decided[key] = True
        return decided[key]

    out: list[str] = []
    for text in _known_dirs(ctx):
        if _offer(text) and text not in out:
            out.append(text)
    for text in _folders_like(typed):
        if _offer(text) and text not in out:
            out.append(text)
        if len(out) >= _PICKER_MAX:
            break
    return out


def _folders_like(typed: str) -> list[str]:
    """The folders an editor's open dialog would show for ``typed``."""
    try:
        raw = str(typed or "").strip()
        if not raw:
            base, prefix = Path.home(), ""
        else:
            head, _sep, tail = raw.rpartition("/")
            cand = Path(raw).expanduser()
            # A trailing "." is a prefix for hidden folders, not the
            # directory itself (Path would fold it away).
            if raw.endswith("/") or (tail != "." and cand.is_dir()):
                base, prefix = cand, ""
            else:
                base, prefix = Path(head or "/").expanduser(), tail
        if not base.is_dir():
            return []
        shown = []
        for entry in sorted(base.iterdir(), key=lambda e: e.name.lower()):
            name = entry.name
            if not name.startswith(prefix):
                continue
            if name.startswith(".") and not prefix.startswith("."):
                continue
            try:
                if not entry.is_dir():
                    continue
            except OSError:
                continue
            shown.append(str(entry))
            if len(shown) >= _PICKER_MAX:
                break
        return shown
    except Exception:
        return []


#: The sidecar a session worktree carries (delfin.agent.session_worktree,
#: which makes the tree; read below by read_worktree_sidecar).
from delfin.agent.session_worktree import (
    WORKTREE_SIDECAR as _WORKTREE_SIDECAR,  # noqa: E402
)


def _write_worktree_sidecar(info) -> None:
    """Record repo, branch and owner for a session worktree. Never raises.
    (delfin.agent.session_worktree.write_worktree_sidecar.)"""
    from delfin.agent import session_worktree as _sw
    _sw.write_worktree_sidecar(info)


def session_worktree(workspace: str) -> str:
    """A fresh worktree of the repository ``workspace`` is in, on a branch of
    its own, for a session that must not share a checkout with another.

    ``delfin.agent.session_worktree.create`` -- the service's
    ``session.create`` with ``worktree`` makes the same tree. Returns the
    path at the same place inside the worktree as ``workspace`` is inside
    the repository. Raises ValueError outside a repository.
    """
    from delfin.agent import session_worktree as _sw
    return _sw.create(workspace)[0]


#: The start form's label for the box inside a repository, where an own
#: worktree costs nothing else. In a plain folder the label says what the
#: start does there (a local project) -- OWN_WORKTREE_PLAIN_LABEL below.
OWN_WORKTREE_LABEL_IN_REPO = "Own worktree"
OWN_WORKTREE_PLAIN_LABEL = ("Own worktree (makes this folder a local project)")


def plain_workspace(workspace: str) -> bool:
    """Whether ``workspace`` is a directory outside any git repository
    (the case the own-worktree offer needs consent in)."""
    try:
        from delfin.agent import session_presence as _presence
        return bool(workspace) and not bool(
            _presence.repository_of(workspace)["root"])
    except Exception:
        return False


def start_session_worktree(workspace: str, *, ask=None) -> dict:
    """A session worktree in a PLAIN folder: consent first, then the
    engine's ``session_worktree.start``.

    ``ask`` receives the consent question and returns True to proceed;
    None (nobody to ask) is a no. The folder is not touched before a yes;
    a refusal (home, system paths, inside another repository) raises
    ValueError with the reason. Inside a repository no consent is needed:
    the worktree costs nothing there, and ``session_worktree`` above
    applies.
    """
    from delfin.agent import session_worktree as _sw

    ws = str(Path(str(workspace).strip() or ".").expanduser())
    if not plain_workspace(ws):
        # A repository already: the plain consent path does not apply.
        return {"path": session_worktree(ws)}
    from delfin.agent import local_project as _lp
    if not (callable(ask) and ask(_lp.consent_question(_lp.plan(ws)))):
        raise PermissionError("no consent: the folder was not changed")
    try:
        made = _sw.start(ws, init_project=True)
    except _sw.NeedsLocalProject as exc:          # pragma: no cover
        raise PermissionError(exc.question) from None
    except Exception as exc:
        raise ValueError(str(exc)) from None
    # The folder is a repository now: the presence layer's git cache still
    # says plain for it (a TTL cache), which would send the next start back
    # through the consent path.
    try:
        from delfin.agent import session_presence as _presence
        _presence._git_cache.pop(ws, None)
        _presence._git_cache.pop(str(Path(ws).resolve()), None)
    except Exception:
        pass
    return made


def merge_session_worktree(workspace: str) -> dict:
    """Merge the session worktree ``workspace`` is in back into its main
    checkout: the engine's ``session_worktree.merge``. Returns
    ``{"status": "ok"|"conflict"|"error", "files", "message", "target"}``;
    a conflict is reported, the main checkout is left as it was."""
    from delfin.agent import session_worktree as _sw
    return _sw.merge(workspace)


def read_worktree_sidecar(workspace) -> dict | None:
    """The sidecar for the session worktree ``workspace`` is in, or None.

    ``workspace`` may be a directory inside the worktree rather than its
    root -- session_worktree returns the path at the same place inside the
    tree as the original workspace was inside the repository -- so the
    search walks upwards. It stops at the first sidecar found: a worktree
    nested inside another would otherwise be released by its parent's
    record.
    """
    import json
    try:
        here = Path(workspace).expanduser().resolve()
    except Exception:
        return None
    for candidate in (here, *here.parents):
        side = candidate / _WORKTREE_SIDECAR
        try:
            if side.is_file():
                data = json.loads(side.read_text(encoding="utf-8"))
                return data if isinstance(data, dict) else None
        except (OSError, ValueError):
            return None
    return None


#: How many trees one sweep may remove. A pass that walks a whole
#: worktrees directory after a crash should not turn into an unbounded
#: amount of git work at startup; what is left over is picked up by the
#: next one.
_SWEEP_LIMIT = 12


def _sweep_candidates(worktrees_dir) -> list[dict]:
    """Sidecars under ``worktrees_dir`` that THIS host wrote, newest last.

    Only our own host: the sidecar records a pid, and a pid written on
    another login node names nothing here, so a tree belonging to one
    cannot be judged from this side. Each host reclaims its own.
    """
    import socket
    here = (socket.gethostname() or "").strip()
    out: list[dict] = []
    try:
        entries = sorted(Path(worktrees_dir).iterdir())
    except OSError:
        return out
    for tree in entries:
        if not tree.is_dir():
            continue
        side = read_worktree_sidecar(tree)
        if not side:
            continue
        if str(side.get("host") or "").strip() != here:
            continue
        out.append(side)
    return out


def _worktree_is_orphaned(side: dict, *, saved_workspaces=()) -> str:
    """"" if the tree in ``side`` may be reclaimed, else why it may not.

    Three questions this function owns, and it answers none that
    ``exit_worktree`` already answers -- uncommitted changes and running
    background jobs are its decision, asked afterwards by the caller, so
    there is one answer to "is this tree spare" rather than two.

      * is its owning process still alive on this host
      * is a live session working in it
      * would a saved session be reopened into it

    The third matters because a reopened session reuses its tree: the
    session list remembers the workspace, so removing it would turn a
    resume into a session that starts somewhere else without saying so.
    """
    import socket
    tree = str(side.get("path") or "")
    if not tree:
        return "the record names no path"
    here = (socket.gethostname() or "").strip()
    if str(side.get("host") or "").strip() != here:
        return "it belongs to another host"
    owner = _worktree_owner_alive(side)
    if owner is None:
        return f"its owning process ({side.get('pid')}) may still be running"
    if owner:
        return f"its owning process ({side.get('pid')}) is still running"
    holder = _live_session_in(tree)
    if holder:
        return f"a live session is working in it ({holder})"
    try:
        root = Path(tree).resolve()
    except Exception:
        return "its path cannot be resolved"
    for ws in saved_workspaces:
        try:
            candidate = Path(str(ws)).expanduser().resolve()
        except Exception:
            continue
        if candidate == root or root in candidate.parents:
            return "a saved session would be reopened into it"
    return ""


def _saved_session_workspaces() -> list[str]:
    """Workspaces of the sessions that can still be resumed."""
    try:
        from delfin.agent import session_store as _store
        return [str(row.get("workspace") or "")
                for row in (_store.list_sessions() or ())
                if row.get("workspace")]
    except Exception:
        return []


def reclaim_orphaned_worktrees(workspace, *, limit: int = _SWEEP_LIMIT) -> dict:
    """Remove session worktrees nobody is in. Returns a short report.

    ``{"released": [paths], "kept": {path: why}}``. Never raises: this
    runs while a dashboard is starting, and a directory that could not be
    tidied must not stop a session from opening.

    A session that crashes -- a killed kernel, a lost node -- never
    reaches close_session, so its tree and its session/<hex> branch stay.
    Nothing collected them: measured on this installation before the
    sidecar existed, there was no record to collect them BY.

    Five conditions, and a tree is removed only when all five hold: it
    carries a sidecar this host wrote, its owning process is gone, no live
    session is working in it, no saved session would be reopened into it,
    and -- asked by exit_worktree, not here -- it has no uncommitted
    changes and no background jobs running inside it.

    Deliberately NOT a general cleaner. It touches only directories whose
    sidecar says DELFIN created them for a session on this host, so a
    worktree a person made by hand, and anything else that happens to sit
    in that directory, is not its business.
    """
    report: dict = {"released": [], "kept": {}}
    try:
        from delfin.agent import session_presence as _presence
        repo = _presence.repository_of(str(workspace or ""))
        root = repo.get("root") or ""
        if not root:
            return report
        worktrees_dir = Path(root) / ".delfin" / "worktrees"
        if not worktrees_dir.is_dir():
            return report
        saved = _saved_session_workspaces()
        for side in _sweep_candidates(worktrees_dir)[:max(0, int(limit))]:
            tree = str(side.get("path") or "")
            why = _worktree_is_orphaned(side, saved_workspaces=saved)
            if why:
                report["kept"][tree] = why
                continue
            out = release_session_worktree(tree)
            if out.get("released"):
                report["released"].append(tree)
            else:
                report["kept"][tree] = out.get("kept") or "git kept it"
        # Administrative entries for trees whose directories are gone.
        if report["released"]:
            try:
                from delfin.agent import worktree as _wt
                _wt._run_git(Path(root), "worktree", "prune")
            except Exception:
                pass
    except Exception:
        return report
    return report


def _worktree_owner_alive(side: dict):
    """Whether the process that made the worktree in ``side`` still runs.

    True / False, or None when it cannot be asked. ``proc_identity.alive``
    with the recorded pid, start time and host: a pid written on another
    host is None (it names nothing here), and a pid whose start time
    differs is a later process, so False. A sidecar written before the
    start time was recorded degrades to the plain pid check.
    """
    from delfin.agent import proc_identity as _proc_identity
    try:
        return _proc_identity.alive(
            int(side.get("pid") or 0), str(side.get("proc_start") or ""),
            str(side.get("host") or "").strip())
    except (TypeError, ValueError):
        return False


def _open_session_rows() -> list:
    """session_presence's open sessions, or [] when they cannot be read."""
    try:
        from delfin.agent import session_presence as _presence
        return list(_presence.open_sessions() or ())
    except Exception:
        return []


def _worktree_hold_reason(workspace, side: dict | None = None, *,
                          sessions=None) -> str:
    """Why the session worktree ``workspace`` is in may not be started in,
    or "" when it may (or when ``workspace`` is not in a session worktree).

    Two holders: a live session working in the tree (session_presence),
    and the process that made it, still running on this host. The second
    covers a live session whose presence record went stale. An owner on
    another host cannot be asked and does not hide the tree; a live session
    there is found by the first check, which trusts other hosts' records.

    ``sessions`` is a prefetched ``open_sessions()`` list so a caller that
    asks about many paths reads the presence directory once.
    """
    if side is None:
        side = read_worktree_sidecar(workspace)
    if side is None:
        return ""
    tree = str(side.get("path") or workspace)
    # inside=True: session_worktree hands a session the path at the same
    # place inside the tree as its workspace was inside the repository, so
    # a session working in tree/sub holds the tree.
    holder = _live_session_in(tree, rows=sessions, inside=True)
    if holder:
        return f"a live session is working in it ({holder})"
    if _worktree_owner_alive(side) is True:
        return ("the dashboard process that created it is still running "
                f"(pid {side.get('pid')})")
    return ""


def _live_session_in(workspace, rows=None, *, inside: bool = False) -> str:
    """A label for the live session whose workspace is ``workspace``, or "".

    ``inside=True`` also counts a session whose workspace lies below
    ``workspace``. ``rows`` is a prefetched ``open_sessions()`` list.

    Liveness is session_presence's answer, not a second one: its records
    carry pid and host and its reader already drops the stale ones. A
    record from another host is trusted as live -- a pid from another login
    node names nothing here, so it cannot be checked and must not be
    assumed dead.
    """
    try:
        here = Path(workspace).expanduser().resolve()
    except Exception:
        return ""
    if rows is None:
        rows = _open_session_rows()
    for row in rows or ():
        try:
            ws = Path(str(row.get("workspace") or "")).resolve()
            if ws != here and not (inside and here in ws.parents):
                continue
        except Exception:
            continue
        title = str(row.get("title") or "").strip()
        key = str(row.get("key") or "").strip()
        host = str(row.get("host") or "").strip()
        label = title or key or "unnamed"
        return f"{label} on {host}" if host else label
    return ""


def session_worktree_state(workspace, *, hold_fn=None) -> dict:
    """Classify a directory as a session worktree: its holding state.

    Returns ``{"is_worktree": bool, "holder": str, "why": str,
    "releasable": bool}``.

      - ``is_worktree`` — the path carries a ``.delfin/session_worktree.json``
        sidecar, so it is a session worktree on disk (or a session is started
        inside one).
      - ``holder`` — the label of a LIVE session working in it; empty when no
        live session is in it (its owning session has gone, or the path is
        not a worktree at all).
      - ``why`` — ``_worktree_hold_reason``: why the picker does not offer
        it, "" when it does. Set also when no session holds it but the
        process that created it still runs, so the start form can say why
        the entry is missing.
      - ``releasable`` — a worktree spare enough to hand back: it is a
        session worktree and ``_worktree_is_orphaned`` says it may be
        reclaimed (owning process dead on this host, no live session, no
        saved session that would reopen it). Releasing never deletes a
        checkout; that decision is ``exit_worktree``'s. A worktree whose
        owning process is still alive is never releasable, even when its
        session has left the presence file.

    ``hold_fn`` is the liveness probe (default module ``_live_session_in``).
    It is injectable so the picker -- and tests -- can drive the held/gone
    decision without touching the presence files. Never raises: a directory
    that cannot be classified is simply "not a worktree".
    """
    if hold_fn is None:
        hold_fn = _live_session_in
    side = read_worktree_sidecar(workspace)
    is_worktree = side is not None
    holder = ""
    why = ""
    releasable = False
    if is_worktree:
        try:
            holder = str(hold_fn(workspace) or "")
        except Exception:
            holder = ""
        try:
            why = (f"a live session is working in it ({holder})" if holder
                   else _worktree_hold_reason(workspace, side))
        except Exception:
            why = ""
        # Releasing must agree with the orphan check: an alive owning process
        # is not releasable even when the session has gone from the presence
        # file, and a worktree a SAVED session would reopen is not releasable
        # either (the same saved-workspaces the reclaim sweep passes, so the
        # spare answer never disagrees with the release path). ``_worktree_is_
        # orphaned`` owns all of this.
        try:
            releasable = (_worktree_is_orphaned(
                side, saved_workspaces=_saved_session_workspaces()) == "")
        except Exception:
            releasable = False
    return {
        "is_worktree": is_worktree,
        "holder": holder,
        "why": why,
        "releasable": releasable,
    }


def release_session_worktree(workspace) -> dict:
    """Release the session worktree ``workspace`` is in, if it is spare.

    Returns ``{"released": bool, "kept": str}`` -- ``kept`` says why, and
    is empty when there was nothing to release.

    The decision is ``worktree.exit_worktree(keep_if_changed=True)``, which
    already keeps a tree that has changes and one that background jobs are
    still running inside. That is the whole rule and it is not restated
    here: a second copy of "is this tree spare" would be a second answer
    that can disagree with the one the subagent teardown path uses.

    Never raises: closing a session must not fail because a directory
    could not be tidied.
    """
    from delfin.agent import worktree as _wt
    side = read_worktree_sidecar(workspace)
    if not side:
        return {"released": False, "kept": ""}
    try:
        info = _wt.WorktreeInfo(
            repo_dir=Path(side["repo_dir"]),
            path=Path(side["path"]),
            branch=str(side.get("branch") or ""),
            base_ref=str(side.get("base_ref") or ""),
            created_at=float(side.get("created_at") or 0.0),
        )
    except (KeyError, TypeError, ValueError):
        return {"released": False, "kept": "the worktree record is unreadable"}
    try:
        done = _wt.exit_worktree(info, keep_if_changed=True)
    except Exception as exc:
        return {"released": False, "kept": f"git refused the teardown: {exc}"}
    if done.held_by_jobs:
        return {"released": False,
                "kept": "background jobs are still running in it"}
    if done.had_changes:
        return {"released": False, "kept": "it has uncommitted changes"}
    return {"released": bool(done.cleaned_up), "kept": ""}


def _short_path(path: str) -> str:
    home = str(Path.home())
    return "~" + path[len(home):] if path.startswith(home) else path


def _display_path(path: str, limit: int = 34) -> str:
    """A working directory short enough for one line of the list: the home
    directory as ~, and a long path as its last two parts."""
    text = _short_path(path)
    if len(text) <= limit:
        return text
    parts = Path(text).parts
    return "…/" + "/".join(parts[-2:]) if len(parts) > 2 else text


# A message another session left arrives through the input box like a typed
# one. It is not the user's words: it must not name the session (the title
# then wrapped itself into every later message: "[Message from the session
# "[Message from ..." -- driven 2026-09-16), and it must not pin its language.
_DELIVERED_PREFIX = "[Message from the session"


def is_delivered_message(text: str) -> bool:
    return str(text or "").lstrip().startswith(_DELIVERED_PREFIX)


def _session_title(state: dict, session_id: str = "") -> str:
    """The name in the list: the one the person gave it, else the start of
    its first message. A chosen name lives in ``_messenger_titles`` -- the
    map the agent tab's own save writes as the saved session's title, so
    it survives a reload and shows in Resume."""
    chosen = (state.get("_messenger_titles") or {}).get(session_id) \
        if session_id else ""
    if chosen:
        return str(chosen)
    for message in state.get("chat_messages") or []:
        if isinstance(message, dict) and message.get("role") == "user":
            text = " ".join(str(message.get("content") or "").split())
            if text and not is_delivered_message(text):
                return text[:38] + ("…" if len(text) > 38 else "")
    return "New session"


# ---------------------------------------------------------------------------
# Naming and grouping for the ONE session list
# ---------------------------------------------------------------------------

#: A first message that the harness injected into a run -- a system note,
#: an automatic check, a message from another session, a run's task
#: briefing -- says nothing about what the session is. Its head never
#: names a session in the list.
_INJECTED_PREFIXES = (
    "[DELFIN note]",
    "[Verify]",
    "Your task for this run",
    "Your task:",
    "Task:",
)


def session_display_name(title: Any, session_id: Any = "") -> str:
    """A readable name for one row of the session list.

    Input: the stored title (often the first message, sometimes injected)
    and the session id. Output: the first line that is not a harness
    injection, run through ``session_label``; if nothing readable is
    left, the id-derived fallback. Unlike ``session_label`` this NEVER
    returns an injected prefix: the person saw ~40 resume entries titled
    "Your task for this run..." -- unusable.
    """
    text = str(title or "")
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(_INJECTED_PREFIXES) or is_delivered_message(line):
            continue
        # A markdown heading or a marker row ("# Workflow", "## Step 1")
        # still carries the subject after the marks.
        cleaned = _LABEL_MARKS.sub("", _LABEL_STRIP.sub("", line)).strip()
        if cleaned.startswith(_INJECTED_PREFIXES):
            continue
        if cleaned:
            return session_label(cleaned, session_id)
        return session_label(line, session_id)
    return session_label("", session_id)


def is_background_session(workspace: Any, *, headless: bool = False) -> bool:
    """Whether a saved session is background work, not a person's chat.

    Swarm/operator runs work in checkouts under ``.delfin/worktrees``;
    headless runs (no view attached) are grouped too. The front chat in
    the project folder itself is never background.
    """
    if headless:
        return True
    path = str(workspace or "").replace("\\", "/")
    if not path:
        return False
    parts = [p for p in path.split("/") if p]
    idx = parts.index(".delfin") if ".delfin" in parts else -1
    return idx >= 0 and "worktrees" in parts[idx + 1:]


#: How long a saved record the store proves dead ('alive is False': a pid
#: and process start this host asked about and that is not there) may sit
#: in the resume offers before it is hidden. Hidden, never deleted: the
#: chat history stays on disk. A fresh record (the worker may still be
#: saving) and one whose liveness cannot be judged (another host, an old
#: record without the fields) are always shown.
STALE_HIDE_S = 7 * 86400.0


def resume_rows(*, open_ids: Any = None, limit: int = 60,
                now: Optional[float] = None) -> list[dict]:
    """The saved sessions for the resume list: newest first, deduplicated.

    Input: the saved store's listing and the ids already open in views.
    Output: rows {"session_id", "title", "where", "background",
    "updated_at"}, sorted by ``updated_at`` (the store's order is not
    relied on) -- one per session id (duplicate ids in the store are
    the same conversation listed twice, not two), titled by
    ``session_display_name``, with the workspace shortened. Sessions that
    are already open are not offered again. A record the store proves
    dead and that nobody has touched for ``STALE_HIDE_S`` is hidden: the
    list does not grow left-over records forever (its file is kept).
    """
    now = time.time() if now is None else now
    try:
        from delfin.agent.session_store import list_sessions
        saved = list_sessions(limit=limit)
    except Exception:
        saved = []
    open_set = set(open_ids or ())
    seen: set[str] = set()
    rows: list[dict] = []
    saved = sorted(saved, key=lambda r: -float(r.get("updated_at") or 0))
    for row in saved:
        sid = str(row.get("session_id") or "")
        if not sid or sid in seen or sid in open_set:
            continue
        seen.add(sid)
        where = str(row.get("workspace") or "")
        if row.get("alive") is False and \
                now - float(row.get("updated_at") or 0) >= STALE_HIDE_S:
            continue                       # provably dead and long untouched
        rows.append({
            "session_id": sid,
            "title": session_display_name(row.get("title"), sid),
            "where": _display_path(_short_path(where)) if where else "",
            "background": is_background_session(where),
            "updated_at": float(row.get("updated_at") or 0),
        })
    return rows



#: How many saved sessions the resume list shows at most (it scrolls).
RESUME_SHOWN = 40


def resume_offers(rows: list[dict], typed: str = "", *,
                  limit: int = RESUME_SHOWN) -> tuple[list[dict], list[dict]]:
    """What the resume list offers for ``typed``: (the person's own
    sessions, the background runs), each newest first as ``rows`` are.

    A row matches when every word typed is found in its title or its
    folder, case ignored ("fix test" finds "Fix the failing test"). At
    most ``limit`` rows in all, the person's own first.
    """
    words = [w for w in str(typed or "").lower().split() if w]

    def fits(row: dict) -> bool:
        hay = f"{row.get('title', '')} {row.get('where', '')}".lower()
        return all(w in hay for w in words)

    hits = [r for r in rows if fits(r)]
    own = [r for r in hits if not r.get("background")][:limit]
    background = [r for r in hits if r.get("background")][:max(0, limit - len(own))]
    return own, background


# ---------------------------------------------------------------------------
# Sessions in the agent service
# ---------------------------------------------------------------------------

#: Where the dashboard starts its sessions: "kernel" (the default: this
#: dashboard's kernel, shown in the agent tab's full chat) or "service" (the
#: person's agent service, so the terminal and the phone open them too; shown
#: in live_tab's view, which does not yet have the chat's controls). Either
#: way the sidebar lists the sessions a running service has and opens them.
#: The environment variable wins over agent.dashboard_sessions in the settings.
SESSIONS_ENV = "DELFIN_DASHBOARD_SESSIONS"

#: The permission profiles the agent tab's ladder stores, and the posture
#: each starts a service session in. Bypass cannot be a start posture
#: (the worker's --permission-mode stops at acceptEdits); it is switched to
#: after the start, confirmed, and refused where policy or isolation do not
#: allow it -- the page then says so.
_PROFILE_START = {"plan": "plan", "ask_all": "default", "repo_free": "acceptEdits",
                  "all_free": "acceptEdits"}
_PROFILE_OLD_NAMES = {"default": "ask_all", "erlaubt": "repo_free", "full": "all_free",
                      "acceptEdits": "repo_free", "auto": "all_free",
                      "bypassPermissions": "all_free"}


def sessions_where() -> str:
    """``"kernel"`` (default) or ``"service"``: where this dashboard starts sessions."""
    raw = os.environ.get(SESSIONS_ENV, "").strip().lower()
    if not raw:
        try:
            from delfin.user_settings import load_settings
            raw = str(((load_settings() or {}).get("agent") or {})
                      .get("dashboard_sessions") or "").strip().lower()
        except Exception:
            raw = ""
    return "service" if raw == "service" else "kernel"


def dashboard_session_settings() -> dict:
    """The create settings of a new service session: the agent tab's saved
    choices (provider, model, effort, agent mode, permission profile), so a
    session started here runs as the in-kernel tab would have run it.
    ``_bypass``: the profile is Bypass (switched to after the start)."""
    try:
        from delfin.user_settings import load_settings
        saved = (load_settings() or {}).get("agent", {}) or {}
    except Exception:
        saved = {}
    out: dict = {}
    provider = str(saved.get("provider") or "")
    if provider in ("claude", "openai", "kit", "blablador"):
        out["provider"] = provider
    for key in ("model", "effort", "mode"):
        if str(saved.get(key) or "").strip():
            out[key] = str(saved[key]).strip()
    profile = str(saved.get("permission_profile", saved.get("permission_mode", "")) or "")
    profile = _PROFILE_OLD_NAMES.get(profile, profile)
    if profile in _PROFILE_START:
        out["permissionMode"] = _PROFILE_START[profile]
        out["_bypass"] = profile == "all_free"
    return out


def _service_connector(service: Any, explicit_build: bool):
    """What gives the session list its agent-service client, or None for
    sessions in the kernel only. ``service``: False (none), a callable
    returning a ``live_sessions.LiveClient``, a client, or None -- the
    person's service unless a stand-in ``build`` was given. With sessions in
    the kernel (the default) a service is only joined when one runs: its
    sessions (started in the terminal or on the phone) are listed, and
    nothing is started for the list alone."""
    if service is False:
        return None
    if callable(service):
        return service
    if service is not None:
        return lambda: service
    if explicit_build:
        return None
    from delfin.dashboard import live_sessions
    start = sessions_where() == "service"
    return lambda: live_sessions.connect(start=start)


def _service_starter() -> Callable:
    """What starts the person's agent service when none runs (the
    terminal's own way, ``launcher.ensure_service``) and connects to it."""
    from delfin.dashboard import live_sessions
    return lambda: live_sessions.connect(start=True)


_RUNNING_CSS = """<style>
.delfin-running-head { align-items: center; justify-content: space-between; padding: 6px 2px 0 6px; }
.delfin-running-count { font-size: 11px; color: #9a3412; font-weight: 600; }
.delfin-running-list { gap: 2px; max-height: calc(50vh - 120px); overflow-y: auto !important;
    overflow-x: hidden !important; }
.delfin-running-idle { color: #b45309; }
.delfin-running-item .delfin-running-stop { color: #b91c1c; }
.delfin-running-rename { gap: 4px; }
.delfin-running-rename .widget-text { width: 100% !important; margin: 0; }
.delfin-running-rename .jupyter-button { width: auto !important; height: 24px !important;
    padding: 0 6px !important; font-size: 11px; }
.delfin-running-empty { font-size: 11px; color: #6b7280; padding: 2px 6px; }
.delfin-running-group-head { font-size: 10px; color: #64748b; font-weight: 700;
    text-transform: uppercase; letter-spacing: .04em; padding: 6px 6px 0; }
</style>"""


class RunningPanel:
    """The rows of the person's agent service in the session list: every
    session it holds -- all folders, started anywhere -- with its name,
    folder, model, state and time since its last activity; "needs you"
    first. One click opens it here; the pencil renames it (Enter saves,
    Esc cancels). Kept current by the service's summary events: an event
    marks it changed and arms one short timer, nothing polls.

    The rows are not a list of their own on the page: ``ordered()`` hands
    them to the session list, which shows every session once (a session
    open here is shown as the open one, not again), and ``on_render`` tells
    it when they changed. ``list_box`` keeps the panel's own order (the
    person's rows, then the headless group) for whoever reads it alone."""

    RENDER_DELAY_S = 0.25

    def _is_headless(self, row: dict) -> bool:
        """A headless run: the service started it --unattended (a swarm or
        operator run), or it works in a worktree checkout. Grouped apart
        from the person's own sessions, never mixed in."""
        if row.get("unattended"):
            return True
        return is_background_session(row.get("workspace") or "")

    def _headless_head(self) -> widgets.HTML:
        """The one separator above the headless group, rebuilt cheaply."""
        if getattr(self, "_headless_row", None) is None:
            head = widgets.HTML("Headless runs")
            head.add_class("delfin-running-group-head")
            self._headless_row = head
        return self._headless_row

    def __init__(self, client: Any, on_open: Callable[[str], None],
                 is_open: Callable[[str], bool]) -> None:
        from delfin.dashboard import live_sessions as LS

        self.client = client
        self.on_open = on_open
        self.is_open = is_open
        self.running = LS.RunningList()
        self.buttons: dict[str, widgets.Button] = {}
        #: Each row's Stop, its confirmation and the two answers: nothing
        #: runs on forgotten (a session outlives every window).
        self.stops: dict[str, widgets.Button] = {}
        self.confirms: dict[str, widgets.HBox] = {}
        self.confirm_yes: dict[str, widgets.Button] = {}
        self.confirm_no: dict[str, widgets.Button] = {}
        self._rows: dict[str, dict] = {}
        self._timer: Optional[threading.Timer] = None
        #: Held for a whole render, and for the timer: the event timer and
        #: the 3 s tick both render, and two at once built two rows for one
        #: new session (re-entrant: render clears the timer under it).
        self._lock = threading.RLock()
        self._shown = -1
        self._unsubscribe: Optional[Callable[[], None]] = None
        #: Called after every render: the session list rebuilds from
        #: ``ordered()``.
        self.on_render: Optional[Callable[[], None]] = None
        self._ordered: list[dict] = []
        heading = widgets.HTML("Running sessions")
        heading.add_class("delfin-session-heading")
        self.count = widgets.HTML("")
        self.count.add_class("delfin-running-count")
        head = widgets.HBox([heading, self.count])
        head.add_class("delfin-running-head")
        self.list_box = widgets.VBox()
        self.list_box.add_class("delfin-running-list")
        self.empty = widgets.HTML("No session runs in the agent service.")
        self.empty.add_class("delfin-running-empty")
        self.widget = widgets.VBox([widgets.HTML(_RUNNING_CSS), head, self.empty, self.list_box])

    # -- feeding it ---------------------------------------------------------------
    def attach(self, client: Any) -> None:
        """Follow ``client``'s service: its list now, its events from here."""
        if self._unsubscribe is not None:
            self._unsubscribe()
        self.client = client
        self._unsubscribe = client.subscribe(self._on_event)
        try:
            self.running.load(client.sessions())
        except Exception:
            pass
        self.render()

    def detach(self) -> None:
        if self._unsubscribe is not None:
            self._unsubscribe()
            self._unsubscribe = None
        with self._lock:
            if self._timer is not None:
                self._timer.cancel()
                self._timer = None

    def _on_event(self, event: dict) -> None:
        if self.running.apply(event):
            with self._lock:
                if self._timer is not None:
                    return
                self._timer = threading.Timer(self.RENDER_DELAY_S, self.render)
                self._timer.daemon = True
                timer = self._timer
            timer.start()

    def rows(self) -> list[dict]:
        return self.running.rows()

    # -- what is shown ------------------------------------------------------------
    def _row(self, sid: str) -> dict:
        row = self._rows.get(sid)
        if row is not None:
            return row
        title = widgets.Button(description="", tooltip="Open this session here")
        title.add_class("delfin-session-title")
        info = widgets.HTML("")
        info.add_class("delfin-session-path")
        pencil = widgets.Button(description="✎", tooltip="Rename (Enter saves, Esc cancels)")
        pencil.add_class("delfin-session-close")
        edit = widgets.Text(continuous_update=False,
                            placeholder="Name (empty: folder and short id)")
        save = widgets.Button(description="Save")
        cancel = widgets.Button(description="Cancel")
        cancel.add_class("delfin-live-rename-cancel")
        rename = widgets.HBox([edit, save, cancel], layout=widgets.Layout(display="none"))
        rename.add_class("delfin-running-rename")
        rename.add_class("delfin-live-rename")
        stop = widgets.Button(description="■", tooltip=(
            "End this session for every window (it is saved and can be resumed)"))
        stop.add_class("delfin-session-close")
        stop.add_class("delfin-running-stop")
        yes = widgets.Button(description="End it", button_style="danger")
        no = widgets.Button(description="Keep it")
        confirm = widgets.HBox([widgets.HTML("End for every window?"), yes, no],
                               layout=widgets.Layout(display="none"))
        confirm.add_class("delfin-running-rename")
        text = widgets.VBox([title, info, rename, confirm])
        text.add_class("delfin-session-text")
        box = widgets.HBox([text, pencil, stop])
        box.add_class("delfin-running-item")
        # Drawn as every other row of the one list.
        box.add_class("delfin-session-item")
        row = {"box": box, "title": title, "info": info, "pencil": pencil, "edit": edit,
               "rename": rename, "confirm": confirm, "classes": set()}

        def ask_stop(_b=None, _row=row):
            _row["confirm"].layout.display = ""

        def keep(_b=None, _row=row):
            _row["confirm"].layout.display = "none"

        def end(_b=None, _row=row, _sid=sid):
            _row["confirm"].layout.display = "none"
            try:
                self.client.stop(_sid)
            except Exception as exc:
                _row["info"].value = html.escape(f"not stopped: {getattr(exc, 'message', exc)}")

        stop.on_click(ask_stop)
        no.on_click(keep)
        yes.on_click(end)
        self.stops[sid], self.confirms[sid] = stop, confirm
        self.confirm_yes[sid], self.confirm_no[sid] = yes, no

        def open_it(_b=None, _sid=sid):
            self.on_open(_sid)

        def start_rename(_b=None, _row=row, _sid=sid):
            summary = self.running.summary(_sid) or {}
            _row["edit"].value = str(summary.get("title") or "")
            _row["rename"].layout.display = ""
            _row["title"].layout.display = "none"

        def end_rename(_b=None, _row=row):
            _row["rename"].layout.display = "none"
            _row["title"].layout.display = ""

        def save_rename(_b=None, _row=row, _sid=sid):
            try:
                self.client.rename(_sid, _row["edit"].value)
            except Exception as exc:
                _row["info"].value = html.escape(f"not renamed: {getattr(exc, 'message', exc)}")
                return
            end_rename()

        def on_enter(change, _row=row):
            if _row["rename"].layout.display != "none" and change.get("new") != change.get("old"):
                save_rename()

        title.on_click(open_it)
        pencil.on_click(start_rename)
        save.on_click(save_rename)
        cancel.on_click(end_rename)
        edit.observe(on_enter, names="value")
        self._rows[sid] = row
        self.buttons[sid] = title
        return row

    def render(self) -> None:
        """The rows as the list stands; widgets are reused, only text and
        order change. Then the session list is told (``on_render``)."""
        with self._lock:
            self._timer = None
            self._render()
        notify = self.on_render
        if notify is not None:
            try:
                notify()
            except Exception:
                pass

    def ordered(self) -> list[dict]:
        """The rows as the session list shows them, sessions open here left
        out: ``sid``, ``box``, ``headless``, ``running`` (False: asleep)."""
        with self._lock:
            return [dict(r) for r in self._ordered if not self.is_open(r["sid"])]

    def keep_of(self, sid: str) -> bool:
        """Keep session as the service says (true when it says nothing: a
        service before the switch kept every session)."""
        summary = self.running.summary(sid) or {}
        return summary.get("keep") is not False

    def _render(self) -> None:
        rows = self.running.rows()
        # The person's own sessions first, the headless runs (started
        # --unattended by a swarm, or working in a worktree) in their own
        # marked group below -- never mixed in.
        own = [r for r in rows if not self._is_headless(r)]
        headless = [r for r in rows if self._is_headless(r)]
        children = []
        ordered = []
        needs = 0
        for group in (own, headless):
            if not group:
                continue
            if group is headless:
                children.append(self._headless_head())
            for r in group:
                sid = r["sessionId"]
                row = self._row(sid)
                if row["title"].description != r["name"]:
                    row["title"].description = r["name"]
                row["title"].tooltip = f"{r['name']} ({r['shortId']}): open it here"
                running = r["state"] != "asleep"
                state = (f'<span class="delfin-state-word">'
                         f'{html.escape(r["state"] if running else "not running")}</span>')
                bits = [html.escape(r["folder"]), html.escape(r["model"]), state,
                        html.escape(r["age"])]
                if r["needs"] and r["waiting"]:
                    bits.append(html.escape(r["waiting"][:60]))
                if r["idle"]:
                    bits.append(f'<span class="delfin-running-idle">{html.escape(r["idle"])}</span>')
                value = " · ".join(b for b in bits if b)
                if group is headless:
                    value = BACKGROUND_TAG + value
                if self.keep_of(sid):
                    value = KEPT_PILL + value
                if row["info"].value != value:
                    row["info"].value = value
                wanted = {"delfin-running-needs", _DOT_CLASSES["needs"]} if r["needs"] else set()
                if r["state"] == "working":
                    wanted.add(_DOT_CLASSES["busy"])
                wanted.add("delfin-state-running" if running else "delfin-state-stopped")
                if group is headless:
                    wanted.add("delfin-running-headless")
                if self.is_open(sid):
                    wanted.add("delfin-running-here")
                for cls in ("delfin-running-needs", "delfin-running-here",
                            "delfin-running-headless", "delfin-state-running",
                            "delfin-state-stopped", _DOT_CLASSES["needs"],
                            _DOT_CLASSES["busy"]):
                    if cls in wanted and cls not in row["classes"]:
                        row["box"].add_class(cls)
                    elif cls not in wanted and cls in row["classes"]:
                        row["box"].remove_class(cls)
                row["classes"] = wanted
                needs += r["needs"]
                children.append(row["box"])
                ordered.append({"sid": sid, "box": row["box"],
                                "headless": group is headless, "running": running})
        self._ordered = ordered
        seen_ids = {r["sessionId"] for r in rows}
        for sid in [s for s in self._rows if s not in seen_ids]:
            row = self._rows.pop(sid, None)
            for widgets_of in (self.buttons, self.stops, self.confirms,
                                 self.confirm_yes, self.confirm_no):
                widgets_of.pop(sid, None)
            # The row is the panel's own: nobody else hands it out, so it is
            # closed here, where it is forgotten.
            if row is not None:
                close_dropped([row["box"]], [])
        # Plain assignment: the rows and the "Headless runs" separator in
        # this box are the panel's cache and the session list shows them
        # too. Closing what this box no longer shows would take a cached
        # row (or the separator) with it, and the next render would put the
        # dead widget back on the page.
        self.list_box.children = tuple(children)
        self.empty.layout.display = "none" if rows else ""
        count = f"{needs} need{'s' * (needs == 1)} you" if needs else ""
        if self.count.value != count:
            self.count.value = count


# ---------------------------------------------------------------------------
# The tab
# ---------------------------------------------------------------------------

def create_tab(ctx: Any, *, build: Optional[Callable] = None, service: Any = None,
               session_defaults: Optional[Callable[[], dict]] = None,
               start_in: Optional[str] = None, hosting: Optional[dict] = None,
               solo: str = ""):
    """Build the session list and reopen the sessions that were open.

    ``build`` makes one in-kernel session's tab from its context
    (``tab_agent.create_tab`` by default). ``service``: the agent service
    (see ``_service_connector``; by default the person's, started if
    needed). A session runs in this kernel, on the agent tab's own turn
    code, and is hosted in the service once it has an id
    (``hosted_sessions.TabHost``): every dashboard, the terminal and the
    phone list it and open it. Without a service it runs here alone, said
    on the page. ``start_in``: "kernel" or "service" (a worker of the
    service and its view; the setting ``agent.dashboard_sessions``) --
    by default the setting, and "service" for a stand-in service.
    ``hosting``: extra settings for each host (tests: ``fake``, a worker
    that takes a session over runs the scripted engine).
    ``session_defaults``: the create settings of a new service session
    (``dashboard_session_settings`` by default). Returns ``(widget, refs)``.

    ``solo``: the session id of a WINDOW OF ITS OWN (``agent_window``).
    That window opens ONE session -- the one named -- and nothing else: no
    second new session, no other session restored from this browser's last
    visit, and no switch away from the one it was opened for. The session
    itself is untouched by this: it is attached to where it already runs,
    the same way ``open_live`` attaches this dashboard's own view, so the
    other window keeps working on it (one session, two windows).
    """
    connector = _service_connector(service, explicit_build=build is not None)
    # The person's own service, started when a session first needs it (its
    # first message gives it an id to host): a dashboard nobody writes in
    # starts nothing. None for a stand-in service, and for none at all.
    starter = (_service_starter() if service is None and build is None else None)
    if build is None:
        from delfin.dashboard import tab_agent
        build = tab_agent.create_tab
    if session_defaults is None:
        session_defaults = dashboard_session_settings

    sessions: list[dict] = []
    view: dict[str, Any] = {"active": "", "restoring": True,
                            "scripts_added": False, "resume_at": 0.0,
                            # A stand-in service (tests, explicit callers) starts
                            # sessions there; the person's own only when set so.
                            "start_in_service": connector is not None and (
                                start_in == "service" if start_in else (
                                    service is not None or sessions_where() == "service"))}
    shared_status = getattr(ctx, "agent_status_html", None)

    def _classed(w, *names):
        for name in names:
            w.add_class(name)
        return w

    heading = _classed(widgets.HTML("Sessions"), "delfin-session-heading")
    new_btn = _classed(widgets.Button(description="+", tooltip="New session"),
                       "delfin-session-add")
    head = _classed(widgets.HBox([heading, new_btn]), "delfin-session-head")
    # The working directory is picked the way a terminal or an editor's
    # quick-open does it: type a path, the folders that fit are listed
    # under the box; Tab takes the highlighted (or first) one, Up/Down move
    # the highlight, a click goes into a folder, Enter opens the typed
    # folder in the browser below (or takes the highlighted one first),
    # Ctrl+Enter starts, Esc closes the card. The browser's own datalist
    # could do none of that.
    workdir_box = widgets.Text(
        value=default_workspace(ctx), continuous_update=True,
        placeholder="Working directory -- type a path, Tab completes",
        layout=widgets.Layout(width="100%"))
    workdir_box.add_class("delfin-path-input")
    path_suggest = _classed(widgets.VBox(), "delfin-path-suggest")
    # The folder browser (delfin.dashboard.folder_browser): quick access,
    # the path bar with "up", the sub-folders of the folder it is in. It
    # opens in the home directory, and the box shows the home. A click (or
    # an arrow key) selects a folder (the box shows it, Start uses it); a
    # double-click, Enter or "Open" goes into it (the box shows the folder
    # gone into); "Use this folder" takes the folder shown. Start always
    # uses what the box says, and the line above Start repeats it.
    folder_quick = _classed(widgets.HBox(), "delfin-folder-quick-row")
    folder_up = _classed(widgets.Button(description="\u2191",
                                        tooltip="Up one folder"),
                         "delfin-folder-up")
    folder_go = _classed(widgets.Button(description="Open", disabled=True,
                                        tooltip="Go into the selected folder"),
                         "delfin-folder-go")
    folder_bar = _classed(widgets.HBox([folder_up, folder_go]),
                          "delfin-folder-bar")
    folder_list = _classed(widgets.VBox(), "delfin-folder-list")
    # Why the last folder asked for could not be shown (hidden when none).
    folder_status = _classed(widgets.HTML(
        "", layout=widgets.Layout(display="none")), "delfin-folder-status")
    # What Start uses, and the action that makes it the folder shown.
    folder_target = _classed(widgets.HTML(""), "delfin-folder-target")
    folder_use = _classed(widgets.Button(
        description="Use this folder",
        tooltip="Start in the folder shown in the list"), "delfin-folder-use")
    folder_target_row = _classed(widgets.HBox([folder_target, folder_use]),
                                 "delfin-folder-target-row")
    folder_open = _classed(widgets.Text(
        value="", continuous_update=True,
        layout=widgets.Layout(display="none")), "delfin-folder-open")
    start_btn = _classed(widgets.Button(description="Start"),
                         "delfin-session-start")
    cancel_btn = _classed(widgets.Button(description="Cancel"),
                          "delfin-session-cancel")
    own_worktree_box = widgets.Checkbox(
        value=False, description=OWN_WORKTREE_LABEL_IN_REPO, indent=False,
        tooltip="Work on a branch of its own in a separate checkout",
        layout=widgets.Layout(display="none"))
    worktree_hint = _classed(widgets.HTML(""), "delfin-session-hint")
    # The consent row for an own worktree in a plain folder (hidden until
    # a start in one asks): the question, Continue and Cancel.
    consent_box = _classed(widgets.VBox(), "delfin-session-consent")
    consent_yes = _classed(widgets.Button(description="Continue",
                                          tooltip=("Make this folder a local "
                                                   "git project and start in "
                                                   "a worktree of it")),
                           "delfin-session-consent-yes")
    consent_no = _classed(widgets.Button(description="Cancel",
                                         tooltip="Leave the folder as it is"),
                          "delfin-session-consent-no")
    consent_yes.on_click(lambda _b: _on_consent_yes())
    consent_no.on_click(lambda _b: _hide_consent())
    new_form = _classed(widgets.VBox(
        [_classed(widgets.HTML("Working directory"), "delfin-session-label"),
         workdir_box, path_suggest, folder_quick, folder_bar, folder_list,
         folder_status, folder_target_row,
         folder_open, own_worktree_box, worktree_hint,
         consent_box,
         _classed(widgets.HBox([cancel_btn, start_btn]),
                  "delfin-session-actions")],
        layout=widgets.Layout(display="none")), "delfin-session-form")
    notice = _classed(widgets.HTML(""), "delfin-session-notice")
    list_box = _classed(widgets.VBox(), "delfin-session-list")
    elsewhere_note = _classed(widgets.HTML(""), "delfin-session-elsewhere")
    stop_all_btn = _classed(widgets.Button(
        description="Stop all agents",
        tooltip=("Emergency stop: ends every agent of yours on every login "
                 "node -- dashboard kernels with their shells and MCP "
                 "servers, and the daemons. Schedules are disabled and "
                 "nothing starts on its own afterwards; cluster jobs keep "
                 "running.")), "delfin-session-stopall")
    # The agent service: every session started here runs in it, and the
    # session list shows every session it holds. Without one, the kernel.
    live: dict[str, Any] = {"client": None, "why": "", "retry_at": 0.0, "scripts": False}
    def _is_open_here(sid: str) -> bool:
        """Whether a session of the service is open in this list -- also
        while its chat is still loading it: a tab asked to open a
        conversation has its id only once it is loaded, and until then the
        service's row of the same session stood beside it (two rows,
        2026-11-16)."""
        # The conversation a tab was asked to open counts only until the tab
        # has an id of its own: a tab that could not open it and became a
        # new conversation is not it (it hid the session it refused, 2026-11-16).
        return bool(sid) and any(
            r.get("session_id") == sid or _session_id(r) == sid
            or (not _session_id(r) and not r.get("session_id")
                and str(getattr(r.get("ctx"), "initial_session_id", "") or "") == sid)
            for r in sessions)

    running_panel = RunningPanel(None, on_open=lambda sid: open_from_list(sid),
                                 is_open=_is_open_here)
    running_panel.widget.layout.display = "none"
    # The resume search: a field whose list pops over the page, as a
    # command palette does (_RESUME_KEYS_JS: Up/Down, Enter, Esc). Typing
    # only narrows the rows; a row resumes its session (the field's value
    # is never taken for a session id).
    resume_search = _classed(widgets.Text(
        value="", placeholder="Resume a saved session…",
        tooltip="Resume a saved session",
        continuous_update=True), "delfin-session-resume")
    resume_search.layout.width = "100%"
    resume_rows_box = _classed(widgets.VBox(), "delfin-resume-rows", "delfin-resume-pop")
    # The rows of resume_rows_box by (session, label, background), and its
    # two notes: reused by every refresh (_refresh_resume_options).
    resume_buttons: dict = {}
    resume_notes: dict = {}
    resume_box = _classed(widgets.VBox([resume_search, resume_rows_box]),
                          "delfin-resume-combo")
    list_lock = threading.RLock()
    # The message box's suggestions (_COMPLETE_JS): what is typed up to the
    # caret comes in here, the answer goes out in complete_result.
    complete_query = _classed(widgets.Text(
        continuous_update=True, layout=widgets.Layout(display="none")),
        "delfin-complete-query")
    complete_result = _classed(widgets.HTML(
        "", layout=widgets.Layout(display="none")), "delfin-complete-result")

    def _on_complete(change) -> None:
        try:
            ask = json.loads(change.get("new") or "{}")
        except ValueError:
            return
        if not isinstance(ask, dict):
            return
        try:
            from delfin.dashboard import completion as _completion
            rec = next((r for r in sessions if r["key"] == view.get("active")), None)
            cwd = (rec or {}).get("workspace") or default_workspace(ctx)
            own = []
            if rec is not None and not rec.get("live"):
                for m in _state(rec).get("chat_messages") or []:
                    text = str((m or {}).get("content") or "") if isinstance(m, dict) else ""
                    if (m.get("role") == "user" and text.startswith("!")
                            and "\n" not in text):
                        own.append(text)
            answer = _completion.suggest(str(ask.get("text") or ""), cwd,
                                         own_commands=own)
        except Exception:
            answer = {"start": 0, "items": []}
        answer["seq"] = ask.get("seq")
        complete_result.value = ('<div data-json="%s"></div>'
                                 % html.escape(json.dumps(answer), quote=True))

    complete_query.observe(_on_complete, names="value")

    # One list: every session once -- open here, or running in the agent
    # service -- running ones first, then the ones that do not run, then
    # the background runs. No second panel.
    sidebar = _classed(widgets.VBox(
        [widgets.HTML(_SIDEBAR_CSS), head, new_form, notice, resume_box, list_box,
         elsewhere_note, stop_all_btn,
         complete_query, complete_result,
         widgets.HTML(_self_running_html(_RENAME_KEYS_JS, _PATH_KEYS_JS,
                                         _COMPLETE_JS, _RESUME_KEYS_JS,
                                         _SPLITTER_INIT_JS))]),
        "delfin-sessions")
    stage = _classed(widgets.VBox(), "delfin-session-stage")
    splitter_host = _classed(widgets.HBox([widgets.HTML("")]),
                             "delfin-splitter-host")
    splitter = _classed(widgets.HTML(""), "delfin-session-splitter")
    splitter_host.children = (splitter,)
    widget = _classed(widgets.HBox([sidebar, splitter_host, stage]),
                      "delfin-session-shell")
    # Bind the drag once per shell when the whole page is assembled. The
    # init scripts are gathered by the dashboard into one keep_js() call, so
    # this runs after the shell is really on the page (the sidebar HTML
    # alone would render too early to find it).
    _register_init_js(ctx, _SPLITTER_INIT_JS)
    # The keys of the list (rename, folder box) and the message box's
    # suggestions run when the list is shown (_self_running_html).

    # -- lookup -------------------------------------------------------------

    def _find(key: str) -> Optional[dict]:
        return next((rec for rec in sessions if rec["key"] == key), None)

    def _state(rec: dict) -> dict:
        return rec["refs"].get("state") or {}

    def _mark(rec: dict) -> None:
        """One dot per row: what the session needs from you beats that it
        is working, which beats that it finished while you looked away."""
        state = _state(rec)
        if rec.get("live"):
            # A view on a service session: what its events (shown) or the
            # service's summary (hidden) say.
            busy, needs = _live_flags(rec)
        else:
            busy, needs = bool(state.get("streaming")), needs_you(state)
        if rec.get("_was_busy") and not busy and view["active"] != rec["key"]:
            rec["unseen"] = True
        rec["_was_busy"] = busy
        wanted = session_dot(busy=busy, needs=needs,
                             unseen=bool(rec.get("unseen")))
        for cls in _DOT_CLASSES.values():
            if cls == wanted:
                rec["row"].add_class(cls)
            else:
                rec["row"].remove_class(cls)

    def _address_for(session_id: str) -> str:
        """The key this session is known by, to a person and to a peer.

        Input: the session id being resumed, or "". Output: an eight-hex
        address. Semantics: the SAME address every time a given saved
        conversation is opened, and a fresh one for a conversation that
        does not have an id yet.

        It was `uuid.uuid4().hex[:8]` unconditionally -- a new address per
        TAB, not per session. A peer that had been told an address kept
        writing to it after the session was re-opened, and was answered
        "no other open session": observed between three sessions working
        together, which recovered by reading the roster out of the
        refusal and sending again, a round each time. Anything still
        unread in the old mailbox stays there.

        The head of the session id is what `cli._presence_key_for` already
        uses for a terminal session, so the two surfaces now mean the same
        session by the same word instead of holding two schemes for one
        idea.

        A collision with a session already open takes a random address
        rather than two tabs sharing one inbox; eight hex digits make that
        vanishingly rare, and being wrong in the other direction would
        deliver one session's messages to another.
        """
        head = str(session_id or "").strip()[:8]
        if head and not any(rec["key"] == head for rec in sessions):
            return head
        return uuid.uuid4().hex[:8]

    def _session_id(rec: dict) -> str:
        return str(_state(rec).get("active_session_id") or "")

    def rename_session(key: str, name: str) -> str:
        """Give an open session the name *name* (empty: back to its first
        message). Kept with the session: its next save writes it as the
        saved title; a session no process holds is renamed on disk now.
        Returns the name shown."""
        name = " ".join(str(name or "").split())[:80]
        rec = next((r for r in sessions if r["key"] == key), None)
        if rec is None or rec.get("live"):
            return ""
        state = _state(rec)
        sid = _session_id(rec)
        if sid:
            titles = state.setdefault("_messenger_titles", {})
            if name:
                titles[sid] = name
            else:
                titles.pop(sid, None)
            try:
                from delfin.agent import session_store as _store
                _store.rename_session(sid, name)
            except Exception:
                pass
        else:
            rec["chosen_title"] = name
        refresh()
        _refresh_resume_options()
        return rec["title_btn"].description

    view["rename_session"] = rename_session

    # -- Keep session ---------------------------------------------------------

    def _keep_tip(rec: dict, on: bool) -> str:
        why = keep_session_refusal() if not rec.get("live") else ""
        where = "service" if rec.get("live") else ("hosted" if _hosted(rec) else "kernel")
        return why or KEEP_TIPS[(where, bool(on))]

    def _show_keep(rec: dict, on: bool) -> None:
        """Set the switch without acting on it (it shows the state)."""
        switch = rec.get("keep_switch")
        if switch is None:
            return
        rec["_keep_sync"] = True
        try:
            if switch.value != bool(on):
                switch.value = bool(on)
            switch.tooltip = _keep_tip(rec, on)
        finally:
            rec["_keep_sync"] = False

    def _arm_kept(rec: dict) -> None:
        """Write (or move) the record of an in-kernel session that is kept,
        once it has an id; the kernel's exit hook hands it over."""
        from delfin.dashboard import kept_agent_sessions as K
        sid = _session_id(rec)
        if not sid:
            return                              # armed when it has one (refresh)
        old = rec.get("kept_id")
        if old and old != sid:
            K.disarm(old)
        # The name the row shows goes along: in the service the session is
        # listed under it, not under its folder and id.
        title = str(rec["title_btn"].description or "")
        title = "" if title == "New session" else title
        if old != sid or not K.is_armed(sid) or rec.get("kept_title") != title:
            K.arm(sid, rec["workspace"], keep_settings(), title=title)
            rec["kept_id"], rec["kept_title"] = sid, title
        if not view.get("exit_hook"):
            import atexit
            atexit.register(K.on_kernel_end)
            view["exit_hook"] = True

    def set_keep(key: str, on: bool) -> bool:
        """Keep session for the session ``key``: on, it runs on after this
        dashboard closes; off, it ends with it. Returns the state now."""
        rec = _find(key)
        if rec is None:
            return False
        on = bool(on)
        if rec.get("live"):
            client = live["client"]
            try:
                if client is None:
                    raise RuntimeError("the agent service is not reachable")
                client.set_keep(rec["session_id"], on)
            except Exception as exc:                 # noqa: BLE001 -- said, not raised
                rec["refs"]["say"](f"Keep session was not changed: "
                                   f"{getattr(exc, 'message', exc)}")
                _show_keep(rec, _rec_kept(rec))
                return _rec_kept(rec)
            summary = running_panel.running.summary(rec["session_id"])
            if summary is not None:
                running_panel.running.apply({"type": "session.summary",
                                             "session": rec["session_id"],
                                             "summary": {**summary, "keep": on}})
        elif _hosted(rec):
            # The service decides: on, it runs on after every window
            # closes; off, it ends with its last one. Said over the host
            # link, so this dashboard's own connection does not hold it.
            import time as _time

            from delfin.dashboard import kept_agent_sessions as K
            rec["kept"] = on
            rec["keep_sent"] = (on, _time.monotonic() + 5.0)
            rec["host"].set_keep(on)
            # The record stays beside it: the dashboard server holds a
            # closed window's kernel for a running turn only when it keeps
            # a session (resume_server), and without a service the record
            # is what hands it over. A hand-over finds the session in the
            # service and resumes nothing twice.
            if on:
                _arm_kept(rec)
            else:
                for old in {rec.get("kept_id"), _session_id(rec)} - {None, ""}:
                    K.disarm(old)
                rec.pop("kept_id", None)
        else:
            from delfin.dashboard import kept_agent_sessions as K
            refusal = keep_session_refusal() if on else ""
            if refusal:
                _say(refusal)
                _show_keep(rec, False)
                return False
            rec["kept"] = on
            if on:
                _arm_kept(rec)
            else:
                for sid in {rec.get("kept_id"), _session_id(rec)} - {None, ""}:
                    K.disarm(sid)
                rec.pop("kept_id", None)
        _show_keep(rec, on)
        _refresh_row_info(rec)
        _render_list()
        return on

    view["set_keep"] = set_keep

    def _add_keep_switch(rec: dict, *, row, after=None, on: bool = False) -> None:
        """The Keep session switch, in the session's own control row
        (after its Stop button when there is one)."""
        if row is None:
            return
        switch = widgets.ToggleButton(value=bool(on), description="Keep session",
                                      layout=widgets.Layout(width="auto",
                                                            flex="0 0 auto"))
        switch.add_class("delfin-keep-session")
        rec["keep_switch"] = switch
        switch.tooltip = _keep_tip(rec, on)
        if not rec.get("live") and keep_session_refusal():
            switch.disabled = True

        def _changed(change, _key=rec["key"]):
            if not rec.get("_keep_sync"):
                set_keep(_key, bool(change.get("new")))

        switch.observe(_changed, names="value")
        children = list(row.children)
        at = children.index(after) + 1 if after in children else len(children)
        children.insert(at, switch)
        row.children = tuple(children)

    def _add_own_window_link(rec: dict, *, row, after=None) -> None:
        """'Open in its own window', in the session's control row.

        The person's own click on a plain link (``agent_window``), so a
        popup blocker has nothing to block. Only where a window of its own
        can be opened: the session must be one windows ATTACH to -- a
        session running in this kernel would be taken over by the second
        window, which ends it here -- and this window must not be the solo
        one already.
        """
        if row is None or solo or rec.get("own_window_link") is not None:
            return
        sid = _session_id(rec)
        if not sid or not (rec.get("live") or _hosted(rec)):
            # An in-kernel session has no window to attach to: the second
            # window would take it over and this one would lose it.
            return
        href = _agent_window.solo_url(sid)
        markup = _agent_window.solo_link_html(href)
        if not markup:
            # No request URL to take the path from (a bare `python -
            # m ...`, a test): the address would be a guess, and a link
            # that does not open the same session is worse than none.
            return
        link = _classed(widgets.HTML(markup), "delfin-agent-own-window-cell")
        rec["own_window_link"] = link
        children = list(row.children)
        at = children.index(after) + 1 if after in children else len(children)
        children.insert(at, link)
        row.children = tuple(children)

    def _add_close_ask(rec: dict) -> None:
        """Under the row, hidden until x is pressed on a running session
        with Keep session on: keep it running in the background, or end
        it. Either way it leaves the list."""
        keep_btn = _classed(widgets.Button(description="Keep running", tooltip=(
            "It leaves this list and goes on in the agent service; the list "
            "shows it there, the terminal and the phone can open it")),
            "delfin-close-ask-keep")
        end_btn = _classed(widgets.Button(description="End it", tooltip=(
            "It ends now; it stays saved and can be resumed")), "delfin-close-ask-end")
        no_btn = _classed(widgets.Button(description="Cancel"), "delfin-close-ask-cancel")
        ask = _classed(widgets.HBox([
            _classed(widgets.HTML("Keep it running in the background?"), "delfin-close-ask-q"),
            keep_btn, end_btn, no_btn], layout=widgets.Layout(display="none")),
            "delfin-close-ask")
        keep_btn.on_click(lambda _b, _key=rec["key"]: close_session(_key, how="keep"))
        end_btn.on_click(lambda _b, _key=rec["key"]: close_session(_key, how="end"))

        def _cancel(_b=None):
            ask.layout.display = "none"

        no_btn.on_click(_cancel)
        rec["close_ask"] = ask
        text = next((c for c in rec["row"].children
                     if "delfin-session-text" in getattr(c, "_dom_classes", ())), None)
        if text is not None:
            text.children = tuple(text.children) + (ask,)

    def _refresh_row_info(rec: dict) -> None:
        """The row's second line: its folder, and "kept" when it runs on
        after this dashboard closes."""
        text = html.escape(_display_path(rec["workspace"]))
        if _rec_kept(rec):
            text = KEPT_PILL + text
        if rec["info"].value != text:
            rec["info"].value = text

    # -- hosted in the agent service (hosted_sessions.TabHost) ----------------

    def _hosted(rec: dict) -> bool:
        host = rec.get("host")
        return host is not None and host.hosted

    def _host_rec(rec: dict) -> None:
        """Host an in-kernel session in the agent service once it has an
        id; keep the host's name current. Without a service (or one too old
        to host) it runs here alone; tried again on a later tick."""
        import time as _time
        if rec.get("live") or rec.get("dormant"):
            return
        label = str(rec["title_btn"].description or "")
        label = "" if label == "New session" else label
        if _hosted(rec):
            rec["host"].title = label
            return
        sid = _session_id(rec)
        adapter = (rec.get("refs") or {}).get("host_adapter")
        if not sid or not callable(adapter) \
                or _time.monotonic() < rec.get("host_retry_at", 0.0):
            return
        if live["client"] is None and starter is not None and not live.get("stopped") \
                and _time.monotonic() >= live.get("start_at", 0.0):
            # Never after a stop given on purpose (`service stop`, the
            # emergency stop): the reconnect does not start it again either.
            # The first session with something to share: the service is
            # started now, as the terminal starts it (at most once a minute).
            live["start_at"] = _time.monotonic() + 60.0
            if _connect(starter):
                _say("")
                for other in [r for r in sessions if r.get("live")]:
                    _rebuild_live(other)
            else:
                _say(_kernel_notice())
        client = live["client"]
        if client is None:
            return
        from delfin.agent.service.host import hosting_available
        if not hosting_available(getattr(client, "hello", None) or {}):
            return
        from delfin.dashboard.hosted_sessions import TabHost
        key = rec["key"]
        host = TabHost(adapter(), sid=sid, cwd=rec["workspace"], title=label,
                       keep=bool(rec.get("kept")), path=getattr(client, "path", None),
                       on_title=lambda title, _key=key: rename_session(_key, title),
                       on_keep=lambda on, _key=key: set_keep(_key, on),
                       on_end=lambda _key=key: _ended_elsewhere(_key),
                       on_lost=lambda _key=key: _host_lost(_key),
                       **dict(hosting or {}))
        if not host.start():
            rec["host_why"] = host.why
            rec["host_retry_at"] = _time.monotonic() + 30.0
            return
        rec["host"] = host
        rec["host_why"] = ""
        rec["keep_sent"] = (bool(rec.get("kept")), _time.monotonic() + 5.0)
        _show_keep(rec, bool(rec.get("kept")))
        # A session started here can be opened in a second window once the
        # service hosts it -- after its first message, which is when it has
        # an id. Its row was built before that, so the control comes now.
        _refs = rec.get("refs") or {}
        _add_own_window_link(rec, row=_refs.get("control_row") or _refs.get("controls"),
                             after=rec.get("keep_switch"))

    def _follow_service_keep(rec: dict) -> None:
        """Keep session switched in another window (the terminal's /keep, a
        view in another dashboard): the switch here follows what the
        service says -- except while a switch made here is on its way (the
        service's summary still says the old state for a moment)."""
        import time as _time
        summary = running_panel.running.summary(_session_id(rec)) or {}
        if not summary or "keep" not in summary:
            return
        said = summary.get("keep") is not False
        sent = rec.get("keep_sent")
        if sent is not None:
            if said != sent[0] and _time.monotonic() < sent[1]:
                return                   # ours, not answered yet
            rec.pop("keep_sent", None)
        if said != bool(rec.get("kept")):
            from delfin.dashboard import kept_agent_sessions as K
            rec["kept"] = said
            if said:
                _arm_kept(rec)
            else:
                for old in {rec.get("kept_id"), _session_id(rec)} - {None, ""}:
                    K.disarm(old)
                rec.pop("kept_id", None)
            _show_keep(rec, said)
            _refresh_row_info(rec)

    def _host_lost(key: str) -> None:
        """The service went away (a restart, a stop): the session runs on
        here; hosted again once the service is back. A kept one gets its
        kept record meanwhile, so it is not lost if this kernel ends."""
        rec = _find(key)
        if rec is None:
            return
        rec.pop("host", None)
        if rec.get("kept"):
            try:
                _arm_kept(rec)           # kept current; it hands it over
            except Exception:
                pass

    def _ended_elsewhere(key: str) -> None:
        """Ended from another window (End session in a view, the terminal):
        the tab saves and closes, and its row stays, not running -- as a
        session ended here with x would not: x takes it off the list."""
        rec = _find(key)
        if rec is None or rec.get("live") or rec.get("dormant"):
            return
        sid = _session_id(rec)
        name = str(rec["title_btn"].description or "")
        try:
            shutdown = rec["refs"].get("shutdown")
            if callable(shutdown):
                shutdown()
        except Exception:
            pass
        host = rec.pop("host", None)
        if host is not None:
            host.release(end=True)
        from delfin.dashboard import kept_agent_sessions as _K
        for old in {rec.get("kept_id"), sid} - {None, ""}:
            _K.disarm(old)
        at = sessions.index(rec) if rec in sessions else len(sessions)
        shown = view["active"] == key
        if rec in sessions:
            sessions.remove(rec)
        _forget_row(rec)
        if not sid:
            stage.children = tuple(r["tab"] for r in sessions)
            _render_list()
            return
        row = open_dormant(sid, rec["workspace"],
                           name if name and name != "New session" else "")
        sessions.remove(row)
        sessions.insert(min(at, len(sessions)), row)
        stage.children = tuple(r["tab"] for r in sessions)
        if shown:
            # On screen, not woken: it says what happened, a click loads it.
            view["active"] = row["key"]
            for other in sessions:
                other["tab"].layout.display = "" if other is row else "none"
        _say(f"{row['title_btn'].description} was ended from another window; "
             "it is saved -- click it to open it again.")
        _render_list()
        _persist()

    def _held_elsewhere(session_id: str, key: str) -> bool:
        return any(rec["key"] != key and _session_id(rec) == session_id
                   for rec in sessions)

    def _say(text: str) -> None:
        notice.value = html.escape(text) if text else ""

    # -- what is on screen ----------------------------------------------------

    def _rec_running(rec: dict) -> bool:
        """A session open here runs -- in this kernel, or in the service
        unless the service has it asleep or ended it."""
        if rec.get("handing_over"):
            return True                 # kept: on its way back here
        if rec.get("dormant"):
            return False                # open, but it did not keep working
        if not rec.get("live"):
            return True
        from delfin.dashboard import live_sessions as LS
        summary = _live_summary(rec)
        return bool(summary) and LS.state_word(summary) != "asleep"

    def _rec_kept(rec: dict) -> bool:
        if rec.get("live"):
            summary = _live_summary(rec)
            return bool(summary) and summary.get("keep") is not False
        return bool(rec.get("kept"))

    def _forget_row(rec: dict) -> None:
        """Close the sidebar row of a record that is gone for good.

        The list only displays a record's row; the record owns it, so the
        close happens where the record is dropped -- not in ``_render_list``,
        which also sees a record step out and back (``_wake``) and would close
        a row that is about to be shown again. Called after the record has
        left ``sessions``.
        """
        row = rec.get("row")
        if row is not None:
            close_dropped([row], [])

    def _set_class(widget, name: str, on: bool) -> None:
        if on:
            widget.add_class(name)
        else:
            widget.remove_class(name)

    def _render_list() -> None:
        """The one list: the sessions open here and the service's other
        sessions, each once; running first, then not running, then the
        background runs."""
        with list_lock:
            running, stopped = [], []
            for rec in sessions:
                _set_class(rec["row"], "delfin-session-active", rec["key"] == view["active"])
                on = _rec_running(rec)
                _set_class(rec["row"], "delfin-state-running", on)
                _set_class(rec["row"], "delfin-state-stopped", not on)
                (running if on else stopped).append(rec["row"])
            # One flat list, no headers: running first (whoever started
            # them), then what does not run; a background run is tagged in
            # its own row (RunningPanel), not set apart.
            for row in running_panel.ordered():
                (running if row["running"] else stopped).append(row["box"])
            children = running + stopped
            # Plain assignment, deliberately: neither kind of row is this
            # box's to close. A running panel's row (and its "Headless runs"
            # separator) is the panel's cache and is handed out again on the
            # next render; a record's row is closed by ``_forget_row`` where
            # the record is dropped for good, never here -- a record briefly
            # out of ``sessions`` (``_wake`` takes it out to put the loaded
            # session in its place) comes back with the same row.
            list_box.children = tuple(children)

    running_panel.on_render = lambda: _render_list()

    def _mirror_status(key: str, value: str) -> None:
        if key == view["active"] and shared_status is not None:
            try:
                shared_status.value = value
            except Exception:
                pass

    def activate(key: str) -> None:
        rec = _find(key)
        if rec is None:
            return
        if rec.get("dormant") and not rec.get("handing_over"):
            _wake(rec)                 # loaded from its record, in its place
            return
        view["active"] = key
        _persist()
        rec["unseen"] = False
        _mark(rec)
        for other in sessions:
            other["tab"].layout.display = "" if other["key"] == key else "none"
        # A service session's view is attached only while it is on screen:
        # the hidden ones let their sessions sleep.
        for other in sessions:
            if other.get("live") and other["key"] != key:
                other["refs"]["hide"]()
        if rec.get("live") and not rec["refs"]["show"]():
            _say(f"Session {rec['session_id'][:8]} could not be opened: "
                 f"{html.unescape(rec['refs']['notice'].value) or 'the service refused it'}")
        state = _state(rec)
        try:
            ctx.agent_state = state
            ctx.agent_engine = state.get("engine")
        except Exception:
            pass
        _mirror_status(key, rec["ctx"].agent_status_html.value)
        _render_list()

    def _persist() -> None:
        if view["restoring"]:
            return
        if solo:
            # A window of its own did not choose what this browser has
            # open; it was told. Writing the list from here would replace
            # the arrangement the other window owns with this window's one
            # session, and the next dashboard start would reopen that and
            # drop the rest.
            return
        save_open_sessions([
            {"session_id": sid, "workspace": rec["workspace"],
             **({"live": True} if rec.get("live") else {}),
             **({"front": True} if rec["key"] == view["active"] else {})}
            for rec in sessions for sid in [_remembered_id(rec)] if sid])

    def _remembered_id(rec: dict) -> str:
        """The conversation this session stands for in the open list.

        Its own id once it has one. Before that, the conversation it was
        asked to open, while a live writer still holds it: that one is
        open in another view, and leaving it out of the list meant the
        next start did not reopen it anywhere."""
        sid = _session_id(rec)
        if sid:
            return sid
        wanted = str(getattr(rec["ctx"], "initial_session_id", "") or "")
        if not wanted:
            return ""
        try:
            from delfin.agent.session_store import session_lock_holder
            return wanted if session_lock_holder(wanted) else ""
        except Exception:
            return ""

    def _refresh_resume_options() -> None:
        # The 3 s timer thread and the kernel thread (search, rename, close,
        # resume) both refresh this list; unserialised, one refresh could
        # close the buttons the other just put on screen.
        with list_lock:
            _refresh_resume_options_locked()

    def _refresh_resume_options_locked() -> None:
        """The searchable resume list: newest first, deduplicated, named
        by something readable; the person's own sessions before the
        background runs, which are marked."""
        open_ids = {_session_id(rec) for rec in sessions}
        try:
            rows = resume_rows(open_ids=open_ids)
        except Exception:
            rows = []
        own, background = resume_offers(rows, str(resume_search.value or ""))
        children = []

        def _button(row: dict) -> widgets.Button:
            label = row["title"] + (f" — {row['where']}" if row["where"] else "")
            # The same row keeps its button: a refresh that built new ones
            # each time left the old ones open in the kernel (widget_lifecycle).
            key = (row["session_id"], label, bool(row["background"]))
            if key in resume_buttons:
                return resume_buttons[key]
            btn = widgets.Button(description=label, tooltip=(
                "Resume this saved session"
                + (" (a background run)" if row["background"] else "")))
            btn.add_class("delfin-resume-row")
            if row["background"]:
                btn.add_class("delfin-resume-background")
            btn.on_click(lambda _b, _sid=row["session_id"]:
                         _on_resume({"new": _sid}))
            resume_buttons[key] = btn
            return btn

        def _note(kind: str, text: str) -> widgets.HTML:
            note = resume_notes.get(kind)
            if note is None:
                note = resume_notes[kind] = _classed(widgets.HTML(), kind)
            note.value = text
            return note

        children += [_button(r) for r in own]
        if background:
            children.append(_note("delfin-resume-group", "Background runs"))
            children += [_button(r) for r in background]
        if not children:
            children.append(_note("delfin-resume-empty",
                "No saved session matches" if str(resume_search.value or "").strip()
                else "No saved sessions"))
        shown = set(map(id, children))
        # What leaves the list is closed below, so it must not be handed
        # out again by the next refresh.
        for cache in (resume_buttons, resume_notes):
            for key in [k for k, w in cache.items() if id(w) not in shown]:
                del cache[key]
        replace_children(resume_rows_box, children)

    # -- the agent service --------------------------------------------------

    def _connect(via: Optional[Callable] = None) -> bool:
        """Reach the service (``connector``, or ``via``: the one that
        starts it); True when there is a client. A failure is said on the
        page, never swallowed."""
        via = via or connector
        if via is None:
            return False
        import time as _time

        from delfin.dashboard import live_sessions as LS
        live["retry_at"] = _time.monotonic() + _RECONNECT_S
        try:
            client = via()
        except LS.ServiceUnavailable as exc:
            live["client"], live["why"] = None, str(exc)
            return False
        except Exception as exc:                          # noqa: BLE001
            live["client"], live["why"] = None, f"the agent service could not be reached: {exc}"
            return False
        live["client"], live["why"] = client, ""
        live["had"], live["stopped"] = True, False
        client.on_close(_service_lost)

        def _heard(event: dict) -> None:
            if event.get("type") == "service.stopping" and not event.get("restart"):
                live["stopped"] = True          # stopped on purpose: not restarted from here
        client.subscribe(_heard)
        running_panel.attach(client)
        running_panel.widget.layout.display = ""
        return True

    def _kernel_notice() -> str:
        return (f"The agent service is not available ({live['why']}). Sessions run "
                "in this dashboard's kernel: the terminal and the phone cannot open "
                "them, and they end with this dashboard.")

    def _service_lost() -> None:
        """The service stopped (a restart, an update, a stop): the views
        say so; the refresh tick connects again and reopens them."""
        live["client"] = None
        running_panel.detach()
        if live.get("stopped"):
            live["why"] = "it was stopped"
            text = ("The agent service was stopped; its sessions are saved. Reload "
                    "the page to start it again.")
        else:
            live["why"] = "it went away; connecting again"
            text = "The agent service went away. Connecting again…"
        _say(text)
        for rec in sessions:
            if rec.get("live"):
                rec["refs"]["say"](text)

    def _reconnect() -> None:
        """After a restart or a service that vanished (never after a stop
        given on purpose, nor when there never was one): at most every
        _RECONNECT_S, on the refresh tick."""
        import time as _time
        if connector is None or live["client"] is not None or live.get("stopped") \
                or _time.monotonic() < live["retry_at"]:
            return
        if not live.get("had"):
            # Never reached: worth a look only while a kept session is on
            # its way to the service (a hand-over starts it).
            try:
                from delfin.dashboard import kept_agent_sessions as _K
                if not _K.records():
                    return
            except Exception:
                return
        if not _connect():
            return
        _say("")
        for rec in [r for r in sessions if r.get("live")]:
            _rebuild_live(rec)

    def _live_tab(sid: str, key: str, attached: Optional[dict] = None):
        from delfin.dashboard import live_tab
        scripts = not live["scripts"]
        live["scripts"] = True
        # Lazy: attached only while it is the view on screen (activate).
        return live_tab.build_live_tab(
            live["client"], sid, attached=attached, page_scripts=scripts, lazy=True,
            on_change=lambda _key=key: _on_live_change(_key))

    def _live_summary(rec: dict) -> dict:
        return running_panel.running.summary(rec.get("session_id") or "") or {}

    def _live_name(rec: dict) -> str:
        if rec["refs"]["attached"]():
            return rec["refs"]["name"]()
        summary = _live_summary(rec)
        return str(summary.get("name") or rec["refs"]["name"]())

    def _live_flags(rec: dict) -> tuple[bool, bool]:
        """(working, needs you) of a view's session: from its events while
        it is shown, from the service's summary while it is hidden."""
        if rec["refs"]["attached"]():
            return bool(rec["refs"]["busy"]()), bool(rec["refs"]["needs"]())
        from delfin.dashboard import live_sessions as LS
        summary = _live_summary(rec)
        word = LS.state_word(summary) if summary else "done"
        return word == "working", word == "needs you"

    def _on_live_change(key: str) -> None:
        rec = _find(key)
        if rec is None:
            return
        name = _live_name(rec)
        if rec["title_btn"].description != name:
            rec["title_btn"].description = name
        _mark(rec)
        _show_keep(rec, _rec_kept(rec))
        _refresh_row_info(rec)

    def _rebuild_live(rec: dict) -> None:
        """A view on the new connection, in the old one's place."""
        tab, refs = _live_tab(rec["session_id"], rec["key"])
        refs["state"] = rec["refs"]["state"]
        refs["shutdown"] = refs["close"]
        rec["tab"], rec["refs"] = tab, refs
        _add_keep_switch(rec, row=refs.get("controls"), after=refs.get("cancel_btn"),
                         on=_rec_kept(rec))
        _add_own_window_link(rec, row=refs.get("controls"),
                             after=rec.get("keep_switch"))
        shown = view["active"] == rec["key"]
        tab.layout.display = "" if shown else "none"
        stage.children = tuple(r["tab"] for r in sessions)
        if shown:
            refs["show"]()

    def open_live(sid: str, workspace: str = "", *, show: bool = True) -> Optional[dict]:
        """A view on service session ``sid`` (one click in the running
        list): its recent turns, then live. Shown again when it is open.
        ``show`` False: listed only (a restored view off screen), not
        attached -- its session is not woken."""
        for rec in sessions:
            if rec.get("session_id") == sid or _session_id(rec) == sid:
                if show:
                    activate(rec["key"])
                return rec
        if live["client"] is None:
            _say("The agent service is not reachable now; try again in a moment.")
            return None
        if len(sessions) >= _MAX_OPEN:
            _say(f"{_MAX_OPEN} sessions are open — close one first.")
            return None
        summary = running_panel.running.summary(sid) or {}
        where = str(workspace or summary.get("workspace") or "")
        key = _address_for(sid)
        tab, refs = _live_tab(sid, key)
        if show and not refs["show"]():
            _say(f"Session {sid[:8]} could not be opened: "
                 f"{html.unescape(refs['notice'].value) or 'the service refused it'}")
            refs["close"]()
            return None
        where = where or str(refs["transcript"].info.get("workspace") or "")
        refs["state"] = {"active_session_id": sid, "chat_messages": [],
                         "streaming": False, "engine": None}
        refs["shutdown"] = refs["close"]
        status = widgets.HTML("")
        title_btn = _classed(widgets.Button(
            description=str(summary.get("name") or refs["name"]()), tooltip=where),
            "delfin-session-title")
        close_btn = _classed(widgets.Button(description="×", tooltip=(
            "Close this view. With Keep session on the session keeps running in "
            "the agent service (the terminal and the phone still have it); with "
            "it off, it ends here (saved)")), "delfin-session-close")
        info = _classed(widgets.HTML(html.escape(_display_path(where))), "delfin-session-path")
        row = _classed(widgets.HBox([
            _classed(widgets.VBox([title_btn, info]), "delfin-session-text"),
            close_btn]), "delfin-session-item")
        rec = {"key": key, "workspace": where, "tab": tab, "refs": refs, "live": True,
               "session_id": sid, "keep_switch": None,
               "ctx": _SessionContext(ctx, agent_workspace=where, initial_session_id=sid,
                                      sessions_managed=True, session_open_elsewhere=None,
                                      agent_engine=None, agent_state=refs["state"],
                                      agent_status_html=status,
                                      add_init_js=lambda script: None, presence_key=key),
               "title_btn": title_btn, "info": info, "row": row}
        title_btn.on_click(lambda _b, _key=key: activate(_key))
        close_btn.on_click(lambda _b, _key=key: close_session(_key))
        _add_close_ask(rec)
        _add_keep_switch(rec, row=refs.get("controls"), after=refs.get("cancel_btn"),
                         on=running_panel.keep_of(sid) if summary else True)
        _add_own_window_link(rec, row=refs.get("controls"),
                             after=rec.get("keep_switch"))
        sessions.append(rec)
        stage.children = tuple(r["tab"] for r in sessions)
        if show:
            activate(key)
        else:
            tab.layout.display = "none"
            _render_list()
        running_panel.render()
        _persist()
        return rec

    def _open_in_service(where: str, resume: str = "") -> Optional[dict]:
        """A new session in the service (or ``resume``: a saved one, woken
        there), then a view on it. None when the service refused it -- the
        caller then runs it in the kernel and the page says why."""
        from delfin.dashboard import live_sessions as LS
        client = live["client"]
        if resume and running_panel.running.summary(resume):
            return open_live(resume, where)        # it runs there already
        settings = dict(session_defaults() or {})
        bypass = bool(settings.pop("_bypass", False))
        if str(settings.get("mode") or "") == "dashboard":
            live["note"] = ("Dashboard mode works on this page's own tabs: this session "
                            "runs in this dashboard's kernel, and the terminal and the "
                            "phone cannot open it.")
            return None
        try:
            # Started here, it ends with this dashboard unless Keep session
            # is switched on -- as a session in this kernel does.
            started = client.create(where, resume=resume or None, keep=False, **settings)
        except (LS.ServiceError, TimeoutError, OSError) as exc:
            live["note"] = (f"The agent service did not start the session "
                            f"({getattr(exc, 'message', exc)}); it runs in this "
                            "dashboard's kernel instead.")
            return None
        sid = str(started.get("sessionId") or "")
        rec = open_live(sid, where)
        if rec is not None and bypass:
            try:
                client.posture(sid, "bypassPermissions", confirmed=True)
            except LS.ServiceError as exc:
                rec["refs"]["say"](f"Bypass is not available here ({exc.message}); "
                                   "this session asks as Accept Edits.")
        return rec

    #: How long a take-over waits for the service to save and let go of
    #: the session before it says so and shows the service view instead.
    _TAKE_OVER_WAIT_S = 20.0

    def open_from_list(sid: str) -> Optional[dict]:
        """One click on a session of the service (the running list).

        Input: the session id. Output: the open record, or None.
        Dashboard sessions run in this kernel (the default): a session of
        the service that is done or asleep is taken over -- the service
        saves and ends it, and this kernel resumes the same session, with
        its whole history, in the agent tab's full chat. A session that is
        working or waits for an answer keeps running where it is and opens
        in the service's view; nothing is cut off mid-turn.

        Rejected: a second, reduced chat for service sessions (the view
        that lost the composer, context bar and controls); resuming the
        session here while the service still holds it (two writers on one
        session file).
        """
        from delfin.dashboard import live_sessions as LS
        for rec in sessions:
            if rec.get("session_id") == sid or _session_id(rec) == sid:
                activate(rec["key"])
                return rec
        summary = running_panel.running.summary(sid) or {}
        client = live["client"]
        if summary.get("host") == "dashboard":
            # Another dashboard's kernel runs it -- most often the one whose
            # window just closed (its grace, or a turn it finishes): never
            # taken from there. Its view (laid out as the full chat, with a
            # line saying it is being handed over, typing works) until
            # nobody hosts it; then the full chat in its place
            # (_into_chat_when_idle).
            rec = open_live(sid)
            if rec is not None:
                _await_chat(rec)
            return rec
        if view["start_in_service"] or client is None:
            return open_live(sid)
        if solo:
            # A window of its own never takes a session over into its
            # kernel. Its session belongs to the window that started it
            # (or to the service), and taking it over would end it there --
            # the person would see the conversation they are working in
            # leave the window they are working in. It attaches instead,
            # which is the whole point of the second window.
            return open_live(sid)
        if LS.state_word(summary) in ("working", "needs you"):
            # Not cut off mid-turn: its view now, live, and the full chat
            # once the turn is over (_into_chat_when_idle, on the tick).
            rec = open_live(sid)
            if rec is not None:
                _await_chat(rec)
            return rec
        name = str(summary.get("name") or sid[:8])
        where = str(summary.get("workspace") or "")
        got = _take_over_from_service(sid, name)
        if got is None:
            return open_live(sid)
        if not got:
            return None
        kept = summary.get("keep") is not False
        rec = open_session(where, sid, in_kernel=True)
        if rec is not None:
            if kept and not keep_session_refusal():
                # Kept there, kept here: it goes back to the service when
                # this dashboard closes.
                set_keep(rec["key"], True)
                _say(f"{name} now runs in this dashboard's chat; Keep session is "
                     "on, so it goes back to the agent service when the dashboard "
                     "closes.")
            else:
                _say(f"{name} now runs in this dashboard's chat; the terminal and "
                     "the phone no longer have it.")
        return rec

    def _take_over_from_service(sid: str, name: str) -> Optional[bool]:
        """Ask the service to save and let go of ``sid`` and wait for it.
        True: let go and saved; False: not saved in time (said); None: the
        service refused the stop (said)."""
        import time as _time

        from delfin.dashboard import live_sessions as LS
        client = live["client"]
        try:
            client.stop(sid)
        except (LS.ServiceError, TimeoutError, OSError, AttributeError) as exc:
            _say(f"{name} could not be moved here ({getattr(exc, 'message', exc)}); "
                 "it opens in the service's view.")
            return None
        # The service lets go once its worker has saved and exited: the
        # session leaves the running list (session.removed / ended).
        # Both conditions, polled: the running list drops it on the
        # service's event, and the saved file may be written a moment later.
        deadline = _time.monotonic() + _TAKE_OVER_WAIT_S
        while _time.monotonic() < deadline and (
                running_panel.running.summary(sid) or not _saved_session(sid)):
            _time.sleep(0.2)
        if running_panel.running.summary(sid) or not _saved_session(sid):
            _say(f"{name} did not finish saving in time; it is tried again in a moment.")
            return False
        return True

    def _await_chat(rec: dict) -> None:
        """A view that becomes the full chat once its session is free
        (_into_chat_when_idle). Kept by a dashboard kernel of this host
        (a closed window's): this dashboard waits for it, so the hand-over
        leaves it here rather than putting it into the service first.

        Never in a window of its own: that window's whole point is to be a
        second view of a session that stays where it is, and taking it over
        into this kernel would end it in the window the person is still
        working in.
        """
        if solo:
            return
        from delfin.dashboard import kept_agent_sessions as _K
        rec["into_chat"] = True
        rec.setdefault("await_since", __import__("time").monotonic())
        if not rec.get("kept_here") and _K.where_kept(rec["session_id"]) in ("held", "free"):
            rec["kept_here"] = True
            _K.want(rec["session_id"])
            if not view.get("exit_hook"):
                import atexit
                atexit.register(_K.on_kernel_end)
                view["exit_hook"] = True
        _transit_line(rec)

    def _transit_line(rec: dict, summary: Optional[dict] = None) -> None:
        """The line in a view on its way into the full chat: what happens
        and that typing works -- a wait never reads as a hang."""
        from delfin.dashboard import live_sessions as LS
        transit = (rec.get("refs") or {}).get("transit")
        if not callable(transit):
            return
        if not rec.get("into_chat"):
            transit("")
            return
        if summary is None:
            summary = running_panel.running.summary(rec["session_id"]) or {}
        busy = bool(summary) and LS.state_word(summary) in ("working", "needs you")
        import time as _time
        held_long = (_time.monotonic() - rec.get("await_since", _time.monotonic())
                     > _held_grace())
        window = _holders_window(rec["session_id"])
        if summary.get("host") == "dashboard" and (
                window == "open" or (not window and held_long and not busy)):
            text = ("Open in another dashboard; it moves here once that one is "
                    "closed. You can type meanwhile.")
        elif summary.get("host") == "dashboard":
            text = ("Coming over from the dashboard that was closed: it finishes "
                    "its step there, then continues here. You can type meanwhile."
                    if busy else
                    "Coming over from the dashboard that was closed; it continues "
                    "here in a moment. You can type meanwhile.")
        elif busy:
            text = ("Finishing a step in the agent service; it continues in this "
                    "dashboard right after. You can type meanwhile.")
        else:
            text = "Moving into this dashboard; a moment."
        transit(text)

    def _holders_window(sid: str) -> str:
        """Whether the dashboard kernel that writes ``sid`` still has a
        window: ``"open"``, ``"closed"``, or ``""`` when that is not known.

        Known only for a kernel on this host that named itself in the
        writer lock (``set_lock_identity``), from the record the server
        keeps of kernels without a window (``window_state``). A dashboard
        that is still open is never announced as "closed" because the view
        was opened inside a closed window's grace; when nothing is known,
        the grace decides as before.
        """
        try:
            from delfin.agent.session_store import session_lock_holder
            from delfin.dashboard import window_state
            return window_state.holder_window(session_lock_holder(sid))
        except Exception:
            return ""

    def _held_by_another_process(sid: str) -> bool:
        """Whether a live process (a service worker, another kernel) holds
        the writer lock of ``sid`` -- opened here, its chat would refuse it."""
        try:
            from delfin.agent.session_store import session_lock_holder
            return session_lock_holder(sid) is not None
        except Exception:
            return False

    def _replace_with_chat(rec: dict, how: str) -> Optional[dict]:
        """The view ``rec`` becomes the full chat, in its place, its draft
        kept. ``how``: ``"claim"`` -- taken from its kept record (its old
        kernel is gone); ``"service"`` -- taken over from the service (idle
        there); ``"record"`` -- loaded from its saved record (it ended where
        it ran). The view stays listed until the chat is there: never two
        rows, never none."""
        from delfin.dashboard import kept_agent_sessions as _K
        sid = rec["session_id"]
        name = str(rec["title_btn"].description or "") or session_label("", sid)
        workspace = rec.get("workspace") or ""
        refs = rec.get("refs") or {}
        record = None
        kept = False
        if how == "claim":
            record, why = _K.claim_here(sid)
            if record is None:
                if why:
                    rec["into_chat"] = False
                    rec.pop("kept_here", None)
                    _transit_line(rec)
                    refs.get("say", _say)(f"{name} was not resumed: {why}.")
                return None
            kept = True
            workspace = workspace or str(record.get("workspace") or "")
        elif how == "service":
            summary = running_panel.running.summary(sid) or {}
            kept = summary.get("keep") is not False
        # The service may have the session by now: the view woke it there
        # once the closed window's kernel was gone (seen 2026-11-16). It
        # lets go first; this dashboard never opens a conversation another
        # process writes (its chat would stay empty: "held by a live
        # session").
        summary = (running_panel.running.summary(sid)
                   if live["client"] is not None else None) or {}
        if how == "service" or (summary and not summary.get("host")):
            if callable(refs.get("transit")):
                refs["transit"]("Moving into this dashboard; a moment.")
            if not _take_over_from_service(sid, name):
                if record is not None:
                    _K.put_back(record)
                _transit_line(rec)
                return None                     # tried again on the next tick
        if _held_by_another_process(sid):
            if record is not None:
                _K.put_back(record)
            _transit_line(rec)
            return None                         # its writer lets go first
        shown, before = view["active"] == rec["key"], view["active"]
        draft = ""
        try:
            draft = str(refs.get("draft", lambda: "")() or "")
        except Exception:
            pass
        at = sessions.index(rec) if rec in sessions else len(sessions)
        try:
            refs["close"]()
        except Exception:
            pass
        if rec in sessions:
            sessions.remove(rec)
        _forget_row(rec)
        _K.unwant(sid)
        if how == "record" and not shown:
            new = open_dormant(sid, workspace, name)
        else:
            new = open_session(workspace, sid, in_kernel=True)
        if new is None:
            if record is not None:
                _K.put_back(record)
            new = open_dormant(sid, workspace, name)
        if new in sessions:
            sessions.remove(new)
            sessions.insert(min(at, len(sessions)), new)
            stage.children = tuple(r["tab"] for r in sessions)
        new["known_title"] = name
        if new["title_btn"].description == "New session":
            new["title_btn"].description = name
        if kept and not new.get("dormant") and not keep_session_refusal():
            set_keep(new["key"], True)
        if draft.strip() and not new.get("dormant"):
            try:
                box = (new["refs"]["host_adapter"]() or {}).get("input")
                if box is not None and not str(box.value or "").strip():
                    box.value = draft
            except Exception:
                pass
        if shown:
            activate(new["key"])
        elif before and before != rec["key"] and _find(before) is not None:
            activate(before)
        _render_list()
        _persist()
        return new

    def open_dormant(sid: str, workspace: str, title: str = "", *,
                     handing_over: bool = False) -> dict:
        """A row for an open session that does not run: its name and folder,
        "not running", nothing loaded. A click loads it (_wake).

        ``handing_over``: a kept session on its way back into this
        dashboard (_step_hand_over) -- its row says so, and it becomes the
        full chat by itself, in its place, once it is free."""
        import time as _time
        key = _address_for(sid)
        name = title or session_label("", sid)
        text = (f"{name} is being handed over to this dashboard; its chat opens "
                "here in a moment." if handing_over else
                f"{name} is not running; loading it from its record.")
        tab = widgets.VBox([_classed(widgets.HTML(html.escape(text)),
                                     "delfin-session-notice")],
                           layout=widgets.Layout(display="none"))
        title_btn = _classed(widgets.Button(description=name, tooltip=(
            "Being handed over: its chat opens here in a moment" if handing_over
            else "Not running: open it (loaded from its saved record)")),
            "delfin-session-title")
        close_btn = _classed(widgets.Button(description="×", tooltip=(
            "Remove it from this list; it stays saved and can be resumed")),
            "delfin-session-close")
        info = _classed(widgets.HTML(html.escape(_display_path(workspace))),
                        "delfin-session-path")
        row = _classed(widgets.HBox([
            _classed(widgets.VBox([title_btn, info]), "delfin-session-text"), close_btn]),
            "delfin-session-item")
        rec = {"key": key, "workspace": workspace, "tab": tab, "dormant": True,
               "session_id": sid, "title_btn": title_btn, "info": info, "row": row,
               "refs": {"state": {"active_session_id": sid, "chat_messages": [],
                                  "streaming": False, "engine": None}},
               "ctx": _SessionContext(ctx, agent_workspace=workspace,
                                      initial_session_id=sid,
                                      agent_status_html=widgets.HTML(""))}
        if handing_over:
            from delfin.dashboard import kept_agent_sessions as _K
            now = _time.monotonic()
            rec["handing_over"] = True
            rec["notice_html"] = tab.children[0]
            # Held longer than a closed window's grace (and not working):
            # a dashboard that is still open has it.
            rec["held_until"] = now + _held_grace()
            rec["settle_until"] = now + _HAND_OVER_SETTLE_S
            _K.want(sid)
            if not view.get("exit_hook"):
                import atexit
                atexit.register(_K.on_kernel_end)
                view["exit_hook"] = True
        _add_close_ask(rec)
        title_btn.on_click(lambda _b, _key=key: activate(_key))
        close_btn.on_click(lambda _b, _key=key: close_session(_key))
        sessions.append(rec)
        stage.children = tuple(r["tab"] for r in sessions)
        _render_list()
        return rec

    def _not_handing_over(rec: dict, text: str = "") -> None:
        """A handing-over row becomes an ordinary not-running row."""
        from delfin.dashboard import kept_agent_sessions as _K
        rec.pop("handing_over", None)
        _K.unwant(rec["session_id"])
        _K.spawn_hand_over()              # a record left alone for this row
        name = str(rec["title_btn"].description or "")
        rec["title_btn"].tooltip = "Not running: open it (loaded from its saved record)"
        notice_html = rec.get("notice_html")
        if notice_html is not None:
            notice_html.value = html.escape(
                text or f"{name} is not running; loading it from its record.")
        _render_list()

    def _arrived(rec: dict, new: Optional[dict], shown: bool, before: str) -> None:
        """After a handing-over row became the session: on screen only if
        the row was; the session in front stays in front otherwise."""
        if new is None:
            return
        if shown:
            activate(new["key"])
        elif before and before != rec["key"] and _find(before) is not None:
            activate(before)

    def _take_kept_here(rec: dict) -> Optional[dict]:
        """A kept session whose old kernel ended, taken into this
        dashboard's full chat straight from its record -- no stop in the
        agent service on the way -- and kept again here."""
        from delfin.dashboard import kept_agent_sessions as _K
        sid = rec["session_id"]
        record, why = _K.claim_here(sid)
        if record is None:
            if why:
                _not_handing_over(rec, f"{rec['title_btn'].description} was not "
                                       f"resumed: {why}. A click loads it.")
            return None
        summary = (running_panel.running.summary(sid)
                   if live["client"] is not None else None) or {}
        if summary and not summary.get("host"):
            # The service has it by now: it lets go first.
            name = str(rec["title_btn"].description or "") or session_label("", sid)
            if not _take_over_from_service(sid, name):
                _K.put_back(record)
                return None
        if _held_by_another_process(sid):
            _K.put_back(record)               # its writer lets go first
            return None
        shown, before = view["active"] == rec["key"], view["active"]
        rec.pop("handing_over", None)
        # Its record says the old kernel is gone; the service may list the
        # session a moment longer as that kernel's -- not a reason for its view.
        new = _wake(rec, show=False, in_kernel=True)
        if new is None:
            _K.put_back(record)           # the hand-over finds it as before
            if rec in sessions:
                _not_handing_over(rec)
            return None
        if not keep_session_refusal():
            set_keep(new["key"], True)
        _arrived(rec, new, shown, before)
        return new

    def _step_hand_over(rec: dict) -> None:
        """One tick of a kept session on its way back (open_dormant with
        ``handing_over``): taken from its record once its old kernel is
        gone; taken over from the service if a hand-over put it there. In
        the middle of a turn it waits, saying so -- no second view of it in
        the meantime (the person, 2026-11-16: a message and waiting, rather
        than a view that turns into the chat and leaves duplicates). An
        ordinary not-running row when it turns out to be nowhere, or open in
        a dashboard that is still open."""
        import time as _time

        from delfin.dashboard import kept_agent_sessions as _K
        from delfin.dashboard import live_sessions as LS
        sid = rec["session_id"]
        where = _K.where_kept(sid)
        if where == "free":
            _take_kept_here(rec)
            return
        now = _time.monotonic()
        summary = (running_panel.running.summary(sid)
                   if live["client"] is not None else None) or {}
        busy = bool(summary) and LS.state_word(summary) in ("working", "needs you")
        _hand_over_notice(rec, busy)
        if where == "held":
            if busy:
                rec["held_until"] = now + _held_grace()   # the grace follows the turn
            if busy or now < rec["held_until"]:
                return                    # its old kernel still has it
            # Held long past a closed window's grace: a dashboard that is
            # still open has it. A click shows that dashboard's view.
            view.setdefault("kept_elsewhere", set()).add(sid)
            _not_handing_over(rec, f"{rec['title_btn'].description} is open in "
                                   "another dashboard; close it there to have it here, "
                                   "or click to follow it there.")
            return
        if where:
            rec["settle_until"] = now + _HAND_OVER_SETTLE_S
            return                        # a hand-over is moving it
        if busy:
            rec["settle_until"] = now + _HAND_OVER_SETTLE_S
            return                        # working in the service: after the step
        if not summary:
            if now < rec["settle_until"]:
                return                    # the service may list it any moment
            # Nowhere: not kept any more (switched off, a stop). Loaded when
            # it is clicked, as any open session that did not keep working.
            _not_handing_over(rec)
            if view["active"] == rec["key"]:
                _wake(rec)
            return
        shown, before = view["active"] == rec["key"], view["active"]
        rec.pop("handing_over", None)
        _K.unwant(sid)
        new = _wake(rec, show=False)
        if new is None:                   # not saved in time: tried again
            rec["handing_over"] = True
            _K.want(sid)
            return
        _arrived(rec, new, shown, before)

    def _held_grace() -> float:
        from delfin.dashboard.resume_server import grace_seconds
        return grace_seconds() + 60.0

    def _hand_over_notice(rec: dict, busy: bool) -> None:
        notice_html = rec.get("notice_html")
        if notice_html is None:
            return
        name = str(rec["title_btn"].description or "")
        text = (f"{name} is finishing a step; its chat opens here as soon as the "
                "step is done." if busy else
                f"{name} is being handed over to this dashboard; its chat opens "
                "here in a moment.")
        value = html.escape(text)
        if notice_html.value != value:
            notice_html.value = value

    def _wake(rec: dict, *, show: bool = True, in_kernel: bool = False) -> Optional[dict]:
        """A not-running row becomes the session: from the agent service
        when it runs there (kept, picked up there), else loaded from its
        saved record into this dashboard's full chat -- in the row's place."""
        at = sessions.index(rec) if rec in sessions else len(sessions)
        sessions.remove(rec)
        sid = rec["session_id"]
        if not in_kernel and live["client"] is not None \
                and running_panel.running.summary(sid):
            new = open_from_list(sid)
        else:
            new = open_session(rec["workspace"], sid, in_kernel=True)
        if new is None:
            sessions.insert(min(at, len(sessions)), rec)
            stage.children = tuple(r["tab"] for r in sessions)
            _render_list()
            return None
        # The session stands in the row's place now: the not-running record
        # is gone for good, so its row is closed with it.
        _forget_row(rec)
        if new in sessions:
            sessions.remove(new)
            sessions.insert(min(at, len(sessions)), new)
            stage.children = tuple(r["tab"] for r in sessions)
        # The name it was listed under, until its own chat names it.
        new["known_title"] = rec["title_btn"].description
        if new["title_btn"].description == "New session":
            new["title_btn"].description = new["known_title"]
        if show:
            activate(new["key"])
        return new

    def _into_chat_when_idle() -> None:
        """A view waiting to become the full chat (``into_chat``) does so as
        soon as its session is free: its kept record taken once the closed
        window's kernel is gone; taken over once the service has it idle;
        loaded from its record once it ended where it ran (not kept). Until
        then its line says what happens (_transit_line)."""
        import time as _time

        from delfin.dashboard import kept_agent_sessions as _K
        from delfin.dashboard import live_sessions as LS
        for rec in [r for r in sessions if r.get("live") and r.get("into_chat")]:
            sid = rec["session_id"]
            where = _K.where_kept(sid)
            if not rec.get("kept_here") and where in ("held", "free"):
                _await_chat(rec)
            if rec.get("kept_here") and where == "free":
                _replace_with_chat(rec, "claim")
                continue
            summary = (running_panel.running.summary(sid)
                       if live["client"] is not None else None) or {}
            _transit_line(rec, summary)
            if not summary:
                if where in ("held", "moving"):
                    rec["gone_since"] = None
                    continue
                since = rec.get("gone_since") or _time.monotonic()
                rec["gone_since"] = since
                if _time.monotonic() - since >= _HAND_OVER_SETTLE_S:
                    _replace_with_chat(rec, "record")
                continue
            rec["gone_since"] = None
            if summary.get("host") or LS.state_word(summary) in ("working", "needs you"):
                continue
            if live["client"] is None:
                continue
            _replace_with_chat(rec, "service")

    # -- open, close ----------------------------------------------------------

    def open_session(workspace: str = "", session_id: str = "", *,
                     in_kernel: bool = False) -> Optional[dict]:
        """Open a session working in ``workspace``; with ``session_id``, the
        saved conversation. A conversation already open is shown instead.
        In the agent service when there is one (``in_kernel``: never)."""
        sid = str(session_id or "").strip()
        if sid:
            for rec in sessions:
                if _session_id(rec) == sid:
                    activate(rec["key"])
                    return rec
            if not in_kernel and live["client"] is not None \
                    and running_panel.running.summary(sid):
                # It runs in the service (hosted by another dashboard, or a
                # worker's): opened from there, never resumed a second time.
                return open_from_list(sid)
        if len(sessions) >= _MAX_OPEN:
            _say(f"{_MAX_OPEN} sessions are open — close one first.")
            return None
        _refusal = login_node_refusal(len(sessions))
        if _refusal:
            _say(_refusal)
            return None
        in_kernel = in_kernel or not view["start_in_service"]
        if live["client"] is not None and not in_kernel:
            where = str(workspace or "").strip() or default_workspace(ctx)
            live["note"] = ""
            rec = _open_in_service(where, resume=sid)
            if rec is not None:
                return rec
            _say(live["note"] or _kernel_notice())
        elif connector is not None and not in_kernel:
            _say(_kernel_notice())
        else:
            _say("")
        key = _address_for(sid)
        where = str(workspace or "").strip() or default_workspace(ctx)
        session_ctx = _SessionContext(
            ctx,
            agent_workspace=where,
            initial_session_id=sid,
            sessions_managed=True,
            session_open_elsewhere=(
                lambda other, _key=key: _held_elsewhere(other, _key)),
            agent_engine=None,
            agent_state=None,
            agent_status_html=widgets.HTML(""),
            add_init_js=(ctx.add_init_js if not view["scripts_added"]
                         else (lambda script: None)),
            presence_key=key,
        )
        tab, refs = build(session_ctx)
        view["scripts_added"] = True
        title_btn = _classed(widgets.Button(description="New session",
                                            tooltip=where),
                             "delfin-session-title")
        close_btn = _classed(widgets.Button(description="×", tooltip=(
            "Close this session — it ends here, stays saved and can be resumed")),
            "delfin-session-close")
        info = _classed(widgets.HTML(html.escape(_display_path(where))),
                        "delfin-session-path")
        # A session in its own worktree gets a "Merge back" action: its
        # committed and uncommitted changes go to the main checkout,
        # uncommitted, for review. A conflict is said, not overwritten --
        # the worktree stays so the work is not lost.
        merge_btn = None
        if read_worktree_sidecar(where) is not None:
            merge_btn = _classed(widgets.Button(
                description="Merge back",
                tooltip=("Bring this session's changes back to the main "
                         "checkout, uncommitted, for review; a conflict is "
                         "shown, nothing overwritten")),
                "delfin-session-merge")
            merge_btn.on_click(
                lambda _b, _where=where: _merge_back(_where))
        # Rename in place, as in a file manager or an editor's tab: a
        # double click on the name or the pencil turns the name into a text
        # field of the same size with the text selected; Enter or a click
        # elsewhere keeps it, Esc leaves it. No Save/Cancel buttons -- in
        # the narrow column they only made the row scroll.
        pencil = _classed(widgets.Button(
            description="✎", tooltip="Rename (double click the name; Enter keeps, Esc leaves)"),
            "delfin-session-close")
        pencil.add_class("delfin-session-rename-btn")
        name_edit = widgets.Text(continuous_update=False,
                                 placeholder="Name (empty: its first message)")
        name_edit.add_class("delfin-session-rename-input")
        # Esc clicks this (the page script); it is never shown.
        name_cancel = _classed(widgets.Button(
            description="", layout=widgets.Layout(display="none")),
            "delfin-live-rename-cancel")
        rename_box = _classed(widgets.HBox(
            [name_edit, name_cancel],
            layout=widgets.Layout(display="none")), "delfin-session-rename")
        rename_box.add_class("delfin-live-rename")
        row = _classed(widgets.HBox([
            _classed(widgets.VBox([title_btn, rename_box, info]),
                     "delfin-session-text"),
            *([merge_btn] if merge_btn else []), pencil, close_btn]),
            "delfin-session-item")
        rec = {"key": key, "workspace": where, "tab": tab, "refs": refs or {},
               "ctx": session_ctx, "title_btn": title_btn, "info": info,
               "row": row, "merge_btn": merge_btn}
        _add_close_ask(rec)
        try:
            from delfin.dashboard import kept_agent_sessions as _K
            rec["kept"] = bool(sid and _K.is_armed(sid))
            if rec["kept"]:
                rec["kept_id"] = sid
                _arm_kept(rec)              # held by this kernel now
        except Exception:
            rec["kept"] = False
        _add_keep_switch(rec, row=(refs or {}).get("control_row"),
                         after=(refs or {}).get("stop_button"), on=rec["kept"])
        _add_own_window_link(rec, row=(refs or {}).get("control_row"),
                             after=rec.get("keep_switch"))
        editing = {"on": False}

        def _open_rename(_b=None):
            editing["on"] = True
            name_edit.value = title_btn.description \
                if title_btn.description != "New session" else ""
            title_btn.layout.display = "none"
            rename_box.layout.display = ""

        def _close_rename(_b=None):
            editing["on"] = False
            rename_box.layout.display = "none"
            title_btn.layout.display = ""

        def _keep_name(change=None, _key=key):
            # The typed name arrives as the value (continuous_update=False:
            # on Enter or blur) -- AFTER the Enter event, so the name is
            # kept from the value, never from the submit.
            if not editing["on"]:
                return
            rename_session(_key, name_edit.value)
            _close_rename()

        def _enter_pressed(_w=None):
            # Enter with the name unchanged brings no value: close then.
            def _late():
                if editing["on"]:
                    _keep_name()
            t = threading.Timer(0.6, _late)
            t.daemon = True
            t.start()

        pencil.on_click(_open_rename)
        name_cancel.on_click(_close_rename)
        name_edit.observe(_keep_name, names="value")
        name_edit.on_submit(_enter_pressed)
        title_btn.on_click(lambda _b, _key=key: activate(_key))
        close_btn.on_click(lambda _b, _key=key: close_session(_key))
        session_ctx.agent_status_html.observe(
            lambda change, _key=key: _mirror_status(_key, change["new"]),
            names="value")
        sessions.append(rec)
        stage.children = tuple(r["tab"] for r in sessions)
        activate(key)
        refresh()
        _persist()
        return rec

    def _merge_back(where: str) -> None:
        """Merge the session worktree ``where`` is in back into its main
        checkout: said in the notice, conflicts included; a conflict leaves
        the main checkout as it was and keeps the worktree."""
        try:
            out = merge_session_worktree(where)
        except Exception as exc:
            _say(f"Merge back failed: {exc}")
            return
        if out["status"] == "ok":
            files = ", ".join(out.get("files") or []) or "no file changes"
            # This runs outside any turn, so the turn-end auto-verify that
            # follows an edit does not see these files, and the change
            # journal has no record of them -- undo_changes cannot revert
            # a merge. Saying so beats a notice that reads like success:
            # the files are here, nothing ran on them.
            _say(f"Merged back to {out.get('target')}: {files}. "
                 "Uncommitted, for review -- not checked: no tests were "
                 "run on them and undo does not cover a merge. "
                 f"See `git -C {out.get('target')} diff`.")
        elif out["status"] == "conflict":
            files = ", ".join(out.get("files") or []) or "the changed files"
            _say(f"Conflict, nothing overwritten: {files}. "
                 f"{out.get('message') or ''} The worktree is kept; "
                 "resolve it there and merge again.")
        else:
            _say(f"Merge back did not apply: {out.get('message') or 'error'}")

    def _end_on_close(rec: dict, how: str = "") -> str:
        """What x does: "asked" (a running session with Keep session on --
        the row asks: keep it running in the background, or end it),
        "kept" (it goes on in the agent service, out of this list's open
        set) or "ended" (saved, ended). Not running, not kept: ended."""
        from delfin.dashboard import kept_agent_sessions as _K
        if rec.get("handing_over"):
            # Not here yet: its row goes, the session stays kept -- the
            # hand-over resumes it in the agent service (one that left it
            # alone for this dashboard runs again).
            _K.unwant(rec["session_id"])
            _K.spawn_hand_over()
            return "kept"
        if not how and _rec_kept(rec) and _rec_running(rec):
            rec["close_ask"].layout.display = ""
            return "asked"
        sid = rec.get("session_id") if rec.get("live") else _session_id(rec)
        if how == "keep" and sid:
            if not rec.get("live") and not _hosted(rec):
                _arm_kept(rec)
                rec["_hand_over"] = sid
            return "kept"
        if rec.get("live"):
            if live["client"] is not None and rec.get("session_id"):
                try:
                    if how == "end":
                        # "End it": for every window.
                        live["client"].stop(rec["session_id"])
                    else:
                        # This view lets go; a session switched off ends
                        # once nobody else has it open.
                        live["client"].release(rec["session_id"])
                except Exception:
                    pass
            return "ended"
        for sid in {rec.get("kept_id"), _session_id(rec)} - {None, ""}:
            _K.disarm(sid)
        return "ended"

    def _release_host(rec: dict, how: str) -> bool:
        """x on a hosted session, after its tab saved and released its lock:
        the service takes it from here -- runs it on (kept, or another
        window has it open), or ends it ("End it": for every window). The
        kept record and the presence record go: a worker that takes it
        over says its own. True when it was hosted."""
        host = rec.pop("host", None)
        if host is None or not host.hosted:
            return False
        host.release(end=(how == "end"))
        from delfin.dashboard import kept_agent_sessions as _K
        for old in {rec.get("kept_id"), _session_id(rec)} - {None, ""}:
            _K.disarm(old)
        try:
            from delfin.agent import session_presence as _presence
            _presence.withdraw(rec["key"])
        except Exception:
            pass
        return True

    def close_session(key: str, how: str = "") -> None:
        """x: the session leaves the list (and the open set). Ended, saved
        -- or, with Keep session on and the choice made, kept running in
        the agent service (_end_on_close)."""
        rec = _find(key)
        if rec is None:
            return
        done = _end_on_close(rec, how)
        if done == "asked":
            return
        try:
            shutdown = rec["refs"].get("shutdown")
            if callable(shutdown):
                shutdown()
        except Exception:
            pass
        if rec.get("_hand_over"):
            from delfin.dashboard import kept_agent_sessions as _K
            _K.spawn_hand_over(only=rec["_hand_over"])     # its lock is free now
        if _release_host(rec, how) and done == "ended":
            done = "released"
        if rec.get("live") or done in ("kept", "released"):
            # Only this view goes: the session runs on in the service, its
            # worktree and its presence record are the worker's.
            sessions.remove(rec)
            _forget_row(rec)
            stage.children = tuple(r["tab"] for r in sessions)
            if sessions and view["active"] == key:
                activate(sessions[-1]["key"])
            elif not sessions:
                view["active"] = ""
            _render_list()
            running_panel.render()
            _persist()
            _refresh_resume_options()
            return
        try:
            from delfin.agent import session_presence as _presence
            _presence.withdraw(key)
        except Exception:
            pass
        # Release the session's own worktree if it is spare. After the
        # shutdown above, so a background job that was holding the tree has
        # been asked to stop first; and after withdraw, so the presence
        # record is already gone when the decision is made. A tree with
        # changes or with jobs still in it is kept and said so -- the
        # decision is exit_worktree's, not this function's.
        try:
            _rel = release_session_worktree(rec.get("workspace") or "")
            if _rel.get("kept"):
                _say(f"The worktree was kept: {_rel['kept']}")
        except Exception:
            pass
        sessions.remove(rec)
        _forget_row(rec)
        stage.children = tuple(r["tab"] for r in sessions)
        if not sessions:
            open_session()
            return
        if view["active"] == key:
            activate(sessions[-1]["key"])
        _render_list()
        _persist()
        _refresh_resume_options()

    # -- keeping the list current --------------------------------------------

    def refresh() -> None:
        """Titles, the working marker, the shared engine for the Activity
        tab, and the remembered list once a session has an id."""
        changed = False
        _reconnect()
        if live["client"] is not None:
            running_panel.render()        # the ages; the rows follow events
        try:
            _into_chat_when_idle()
        except Exception:
            pass
        for rec in list(sessions):
            if rec.get("handing_over"):
                try:
                    _step_hand_over(rec)
                except Exception:
                    pass
                continue
            if rec.get("dormant"):
                # Not running here. One that runs in the service now (a kept
                # session handed over a moment ago) is picked up as it is.
                if live["client"] is not None and \
                        running_panel.running.summary(rec["session_id"]):
                    _wake(rec)
                continue
            if rec.get("live"):
                # The service's session: named, announced and messaged by
                # its worker; its view follows the service's events.
                _on_live_change(rec["key"])
                continue
            state = _state(rec)
            sid_now = _session_id(rec)
            if rec.get("chosen_title") and sid_now:
                # A name given before the session had an id goes where the
                # save reads it as soon as there is one.
                state.setdefault("_messenger_titles", {})[sid_now] = \
                    rec.pop("chosen_title")
            label = rec.get("chosen_title") or _session_title(state, sid_now)
            if label == "New session" and rec.get("known_title"):
                label = rec["known_title"]
            if rec["title_btn"].description != label:
                rec["title_btn"].description = label
            _mark(rec)
            sid = _session_id(rec)
            if sid != rec.get("remembered_id"):
                rec["remembered_id"] = sid
                changed = True
            try:
                _host_rec(rec)
            except Exception:
                pass
            if _hosted(rec):
                _follow_service_keep(rec)
            if rec.get("kept") and sid and (sid != rec.get("kept_id")
                                            or label != rec.get("kept_title")):
                try:
                    _arm_kept(rec)
                except Exception:
                    pass
            _refresh_row_info(rec)
            try:
                from delfin.agent import session_presence as _presence
                _presence.announce(rec["key"], session_id=sid,
                                   title=_session_title(state, sid),
                                   workspace=rec["workspace"], surface="dashboard")
            except Exception:
                pass
            # Messages from other sessions, for every open session -- also
            # one that has not built an engine yet.
            try:
                deliver = rec["refs"].get("deliver_messages")
                if callable(deliver):
                    deliver()
            except Exception:
                pass
        active = _find(view["active"])
        if active is not None:
            try:
                ctx.agent_engine = _state(active).get("engine")
            except Exception:
                pass
        if changed:
            _persist()

    def _refresh_elsewhere() -> None:
        """Name the sessions open on other machines: the stop below reaches
        them, and nothing else on this page does."""
        try:
            import socket as _socket

            from delfin.agent import session_presence as _presence
            here = _socket.gethostname()
            counts: dict[str, int] = {}
            for record in _presence.open_sessions():
                host = str(record.get("host") or "")
                if host and host != here:
                    short = host.split(".")[0]
                    counts[short] = counts.get(short, 0) + 1
        except Exception:
            counts = {}
        elsewhere_note.value = (
            "Also open on other login nodes: " + html.escape(", ".join(
                f"{n} on {h}" for h, n in sorted(counts.items())))
            if counts else "")

    # The loop's state. ``tick_lock`` is held for a whole tick and by the
    # stop, so a stop either precedes a tick (which then does nothing) or
    # waits for it, and no tick reschedules after a stop. Reentrant: a stop
    # called from inside a tick (a refresh that closes the panel) must not
    # wait for itself.
    loop = {"stopped": False, "timer": None,
            "tick_lock": threading.RLock()}

    def _tick() -> None:
        with loop["tick_lock"]:
            if loop["stopped"]:
                return
            try:
                refresh()
                import time as _time
                if _time.monotonic() >= view["resume_at"]:
                    view["resume_at"] = _time.monotonic() + _RESUME_REFRESH_S
                    _refresh_resume_options()
                    _refresh_elsewhere()
            except Exception:
                pass
            finally:
                if not loop["stopped"]:
                    timer = threading.Timer(_REFRESH_S, _tick)
                    timer.daemon = True
                    timer.start()
                    loop["timer"] = view["timer"] = timer

    def stop_refresh() -> None:
        """End this list's refresh loop: no tick runs after it returns.
        Idempotent; called from inside a tick it marks the stop and the
        tick does not reschedule."""
        loop["stopped"] = True
        running_panel.detach()
        timer = loop["timer"]
        if timer is not None:
            timer.cancel()
        with loop["tick_lock"]:
            pass
        # A timer that fired before the cancel returns at once (stopped);
        # joined so no thread of this loop is left when the stop returns.
        timer = loop["timer"]
        if timer is not None and timer is not threading.current_thread():
            timer.join(timeout=5.0)
        with _REFRESH_LOOPS_LOCK:
            if _REFRESH_LOOPS.get(id(ctx)) is stop_refresh:
                del _REFRESH_LOOPS[id(ctx)]

    # -- controls ---------------------------------------------------------------

    def _suggest_worktree(_change=None) -> None:
        """Offer a worktree inside a git repository, and pre-select it when
        another open session already works in that repository."""
        where = str(workdir_box.value or "").strip()
        # A held session worktree is left out of workspace_choices; typed
        # here, it is named with the reason, so the missing entry is not a
        # silent one.
        try:
            held = session_worktree_state(where)
        except Exception:
            held = {"is_worktree": False, "holder": "", "why": ""}
        if held.get("is_worktree") and held.get("why"):
            own_worktree_box.layout.display = "none"
            own_worktree_box.value = False
            worktree_hint.value = (
                "<div style='font-size:10px;color:#546e7a'>Not offered as a "
                "start folder: this session worktree is held -- "
                f"{html.escape(held['why'])}. Choose another directory.</div>")
            return
        try:
            from delfin.agent import session_presence as _presence
            in_repo = bool(where) and bool(_presence.repository_of(where)["root"])
            busy = _presence.in_same_repository(where) if in_repo else []
        except Exception:
            in_repo, busy = False, []
        own_worktree_box.layout.display = "" if (in_repo or where) else "none"
        own_worktree_box.value = bool(busy)
        own_worktree_box.description = (OWN_WORKTREE_LABEL_IN_REPO if in_repo
                                        else OWN_WORKTREE_PLAIN_LABEL)
        if busy:
            names = ", ".join(
                session_label(r.get("title"), r.get("session_id"))
                for r in busy[:3])
            worktree_hint.value = (
                "<div style='font-size:10px;color:#546e7a'>Also working in "
                f"this repository: {html.escape(names)}. A worktree of its "
                "own keeps the two sessions apart.</div>")
        else:
            worktree_hint.value = ""

    def _on_new(_btn=None) -> None:
        # The list under the box is for typing; the browser below it opens
        # in the home directory every time -- not in the last session's
        # folder or the checkout (those are quick access) -- and the box
        # shows the home. The suggestion rows are built per render, so the
        # ones the New click drops are closed.
        replace_children(path_suggest, ())
        view["suggested"] = None
        folder_view["typed"] = None
        folder_view["at"] = ""
        _fill_quick()
        _browse(str(Path.home()))
        new_form.layout.display = ""
        new_btn.layout.display = "none"
        _suggest_worktree()

    def _on_cancel(_btn=None) -> None:
        new_form.layout.display = "none"
        new_btn.layout.display = ""

    def _refused_here(target: str) -> bool:
        """Say why *target* may not be worked in (working_boundary, the
        rule the browser and the completion follow); True when refused."""
        try:
            why = working_boundary(ctx).refusal(target)
        except Exception:
            why = "The folder could not be checked."
        if why:
            _say(f"{_short_path(target)} cannot be the working directory: "
                 f"{why} Pick a folder of your own.")
        return bool(why)

    def _on_start(_btn=None) -> None:
        where = str(workdir_box.value or "").strip()
        if where and not Path(where).expanduser().is_dir():
            _say(f"Not a directory: {where}")
            return
        target = str(Path(where).expanduser()) if where else ""
        if _refused_here(target or default_workspace(ctx)):
            return
        plain = plain_workspace(target or default_workspace(ctx)) \
            if (own_worktree_box.value
                and own_worktree_box.layout.display != "none") else False
        # A directory another LIVE session is working in is refused, not
        # silently shared. The picker is a plain filesystem listing, so a
        # worktree belonging to a running session was offered and typeable;
        # starting there makes repository_of() resolve the worktree as the
        # root and nests a worktree-of-a-worktree under it. The hint
        # already existed -- _suggest_worktree says "also working in this
        # repository" and pre-ticks the box -- but nothing refused.
        #
        # Only when no fresh worktree is being made: ticking the box means
        # a tree of one's own, which is the answer to this, not the problem.
        _fresh = (own_worktree_box.value
                  and own_worktree_box.layout.display != "none")
        if target and not _fresh:
            _holder = _live_session_in(target)
            if _holder:
                _say(f"{_short_path(target)} is already being worked in by "
                     f"an open session ({_holder}). Tick \u201cOwn "
                     f"worktree\u201d to get a checkout of your own, or "
                     f"pick another directory.")
                return
        if own_worktree_box.value and own_worktree_box.layout.display != "none":
            if plain:
                # A plain folder: making it a repository needs consent.
                # ipywidgets has no blocking dialog, so the start stops at
                # a visible confirm row in the form (question, Continue,
                # Cancel); the Start continues only after the yes, so
                # nothing is done before the consent -- the same question
                # the engine's own window asks, asked once per start.
                _say("")
                from delfin.agent import local_project as _LP
                # The previous question's row is closed, not just dropped.
                replace_children(consent_box, (widgets.HTML(
                    "<div style='font-size:11px'>"
                    f"{html.escape(_LP.consent_question(_LP.plan(target)))}"
                    "</div>"), consent_yes, consent_no))
                consent_box.layout.display = ""
                start_btn.layout.display = "none"
                return
            try:
                target = session_worktree(target or default_workspace(ctx))
            except Exception as exc:
                _say(f"No worktree was created: {exc}")
                return
        _on_cancel()
        open_session(target)

    def _on_consent_yes(_btn=None) -> None:
        """Continue after the consent row: hide it, make the folder a
        local project and start in a worktree of it."""
        _hide_consent()
        where = str(workdir_box.value or "").strip()
        target = str(Path(where).expanduser()) if where \
            else default_workspace(ctx)
        if _refused_here(target):
            return
        try:
            made = start_session_worktree(target, ask=lambda _q: True)
            target = made["path"]
        except Exception as exc:
            _say(f"No worktree was created: {exc}")
            return
        _on_cancel()
        open_session(target)

    def _hide_consent(_btn=None) -> None:
        # The row is assembled once and only hidden: Continue and Cancel are
        # permanent -- replace_children would close them, and the next Start
        # would put them back dead (widget_lifecycle closes what a swap
        # drops). The question line above them may go: it is rebuilt per
        # start, so it is dropped through replace_children, which closes it.
        replace_children(consent_box,
                         tuple(w for w in consent_box.children
                               if isinstance(w, widgets.Button)))
        consent_box.layout.display = "none"
        start_btn.layout.display = ""

    def _on_resume(change) -> None:
        sid = str(change.get("new") or "")
        if not sid:
            return
        data = _saved_session(sid) or {}
        open_session(str(data.get("workspace") or ""), sid)
        # The choice is made: the field empties and its list closes.
        resume_search.value = ""
        _refresh_resume_options()

    workdir_box.observe(_suggest_worktree, names="value")

    def _pick_folder(path: str) -> None:
        """Go into *path*: the box shows it with a trailing slash, so the
        list below becomes its sub-folders (as Tab does in a shell)."""
        workdir_box.value = str(path).rstrip("/") + "/"

    def _show_suggestions(choices: list, typed: str) -> None:
        typed_dir = typed if typed.endswith("/") else \
            (typed.rsplit("/", 1)[0] + "/" if "/" in typed else "")
        typed_dir = os.path.expanduser(typed_dir) if typed_dir else ""
        # What fits the typed path first: Tab takes the first entry, and
        # it must complete what was typed, not jump to the default folder.
        full = os.path.expanduser(typed) if typed else ""
        fits = [c for c in choices if full and str(c).startswith(full)]
        choices = fits + [c for c in choices if c not in fits]
        buttons = []
        for path in choices[:_SUGGEST_SHOWN]:
            # One line each, as a terminal lists them: a folder of the typed
            # one by its name, any other by its short path (~/..., …/x/y).
            p = str(path)
            if typed_dir and p.startswith(typed_dir) and "/" not in p[len(typed_dir):].strip("/"):
                label = p[len(typed_dir):].strip("/") + "/"
            else:
                label = _display_path(p).rstrip("/") + "/"
            b = _classed(widgets.Button(description=label, tooltip=p),
                         "delfin-path-option")
            b.on_click(lambda _b, _p=path: _pick_folder(_p))
            buttons.append(b)
        replace_children(path_suggest, buttons)

    def _refresh_folder_choices(change=None) -> None:
        """The list under the box follows what is typed, like a shell's Tab:
        the folders of the typed path, or of its parent."""
        try:
            typed = str((change or {}).get("new") if change else workdir_box.value or "")
            choices = workspace_choices(ctx, typed)
            key = (typed, tuple(choices))
            if view.get("suggested") != key:
                view["suggested"] = key
                _show_suggestions(choices, typed)
        except Exception:
            pass

    def _refresh_on_typing(change=None) -> None:
        """Typed (or Tab-completed) paths list their folders under the
        box, and the browser follows into a folder it may show; a folder
        the browser selected changes neither."""
        if view.get("browser_sets"):
            return
        typed = str((change or {}).get("new") or "").strip()
        # The page holds back a field's next update while one is on its
        # way, so the last keys typed before Enter can arrive after the
        # folder they name was opened: the box keeps the opened folder.
        opened = view.pop("opened_typed", None)
        if opened and typed == opened[0]:
            _set_box(opened[1])
            return
        _refresh_folder_choices(change)
        browser = folder_view["browser"]
        if typed and browser is not None and browser.allowed(typed, typed=True):
            # A hidden folder in the home is shown only when typed: going
            # in further from there is allowed, clicking into another not.
            folder_view["typed"] = browser.hidden_top(typed)
            real = os.path.realpath(os.path.expanduser(typed))
            if real == folder_view["at"]:
                # Still the folder shown: its rows stay (no redraw per key).
                _show_status("")
                _mark_selected()
            else:
                _browse(typed, select=False)
            return
        # A typed folder that exists but may not be shown says why (an
        # unreadable one, another account's home); a path still being
        # typed (no such folder yet) says nothing.
        why = ""
        try:
            if typed and browser is not None and os.path.isdir(
                    os.path.expanduser(typed)):
                why = browser.refusal(typed, typed=True)
        except OSError:
            why = ""
        _show_status(why)
        _mark_selected()

    workdir_box.observe(_refresh_on_typing, names="value")

    # -- the folder browser -------------------------------------------------

    folder_view: dict[str, Any] = {"browser": None, "at": "", "rows": {},
                                   "typed": None}

    def _quick_folders() -> list:
        """The quick-access folders: the ones the dashboard knows (the
        default, the agent workspace, calculations, the DELFIN checkout),
        then the latest few saved sessions worked in. Existing folders
        only, a held session worktree left out."""
        known = _known_dirs(ctx)
        recent: list = []
        try:
            from delfin.agent import session_store as _store
            rows = sorted(_store.list_sessions(limit=30) or (),
                          key=lambda r: -float(r.get("updated_at") or 0))
            recent = [r.get("workspace") for r in rows]
        except Exception:
            pass
        out: list[str] = []
        extra = 0
        for i, d in enumerate(known + recent):
            text = str(d or "").strip()
            if not text:
                continue
            try:
                text = str(Path(text).expanduser().resolve())
                if text in out or not Path(text).is_dir():
                    continue
                if session_worktree_state(text).get("why"):
                    continue
            except Exception:
                continue
            if i >= len(known):
                if extra >= 3:
                    break
                extra += 1
            out.append(text)
        return out

    def _fill_quick() -> None:
        quick = _quick_folders()
        from delfin.dashboard.folder_browser import Browser
        # Quick access is browsable only inside the home or DELFIN's own
        # directories (Browser drops the rest, a recent "/" among them).
        try:
            boundary = working_boundary(ctx)
        except Exception:
            boundary = None
        folder_view["browser"] = Browser(roots=quick, boundary=boundary)
        quick = [p for p in quick
                 if folder_view["browser"].root_of(p) is not None]
        buttons = [_classed(widgets.HTML("Quick access"),
                            "delfin-folder-quick-label")]
        for path in quick:
            name = Path(path).name or path
            b = _classed(widgets.Button(description=name,
                                        tooltip=_short_path(path)),
                         "delfin-folder-quick")
            b.on_click(lambda _b, _p=path: _browse(_p))
            buttons.append(b)
        replace_children(folder_quick, buttons)

    def _select(path: str) -> None:
        """The folder Start uses: the box shows it. Gone into a folder,
        the suggestions of what was typed are done with."""
        _set_box(path)
        # The rows were built for what was typed, so they are closed, not
        # only taken out of children.
        replace_children(path_suggest, ())
        view["suggested"] = None

    def _set_box(path: str) -> None:
        view["browser_sets"] = True
        try:
            workdir_box.value = path
        finally:
            view["browser_sets"] = False
        # No suggestion list is cleared here: a click on a row keeps the
        # list above it, so the second click of a double-click lands on
        # the row the first one did.
        _mark_selected()

    def _choose_row(button, path: str) -> None:
        """A click on a row selects it. Nothing else moves: the suggestion
        list above stays as it is, so a second click of a double-click
        lands on the row the first one did. A row of a listing that is no
        longer shown (a click that arrived after a navigation) is ignored:
        the box never names a folder the list does not show."""
        if folder_view["rows"].get(path) is not button:
            return
        _set_box(path)

    def _show_status(text: str) -> None:
        """Why the folder asked for could not be shown, under the list."""
        folder_status.value = (
            f"<span role='status'>{html.escape(text)}</span>" if text else "")
        folder_status.layout.display = "" if text else "none"

    def _show_target(_change=None) -> None:
        """The line above Start: the folder it starts in (the box)."""
        where = str(workdir_box.value or "").strip()
        shown = folder_view["at"]
        real = os.path.realpath(os.path.expanduser(where)) if where else ""
        if not where:
            text = "Start uses the default folder"
        else:
            text = (f"Start in <code title='{html.escape(where, quote=True)}'>"
                    f"{html.escape(_display_path(where))}</code>")
        folder_target.value = text
        # "Use this folder" is offered while the box names another folder
        # than the one shown.
        folder_use.disabled = not shown or real == shown

    def _mark_selected() -> None:
        want = os.path.realpath(os.path.expanduser(
            str(workdir_box.value or "").strip())) if workdir_box.value else ""
        for path, row in folder_view["rows"].items():
            if path == want:
                row.add_class("delfin-folder-selected")
            else:
                row.remove_class("delfin-folder-selected")
        folder_go.disabled = want not in folder_view["rows"]
        _show_target()

    def _browse(path: str, *, select: bool = True) -> None:
        """Show the folders in *path*; with ``select``, it is also the
        folder Start uses (a double-click, the path bar, up, quick access).
        Coming up out of a folder (up, a crumb), the row of the folder one
        came from is marked to be scrolled to (``delfin-folder-reveal``)."""
        if folder_view["browser"] is None:
            _fill_quick()
        b = folder_view["browser"]
        top = folder_view["typed"]
        real = os.path.realpath(os.path.expanduser(str(path)))
        typed = top is not None and (real == str(top)
                                     or real.startswith(str(top) + os.sep))
        shown = b.listing(path, typed=typed)
        if shown["error"]:
            # Stays where it was; says why where the person is looking.
            _say(shown["error"])
            _show_status(shown["error"])
            return
        _show_status("")
        came_from = folder_view["at"]
        folder_view["at"] = shown["path"]
        bar: list = [folder_up]
        for i, (label, where) in enumerate(shown["crumbs"]):
            if i:
                bar.append(_classed(widgets.HTML("/"), "delfin-folder-sep"))
            c = _classed(widgets.Button(description=label, tooltip=where),
                         "delfin-folder-crumb")
            c.on_click(lambda _b, _p=where: _browse(_p))
            bar.append(c)
        folder_up.disabled = shown["up"] is None
        # The crumbs are built for this bar alone; folder_go is on the page
        # either way and is kept by the swap.
        replace_children(folder_bar, tuple(bar) + (folder_go,))
        reveal = ""
        if came_from and came_from.startswith(shown["path"].rstrip(os.sep) + os.sep):
            rest = came_from[len(shown["path"].rstrip(os.sep)) + 1:]
            reveal = os.path.join(shown["path"], rest.split(os.sep, 1)[0])
        rows: dict = {}
        for name, where in shown["folders"]:
            r = _classed(widgets.Button(description="\U0001F4C1 " + name,
                                        tooltip=where), "delfin-folder-row")
            if where == reveal:
                r.add_class("delfin-folder-reveal")
            r.on_click(lambda _b, _p=where: _choose_row(_b, _p))
            rows[where] = r
        folder_view["rows"] = rows
        tail: list = []
        if not rows:
            tail.append(_classed(widgets.HTML("No sub-folders here."),
                                 "delfin-folder-empty"))
        elif shown["more"]:
            tail.append(_classed(widgets.HTML(
                "More folders than shown -- type the path above."),
                "delfin-folder-empty"))
        replace_children(folder_list, tuple(rows.values()) + tuple(tail))
        if select:
            _select(shown["path"])
        else:
            _mark_selected()

    def _on_folder_up(_btn=None) -> None:
        b = folder_view["browser"]
        up = b.up(folder_view["at"]) if b is not None and folder_view["at"] else None
        if up:
            _browse(up)

    def _on_folder_open(change) -> None:
        try:
            ask = json.loads(change.get("new") or "{}")
        except ValueError:
            return
        path = str((ask or {}).get("path") or "") if isinstance(ask, dict) else ""
        if isinstance(ask, dict) and ask.get("typed"):
            _open_typed(path)
        elif path:
            _browse(path)

    def _open_typed(path: str) -> None:
        """Enter in the box: show the typed folder (the box, the path bar
        and the list), or say why not and stay. Nothing is started."""
        typed = str(path or "").strip()
        b = folder_view["browser"]
        if not typed or b is None:
            return
        try:
            is_dir = os.path.isdir(os.path.expanduser(typed))
        except (OSError, ValueError):
            is_dir = False
        if not is_dir:
            _show_status(f"No such folder: {typed}")
            return
        why = b.refusal(typed, typed=True)
        if why:
            _show_status(why)
            return
        folder_view["typed"] = b.hidden_top(typed)
        _browse(typed)
        if folder_view["at"]:
            view["opened_typed"] = (typed, folder_view["at"])

    def _on_folder_go(_btn=None) -> None:
        """Go into the selected folder (Open: keyboard and touch)."""
        want = os.path.realpath(os.path.expanduser(
            str(workdir_box.value or "").strip())) if workdir_box.value else ""
        if want and want in folder_view["rows"]:
            _browse(want)

    def _on_folder_use(_btn=None) -> None:
        """Start in the folder shown (the selection in it is dropped)."""
        if folder_view["at"]:
            _set_box(folder_view["at"])

    folder_up.on_click(_on_folder_up)
    folder_go.on_click(_on_folder_go)
    folder_use.on_click(_on_folder_use)
    workdir_box.observe(_show_target, names="value")
    folder_open.observe(_on_folder_open, names="value")
    def _on_stop_all(_btn=None) -> None:
        """Two clicks: the first arms the button for a few seconds."""
        import time as _time
        if view.get("stop_armed_until", 0.0) < _time.monotonic():
            view["stop_armed_until"] = _time.monotonic() + _STOP_ARM_S
            stop_all_btn.description = "Click again to stop everything"
            stop_all_btn.add_class("delfin-armed")

            def _disarm() -> None:
                if view.get("stop_armed_until", 0.0) <= _time.monotonic():
                    stop_all_btn.description = "Stop all agents"
                    stop_all_btn.remove_class("delfin-armed")

            timer = threading.Timer(_STOP_ARM_S + 0.5, _disarm)
            timer.daemon = True
            timer.start()
            return
        view["stop_armed_until"] = 0.0
        stop_all_btn.disabled = True
        stop_all_btn.description = "Stopping every agent…"
        try:
            _give_emergency_stop()
        except Exception as exc:
            stop_all_btn.disabled = False
            stop_all_btn.description = "Stop all agents"
            stop_all_btn.remove_class("delfin-armed")
            _say(f"The stop could not be given: {exc}. In a terminal: "
                 "delfin-agent stop-all")
            return
        _say("Emergency stop given: every agent on every login node ends "
             "within seconds, this dashboard's too. Reload the page to "
             "start again; nothing starts on its own until you send a "
             "message yourself.")

    stop_all_btn.on_click(_on_stop_all)
    new_btn.on_click(_on_new)
    cancel_btn.on_click(_on_cancel)
    start_btn.on_click(_on_start)
    resume_search.observe(lambda _change: _refresh_resume_options(),
                          names="value")

    def _back_from_closed_window(row: dict) -> bool:
        """A session this dashboard had open when it closed, kept, whose old
        kernel has just ended (taken into the full chat at once), or that a
        hand-over is moving (its row says so, the chat follows), or that its
        old kernel holds without the service listing it. Held and listed,
        or in the service, it is left to the caller: the view laid out as
        the full chat, then the chat in its place. True when a row was made."""
        from delfin.dashboard import kept_agent_sessions as _K
        if view["start_in_service"] or solo:
            # A window of its own takes nothing over (the window it came
            # from, or the service, keeps the session); it only attaches.
            return False                # those stay in the service's view
        sid = row["session_id"]
        where = _K.where_kept(sid)
        summary = (running_panel.running.summary(sid)
                   if live["client"] is not None else None) or {}
        if not where or (where == "held" and summary):
            return False
        data = _saved_session(sid) or {}
        name = str(summary.get("name") or "") or session_display_name(data.get("title"), sid)
        workspace = (row.get("workspace") or str(summary.get("workspace") or "")
                     or str(data.get("workspace") or ""))
        rec = open_dormant(sid, workspace, name, handing_over=True)
        if where == "free":
            _take_kept_here(rec)        # its old kernel is gone: at once
        return True

    # -- start ------------------------------------------------------------------

    # A window of its own restores nothing from the list: it was opened
    # FOR one session, and a second one appearing beside it (another open
    # session of this browser, or a fresh empty one) is exactly what the
    # person did not ask for. The rows it would have restored are left to
    # the window they came from.
    rows = [] if solo else load_open_sessions()
    wanted = (str(solo or "").strip()
              or str(getattr(ctx, "initial_session_id", "") or "").strip()
              or os.environ.get("DELFIN_RESUME_SESSION", "").strip())
    if wanted == "latest":
        try:
            from delfin.agent.session_store import resume_latest
            wanted = str((resume_latest() or {}).get("session_id") or "")
        except Exception:
            wanted = ""
    if wanted and all(row["session_id"] != wanted for row in rows):
        rows.insert(0, {"session_id": wanted, "workspace": ""})
    _connect()
    front_sid = next((r["session_id"] for r in rows if r.get("front")), "")
    for row in rows[:_MAX_OPEN]:
        try:
            if _back_from_closed_window(row):
                continue
        except Exception:
            pass
        if live["client"] is not None and running_panel.running.summary(row["session_id"]):
            # The service runs it -- kept when this dashboard last closed.
            # Sessions started in the service stay there, a view on it,
            # attached only once it is on screen (a reload must not wake
            # every remembered session). Otherwise it comes back as it was:
            # in the full chat (taken over, still kept), or -- mid-turn --
            # its view first and the full chat when the turn is over.
            try:
                hosted = (running_panel.running.summary(row["session_id"]) or {}).get("host")
                if view["start_in_service"] or hosted:
                    rec = open_live(row["session_id"], row["workspace"], show=False)
                    if rec is not None and hosted:
                        _await_chat(rec)
                elif open_from_list(row["session_id"]) is None:
                    # Not saved in time: its row, and the take-over again
                    # on the next ticks -- not gone from the list.
                    data = _saved_session(row["session_id"]) or {}
                    open_dormant(row["session_id"], row["workspace"],
                                 session_display_name(data.get("title"), row["session_id"]),
                                 handing_over=True)
            except Exception:
                pass
            continue
        data = _saved_session(row["session_id"])
        if not data:
            continue                    # deleted since: nothing to reopen
        # Open when the dashboard closed, so open now: a row in its place.
        # It did not keep working (Keep session was off): "not running",
        # loaded from its saved record when it is clicked.
        try:
            open_dormant(row["session_id"],
                         row["workspace"] or str(data.get("workspace") or ""),
                         session_display_name(data.get("title"), row["session_id"]))
        except Exception:
            continue
    # Kept sessions whose kernel ended without handing them over (a killed
    # server): handed over now, by a process of their own -- after the
    # rows above, so the ones this dashboard takes back are left to it.
    try:
        from delfin.dashboard import kept_agent_sessions as _K
        if _K.pending_here():
            _K.spawn_hand_over()
    except Exception:
        pass
    if not sessions:
        # A solo window asked for one session: when that one could not be
        # opened (the service refused it, or it is gone), the window says
        # so instead of quietly handing the person a new empty session --
        # which would look like their conversation had been replaced.
        if solo:
            _say(f"Session {solo[:8]} could not be opened in this window. "
                 "It may have ended; open it again from the other window.")
        else:
            open_session()
    # The one in front when it closed is in front again, loaded; else the
    # last one.
    in_front = next((r for r in sessions if front_sid and (
        r.get("session_id") == front_sid or _session_id(r) == front_sid)), None)
    in_front = in_front or (sessions[-1] if sessions else None)
    if in_front is not None:
        activate(in_front["key"])
    if view["start_in_service"] and live["client"] is None:
        _say(_kernel_notice())
    if wanted:
        for rec in sessions:
            if _session_id(rec) == wanted:
                activate(rec["key"])
    view["restoring"] = False
    _persist()
    # Reclaim session worktrees nobody is in. AFTER the open sessions are
    # restored, so their presence records exist and a tree one of them is
    # working in reads as live -- the saved-workspace check would catch it
    # anyway, and two independent reasons to keep a tree is the right
    # number for a pass that removes directories.
    #
    # Said out loud rather than done quietly: this removes a checkout, and
    # a reader who sees a folder disappear should be able to find out from
    # the session list why.
    try:
        _swept = reclaim_orphaned_worktrees(
            (sessions[0]["workspace"] if sessions else "")
            or default_workspace(ctx))
        if _swept["released"]:
            _say(f"Reclaimed {len(_swept['released'])} worktree(s) left by "
                 f"sessions that are gone.")
    except Exception:
        pass
    with _REFRESH_LOOPS_LOCK:
        previous = _REFRESH_LOOPS.pop(id(ctx), None)
    if previous is not None:
        previous()
    with _REFRESH_LOOPS_LOCK:
        _REFRESH_LOOPS[id(ctx)] = stop_refresh
    _tick()

    return widget, {
        "open": open_session,
        "close": close_session,
        "activate": activate,
        "sessions": lambda: list(sessions),
        "active": lambda: _find(view["active"]),
        "refresh": refresh,
        "stop_refresh": stop_refresh,
        "form": {"new": new_btn, "workdir": workdir_box,
                 "folders": folder_list, "folder_bar": folder_bar,
                 "folder_up": folder_up, "folder_open": folder_open,
                 "folder_go": folder_go, "folder_use": folder_use,
                 "folder_status": folder_status,
                 "folder_target": folder_target,
                 "folder_quick": folder_quick,
                 "folder_at": lambda: folder_view["at"],
                 "own_worktree": own_worktree_box, "start": start_btn,
                 "cancel": cancel_btn, "suggest": path_suggest,
                 "consent_yes": consent_yes, "consent_no": consent_no},
        # Exported so the reclamation can be driven in a test; a pass that
        # removes directories should not be reachable only at startup.
        "reclaim_worktrees": reclaim_orphaned_worktrees,
        "notice": notice,
        "service": lambda: live["client"],
        "running": running_panel.running,
        "running_panel": running_panel,
        "open_live": open_live,
        "open_from_list": open_from_list,
        "set_keep": set_keep,
        "resume_search": resume_search,
        "resume_rows": resume_rows_box,
        "list_box": list_box,
    }
