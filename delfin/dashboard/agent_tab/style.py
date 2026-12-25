"""The agent tab's stylesheet: one ``<style>`` block, the whole chat's look.

``_AGENT_CSS`` was a section of ``delfin/dashboard/tab_agent.py``, above the
markdown renderer; it is a module of its own because it is a constant: it reads
no tab state, calls nothing, and is read whole by every page that draws the
chat (the agent tab, the live tab, the swarm tab's palette check).

It imports nothing from ``tab_agent``; ``tab_agent`` imports it, so the import
runs one way only. Every reader of the old path,
``delfin.dashboard.tab_agent._AGENT_CSS``, gets the same object: ``tab_agent``
re-imports the name.
"""

from __future__ import annotations

__all__ = ["_AGENT_CSS"]

_AGENT_CSS = """\
<style>
/* THE SCROLLPORT IS THE HOST, and that is the whole point of this pair.
   `chat_html.value` is reassigned about four times a second while the
   agent streams, and every assignment destroys and rebuilds everything
   inside the widget -- including, until 2026-10-07, the scrolling box
   itself. A fresh box starts at scrollTop 0, so the chat jumped to the
   top and was put back a frame later, four times a second: unreadable
   while generating, and reported as the window "jittering".
   The host is the widget's own element. ipywidgets replaces the CONTENT
   of .widget-html-content, never the host, so a scroll offset on the
   host is not touched by an update and there is nothing to restore. */
.delfin-agent-chat-host {
    height: max(200px, calc(100vh - 460px));
    box-sizing: border-box;
    overflow-y: auto;
    scrollbar-gutter: stable;
    overflow-anchor: none;
    padding: 10px;
    border: 1px solid #ddd;
    border-radius: 6px;
    background: #fafafa;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    font-size: 13px;
    line-height: 1.5;
}
/* THE TAB FITS THE WINDOW (2026-10-09). The chat had a fixed height of
   100vh - 460px, so every panel that appeared under it -- an approval, the
   task list, the subagents -- made the page taller than the window: the
   page scrolled, approvals sat below the fold where nobody saw them, and
   the scrollbar "shrank" each time a panel came and went. Now the tab is
   exactly as tall as the window below its own top edge (measured into
   --delfin-agent-top), the chat takes whatever the rest leaves, and the
   rows under it keep their height -- so the approval dock above the input
   is always on screen. */
.delfin-agent-root {
    height: calc(100vh - var(--delfin-agent-top, 140px) - 6px);
    /* 320, not 420: on a window under ~530px (a laptop with the browser's
       developer tools docked) the floor itself made the page scroll. */
    min-height: 320px;
    overflow-y: auto;
    box-sizing: border-box;
}
.delfin-agent-root > * { flex-shrink: 0; }
/* THE CHAT IS THE TAB (2026-10-09). Measured at 1920x1080 with the panels
   filled: the chat had been squeezed to its 160px floor by the rows that
   may not shrink. The chat frame takes the rest of the window and is
   never below 45vh; what lives at its foot -- the one-line task strip,
   approvals, questions -- sits INSIDE the box the reader is looking at,
   and the transcript above it is the part that scrolls. The panels under
   the input fold away (an accordion, closed by default). */
/* With --agent-terminal the frame shares a row with the terminal panel;
   the row then takes the frame's place in the tab. */
.delfin-agent-root > .delfin-agent-chat-row {
    flex: 1 1 0 !important;
    min-height: 45vh;
    display: flex; flex-direction: row; gap: 8px;
    align-items: stretch;
}
.delfin-agent-chat-row > .delfin-agent-chat-frame { min-width: 0; }
.delfin-agent-term-panel {
    flex: 1 1 0 !important; min-width: 0;
    display: flex; flex-direction: column;
    border: 1px solid #333; border-radius: 6px; overflow: hidden;
    background: #1e1e1e;
}
.delfin-agent-term-panel > .delfin-agent-term-head {
    flex: 0 0 auto; color: #cbd5e1; background: #111827;
    font-size: 12px; padding: 3px 10px;
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
}
.delfin-agent-term-panel > .delfin-agent-term-host {
    flex: 1 1 0 !important; min-height: 0;
}
.delfin-agent-term-host .widget-html-content,
.delfin-agent-term-host .delfin-agent-term { height: 100%; width: 100%; }
.delfin-agent-term { padding: 4px; box-sizing: border-box; }
.delfin-agent-root > .delfin-agent-chat-frame,
.delfin-agent-chat-row > .delfin-agent-chat-frame {
    flex: 1 1 0 !important;
    /* Never below 45vh while the window has room for it; on a short one
       the floor gives way to the rows outside the frame (top bar, input,
       the folded details: ~340px), so the closed layout still fits. */
    min-height: min(45vh, calc(100vh - 340px));
    display: flex;
    flex-direction: column;
    border: 1px solid #ddd;
    border-radius: 6px;
    background: #fafafa;
    overflow: hidden;
}
.delfin-agent-chat-frame > * { flex-shrink: 0; }
.delfin-agent-chat-frame > .delfin-agent-chat-host {
    flex: 1 1 0 !important;
    height: auto !important;
    /* !important: the widget carries min-height 200px inline, which made
       this rule a dead letter and the frame 200px plus its foot at least. */
    min-height: 100px !important;
    border: none;
    border-radius: 0;
}
.delfin-agent-chat-foot {
    border-top: 1px solid #e5e7eb;
    background: #f3f4f6;
    padding: 2px 10px;
    font-size: 12px;
}
/* The working line at the foot of the chat: one slim row in the frame's
   own colours, like the task line under it -- not a dark bar with its
   own margins and shadow wedged between the transcript and the foot.
   The state stays readable in the left edge and the spinner colour. */
.delfin-agent-chat-frame .delfin-agent-working {
    margin: 0; border-radius: 0; box-shadow: none;
    background: #eef2f7; color: #1f2937;
    border-top: 1px solid #e5e7eb; padding: 3px 10px; font-size: 12px;
}
.delfin-agent-chat-frame .delfin-agent-working--gated { background: #fff7e6; }
.delfin-agent-chat-frame .delfin-agent-working--queued { background: #f3f4f6; }
.delfin-agent-chat-frame .delfin-agent-working--stale { background: #fdecec; }
.delfin-agent-chat-frame .delfin-agent-working .delfin-activity-label { color: #64748b; }
.delfin-agent-chat-frame .delfin-agent-working .delfin-activity-text { color: #1f2937; }
/* The slow-phase sentence under the working line: what is slow, and Stop. */
.delfin-activity-hint {
    padding: 2px 10px 3px 10px; font-size: 12px; color: #92400e;
    background: #fffbeb; border-top: 1px solid #fde68a;
    white-space: normal;
}
/* The task line: a fold whose header is the one line, compact. */
.delfin-agent-task-strip { padding: 0 !important; }
.delfin-agent-task-strip .jupyter-widget-Collapse-header {
    padding: 2px 10px; border: none; background: transparent;
    font-size: 12px; white-space: nowrap; overflow: hidden;
    text-overflow: ellipsis;
}
.delfin-agent-task-strip .jupyter-widget-Collapse-contents {
    padding: 2px 10px 4px 26px; border: none; background: transparent;
}
/* A task row: reads as a line of the list, not as a button, until the
   pointer is on it. Colour by status as the old HTML list had it. */
.delfin-task-list .delfin-task-row {
    background: transparent; box-shadow: none; border: none;
    text-align: left; justify-content: flex-start;
    font-family: monospace; font-size: 13px; line-height: 20px;
    padding: 0 4px; margin: 0; height: auto; min-height: 20px;
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
    flex-shrink: 0;
}
.delfin-task-list .delfin-task-row:not(:disabled):hover {
    background: #e8f0fe; cursor: pointer;
}
.delfin-task-list .delfin-task-row:disabled { opacity: 1; cursor: default; }
.delfin-task-list .delfin-task-pending { color: #6b7280; }
.delfin-task-list .delfin-task-in_progress { color: #0a84ff; }
.delfin-task-list .delfin-task-blocked { color: #d97706; }
.delfin-task-list .delfin-task-completed {
    color: #28a745; text-decoration: line-through;
}
.delfin-agent-chat-frame > .delfin-agent-dock { margin: 0; }
/* What is still out -- shells, jobs, sub-agents, wake-ups -- under the
   task line. Not a chat-foot row: it stays while the reader is up in the
   history, since a running server is not about the newest output. Capped,
   so a long list scrolls in itself instead of taking the chat. */
.delfin-agent-chat-frame > .delfin-agent-background {
    border-top: 1px solid #e5e7eb; background: #f8fafc;
    padding: 2px 10px; margin: 0;
    max-height: 132px; overflow-y: auto;
}
.delfin-agent-chat-frame > .delfin-agent-dock:not(:empty) { padding: 0 6px; }
/* The task line belongs to the newest output: while the reader is up in
   the history it would sit under text it has nothing to do with. */
.delfin-agent-chat-frame:has(> .delfin-agent-chat-host[data-delfin-follow="0"]) > .delfin-agent-chat-foot {
    display: none !important;
}
/* The palette row: a filter field while the palette is open, the next
   steps when there are any, and otherwise nothing -- not an empty row. */
.delfin-agent-palette-row:not(:has(> .delfin-next-steps > *)) {
    display: none !important;
}
.delfin-agent-input-area { position: relative; overflow: visible !important; }
.delfin-agent-palette-pop {
    position: absolute !important; bottom: 100%; left: 0; z-index: 30;
    width: min(880px, 100%); background: #fff;
    border: 1px solid #d1d5db; border-radius: 6px;
    box-shadow: 0 -4px 16px rgba(0,0,0,0.12); padding: 6px;
}
/* Measured 2026-10-09: the filter field and the list are width:100% plus
   their own margin, 882px in a 878px box -- a horizontal scrollbar under
   the list. Border-box, and the list's long rows are cut, not scrolled. */
.delfin-agent-palette-pop { overflow-x: hidden !important; }
.delfin-agent-palette-pop > * { box-sizing: border-box; max-width: 100%;
    margin-left: 0 !important; margin-right: 0 !important; }
.delfin-agent-palette-pop select { overflow-x: hidden; }
/* An HTML widget with nothing in it is a full-width row of zero height
   whose margins still add gaps; it takes no place until it has content. */
.delfin-agent-root .widget-html:has(> .widget-html-content:empty) {
    display: none !important;
}
.delfin-agent-palette-pop:not(:has(> .widget-select:not([style*="display: none"]))) {
    display: none !important;
}
/* The footer row of the details: the token/mode line with the usage and
   cost run on as plain text after it -- one line, not a second box. */
.delfin-agent-status-row { flex-flow: row wrap; align-items: baseline; gap: 0 6px;
    border-top: 1px solid #333; margin-top: 4px; }
.delfin-agent-status-row div[style*="border-top"] { border-top: none !important; }
.delfin-agent-status-row .delfin-agent-status {
    border: none; background: none; padding: 0; border-radius: 0;
    font-family: monospace; font-size: 11px; color: #777;
}
.delfin-agent-status-row .delfin-agent-status::before { content: "| "; }
/* Everything below the input, folded: capped, scrolling in itself, so it
   can never push the input and the approvals out of the window. */
.delfin-agent-root > .delfin-agent-below { flex: 0 0 auto; }
/* No scroll area of its own inside the details: opened, they extend the
   tab, and the tab is the one thing that scrolls besides the chat. Lists
   that bring their own max-height (task list, tool trace) give it up. */
.delfin-agent-below-body, .delfin-agent-below-body * { max-height: none !important; }
.delfin-agent-below-body div[style*="overflow"] { overflow: visible !important; }
.delfin-agent-subfold { margin: 2px 0; }
/* Requests at the foot of the chat: one compact band, not a framed box. */
.delfin-agent-chat-frame .delfin-agent-kit-confirm:empty { display: none !important; }
.delfin-agent-chat-frame .delfin-agent-kit-confirm { margin: 0 !important; }
.delfin-agent-chat-frame .delfin-agent-request {
    border: none !important; border-top: 1px solid #dbeafe !important;
    background: #f5f9ff !important; padding: 4px 10px !important;
    margin: 0 !important;
}
/* An open request must be answerable. Measured 2026-10-09 at 1366x768: a
   KIT confirmation's buttons sat at y=723..744 under a chat frame ending at
   y=617, clipped by its overflow:hidden. While a request is open the
   transcript gives way (down to 3 lines) and the dock may shrink below its
   content, scrolling in itself, so the buttons stay inside the frame. */
.delfin-agent-chat-frame > .delfin-agent-dock {
    flex: 0 1 auto !important; min-height: 0; overflow-y: auto;
}
/* Its content keeps its height, so the overflow lands in the dock's own
   scroll area instead of spilling out of a squeezed child. */
.delfin-agent-chat-frame > .delfin-agent-dock > * { flex-shrink: 0 !important; }
.delfin-agent-chat-frame:has(.delfin-agent-request:not([style*="display: none"])) > .delfin-agent-chat-host,
.delfin-agent-chat-frame:has(.delfin-agent-kit-confirm > :not([style*="display: none"])) > .delfin-agent-chat-host {
    /* !important: the widget carries min-height 200px inline. */
    min-height: 60px !important;
}
/* A KIT confirmation takes the task line's place while it waits: it is
   the one thing to answer. A question from the agent does not (below). */
.delfin-agent-chat-frame:has(.delfin-agent-kit-confirm > :not([style*="display: none"])) > .delfin-agent-task-strip {
    display: none !important;
}
/* A request (approval, question, plan acceptance) takes the place of the
   suggestions at the foot of the chat while it is open. The task line
   stays above it: a question is often about the plan, and hiding the plan
   while it is asked left the reader without it. Read off the widgets' own
   display state, so no code path that shows or hides a request has to
   know. */
.delfin-agent-chat-frame:has(.delfin-agent-request:not([style*="display: none"])) > .delfin-agent-chat-foot:not(.delfin-agent-task-strip) {
    display: none !important;
}
/* The replaced content. Layout only -- no height, no overflow: giving it
   either would make it a second scrollport inside the first, and the
   inner one would be the one that gets destroyed again. */
.delfin-agent-chat {
    display: flex;
    flex-direction: column;
}
/* The widget's own content holds only the inert source and the tag that
   applies it (_chat_value); the shown messages are the container beside it,
   which an update does not replace. */
.delfin-agent-chat-host > .widget-html-content { display: none; }
.delfin-agent-chat-host > .delfin-agent-chat { display: flex;
    flex-direction: column; min-height: 100%; box-sizing: border-box;
    width: 100%; flex-shrink: 0; }
/* Return to the newest output. Sticky rather than absolute: the chat is its
   own scrollport, so an absolutely placed control would ride away with the
   content instead of staying within reach. Hidden while the reader is
   already at the end, so it costs no height in the common case. */
.delfin-chat-jump {
    position: sticky;
    bottom: 6px;
    z-index: 5;
    flex: 0 0 auto;
    /* Centred: at the right edge it lay over a card's own controls (the
       3D viewer's Fullscreen button) whenever the reader scrolled up. */
    align-self: center;
    margin: -4px auto 0 auto;
    padding: 3px 10px;
    border: 1px solid #475569;
    border-radius: 999px;
    background: rgba(30, 41, 59, 0.92);
    color: #e2e8f0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    font-size: 11.5px;
    line-height: 1.6;
    cursor: pointer;
    box-shadow: 0 1px 4px rgba(0,0,0,0.25);
}
.delfin-chat-jump:hover { background: rgba(51, 65, 85, 0.96); }
/* Whether it shows, and what it says, is read off two marks on the HOST,
   because the host is the element that survives a refresh. The button is
   re-inserted with every update -- four times a second while the agent
   writes -- and the mark used to be an attribute on the button itself, so
   a reader who had scrolled up watched the control vanish with each new
   content and come back a tick later when the script ran. No mark on the
   host (a page before the script has run) keeps it hidden. */
.delfin-agent-chat-host:not([data-delfin-follow="0"]) .delfin-chat-jump,
.delfin-chat-jump[hidden] { display: none !important; }
.delfin-chat-jump .delfin-chat-jump-unseen { display: none; }
.delfin-agent-chat-host[data-delfin-unseen="1"] .delfin-chat-jump .delfin-chat-jump-newest { display: none; }
.delfin-agent-chat-host[data-delfin-unseen="1"] .delfin-chat-jump .delfin-chat-jump-unseen { display: inline; }
/* Auto-growing message box: starts at 80px, grows with the text up to a
   cap, then scrolls — no more scrolling inside a tiny fixed field. */
.delfin-agent-input {
    height: auto !important;
}
/* A waiting offer, not the resting hint. Grey is what the box says when
   nobody has proposed anything; green says somebody did, and Tab takes
   it. The colour sits on the placeholder and on the border, so it reads
   at a glance without shouting over the text the user then types. */
/* The text, not the box. A pending offer must be distinguishable from
   the resting hint -- identical grey would hide that Tab has something
   to take -- but a border and a tinted background restyle the whole
   field for a line that disappears on the first keystroke. Colouring the
   placeholder itself is the smallest difference that carries the
   information. Blue rather than green: green reads as a result, and this
   is an offer.

   Bound to :placeholder-shown rather than to the class alone: the class
   says a proposal is pending, the pseudo-class says it is still visible.
   The user need not take it, and one typed character must end the
   colour with the text. Declarative for that reason -- an input listener
   doing the same is a second copy of the condition. */
/* "Tab" badge in the corner of the box while a suggestion waits in it
   and nothing is typed; gone with the first character. */
.delfin-agent-input-suggests { position: relative; }
.delfin-agent-input-suggests:has(textarea:placeholder-shown)::after {
    content: "Tab ⇥ take";
    position: absolute; right: 8px; top: 6px; pointer-events: none;
    font-size: 11px; color: #6b7280; background: #f3f4f6;
    border: 1px solid #d1d5db; border-radius: 4px; padding: 0 5px;
}
.delfin-agent-input-proposed textarea:placeholder-shown::placeholder {
    color: #1976d2 !important;
    opacity: 1;
}
/* Empty (marked from Python when a send clears it): the resting height,
   over whatever the grow script last wrote inline. */
.delfin-agent-input-empty textarea { height: 56px !important; }
.delfin-agent-input textarea {
    min-height: 56px;
    max-height: 280px;
    height: 56px;
    overflow-y: auto;
    resize: none;
    box-sizing: border-box;
    line-height: 1.4;
}
.delfin-chat-msg {
    overflow-anchor: none;
    margin-bottom: 10px;
    padding: 10px 14px;
    border-radius: 12px;
    max-width: 85%;
    word-wrap: break-word;
    /* The widget label around the chat sets 28px, which put a blank
       line's height between every line of an answer. */
    line-height: 1.5;
}
/* Consecutive tool rows sit close but never overlap: a negative margin
   here pulled a multi-line command into the row above it. */
.delfin-chat-tool + .delfin-chat-tool {
    margin-top: 4px;
}
/* A finished turn's folded steps: same card base as every message (the
   element itself carries .delfin-chat-msg), only the one-line summary
   row is styled here -- same muted tone the chat uses for its meta
   text, same cursor affordance any expandable row has. */
.delfin-chat-turn-steps > summary {
    cursor: pointer;
    color: var(--delfin-chat-muted, #64748b);
    font-size: 12px;
    line-height: 1.5;
    user-select: none;
}
.delfin-chat-turn-steps > summary::marker {
    color: var(--delfin-chat-muted, #64748b);
}
.delfin-chat-user {
    background: #e8f0fe;
    /* The background is fixed, so the text colour is too: inherited, it
       is the dark theme's white on a light bubble. */
    color: #0f172a;
    margin-left: auto;
    text-align: left;
    border-bottom-right-radius: 2px;
}
.delfin-chat-agent {
    background: #ffffff;
    color: #111827;
    margin-right: auto;
    border-bottom-left-radius: 2px;
    border: 1px solid #e5e7eb;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.06);
}
/* A delegated sub-agent as one card in the transcript. The bubble is the
   chat's own .delfin-chat-msg (its 12 px corner, padding, margin); these
   rules only dress the card's own rows. Full width like the system line:
   a card that is a chat message keeps the chat's flow. */
.delfin-delegate-card {
    background: #ffffff;
    color: #111827;
    margin-right: auto;
    border: 1px solid #e5e7eb;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.06);
    max-width: 100%;
    width: 100%;
    box-sizing: border-box;
}
.delfin-delegate-card .delegate-head {
    display: flex;
    align-items: baseline;
    gap: 6px;
    flex-wrap: wrap;
}
.delfin-delegate-card .delegate-state { font-weight: 600; }
.delfin-delegate-card .delegate-title { font-weight: 600; }
.delfin-delegate-card .delegate-type,
.delfin-delegate-card .delegate-model,
.delfin-delegate-card .delegate-elapsed {
    font-size: 10px;
    color: #6b7280;
}
.delfin-delegate-card .delegate-summary {
    margin: 4px 0 2px 0;
    font-size: 12px;
    color: #374151;
    white-space: pre-wrap;
}
.delfin-delegate-card .delegate-more pre {
    font-size: 11px;
    white-space: pre-wrap;
    max-height: 18em;
    overflow: auto;
}
.delfin-delegate-card .delegate-actions {
    display: flex;
    align-items: baseline;
    gap: 6px;
}
.delfin-delegate-card .delegate-actions button {
    font-size: 10px;
    padding: 1px 8px;
    cursor: pointer;
}
.delfin-delegate-card .delegate-state-word {
    font-size: 10px;
    color: #6b7280;
}
.delfin-delegate-running .delegate-state { color: #2563eb; }
.delfin-delegate-done .delegate-state { color: #15803d; }
.delfin-delegate-failed .delegate-state { color: #b91c1c; }
.delfin-delegate-stopped .delegate-state { color: #6b7280; }
.delfin-chat-system {
    background: #f3f4f6;
    margin: 4px 0;
    text-align: left;
    font-size: 11px;
    max-width: 100%;
    padding: 4px 10px;
    color: #6b7280;
    border-left: 3px solid #d1d5db;
    border-radius: 0 4px 4px 0;
    font-family: 'SF Mono', 'Consolas', 'Monaco', monospace;
    white-space: pre-wrap;
    word-break: break-all;
}
/* `!` output as a terminal shows it: columns kept, wide lines scroll
   inside the block rather than the page, long output scrolls inside a
   bounded height. */
.delfin-shell-run { white-space: normal; color: #374151; }
.delfin-shell-cmd { font-weight: 600; margin-bottom: 2px; }
.delfin-shell-run pre.delfin-shell-out {
    white-space: pre;
    word-break: normal;
    overflow: auto;
    max-height: 32em;
    margin: 2px 0;
    padding: 4px 6px;
    background: #ffffff;
    border: 1px solid #e5e7eb;
    border-radius: 3px;
    font-family: 'SF Mono', 'Consolas', 'Monaco', monospace;
    font-size: 11px;
    line-height: 1.35;
}
.delfin-shell-run pre.delfin-shell-err { color: #b91c1c; }
.delfin-shell-label, .delfin-shell-exit, .delfin-shell-note {
    font-size: 10px; color: #6b7280;
}
.delfin-chat-tool {
    background: transparent;
    color: #9ca3af;
    margin: 0;
    padding: 0 10px;
    font-size: 11px;
    max-width: 100%;
    border-radius: 0;
    font-family: 'SF Mono', 'Cascadia Code', 'Consolas', monospace;
    white-space: pre-wrap;
    word-break: break-all;
    line-height: 1.4;
}
.delfin-chat-tool .tool-name { color: #6b7280; font-weight: 600; }
.delfin-chat-tool .tool-path { color: #6b7280; }
.delfin-chat-tool .tool-param { color: #9ca3af; }
.delfin-chat-tool .tool-diff-old { color: #f7768e; }
.delfin-chat-tool .tool-diff-new { color: #9ece6a; }
.delfin-chat-tool details { cursor: pointer; }
.delfin-chat-tool details summary { display: inline; }
.delfin-chat-tool details pre {
    margin: 2px 0 0 16px;
    padding: 4px 8px;
    background: #f3f4f6;
    border-radius: 3px;
    font-size: 10px;
    color: #6b7280;
    max-height: 120px;
    overflow-y: auto;
}
.delfin-streaming-pre {
    margin: 0;
    padding: 0;
    font-family: 'SF Mono', 'Cascadia Code', 'Consolas', monospace;
    font-size: 13px;
    line-height: 1.5;
    white-space: pre-wrap;
    word-wrap: break-word;
    color: inherit;
    background: transparent;
}
/* The part of a reply still arriving reads as the reply's own text, not
   as a code block: the generic ".delfin-chat-agent pre" rule below is more
   specific than ".delfin-streaming-pre" and drew it as a dark box. */
.delfin-chat-agent pre.delfin-streaming-pre {
    background: transparent;
    color: inherit;
    padding: 0;
    margin: 0;
    border: 0;
    border-radius: 0;
    box-shadow: none;
    font-family: inherit;
    font-size: inherit;
    white-space: pre-wrap;
}
.delfin-chat-approval {
    background: #fef3c7;
    margin: 8px 0;
    text-align: left;
    font-size: 12px;
    max-width: 100%;
    padding: 10px 14px;
    border-left: 4px solid #f59e0b;
    border-radius: 0 8px 8px 0;
    color: #92400e;
    font-weight: 500;
}
.delfin-agent-approval-row {
    background: #fffbeb;
    border: 1px solid #f59e0b;
    border-radius: 8px;
    align-items: center;
    gap: 8px;
    padding: 8px 12px;
    margin: 4px 0;
    position: sticky;
    bottom: 0;
    z-index: 10;
}
.delfin-chat-handoff {
    background: #fef3c7;
    margin: 8px auto;
    text-align: center;
    font-style: italic;
    font-size: 12px;
    max-width: 70%;
    padding: 8px 12px;
    border-left: none;
    border-radius: 8px;
    color: #92400e;
}
.delfin-chat-role {
    display: block;
    font-size: 11px;
    font-weight: 600;
    color: #6b7280;
    /* The label names the speaker of the line right below it, so it sits
       tight against it. line-height matters as much as the margin here:
       the default leading on an 11px line adds its own gap on top of
       whatever margin is set. */
    line-height: 1.1;
    margin-bottom: 1px;
    text-transform: uppercase;
    letter-spacing: 0.5px;
}
.delfin-chat-agent pre {
    background: #1e1e2e;
    color: #cdd6f4;
    padding: 10px 12px;
    border-radius: 6px;
    overflow-x: auto;
    font-size: 12px;
    font-family: 'SF Mono', 'Cascadia Code', 'Fira Code', 'Consolas', monospace;
    line-height: 1.45;
    margin: 6px 0;
    border: 1px solid #313244;
}
.delfin-chat-agent pre .code-lang {
    display: block;
    font-size: 10px;
    color: #6c7086;
    margin-bottom: 4px;
    text-transform: uppercase;
    letter-spacing: 0.5px;
}
.delfin-chat-agent code {
    background: #e5e7eb;
    padding: 1px 4px;
    border-radius: 3px;
    font-size: 12px;
    font-family: 'SF Mono', 'Cascadia Code', 'Fira Code', 'Consolas', monospace;
}
.delfin-chat-agent pre code {
    background: none;
    padding: 0;
    color: inherit;
}
/* Markdown blocks inside a message (chat_markdown.py). Scoped to the
   bubble so nothing else on the page changes. */
.delfin-chat-msg p { margin: 0 0 6px 0; }
.delfin-chat-msg > :last-child,
.delfin-chat-msg li > :last-child { margin-bottom: 0; }
.delfin-chat-msg h1, .delfin-chat-msg h2, .delfin-chat-msg h3,
.delfin-chat-msg h4, .delfin-chat-msg h5, .delfin-chat-msg h6 {
    margin: 8px 0 4px 0;
    line-height: 1.3;
    font-weight: 600;
}
.delfin-chat-msg h1 { font-size: 16px; }
.delfin-chat-msg h2 { font-size: 15px; }
.delfin-chat-msg h3 { font-size: 14px; }
.delfin-chat-msg h4, .delfin-chat-msg h5, .delfin-chat-msg h6 { font-size: 13px; }
.delfin-chat-msg ul, .delfin-chat-msg ol { margin: 2px 0 6px 0; padding-left: 22px; }
.delfin-chat-msg li { margin: 1px 0; }
.delfin-chat-msg li > ul, .delfin-chat-msg li > ol { margin: 1px 0; }
.delfin-chat-msg blockquote {
    margin: 4px 0;
    padding: 2px 10px;
    border-left: 3px solid #cbd5e1;
    color: #475569;
}
.delfin-chat-msg hr { border: none; border-top: 1px solid #d1d5db; margin: 8px 0; }
.delfin-chat-msg a { color: #1d4ed8; text-decoration: underline; }
/* A table scrolls inside its own box: the bubble keeps its width and a
   ten-column table is still readable column by column. */
.delfin-md-table-wrap { overflow-x: auto; max-width: 100%; margin: 6px 0; }
.delfin-md-table {
    border-collapse: collapse;
    font-size: 12px;
    line-height: 1.4;
    background: #ffffff;
    color: #1f2937;
}
.delfin-md-table th, .delfin-md-table td {
    border: 1px solid #d1d5db;
    padding: 3px 8px;
    text-align: left;
    vertical-align: top;
    overflow-wrap: break-word;
}
.delfin-md-table th { background: #e5e7eb; font-weight: 600; white-space: nowrap; }
.delfin-md-table tbody tr:nth-child(even) td { background: #f8fafc; }
.delfin-md-table .al-r { text-align: right; }
.delfin-md-table .al-c { text-align: center; }
/* Figures in a column line up digit under digit. */
.delfin-md-table td.num { font-variant-numeric: tabular-nums; white-space: nowrap; }
.delfin-md-table code { font-size: 11px; }
/* $$ blocks: no math renderer is loaded, so the source is shown as such. */
.delfin-md-math {
    margin: 4px 0;
    padding: 4px 8px;
    background: #e5e7eb;
    border-radius: 4px;
    font-family: 'SF Mono', 'Cascadia Code', 'Consolas', monospace;
    font-size: 12px;
    white-space: pre-wrap;
}
/* Syntax highlighting (dark theme) */
.delfin-chat-agent pre .kw { color: #cba6f7; }
.delfin-chat-agent pre .str { color: #a6e3a1; }
.delfin-chat-agent pre .num { color: #fab387; }
.delfin-chat-agent pre .cmt { color: #6c7086; font-style: italic; }
.delfin-chat-agent pre .fn { color: #89b4fa; }
.delfin-chat-agent pre .op { color: #89dceb; }
.delfin-chat-agent pre .dec { color: #f9e2af; }
/* Diff highlighting */
.delfin-chat-agent pre .diff-add { color: #a6e3a1; }
.delfin-chat-agent pre .diff-del { color: #f38ba8; }
.delfin-chat-agent pre .diff-hdr { color: #89b4fa; font-weight: 600; }
.delfin-agent-queue {
    border-top: 1px solid #e5e7eb;
    background: #f8fafc;
    padding: 3px 10px;
    font-size: 12px;
    color: #374151;
}
.delfin-agent-queue-head { color: #6b7280; }
.delfin-agent-queue-row {
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
    padding-left: 4px;
}
.delfin-agent-queue-n {
    display: inline-block; min-width: 16px; text-align: center;
    border-radius: 8px; background: #e5e7eb; color: #374151;
    font-size: 11px; font-weight: 600;
}
.delfin-agent-status {
    font-size: 12px;
    color: #6b7280;
    padding: 4px 8px;
    background: #f9fafb;
    border-radius: 4px;
    border: 1px solid #e5e7eb;
}
.delfin-agent-status .mode-badge {
    display: inline-block;
    padding: 1px 8px;
    border-radius: 10px;
    background: #dbeafe;
    color: #1e40af;
    font-weight: 600;
    font-size: 11px;
    margin-right: 8px;
}
.delfin-agent-status .role-badge {
    display: inline-block;
    padding: 1px 8px;
    border-radius: 10px;
    background: #d1fae5;
    color: #065f46;
    font-weight: 600;
    font-size: 11px;
    margin-right: 8px;
}
.delfin-agent-status .backend-badge {
    display: inline-block;
    padding: 1px 8px;
    border-radius: 10px;
    background: #ede9fe;
    color: #5b21b6;
    font-weight: 600;
    font-size: 11px;
    margin-right: 8px;
}
.delfin-agent-status .tokens-info {
    color: #9ca3af;
    font-size: 11px;
}
.delfin-agent-status .gate-badge {
    display: inline-block;
    padding: 1px 8px;
    border-radius: 10px;
    font-weight: 700;
    font-size: 11px;
    margin-right: 8px;
}
.delfin-agent-status .gate-text {
    color: #92400e;
    font-size: 11px;
    font-weight: 600;
}
.delfin-cycle-inspector {
    margin: 6px 0 8px 0;
    padding: 10px 12px;
    border: 1px solid #e5e7eb;
    border-radius: 10px;
    background: linear-gradient(180deg, #ffffff 0%, #f8fafc 100%);
}
.delfin-cycle-inspector .inspector-header {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 10px;
    margin-bottom: 10px;
    flex-wrap: wrap;
}
.delfin-cycle-inspector .inspector-title {
    font-size: 12px;
    font-weight: 800;
    color: #111827;
    letter-spacing: 0.4px;
    text-transform: uppercase;
}
.delfin-cycle-inspector .inspector-meta {
    font-size: 11px;
    color: #6b7280;
}
.delfin-cycle-inspector .inspector-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 8px;
}
.delfin-cycle-actions {
    margin: 0 0 8px 0;
    padding: 6px 0 2px 0;
    gap: 8px;
    flex-wrap: wrap;
    align-items: center;
}
.delfin-cycle-actions button {
    min-width: 110px;
}
.delfin-cycle-actions-info {
    font-size: 11px;
    color: #6b7280;
    padding-left: 2px;
}
.delfin-cycle-detail-box {
    margin: 0 0 8px 0;
    padding: 10px 12px;
    border: 1px solid #e5e7eb;
    border-radius: 10px;
    background: #ffffff;
}
.delfin-cycle-detail-head {
    display: flex;
    align-items: center;
    gap: 10px;
    flex-wrap: wrap;
    margin-bottom: 8px;
}
.delfin-cycle-detail-label {
    font-size: 11px;
    font-weight: 800;
    color: #6b7280;
    text-transform: uppercase;
    letter-spacing: 0.35px;
}
.delfin-cycle-detail {
    border-top: 1px solid #e5e7eb;
    padding-top: 10px;
}
.delfin-cycle-detail .detail-title {
    font-size: 13px;
    font-weight: 800;
    color: #111827;
    margin-bottom: 4px;
}
.delfin-cycle-detail .detail-meta {
    font-size: 11px;
    color: #6b7280;
    margin-bottom: 8px;
}
.delfin-cycle-detail .detail-body {
    font-size: 12px;
    color: #1f2937;
    line-height: 1.5;
    white-space: normal;
}
.delfin-cycle-detail .detail-body pre {
    max-height: 260px;
    overflow: auto;
}
.delfin-cycle-inspector .inspector-card {
    min-height: 84px;
    padding: 10px 12px;
    border-radius: 10px;
    border: 1px solid #e5e7eb;
    background: #ffffff;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
}
.delfin-cycle-inspector .inspector-card.gate-card {
    background: #fffbeb;
    border-color: #fcd34d;
}
.delfin-cycle-inspector .inspector-card.risk-card {
    background: #fff7ed;
    border-color: #fdba74;
}
.delfin-cycle-inspector .inspector-card.retry-card {
    background: #eff6ff;
    border-color: #93c5fd;
}
.delfin-cycle-inspector .inspector-card.history-card {
    background: #f8fafc;
    border-color: #cbd5e1;
}
.delfin-cycle-inspector .card-label {
    display: block;
    margin-bottom: 6px;
    font-size: 10px;
    font-weight: 800;
    letter-spacing: 0.4px;
    text-transform: uppercase;
    color: #6b7280;
}
.delfin-cycle-inspector .card-value {
    display: block;
    font-size: 13px;
    font-weight: 700;
    color: #111827;
    line-height: 1.35;
}
.delfin-cycle-inspector .card-note {
    display: block;
    margin-top: 6px;
    font-size: 11px;
    color: #6b7280;
    line-height: 1.4;
    white-space: pre-wrap;
}
.delfin-cycle-inspector .card-list {
    margin: 6px 0 0 0;
    padding-left: 16px;
    color: #374151;
    font-size: 11px;
    line-height: 1.45;
}
.delfin-cycle-inspector .card-list li {
    margin: 0 0 4px 0;
}
.delfin-cycle-inspector .history-list {
    margin: 8px 0 0 0;
    padding: 0;
    list-style: none;
}
.delfin-cycle-inspector .history-item {
    padding: 7px 0;
    border-top: 1px solid #e5e7eb;
}
.delfin-cycle-inspector .history-item:first-child {
    border-top: none;
    padding-top: 0;
}
.delfin-cycle-inspector .history-kind {
    display: inline-block;
    margin-right: 6px;
    padding: 1px 6px;
    border-radius: 999px;
    background: #e5e7eb;
    color: #374151;
    font-size: 10px;
    font-weight: 800;
    text-transform: uppercase;
    letter-spacing: 0.35px;
}
.delfin-cycle-inspector .history-title {
    font-size: 11px;
    font-weight: 700;
    color: #111827;
}
.delfin-cycle-inspector .history-detail {
    margin-top: 4px;
    font-size: 11px;
    color: #6b7280;
    line-height: 1.4;
    white-space: pre-wrap;
}
.delfin-cycle-inspector .gate-pill {
    display: inline-block;
    margin-bottom: 6px;
    padding: 2px 8px;
    border-radius: 999px;
    font-size: 10px;
    font-weight: 800;
    letter-spacing: 0.4px;
    text-transform: uppercase;
    background: #8b5cf6;
    color: white;
}
.delfin-gate-card {
    margin: 8px 0;
    max-width: 100%;
    padding: 10px 14px;
    border-radius: 10px;
    border-left: 4px solid #9ca3af;
    background: #f9fafb;
    color: #374151;
}
.delfin-gate-card .gate-header {
    display: flex;
    align-items: center;
    gap: 8px;
    margin-bottom: 6px;
    flex-wrap: wrap;
}
.delfin-gate-card .gate-title {
    font-size: 12px;
    font-weight: 700;
}
.delfin-gate-card .gate-role {
    font-size: 11px;
    font-weight: 600;
    color: #6b7280;
    text-transform: uppercase;
    letter-spacing: 0.4px;
}
.delfin-gate-card .gate-body {
    white-space: pre-wrap;
    font-size: 12px;
    line-height: 1.45;
}
.delfin-gate-card .gate-hint {
    margin-top: 8px;
    font-size: 11px;
    color: #6b7280;
}
.delfin-gate-badge {
    display: inline-block;
    padding: 2px 8px;
    border-radius: 999px;
    font-size: 10px;
    font-weight: 800;
    letter-spacing: 0.4px;
    text-transform: uppercase;
}
.delfin-gate-risk {
    background: #fef3c7;
    border-left-color: #f59e0b;
}
.delfin-gate-risk .delfin-gate-badge {
    background: #f59e0b;
    color: #fff7ed;
}
.delfin-gate-schema {
    background: #fee2e2;
    border-left-color: #ef4444;
}
.delfin-gate-schema .delfin-gate-badge {
    background: #ef4444;
    color: white;
}
.delfin-gate-question,
.delfin-gate-plan-approval,
.delfin-gate-findings,
.delfin-gate-approval,
.delfin-gate-confidence,
.delfin-gate-conflict,
.delfin-gate-cost {
    background: #ede9fe;
    border-left-color: #8b5cf6;
}
.delfin-gate-question .delfin-gate-badge,
.delfin-gate-plan-approval .delfin-gate-badge,
.delfin-gate-findings .delfin-gate-badge,
.delfin-gate-approval .delfin-gate-badge,
.delfin-gate-confidence .delfin-gate-badge,
.delfin-gate-conflict .delfin-gate-badge,
.delfin-gate-cost .delfin-gate-badge {
    background: #8b5cf6;
    color: white;
}
.delfin-gate-partial,
.delfin-gate-goal-lock,
.delfin-gate-review {
    background: #dbeafe;
    border-left-color: #2563eb;
}
.delfin-gate-partial .delfin-gate-badge,
.delfin-gate-goal-lock .delfin-gate-badge,
.delfin-gate-review .delfin-gate-badge {
    background: #2563eb;
    color: white;
}
.delfin-agent-nokey {
    padding: 20px;
    text-align: center;
    color: #6b7280;
}
.delfin-agent-nokey code {
    background: #f3f4f6;
    padding: 2px 6px;
    border-radius: 3px;
}
@keyframes delfin-pulse {
    0%, 100% { opacity: 0.4; }
    50% { opacity: 1.0; }
}
.delfin-agent-working {
    display: flex;
    align-items: center;
    gap: 8px;
    padding: 6px 12px;
    margin: 4px 0;
    border-radius: 6px;
    background: linear-gradient(90deg, #1e293b, #334155);
    color: #e2e8f0;
    font-family: 'SF Mono', 'Cascadia Code', 'Fira Code', monospace;
    font-size: 12.5px;
    font-weight: 500;
    letter-spacing: 0.02em;
    max-width: 100%;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    box-shadow: 0 1px 3px rgba(0,0,0,0.2);
    border-left: 3px solid #60a5fa;
}
.delfin-agent-working--gated {
    background: linear-gradient(90deg, #3b2a14, #4a3a1e);
    border-left-color: #f59e0b;
}
.delfin-agent-working--gated .delfin-spinner-dot { background: #f59e0b; }
.delfin-agent-working--queued {
    background: linear-gradient(90deg, #1f2937, #374151);
    border-left-color: #94a3b8;
}
.delfin-agent-working--queued .delfin-spinner-dot { background: #94a3b8; }
.delfin-agent-working--stale {
    background: linear-gradient(90deg, #3b1414, #4a1e1e);
    border-left-color: #ef4444;
}
.delfin-agent-working--stale .delfin-spinner-dot { background: #ef4444; }
.delfin-spinner {
    display: inline-flex;
    gap: 3px;
}
.delfin-spinner-dot {
    width: 5px; height: 5px;
    border-radius: 50%;
    background: #60a5fa;
    animation: delfin-bounce 1.2s ease-in-out infinite;
}
.delfin-spinner-dot:nth-child(2) { animation-delay: 0.15s; }
.delfin-spinner-dot:nth-child(3) { animation-delay: 0.3s; }
@keyframes delfin-bounce {
    0%, 80%, 100% { opacity: 0.3; transform: scale(0.8); }
    40% { opacity: 1; transform: scale(1.2); }
}
.delfin-activity-icon {
    color: #60a5fa;
    font-size: 13px;
    min-width: 16px;
    text-align: center;
}
.delfin-activity-label {
    color: #94a3b8;
    font-size: 11px;
    text-transform: uppercase;
    letter-spacing: 0.05em;
}
.delfin-activity-text {
    color: #e2e8f0;
    overflow: hidden;
    text-overflow: ellipsis;
}
.delfin-chat-thinking {
    background: #f5f3ff;
    margin: 4px 0;
    padding: 0;
    max-width: 100%;
    border-left: 3px solid #a78bfa;
    border-radius: 0 4px 4px 0;
    font-size: 11px;
    color: #6d28d9;
}
.delfin-chat-thinking summary {
    cursor: pointer;
    padding: 4px 10px;
    font-weight: 600;
    user-select: none;
}
.delfin-chat-thinking .thinking-content {
    padding: 4px 10px 8px 10px;
    color: #5b21b6;
    font-family: 'SF Mono', 'Consolas', monospace;
    font-size: 11px;
    white-space: pre-wrap;
    word-break: break-word;
    max-height: 200px;
    overflow-y: auto;
}
/* Copy button on code blocks */
.delfin-code-wrap {
    position: relative;
}
.delfin-code-wrap .delfin-copy-btn {
    position: absolute;
    top: 4px;
    right: 4px;
    background: #45475a;
    color: #cdd6f4;
    border: 1px solid #585b70;
    border-radius: 4px;
    padding: 2px 8px;
    font-size: 10px;
    cursor: pointer;
    opacity: 0;
    transition: opacity 0.15s;
    z-index: 10;
    font-family: inherit;
}
.delfin-code-wrap:hover .delfin-copy-btn {
    opacity: 1;
}
.delfin-copy-btn.copied {
    background: #a6e3a1 !important;
    color: #1e1e2e !important;
}
/* Search highlight */
.delfin-search-hl {
    background: #fde68a;
    padding: 0 2px;
    border-radius: 2px;
}
/* Permission approval */
.delfin-chat-approval {
    background: #fef3c7;
    border: 2px solid #f59e0b;
    border-radius: 8px;
    padding: 10px 14px;
    margin: 8px 0;
    max-width: 100%;
}
.delfin-chat-approval .approval-title {
    font-weight: 700;
    color: #92400e;
    font-size: 12px;
    margin-bottom: 6px;
}
.delfin-chat-approval .approval-detail {
    font-family: 'SF Mono', 'Consolas', monospace;
    font-size: 11px;
    color: #78350f;
    white-space: pre-wrap;
    word-break: break-all;
    max-height: 120px;
    overflow-y: auto;
    margin-bottom: 8px;
}
/* Image display in chat */
.delfin-chat-agent img {
    max-width: 100%;
    max-height: 400px;
    border-radius: 6px;
    border: 1px solid #d1d5db;
    margin: 6px 0;
}
/* Agent question / interactive dialog */
.delfin-chat-question {
    background: #eff6ff;
    margin: 8px 0;
    text-align: left;
    font-size: 12px;
    max-width: 100%;
    padding: 10px 14px;
    border-left: 4px solid #3b82f6;
    border-radius: 0 8px 8px 0;
    color: #1e3a5f;
    font-weight: 500;
}
.delfin-chat-question .question-hint {
    font-size: 11px;
    color: #6b7280;
    margin-top: 6px;
    font-weight: 400;
}
.delfin-agent-question-row {
    background: #eff6ff;
    border: 1px solid #3b82f6;
    border-radius: 8px;
    flex-direction: column;
    align-items: flex-start;
    gap: 4px;
    padding: 8px 12px;
    margin: 4px 0;
}
.delfin-agent-question-row .widget-checkbox {
    margin: 0;
}
.delfin-agent-question-row .widget-checkbox label {
    font-size: 12px;
}
/* Image upload sits flush with textarea: same 80px height, content
   stacked vertically (icon over label) so nothing truncates with "...".
   Without this, FileUpload renders icon + label on one line which then
   overflows the 90px width. */
.delfin-agent-upload {
    display: flex !important;
    flex-direction: column !important;
    align-items: center !important;
    justify-content: center !important;
    padding: 4px 2px !important;
    line-height: 1.15 !important;
    font-size: 11px !important;
    white-space: normal !important;
    text-align: center !important;
    margin: 0 !important;
}
.delfin-agent-upload i.fa {
    margin: 0 0 3px 0 !important;
    font-size: 16px;
}
/* THE PRESENTATION LAYER (2026-10-22). One type face and one card language
   for the agent tab, on top of the rules above:
   - a single sans-serif stack for the chat and the input (Inter where
     installed, else the platform's UI face) at 14 px, where the chat
     mixed the Jupyter UI font, 13 px and monospace placeholders;
   - answers as white cards with a hairline and a soft shadow on a light
     slate canvas, the user's turn in a light blue -- fixed colours, so a
     dark Jupyter theme does not reach into them;
   - every card in the transcript (files, plots, molecules, formulas) with
     the same 12 px corner and shadow -- !important because their own
     HTML carries inline borders;
   - system lines in the UI face rather than monospace.
   Colours and sizes only: nothing here moves an element or changes what is
   shown. */
.delfin-agent-root {
    --delfin-ui-font: "Inter", "Segoe UI", -apple-system, BlinkMacSystemFont,
        Roboto, "Helvetica Neue", Arial, sans-serif;
}
/* The chat and the input only. The controls keep the Jupyter UI face:
   their labels and dropdowns are sized to it, and the wider Inter/Segoe
   metrics cut "Provider:" to "Provid..." (measured 2026-10-22). */
.delfin-agent-root .delfin-agent-chat-host,
.delfin-agent-root .delfin-agent-input textarea {
    font-family: var(--delfin-ui-font);
}
.delfin-agent-root .delfin-agent-chat-host { font-size: 14px; line-height: 1.55; }
.delfin-agent-root > .delfin-agent-chat-frame,
.delfin-agent-chat-row > .delfin-agent-chat-frame {
    background: #f8fafc;
    border-color: #e2e8f0;
    border-radius: 12px;
}
.delfin-agent-chat-host .delfin-artifact {
    border-color: #e5e7eb !important;
    border-radius: 12px !important;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.06);
    background: #ffffff;
}
.delfin-chat-system {
    font-family: var(--delfin-ui-font);
    font-size: 12px;
    background: #f1f5f9;
    border-left-color: #cbd5e1;
    border-radius: 0 8px 8px 0;
    word-break: normal;
    overflow-wrap: anywhere;
}
.delfin-chat-role { color: #64748b; letter-spacing: 0.6px; }
.delfin-chat-tool .tool-name { color: #475569; }
.delfin-md-table { font-size: 13px; border-radius: 8px; overflow: hidden; }
.delfin-md-table th, .delfin-md-table td { border-color: #e2e8f0; padding: 5px 10px; }
.delfin-md-table th { background: #f1f5f9; color: #0f172a; }
/* The text sits inside the composer's frame without a frame of its own:
   the border, the corner and the focus ring belong to the whole box. */
.delfin-agent-root .delfin-agent-input textarea {
    font-size: 14px;
    padding: 10px 14px 4px;
    border: none;
    border-radius: 12px 12px 0 0;
    background: transparent;
    color: #0f172a;
    box-shadow: none;
}
.delfin-agent-root .delfin-agent-input textarea:focus {
    outline: none;
    box-shadow: none;
}
/* Past the 280 px cap the box scrolls: a thin rounded bar without arrow
   buttons, in the box's own colours (Chromium and Safari); Firefox takes
   the standard thin bar. */
.delfin-agent-root .delfin-agent-input textarea::-webkit-scrollbar {
    width: 8px;
}
.delfin-agent-root .delfin-agent-input textarea::-webkit-scrollbar-track {
    background: transparent;
}
.delfin-agent-root .delfin-agent-input textarea::-webkit-scrollbar-thumb {
    background: #cbd5e1; border-radius: 8px; border: 2px solid #ffffff;
}
.delfin-agent-root .delfin-agent-input textarea::-webkit-scrollbar-thumb:hover {
    background: #94a3b8;
}
.delfin-agent-root .delfin-agent-input textarea::-webkit-scrollbar-button {
    display: none;
}
@supports not selector(::-webkit-scrollbar) {
    .delfin-agent-root .delfin-agent-input textarea {
        scrollbar-width: thin; scrollbar-color: #cbd5e1 transparent;
    }
}
/* THE COMPOSER: one rounded box. The message on top; below it one row --
   commands and attach, the chips that shape the next message (permission,
   model, effort), and Send as a round button at the lower right. The
   border, the corner and the focus ring are the box's, so text, chips and
   Send read as one piece and grow together. */
.delfin-agent-root .delfin-agent-composer {
    margin: 6px 0 0 0;
    border: 1px solid #cbd5e1;
    border-radius: 12px;
    background: #ffffff;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
    transition: border-color .12s ease, box-shadow .12s ease;
    overflow: visible !important;
}
.delfin-agent-root .delfin-agent-composer:focus-within {
    border-color: #93c5fd;
    box-shadow: 0 0 0 4px rgba(59, 130, 246, 0.12),
                0 2px 8px rgba(15, 23, 42, 0.06);
}
.delfin-agent-root .delfin-agent-composer > .delfin-agent-input {
    width: 100% !important; margin: 0 !important;
}
.delfin-agent-root .delfin-agent-composer-bar {
    align-items: center !important;
    gap: 6px;
    padding: 2px 8px 8px 10px;
    flex-wrap: wrap;
    overflow: visible !important;
}
.delfin-agent-root .delfin-agent-composer-gap { flex: 1 1 auto; min-width: 0; }
/* Commands, attach and the KIT quick mode: quiet pills. */
.delfin-agent-root .delfin-agent-composer-bar > .jupyter-button,
.delfin-agent-root .delfin-agent-composer-bar .delfin-agent-upload {
    height: 28px !important; min-height: 0 !important;
    width: auto !important; margin: 0 !important;
    padding: 0 10px !important;
    border: 1px solid transparent; border-radius: 999px;
    background: transparent; color: #475569;
    font-size: 12px !important; line-height: 26px !important;
    flex-direction: row !important;
}
.delfin-agent-root .delfin-agent-composer-bar > .jupyter-button:hover,
.delfin-agent-root .delfin-agent-composer-bar .delfin-agent-upload:hover {
    background: #f1f5f9; color: #0f172a;
}
.delfin-agent-root .delfin-agent-composer-bar .delfin-agent-upload i.fa {
    margin: 0 4px 0 0 !important; font-size: 12px;
}
/* The chips: the header's dropdowns, without their label, as pills.
   The label stays in the page for assistive technology and tests. */
.delfin-agent-root .delfin-agent-chip { width: auto !important; margin: 0 !important; }
.delfin-agent-root .delfin-agent-chip > .widget-label {
    position: absolute !important; width: 1px !important; height: 1px !important;
    overflow: hidden !important; clip: rect(0 0 0 0);
}
.delfin-agent-root .delfin-agent-chip select {
    height: 28px; min-width: 0; max-width: 220px;
    padding: 0 26px 0 10px;
    border: 1px solid #e2e8f0; border-radius: 999px;
    background-color: #ffffff; color: #334155;
    font-size: 12px; cursor: pointer;
}
.delfin-agent-root .delfin-agent-chip select:hover { background-color: #f8fafc; border-color: #cbd5e1; }
.delfin-agent-root .delfin-agent-chip select:focus {
    outline: none; border-color: #93c5fd;
    box-shadow: 0 0 0 3px rgba(59, 130, 246, 0.15);
}
/* The permission chip says what the next message may do: amber for the
   widest posture, as a warning colour, not a decoration. */
.delfin-agent-root .delfin-agent-chip-perm select { padding-left: 28px !important;
    background-image: url("data:image/svg+xml;utf8,<svg xmlns='http://www.w3.org/2000/svg' width='12' height='12' viewBox='0 0 24 24' fill='none' stroke='%23475569' stroke-width='2'><path d='M12 3l8 3v6c0 5-3.5 8-8 9-4.5-1-8-4-8-9V6z'/></svg>"),
        var(--jp-widgets-dropdown-arrow);
    background-repeat: no-repeat, no-repeat;
    background-position: 10px center, right center;
    background-size: 12px 12px, 20px; }
/* Send: a round button with an arrow; its name stays "Send" for the page
   scripts, assistive technology and tests. */
.delfin-agent-root .delfin-agent-send-row { margin: 0 0 0 auto !important; }
.delfin-agent-root .delfin-agent-send-row .jupyter-button.delfin-agent-send {
    width: 34px !important; height: 34px !important; min-height: 0 !important;
    padding: 0 !important; margin: 0 !important;
    border-radius: 50% !important;
    font-size: 0 !important; color: transparent !important;
    background: #2563eb; border: none;
    display: flex !important; align-items: center; justify-content: center;
}
.delfin-agent-root .delfin-agent-send-row .jupyter-button.delfin-agent-send::before {
    content: "\\2191"; font-size: 18px; font-weight: 700; color: #ffffff;
    line-height: 1;
}
.delfin-agent-root .delfin-agent-send-row .jupyter-button.delfin-agent-send:hover { background: #1d4ed8; }
.delfin-agent-root .delfin-agent-send-row .jupyter-button.delfin-agent-send:disabled {
    background: #cbd5e1;
}
.delfin-agent-root .delfin-agent-below > .jupyter-widget-Collapse > .jupyter-widget-Collapse-header {
    border-radius: 12px; border: 1px solid #e2e8f0; background: #f8fafc;
}
.delfin-agent-root .delfin-agent-below > .jupyter-widget-Collapse.jupyter-widget-Collapse-open > .jupyter-widget-Collapse-header {
    border-radius: 12px 12px 0 0;
}
.delfin-agent-root .delfin-agent-below > .jupyter-widget-Collapse > .jupyter-widget-Collapse-contents {
    border-radius: 0 0 12px 12px; border-color: #e2e8f0;
}
.delfin-agent-chat-frame .delfin-agent-working,
.delfin-agent-chat-frame > .delfin-agent-task-strip,
.delfin-agent-chat-frame > .delfin-agent-background {
    margin: 0 8px 6px; border-radius: 8px; border: 1px solid #e2e8f0;
}
/* The transcript keeps its height while the agent works. The working line
   (one widget, with the slow-phase hint under it) lies over the
   transcript's lower edge in the same grid cell instead of taking its
   height: in a flex column the transcript went 737 -> 691 -> 657 -> 691
   -> 737 px through one turn at 1920x1080 (measured), and a reader at the
   end saw all of it move each time. The transcript keeps that much room
   below its last message for good, so at the end nothing lies under the
   line. The task line, the Background box and the docks follow in rows
   below, as before. */
.delfin-agent-root .delfin-agent-chat-frame {
    display: grid !important;
    grid-template-columns: minmax(0, 1fr);
    grid-template-rows: minmax(0, 1fr);
    grid-auto-rows: auto;
}
.delfin-agent-chat-frame > .delfin-agent-chat-host { grid-area: 1 / 1; }
.delfin-agent-chat-frame > .delfin-agent-working-slot {
    grid-area: 1 / 1; align-self: end; z-index: 3;
    /* Off the transcript's scrollbar (10 px, below) with 8 px to spare:
       across the full cell the line lay on it (field report 2026-10-22). */
    margin-right: 18px;
}
/* The transcript's scrollbar: a thin rounded bar like the input's, of a
   known width, so the working line laid over the transcript can keep off
   it. Chromium and Safari; Firefox takes its thin bar. */
.delfin-agent-chat-host::-webkit-scrollbar { width: 10px; }
.delfin-agent-chat-host::-webkit-scrollbar-track { background: transparent; }
.delfin-agent-chat-host::-webkit-scrollbar-thumb {
    background: #cbd5e1; border-radius: 8px; border: 2px solid #f8fafc;
}
.delfin-agent-chat-host::-webkit-scrollbar-thumb:hover { background: #94a3b8; }
.delfin-agent-chat-host::-webkit-scrollbar-button { display: none; }
@supports not selector(::-webkit-scrollbar) {
    .delfin-agent-chat-host { scrollbar-width: thin; scrollbar-color: #cbd5e1 transparent; }
}
.delfin-agent-chat-host .delfin-agent-chat { padding-bottom: 84px; }
/* The slow-phase hint under the working line: the same inset strip. */
.delfin-agent-chat-frame .delfin-activity-hint {
    margin: 0 8px 6px; border-radius: 8px; border: 1px solid #fde68a;
}
.delfin-agent-chat-frame:has(> .delfin-agent-working-slot .delfin-agent-working) .delfin-chat-jump {
    bottom: 84px;
}
/* On a short/narrow window the wrapped toolbar needs the room that the
   desktop transcript floor reserved. Keep the composer on screen. */
@media (max-height: 700px), (max-width: 1000px) {
    .delfin-agent-root > .delfin-agent-chat-frame,
    .delfin-agent-chat-row > .delfin-agent-chat-frame,
    .delfin-agent-root > .delfin-agent-chat-row { min-height: 60px !important; }
    .delfin-agent-root .delfin-agent-chat-frame > .delfin-agent-chat-host {
        min-height: 60px !important;
    }
}
</style>
"""
