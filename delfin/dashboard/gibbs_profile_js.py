"""Browser side of the interactive Gibbs profile: inline script, no CDN.

Everything the view runs lives in this module as a string that
:class:`delfin.dashboard.gibbs_profile_view.ProfileView` hands to the
dashboard's ``run_js`` channel. An ``ipywidgets.HTML`` value is inserted
with ``innerHTML``, so a ``<script>`` inside it never executes (see the
note at ``tab_calculations_browser.py:13057``); the script has to travel
through ``run_js``. No foreign script, no network: the page CSP and the
``pinned_cdn`` tests stay green.

The script is a pure VIEW. Zoom and pan move the SVG ``viewBox``; a drag
of a bar reports a new column order; a click reports a selection or
appends to the pathway being built. Every report goes into the hidden
``Text`` the Python side observes (``.gibbs-profile-sync`` -> its nested
``<input>``), written with the property setter and an ``input`` event --
exactly the pattern of ``molecule_viewer.py:1760-1764``.

Payload format, one gesture per write::

    order:{"seq": 3, "order": ["ref", "mid", "TS-1"]}
    select:{"seq": 4, "state": "mid"}
    pathway:{"seq": 5, "label": "A", "states": ["ref", "mid"]}
    insert:{"seq": 6, "between": ["ref", "mid"]}

Python owns the route. It decides what a gesture MEANS; the browser only
says what happened.
"""

from __future__ import annotations

#: Styles of the view; inline, no font or image from anywhere else.
PROFILE_CSS = """
.gibbs-profile-host { display: inline-block; width: 100%; }
.gibbs-profile-svg { cursor: grab; touch-action: none;
  background: #ffffff; border: 1px solid #dcdcdc; border-radius: 4px; }
.gibbs-profile-svg.gibbs-panning { cursor: grabbing; }
.gibbs-profile-svg .gibbs-bar { cursor: ew-resize; }
.gibbs-profile-svg.gibbs-pathway-mode .gibbs-bar { cursor: crosshair; }
.gibbs-profile-svg.gibbs-insert-mode .gibbs-bar { cursor: copy; }
.gibbs-profile-svg .gibbs-connector { stroke-width: 1.6; stroke-dasharray: 6 4;
  fill: none; }
.gibbs-profile-svg .gibbs-hump { stroke-width: 1.6; stroke-dasharray: 4 3;
  fill: none; }
.gibbs-profile-svg .gibbs-y-label { font-size: 12px; fill: #333333; }
.gibbs-profile-svg .gibbs-bar-label, .gibbs-profile-svg .gibbs-dg {
  font-size: 11px; fill: #222222; }
.gibbs-profile-svg .gibbs-selected { stroke: #111111; stroke-width: 2.2; }
.gibbs-pathway-bar { display: flex; gap: 6px; align-items: center;
  flex-wrap: wrap; margin: 4px 0; }
.gibbs-pathway-live { font-size: 12px; color: #444444; font-family: monospace; }
"""

#: The script, part one: state, the sync write and the viewBox helpers.
_JS_HEAD = r"""
(function () {
  "use strict";
  var SYNC_CSS = "__SYNC_CSS__";
  var svg = document.querySelector("svg.gibbs-profile-svg");
  if (!svg || svg.__delfinProfileBound) { return; }
  svg.__delfinProfileBound = true;

  // Python sends the script again after every redraw; the counter goes on
  // from the last seq it accepted, or the first gesture after a redraw
  // would carry a number Python already saw and be dropped as a replay.
  var seq = __START_SEQ__;
  var base = svg.getAttribute("viewBox");
  if (!base) {
    var w = parseFloat(svg.getAttribute("width")) || 800;
    var h = parseFloat(svg.getAttribute("height")) || 260;
    base = "0 0 " + w + " " + h;
    svg.setAttribute("viewBox", base);
  }
  var BASE = base.split(/\s+/).map(parseFloat);

  function push(kind, payload) {
    var host = document.querySelector("." + SYNC_CSS);
    var input = host ? host.querySelector("input") : null;
    if (!input) { console.error("DELFIN profile: sync input missing"); return; }
    seq = seq + 1;
    payload.seq = seq;
    var text = kind + ":" + JSON.stringify(payload);
    var proto = Object.getPrototypeOf(input);
    var desc = Object.getOwnPropertyDescriptor(proto, "value");
    if (desc && desc.set) { desc.set.call(input, text); }
    else { input.value = text; }
    input.dispatchEvent(new Event("input", { bubbles: true }));
    input.dispatchEvent(new Event("change", { bubbles: true }));
  }

  function box() {
    var v = svg.getAttribute("viewBox").split(/\s+/).map(parseFloat);
    return { x: v[0], y: v[1], w: v[2], h: v[3] };
  }
  function setBox(b) {
    svg.setAttribute("viewBox",
      b.x + " " + b.y + " " + Math.max(20, b.w) + " " + Math.max(20, b.h));
  }
  function toUser(clientX, clientY) {
    var r = svg.getBoundingClientRect();
    var b = box();
    return {
      x: b.x + (clientX - r.left) / r.width * b.w,
      y: b.y + (clientY - r.top) / r.height * b.h
    };
  }
"""

#: The script, part two: wheel zoom, drag-to-pan, drag-a-bar-to-reorder.
_JS_ZOOM = r"""
  svg.addEventListener("wheel", function (ev) {
    ev.preventDefault();
    var b = box();
    var scale = ev.deltaY > 0 ? 1.15 : (1 / 1.15);
    var nw = b.w * scale, nh = b.h * scale;
    if (nw < BASE[2] * 0.15 || nw > BASE[2] * 12) { return; }
    var p = toUser(ev.clientX, ev.clientY);
    setBox({
      x: p.x - (p.x - b.x) * scale,
      y: p.y - (p.y - b.y) * scale,
      w: nw, h: nh
    });
  }, { passive: false });

  var drag = null;
  // A drag of a bar ends with a click event; that click must NOT also be
  // reported as a selection, or one gesture would tell Python two things.
  var swallowClick = false;

  function barAt(target) {
    var node = target;
    while (node && node !== svg) {
      if (node.classList && node.classList.contains("gibbs-bar")) { return node; }
      node = node.parentNode;
    }
    return null;
  }

  svg.addEventListener("pointerdown", function (ev) {
    var bar = barAt(ev.target);
    if (!bar) {
      // A pan is a PIXEL delta: it is scaled by the viewBox at drag start
      // and by the SVG's rendered size, both read once here. Measuring the
      // pointer in user coordinates against the CURRENT viewBox instead
      // makes every move cancel part of the one before it -- the box the
      // second move reads is the box the first one already shifted -- so
      // the view travels about half the dragged distance and stutters.
      var r = svg.getBoundingClientRect();
      drag = { mode: "pan", cx: ev.clientX, cy: ev.clientY, box: box(),
               rect: { width: r.width, height: r.height } };
      svg.classList.add("gibbs-panning");
      if (svg.setPointerCapture) { svg.setPointerCapture(ev.pointerId); }
      return;
    }
    var start = toUser(ev.clientX, ev.clientY);
    if (svg.classList.contains("gibbs-pathway-mode")) { return; }
    drag = { mode: "bar", bar: bar, start: start, moved: false,
             name: bar.getAttribute("data-state"),
             x0: parseFloat(bar.getAttribute("x")) };
    if (svg.setPointerCapture) { svg.setPointerCapture(ev.pointerId); }
  });

  svg.addEventListener("pointermove", function (ev) {
    if (!drag) { return; }
    if (drag.mode === "pan") {
      setBox({ x: drag.box.x
                  - (ev.clientX - drag.cx) * drag.box.w / drag.rect.width,
               y: drag.box.y
                  - (ev.clientY - drag.cy) * drag.box.h / drag.rect.height,
               w: drag.box.w, h: drag.box.h });
      return;
    }
    var p = toUser(ev.clientX, ev.clientY);
    var dx = p.x - drag.start.x;
    if (Math.abs(dx) > 2) { drag.moved = true; }
    drag.bar.setAttribute("x", String(drag.x0 + dx));
  });

  function endDrag(ev) {
    if (!drag) { return; }
    var done = drag;
    drag = null;
    svg.classList.remove("gibbs-panning");
    swallowClick = (done.mode === "bar");
    if (done.mode === "bar" && !done.moved) {
      // A press on a bar that did not move is a click. The pointer capture
      // taken for the drag retargets the browser's own click event to the
      // SVG, so it cannot be told which bar was pressed: report it here.
      clickBar(done.bar);
      return;
    }
    if (done.mode === "pan" || !done.moved) { return; }
    var bars = Array.prototype.slice.call(svg.querySelectorAll(".gibbs-bar"));
    var me = bars.indexOf(done.bar);
    var cx = parseFloat(done.bar.getAttribute("x"));
    var slots = bars.map(function (b) { return parseFloat(b.getAttribute("x")); });
    slots.sort(function (a, b) { return a - b; });
    var target = 0;
    for (var i = 0; i < slots.length; i += 1) {
      if (cx > slots[i] - 1) { target = i; }
    }
    var names = bars.map(function (b) { return b.getAttribute("data-state"); });
    var order = names.slice();
    order.splice(me, 1);
    order.splice(Math.max(0, Math.min(order.length, target)), 0, done.name);
    push("order", { order: order });
  }

  svg.addEventListener("pointerup", endDrag);
  svg.addEventListener("pointercancel", endDrag);
"""

#: The script, part three: click (select / append to a pathway / pick the
#: two states an uncomputed TS goes between), the buttons and the exit.
_JS_CLICK = r"""
  // --- click: select a state, or append it to a pathway being built ---
  var pathwayMode = false;
  var insertMode = false;
  var pending = [];
  var pendingLabel = "A";
  var picked = [];

  function liveNode() {
    return document.querySelector(".gibbs-pathway-live");
  }
  function showPending() {
    var node = liveNode();
    if (!node) { return; }
    if (insertMode) {
      node.textContent = "Insert TS: click the two states it sits between"
        + (picked.length ? " -> " + picked.join(", ") : "");
      return;
    }
    node.textContent = pendingLabel + ": " + pending.join(" -> ");
  }

  // A hump is not a bar: it cannot be dragged into a column, selected as a
  // computed state or used as the end of an inserted TS.
  function humpAt(target) {
    var node = target;
    while (node && node !== svg) {
      if (node.classList && node.classList.contains("gibbs-hump")) {
        return node;
      }
      node = node.parentNode;
    }
    return null;
  }

  function selectBar(bar) {
    var all = svg.querySelectorAll(".gibbs-bar");
    Array.prototype.forEach.call(all, function (b) {
      b.classList.remove("gibbs-selected");
    });
    bar.classList.add("gibbs-selected");
  }

  // Two picked states ARE the whole gesture: commit as `insert`, and let
  // Python decide whether they may be joined. Nothing is drawn here, so a
  // pair Python rejects leaves the picture exactly as it was.
  function commitInsert() {
    if (picked.length !== 2 || picked[0] === picked[1]) { return; }
    var between = picked.slice();
    picked = [];
    insertMode = false;
    svg.classList.remove("gibbs-insert-mode");
    showPending();
    push("insert", { between: between });
  }

  svg.addEventListener("click", function (ev) {
    if (swallowClick) { swallowClick = false; return; }
    if (humpAt(ev.target)) { return; }
    var bar = barAt(ev.target);
    if (!bar) { return; }
    clickBar(bar);
  });

  function clickBar(bar) {
    var name = bar.getAttribute("data-state");
    if (!name) { return; }
    if (insertMode) {
      if (picked.length >= 2) {
        picked = [];
        svg.querySelectorAll(".gibbs-selected").forEach(function (b) {
          b.classList.remove("gibbs-selected");
        });
      }
      picked.push(name);
      bar.classList.add("gibbs-selected");
      showPending();
      if (picked.length === 2) { commitInsert(); }
      return;
    }
    if (!pathwayMode) {
      selectBar(bar);
      push("select", { state: name });
      return;
    }
    pending.push(name);
    bar.classList.add("gibbs-selected");
    showPending();
  }

  // The buttons are Python widgets; they set a CSS class on the SVG and the
  // live text here, so the two halves agree without a second channel.
  window.__delfinProfile = {
    setMode: function (on, label) {
      pathwayMode = !!on;
      insertMode = false;
      picked = [];
      pending = [];
      pendingLabel = label || "A";
      if (pathwayMode) { svg.classList.add("gibbs-pathway-mode"); }
      else { svg.classList.remove("gibbs-pathway-mode"); }
      showPending();
    },
    // Insert mode: clicks collect the two states an uncomputed TS goes
    // between. Python decides whether they may be joined; the browser only
    // reports the pair it saw.
    setInsert: function (on) {
      insertMode = !!on;
      pathwayMode = false;
      picked = [];
      pending = [];
      svg.classList.remove("gibbs-pathway-mode");
      if (insertMode) { svg.classList.add("gibbs-insert-mode"); }
      else { svg.classList.remove("gibbs-insert-mode"); }
      showPending();
    },
    commitInsert: commitInsert,
    insertPicked: function () { return picked.slice(); },
    commitPathway: function () {
      if (!pending.length) { return; }
      var states = pending.slice();
      var label = pendingLabel;
      pending = [];
      showPending();
      push("pathway", { label: label, states: states });
    },
    zoom: function (factor) {
      var b = box();
      var scale = 1 / factor;
      var cx = b.x + b.w / 2, cy = b.y + b.h / 2;
      setBox({ x: cx - b.w * scale / 2, y: cy - b.h * scale / 2,
               w: b.w * scale, h: b.h * scale });
    },
    reset: function () {
      svg.setAttribute("viewBox", BASE.join(" "));
    }
  };
}());
"""


def profile_js(sync_css: str = 'gibbs-profile-sync',
               start_seq: int = 0) -> str:
    """The script ``ProfileView`` sends through ``run_js``.

    ``sync_css`` names the class of the hidden ``Text`` whose nested
    ``<input>`` receives the payloads. ``start_seq`` is the highest seq
    Python has accepted: the script's first gesture carries the next one.
    Pure string assembly: the browser is never contacted here, so the
    string can be asserted on any machine.
    """
    return (_JS_HEAD.replace('__SYNC_CSS__', sync_css)
            .replace('__START_SEQ__', str(max(0, int(start_seq))))
            + _JS_ZOOM + _JS_CLICK)


def profile_page_css() -> str:
    """The stylesheet text, as one ``<style>`` body."""
    return PROFILE_CSS.strip()


def pathway_mode_js(on: bool, label: str = '') -> str:
    """Enter or leave pathway mode in the bound SVG (Python button -> page).

    A tiny wrapper around ``__delfinProfile.setMode``: the buttons are
    Python widgets, so they have to reach the same object the script built.
    """
    return ('(function(){var p=window.__delfinProfile;'
            'if(p){p.setMode(%s,%s);}})();'
            % ('true' if on else 'false', _json_literal(label)))


def insert_mode_js(on: bool) -> str:
    """Enter or leave insert mode in the bound SVG (Python button -> page)."""
    return ('(function(){var p=window.__delfinProfile;'
            'if(p){p.setInsert(%s);}})();' % ('true' if on else 'false'))


def commit_insert_js() -> str:
    """Report the two states clicked in insert mode, if there are two."""
    return ('(function(){var p=window.__delfinProfile;'
            'if(p){p.commitInsert();}})();')


def zoom_js(factor: float) -> str:
    """Zoom the bound SVG by ``factor`` (2 means twice as wide)."""
    return ('(function(){var p=window.__delfinProfile;'
            'if(p){p.zoom(%s);}})();' % repr(float(factor)))


def reset_js() -> str:
    """Return the bound SVG to its original viewBox."""
    return '(function(){var p=window.__delfinProfile;if(p){p.reset();}})();'


def _json_literal(text: str) -> str:
    """A JS string literal, JSON-quoted so a quote in a label cannot break out.

    ``json.dumps`` leaves ``</script>`` intact, and a ``run_js`` payload is
    injected into script context -- so ``</`` is written as ``<\\/``, which
    is the same string in JavaScript and can never close a tag.
    """
    import json
    return json.dumps(str(text)).replace('</', '<\\/')
