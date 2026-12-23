"""The one fullscreen every dashboard molecule viewer is shown in.

The ORCA Builder, the Calculations Browser, the Archive and the Submit tab all
put their molecule panel into the same body-level overlay and take it back out
again. The sheet that overlay is laid out by and the script that moves the
members are here, once, and each tab says what it is instead of being named in
a switch -- :func:`structure_viewer_fullscreen_kind_js` is that declaration.

This lived inside :mod:`delfin.dashboard.molecule_viewer` until the file passed
8,000 lines. Nothing about it refers to a viewer: the section has no outgoing
reference to the module it came from and no caller inside it, which is why it
could be lifted out whole. The old names still resolve from
``molecule_viewer`` -- that module re-exports them -- so every tab, test and
doc reference that reads them there keeps working.
"""

import json

# Shared fullscreen support for the ORCA Builder, Calculations Browser, and
# Remote Archive molecule viewers.  The normal widget layout is deliberately
# left untouched: only the marked viewer/header/control members are moved into
# a body-level overlay, then restored to their exact original DOM positions.
STRUCTURE_VIEWER_FULLSCREEN_CSS = r"""
/* ---- the structure editor's toolbar, wherever it is -------------------- */
/* The rule the toolbar is laid out by: every row wraps, and nothing on a row
   is wider than the row.  Those two together are what makes it impossible for
   a control to end up somewhere the user cannot press it, at any window width
   and whichever controls the chosen method and hand have left on screen.

   It is here rather than in a tab sheet because the toolbar has three homes --
   the Submit tab, the ORCA Builder, and the body-level fullscreen overlay,
   which is a child of <body> and so outside every tab's own scope.  Each tab
   used to keep the toolbar inside its column with a max-width of its own; the
   overlay is not in a tab, and there the row simply ran off the screen.

   !important throughout, and not out of habit: an ipywidgets Layout is written
   onto the element as an inline style, and no selector outranks that.  A rule
   that has to survive a widget declaring its own flex or width has to say so.

   Boxes: a nested row is one item of the row above it, and a flexbox breaks
   between items and never inside one, so a nested row that cannot wrap takes
   its whole content past the edge however wide the toolbar is.  min-width 0
   because a flex item's automatic minimum is its content -- without it the
   shrink that fits it back onto the line cannot happen. */
.delfin-structure-toolbar,
.delfin-structure-toolbar .widget-box {
    flex-wrap: wrap !important;
    min-width: 0 !important;
    max-width: 100% !important;
}
/* Controls: a ceiling of the row, so a control can be compressed by a narrow
   window but can never stick out of one. */
.delfin-structure-toolbar .jupyter-widgets {
    max-width: 100% !important;
}
/* And a floor, for the things that are read rather than aimed: a button
   compressed past its own label is no more usable than one off the screen --
   measured at 1280 px before this, Hold, Scan, Run scan and Path to saddle
   were all squeezed to 20 px stubs with nothing legible in them.  fit-content
   is the width at which the label still fits, so the label is the floor and
   the toolbar decides it rather than a number chosen here.

   Deliberately not applied to the dropdowns, the number boxes or the sliders:
   a narrowed select still opens its full menu, a number box still shows its
   value, and a slider is still a slider.  Those give way first, which is what
   leaves the room for the buttons to keep their words. */
.delfin-structure-toolbar .widget-button,
.delfin-structure-toolbar .widget-toggle-button {
    min-width: fit-content !important;
}
/* Everything from Optimise onward starts a second row, the same as in the
   Submit tab's own overlay. Flexbox cannot be told to break, so the break is
   an element that takes a whole line and no height. Hidden outside an
   overlay: the ordinary toolbar is narrow enough to wrap where it needs to on
   its own, and a forced break there would waste a row. */
/* A break that holds wherever the toolbar is drawn, unlike the one below
   it, which is for the overlay alone.  Flexbox cannot be told "break here",
   so the break is an element that takes a whole line and no height. */
.submit-row-break {
    display: block !important;
    flex: 1 0 100% !important;
    width: 100% !important;
    height: 0 !important;
    min-height: 0 !important;
    margin: 0 !important;
    padding: 0 !important;
}

.delfin-structure-fs-overlay .submit-fs-row-break {
    display: block !important;
    flex: 1 0 100% !important;
    width: 100% !important;
    height: 0 !important;
    min-height: 0 !important;
    margin: 0 !important;
    padding: 0 !important;
    border: 0 !important;
}
/* The toolbar keeps its own wrapping in the overlay rather than being
   squeezed into one line with everything else. */
.delfin-structure-fs-overlay .delfin-structure-fs-toolbar {
    flex: 0 0 auto !important;
    width: 100% !important;
    flex-wrap: wrap !important;
}
/* The gutter a notebook keeps for "Out[7]:". An Output widget is laid out as a
   table: .jp-OutputArea-child is display:table, its first cell is the prompt,
   its second holds the picture. The prompt is empty here and always will be,
   but the theme still gives its column --jp-cell-prompt-width, so the structure
   starts 64px in from its own blue frame. Measured in the running dashboard:
   64px in fullscreen, 0 in the ordinary view where the column gets squeezed
   out -- which is why it only ever looked like a fullscreen problem. */
.delfin-structure-fs-viewer .jp-OutputPrompt,
.delfin-structure-fs-viewer .jp-OutputArea-prompt,
.delfin-structure-fs-viewer .prompt,
.delfin-structure-fs-overlay .jp-OutputPrompt,
.delfin-structure-fs-overlay .jp-OutputArea-prompt,
.delfin-structure-fs-overlay .prompt {
    display: none !important;
    width: 0 !important;
    min-width: 0 !important;
    flex: 0 0 0 !important;
    padding: 0 !important;
    margin: 0 !important;
}
.delfin-structure-fs-overlay .jp-OutputArea-child {
    padding-left: 0 !important;
    margin-left: 0 !important;
}
/* A status line that exists to be moved.  The tab it belongs to keeps a second
   one that never leaves, because relocating the ordinary view's line by hand
   is a move ipywidgets knows nothing about and it did not come back.  Both
   carry the same text; this one is hidden until it is in an overlay. */
.delfin-structure-fs-overlay .delfin-structure-fs-status {
    display: block !important;
}
/* What a run is doing, written along the bottom edge of the picture instead of
   in a row above it.

   Above it, a message of a different length moved everything below: a run
   reports several times a second and the reports are not the same size, so the
   atom being aimed stepped up and down under the cursor.  A fixed row stopped
   that and spent two rows of height, empty most of the time, to do it.  Lying
   on the picture it costs no layout at all -- it grows upwards when there is
   more to say, and nothing outside it moves.

   It does not take the mouse: the structure underneath is being dragged. */
.delfin-structure-viewer-stack {
    position: relative !important;
    width: 100% !important;
    min-width: 0 !important;
}
.delfin-structure-viewer-stack > .delfin-structure-status-over {
    position: absolute !important;
    left: 10px !important;
    right: 10px !important;
    bottom: 10px !important;
    width: auto !important;
    max-height: 60% !important;
    overflow: auto !important;
    margin: 0 !important;
    padding: 4px 8px !important;
    border-radius: 4px !important;
    background: rgba(255, 255, 255, 0.86) !important;
    z-index: 5 !important;
    pointer-events: none !important;
}
/* Nothing to look at when there is nothing to say, rather than an empty white
   band lying across the structure. */
.delfin-structure-viewer-stack > .delfin-structure-status-over:empty,
.delfin-structure-viewer-stack
    > .delfin-structure-status-over .widget-html-content:empty {
    display: none !important;
}
.delfin-structure-viewer-stack > .delfin-structure-status-over > .widget-label {
    display: none !important;
}
/* A number box at the end of a wrapped line, and the input inside it.

   Flexbox shrinks an item below the width it was given before it wraps it, and
   an ipywidgets number box squeezed that way does not shrink its input with
   it: the input keeps a width of its own and paints outside the box.
   Measured at 1024 px in the overlay: the charge box's input 8 px past the
   toolbar's own right edge, and the toolbar scrolling sideways to reach it.

   This has been met before and was answered by placement -- an item was moved
   so that the charge box would not land at the end of a line.  That is a fix
   that holds until the next control is added or taken away, and it did not
   survive nine of them moving onto the picture.  The rule is the answer
   instead: a box that cannot be squeezed wraps whole, which is what the
   toolbar promises everywhere else.

   Only the number and text boxes.  The status line is an inline box too and
   is meant to take whatever share of the row is left -- shrinking is the
   whole of its behaviour. */
.delfin-structure-toolbar .widget-text,
.delfin-structure-fs-toolbar .widget-text {
    flex-shrink: 0 !important;
}
/* And the input laid out *past* its own box rather than merely wider than
   it -- measured, the charge box 928..1000 and its input starting at 1016,
   24 px beyond the container it was given, which is the number the placement
   comment above the toolbar records.  The box is made a flex row so the
   label takes what it needs and the input takes the rest of the *inside*;
   laid out any other way it is free to start where it likes. */
.delfin-structure-toolbar .widget-text,
.delfin-structure-fs-toolbar .widget-text {
    /* Not `display`, ever.  The channels the page and the kernel talk through
       -- the picks, the commands, the thermal wall -- are widget-text boxes
       hidden by an inline display:none, and an !important display of any kind
       here puts all three of them on the toolbar as empty text fields.  It
       was not needed either: the bundle already lays an inline box out as a
       flex row, and what the input was escaping through was the overflow. */
    overflow: hidden !important;
}
.delfin-structure-toolbar .widget-text > .widget-label,
.delfin-structure-fs-toolbar .widget-text > .widget-label {
    flex: 0 0 auto !important;
}
.delfin-structure-toolbar .widget-text > input,
.delfin-structure-fs-toolbar .widget-text > input {
    flex: 1 1 0 !important;
    min-width: 0 !important;
    max-width: 100% !important;
}

/* What is picked, in the other top corner.
   The picture has three pieces of furniture now and one rule between them:
   what is *selected* top left, what can be *changed* top right, and what the
   calculation is *saying* along the bottom.  Each is a different question and
   each keeps its own corner, so none of them moves when another one grows.

   It does not take the mouse.  It is a sentence, and the structure under it
   is being dragged. */
.delfin-structure-viewer-stack > .delfin-structure-picks-over {
    position: absolute !important;
    top: 8px !important;
    left: 8px !important;
    width: auto !important;
    max-width: 42% !important;
    /* One line, always: the force-field energy sits right under it
       (molecule_viewer.py ensureEnergyBadge, top 38px), and a wrapped line
       ran into it (user, 21.12.2026). */
    white-space: nowrap !important;
    overflow: hidden !important;
    text-overflow: ellipsis !important;
    margin: 0 !important;
    padding: 3px 7px !important;
    border-radius: 4px !important;
    background: rgba(255, 255, 255, 0.86) !important;
    /* Above the manipulate layer as well, so it is read rather than seen
       through it.  It still takes no mouse: it is a sentence. */
    z-index: 26 !important;
    pointer-events: none !important;
}
.delfin-structure-viewer-stack > .delfin-structure-picks-over .widget-html-content {
    white-space: nowrap !important;
    overflow: hidden !important;
    text-overflow: ellipsis !important;
}
.delfin-structure-viewer-stack > .delfin-structure-picks-over > .widget-label {
    display: none !important;
}

/* The controls that change what you see, laid on the picture.
   The counterpart of the status line along the bottom edge, and the same
   bargain: a molecule has empty corners, and a panel in one of them costs no
   layout at all -- nothing above or below it moves, and the toolbar is nine
   controls shorter for it.

   Unlike the line, this one takes the mouse.  It is controls rather than a
   sentence, and a slider that cannot be dragged is not a slider.

   Top right, never the middle, and it folds: a panel over a structure is
   still over a structure, so there has to be a way to put it away, and the
   way has to stay visible once it is away. */
.delfin-structure-viewer-stack > .delfin-structure-view-over {
    position: absolute !important;
    top: 8px !important;
    right: 8px !important;
    width: auto !important;
    max-height: 82% !important;
    overflow: auto !important;
    margin: 0 !important;
    padding: 4px 6px !important;
    border-radius: 6px !important;
    background: rgba(255, 255, 255, 0.88) !important;
    box-shadow: 0 1px 4px rgba(0, 0, 0, 0.18) !important;
    /* Above the manipulate layer, which covers the whole picture at 20 to
       catch a hand on an atom.  Below it, these controls could not be
       touched in the one mode they are for -- the strength of a field you
       are dragging in is a thing you reach for *while* dragging. */
    z-index: 30 !important;
    /* And the box is not the controls.  It is as wide as its widest row laid
       out unbroken and as tall as everything stacked, with a cap at the width
       of the picture -- so on a narrow viewer it spans the whole of it, and
       every press meant for the structure landed on padding instead.  A
       rubber band could not be started at all, which is how it was found.
       The panel passes presses through and each control takes its own back;
       see the rule below. */
    pointer-events: none !important;
}
/* What is actually a control gets its presses back.  Named as the things that
   are pressed rather than as "everything inside", so a future row of padding
   or a label does not quietly become a wall again. */
.delfin-structure-view-over button,
.delfin-structure-view-over input,
.delfin-structure-view-over select,
.delfin-structure-view-over textarea,
.delfin-structure-view-over .widget-slider,
.delfin-structure-view-over .widget-hslider,
.delfin-structure-view-over .slider-container,
.delfin-structure-view-over .ui-slider,
.delfin-structure-view-over .widget-readout,
.delfin-structure-view-over label {
    pointer-events: auto !important;
}
/* The sliders were built for a toolbar, where a label and a readout sit on
   one line beside a 200 px track.  Stacked in a column that is narrower, the
   track keeps the width it was given and the column grows a scrollbar along
   the bottom -- which is a control panel asking to be scrolled sideways to be
   read.

   So the panel is given a width and everything in it is made to fit inside
   it: rows at 100%, and every box between a row and its track allowed to
   shrink.  A flex item will not go below its content width unless it is told
   it may, and a slider track counts as content. */
.delfin-structure-view-over {
    /* The panel is what meets the edge of the picture, and the rows inside it
       are a share of whatever it got.  A width in pixels on the rows and a
       cap in per cent on the box is two authorities on one number, and on a
       narrow viewer the box wins and the rows are cut off inside it. */
    width: -moz-max-content !important;
    width: max-content !important;
    max-width: calc(100% - 16px) !important;
}
.delfin-structure-view-over .widget-hslider,
.delfin-structure-view-over .widget-inline-hbox,
.delfin-structure-view-over .widget-box {
    max-width: 100% !important;
    min-width: 0 !important;
}
/* A select is as wide as its longest option unless it is told otherwise, and
   "pull with a force" is wider than this column.  The box around it was
   already made to fit; the control inside it was not, and a few pixels of it
   past the edge is a scrollbar under the whole panel. */
/* A select is as wide as its longest option unless it is told otherwise,
   and "pull with a force" is wider than this column. */
.delfin-structure-view-over select {
    width: 100% !important;
    min-width: 0 !important;
}
/* Every track the same length.
   The readout takes the width its own number needs -- "1.10" is wider than
   "6" -- and what is left over is the track, so five sliders of one declared
   width came out with five different bars.  A column of controls that are the
   same control should look like one. */
.delfin-structure-view-over .widget-readout {
    /* Wide enough for the widest of them, which is the pull at "0.40" --
       four characters, and a box measured for three cuts the last one off.
       Rendered here it reads "0.4" and looked right; the widget writes it to
       two decimals. */
    flex: 0 0 4.4em !important;
    width: 4.4em !important;
    min-width: 4.4em !important;
    /* Centred in its own box, which is what a readout is everywhere else.
       What makes the tracks equal is the fixed width; the alignment was an
       addition of mine and it put every number against the right-hand wall
       of a field it was meant to sit in. */
    text-align: center !important;
}
.delfin-structure-view-over .slider-container {
    flex: 1 1 auto !important;
}
/* A structure being dragged under a half-transparent panel is hard enough to
   see without the panel also being the brightest thing on the picture. */
.delfin-structure-view-over:hover {
    background: rgba(255, 255, 255, 0.97) !important;
}

body.delfin-structure-fs-open {
    overflow: hidden !important;
}
.delfin-structure-fs-overlay,
.delfin-structure-fs-overlay * {
    box-sizing: border-box !important;
}
.delfin-structure-fs-overlay {
    position: fixed !important;
    inset: 0 !important;
    z-index: 2147483000 !important;
    display: flex !important;
    flex-direction: column !important;
    width: 100vw !important;
    height: 100vh !important;
    max-width: none !important;
    max-height: none !important;
    min-width: 0 !important;
    min-height: 0 !important;
    padding: 8px !important;
    margin: 0 !important;
    gap: 6px !important;
    overflow: hidden !important;
    background: #fff !important;
}
.delfin-structure-fs-overlay > .delfin-structure-fs-header,
.delfin-structure-fs-overlay > .delfin-structure-fs-toolbar {
    flex: 0 0 auto !important;
    width: 100% !important;
    max-width: none !important;
    min-width: 0 !important;
    margin: 0 !important;
    overflow: visible !important;
}
/* A row of controls or results that belongs to the picture and travels with
   it: the RMSD pair in the Calculations tab, the Fukui numbers in both it and
   the Archive.  They stayed on the page while the viewer went to the overlay,
   which is what made fullscreen there show only the visualisation.
   Bounded and scrolling, because the picture is still what fullscreen is for:
   a filled Fukui table is taller than the screen and would leave nothing. */
.delfin-structure-fs-overlay > .delfin-structure-fs-panel {
    flex: 0 1 auto !important;
    width: 100% !important;
    max-width: none !important;
    min-width: 0 !important;
    max-height: 30vh !important;
    margin: 0 !important;
    overflow-y: auto !important;
    overflow-x: hidden !important;
}
.delfin-structure-fs-overlay > .delfin-structure-fs-view-row {
    display: flex !important;
    flex: 1 1 0 !important;
    flex-flow: row nowrap !important;
    align-items: stretch !important;
    width: 100% !important;
    height: auto !important;
    max-width: none !important;
    min-width: 0 !important;
    /* A floor under the picture.  The panels above and below can each take a
       third of the screen, and with both open the picture was left with 44%
       of it -- measured at 1440x900 with the RMSD pair and a filled Fukui
       table.  They shrink and scroll instead; fullscreen is for the picture. */
    min-height: 45vh !important;
    margin: 0 !important;
    overflow: hidden !important;
}
.delfin-structure-fs-overlay > .delfin-structure-fs-viewer,
.delfin-structure-fs-overlay .delfin-structure-fs-view-wrap,
.delfin-structure-fs-overlay .delfin-structure-fs-viewer {
    flex: 1 1 0 !important;
    width: 100% !important;
    height: 100% !important;
    max-width: none !important;
    max-height: none !important;
    min-width: 0 !important;
    min-height: 0 !important;
    margin: 0 !important;
    overflow: hidden !important;
}
.delfin-structure-fs-overlay .delfin-structure-fs-controls {
    flex: 0 0 clamp(300px, 28vw, 420px) !important;
    align-self: stretch !important;
    width: clamp(300px, 28vw, 420px) !important;
    min-width: 300px !important;
    max-width: 420px !important;
    max-height: 100% !important;
    overflow-y: auto !important;
    overflow-x: hidden !important;
}
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .output_area,
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .output_subarea,
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .output_wrapper,
/* Only the view that is current. Opening a structure leaves the one before it
   in the output area on purpose, so the panel does not flash empty while the
   next one draws; that leftover is emptied and collapses to no height, which
   is why the ordinary view looks right. Here every child is given the full
   height, so the emptied one filled the frame and pushed the live viewer out
   below it -- measured at 1900x1000: stale child 980px tall, the structure
   starting at y=990 in a frame ending at 992. Two pixels of it were left and
   overflow:hidden took the rest, so fullscreen showed nothing. */
.delfin-structure-fs-overlay .delfin-structure-fs-viewer
    .jp-OutputArea-child:not(:last-child) {
    display: none !important;
}
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .jp-OutputArea,
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .jp-OutputArea-child,
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .jp-OutputArea-output {
    width: 100% !important;
    height: 100% !important;
    max-width: none !important;
    max-height: none !important;
    min-width: 0 !important;
    min-height: 0 !important;
    padding: 0 !important;
    margin: 0 !important;
    overflow: hidden !important;
}
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .calc-mol-stage-wrapper,
.delfin-structure-fs-overlay .delfin-structure-fs-viewer .remote-mol-stage-wrapper {
    display: block !important;
    position: relative !important;
    width: 100% !important;
    height: 100% !important;
    max-width: none !important;
    max-height: none !important;
    min-width: 0 !important;
    min-height: 0 !important;
    margin: 0 !important;
    padding: 0 !important;
    overflow: hidden !important;
}
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="orca-mol-"],
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="orca-overlay-"],
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="mol3d_"],
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="calc_trj"],
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="remote_mol3d_"],
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="remote_trj_viewer_"],
.delfin-structure-fs-overlay .delfin-structure-fs-viewer [id^="3dmolviewer_"] {
    display: block !important;
    position: relative !important;
    width: 100% !important;
    height: 100% !important;
    max-width: none !important;
    max-height: none !important;
    min-width: 0 !important;
    min-height: 0 !important;
    margin: 0 !important;
    padding: 0 !important;
    overflow: hidden !important;
}
.delfin-structure-fs-overlay .delfin-structure-fs-viewer canvas {
    width: 100% !important;
    height: 100% !important;
    max-width: none !important;
    max-height: none !important;
}
@media (max-width: 800px) {
    .delfin-structure-fs-overlay > .delfin-structure-fs-view-row {
        flex-direction: column !important;
    }
    /* Narrow enough that a panel and a picture cannot both be worth seeing:
       the panel gives up more of the height. */
    .delfin-structure-fs-overlay > .delfin-structure-fs-panel {
        max-height: 24vh !important;
    }
    .delfin-structure-fs-overlay .delfin-structure-fs-controls {
        flex: 0 0 auto !important;
        align-self: stretch !important;
        width: 100% !important;
        min-width: 0 !important;
        max-width: none !important;
        max-height: 34vh !important;
    }
}
"""


STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS = r"""
(function() {
    if (window.__delfinStructureViewerFullscreenBound) return;
    window.__delfinStructureViewerFullscreenBound = true;
    window._delfinStructureFullscreen = window._delfinStructureFullscreen || null;
    /* What each tab's molecule module is: the prefix its own scope class
       carries, and where its viewer is to be looked for.  The tabs write this
       themselves rather than being listed here, so a builder that does not
       exist yet joins by declaring itself and this file does not grow a
       branch per tab.  Created on both sides, so neither has to run first. */
    window.__delfinFsKinds = window.__delfinFsKinds || {};

    function classWithPrefix(el, prefix) {
        while (el && el.classList) {
            for (var i = 0; i < el.classList.length; i++) {
                var cls = el.classList[i];
                if (cls.indexOf(prefix) === 0) return cls;
            }
            el = el.parentElement;
        }
        return null;
    }

    function moduleType(module) {
        var kinds = window.__delfinFsKinds || {};
        for (var name in kinds) {
            if (module.classList.contains(name + '-structure-fs-module')) return name;
        }
        return '';
    }

    function scopeFor(module, type) {
        var spec = (window.__delfinFsKinds || {})[type];
        if (!spec || !spec.scopePrefix) return null;
        return classWithPrefix(module, spec.scopePrefix);
    }

    function viewerFor(type, scopeKey) {
        var spec = (window.__delfinFsKinds || {})[type];
        var names = (spec && spec.viewers) || [];
        for (var i = 0; i < names.length; i++) {
            var registry = window[names[i]];
            if (!registry) continue;
            /* Either a set of viewers kept by scope -- which is how a tab that
               can show several at once registers them -- or, where a tab has
               only ever had the one, the viewer itself under a name of its
               own. Both shapes are read here so that neither has to change. */
            var found = (scopeKey && registry[scopeKey]) || null;
            if (!found && typeof registry.render === 'function') found = registry;
            if (found) return found;
        }
        return null;
    }

    function viewerView(viewer) {
        if (!viewer || typeof viewer.getView !== 'function') return null;
        try {
            var view = viewer.getView();
            return view && typeof view.slice === 'function' ? view.slice() : view;
        } catch (_e) {
            return null;
        }
    }

    function resizeViewer(entry) {
        if (!entry) return;
        [0, 80, 260].forEach(function(delay) {
            setTimeout(function() {
                var viewer = viewerFor(entry.type, entry.scopeKey);
                if (!viewer) return;
                try {
                    // Never resize against a box that has no size yet: 3Dmol
                    // would size its drawing buffer to nothing, and every
                    // frame after that draws into a framebuffer of zero size.
                    // The move into the overlay leaves the box measuring zero
                    // for a moment, which is exactly when this used to fire.
                    var el = window.__delfinResolveViewerElement(viewer, null);
                    var rect = el ? el.getBoundingClientRect() : null;
                    if (rect && rect.width >= 1 && rect.height >= 1
                        && typeof viewer.resize === 'function') {
                        viewer.resize();
                    }
                    if (entry.view && typeof viewer.setView === 'function') {
                        viewer.setView(entry.view);
                    }
                    if (typeof viewer.render === 'function') viewer.render();
                } catch (_e) {}
            }, delay);
        });
    }

    function setButtonState(btn, active) {
        if (!btn) return;
        var icon = btn.querySelector('i.fa, i');
        if (icon) {
            icon.classList.remove('fa-expand');
            icon.classList.remove('fa-compress');
            icon.classList.add(active ? 'fa-compress' : 'fa-expand');
        }
        btn.setAttribute(
            'title',
            active ? 'Exit fullscreen (Esc)' : 'Toggle fullscreen (Esc to exit)'
        );
        btn.setAttribute('aria-pressed', active ? 'true' : 'false');
    }

    function exitFullscreen() {
        var entry = window._delfinStructureFullscreen;
        if (!entry) return;
        // Preserve the camera as it currently appears in fullscreen, including
        // any rotation, pan, or zoom the user applied while inspecting it.
        var currentView = viewerView(viewerFor(entry.type, entry.scopeKey));
        if (currentView) entry.view = currentView;
        for (var i = entry.restore.length - 1; i >= 0; i--) {
            var item = entry.restore[i];
            try {
                if (item.next && item.next.parentNode === item.parent) {
                    item.parent.insertBefore(item.el, item.next);
                } else {
                    item.parent.appendChild(item.el);
                }
            } catch (_e) {}
        }
        try {
            if (entry.overlay.parentNode) entry.overlay.parentNode.removeChild(entry.overlay);
        } catch (_e2) {}
        /* A member whose recorded parent was itself replaced while the overlay
           was open has nowhere to go back to, and is carried out of the page
           with the overlay -- the toolbar, the viewer or the status line simply
           gone from the small view, with nothing left to say they existed.
           Driven in chromium with the box under them replaced: all five members
           of the Builder's molecule panel left the document and the tab was
           left with an empty column.  Anything still unconnected after the
           restore goes back into the module, or into the scope if the module
           was what went. */
        var home = (entry.module && entry.module.isConnected) ? entry.module
            : (entry.scopeKey ? document.querySelector('.' + entry.scopeKey) : null);
        if (home) {
            for (var k = 0; k < entry.restore.length; k++) {
                var member = entry.restore[k].el;
                if (member && !member.isConnected) {
                    try { home.appendChild(member); } catch (_e3) {}
                }
            }
        }
        setButtonState(entry.btn, false);
        if (!entry.bodyHadOpenClass) {
            document.body.classList.remove('delfin-structure-fs-open');
        }
        window._delfinStructureFullscreen = null;
        resizeViewer(entry);
        [60, 280].forEach(function(delay) {
            setTimeout(function() {
                try { window.dispatchEvent(new Event('resize')); } catch (_e) {}
            }, delay);
        });
    }

    function enterFullscreen(btn) {
        var module = btn.closest('.delfin-structure-fs-module');
        if (!module) return;
        if (window._delfinStructureFullscreen) exitFullscreen();
        var type = moduleType(module);
        if (!type) return;
        var scopeKey = scopeFor(module, type);
        var candidates = module.querySelectorAll('.delfin-structure-fs-member');
        var members = [];
        for (var i = 0; i < candidates.length; i++) {
            var candidate = candidates[i];
            if (candidate.closest('.delfin-structure-fs-module') === module) {
                members.push(candidate);
            }
        }
        if (!members.length) return;
        var overlay = document.createElement('div');
        overlay.className = 'delfin-structure-fs-overlay delfin-structure-fs-' + type;
        if (scopeKey) overlay.classList.add(scopeKey);
        // A structure editor addresses its own controls through the class on
        // the part that holds them, and those controls are about to leave it
        // for the overlay. Whatever editor scope the module carries comes
        // along, or the toolbar goes dead the moment it is enlarged.
        for (var c = 0; c < module.classList.length; c++) {
            if (module.classList[c].indexOf('submit-scope-') === 0) {
                overlay.classList.add(module.classList[c]);
            }
        }
        var restore = members.map(function(el) {
            return {el: el, parent: el.parentNode, next: el.nextSibling};
        });
        var entry = {
            btn: btn,
            module: module,
            overlay: overlay,
            restore: restore,
            type: type,
            scopeKey: scopeKey,
            view: viewerView(viewerFor(type, scopeKey)),
            bodyHadOpenClass: document.body.classList.contains('delfin-structure-fs-open')
        };
        members.forEach(function(el) { overlay.appendChild(el); });
        document.body.appendChild(overlay);
        document.body.classList.add('delfin-structure-fs-open');
        window._delfinStructureFullscreen = entry;
        setButtonState(btn, true);
        resizeViewer(entry);
        try { btn.focus(); } catch (_e) {}
    }

    document.addEventListener('click', function(e) {
        var target = e.target;
        if (!target || !target.closest) return;
        var btn = target.closest('.delfin-structure-fullscreen-btn');
        if (!btn) return;
        e.preventDefault();
        var entry = window._delfinStructureFullscreen;
        if (entry && entry.btn === btn) exitFullscreen();
        else enterFullscreen(btn);
    }, true);

    document.addEventListener('keydown', function(e) {
        if (e.key !== 'Escape' || !window._delfinStructureFullscreen) return;
        e.preventDefault();
        exitFullscreen();
    }, true);
})();
"""


def structure_viewer_fullscreen_css():
    """Return shared CSS for body-level 3D-viewer fullscreen overlays."""
    return STRUCTURE_VIEWER_FULLSCREEN_CSS


def structure_viewer_fullscreen_bootstrap_js():
    """Return the one-time JS behind every molecule viewer's fullscreen."""
    return STRUCTURE_VIEWER_FULLSCREEN_BOOTSTRAP_JS


def structure_viewer_fullscreen_kind_js(kind, scope_prefix, viewers):
    """Declare one tab's molecule module to the shared fullscreen.

    *kind* is the word in the module's own ``<kind>-structure-fs-module``
    class, *scope_prefix* the start of the class its scope is named with, and
    *viewers* the names on ``window`` its viewer may be found under -- either a
    set kept by scope or, for a tab that has only ever had one, the viewer
    itself.  The first that answers is used, so a tab with a structure viewer
    and a trajectory viewer names both, most specific first.

    This is what a new builder writes instead of a branch in the shared script:
    the overlay machinery knows nothing about any particular tab, and the tab
    that knows says so once.
    """
    return (
        '(window.__delfinFsKinds = window.__delfinFsKinds || {})[%s] = '
        '{scopePrefix: %s, viewers: %s};'
        % (json.dumps(kind), json.dumps(scope_prefix), json.dumps(list(viewers)))
    )
