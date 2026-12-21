"""The Submit tab's own style sheet, moved out of tab_submit.create_tab.

The text is the tab's, unchanged: the two-pane split, the narrow-window
stacking, the sticky viewer column and the output prompts. tab_submit puts
it in front of the shared fullscreen sheet and closes the <style>.
"""

#: Everything up to the shared fullscreen sheet (structure_viewer_fullscreen_css).
SUBMIT_TAB_CSS = (
        """
        <style>
        /* A narrow window (a phone, a tall narrow window): form above the
           preview, each the full width. Side by side at 390 px each pane got
           ~170 px and the preview's panel painted over the form; at 900 px
           the form's left pane cut its own buttons. */
        @media (max-width: 960px) {
            .submit-split-root.widget-hbox { flex-direction: column !important; }
            .submit-split-root > .submit-split-pane { flex: 0 0 auto !important; width: 100% !important; max-width: 100% !important; }
            /* Stacked: form above the preview, one column, the whole page
               scrolling it — a sticky pane here would pin itself against its
               stacking sibling and fight the page scroll, so the column is
               back in the flow with no offset and no own scrollport. */
            .submit-split-root > .submit-right-sticky { position: static !important; top: auto !important; max-height: none !important; overflow-y: visible !important; } }
        .submit-split-root, .submit-split-root * {
            box-sizing: border-box;
        }
        .submit-split-root {
            width: 100% !important;
            overflow-x: clip !important;
        }
        .submit-split-pane {
            min-width: 0 !important;
            overflow-x: hidden !important;
        }
        .submit-split-pane .widget-box,
        .submit-split-pane .widget-hbox,
        .submit-split-pane .widget-vbox {
            max-width: 100% !important;
        }
        .submit-split-pane .widget-output,
        .submit-split-pane .output_area,
        .submit-split-pane .output_subarea,
        .submit-split-pane .output_wrapper,
        .submit-split-pane .jp-OutputArea,
        .submit-split-pane .jp-OutputArea-child,
        .submit-split-pane .jp-OutputArea-output {
            max-width: 100% !important;
            overflow-x: hidden !important;
        }
        /* The viewer column stays in view while the long form scrolls. The
            scrolling ancestor is the Voila page (.jp-Notebook): the lumino
            tab wrappers and .jupyter-widgets carry no overflow, and the root
            uses overflow-x: clip, which does not make it a scroll container
            (hidden would trap the sticky — CSS Overflow 3 §3), so the rule
            holds against the page scroll. Precedents in this app are local:
            docx_view.py:352 and tab_agent.py:1504 stick inside their own
            scrollports, not the page; the page-level case was checked in a
            browser on 21.12.2026 (see the rule below).
            top: below the dashboard header. --dh-h is declared on .delfin-hdr
            (header_ui.py:241), which this tab is not a descendant of, so the
            variable is declared here, on the element that uses it — the
            tab_help.py:587 pattern. (The earlier max-height with a scroll
            of its own is gone, see the browser check below.) */
        /* Browser check 21.12.2026 (user): the column did not follow the
           scroll and showed its own scrollbar with the viewer cut off.
           ipywidgets gives every .widget-box overflow: auto, so the tab root
           and the boxes around it were scroll containers and the sticky was
           pinned against them instead of the page; the column's own
           max-height then cut the 650 px viewer. Now: no ancestor between
           the column and the page scrolls (overflow-y visible, x clipped),
           the column has no scrollport of its own, and the picture takes
           the window height that is left, so the whole column fits. */
        .widget-box:has(.submit-split-root:not(.lm-mod-hidden *)),
        .widget-output:has(.submit-split-root:not(.lm-mod-hidden *)),
        .jp-OutputArea:has(.submit-split-root:not(.lm-mod-hidden *)),
        .jp-OutputArea-child:has(.submit-split-root:not(.lm-mod-hidden *)),
        .jp-OutputArea-output:has(.submit-split-root:not(.lm-mod-hidden *)),
        .lm-TabPanel-stackedPanel:has(.submit-split-root:not(.lm-mod-hidden *)),
        .widget-tab-contents:has(.submit-split-root:not(.lm-mod-hidden *)) {
            overflow-x: clip !important;
            overflow-y: visible !important;
        }
        .submit-split-root {
            overflow-y: visible !important;
        }
        .submit-batch-panel, .submit-batch-panel .widget-box,
        .submit-batch-panel .widget-output {
            overflow-x: clip !important;
            max-width: 100% !important;
        }
        /* The textarea is width 100% plus the 2 px side margins every
           ipywidget carries, so it stood out on the right and was cut. */
        .submit-batch-panel > *, .submit-batch-panel .widget-textarea {
            margin-left: 0 !important;
            margin-right: 0 !important;
            max-width: 100% !important;
            box-sizing: border-box !important;
        }
        .submit-batch-panel textarea {
            width: 100% !important;
            box-sizing: border-box !important;
            overflow-x: hidden !important;
            white-space: pre-wrap;
            overflow-wrap: anywhere;
        }
        .submit-right-sticky {
            --dh-h: 30px;
            position: sticky;
            top: 6px;
            align-self: flex-start;
            overflow-y: visible !important;
            z-index: 4;
        }
        .submit-split-root .submit-mol-output,
        .submit-split-root .submit-mol-output [id^="3dmolviewer_"],
        .submit-split-root .submit-scan-plot {
            height: clamp(300px, calc(100vh - 250px), 650px) !important;
        }
        .submit-mol-output .output_subarea,
        .submit-mol-output .jp-OutputArea-output,
        .submit-mol-output .jp-OutputArea-child,
        .submit-mol-output .output_area {
            padding: 0 !important;
            margin: 0 !important;
        }
        .submit-mol-output,
        .submit-mol-output .output_subarea,
        .submit-mol-output .jp-OutputArea,
        .submit-mol-output .jp-OutputArea-output,
        .submit-mol-output .jp-OutputArea-child,
        .submit-mol-output .output_area {
            overflow: hidden !important;
        }
        .submit-mol-output [id^="3dmolviewer_"] {
            overflow: hidden !important;
            max-width: 100% !important;
            max-height: 100% !important;
        }
        /* The gutter a notebook keeps for "Out[7]:". There is no Out[7] here
           and never will be, but the column is reserved all the same -- and in
           fullscreen it is a white band down the left of the picture, inside
           the blue frame. It is taken away in the ordinary view as well: the
           viewer should start where its frame starts. The overlay's half of
           this lives in the shared sheet below. */
        .submit-mol-output .jp-OutputPrompt,
        .submit-mol-output .jp-OutputArea-prompt,
        .submit-mol-output .prompt {
            display: none !important;
            width: 0 !important;
            min-width: 0 !important;
            flex: 0 0 0 !important;
            padding: 0 !important;
            margin: 0 !important;
        }
        .submit-mol-output .jp-OutputArea-child {
            padding-left: 0 !important;
            margin-left: 0 !important;
        }
        """
)
