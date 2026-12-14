"""Widgets and CSS of the MLIP pre-optimisation row, extracted from
``tab_orca_builder`` so ``create_tab`` stays within its size budget.

The three widgets keep the names the tab and its tests use: the checkbox
``orca_mlip_preopt``, the empty left slot ``orca_preopt_slot`` and the
disabled-reason note ``orca_mlip_note``.  ``PREOPT_CSS`` carries every
``.orca-mlip-preopt`` / ``.orca-mlip-note`` rule; ``orca_css`` in
``tab_orca_builder`` inserts it, so the rendered page is unchanged.
"""


def preopt_widgets(widgets, width):
    """Build the checkbox, its left slot and the disabled-reason note.

    ``widgets`` is the ``ipywidgets`` module and ``width`` the field width
    of the Method / Job Type dropdowns, so the slot matches it exactly.

    Returns ``(orca_mlip_preopt, orca_preopt_slot, orca_mlip_note)``.
    """
    # indent=False puts the label beside the box instead of in the 120px
    # description column the dropdowns use, which cut it to 'MLIP pre-optim...'.
    # Same width as Method / Job Type; the box itself is enlarged in the CSS.
    orca_mlip_preopt = widgets.Checkbox(
        value=False, description='MLIP pre-optimisation', indent=False,
        layout=widgets.Layout(width=width),
    )
    orca_mlip_preopt.add_class('orca-mlip-preopt')
    orca_mlip_note = widgets.HTML(value='')
    orca_mlip_note.add_class('orca-mlip-note')
    # Variant A: the checkbox stands in a row of its own under the
    # Method | Job Type row.  The empty left slot keeps its field width --
    # the same width as orca_method -- so the checkbox starts on the same
    # x as Job Type, Dispersion and Solvent below it.  The slot is
    # reserved for the "Level: DFT|MLIP" selector of the mlip-method
    # branch; until that lands it holds nothing and says nothing.
    orca_preopt_slot = widgets.Box(
        layout=widgets.Layout(width=width, min_width='250px'))
    orca_preopt_slot.add_class('orca-preopt-slot')
    return orca_mlip_preopt, orca_preopt_slot, orca_mlip_note


#: Every ``.orca-mlip-preopt`` / ``.orca-mlip-note`` rule of ``orca_css``,
#: inserted by ``tab_orca_builder`` so the styles stay next to the widgets.
PREOPT_CSS = """        .orca-mlip-preopt {
            align-items: center;
        }
        .orca-mlip-preopt input[type="checkbox"] {
            transform: scale(1.3);
            margin: 0 8px 0 4px;
        }
        .orca-mlip-preopt label {
            overflow: visible !important;
            text-overflow: clip !important;
            white-space: nowrap;
        }
        /* indent=False keeps the label beside the box instead of the 120px
           description column, which would cut it to 'MLIP pre-optim...'.
           The padding shifts the whole widget right so the BOX starts
           where the Job Type dropdown box starts -- the 120px the
           dropdowns spend on their label -- and the label stays whole. */
        .orca-mlip-preopt {
            padding-left: 120px !important;
        }
        /* The note hangs under the checkbox, not the left slot: the row
           gap (8px) plus the slot width (250px) puts it on the same x as
           the checkbox itself.  Long text wraps instead of scrolling. */
        .orca-mlip-note {
            margin-left: 258px !important;
            max-width: calc(100% - 258px) !important;
            white-space: normal !important;
        }
"""
