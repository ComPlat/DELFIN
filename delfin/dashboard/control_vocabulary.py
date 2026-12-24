"""One vocabulary for the dashboard's agent-drivable controls.

The agent drives the dashboard with ``/ui <widget> <property> [value]``, and it
may only name a control that exists. Two places described those controls and
they had drifted: ``delfin/api.py`` carried a hand-written literal
(``_WIDGET_CATALOG``) of 28 controls, while the tab that actually drives them
built 98 (``_build_full_widget_registry`` in the Agent tab). Measured on the
2026-12-12 tree: **70 of 98 live controls were absent from the catalogue**, so
the agent's own reference named controls it could not reach and hid the ones it
could.

This module is the one table. ``CONTROLS`` is the vocabulary -- alias, tab and
reference key -- and both sides read it:

* ``api.list_dashboard_widgets`` / ``get_widget_options`` serve it to the agent
  (through the ops server), so the catalogue cannot name what the tabs do not
  build;
* the Agent tab's registry resolves each entry against the tab's own refs dict,
  in the same order and under the same alias.

What stays hand-written is the part that is genuinely documentation rather than
fact: a control's widget type, its purpose, and a dropdown's values. Those
cannot be derived from a refs dict without building a kernel, and the two
readers need them before any tab exists. Keeping them here, beside the alias,
is what makes the omission visible: a control with an alias and no
``DOCS`` entry is a hole a test names.

The table is written out rather than generated from the tab modules on import.
The tab modules are large and import ipywidgets and matplotlib; ``delfin.api``
is imported by the CLI and by the agent's tool dispatch, where none of that
belongs. A test
(``tests/test_the_control_vocabulary_matches_the_registry.py``) holds this
table and the live registry equal instead, which is the stronger check: the
drift is caught by CI rather than by a mutation that would also be the answer.
"""

from __future__ import annotations

#: The tabs a control can live on. The order is the dashboard's own tab order.
TABS = ("submit", "orca", "calc", "remote", "agent")

#: ``(alias, tab, ref key)`` for every control the agent may name.
#:
#: ``alias`` is what ``/ui`` takes; ``ref key`` is the name the tab publishes
#: in its refs dict. The Agent tab's registry is built by resolving each entry
#: against ``ctx.<tab>_refs[ref key]``; a tab that is not built contributes
#: nothing, which is why the same table serves a dashboard showing five tabs
#: and one showing ten.
CONTROLS: tuple[tuple[str, str, str], ...] = (
    # -- Submit Job ---------------------------------------------------------
    ("job-name", "submit", "job_name_widget"),
    ("control", "submit", "control_widget"),
    ("coords", "submit", "coords_widget"),
    ("submit-btn", "submit", "submit_button"),
    ("batch-smiles", "submit", "smiles_batch_widget"),
    ("time-limit", "submit", "job_type_widget"),
    ("custom-time", "submit", "custom_time_widget"),
    # -- ORCA Builder -------------------------------------------------------
    ("orca-method", "orca", "orca_method"),
    ("orca-basis", "orca", "orca_basis"),
    ("orca-job-type", "orca", "orca_job_type"),
    ("orca-charge", "orca", "orca_charge"),
    ("orca-mult", "orca", "orca_multiplicity"),
    ("orca-pal", "orca", "orca_pal"),
    ("orca-maxcore", "orca", "orca_maxcore"),
    ("orca-coords", "orca", "orca_coords"),
    ("orca-dispersion", "orca", "orca_dispersion"),
    ("orca-solvent", "orca", "orca_solvent"),
    ("orca-preview", "orca", "orca_preview"),
    ("orca-copy-coords-btn", "orca", "orca_copy_coords_btn"),
    ("orca-check-numbering-btn", "orca", "orca_check_numbering_btn"),
    ("orca-apply-numbering-btn", "orca", "orca_apply_numbering_btn"),
    ("orca-save-btn", "orca", "orca_save_btn"),
    ("orca-mol-prev-btn", "orca", "orca_mol_prev_btn"),
    ("orca-mol-next-btn", "orca", "orca_mol_next_btn"),
    ("orca-submit-btn", "orca", "orca_submit_btn"),
    # -- Calculations Browser ----------------------------------------------
    ("calc-path", "calc", "calc_path_input"),
    ("calc-sort", "calc", "calc_sort_dropdown"),
    ("calc-filter", "calc", "calc_folder_search"),
    ("calc-search", "calc", "calc_search_input"),
    ("calc-new-folder-btn", "calc", "calc_new_folder_btn"),
    ("calc-new-folder-name", "calc", "calc_new_folder_input"),
    ("calc-rename-btn", "calc", "calc_rename_btn"),
    ("calc-rename-name", "calc", "calc_rename_input"),
    ("calc-duplicate-btn", "calc", "calc_duplicate_btn"),
    ("calc-copy-btn", "calc", "calc_copy_btn"),
    ("calc-copy-path-btn", "calc", "calc_copy_path_btn"),
    ("calc-ssh-btn", "calc", "calc_ssh_transfer_btn"),
    ("calc-to-calc-btn", "calc", "calc_back_to_calculations_btn"),
    ("calc-to-archive-btn", "calc", "calc_move_archive_btn"),
    ("calc-visualize", "calc", "calc_view_toggle"),
    ("calc-png-btn", "calc", "calc_view_png_btn"),
    ("calc-report-btn", "calc", "calc_report_btn"),
    ("calc-table-btn", "calc", "calc_table_btn"),
    ("calc-table-file", "calc", "calc_table_file_input"),
    ("calc-table-scope", "calc", "calc_table_scope_dd"),
    ("calc-table-recursive", "calc", "calc_table_recursive_cb"),
    ("calc-table-decimal", "calc", "calc_table_decimal_comma_btn"),
    ("calc-table-preset", "calc", "calc_table_preset_name"),
    ("calc-table-save-btn", "calc", "calc_table_preset_save_btn"),
    ("calc-table-add-col-btn", "calc", "calc_table_add_col_btn"),
    ("calc-table-run-btn", "calc", "calc_table_run_btn"),
    ("calc-table-csv-btn", "calc", "calc_table_csv_btn"),
    ("calc-table-output", "calc", "calc_table_output"),
    ("calc-recalc-btn", "calc", "calc_recalc_btn"),
    ("calc-recalc-time", "calc", "calc_recalc_time"),
    ("calc-submit-recalc-btn", "calc", "calc_submit_recalc_btn"),
    ("calc-editor", "calc", "calc_edit_area"),
    ("calc-options", "calc", "calc_options_dropdown"),
    ("calc-override", "calc", "calc_override_input"),
    ("calc-override-time", "calc", "calc_override_time"),
    ("calc-override-btn", "calc", "calc_override_btn"),
    ("calc-delete-btn", "calc", "calc_delete_btn"),
    ("calc-xyz-png-btn", "calc", "calc_xyz_png_btn"),
    # -- Remote Archive -----------------------------------------------------
    ("remote-path", "remote", "path_input"),
    ("remote-filter", "remote", "filter_input"),
    ("remote-sort", "remote", "sort_dropdown"),
    ("remote-search", "remote", "search_input"),
    ("remote-new-folder-btn", "remote", "new_folder_btn"),
    ("remote-new-folder-name", "remote", "new_folder_input"),
    ("remote-rename-btn", "remote", "rename_btn"),
    ("remote-rename-name", "remote", "rename_input"),
    ("remote-duplicate-btn", "remote", "duplicate_btn"),
    ("remote-copy-btn", "remote", "copy_btn"),
    ("remote-copy-path-btn", "remote", "copy_path_btn"),
    ("remote-download-btn", "remote", "download_btn"),
    ("remote-to-calc-btn", "remote", "transfer_back_btn"),
    ("remote-to-archive-btn", "remote", "transfer_to_archive_btn"),
    ("remote-transfers-btn", "remote", "transfer_jobs_btn"),
    ("remote-transfers-refresh-btn", "remote", "transfer_jobs_refresh_btn"),
    ("remote-visualize", "remote", "view_toggle"),
    ("remote-png-btn", "remote", "viewer_png_btn"),
    ("remote-table-btn", "remote", "table_btn"),
    ("remote-table-file", "remote", "table_file_input"),
    ("remote-table-scope", "remote", "table_scope_dd"),
    ("remote-table-recursive", "remote", "table_recursive_cb"),
    ("remote-table-decimal", "remote", "table_decimal_comma_btn"),
    ("remote-table-preset", "remote", "table_preset_name"),
    ("remote-table-save-btn", "remote", "table_preset_save_btn"),
    ("remote-table-add-col-btn", "remote", "table_add_col_btn"),
    ("remote-table-run-btn", "remote", "table_run_btn"),
    ("remote-table-csv-btn", "remote", "table_csv_btn"),
    ("remote-table-output", "remote", "table_output_html"),
    ("remote-delete-btn", "remote", "delete_btn"),
    # -- The Agent tab itself ----------------------------------------------
    ("send-btn", "agent", "send_btn"),
    ("input", "agent", "input_textarea"),
    ("mode", "agent", "mode_dropdown"),
    ("perm", "agent", "perm_dropdown"),
)

#: Per-alias documentation the refs dict cannot carry: widget type, purpose,
#: and a dropdown's values. Keyed by alias; every alias in ``CONTROLS`` needs
#: one (a test names the missing).
DOCS: dict[str, dict] = {
    # Submit Job
    "control": {"type": "Textarea",
                "purpose": "CONTROL.txt content (use /control key for single keys)."},
    "coords": {"type": "Textarea",
               "purpose": "Coordinates (XYZ / SMILES / batch)."},
    "batch-smiles": {"type": "Textarea",
                     "purpose": "Batch SMILES/XYZ (use /batch from-calc to populate)."},
    "job-name": {"type": "Text",
                 "purpose": "Job name (used as folder prefix)."},
    "submit-btn": {"type": "Button",
                   "purpose": "Submit the configured job (DESTRUCTIVE)."},
    "time-limit": {"type": "Dropdown",
                   "purpose": "SLURM time limit preset.",
                   "values": ["00:30:00", "01:00:00", "06:00:00",
                              "12:00:00", "24:00:00", "48:00:00", "custom"]},
    "custom-time": {"type": "Text",
                    "purpose": "Custom HH:MM:SS, only used when time-limit=custom."},
    # ORCA Builder
    "orca-method": {"type": "Dropdown", "purpose": "Functional / method.",
                    "values": ["BP86", "PBE0", "B3LYP", "TPSS", "wB97X-D3",
                               "CAM-B3LYP", "r2SCAN", "PBE", "M06-2X"]},
    "orca-basis": {"type": "Dropdown", "purpose": "Basis set.",
                   "values": ["def2-SVP", "def2-TZVP", "def2-TZVPP",
                              "def2-QZVP", "ma-def2-TZVP", "x2c-TZVPall",
                              "ZORA-def2-TZVP", "SARC-ZORA-TZVP", "pcSseg-2"]},
    "orca-job-type": {"type": "Dropdown", "purpose": "Job type.",
                      "values": ["SP", "OPT", "OPT Freq", "Freq", "TDDFT",
                                 "NEB-TS", "Scan"]},
    "orca-charge": {"type": "IntText", "purpose": "Total molecular charge."},
    "orca-mult": {"type": "IntText", "purpose": "Spin multiplicity (2S+1)."},
    "orca-pal": {"type": "IntText", "purpose": "PAL — number of MPI processes."},
    "orca-maxcore": {"type": "IntText", "purpose": "%maxcore in MB per process."},
    "orca-coords": {"type": "Textarea",
                    "purpose": "Coordinate block (xyz, gbw, etc.)."},
    "orca-dispersion": {"type": "Dropdown", "purpose": "Dispersion correction.",
                        "values": ["", "D3BJ", "D3(0)", "D4"]},
    "orca-solvent": {"type": "Dropdown", "purpose": "Solvent for CPCM/SMD.",
                     "values": ["", "water", "methanol", "ethanol",
                                "acetonitrile", "DMSO", "DMF", "toluene",
                                "thf", "chloroform", "dcm"]},
    "orca-preview": {"type": "Textarea",
                     "purpose": "Live INP preview generated from the form."},
    "orca-submit-btn": {"type": "Button",
                        "purpose": "Submit the ORCA job (DESTRUCTIVE)."},
    "orca-copy-coords-btn": {"type": "Button",
                             "purpose": "Copy the accepted coordinates."},
    "orca-check-numbering-btn": {"type": "Button",
                                 "purpose": "Check the coordinate numbering against "
                                            "the structure."},
    "orca-apply-numbering-btn": {"type": "Button",
                                 "purpose": "Apply a corrected atom order."},
    "orca-save-btn": {"type": "Button",
                      "purpose": "Save the current setup as a named template."},
    "orca-mol-prev-btn": {"type": "Button",
                          "purpose": "Previous held conformer/structure."},
    "orca-mol-next-btn": {"type": "Button",
                          "purpose": "Next held conformer/structure."},
    # Calculations Browser
    "calc-path": {"type": "Text", "purpose": "Current path inside calc/ or archive/."},
    "calc-sort": {"type": "Dropdown", "purpose": "File/folder sort order."},
    "calc-filter": {"type": "Text", "purpose": "Folder filter."},
    "calc-search": {"type": "Text", "purpose": "Search inside the shown file."},
    "calc-new-folder-btn": {"type": "Button", "purpose": "Create a new folder (DESTRUCTIVE)."},
    "calc-new-folder-name": {"type": "Text", "purpose": "Name for the new folder."},
    "calc-rename-btn": {"type": "Button", "purpose": "Rename the selection (DESTRUCTIVE)."},
    "calc-rename-name": {"type": "Text", "purpose": "New name for the selection."},
    "calc-duplicate-btn": {"type": "Button", "purpose": "Duplicate the selection."},
    "calc-copy-btn": {"type": "Button", "purpose": "Copy the selection."},
    "calc-copy-path-btn": {"type": "Button", "purpose": "Copy the selection's path."},
    "calc-ssh-btn": {"type": "Button", "purpose": "Open the SSH transfer panel."},
    "calc-to-calc-btn": {"type": "Button", "purpose": "Move the selection back to calc/."},
    "calc-to-archive-btn": {"type": "Button", "purpose": "Move the selection to archive/."},
    "calc-visualize": {"type": "ToggleButton", "purpose": "Show the structure viewer."},
    "calc-png-btn": {"type": "Button", "purpose": "Save the viewer image as PNG."},
    "calc-report-btn": {"type": "Button", "purpose": "Generate a report of the run."},
    "calc-table-btn": {"type": "Button", "purpose": "Open the Extract Table panel."},
    "calc-table-file": {"type": "Text", "purpose": "Files the table reads."},
    "calc-table-scope": {"type": "Dropdown", "purpose": "How far the table walks."},
    "calc-table-recursive": {"type": "ToggleButton",
                             "purpose": "Descend into subfolders."},
    "calc-table-decimal": {"type": "ToggleButton",
                           "purpose": "Write decimals with a comma."},
    "calc-table-preset": {"type": "Text", "purpose": "Name of a column preset."},
    "calc-table-save-btn": {"type": "Button", "purpose": "Save the current column set."},
    "calc-table-add-col-btn": {"type": "Button", "purpose": "Add a column."},
    "calc-table-run-btn": {"type": "Button", "purpose": "Run the extraction."},
    "calc-table-csv-btn": {"type": "Button", "purpose": "Write the table as CSV."},
    "calc-table-output": {"type": "HTML", "purpose": "The rendered table."},
    "calc-recalc-btn": {"type": "Button",
                        "purpose": "Open a selected .inp for editing before recalculation."},
    "calc-recalc-time": {"type": "Text", "purpose": "Time limit for the recalculation."},
    "calc-submit-recalc-btn": {"type": "Button",
                               "purpose": "Submit the recalculation (DESTRUCTIVE)."},
    "calc-editor": {"type": "Textarea",
                    "purpose": "Editor for CONTROL.txt (Smart Recalc panel)."},
    "calc-options": {"type": "Dropdown", "purpose": "Action for selected file.",
                     "values": ["", "Recalc", "Smart Recalc", "Visualize",
                                "Generate Report", "Override / Resubmit"]},
    "calc-override": {"type": "Text", "purpose": "STAGE=INDEX to override."},
    "calc-override-time": {"type": "Text",
                           "purpose": "Time-limit override for the resubmit."},
    "calc-override-btn": {"type": "Button",
                          "purpose": "Submit resubmit/override (DESTRUCTIVE)."},
    "calc-delete-btn": {"type": "Button", "purpose": "Delete the selection (BLOCKED)."},
    "calc-xyz-png-btn": {"type": "Button",
                         "purpose": "Save the extracted XYZ view as PNG."},
    # Remote Archive
    "remote-path": {"type": "Text", "purpose": "Current path inside the remote archive."},
    "remote-filter": {"type": "Text", "purpose": "Folder filter."},
    "remote-sort": {"type": "Dropdown", "purpose": "File/folder sort order."},
    "remote-search": {"type": "Text", "purpose": "Search inside the shown file."},
    "remote-new-folder-btn": {"type": "Button", "purpose": "Create a folder (DESTRUCTIVE)."},
    "remote-new-folder-name": {"type": "Text", "purpose": "Name for the new folder."},
    "remote-rename-btn": {"type": "Button", "purpose": "Rename the selection (DESTRUCTIVE)."},
    "remote-rename-name": {"type": "Text", "purpose": "New name for the selection."},
    "remote-duplicate-btn": {"type": "Button", "purpose": "Duplicate the selection."},
    "remote-copy-btn": {"type": "Button", "purpose": "Copy the selection."},
    "remote-copy-path-btn": {"type": "Button", "purpose": "Copy the selection's path."},
    "remote-download-btn": {"type": "Button", "purpose": "Download the selection."},
    "remote-to-calc-btn": {"type": "Button", "purpose": "Transfer back to calc/."},
    "remote-to-archive-btn": {"type": "Button", "purpose": "Transfer to archive/."},
    "remote-transfers-btn": {"type": "Button", "purpose": "Open the transfer jobs panel."},
    "remote-transfers-refresh-btn": {"type": "Button", "purpose": "Refresh the transfer jobs."},
    "remote-visualize": {"type": "ToggleButton", "purpose": "Show the structure viewer."},
    "remote-png-btn": {"type": "Button", "purpose": "Save the viewer image as PNG."},
    "remote-table-btn": {"type": "Button", "purpose": "Open the Extract Table panel."},
    "remote-table-file": {"type": "Text", "purpose": "Files the table reads."},
    "remote-table-scope": {"type": "Dropdown", "purpose": "How far the table walks."},
    "remote-table-recursive": {"type": "ToggleButton",
                               "purpose": "Descend into subfolders."},
    "remote-table-decimal": {"type": "ToggleButton",
                             "purpose": "Write decimals with a comma."},
    "remote-table-preset": {"type": "Text", "purpose": "Name of a column preset."},
    "remote-table-save-btn": {"type": "Button", "purpose": "Save the current column set."},
    "remote-table-add-col-btn": {"type": "Button", "purpose": "Add a column."},
    "remote-table-run-btn": {"type": "Button", "purpose": "Run the extraction."},
    "remote-table-csv-btn": {"type": "Button", "purpose": "Write the table as CSV."},
    "remote-table-output": {"type": "HTML", "purpose": "The rendered table."},
    "remote-delete-btn": {"type": "Button", "purpose": "Delete the selection (BLOCKED)."},
    # The Agent tab itself
    "send-btn": {"type": "Button", "purpose": "Send the current input to the agent."},
    "input": {"type": "Textarea", "purpose": "User-input area."},
    "mode": {"type": "Dropdown", "purpose": "Agent mode.",
             "values": ["dashboard", "solo", "quick", "reviewed",
                        "tdd", "cluster", "full"]},
    "perm": {"type": "Dropdown", "purpose": "Permission profile.",
             "values": ["plan", "ask_all", "repo_free", "all_free"]},
}


def catalog(tab: str = "") -> list[dict]:
    """The vocabulary as catalogue entries, optionally filtered by *tab*.

    One entry per control: ``name``, ``tab``, ``type``, ``purpose``, and
    ``values`` for a dropdown. This is what ``list_dashboard_widgets``
    returns, so the agent's list and the registry cannot disagree.
    """
    wanted = (tab or "").strip().lower()
    out: list[dict] = []
    for alias, where, _ref in CONTROLS:
        if wanted and where != wanted:
            continue
        entry = {"name": alias, "tab": where}
        entry.update(DOCS.get(alias) or
                     {"type": "", "purpose": ""})
        out.append(entry)
    return out


def options(alias: str) -> list:
    """The dropdown values of *alias*, or ``[]`` for a non-dropdown.

    Empty for an unknown alias, which is the same answer the product gave
    before this table existed: ``get_widget_options`` has always returned a
    list and never raised.
    """
    target = (alias or "").strip().lower()
    for name, _tab, _ref in CONTROLS:
        if name.lower() == target:
            return list((DOCS.get(name) or {}).get("values") or [])
    return []


def aliases(tab: str = "") -> list[str]:
    """Every alias, optionally only those on *tab*."""
    wanted = (tab or "").strip().lower()
    return [a for a, where, _r in CONTROLS if not wanted or where == wanted]


def by_tab() -> dict[str, dict[str, str]]:
    """``{tab: {alias: ref key}}`` — the shape the registry resolves."""
    out: dict[str, dict[str, str]] = {t: {} for t in TABS}
    for alias, where, ref in CONTROLS:
        out.setdefault(where, {})[alias] = ref
    return out
