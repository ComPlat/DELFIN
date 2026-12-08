"""Results Overview tab: pick calculations, pick quantities, get a table.

Pure logic (folder scan, value formatting, table building) lives in
:mod:`delfin.analysis.results_overview` and is testable without widgets.
This module only wires ipywidgets around it and registers itself
additively with :func:`delfin.dashboard.tab_registry.register_tab`, so
``create_dashboard`` stays untouched.
"""

from __future__ import annotations

import base64 as _base64

# base64 chars per widget sync (module level: the export
# method reads it as a plain name)
_EXPORT_CHUNK_B64 = 1_000_000
import csv as _csv
import html as _html
import io as _io
import json as _json
import os
import tempfile
import threading
import zipfile as _zipfile
from typing import Any, Dict, List

try:
    import ipywidgets as widgets
    HAS_WIDGETS = True
except ImportError:  # pragma: no cover
    HAS_WIDGETS = False

from delfin.analysis.results_overview import (
    METRICS, REDOX_STAGES, build_table, coordinates_page_lines, format_value, formula_to_latex, get_smiles, initial_xyz_png_bytes, list_calculations, list_rss_pngs, molecular_formula, optimized_3d_png_bytes, rss_plot_pdf_bytes, smiles_png_bytes, sort_table, tex_escape,
    state_geometries)
from delfin.common.spreadsheet_cells import as_text, neutralise_formula

#: The "Show stages" choices: the initial structure, then every redox
#: stage in DELFIN's own order (results_overview.REDOX_STAGES).
STAGE_CHOICES = ("initial",) + REDOX_STAGES


def RO_CARD_H(title: str, hint: str = "") -> str:
    """Section header for the selection cards."""
    hint_html = (f" <span style='font-size:12px;color:#64748b;"
                 f"font-weight:400'>{_html.escape(hint)}</span>"
                 if hint else "")
    return (f"<div style='font-weight:600;font-size:14px;color:#1e293b;"
            f"padding:6px 2px 4px'>{_html.escape(title)}{hint_html}</div>")


def RO_TAB_HEADER() -> str:
    """Top banner of the tab: title only (no subtitle - it took space)."""
    return (
        "<div style='background:#f1f5f9;border-left:4px solid #2563eb;"
        "border-radius:10px;padding:8px 18px;margin-bottom:10px'>"
        "<div style='color:#0f172a;font-size:18px;font-weight:700'>"
        "Results Overview</div></div>")


def rows_to_markdownish(columns: List[dict], rows: List[dict],
                        sorted_by: Any = None) -> str:
    """Build an HTML table for the status widget from parsed rows.

    ``sorted_by`` is ``(column_id, descending)``: the active sort column
    gets an arrow in its header and all headers are wrapped in clickable
    sort links (handled by :meth:`ResultsOverviewPanel._on_sort`).
    """
    sort_col, sort_desc = sorted_by if sorted_by else (None, False)
    head = []
    for col in columns:
        arrow = ""
        if col["id"] == sort_col:
            arrow = " &#9660;" if sort_desc else " &#9650;"
        head.append(
            f"<th style='padding:10px 12px;text-align:left;"
            f"position:sticky;top:0;background:#1e293b;color:#f8fafc;"
            f"font-weight:600;white-space:normal;vertical-align:top;"
            f"max-width:160px;min-width:96px;z-index:1;"
            f"border-bottom:2px solid #334155'>"
            f"<a href='#' class='ro-sort' data-col="
            f"'{_html.escape(col['id'])}' style='color:inherit;text-"
            f"decoration:none'>{_html.escape(col['label'])}{arrow}</a></th>")
    head_html = "".join(head)
    body_rows = []
    for i, row in enumerate(rows):
        stripe = "#f8fafc" if i % 2 else "transparent"
        cells = "".join(
            f"<td style='padding:8px 12px;border-bottom:1px solid "
            f"#e2e8f0;color:#334155;white-space:normal;"
            f"overflow-wrap:anywhere;word-break:break-all;"
            f"max-width:420px'>"
            f"{_html.escape(format_value(row['values'].get(col['id'])))}</td>"
            for col in columns
        )
        name = _html.escape(row["label"])
        from delfin.analysis.results_overview import (
            molecular_formula, formula_to_html)
        formula = molecular_formula(row.get("path"))
        if formula:
            name += (" ("
                     + formula_to_html(formula) + ")")
        body_rows.append(
            f"<tr style='background:{stripe}' "
            f"onmouseover=\"this.style.background='#e0f2fe'\" "
            f"onmouseout=\"this.style.background='{stripe}'\">"
            f"<td style='padding:8px 12px;border-bottom:1px solid #e2e8f0;"
            f"font-weight:600;color:#0f172a;white-space:nowrap'>"
            f"{name}</td>{cells}</tr>"
        )
    return (
        "<div style='max-height:70vh;overflow:auto;border:1px solid "
        "#e2e8f0;border-radius:10px;background:#fff'>"
        "<table style='border-collapse:collapse'>"
        f"<thead><tr><th style='padding:10px 12px;text-align:left;"
        f"position:sticky;left:0;top:0;background:#1e293b;color:#f8fafc;"
        f"font-weight:600;z-index:2'>Calculation</th>"
        f"{head_html}"
        f"</tr></thead>"
        f"<tbody>{''.join(body_rows)}</tbody></table></div>"
    )


def _redox_stage_columns(rows) -> list:
    """The redox stages to show as columns, in DELFIN's own order.

    Only stages that at least one selected calculation actually has --
    an empty column for every row would be noise.
    """
    from delfin.analysis.results_overview import state_geometries
    seen = []
    for row in rows or ():
        try:
            stages = [s["stage"] for s in state_geometries(row["path"])]
        except Exception:  # noqa: BLE001 - one unreadable folder
            continue
        for st in stages:
            if st != "S0" and st not in seen:
                seen.append(st)
    order = list(REDOX_STAGES)
    return ["SMILES " + st for st in sorted(
        seen, key=lambda x: order.index(x) if x in order else 99)]


def _stage_smiles(calc_path, stage_label) -> str:
    """SMILES of one redox stage; empty string when it has no geometry."""
    from delfin.analysis.results_overview import state_geometries
    stage = stage_label[len("SMILES "):]
    try:
        for entry in state_geometries(calc_path):
            if entry["stage"] == stage:
                return _smiles_from_coordinates(
                    entry["xyz"], entry.get("charge")) or ""
    except Exception:  # noqa: BLE001 - a missing stage is not an error
        return ""
    return ""


def _smiles_from_coordinates(block: str, charge=None):
    """SMILES for a coordinate block in the printed text form.

    A redox stage's geometry is no longer a file of its own by the time
    the exporter sees it, so the atom list is rebuilt here and handed to
    the same derivation initial.xyz uses.  ``charge`` is the stage's known
    total charge (``state_geometries`` entry ``"charge"``), so the SMILES
    net charge matches the stage.  None when nothing parses or RDKit
    cannot derive one.
    """
    atoms = []
    for line in block.splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            atoms.append((parts[0].capitalize(), float(parts[1]),
                          float(parts[2]), float(parts[3])))
        except ValueError:
            continue
    if not atoms:
        return None
    from delfin.analysis.results_overview import _smiles_from_atoms
    return _smiles_from_atoms(atoms, charge=charge)


def latex_smiles_block(smiles: str, escape, step: int = 50) -> str:
    r"""A \texttt block that really wraps, for any SMILES length.

    ``\texttt`` never breaks a line. Neither does ``\allowbreak`` inside
    it (measured on a 180-char SMILES: two Overfull \hbox of 91 pt
    remained), and ``\\`` is illegal inside \texttt ("there is no line
    here to end") -- the previous 60-char join did exactly that and ran
    off the page.

    So the text is split into explicit ``\texttt`` lines. The split runs
    on the RAW smiles, so a TeX escape such as ``\#`` is never cut in
    half. ``escape`` is the caller's TeX escaper.

    Returns the block including the surrounding ``quote`` environment.
    """
    if not smiles:
        return ""
    chunks = [escape(smiles[i:i + step])
              for i in range(0, len(smiles), step)]
    return (r"\begin{quote}\texttt{"
            + r"}\\ \texttt{".join(chunks)
            + r"}\end{quote}")


#: Where TeX Live keeps a prebuilt pdflatex format, relative to the var tree
#: kpathsea reports as TEXMFSYSVAR. kpathsea looks for a format file ONLY
#: under TEXMFVAR/TEXMFSYSVAR -- `pdflatex.fmt` is not found through
#: TEXMFDIST or TEXINPUTS.
_FMT_RELPATH = ("web2c", "pdftex", "pdflatex.fmt")


def _pdflatex_format_candidates() -> List[str]:
    """Every path where this installation could keep a prebuilt format.

    The first entry is the authoritative one: TEXMFSYSVAR as kpathsea itself
    reports it, which is where a distribution installs ``pdflatex.fmt``. The
    literal paths after it cover a TeX Live whose ``kpsewhich`` is missing or
    prints nothing, so the export still works on a minimal image.
    """
    import subprocess as _sp

    candidates: List[str] = []
    try:
        sys_var = _sp.run(["kpsewhich", "-var-value", "TEXMFSYSVAR"],
                          capture_output=True, timeout=10, text=True)
        if sys_var.returncode == 0 and sys_var.stdout.strip():
            candidates.append(os.path.join(sys_var.stdout.strip(),
                                           *_FMT_RELPATH))
    except (OSError, _sp.TimeoutExpired):
        pass
    candidates.extend([
        os.path.join("/usr/share/texlive/texmf-var", *_FMT_RELPATH),
        os.path.join("/var/lib/texmf", *_FMT_RELPATH),
        os.path.join("/usr/share/texmf", *_FMT_RELPATH),
    ])
    # Deduplicate, order preserved: on a stock Debian TEXMFSYSVAR IS
    # /usr/share/texlive/texmf-var, so the first fallback repeats it.
    seen: set = set()
    unique = []
    for path in candidates:
        if path not in seen:
            seen.add(path)
            unique.append(path)
    return unique


def _seed_pdflatex_format(texmf_var: str,
                          candidates: "List[str] | None" = None) -> str:
    """Put an existing ``pdflatex.fmt`` into the export's TEXMFVAR tree.

    Returns ``""`` when the file was found and linked or copied, else a short
    reason the format could not be provided (for the status line).

    Why this exists: with TEXMFVAR pointed at an empty temporary directory --
    which is what the export did to escape a read-only HOME -- kpathsea has
    no format to load, so pdflatex exits 1 with "I can't find the format file
    `pdflatex.fmt'!" and tries a format rebuild that mktexfmt cannot write
    (measured 2026-12-08: "mkdir(~/.texlive2020) failed ... Read-only file
    system"). No doc.log is written, which is why the user saw the
    no-log branch. The format the installation already built is still on
    disk; carrying it into the temporary tree keeps the run independent of
    HOME without throwing the format away.

    ``candidates`` is injectable so a test can prove the copy/link decision
    without this machine's TeX Live.
    """
    import shutil

    src_list = _pdflatex_format_candidates() if candidates is None \
        else list(candidates)
    dest_dir = os.path.join(texmf_var, *_FMT_RELPATH[:-1])
    dest = os.path.join(dest_dir, _FMT_RELPATH[-1])
    for src in src_list:
        if not src or not os.path.isfile(src):
            continue
        try:
            os.makedirs(dest_dir, exist_ok=True)
            try:
                os.symlink(src, dest)  # cheap, and the source is read-only
            except OSError:
                shutil.copyfile(src, dest)
        except OSError:
            continue  # try the next candidate before giving up
        return ""
    return ("no pdflatex format file (pdflatex.fmt) found in the TeX "
            "installation's TEXMFSYSVAR tree")


class ResultsOverviewPanel:
    """Multi-select calculations x multi-select quantities -> table + PNGs."""

    def __init__(self, ctx: Any):
        self._ctx = ctx
        self._roots = self._resolve_roots(ctx)
        # Filled by the background scan started at the end of __init__.
        self._calcs: List[Dict[str, str]] = []
        self._calc_select = widgets.SelectMultiple(
            options=[],
            rows=12,
            layout=widgets.Layout(width="420px", height="300px"),
        )
        self._metric_select = widgets.SelectMultiple(
            options=[(m["label"], m["id"]) for m in METRICS],
            rows=len(METRICS),
            layout=widgets.Layout(width="420px", height="300px"),
        )
        self._refresh_btn = widgets.Button(
            description="Build table",
            button_style="primary",
        )
        self._rescan_btn = widgets.Button(description="Rescan calculations")
        self._show_pngs = widgets.Checkbox(
            value=False,
            description="Show PNGs inline",
            indent=False,
        )
        # Structure image options: 2D (SMILES) in column 2, 3D (initial.xyz
        # ball-and-stick) in column 3 -- each independently tickable, both
        # for the on-screen table and the XLSX export.
        self._show_2d = widgets.Checkbox(
            value=True,
            description="Include 2D images (col 2)",
            indent=False,
        )
        self._show_3d = widgets.Checkbox(
            value=False,
            description="Include 3D images (col 3)",
            indent=False,
        )
        self._show_3d_opt = widgets.Checkbox(
            value=False,
            description="Include 3D optimized images (col 4)",
            indent=False,
        )
        self._show_h = widgets.Checkbox(
            value=False,
            description="Show hydrogen atoms in 3D image",
            indent=False,
        )
        self._show_details = widgets.Checkbox(
            value=False,
            description="Append SMILES + coordinates page",
            indent=False,
        )
        # Which stages' SMILES/coordinates the exports carry: the
        # initial structure (S0) plus any redox stage at least one
        # selected calculation actually has.  Empty selection = all.
        self._stage_select = widgets.SelectMultiple(
            options=STAGE_CHOICES,
            value=("initial", "ox_step_1", "red_step_1"),
            description="Show stages",
            layout=widgets.Layout(width="260px", height="150px"),
        )
        self._show_h.observe(self._on_png_opts_change, names="value")
        self._latex_btn = widgets.Button(description="LaTeX \u2192 PDF")
        # Gallery controls: relative scan only, size in percent of the
        # 640px default, images per row before wrapping.
        self._png_size = widgets.IntSlider(
            value=70, min=20, max=150, step=10,
            description="Image size %", continuous_update=False,
            layout=widgets.Layout(width="260px"))
        self._png_cols = widgets.IntSlider(
            value=2, min=1, max=10, step=1,
            description="Images/row", continuous_update=False,
            layout=widgets.Layout(width="260px"))
        self._png_opts = widgets.HBox([
            self._png_size, self._png_cols])
        self._csv_btn = widgets.Button(description="Export CSV")
        self._xlsx_btn = widgets.Button(description="Export XLSX")
        self._zip_btn = widgets.Button(description="LaTeX (tex+pngs)")
        self._export_status = widgets.HTML()
        # Chunked export transport: the widget state reaches the browser
        # reliably (Voila syncs it), unlike a stream of run_js messages
        # which clear each other before execution.  The JS side reads
        # this DOM node's textContent and assembles the Blob.
        self._export_buffer = widgets.HTML(
            value="", layout=widgets.Layout(display="none"))
        # Multi-buffer strip: one hidden widget per payload slice, so
        # every widget-state sync stays at the measured-safe ~1 MB
        # (single-sync >15 MB does not arrive in voila).
        self._buffer_box = widgets.VBox(
            [], layout=widgets.Layout(display="none"))
        self._export_buffer.add_class("export-buffer")
        # Custom columns section (semantics shared with the calculations
        # browser table panel: text/regex/jsonpath per arbitrary file).
        self._custom_acc = widgets.Accordion(children=[widgets.VBox()])
        self._custom_acc.set_title(0, "Custom columns (regex/text/jsonpath)")
        self._custom_acc.selected_index = None  # folded by default
        self._build_custom_section()
        self._status = widgets.HTML()
        self._pngs = widgets.HTML()
        self._sortbar = widgets.HBox()
        # Current table state for click-to-sort on the column headers.
        self._table: Any = None
        self._sort: Any = None  # (column_id, descending)
        self._paths: Any = None
        self._png_mode = "paths"
        self._refresh_btn.on_click(self._on_build)
        self._rescan_btn.on_click(self._on_rescan)
        self._show_pngs.observe(self._on_png_toggle, names="value")
        self._show_2d.observe(self._on_png_toggle, names="value")
        self._show_3d.observe(self._on_png_toggle, names="value")
        self._show_3d_opt.observe(self._on_png_toggle, names="value")
        self._png_size.observe(self._on_png_opts_change, names="value")
        self._png_cols.observe(self._on_png_opts_change, names="value")
        self._csv_btn.on_click(self._on_export_csv)
        self._xlsx_btn.on_click(self._on_export_xlsx)
        self._zip_btn.on_click(self._on_export_zip)
        self._latex_btn.on_click(self._on_export_latex)

        left = widgets.VBox([
            widgets.HTML(RO_CARD_H("Calculations", "multi-select")),
            self._calc_select,
            self._rescan_btn,
        ])
        right = widgets.VBox([
            widgets.HTML(RO_CARD_H("Quantities", "multi-select")),
            self._metric_select,
            self._refresh_btn,
        ])
        self.widget = widgets.VBox([
            widgets.HTML(RO_TAB_HEADER()),
            widgets.HBox([left, right],
                         layout=widgets.Layout(
                             gap="24px", align_items="flex-start")),
            self._custom_acc,
            self._status,
            self._sortbar,
            widgets.HBox([
                self._csv_btn, self._xlsx_btn, self._zip_btn,
                self._latex_btn,
                self._export_status],
                layout=widgets.Layout(gap="10px", align_items="center")),
            self._show_pngs,
            self._png_opts,
            self._show_2d,
            self._show_3d,
            self._show_3d_opt,
            self._show_h,
            self._show_details,
            self._stage_select,
            self._pngs,
            self._export_buffer,
            self._buffer_box,
        ])
        self.widget.add_class("ro-tab-root")
        # The folder walk is not done here: every registered tab is built
        # while the dashboard starts, and the walk took 6.3 s on the shared
        # archive (1893 calculations, measured 2026-12-08). It runs in a
        # thread and fills the list when done; "Rescan calculations" runs
        # the same walk again on demand.
        self._status.value = (
            f"<p>Scanning calculations under "
            f"{_html.escape(', '.join(self._roots))} ...</p>")
        self._scan_thread = threading.Thread(
            target=self._on_rescan, daemon=True,
            name="results-overview-scan")
        self._scan_thread.start()

    # -- helpers ------------------------------------------------------------

    def _stage_wanted(self, stage_label) -> bool:
        """Is this stage column ("SMILES <stage>") ticked for export?

        The "Show stages" selector governs CSV, XLSX and LaTeX alike;
        an empty selection means every stage (no filtering).
        """
        sel = getattr(self, "_stage_select", None)
        if sel is None or not sel.value:
            return True
        stage = stage_label[len("SMILES "):] if stage_label.startswith(
            "SMILES ") else stage_label
        return stage in sel.value or stage_label in sel.value

    def _stage_geometries(self, calc_path):
        """state_geometries filtered by the "Show stages" selector.

        "initial" keeps S0; an empty selection keeps everything.
        """
        sel = getattr(self, "_stage_select", None)
        wanted = None if (sel is None or not sel.value) else set(sel.value)
        out = []
        for state in state_geometries(calc_path):
            stage = state["stage"]
            if wanted is None:
                out.append(state)
            elif "initial" in wanted and stage == "S0":
                out.append(state)
            elif stage in wanted:
                out.append(state)
        return out

    @staticmethod
    def _resolve_roots(ctx: Any) -> List[str]:
        roots: List[str] = []
        for attr in ("archive_dir", "calc_dir"):
            path = getattr(ctx, attr, None)
            if path is None:
                continue
            path = str(path)
            if path and os.path.isdir(path) and path not in roots:
                roots.append(path)
        return roots or [os.path.expanduser("~/calc")]

    def _on_rescan(self, _btn=None) -> None:
        # The whole walk AND the list update are guarded: this runs in a
        # thread at startup, so an exception after the walk left the status
        # at "Scanning ..." for good, with nothing said.
        try:
            calcs = list_calculations(self._roots)
            labels = [c["label"] for c in calcs]
            paths = [c["path"] for c in calcs]
            self._calc_select.options = list(zip(labels, paths))
        except Exception as exc:  # noqa: BLE001 - an unreadable root
            self._status.value = (
                f"<p style='color:#dc3545'>Scanning calculations failed: "
                f"{_html.escape(str(exc))}</p>")
            return
        self._calcs = calcs
        self._status.value = (
            f"<p>{len(self._calcs)} calculations found under "
            f"{_html.escape(', '.join(self._roots))}.</p>")

    def _on_build(self, _btn=None) -> None:
        paths = list(self._calc_select.value)
        mids = list(self._metric_select.value)
        if not paths or not mids:
            self._status.value = (
                "<p style='color:#dc3545'>Select calculations and "
                "quantities.</p>")
            return
        try:
            table = build_table(paths, mids,
                                custom_columns=self._custom_columns())
        except Exception as exc:  # noqa: BLE001
            self._status.value = (
                f"<p style='color:#dc3545'>Extraction failed: "
                f"{_html.escape(str(exc))}</p>")
            return
        self._table = table
        self._sort = None  # (column_id, descending)
        self._paths = paths
        self._render()

    def _on_sort(self, _btn) -> None:
        """Column-header click: sort by that column, toggle direction."""
        col = getattr(_btn, "ro_sort_col", None)
        if not col or self._table is None:
            return
        cur_col, cur_desc = self._sort or (None, False)
        if cur_col == col:
            desc = not cur_desc
        else:
            desc = False
        self._sort = (col, desc)
        self._table = sort_table(self._table, col, desc)
        self._render()

    def _on_png_toggle(self, change) -> None:
        self._png_mode = "inline" if change["new"] else "paths"
        if self._table is not None:
            self._render()

    def _on_png_opts_change(self, _change) -> None:
        if self._table is not None and self._png_mode == "inline":
            self._render()

    # -- custom columns ------------------------------------------------------

    # Presets shared with the calculations-browser table panel (same
    # tuples: preset name, label, type, pattern, occurrence).
    _CUSTOM_PRESETS = [
        ("ORCA Total Energy (Eh)", "Energy", "regex",
         r"FINAL SINGLE POINT ENERGY\s+(-?[\d.]+)", "last"),
        ("ORCA SCF Energy (Eh)", "SCF E", "regex",
         r"E\(SCF\)\s*=\s*(-?[\d.]+)", "last"),
        ("ORCA HOMO (eV)", "HOMO", "regex",
         r"(?i)homo.*?(-?[\d.]+)\s*eV", "last"),
        ("ORCA LUMO (eV)", "LUMO", "regex",
         r"(?i)lumo.*?(-?[\d.]+)\s*eV", "last"),
        ("ORCA Dipole total (D)", "Dipole", "regex",
         r"(?i)total dipole moment.*?([\d.]+)", "last"),
        ("ORCA S² (before)", "S2", "regex",
         r"<S\*\*2> Expectation value\s+([\d.]+)", "last"),
        ("ORCA Net Charge", "Charge", "regex",
         r"Total Charge\s*\.*\s*(-?\d+)", "first"),
        ("ORCA Nr. Atoms", "Atoms", "regex",
         r"Number of atoms\s*\.\.\.\s*(\d+)", "first"),
        ("ORCA Nr. Basis Fns", "Basis", "regex",
         r"Number of basis functions\s*\.\.\.\s*(\d+)", "first"),
        ("JSON key path", "JSON", "jsonpath",
         "results.energy.final", "last"),
    ]

    def _build_custom_section(self) -> None:
        body = self._custom_acc.children[0]
        self._preset_select = widgets.Dropdown(
            options=[("— Preset —", None)]
            + [(p[0], p) for p in self._CUSTOM_PRESETS],
            layout=widgets.Layout(width="280px"))
        self._preset_file = widgets.Text(
            placeholder="File e.g. CO2_coordination/relaxed_surface_scan/output.out",
            layout=widgets.Layout(width="420px"))
        self._custom_label = widgets.Text(
            placeholder="Column name", layout=widgets.Layout(width="160px"))
        self._custom_type = widgets.Dropdown(
            options=["regex", "text", "jsonpath"], value="regex",
            layout=widgets.Layout(width="120px"))
        self._custom_pattern = widgets.Text(
            placeholder="regex / text / jsonpath", layout=widgets.Layout(width="380px"))
        self._custom_occ = widgets.Dropdown(
            options=["first", "last", "all"], value="last",
            layout=widgets.Layout(width="90px"))
        self._custom_add = widgets.Button(description="+ Column")
        self._custom_list = widgets.HTML()
        self._custom_rows: List[Dict[str, Any]] = []
        self._custom_preset_file = widgets.Text(
            placeholder="Preset file (.json)", layout=widgets.Layout(width="300px"))
        self._custom_load_btn = widgets.Button(description="Load preset")
        self._custom_save_btn = widgets.Button(description="Save preset")
        self._preset_select.observe(self._on_preset, names="value")
        self._custom_add.on_click(self._on_custom_add)
        self._custom_load_btn.on_click(self._on_custom_load)
        self._custom_save_btn.on_click(self._on_custom_save)
        body.children = [
            widgets.HBox([self._preset_select, self._custom_label]),
            widgets.HBox([self._custom_type, self._custom_pattern,
                          self._custom_occ]),
            widgets.HBox([self._preset_file]),
            widgets.HBox([self._custom_add,
                          widgets.HTML("<i>Add column</i>")]),
            widgets.HTML("<hr style='margin:6px 0'>"),
            self._custom_list,
            widgets.HBox([self._custom_preset_file, self._custom_load_btn,
                          self._custom_save_btn]),
        ]
        self._refresh_custom_list()

    def _on_preset(self, change) -> None:
        preset = change["new"]
        if not preset:
            return
        _, label, ftype, pattern, occ = preset
        self._custom_label.value = label
        self._custom_type.value = ftype
        self._custom_pattern.value = pattern
        self._custom_occ.value = occ

    def _on_custom_add(self, _btn) -> None:
        cid = (self._custom_label.value or "").strip() or "col"
        col = {
            "id": f"custom_{len(self._custom_rows)}_{cid}",
            "label": (self._custom_label.value or "").strip() or cid,
            "file": (self._preset_file.value or "").strip(),
            "type": self._custom_type.value,
            "pattern": self._custom_pattern.value,
            "occurrence": self._custom_occ.value,
        }
        self._custom_rows.append(col)
        self._refresh_custom_list()

    def _on_custom_remove(self, _btn) -> None:
        idx = getattr(_btn, "ro_custom_idx", None)
        if idx is not None and 0 <= idx < len(self._custom_rows):
            del self._custom_rows[idx]
            self._refresh_custom_list()

    def _custom_columns(self) -> List[Dict[str, Any]]:
        return list(self._custom_rows)

    def _refresh_custom_list(self) -> None:
        if not self._custom_rows:
            self._custom_list.value = (
                "<i>No custom columns defined yet.</i>")
            return
        rows = []
        for i, col in enumerate(self._custom_rows):
            btn = widgets.Button(
                description="✕", layout=widgets.Layout(width="40px"))
            btn.ro_custom_idx = i
            btn.on_click(self._on_custom_remove)
            box = widgets.HBox([
                widgets.HTML(
                    f"<code>{_html.escape(col['label'])}</code> "
                    f"<small>({col['type']} · "
                    f"{_html.escape(str(col.get('file') or 'DELFIN_Data.json'))} · "
                    f"{col['occurrence']})</small>"),
                btn])
            rows.append(box)
        self._custom_list.children = rows
        self._custom_list.value = ""

    def _on_custom_load(self, _btn) -> None:
        path = os.path.expanduser((self._custom_preset_file.value or "").strip())
        if not path:
            self._export_status.value = (
                "<span style='color:#dc3545'>No preset path given.</span>")
            return
        try:
            with open(path, "r", encoding="utf-8") as fh:
                cols = _json.load(fh)
            if not isinstance(cols, list):
                raise ValueError("Preset file must be a JSON list.")
            self._custom_rows = list(cols)
            self._refresh_custom_list()
            self._export_status.value = (
                f"<span style='color:#28a745'>"
                f"{len(self._custom_rows)} columns loaded.</span>")
        except (OSError, ValueError) as exc:
            self._export_status.value = (
                f"<span style='color:#dc3545'>Load preset failed: "
                f"{_html.escape(str(exc))}</span>")

    def _on_custom_save(self, _btn) -> None:
        path = os.path.expanduser((self._custom_preset_file.value or "").strip())
        if not path:
            self._export_status.value = (
                "<span style='color:#dc3545'>No preset path given.</span>")
            return
        try:
            with open(path, "w", encoding="utf-8") as fh:
                _json.dump(self._custom_rows, fh, indent=2)
            self._export_status.value = (
                f"<span style='color:#28a745'>"
                f"{len(self._custom_rows)} columns saved.</span>")
        except OSError as exc:
            self._export_status.value = (
                f"<span style='color:#dc3545'>Save preset failed: "
                f"{_html.escape(str(exc))}</span>")

    # -- export -------------------------------------------------------------

    def _table_bytes_csv(self, on_row=None) -> bytes:
        """CSV of the current table (format_value strings, Excel-friendly).

        Every text cell goes through ``neutralise_formula``: a value read
        from a file that starts with ``=``/``+``/``-``/``@`` is a formula
        to a spreadsheet program.  Metric values are neutralised BEFORE
        ``format_value``, so only stored strings are touched and a negative
        number is written as the number it is.

        ``on_row(done, total)`` is called after the header row and after each
        data row; the export uses it to move the progress bar.
        """
        assert self._table is not None
        buf = _io.StringIO()
        w = _csv.writer(buf, delimiter=";")
        stages = [s for s in _redox_stage_columns(self._table["rows"])
                  if self._stage_wanted(s)]
        # Stage SMILES sit directly behind the initial SMILES text column
        # ("SMILES"), not at the end of the metric block.
        w.writerow([neutralise_formula(h) for h in
                    ["Calculation", "SMILES"] + stages
                    + [c["label"] for c in self._table["columns"]]])
        total = len(self._table["rows"]) + 1  # header counts as one unit
        if on_row is not None:
            on_row(1, total)
        for i, row in enumerate(self._table["rows"], start=1):
            text = ([row["label"], get_smiles(row["path"] or "")]
                    + [_stage_smiles(row["path"], st) for st in stages])
            w.writerow([neutralise_formula(v) for v in text]
                       + [format_value(neutralise_formula(
                           row["values"].get(c["id"])))
                          for c in self._table["columns"]])
            if on_row is not None:
                on_row(1 + i, total)
        return buf.getvalue().encode("utf-8-sig")  # BOM: Excel opens UTF-8

    def _xlsx_layout(self, stages) -> List[tuple]:
        """The XLSX column order as ``(kind, key, header)``, one per column.

        The header row, every data row and the image anchors are all read
        from this one list, so a column can never sit under another
        column's header (the stage SMILES once did, under E_ox, when the 2D
        images were unticked).  Order: calculation, the ticked image
        columns, the SMILES text (with the 2D images), the stage SMILES,
        the metrics, the relative RSS scan image.
        """
        want_2d = bool(getattr(self, "_show_2d", None)
                       and self._show_2d.value)
        want_3d = bool(getattr(self, "_show_3d", None)
                       and self._show_3d.value)
        want_o3d = bool(getattr(self, "_show_3d_opt", None)
                        and self._show_3d_opt.value)
        layout = [("label", None, "Calculation")]
        if want_2d:
            layout.append(("img_2d", None, "SMILES 2D"))
        if want_3d:
            layout.append(("img_3d", None, "Structure 3D"))
        if want_o3d:
            layout.append(("img_o3d", None,
                           "3D view (optimized, viewer style)"))
        if want_2d:
            layout.append(("smiles", None, "SMILES"))
        layout += [("stage", st, st) for st in stages]
        layout += [("metric", c["id"], c["label"])
                   for c in self._table["columns"]]
        layout.append(("rss", None, "RSS PNG (relative)"))
        return layout

    def _table_bytes_xlsx(self, on_row=None) -> bytes:
        """XLSX of the current table; missing values as empty cells.

        The columns follow :meth:`_xlsx_layout`; the 2D/3D checkboxes steer
        which image columns exist at all.  Text cells are neutralised like
        the CSV's (openpyxl stores a string starting with ``=`` as a
        formula); numbers stay numbers.

        ``on_row(done, total)`` is called after each data row; drawing and
        embedding the structure images is what makes this path slow, so the
        callback fires where the time actually goes.
        """
        import openpyxl  # already a DELFIN dependency
        from openpyxl.drawing.image import Image as XLImage
        from openpyxl.utils import get_column_letter
        assert self._table is not None
        stages = [s for s in _redox_stage_columns(self._table["rows"])
                  if self._stage_wanted(s)]
        layout = self._xlsx_layout(stages)
        # 1-based column of each single column kind (images, RSS).
        col_of = {kind: i for i, (kind, _key, _h) in enumerate(layout, 1)}
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Results Overview"
        # Values are written as they are; ``as_text`` turns any cell that
        # openpyxl would evaluate back into a string (spreadsheet_cells).
        ws.append([h for _k, _key, h in layout])
        as_text(ws[1])
        rows = self._table["rows"]
        for r, row in enumerate(rows, start=2):
            smiles = get_smiles(row["path"])
            # Heading cell with a rich-text formula (true sub/superscripts).
            label_cell = row["label"]
            try:
                from openpyxl.cell.rich_text import (
                    CellRichText, TextBlock)
                from openpyxl.cell.text import InlineFont
                from delfin.analysis.results_overview import (
                    formula_to_richtext, molecular_formula)
                form = molecular_formula(row["path"])
                if form:
                    rt = CellRichText()
                    rt.append(row["label"])
                    rt.append(" (")
                    for text, va in formula_to_richtext(form):
                        # openpyxl >= 3.1 refuses a None font here.
                        rt.append(TextBlock(
                            InlineFont(vertAlign=va) if va
                            else InlineFont(),
                            text))
                    rt.append(")")
                    label_cell = rt
            except ImportError:
                pass
            row_vals = []
            for kind, key, _h in layout:
                if kind == "label":
                    row_vals.append(label_cell)
                elif kind == "smiles":
                    row_vals.append(smiles)
                elif kind == "stage":
                    row_vals.append(_stage_smiles(row["path"], key))
                elif kind == "metric":
                    row_vals.append(row["values"].get(key))
                else:  # image columns: the picture is anchored below
                    row_vals.append(None)
            ws.append(row_vals)
            as_text(ws[r])
            row_height = 100
            # 2D structure drawing.
            if "img_2d" in col_of and smiles:
                # Draw freshly from the (metal-keeping) SMILES: the on-disk
                # SMILES.png of older runs was rendered from a metal-stripped
                # SMILES, so preferring it is exactly what hid the metal.
                # The file is only the last fallback when the fresh draw fails.
                _smp = os.path.join(row["path"], "SMILES.png")
                png = smiles_png_bytes(smiles)
                if not png and os.path.exists(_smp):
                    png = open(_smp, "rb").read()
                if png:
                    img = XLImage(_io.BytesIO(png))
                    img.width = img.height = 130
                    ws.add_image(
                        img, f"{get_column_letter(col_of['img_2d'])}{r}")
                    row_height = 100
            # 3D ball-and-stick of initial.xyz.
            if "img_3d" in col_of:
                png3d = initial_xyz_png_bytes(
                    row["path"], show_h=self._show_h.value)
                if png3d:
                    img3d = XLImage(_io.BytesIO(png3d))
                    img3d.width = img3d.height = 130
                    ws.add_image(
                        img3d, f"{get_column_letter(col_of['img_3d'])}{r}")
                    row_height = max(row_height, 100)
            # 3D view with optimized camera, viewer style.
            if "img_o3d" in col_of:
                pngo = optimized_3d_png_bytes(
                    row["path"], show_h=self._show_h.value)
                if pngo:
                    imgo = XLImage(_io.BytesIO(pngo))
                    imgo.width = imgo.height = 130
                    ws.add_image(
                        imgo, f"{get_column_letter(col_of['img_o3d'])}{r}")
                    row_height = max(row_height, 100)
            ws.row_dimensions[r].height = row_height
            # Last column: relative scan PNG, aspect ratio preserved
            # (height 100, width scaled from the original pixels).
            rel_only = [
                p for p in list_rss_pngs(row["path"])
                if p["rel"].endswith("scan_relative.png")
            ]
            if rel_only:
                try:
                    with open(rel_only[0]["abs"], "rb") as fh:
                        scan_img = XLImage(
                            _io.BytesIO(fh.read(8 * 1024 * 1024)))
                    orig_w, orig_h = scan_img.width, scan_img.height
                    scan_img.height = 100
                    scan_img.width = max(1, int(orig_w * 100 / orig_h))
                    ws.add_image(
                        scan_img, f"{get_column_letter(col_of['rss'])}{r}")
                except OSError:
                    pass
            if on_row is not None:
                on_row(r - 1, len(rows) + 1)
        out = _io.BytesIO()
        wb.save(out)
        return out.getvalue()

    def _pngs_bytes_zip(self) -> bytes:
        """ZIP of every selected calc's relative scan PNG."""
        assert self._paths is not None
        out = _io.BytesIO()
        with _zipfile.ZipFile(out, "w", _zipfile.ZIP_DEFLATED) as zf:
            for path in self._paths:
                label = os.path.basename(path.rstrip("/"))
                for p in list_rss_pngs(path):
                    try:
                        with open(p["abs"], "rb") as fh:
                            data = fh.read(8 * 1024 * 1024)
                    except OSError:
                        continue
                    zf.writestr(f"{label}/{p['rel']}", data)
        return out.getvalue()


    def _progress_html(self, done: int, total: int, filename: str,
                       elapsed: float = 0.0, stage: str = "") -> str:
        """Status line with a progress bar, elapsed time and an estimate.

        ``done``/``total`` are progress units the caller actually advances as
        it works (rows written, images packed, LaTeX pages built), so the bar
        moves during the export instead of jumping from 0 to 100 at the end.

        The estimate is extrapolated from what has actually been measured in
        this run -- ``elapsed * (total - done) / done`` -- and is therefore
        only shown once there is something to extrapolate from. Before that
        the status says "estimating ...", because a made-up constant would be
        a number the user cannot act on.
        """
        total = max(total, 1)
        done = max(0, min(done, total))
        pct = int(100 * done / total)
        eta = "" if done <= 0 else self._eta_text(
            elapsed * (total - done) / max(done, 1))
        if done >= total:
            line = f"{filename}: 100 % done"
        elif eta:
            line = (f"{filename}: {stage or 'working'} "
                    f"({done}/{total}, {pct} %) - about {eta} left")
        else:
            line = (f"{filename}: {stage or 'working'} "
                    f"({done}/{total}, {pct} %) - estimating ...")
        # The bar itself always carries the percentage, so "how far along"
        # is readable without parsing the sentence.
        return (
            "<div style='font-family:sans-serif'>"
            f"<div style='font-size:13px;margin-bottom:4px'>"
            f"{_html.escape(line)}</div>"
            "<div style='background:#e9ecef;border-radius:4px;"
            "height:10px;width:280px'>"
            f"<div style='background:#28a745;height:10px;"
            f"width:{pct}%;border-radius:4px'></div></div></div>")

    @staticmethod
    def _eta_text(seconds: float) -> str:
        """A remaining time a person can read: seconds or ``m``/``h`` parts."""
        seconds = max(0.0, float(seconds))
        if seconds < 1:
            return "<1 s"
        if seconds < 90:
            return f"{int(round(seconds))} s"
        if seconds < 5400:
            return f"{int(round(seconds / 60))} min"
        return f"{seconds / 3600:.1f} h"

    def _export_steps(self) -> List[tuple]:
        """The units an export advances through, in the order it does them.

        One flat, comparable list for all four formats: the table itself, then
        one unit per image-bearing row for the formats that embed images, then
        the transfer. Keeping the unit LIST here (not a magic number at each
        call site) is what lets the bar mean the same thing in every button.
        """
        rows = len(self._table["rows"]) if self._table else 0
        return [("build", 1), ("rows", rows), ("transfer", 1)]

    def _export_bytes(self, filename: str, payload: bytes,
                      mime: str) -> None:
        """Download via chunked base64 transfer through the JS bridge.

        One huge message (whole file as one base64 blob) exceeds what
        the notebook transport reliably delivers at 20+ calculations:
        the "downloaded" status appears, but the browser never gets
        the data. Splitting into ~512 kB chunks keeps every message
        small; the browser accumulates the pieces and assembles the
        Blob at the end. Progress is shown per chunk in the status
        line -- build phase is reported separately by the handlers.
        """
        run_js = getattr(self._ctx, "run_js", None)
        if not callable(run_js):
            self._export_status.value = (
                "<span style='color:#dc3545'>No JavaScript context: the "
                "export needs the dashboard page.</span>")
            return
        b64 = _base64.b64encode(payload).decode("ascii")
        self._export_seq = getattr(self, "_export_seq", 0) + 1
        tid = f"ro{self._export_seq}"

        # ONE run_js call, payload via the buffer WIDGET: an inlined
        # multi-MB script does NOT survive the voila transport, and a
        # stream of per-chunk run_js messages wipes itself through the
        # shared JS output.  The widget state syncs to the browser
        # independently; the script POLLS for the filled node with
        # setInterval (async, never blocking, ~30 s timeout) so the
        # run_js/widget-state sync race is gone.  Python cannot know
        # whether the browser ran the download, so the status line
        # never claims "downloaded" (honest wording after run_js).
        # Multi-buffer widget transfer (measured 2026-11-20/21:
        # single-shot widget sync carried 0.5 MB and 3 MB but NOT
        # 15 MB, and the previous accumulating scheme made the FINAL
        # sync carry the whole payload - a 16.5 MB PDF stalled at
        # ~22 MB base64 in one assignment).  The payload is split into
        # ~1 MB base64 slices and EACH slice gets its OWN hidden HTML
        # buffer widget; every widget-state sync therefore stays at or
        # below the measured-safe ~1 MB.  Each export allocates fresh
        # widgets (fresh tid), the script polls them asynchronously
        # (setInterval, never blocking), assembles the slices in
        # order, downloads, and clears the nodes afterwards so a
        # second export in the same page cannot see stale content.
        parts = [b64[k:k + _EXPORT_CHUNK_B64]
                 for k in range(0, len(b64), _EXPORT_CHUNK_B64)]
        # (Re)build the buffer strip: one hidden widget per slice.
        self._export_buffers = [
            widgets.HTML(value=_json.dumps(part))
            for part in parts
        ]
        for k, w in enumerate(self._export_buffers):
            w.add_class(f"export-buffer-k{k}")
            w.add_class("export-buffer")
        self._buffer_box.children = tuple(self._export_buffers)
        js = (
            "(function(){"
            f"const fileName={_json.dumps(filename)};"
            f"const mimeType={_json.dumps(mime)};"
            f"const nParts={len(parts)};"
            "let attempts=0;"
            "const timer=setInterval(function(){"
            "attempts=attempts+1;"
            "if(attempts>300){"
            "clearInterval(timer);"
            "console.error('Download failed: buffer payload never arrived');"
            "return;"
            "}"
            "const nodes=document.querySelectorAll('.export-buffer');"
            "if(nodes.length<nParts){return;}"
            "let parts=[];"
            "let ready=true;"
            "for(let k=0;k<nParts;k++){"
            "const nd=document.querySelector('.export-buffer-k'+k);"
            "const txt=nd?nd.textContent:'';"
            "if(!txt){ready=false;break;}"
            # The widget value is JSON-quoted (json.dumps of the slice),
            # so the DOM text carries surrounding double quotes; atob
            # rejects them (InvalidCharacterError, user console
            # 2026-11-21). JSON.parse strips them; the fallback keeps
            # a plain-text value decodable.
            "try{parts.push(JSON.parse(txt));}"
            "catch(e){parts.push(txt);}"
            "}"
            "if(!ready){return;}"
            "clearInterval(timer);"
            "try{"
            "const b64=parts.join('');"
            "const bin=atob(b64);"
            "const len=bin.length;"
            "const bytes=new Uint8Array(len);"
            "for(let i=0;i<len;i++){bytes[i]=bin.charCodeAt(i);}"
            "const blob=new Blob([bytes],{type:mimeType});"
            "const url=URL.createObjectURL(blob);"
            "const a=document.createElement('a');"
            "a.href=url;"
            "a.download=fileName;"
            "document.body.appendChild(a);"
            "a.click();"
            "setTimeout(function(){"
            "URL.revokeObjectURL(url);"
            "if(a.parentNode){a.parentNode.removeChild(a);}"
            "},1500);"
            "for(let k=0;k<nParts;k++){"
            "const nd=document.querySelector('.export-buffer-k'+k);"
            "if(nd){nd.textContent='';}"
            "}"
            "}catch(err){"
            "console.error('Download failed:', err);"
            "}"
            "},100);"
            "})();"
        )
        run_js(js)
        self._export_status.value = (
            f"<span style='color:#28a745'>{_html.escape(filename)}: "
            f"download started ({len(payload) // 1024} KB) &mdash; a "
            "failure is reported here or in the browser console "
            "(F12).</span>")

    def _run_with_progress(self, filename: str, label: str, work) -> bytes:
        """Run ``work(report)`` and keep the status bar moving meanwhile.

        ``report(done, total, stage)`` is what ``work`` calls as it advances;
        the elapsed time is measured here, so the estimate is extrapolated
        from this run's own pace rather than from a constant that would be
        wrong on a different machine or table size. A failure goes to the
        status line unchanged -- the export must not swallow it.
        """
        import time as _time

        start = _time.monotonic()
        last = {"text": ""}

        def report(done: int, total: int, stage: str = "") -> None:
            text = self._progress_html(done, total, filename,
                                       elapsed=_time.monotonic() - start,
                                       stage=stage)
            if text != last["text"]:  # a redraw per row is not free
                last["text"] = text
                self._export_status.value = text

        report(0, 1, label)
        payload = work(report)
        report(1, 1, label)
        self._export_status.value = (
            f"<span style='color:#28a745'>{_html.escape(filename)}: "
            f"built in {self._eta_text(_time.monotonic() - start)} "
            f"({len(payload) // 1024} KB) - transferring ...</span>")
        return payload

    def _on_export_csv(self, _btn=None) -> None:
        if self._table is None:
            self._export_status.value = (
                "<span style='color:#dc3545'>Build a table "
                "first.</span>")
            return
        payload = self._run_with_progress(
            "results_overview.csv", "writing rows",
            lambda report: self._table_bytes_csv(
                on_row=lambda done, total=None, _r=report: _r(
                    done, total or done, "writing rows")))
        self._export_bytes("results_overview.csv", payload,
                           "text/csv;charset=utf-8")

    def _on_export_xlsx(self, _btn=None) -> None:
        if self._table is None:
            self._export_status.value = (
                "<span style='color:#dc3545'>Build a table "
                "first.</span>")
            return
        payload = self._run_with_progress(
            "results_overview.xlsx", "drawing structures",
            lambda report: self._table_bytes_xlsx(
                on_row=lambda done, total=None, _r=report: _r(
                    done, total or done, "drawing structures")))
        self._export_bytes("results_overview.xlsx", payload,
                           "application/vnd.openxmlformats-"
                           "officedocument.spreadsheetml.sheet")

    def _on_export_zip(self, _btn=None) -> None:
        r"""LaTeX-ZIP: results.tex + every image the .tex references.

        The .tex comes from the SAME generator as the PDF export, so
        all \includegraphics paths match the archive entries exactly
        and the archive compiles standalone in an empty directory.
        """
        if self._table is None:
            self._export_status.value = (
                "<span style='color:#dc3545'>Build a table first "
                "(select calculations).</span>")
            return
        import time as _time

        start = _time.monotonic()

        def _tick(done, total, stage):
            self._export_status.value = self._progress_html(
                done, total, "results_overview_latex.zip",
                elapsed=_time.monotonic() - start, stage=stage)

        _tick(0, 1, "building the LaTeX source")
        tex = self._latex_bytes()
        n_img = len(self._latex_images)
        # Units: the .tex itself plus every image that goes into the archive.
        # The denominator is only known after the source is built (the image
        # list comes out of that call), so the first tick above is a coarse
        # "started" and every later one counts against the real total.
        total = 1 + n_img
        out = _io.BytesIO()
        with _zipfile.ZipFile(out, "w", _zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("results.tex", tex)
            _tick(1, total, f"packing images (0/{n_img})")
            for i, (name, data) in enumerate(self._latex_images, 1):
                zf.writestr(name, data)
                _tick(1 + i, total, f"packing images ({i}/{n_img})")
        self._export_bytes("results_overview_latex.zip",
                           out.getvalue(), "application/zip")

    # -- LaTeX / PDF export ---------------------------------------------------

    @classmethod
    def _tex_escape(cls, text: str) -> str:
        """LaTeX-escape ``text``; the rule lives in ``results_overview``.

        Delegated, not redefined: this was the only copy of the rule and the
        export module needed the same one, so the definition moved into
        ``results_overview.tex_escape`` and this method keeps the call sites
        (and the panel's public name) working.
        """
        return tex_escape(text)

    @staticmethod
    def _downscale_png_bytes(png: bytes, target_px: int = 1400) -> bytes:
        """Shrink an embedded PNG so the PDF stays printable-sized.

        The relative-scan PNGs are saved at ~2370x1469 px; embedded
        at 0.62\\textwidth (~16 cm) that is far beyond the ~300 dpi a
        printer resolves, and each copy costs ~1.5 MB in the PDF
        (17 MB total, user report 2026-11-21).  Downscale to
        ``target_px`` on the long edge with PIL; returns the input
        unchanged when PIL is missing or the image is already small.
        """
        try:
            import io
            from PIL import Image
        except ImportError:
            return png
        try:
            img = Image.open(io.BytesIO(png))
            w, h = img.size
            long_edge = max(w, h)
            if long_edge <= target_px:
                return png
            factor = target_px / long_edge
            img = img.resize((max(1, int(w * factor)),
                              max(1, int(h * factor))),
                             Image.LANCZOS)
            out = io.BytesIO()
            img.save(out, format="PNG", optimize=True)
            return out.getvalue()
        except Exception:
            return png

    def _latex_bytes(self, on_page=None) -> bytes:
        """LaTeX source: one page per calculation, in the ticked order.

        Per calculation: name, then the ticked structure images side by
        side (2D SMILES, 3D ball-and-stick, 3D optimized viewer style),
        then the RSS scan PNG, then the metric list.
        \newpage between calculations.  With more than two images the
        width shrinks so all fit on one line.

        ``on_page(done, total)`` is called after each calculation's page;
        drawing the structures is the expensive part, so it fires there.
        """
        assert self._table is not None
        want_2d = bool(self._show_2d.value)
        want_3d = bool(self._show_3d.value)
        want_o3d = bool(getattr(self, "_show_3d_opt", None)
                        and self._show_3d_opt.value)
        img_dir = "images"
        lines = [
            r"\documentclass[a4paper]{article}",
            r"\usepackage[margin=2cm]{geometry}",
            r"\usepackage{graphicx}",
            r"\usepackage{longtable}",
            r"\usepackage{booktabs}",
            r"\setlength{\parindent}{0pt}",
            r"\begin{document}",
        ]
        images: List[tuple] = []  # (arcname, image bytes)
        used_names: set = set()

        def _add_image(png: bytes, label: str, kind: str) -> str:
            """Central image naming for BOTH the .tex and the ZIP.

            <calc>_<kind>.<ext> under images/, sanitized (no spaces or
            special chars) - the LaTeX-ZIP writes exactly these names.
            """
            import re as _re
            base = _re.sub(r"[^A-Za-z0-9_-]+", "_",
                           os.path.basename(label.rstrip("/")))
            ext = "pdf" if png[:5] == b"%PDF-" else "png"
            name = f"{img_dir}/{base}_{kind}.{ext}"
            n = 0
            while name in used_names:  # same calc+kind twice? keep unique
                n += 1
                name = (f"{img_dir}/{base}_{kind}{n}.{ext}")
            used_names.add(name)
            images.append((name, png))
            return name

        for _i, row in enumerate(self._table["rows"], start=1):
            formula = molecular_formula(row["path"])
            # The plain name is escaped here; the formula escapes its OWN
            # text inside formula_to_latex (before adding the subscripts, so
            # `C$_{33}$` keeps its underscores) and is handed this class's
            # escaping function so the tree keeps one LaTeX rule. A
            # formula built from a hostile coordinate file used to reach
            # `\input{...}` and `\end{verbatim}` unescaped.
            head_latex = self._tex_escape(row["label"])
            if formula:
                head_latex += " (" + formula_to_latex(
                    formula, escape=self._tex_escape) + ")"
            lines.append(r"\begin{center}\textbf{"
                         + head_latex + r"}\end{center}")
            lines.append(r"\par\bigskip")
            smiles = get_smiles(row["path"])
            # Collect ALL ticked structure images, then place them side
            # by side; 0.25\textwidth each for two, smaller for more.
            n_struct = (int(want_2d) + int(want_3d)
                        + int(want_o3d))
            width = {1: 0.9, 2: 0.45, 3: 0.30}.get(n_struct, 0.22)
            struct_blocks = []
            if want_2d and smiles:
                # Vector 2D in the PDF: the calc's own SMILES.png stays
                # the on-disk raster for later runs, but the LaTeX export
                # embeds the redrawn PDF variant (crisp at any zoom).
                # Fall back to the raster file when the vector draw
                # fails (RDKit absent or unparseable SMILES).
                _vec = smiles_png_bytes(smiles, fmt="pdf")
                if _vec:
                    png = _vec
                else:
                    _smp = os.path.join(row["path"], "SMILES.png")
                    png = (open(_smp, "rb").read()
                           if os.path.exists(_smp) else None)
                if png:
                    struct_blocks.append(
                        rf"\includegraphics[width={width}\textwidth]"
                        rf"{{{_add_image(png, row['label'], '2d_smiles')}}}")
            def _xyz_call(path):
                return initial_xyz_png_bytes(
                    path, show_h=self._show_h.value, fmt="pdf")
            def _o3d_call(path):
                return optimized_3d_png_bytes(
                    path, show_h=self._show_h.value, fmt="pdf")
            for enabled, fn in (
                    (want_3d, _xyz_call),
                    (want_o3d, _o3d_call)):
                if not enabled:
                    continue
                png = fn(row["path"])
                if png:
                    kind = "3d_skeleton" if fn is _xyz_call \
                        else "3d_optimized"
                    struct_blocks.append(
                        rf"\includegraphics[width={width}\textwidth]"
                        rf"{{{_add_image(png, row['label'], kind)}}}")
            if struct_blocks:
                lines.append(r"\begin{center}")
                lines.append(r"\hfill".join(struct_blocks))
                lines.append(r"\end{center}")
                lines.append(r"\par\bigskip")
            rel_only = [
                p for p in list_rss_pngs(row["path"])
                if p["rel"].endswith("scan_relative.png")
            ]
            if rel_only:
                try:
                    # Vector variant first (redrawn from the .dat, crisp
                    # at any zoom); the raster PNG is the fallback when
                    # no scan data can be parsed.
                    _vec = rss_plot_pdf_bytes(row["path"])
                    if _vec is not None:
                        scan_png = _vec
                    else:
                        with open(rel_only[0]["abs"], "rb") as fh:
                            scan_png = self._downscale_png_bytes(
                                fh.read(8 * 1024 * 1024), target_px=1400)
                    path = _add_image(scan_png, row["label"], "rss")
                    lines.append(
                        r"\begin{center}"
                    rf"\includegraphics[width=0.62\textwidth]{{{path}}}"
                    r"\end{center}")
                    lines.append(r"\par\bigskip")
                except OSError:
                    pass
            # Metric list as a two-column table (value column not escaped
            # twice: format_value already produced a display string).
            from delfin.analysis.results_overview import format_value
            lines.append(r"\begin{longtable}{p{0.45\textwidth}"
                         r"p{0.45\textwidth}}")
            lines.append(r"\toprule")
            lines.append(r"Quantity & Value \\")
            lines.append(r"\midrule")
            lines.append(r"\endhead")
            for col in self._table["columns"]:
                raw = row["values"].get(col["id"])
                shown = ("-" if raw is None
                         else self._tex_escape(format_value(raw)))
                lines.append(self._tex_escape(col["label"]) + " & "
                             + shown + r" \\")
            lines.append(r"\bottomrule")
            lines.append(r"\end{longtable}")
            # Optional follow-up page: SMILES and the initial
            # coordinates, both machine-readable text (verbatim).
            if getattr(self, "_show_details", None) \
                    and self._show_details.value:
                lines.append(r"\newpage")
                lines.append(r"\begin{center}\textbf{"
                             + head_latex + r" --- details}\end{center}")
                lines.append(r"\par\bigskip")
                if smiles:
                    lines.append(r"\textbf{SMILES:}\\")
                    lines.append(latex_smiles_block(
                        smiles, self._tex_escape))
                coords = coordinates_page_lines(row["path"])
                if coords and (not getattr(self, "_stage_select", None)
                               or not self._stage_select.value
                               or "initial" in self._stage_select.value):
                    lines.append(r"\textbf{Initial coordinates (initial.xyz):}\\")
                    lines.append(r"\begin{verbatim}")
                    lines.extend(coords)
                    lines.append(r"\end{verbatim}")
                # Every redox stage with its own geometry and SMILES:
                # DELFIN writes ox_step_1 / red_step_1..3 as ORCA inputs,
                # and a published figure set needs the structure of each
                # state, not only of S0.  The "Show stages" selector
                # decides which of them appear.
                for state in self._stage_geometries(row["path"]):
                    stage = state["stage"]
                    if stage == "S0":
                        continue  # already printed above
                    lines.append(r"\par\bigskip")
                    lines.append(r"\textbf{State " + self._tex_escape(stage)
                                 + r":}\\")
                    state_smiles = _smiles_from_coordinates(
                        state["xyz"], state.get("charge"))
                    if state_smiles:
                        lines.append(r"\textbf{SMILES:}\\")
                        # \texttt only needs the brace-like specials
                        # escaped; a backslash in a SMILES is a bond
                        # direction, not a TeX command, so \textbackslash{}
                        # is what should reach the page.
                        lines.append(latex_smiles_block(
                            state_smiles, self._tex_escape))
                    lines.append(r"\textbf{Coordinates:}\\")
                    lines.append(r"\begin{verbatim}")
                    lines.extend(state["xyz"].splitlines())
                    lines.append(r"\end{verbatim}")
            lines.append(r"\newpage")
            if on_page is not None:
                on_page(_i, len(self._table["rows"]))
        lines.append(r"\end{document}")
        # Store the LaTeX text under .tex key so the handler can also
        # offer the raw source; images ride along in the zip when asked.
        self._latex_images = images
        return ("\n".join(lines)).encode("utf-8")

    def _on_export_latex(self, _btn=None) -> None:
        if self._table is None:
            self._export_status.value = (
                "<span style='color:#dc3545'>Build a table first.</span>")
            return
        import time as _time

        start = _time.monotonic()
        rows = len(self._table["rows"]) if self._table else 0
        # Three phases with comparable weight: build each page (the image
        # drawing), write the files into the build dir, compile. pdflatex
        # has no progress output we could parse, so the compile phase runs a
        # ticker thread that advances within its own reserved slot -- an
        # estimate that keeps moving and never claims 100 % before the PDF
        # exists.
        n_pages = max(rows, 1)
        total = n_pages + 2

        def _tick(done, total_units, stage):
            self._export_status.value = self._progress_html(
                done, total_units, "results_overview.pdf",
                elapsed=_time.monotonic() - start, stage=stage)

        _tick(0, total, "building page 1")
        try:
            tex = self._latex_bytes(
                on_page=lambda done, _n: _tick(
                    done, total, f"building page {min(done + 1, n_pages)}")
            ).decode("utf-8")
        except Exception as exc:  # noqa: BLE001 - one bad image/SMILES
            # must never freeze the status line; the ZIP button stays
            # available as a fallback export.
            self._export_status.value = (
                "<span style='color:#dc3545'>LaTeX source build failed: "
                + _html.escape(repr(exc)[:300]) + "</span>")
            return
        # PDF when pdflatex is available; else the source alone.
        _tick(n_pages, total, "writing the build directory")
        pdf = None
        pdf_err = ""
        try:
            import shutil
            import subprocess
            if shutil.which("pdflatex") is None:
                # Say what is true. The old code fell through to the generic
                # no-log message, which guesses "binary missing or not
                # executable?" -- and guessed wrong on a machine where
                # pdflatex was installed and only its format was unreachable.
                self._export_status.value = (
                    "<span style='color:#dc3545'>pdflatex is not on PATH "
                    "in this environment - use the LaTeX-ZIP "
                    "(tex + images) button instead.</span>")
                self._latex_source = tex
                return
            # pdflatex needs writable TeX-MF variables; on this cluster the
            # real HOME paths are read-only and the format build would fail
            # ("I can't find the format file pdflatex.fmt").
            env = dict(os.environ)
            with tempfile.TemporaryDirectory() as td:
                # A per-export texmf tree: a previous run that died mid
                # format-build leaves a corrupt pdflatex.fmt in a shared
                # tree, and every later export then fails instantly with
                # "Fatal error occurred, no output PDF" (observed
                # 2026-11-22). It lives inside the export's temporary
                # directory, so it is removed with it after the run.
                tmp_texmf = os.path.join(td, "texmf")
                os.makedirs(os.path.join(tmp_texmf, "web2c"), exist_ok=True)
                for var in ("TEXMFHOME", "TEXMFVAR", "VARTEXMF"):
                    env[var] = tmp_texmf
                # ... and carry the installation's prebuilt format into that
                # tree: an empty TEXMFVAR is not enough, because kpathsea
                # looks for pdflatex.fmt ONLY under TEXMFVAR-class paths, so
                # emptying it makes pdflatex exit before it writes a log.
                fmt_problem = _seed_pdflatex_format(tmp_texmf)
                with open(os.path.join(td, "doc.tex"), "w",
                          encoding="utf-8") as fh:
                    fh.write(tex)
                for name, png in self._latex_images:
                    os.makedirs(os.path.join(td, os.path.dirname(name)),
                                exist_ok=True)
                    with open(os.path.join(td, name), "wb") as fh:
                        fh.write(png)
                _tick(n_pages + 1, total, "compiling with pdflatex")
                try:
                    # A document built from data files is not allowed to
                    # run shell commands or read outside its own directory.
                    # `-no-shell-escape` disables \write18; the openin
                    # restriction is the second half, because \input and
                    # \openin do not go through \write18 at all -- that is
                    # the path `\input{/etc/hostname}` took. Escaping the
                    # interpolated text is the first line of defence; this
                    # is the one that holds if a new interpolation is added
                    # later and forgets it.
                    # pdflatex prints nothing parseable while it runs, so a
                    # ticker holds the bar awake: without it the export looks
                    # frozen from "compiling" to done, which is the phase the
                    # user asked to be covered. The ticker is a daemon and is
                    # stopped in `finally` -- an exception must not leave a
                    # thread redrawing a finished status line.
                    _stop = threading.Event()

                    def _ticker() -> None:
                        steps = 0
                        while not _stop.wait(1.0):
                            steps = min(steps + 1, 8)
                            _tick(n_pages + 1.0 + steps / 10.0, total,
                                  "compiling with pdflatex")

                    _thr = threading.Thread(target=_ticker, daemon=True)
                    _thr.start()
                    try:
                        proc = subprocess.run(
                            ["pdflatex", "-interaction=nonstopmode",
                             "-halt-on-error", "-no-shell-escape",
                             "-cnf-line=openin_any=p",
                             "doc.tex"],
                            cwd=td, capture_output=True, timeout=120, env=env)
                    finally:
                        _stop.set()
                        _thr.join(timeout=2)
                    pdf_path = os.path.join(td, "doc.pdf")
                    if proc.returncode == 0 and os.path.exists(pdf_path):
                        with open(pdf_path, "rb") as fh:
                            pdf = fh.read()
                except (OSError, subprocess.TimeoutExpired) as exc:
                    pdf = None
                    pdf_err = repr(exc)
                # Diagnose the silent failure path: without the last
                # log lines the status shows only "unavailable" and the
                # real cause (format build, LaTeX error) stays invisible.
                if pdf is None:
                    log = os.path.join(td, "doc.log")
                    if os.path.exists(log):
                        with open(log, "r", encoding="utf-8",
                                  errors="replace") as fh:
                            tail = fh.read().splitlines()[-6:]
                            pdf_err = " | ".join(tail)
                    elif fmt_problem:
                        # The format never got into the tree, so pdflatex
                        # could not start: name that, not a missing binary.
                        pdf_err = fmt_problem
                    elif pdf_err:
                        pdf_err = f"pdflatex failed: {pdf_err}"
                    else:
                        # No log and no exception: report pdflatex' own
                        # words. `capture_output` keeps them; dropping them
                        # is what forced the old message to guess.
                        detail = ""
                        for stream in (proc.stderr, proc.stdout):
                            text = (stream or b"").decode(
                                "utf-8", "replace").strip()
                            if text:
                                detail = text.splitlines()[-2:]
                                detail = " | ".join(
                                    line.strip() for line in detail)
                                break
                        pdf_err = (f"pdflatex exited "
                                   f"{proc.returncode} and wrote no log: "
                                   f"{detail or 'no output'}")
        except Exception as exc:  # noqa: BLE001 - pdflatex optional
            pdf = None
            pdf_err = repr(exc)
        # PDF only: the editable source ships in the LaTeX-ZIP button
        # (results.tex + all referenced images, consistent names).
        if pdf:  # noqa: SIM108 - the branches set different status text
            _tick(total, total, "compiled")
            self._export_status.value = (
                "<span style='color:#856404'>Transferring the PDF ...</span>")
            self._export_bytes("results_overview.pdf",
                               pdf, "application/pdf")
        else:
            self._export_status.value = (
                "<span style='color:#dc3545'>pdflatex failed - use the "
                "LaTeX-ZIP (tex + images) button instead. Cause: "
                + _html.escape(pdf_err[-300:]) + "</span>")
        self._latex_source = tex

    def _render(self) -> None:
        """Re-render table + PNG section from current state."""
        if self._table is None:
            return
        self._status.value = rows_to_markdownish(
            self._table["columns"], self._table["rows"], self._sort)
        # Gallery: ONE cross-calculation grid. Each calc contributes its
        # relative scan (per-calc chunking can never fill a row, since
        # one calc has only one relative PNG).
        png_html = []
        cells = []
        for row in self._table["rows"]:
            rels = list_rss_pngs(row["path"])
            if self._png_mode == "paths":
                if rels:
                    items = "".join(
                        f"<li><code>{_html.escape(p['rel'])}</code></li>"
                        for p in rels)
                    png_html.append(
                        f"<details><summary>RSS-PNGs: "
                        f"{_html.escape(row['label'])}"
                        f" ({len(rels)})</summary><ul>{items}</ul></details>")
                continue
            rel_only = [
                p for p in rels
                if p["rel"].endswith("scan_relative.png")
            ]
            shown = rel_only or rels[:1]
            if not shown:
                continue
            width = int(640 * self._png_size.value / 100)
            for p in shown:
                try:
                    with open(p["abs"], "rb") as fh:
                        data = fh.read(8 * 1024 * 1024)
                    b64 = _base64.b64encode(data).decode("ascii")
                    cells.append(
                        f"<td style='padding:6px;text-align:center;"
                        f"vertical-align:top'>"
                        f"<img src='data:image/png;base64,{b64}'"
                        f" alt='' style='width:{width}px;height:auto'>"
                        f"<br><small>{_html.escape(row['label'])}</small></td>")
                except OSError:
                    cells.append(
                        f"<td style='color:#dc3545'>{_html.escape(p['rel'])}"
                        f"</td>")
        if self._png_mode == "inline" and cells:
            cols = self._png_cols.value
            rows_png = []
            # Explicit rows: the dashboard panel can be narrower than
            # cols*width, so a max-width container would be clamped and
            # show fewer images per row than asked.
            for i in range(0, len(cells), cols):
                rows_png.append("<tr>" + "".join(cells[i:i + cols]) + "</tr>")
            png_html.append(
                "<table style='border-collapse:collapse'>"
                + "".join(rows_png) + "</table>")
        self._pngs.value = (
            RO_CARD_H("Relaxed surface scan PNGs") + "".join(png_html)
            if png_html else "")
        # Click-to-sort wiring: the column headers carry an onclick
        # attribute that calls window.__roSort(idx); that function (sent
        # once via ctx.add_init_js) clicks the matching hidden button.
        # HTML widgets cannot call Python directly, so the buttons stay
        # as the Python-side targets but are invisible (no extra row).
        sort_btns = [
            widgets.Button(description=f"⇅ {c['label'][:28]}", layout=widgets.Layout(
                display="none"))
            for c in self._table["columns"]
        ]
        for btn, col in zip(sort_btns, self._table["columns"]):
            btn.ro_sort_col = col["id"]
            # CSS class is the JS->Python bridge: the header link carries
            # data-col=<id>, the matching hidden button this class.
            btn.add_class(f"ro-sort-btn-{col['id']}")
            btn.on_click(self._on_sort)
        self._sortbar.children = tuple(sort_btns)
        self._sortbar.add_class("ro-sortbar")

    def init_js(self) -> str:
        """Startup JS: header clicks click the matching hidden button.

        A MutationObserver re-binds after every re-render of the HTML
        widget (each render replaces the table DOM).
        """
        return """
(function () {
  if (window.__roStyle) { return; }
  window.__roStyle = true;
  var css = document.createElement('style');
  css.textContent = [
    ".ro-tab-root .widget-button{border-radius:8px;border:1px solid #94a3b8;",
    "background:#f1f5f9;padding:0 16px;font-size:13px;color:#0f172a}",
    ".ro-tab-root .widget-button button,.ro-tab-root .widget-button",
    "{display:flex;align-items:center;justify-content:center;",
    "min-height:30px;text-align:center;line-height:1.2}",
    ".ro-tab-root .widget-button:hover{border-color:#2563eb;background:#eff6ff}",
    ".ro-tab-root .widget-button-primary{background:#2563eb;color:#fff;",
    "border-color:#1d4ed8;font-weight:600}",
    ".ro-tab-root .widget-select select,",
    ".ro-tab-root .widget-selectmultiple select",
    "{border:1px solid #94a3b8;border-radius:8px;padding:5px 6px;",
    "font-size:13px;background:#fff;color:#0f172a;",
    "box-shadow:inset 0 1px 2px rgba(15,23,42,.06)}",
    ".ro-tab-root .widget-selectmultiple select{min-height:220px}",
    ".ro-tab-root .widget-selectmultiple select:focus",
    "{outline:2px solid #93c5fd;border-color:#2563eb}",
    ".ro-tab-root .widget-slider .ui-slider-handle{border-radius:50%;",
    "border-color:#2563eb;background:#2563eb}",
    ".ro-tab-root .widget-accordion{border:1px solid #e2e8f0;",
    "border-radius:10px;background:#fff;padding:2px}",
    ".ro-tab-root .widget-accordion .widget-accordion-title",
    "{background:#f8fafc;border-radius:8px;font-weight:600;",
    "color:#0f172a}",
    ".ro-tab-root .widget-checkbox label{font-size:13px;color:#0f172a}",
    ".ro-tab-root .widget-text input,",
    ".ro-tab-root .widget-combobox input",
    "{border:1px solid #94a3b8;border-radius:8px;padding:5px 8px;",
    "font-size:13px;background:#fff;color:#0f172a}",
    ".ro-tab-root .widget-text input::placeholder,",
    ".ro-tab-root .widget-combobox input::placeholder",
    "{color:#94a3b8;font-style:italic}",
    ".ro-tab-root .widget-label{font-size:12px;color:#334155}"
  ].join("");
  document.head.appendChild(css);
  // Sort binding must survive a second create_tab/init_js call: the
  // style guard above returns early and would skip the bind setup
  // (that was the lost-sorting bug). The bind guard lives inside
  // __roSortBind instead.
  if (!window.__roSortBind) {
  window.__roSortBind = function (root) {
    (root || document).querySelectorAll('a.ro-sort').forEach(function (a) {
      if (a.__roBound) { return; }
      a.__roBound = true;
      a.addEventListener('click', function (ev) {
        ev.preventDefault();
        var col = a.getAttribute('data-col');
        var btn = document.querySelector('.ro-sortbar .ro-sort-btn-' + col);
        if (btn) { btn.click(); }
      });
    });
  };
  new MutationObserver(function (muts) {
    muts.forEach(function (m) {
      m.addedNodes.forEach(function (n) {
        if (n.nodeType === 1) { window.__roSortBind(n); }
      });
    });
  }).observe(document.body, {childList: true, subtree: true});
  window.__roSortBind();
  }
})();
"""


def create_tab(ctx: Any):
    """Create the Results Overview tab. Returns ``(widget, refs)``."""
    panel = ResultsOverviewPanel(ctx)
    init = getattr(ctx, "add_init_js", None)
    if callable(init):
        init(panel.init_js())
    return panel.widget, {"results_overview": panel}


try:  # Register additively; create_dashboard stays untouched.
    from delfin.dashboard.tab_registry import register_tab
    register_tab("results_overview", "Results Overview", create_tab,
                 order=8100)
except Exception:  # pragma: no cover
    pass
