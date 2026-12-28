"""A Gibbs profile as a table: CSV, XLSX, LaTeX, and the JSON behind them.

``export.py`` is the last step of the package (see
``docs/GIBBS_PROFILE.md``)::

    discover.py   folder(s)        -> [SpeciesRecord]
    route.py      [SpeciesRecord]  -> Route
    energies.py   Route + records  -> Profile
    analysis.py   Profile          -> Profile (spans, selectivities)
    export.py     Profile          -> table rows -> CSV / XLSX / LaTeX / JSON,
                                      figure (energy_profile) -> PNG / SVG

Two tables, because they answer two questions:

* :func:`table` -- one row per state: what the profile says. ``dG`` against
  the reference state, the total ``G`` in Hartree, the state's kind, its
  temperature and how many fragments it is made of.
* :func:`provenance` -- one row per state: where those numbers came from.
  The output each fragment was read from, relative to the reaction folder,
  the method and basis, the temperature, the standard state and the
  ``1 atm -> 1 M`` shift that was actually applied, the entropy model, the
  state's charge and each fragment's multiplicity.

Nothing here recomputes an energy. ``energies.build_profile`` priced every
state once and converted to the route's unit once; export reads those
numbers and refuses what it refused. The one number it derives is the
standard-state shift (:func:`applied_shift`), and it derives it *from the
stored values* rather than by repeating the shift formula -- see below.

What every format keeps, and why each one is a defect if it slips
-----------------------------------------------------------------

* **A quantity is named for what it is.** ``route.energy: electronic``
  prices total electronic energies, so its columns say ``E`` and ``dE``;
  ``gibbs`` and ``composite`` are free energies and say ``G`` and ``dG``. A
  ``dE`` column headed ``dG`` is a wrong number that looks right, which is
  the one error a reader cannot catch.
* **The unit is in the header, never in the number.** ``dG (kcal/mol)``,
  ``T (K)``. The conversions themselves come from
  :mod:`delfin.common.units` -- one table of factors for the whole tree --
  and this module defines no constant of its own.
* **Every text cell is neutralised.** State names, fragment keys, method
  strings and output paths are read from files on disk, so a state called
  ``=HYPERLINK("x")`` is a formula to a spreadsheet program unless it is
  defused: CSV cells go through
  :func:`delfin.common.spreadsheet_cells.neutralise_formula`, XLSX cells
  through the same module's ``as_text`` (a cell openpyxl took for a formula
  is marked a string cell again). CSV and XLSX need *different* rules, which
  is why both are used rather than one applied to both.
* **LaTeX escaping is the tree's one rule**, ``results_overview.tex_escape``
  -- not a second, weaker copy here.
* **Files are written whole.** A reader sees the previous file or the new
  one, never a half-written table: the bytes go through
  ``delfin.agent.state_file.write_bytes_atomic`` and the JSON through
  ``write_json_atomic``. (The dashboard's ``output_guard.guarded_output`` is
  an ipywidgets ``Output`` factory that defers a background thread's widget
  write during dashboard init -- it takes no path and writes no file, so it
  cannot be a write path here. Recorded in ``scratch/PR.md``.)

What the profile cannot say yet
-------------------------------

``SpeciesRecord`` carries no program version, so the provenance block does
not state one: an ORCA 6.1.1 result and an ORCA 5 one are not distinguished
by anything the core records today. Adding the field belongs in ``types.py``
and ``discover.py``, not in an export layer that would guess it.
"""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from delfin.analysis.results_overview import format_value, tex_escape
from delfin.common import units as _units
from delfin.common.spreadsheet_cells import as_text, neutralise_formula

from .energies import state_composition
from .types import GibbsProfileError, Kind, Profile, ProfilePoint, Route

__all__ = [
    "NOT_COMPUTED", "NOT_STATED", "NOT_APPLIED", "FORMATS",
    "state_columns", "provenance_columns", "table", "provenance",
    "applied_shift", "to_csv", "to_xlsx", "to_latex", "to_json", "write_all",
]

#: Which symbol an energy column is reported with. ``electronic`` is a total
#: electronic energy and may never be called G; ``gibbs`` and ``composite``
#: are free energies (composite = E(single point) + (G - E)(freql)).
_QUANTITY = {"gibbs": "G", "electronic": "E", "composite": "G"}

#: The number a cell shows for a state that has none: an uncomputed saddle
#: (a hump, by design) or a state left out under ``allow_missing``.
NOT_COMPUTED = "not computed"

#: What a field says when the output did not: never a guess, and never a
#: blank that reads as "zero" or "gas phase".
NOT_STATED = "not stated"

#: A shift cell for a route measured at 1 atm: none was applied, and a 0.0
#: there would read as "applied, and it came to nothing".
NOT_APPLIED = "not applied (1 atm)"


# --------------------------------------------------------------------------
# units -- one factor, from the tree's one table


def _unit_factor(route: Route) -> float:
    """kcal/mol -> the route's unit: the factor ``build_profile`` applied."""
    from .energies import _unit_scale
    return _unit_scale(route)


def _unit_label(profile: Profile) -> str:
    """The unit as a column header states it."""
    _unit_factor(profile.route)          # refuses an unknown unit
    return profile.route.units


def _quantity(profile: Profile) -> str:
    """``G`` or ``E``: what the profile's energies are."""
    try:
        return _QUANTITY[profile.route.energy]
    except KeyError:
        raise GibbsProfileError(
            f"route energy {profile.route.energy!r} is not one of "
            f"('gibbs', 'electronic', 'composite')") from None


# --------------------------------------------------------------------------
# the state table


def _state_temperature(profile: Profile, point: ProfilePoint
                       ) -> Optional[float]:
    """The temperature the state's fragments were computed at.

    ``build_profile`` refuses records at two temperatures, so any fragment
    answers for the state; the route's temperature is the fallback for a
    state whose fragments record none.
    """
    by_key = {record.key: record for record in profile.records}
    for key in point.fragments:
        record = by_key.get(key)
        if record is not None and record.temperature_k is not None:
            return float(record.temperature_k)
    return profile.route.temperature_k


def state_columns(profile: Profile) -> List[Dict[str, str]]:
    """The state table's columns, each carrying its unit where it has one."""
    quantity = _quantity(profile)
    unit = _unit_label(profile)
    total = "G" if quantity == "G" else "E"
    return [
        {"id": "state", "label": "State"},
        {"id": "kind", "label": "Kind"},
        {"id": "dg", "label": f"d{quantity} ({unit})"},
        {"id": "total", "label": f"{total} (Eh)"},
        {"id": "temperature", "label": "T (K)"},
        {"id": "fragments", "label": "Fragment count"},
    ]


def table(profile: Profile) -> Dict[str, Any]:
    """The profile as ``{"columns": [...], "rows": [...]}``.

    The shape ``results_overview.build_table`` returns, so the same readers
    and ``results_overview.sort_table`` work on it. A row is::

        {"state": "TS-1", "label": "TS-1", "values": {"dg": 12.55, ...}}

    ``values`` holds the stored numbers -- ``None`` where a state has none,
    never a zero-filled substitute. Turning them into cells is the writer's
    job, because CSV, XLSX and LaTeX disagree about what an empty cell is.
    """
    columns = state_columns(profile)
    rows: List[Dict[str, Any]] = []
    for point in profile.points:
        rows.append({
            "state": point.state,
            "label": point.state,
            "values": {
                "state": point.state,
                "kind": point.kind.value,
                "dg": point.dg_kcal,
                "total": point.g_total_eh,
                "temperature": _state_temperature(profile, point),
                "fragments": len(point.fragments),
            },
        })
    return {"columns": columns, "rows": rows}


# --------------------------------------------------------------------------
# provenance -- one row per state: where its numbers came from


def applied_shift(profile: Profile, point: ProfilePoint) -> Optional[float]:
    """The standard-state shift this state's dG actually carries.

    Derived from the stored numbers, not by repeating the shift formula:
    ``build_profile`` wrote ``dG = (G - G_ref) * HARTREE_TO_KCAL + shift``
    (then converted to the route's unit), so subtracting the raw difference
    leaves exactly the ``1 atm -> 1 M`` and concentration terms that were
    applied. Re-deriving it with :func:`~.types.standard_state_shift_kcal`
    here would be a second arithmetic that could drift from the first; this
    way a shift the profile did *not* apply cannot be reported as one it did.

    ``None`` when the state has no number (a hump, or a missing state).
    """
    if point.dg_kcal is None or point.g_total_eh is None:
        return None
    reference = profile.point(profile.route.reference)
    if reference.g_total_eh is None:
        return None
    raw = ((point.g_total_eh - reference.g_total_eh)
           * _units.HARTREE_TO_KCAL_MOL * _unit_factor(profile.route))
    return float(point.dg_kcal) - raw


def _fragment_records(profile: Profile, point: ProfilePoint
                      ) -> List[Any]:
    """The records behind one state, in the state's fragment order."""
    by_key = {record.key: record for record in profile.records}
    return [by_key[key] for key in point.fragments if key in by_key]


def _joined(values: Sequence[Any], *, empty: str = NOT_STATED) -> str:
    """``a; b`` for the distinct non-empty values, or *empty* when none."""
    seen: List[str] = []
    for value in values:
        if value is None:
            continue
        text = str(value).strip()
        if text and text not in seen:
            seen.append(text)
    return "; ".join(seen) if seen else empty


def _multiplicity_text(records: Sequence[Any]) -> str:
    """Each fragment's multiplicity, e.g. ``1 + 1`` for a bimolecular state.

    Listed rather than summed: a state's charge adds up, its multiplicity
    does not, and a summed ``2`` would read as a triplet.
    """
    values = [record.multiplicity for record in records]
    if not values or all(value is None for value in values):
        return NOT_STATED
    return " + ".join(NOT_STATED if value is None else str(value)
                      for value in values)


def _state_charge(profile: Profile, point: ProfilePoint) -> Any:
    """The state's charge, summed over its fragments (``None`` if unknown)."""
    by_key = {record.key: record for record in profile.records}
    from .types import State
    state = State(name=point.state, fragments=tuple(point.fragments),
                  kind=point.kind)
    _counts, charge, _unknown = state_composition(state, by_key)
    return charge


def provenance_columns(profile: Profile) -> List[Dict[str, str]]:
    """The provenance table's columns."""
    unit = _unit_label(profile)
    return [
        {"id": "state", "label": "State"},
        {"id": "output", "label": "Output (relative to the reaction folder)"},
        {"id": "method", "label": "Method"},
        {"id": "basis", "label": "Basis set"},
        {"id": "temperature", "label": "T (K)"},
        {"id": "standard_state", "label": "Standard state"},
        {"id": "shift", "label": f"1 atm -> 1 M shift ({unit})"},
        {"id": "entropy", "label": "Entropy model"},
        {"id": "charge", "label": "Charge (state sum)"},
        {"id": "multiplicity", "label": "Multiplicity (per fragment)"},
    ]


def provenance(profile: Profile) -> Dict[str, Any]:
    """Per state: the outputs it was read from and the conditions they were run at.

    ``route.standard_state`` is what the profile was measured under; the
    ``shift`` column is the number that convention added to this state, so
    "1 M" is not a claim the reader has to take on trust -- the reference
    state shows ``0.0`` and a one-fragment state of a bimolecular reaction
    shows one shift, while a ``1 atm`` route shows :data:`NOT_APPLIED`.
    """
    route = profile.route
    standards = {"1atm": "1 atm", "1M": "1 M"}
    standard = standards.get(route.standard_state, route.standard_state)
    shift_applied = route.standard_state == "1M"
    rows: List[Dict[str, Any]] = []
    for point in profile.points:
        records = _fragment_records(profile, point)
        shift = applied_shift(profile, point)
        if not shift_applied:
            shift_cell: Any = NOT_APPLIED
        elif shift is None:
            shift_cell = NOT_COMPUTED
        else:
            shift_cell = shift
        rows.append({
            "state": point.state,
            "label": point.state,
            "values": {
                "state": point.state,
                "output": _joined([record.path for record in records],
                                  empty=NOT_COMPUTED),
                "method": _joined([record.method for record in records]),
                "basis": _joined([record.basis for record in records]),
                "temperature": _state_temperature(profile, point),
                "standard_state": standard,
                "shift": shift_cell,
                "entropy": _joined([record.entropy_model for record in records]),
                "charge": _state_charge(profile, point),
                "multiplicity": _multiplicity_text(records),
            },
        })
    return {"columns": provenance_columns(profile), "rows": rows}


# --------------------------------------------------------------------------
# cells -- one rule per format


def _csv_cell(value: Any) -> Any:
    """One CSV cell: text neutralised, numbers as ``format_value`` writes them.

    ``neutralise_formula`` is applied first and to every value (it is a no-op
    for a number and for any string that is not formula-like), then
    ``format_value``: the order the results-overview CSV writer uses, so only
    stored strings are touched by the neutraliser and a negative number is
    written as the number it is (``-62.7509``, not ``'-62.7509``).
    """
    if value is None:
        return NOT_COMPUTED
    return format_value(neutralise_formula(value))


def _tex_cell(value: Any) -> str:
    """One LaTeX cell: numbers formatted, text escaped, ``None`` named."""
    if value is None:
        return NOT_COMPUTED
    if isinstance(value, str):
        return tex_escape(value)
    if isinstance(value, bool):
        return "true" if value else "false"
    return format_value(value)


# --------------------------------------------------------------------------
# the writers


def _write_bytes(path: Path, payload: bytes) -> Path:
    """The one write path for the text formats: whole file or none.

    ``write_bytes_atomic`` is the keeper of the temp-file-then-rename; a crash
    between truncation and the last byte would otherwise leave a table that
    opens and is missing its last states.
    """
    from delfin.agent.state_file import write_bytes_atomic

    path = Path(path)
    write_bytes_atomic(path, payload)
    return path


def _csv_text(tables: Sequence[Dict[str, Any]]) -> str:
    """The tables as one CSV file, each block under its own header row.

    Delimiter ``;`` and ``format_value`` numbers: the dialect the
    results-overview export writes, so the two files open the same way.
    """
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter=";", lineterminator="\n")
    for index, table_ in enumerate(tables):
        if index:
            writer.writerow([])
        writer.writerow([neutralise_formula(column["label"])
                         for column in table_["columns"]])
        for row in table_["rows"]:
            cells = []
            for column in table_["columns"]:
                value = row["values"].get(column["id"])
                if column["id"] == "total" and isinstance(value, float):
                    # a total in Eh: 4 decimals is 0.06 kcal/mol, so 8
                    cells.append(f"{value:.8f}")
                    continue
                cells.append(_csv_cell(value))
            writer.writerow(cells)
    return buf.getvalue()


def to_csv(profile: Profile, path: Any) -> Path:
    """Write the state table and the provenance block as one CSV file.

    Both blocks are in the file because either alone is misleading: the
    numbers without their conditions are a table of numbers, and the
    conditions without the numbers are a log. They are separated by a blank
    row, each with its own header.
    """
    return _write_bytes(Path(path), _csv_text(
        [table(profile), provenance(profile)]).encode("utf-8"))


def _xlsx_bytes(profile: Profile) -> bytes:
    """The workbook: a ``States`` sheet and a ``Provenance`` sheet.

    Numbers are stored as numbers (so a reader can subtract two of them) and
    every string as a string: ``as_text`` turns back any cell openpyxl took
    for a formula. State names are read from folder names, so a state called
    ``=HYPERLINK("x")`` is exactly the case this protects.
    """
    import openpyxl

    workbook = openpyxl.Workbook()
    first = True
    for sheet_name, table_ in (("States", table(profile)),
                               ("Provenance", provenance(profile))):
        sheet = workbook.active if first else workbook.create_sheet()
        first = False
        sheet.title = sheet_name
        sheet.append([column["label"] for column in table_["columns"]])
        as_text(sheet[1])
        for index, row in enumerate(table_["rows"], start=2):
            values = [row["values"].get(column["id"])
                      for column in table_["columns"]]
            sheet.append(values)
            as_text(sheet[index])
        for column_index, column in enumerate(table_["columns"], start=1):
            width = max([len(column["label"])] + [
                len(format_value(row["values"].get(column["id"])))
                for row in table_["rows"]])
            sheet.column_dimensions[
                openpyxl.utils.get_column_letter(column_index)].width = \
                min(60, max(10, width + 2))
    out = io.BytesIO()
    workbook.save(out)
    return out.getvalue()


def to_xlsx(profile: Profile, path: Any) -> Path:
    """Write the two tables as workbook sheets."""
    return _write_bytes(Path(path), _xlsx_bytes(profile))


def _longtable(table_: Dict[str, Any], spec: str) -> List[str]:
    """One table as a ``longtable``: headers repeat on every page."""
    header = " & ".join(tex_escape(column["label"])
                        for column in table_["columns"]) + r" \\"
    lines = [rf"\begin{{longtable}}{{{spec}}}", r"\toprule", header,
             r"\midrule", r"\endfirsthead", r"\toprule", header,
             r"\midrule", r"\endhead", r"\bottomrule", r"\endfoot"]
    for row in table_["rows"]:
        cells = [_tex_cell(row["values"].get(column["id"]))
                 for column in table_["columns"]]
        lines.append(" & ".join(cells) + r" \\")
    lines.append(r"\end{longtable}")
    return lines


def _latex_text(profile: Profile) -> str:
    """The LaTeX document: the state table, then the provenance tables."""
    title = profile.route.title or "Gibbs free energy profile"
    states = table(profile)
    prov = provenance(profile)
    lines = [
        r"\documentclass[11pt]{article}",
        r"\usepackage[a4paper,margin=2cm]{geometry}",
        r"\usepackage{booktabs}",
        r"\usepackage{longtable}",
        r"\usepackage[utf8]{inputenc}",
        r"\begin{document}",
        r"\section*{" + tex_escape(title) + "}",
        # summary() states unit, standard state, temperature and entropy
        # model in one line -- the conditions a bare dG column hides.
        tex_escape(profile.summary()) + r"\par\bigskip",
        r"\subsection*{States}",
    ]
    lines.extend(_longtable(states, "llrlrl"))
    lines.extend([r"\par\bigskip", r"\subsection*{Provenance}"])
    lines.extend(_longtable(prov, "llllllllll"))
    if profile.warnings:
        lines.extend([r"\par\bigskip", r"\subsection*{Warnings}",
                      r"\begin{itemize}"])
        lines.extend(r"\item " + tex_escape(warning)
                     for warning in profile.warnings)
        lines.append(r"\end{itemize}")
    lines.append(r"\end{document}")
    return "\n".join(lines) + "\n"


def to_latex(profile: Profile, path: Any) -> Path:
    """Write the LaTeX source of the two tables.

    Every text cell is escaped with ``results_overview.tex_escape``, the
    tree's one rule: a state name reaches this file from a folder name, and
    ``\\input{/etc/hostname}`` in a state name would otherwise read a file
    into the compiled document.
    """
    return _write_bytes(Path(path), _latex_text(profile).encode("utf-8"))


def to_json(profile: Profile, path: Any) -> Path:
    """Write the whole profile as JSON, records and their ``sha256`` included.

    The traceable form of the export: every number in the tables above can be
    traced to the output file it came from, by the hash of that file.
    ``Profile.to_dict`` round-trips through ``Profile.from_dict``.
    """
    from delfin.agent.state_file import write_json_atomic

    path = Path(path)
    data = profile.to_dict()
    # The discovery root is a path on the machine that ran the export; in a
    # supporting-information file only its folder name means anything (the
    # record paths are already relative to it).
    data["route"]["root"] = _root_name(profile.route.root)
    write_json_atomic(path, data)
    return path


# --------------------------------------------------------------------------
# figure -- the group's reaction energy diagram, drawn by energy_profile


def figure_pathways(profile: Profile) -> list:
    """The profile as :class:`delfin.agent.energy_profile.Pathway` s.

    One per route pathway (all states in route order when the route names
    none), each value the stored ``d{G,E}`` in the route's unit. A TS with
    no number is ``None``, which ``energy_profile`` draws as a hump with no
    value; a minimum with no number (left out with ``allow_missing``) is
    dropped from the line rather than drawn as a hump. A pathway left with
    fewer than two numbers cannot be drawn and is left out.
    """
    from delfin.agent import energy_profile as ep

    by_state = {p.state: p for p in profile.points}
    routes = [(p.label, tuple(p.states)) for p in profile.route.pathways] \
        or [("", tuple(s.name for s in profile.route.states))]
    out = []
    for label, names in routes:
        states, values = [], []
        for name in names:
            point = by_state.get(name)
            if point is None:
                continue
            if point.dg_kcal is None and point.kind is not Kind.TS:
                continue
            states.append(name)
            values.append(point.dg_kcal)
        while values and values[0] is None:
            states, values = states[1:], values[1:]
        while values and values[-1] is None:
            states, values = states[:-1], values[:-1]
        cleaned_s, cleaned_v = [], []
        for name, value in zip(states, values):
            if value is None and cleaned_v and cleaned_v[-1] is None:
                continue                     # two humps in a row: one
            cleaned_s.append(name)
            cleaned_v.append(value)
        if sum(v is not None for v in cleaned_v) >= 2:
            out.append(ep.Pathway(label, tuple(cleaned_s), tuple(cleaned_v)))
    return out


def figure(profile: Profile):
    """The profile drawn by ``energy_profile.draw`` -- the layout
    ``make_plot`` gives the group's diagrams -- as a matplotlib ``Figure``
    (Agg canvas, drawn). The y axis names the quantity the route prices
    (``ΔG`` or ``ΔE``) and the route's unit; the title is the route's."""
    from matplotlib import rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    from delfin.agent import energy_profile as ep

    pathways = figure_pathways(profile)
    if not pathways:
        raise GibbsProfileError(
            "nothing to draw: no pathway has two states with a number")
    with rc_context(ep.RC):
        fig = Figure(figsize=ep.figsize(pathways))
        FigureCanvasAgg(fig)
        ep.draw(fig, pathways, ylabel="Δ" + _quantity(profile),
                units=_unit_label(profile), title=profile.route.title)
        fig.canvas.draw()
    return fig


def figure_spots(profile: Profile, fig: Any = None) -> list:
    """Where each state's bar sits in :func:`figure`, for a click on it.

    One dict per drawn bar: ``state``, ``value`` (the label under the bar)
    and ``left``, ``top``, ``width``, ``height`` as fractions of the figure
    (origin top left, as a browser places an element). The box spans the
    bar's column width and reaches from a little above the bar to below
    its value label, so the number is clickable too. ``fig`` is the drawn
    figure (``figure(profile)`` when not given); the positions come from
    its own axes transform, not from a second layout.
    """
    from delfin.agent import energy_profile as ep

    if fig is None:
        fig = figure(profile)
    ax = fig.axes[0]
    width_px, height_px = fig.canvas.get_width_height()
    to_px = ax.transData.transform
    pt = fig.dpi / 72.0
    spots, seen = [], set()
    for pw in ep.placed(figure_pathways(profile)):
        for pos, state, value in pw.points():
            if state in seen:
                continue
            seen.add(state)
            (x0, y), (x1, _) = to_px([(pos - ep.BAR_WIDTH / 2, value),
                                      (pos + ep.BAR_WIDTH / 2, value)])
            top_px, bottom_px = y + 8 * pt, y - 26 * pt   # y grows upwards
            spots.append({
                "state": state, "value": ep._value_text(value),
                "left": x0 / width_px,
                "top": 1.0 - top_px / height_px,
                "width": (x1 - x0) / width_px,
                "height": (top_px - bottom_px) / height_px})
    return spots


def figure_bytes(profile: Profile, fmt: str = "png", *, dpi: int = 150,
                 fig: Any = None) -> bytes:
    """:func:`figure` as PNG or SVG bytes (``fig``: one already drawn)."""
    import io

    from matplotlib import rc_context

    from delfin.agent import energy_profile as ep

    if fmt not in ("png", "svg"):
        raise GibbsProfileError(f"a figure is png or svg, not {fmt!r}")
    if fig is None:
        fig = figure(profile)
    buf = io.BytesIO()
    with rc_context(dict(ep.RC, **{"svg.hashsalt": "delfin-gibbs-profile"})):
        fig.savefig(buf, format=fmt, dpi=dpi,
                    metadata={"Date": None} if fmt == "svg" else {})
    return buf.getvalue()


def to_png(profile: Profile, path: Any) -> Path:
    return _write_bytes(Path(path), figure_bytes(profile, "png", dpi=300))


def to_svg(profile: Profile, path: Any) -> Path:
    return _write_bytes(Path(path), figure_bytes(profile, "svg"))


def _root_name(root: str) -> str:
    """The discovery root as its folder name, never an absolute path."""
    name = Path(str(root)).name
    return name or "."


#: What ``write_all`` writes, and the name each one gets.
FORMATS = {"json": "gibbs_profile.json", "csv": "gibbs_profile.csv",
           "xlsx": "gibbs_profile.xlsx", "latex": "gibbs_profile.tex",
           "png": "gibbs_profile.png", "svg": "gibbs_profile.svg"}


def write_all(profile: Profile, directory: Any, *,
              formats: Sequence[str] = ("json", "csv", "xlsx", "latex")
              ) -> Dict[str, Path]:
    """Write the requested formats into *directory*; ``{format: path}``.

    One call for the whole export because the four files describe one
    profile: written separately they can come from two different runs, and
    a table next to a JSON of another profile is exactly the mismatch a
    reader cannot see.
    """
    unknown = [name for name in formats if name not in FORMATS]
    if unknown:
        raise GibbsProfileError(
            f"unknown export format(s) {unknown}; the formats are "
            f"{list(FORMATS)}")
    folder = Path(directory)
    folder.mkdir(parents=True, exist_ok=True)
    writers = {"json": to_json, "csv": to_csv, "xlsx": to_xlsx,
               "latex": to_latex, "png": to_png, "svg": to_svg}
    return {name: writers[name](profile, folder / FORMATS[name])
            for name in formats}
