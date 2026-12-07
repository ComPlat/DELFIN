"""Export a Gibbs profile: JSON, CSV, PNG/SVG figure, SI table, reaction
graph.

Every format one module owns (see ``docs/GIBBS_PROFILE.md``, ``### export.py``):

* ``to_json`` -- the whole profile, every record's ``sha256`` and
  ``delfin_version`` included, so a figure can be traced to the exact
  outputs it was built from.
* ``to_csv`` -- the group's ``Index;deltaG`` format, one block per pathway,
  ``?`` for an uncomputed TS; read back by
  :func:`delfin.agent.energy_profile.read_csv`.
* ``to_figure`` -- the group layout (:func:`delfin.agent.energy_profile.draw`),
  not a second one: bars, dashes in pathway colours, a hump for an uncomputed
  TS, the warnings and missing states printed under the axes, unit and
  standard state in the y label.
* ``to_si_table`` -- every record used, per species: key, calc, method, E,
  G, imaginary modes, formula, charge, multiplicity (CSV or DOCX).
* ``to_reaction_graph`` -- an index of the outputs behind the profile, so a
  profile can be re-derived or audited.

Nothing here recomputes an energy: export reads what
``energies.build_profile`` measured and refuses what it refused.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence

from delfin.gibbs_profile.types import Profile

# Reused, not re-written: the figure layout, the CSV dialect and the
# ``Index;deltaG`` reader live in the module the group's HPES scripts and the
# ``make_plot`` tool already share (docs/GIBBS_PROFILE.md reuse table).
from delfin.agent.energy_profile import Pathway as EPPathway
from delfin.agent.energy_profile import draw as ep_draw
from delfin.agent.energy_profile import figsize as ep_figsize

__all__ = [
    "to_json", "to_csv", "to_figure", "to_si_table",
    "to_reaction_graph", "write_all",
]


# ---------------------------------------------------------------------------
# JSON


def to_json(profile: Profile, path: Path | str) -> Path:
    """Write ``profile`` as JSON, records' ``sha256`` and
    ``delfin_version`` included.

    ``Profile.to_dict`` already round-trips through ``Profile.from_dict``
    (``tests/test_gibbs_profile_types_round_trip_and_standard_state.py``
    protects that); this file is the traceable form of the same mapping.
    """
    path = Path(path)
    payload = profile.to_dict()
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")
    return path


# ---------------------------------------------------------------------------
# CSV -- the group's "Index;deltaG" format


#: The uncomputed-TS marker ``energy_profile.read_csv`` reads back as a hump.
CSV_UNCOMPUTED = "?"


def _csv_pathways(profile: Profile) -> List[EPPathway]:
    """One ``energy_profile.Pathway`` per route pathway, in the route's
    column order; a state without a value (uncomputed TS, or missing under
    ``allow_missing``) keeps its place with ``None`` so ``read_csv`` draws
    it as a hump between its neighbours."""
    rows: Dict[str, Optional[float]] = {}
    for point in profile.points:
        rows[point.state] = point.dg_kcal
    out = []
    for pathway in profile.route.pathways:
        states = [s for s in pathway.states if s in rows]
        values = tuple(rows[s] for s in states)
        out.append(EPPathway(label=pathway.label, states=tuple(states),
                             values=values, start=1))
    return out


def _csv_block(states: Sequence[str], values: Sequence[Optional[float]],
               *, delimiter: str = ";") -> List[str]:
    """``Index;deltaG[;name]`` rows, ``?`` where a state has no value."""
    lines = [delimiter.join(("Index", "deltaG"))]
    for name, value in zip(states, values):
        if value is None:
            lines.append(delimiter.join(("0", CSV_UNCOMPUTED, name)))
        else:
            lines.append(delimiter.join(("0", f"{value:.2f}", name)))
    return lines


def to_csv(profile: Profile, path: Path | str) -> Path:
    """Write the profile as ``Index;deltaG`` blocks, one per pathway.

    ``energy_profile.read_csv`` reads the file back into pathways; an
    uncomputed TS is ``?`` and comes back as a hump (``Pathway.humps``).
    """
    path = Path(path)
    pathways = _csv_pathways(profile)
    blocks: List[str] = []
    for pathway in pathways:
        blocks.extend(_csv_block(pathway.states, pathway.values))
        blocks.append("")                     # pathway separator: empty row
    text = "\n".join(blocks) + "\n"
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
    return path


# ---------------------------------------------------------------------------
# Figure


def _ylabel(profile: Profile) -> str:
    """``ΔG / kcal mol⁻¹``-style label with the standard state named:
    the unit says which convention the numbers are under, so a 1 M profile
    is never read as a 1 atm one (``standard_state`` is part of the number,
    not decoration)."""
    unit = profile.route.units
    standard = {"1M": "1 M", "1atm": "1 atm"}.get(
        profile.route.standard_state, profile.route.standard_state)
    return f"ΔG ({unit}, {standard})"


def _profile_pathways(profile: Profile) -> List[EPPathway]:
    return _csv_pathways(profile)


def to_figure(profile: Profile, path: Path | str, *,
              fmt: str = "png", title: Optional[str] = None) -> Path:
    """Draw the profile in the group layout
    (:func:`delfin.agent.energy_profile.draw`).

    One column per state, a hump where a TS is uncomputed, the y label
    naming unit and standard state, and the warnings plus missing states
    printed under the axes -- a reader must see what the profile is unsure
    of without opening the JSON.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = Path(path)
    pathways = _profile_pathways(profile)
    width, height = ep_figsize(pathways)
    fig, _ = plt.subplots(figsize=(width, height))
    fig.subplots_adjust(bottom=0.24)

    ep_draw(fig, pathways, ylabel=_ylabel(profile), units=profile.route.units,
            xlabel="", title=title or profile.route.title or "")

    notes: List[str] = list(profile.warnings)
    if profile.missing:
        notes.append("missing: " + ", ".join(profile.missing))
    if notes:
        fig.text(0.01, 0.02, "; ".join(notes) if notes else "",
                 ha="left", va="bottom", fontsize=8, color="0.35")

    fig.savefig(path, format=fmt, bbox_inches="tight")
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# SI table


#: The SI columns: what the record behind each species was, and what it
#: measured. ``E``/``G`` in Eh as the outputs print them; ``imag`` counts
#: significant imaginary modes (a minimum's small modes stay a warning).
SI_COLUMNS = ("key", "calc", "method", "E_eh", "G_eh", "imag",
              "formula", "charge", "mult")


def _si_rows(profile: Profile) -> List[Dict[str, Any]]:
    rows = []
    for record in profile.records:
        imag = len([m for m in record.imag_cm
                    if m <= -50.0])  # SMALL_IMAG_CM: a minimum's soft modes warn, not saddle
        rows.append({
            "key": record.key,
            "calc": record.calc,
            "method": record.method or record.program,
            "E_eh": record.e_eh,
            "G_eh": record.g_eh,
            "imag": imag if record.imag_cm else 0,
            "formula": record.formula,
            "charge": record.charge,
            "mult": record.multiplicity,
        })
    return rows


def _si_csv(profile: Profile, path: Path) -> Path:
    rows = _si_rows(profile)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(SI_COLUMNS))
        writer.writeheader()
        writer.writerows(rows)
    return path


def _si_docx(profile: Profile, path: Path) -> Path:
    """SI as DOCX through :mod:`delfin.dashboard.docx_view`, the writer the
    dashboard already owns -- not a second DOCX layer."""
    from delfin.dashboard.docx_view import DocxDocument, add_table

    rows = _si_rows(profile)
    doc = DocxDocument()
    table = add_table(doc, rows + 1, len(SI_COLUMNS))
    for j, name in enumerate(SI_COLUMNS):
        table.rows[0].cells[j].text = name
    for i, row in enumerate(rows, start=1):
        for j, name in enumerate(SI_COLUMNS):
            table.rows[i].cells[j].text = "" if row[name] is None else str(row[name])
    doc.save(str(path))
    return path


def to_si_table(profile: Profile, path: Path | str, *,
                fmt: str = "csv") -> Path:
    """Every record the profile was built from, one row per species.

    ``fmt`` is ``"csv"`` or ``"docx"``; the CSV is the plain one, the DOCX
    carries the same rows as a table. The SI lists every record used --
    a profile whose SI omits a fragment cannot be checked against its
    outputs.
    """
    path = Path(path)
    if fmt in ("csv", "si.csv"):
        return _si_csv(profile, path)
    if fmt in ("docx", "si.docx"):
        return _si_docx(profile, path)
    raise ValueError(f"si table format must be csv or docx, got {fmt!r}")


# ---------------------------------------------------------------------------
# Reaction graph


def to_reaction_graph(profile: Profile, folder: Path | str,
                      *, filename: str = "reaction_graph.json") -> Path:
    """Index of the outputs behind the profile, into ``folder``: per record
    the output path (relative to the route root) and its ``sha256``, so an
    audit can re-read exactly the files the profile was built from."""
    path = Path(folder) / filename
    payload = {
        "route": profile.route.title,
        "delfin_version": profile.delfin_version,
        "records": [
            {"key": record.key, "path": record.path, "sha256": record.sha256}
            for record in profile.records
        ],
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
        fh.write("\n")
    return path


# ---------------------------------------------------------------------------
# write_all


#: ``write_all``'s default formats, in the order the CLI writes them.
WRITE_ALL_FORMATS = ("json", "csv", "png", "svg", "si.csv")


def write_all(profile: Profile, out_dir: Path | str,
              formats: Iterable[str] = WRITE_ALL_FORMATS) -> List[Path]:
    """Export ``profile`` in every format named, into ``out_dir``.

    Names the file after the route title so a folder holds one profile's
    exports together; ``si.docx`` and ``si.csv`` both go through
    :func:`to_si_table`.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = profile.route.title or "profile"
    written: List[Path] = []
    for fmt in formats:
        if fmt == "json":
            written.append(to_json(profile, out_dir / f"{stem}.json"))
        elif fmt == "csv":
            written.append(to_csv(profile, out_dir / f"{stem}.csv"))
        elif fmt == "png":
            written.append(to_figure(profile, out_dir / f"{stem}.png",
                                     fmt="png"))
        elif fmt == "svg":
            written.append(to_figure(profile, out_dir / f"{stem}.svg",
                                     fmt="svg"))
        elif fmt == "si.csv":
            written.append(to_si_table(profile, out_dir / f"{stem}.si.csv",
                                       fmt="csv"))
        elif fmt == "si.docx":
            written.append(to_si_table(profile, out_dir / f"{stem}.si.docx",
                                       fmt="docx"))
        else:
            raise ValueError(f"unknown export format {fmt!r}")
    return written
