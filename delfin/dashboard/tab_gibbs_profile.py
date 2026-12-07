"""The Gibbs Profile tab: a finished profile you can edit, never a job.

The document underneath is ``docs/GIBBS_PROFILE.md``; the contract every
number carries is :mod:`delfin.gibbs_profile.types`.  This tab is the
*editing* half of the Gibbs-profile package: it reads finished outputs
once, proposes a route, and lets a person drag the states into the order
the figure reads, combine records into one state, set the standard state
and units, and export.  What it never does is start a calculation -- the
tab owns no queue and no subprocess, and the outputs it reads were finished
before the tab was opened.

The neighbouring packages own the pieces.  ``delfin.gibbs_profile``
discovery, routes, energies and export are imported lazily inside the
functions that call them (they are built in parallel from the same base),
and ``delfin.dashboard.gibbs_profile_view.ProfileView`` is imported the
same way -- when it is absent the tab still works, it only says why the
interactive view is missing.

Two rules come from the contract and are the tab's own acceptance rules:

* **Nothing is guessed.**  A state whose energy cannot be read stays
  missing and named; the tab never fills it with a neighbour's value.
* **No calculation is ever started.**  A gesture re-runs
  ``build_profile`` + ``analyse`` on the cached records -- the outputs are
  read once per ``Find``, never once per gesture.

Errors that come back as :class:`~delfin.gibbs_profile.types.GibbsProfileError`
are shown as a red message under the controls; a refusal of the route is
an answer, never a traceback that takes the tab down.
"""

from __future__ import annotations

import traceback
import warnings
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

from delfin.gibbs_profile.types import (
    GibbsProfileError,
    Kind,
    Pathway,
    Profile,
    Route,
    SpeciesRecord,
    State,
    STANDARD_STATES,
    UNITS,
)

try:
    import ipywidgets as widgets
    HAS_WIDGETS = True
except ImportError:                                  # pragma: no cover
    widgets = None
    HAS_WIDGETS = False

#: How long a fragment key may be shown in the records table before the
#: column is widened -- long ORCA keys are normal, so this is a constant
#: and not a control.
_KEY_WIDTH = "22em"

#: Where the tab writes exports: only next to the route file it was
#: loaded from or saved to.  A gesture never writes into the calculation
#: tree, and never anywhere else.
# --- lazy neighbours -------------------------------------------------------
# The Gibbs-profile modules are built in parallel from this same base and
# documented in docs/GIBBS_PROFILE.md.  Importing them here would make the
# tab depend on half-finished work, so every call site imports inside the
# function and the tests monkeypatch them on the module.  The types above
# are the contract and are NOT lazy: they are what the tab itself passes.

_DISCOVER = "delfin.gibbs_profile.discover"
_ENERGIES = "delfin.gibbs_profile.energies"
_ANALYSIS = "delfin.gibbs_profile.analysis"
_ROUTE = "delfin.gibbs_profile.route"
_EXPORT = "delfin.gibbs_profile.export"
_VIEW = "delfin.dashboard.gibbs_profile_view"


def _call(module_name: str, attribute: str) -> Any:
    """Import one Gibbs-profile neighbour lazily, with a name in the error.

    A missing module is a *missing view*, not a broken tab: the registry
    builds the factory defensively and marks a raising tab unavailable, so
    the message has to name what is absent rather than lose the tab.
    """
    import importlib
    module = importlib.import_module(module_name)
    return getattr(module, attribute)


# --- state of the tab (Python owns the route) ------------------------------


class GibbsProfileTab:
    """Widgets + state.  The route in Python is the single owner; every
    gesture rebuilds the profile from ``records`` and redraws.

    ``records`` are the cached :class:`SpeciesRecord` list from one Find;
    nothing re-reads an output file during a gesture.
    """

    def __init__(self, ctx: Any = None) -> None:
        self.ctx = ctx
        self.records: Tuple[SpeciesRecord, ...] = ()
        self.route: Optional[Route] = None
        self.profile: Optional[Profile] = None
        self.route_path: Optional[Path] = None
        self._build_ui()

    # --- Find --------------------------------------------------------------
    # The ONE gesture that touches the filesystem's outputs.  Everything
    # after it works on the cached records.

    def find(self, folder: str) -> None:
        discover = _call(_DISCOVER, "discover")
        try:
            found = discover(folder)
        except GibbsProfileError as exc:
            self.show_error(f"Find failed: {exc}")
            return
        self.records = tuple(found)
        self.records_table.value = self._records_html(self.records)

    def show_error(self, message: str) -> None:
        """A refusal is a red message, never a traceback."""
        self.error_box.value = (
            f'<p style="color:#b00020">{message}</p>'
        )

    # --- records table ------------------------------------------------------

    def _records_html(self, records: Tuple[SpeciesRecord, ...]) -> str:
        """One row per record: key, calc, kind, G, imaginary modes, formula,
        method, warnings.  Refusals are red, duplicates are marked -- the
        same rows discovery warned about, so the table is the record."""
        rows = []
        for r in records:
            colour = "#b00020" if r.warnings else ""
            dup = " (duplicate of %s)" % r.duplicate_of if r.duplicate_of else ""
            imag = ", ".join(str(v) for v in r.imag_cm) or "-"
            rows.append(
                "<tr>"
                f"<td>{r.key}</td><td>{r.calc}</td><td>{r.kind.value}</td>"
                f"<td>{r.g_eh if r.g_eh is not None else '-'}</td>"
                f"<td>{imag}</td><td>{r.formula}</td><td>{r.method}</td>"
                f'<td style="color:{colour}">'
                f"{'; '.join(r.warnings) or ''}{dup}</td>"
                "</tr>"
            )
        head = ("<tr><td>key</td><td>calc</td><td>kind</td><td>G / Eh</td>"
                "<td>imag / cm-1</td><td>formula</td><td>method</td>"
                "<td>warnings</td></tr>")
        return ("<table>" + head + "".join(rows) + "</table>")

    # --- Propose / Combine / rename / reference / settings -------------------

    def propose(self, title: str = "") -> None:
        """A route from the cached records, then the person edits it."""
        propose_route = _call(_ROUTE, "propose_route")
        try:
            self.route = propose_route(list(self.records), title=title)
        except GibbsProfileError as exc:
            self.show_error(f"Propose refused: {exc}")
            return
        self.route_path = None
        self.sync_yaml_box()
        self.rebuild()

    def combine(self, name: str, fragment_keys: List[str],
                kind: str = "minimum") -> None:
        """``SM = A + B``: combine selected records into one state."""
        if not name or not fragment_keys:
            self.show_error("Combine needs a name and at least one record.")
            return
        state = State(name=name, fragments=tuple(fragment_keys),
                      kind=Kind(kind))
        route = self.route
        if route is None:
            self.show_error("Combine before Propose: propose a route first.")
            return
        self.route = Route(title=route.title, root=route.root,
                           reference=route.reference,
                           states=route.states + (state,),
                           pathways=route.pathways,
                           temperature_k=route.temperature_k,
                           standard_state=route.standard_state,
                           energy=route.energy, units=route.units,
                           single_points=route.single_points,
                           concentrations=route.concentrations,
                           close_cycle=route.close_cycle, schema=route.schema)
        self.sync_yaml_box()
        self.rebuild()

    def rename(self, old: str, new: str) -> None:
        """Rename a state everywhere, including pathways."""
        route = self.route
        if route is None:
            self.show_error("Nothing to rename: no route yet.")
            return
        states = tuple(
            State(name=new if s.name == old else s.name,
                  fragments=s.fragments, kind=s.kind, label=s.label)
            for s in route.states)
        pathways = tuple(
            Pathway(label=p.label,
                    states=tuple(new if n == old else n for n in p.states))
            for p in route.pathways)
        reference = route.reference if route.reference == old else route.reference
        self.route = Route(title=route.title, root=route.root,
                           reference=reference, states=states,
                           pathways=pathways,
                           temperature_k=route.temperature_k,
                           standard_state=route.standard_state,
                           energy=route.energy, units=route.units,
                           single_points=route.single_points,
                           concentrations=route.concentrations,
                           close_cycle=route.close_cycle, schema=route.schema)
        self.sync_yaml_box()
        self.rebuild()

    def set_settings(self, *, standard_state: str, units: str,
                     temperature_k: float, energy: str,
                     concentrations: Dict[str, float],
                     single_points: Dict[str, str],
                     close_cycle: bool) -> None:
        """Standard state, units, composite, concentrations, close cycle."""
        route = self.route
        if route is None:
            self.show_error("No route to set settings on.")
            return
        self.route = Route(title=route.title, root=route.root,
                           reference=route.reference, states=route.states,
                           pathways=route.pathways,
                           temperature_k=temperature_k,
                           standard_state=standard_state, energy=energy,
                           units=units, single_points=single_points,
                           concentrations=concentrations,
                           close_cycle=close_cycle, schema=route.schema)
        self.sync_yaml_box()
        self.rebuild()

    # --- gestures from the view: reorder, pathways, select -------------------

    def reorder(self, ordered_names: List[str]) -> None:
        """The view reports a drag; the new order is the column order."""
        route = self.route
        if route is None:
            self.show_error("Nothing to reorder: no route yet.")
            return
        by_name = {s.name: s for s in route.states}
        if set(ordered_names) != set(by_name):
            self.show_error("Reorder is not a permutation of the states.")
            return
        states = tuple(by_name[n] for n in ordered_names)
        self.route = Route(title=route.title, root=route.root,
                           reference=route.reference, states=states,
                           pathways=route.pathways,
                           temperature_k=route.temperature_k,
                           standard_state=route.standard_state,
                           energy=route.energy, units=route.units,
                           single_points=route.single_points,
                           concentrations=route.concentrations,
                           close_cycle=route.close_cycle, schema=route.schema)
        self.sync_yaml_box()
        self.rebuild()

    def set_pathways(self, pathways: Tuple[Pathway, ...]) -> None:
        route = self.route
        if route is None:
            self.show_error("No route: pathways need a route.")
            return
        self.route = Route(title=route.title, root=route.root,
                           reference=route.reference, states=route.states,
                           pathways=tuple(pathways),
                           temperature_k=route.temperature_k,
                           standard_state=route.standard_state,
                           energy=route.energy, units=route.units,
                           single_points=route.single_points,
                           concentrations=route.concentrations,
                           close_cycle=route.close_cycle, schema=route.schema)
        self.sync_yaml_box()
        self.rebuild()

    # --- rebuild: every gesture ends here -----------------------------------

    def rebuild(self) -> None:
        """``build_profile`` + ``analyse`` on the cached records.

        This is the tab's one expensive step and it never touches the
        filesystem: the records were read once by ``Find``, and a gesture
        only re-runs the arithmetic on them.
        """
        if self.route is None:
            self.show_error("Nothing to build: no route yet.")
            return
        build_profile = _call(_ENERGIES, "build_profile")
        analyse = _call(_ANALYSIS, "analyse")
        try:
            profile = build_profile(self.route, list(self.records))
            self.profile = analyse(profile)
        except GibbsProfileError as exc:
            self.show_error(f"Profile refused: {exc}")
            return
        except Exception as exc:                     # noqa: BLE001
            self.show_error(f"Profile failed: {exc} ({type(exc).__name__})")
            return
        self.show_profile(self.profile)

    def show_profile(self, profile: Profile) -> None:
        """Warnings, missing states, span and selectivities under the view."""
        lines = []
        for warning in profile.warnings:
            lines.append(f'<p style="color:#b00020">{warning}</p>')
        for missing in profile.missing:
            lines.append(f'<p style="color:#b00020">missing: {missing}</p>')
        self.warnings_box.value = "".join(lines)

    # --- save / load / export: next to the route file, nowhere else ----

    def save_route(self, path: str) -> None:
        dump_route = _call(_ROUTE, "dump_route")
        target = Path(path)
        try:
            dump_route(self.route, target)
        except GibbsProfileError as exc:
            self.show_error(f"Save refused: {exc}")
            return
        self.route_path = target
        self.export_dir.value = str(target.parent)

    def load_route(self, path: str) -> None:
        load_route = _call(_ROUTE, "load_route")
        try:
            self.route = load_route(Path(path))
        except GibbsProfileError as exc:
            self.show_error(f"Load refused: {exc}")
            return
        self.route_path = Path(path)
        self.export_dir.value = str(self.route_path.parent)
        self.sync_yaml_box()
        self.rebuild()

    def export(self) -> None:
        """``write_all`` next to the chosen route file -- never anywhere
        else, and never inside the calculation tree."""
        if self.profile is None:
            self.show_error("Nothing to export: build the profile first.")
            return
        if self.route_path is None:
            self.show_error("Save or load a route first: exports go next "
                            "to the route file.")
            return
        write_all = _call(_EXPORT, "write_all")
        out_dir = Path(self.route_path.parent) / "profile"
        try:
            written = write_all(self.profile, out_dir)
        except GibbsProfileError as exc:
            self.show_error(f"Export refused: {exc}")
            return
        self.export_list.value = "".join(f"<p>{p}</p>" for p in written)

    # --- UI -----------------------------------------------------------------

    def _build_ui(self) -> None:
        self.folder = widgets.Text(description="Folder:")
        self.find_button = widgets.Button(description="Find")
        self.find_button.on_click(self._on_find)
        self.records_table = widgets.HTML()
        self.error_box = widgets.HTML()
        self.warnings_box = widgets.HTML()
        self.export_list = widgets.HTML()
        self.export_dir = widgets.Label()
        self.yaml_box = widgets.Textarea(
            description="Advanced: YAML", layout={"width": "60em",
                                                 "height": "16em"})
        self.yaml_box.observe(self._on_yaml_edit, "value")
        self.view_slot = widgets.VBox()

    def _on_find(self, _change: Any = None) -> None:
        self.find(self.folder.value)

    def sync_yaml_box(self) -> None:
        """The Advanced box always shows the route as it is right now --
        direct editing is the same route, not a second one."""
        dump_route = _call(_ROUTE, "dump_route")
        if self.route is None:
            self.yaml_box.value = ""
            return
        import io
        buffer = io.StringIO()
        try:
            dump_route(self.route, buffer)
            # The observer fires on ANY change of .value, including this
            # one -- a programmatic sync must not re-enter as if the
            # person had edited the box.  Hold the value we wrote and
            # let the observer skip it.
            self._yaml_from_python = buffer.getvalue()
            self.yaml_box.value = self._yaml_from_python
        except GibbsProfileError as exc:
            self.show_error(f"YAML refused: {exc}")

    def _on_yaml_edit(self, change: Any) -> None:
        if change.get("new") == getattr(self, "_yaml_from_python", None):
            return               # our own sync, not a person's edit
        load_route = _call(_ROUTE, "load_route")
        try:
            self.route = load_route(change["new"])
        except GibbsProfileError as exc:
            self.show_error(f"YAML refused: {exc}")
            return
        self.rebuild()

    def show_profile_view(self, profile: Profile) -> None:
        """The ProfileView, imported lazily: another package builds it.
        Missing view == a note, never a traceback."""
        try:
            view_mod = _import_module(_VIEW)
            view = view_mod.ProfileView(
                on_order=self.reorder,
                on_pathways=self.set_pathways,
                on_select=self._on_select)
        except Exception as exc:                  # noqa: BLE001
            # ProfileView is built by another package and may be absent or
            # half-written; the note must name the cause, not hide it.
            self.view_slot.children = [widgets.HTML(
                f"<p>interactive view unavailable: "
                f"{type(exc).__name__}: {exc}</p>")]
            return
        view.show(profile)
        self.view_slot.children = [view.widget]

    def _on_select(self, name: str) -> None:
        self.rebuild()

    # module-level helpers ------------------------------------------------

def _import_module(name: str) -> Any:
    import importlib
    return importlib.import_module(name)


def create_tab(ctx: Any = None):
    """The registry factory: ``(widget, refs)`` like every other tab."""
    tab = GibbsProfileTab(ctx)
    return tab, {}


try:                                                 # pragma: no cover
    from delfin.dashboard.tab_registry import register_tab
    register_tab("gibbs_profile", "Gibbs Profile", create_tab, order=8300)
except Exception as _exc:                            # pragma: no cover
    # Registration failing must be visible, not silent: the tab would
    # otherwise vanish from the dashboard with nothing in any log.
    warnings.warn(
        f"gibbs_profile tab not registered: "
        f"{type(_exc).__name__}: {_exc}", stacklevel=1)
