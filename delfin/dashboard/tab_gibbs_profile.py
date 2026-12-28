"""Gibbs Profile tab: a folder of finished calculations -> profile -> export.

One main flow, three steps a person sees in order:

1. **Folder** -- type or paste the folder, press *Open* (or Enter). A
   ``route.yaml`` in the folder is loaded; without one, a route is
   proposed (:func:`delfin.gibbs_profile.cli.propose`), written there and
   loaded, and the tab says so.
2. **Profile** -- appears at once: the diagram drawn by
   ``energy_profile`` (the layout ``make_plot`` gives the group's figures,
   :func:`delfin.gibbs_profile.export.figure_bytes`), the summary line
   (temperature, standard state, entropy model), every warning, the state
   table (:func:`delfin.gibbs_profile.export.table`) and a structure viewer:
   pick a state, see it in 3D, play the imaginary mode of a TS.
3. **Export** -- tick formats (tables and the figure), press *Export*
   (:func:`delfin.gibbs_profile.cli.export`).

Everything that changes the route sits behind a closed *Edit route* section:
units, leaving out states without an energy, the reference, the state order,
the pathways, *Check*, *Save and redraw*, and *Propose again*.

The figure is the ``energy_profile`` image with one transparent box over
each bar (:func:`delfin.gibbs_profile.export.figure_spots`): hovering names
the state and its value, a click shows that state in the 3D viewer. The
click reaches Python through a hidden ``Text`` (``PICK_CSS``) that a small
script fills. The first version ran every action in a thread; widget output
written from a thread (``run_js`` scripts, the viewer's ``Output``) never
reaches a Voila page, so nothing in the browser could be clicked
(tests/test_gibbs_profile_tab_in_a_real_browser.py). The actions now run in
the kernel's own message handler.

Nothing here computes an energy. Paths pass the working boundary of the
session form (:func:`delfin.dashboard.agent_sessions.working_boundary`)
before anything is read or written. The tab registers itself additively with
:func:`delfin.dashboard.tab_registry.register_tab`; building it imports
none of the readers.
"""
from __future__ import annotations

import html
import os
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence

import ipywidgets as widgets

TAB_ID = "gibbs_profile"
TAB_TITLE = "Gibbs Profile"

#: The route file *Open* loads, or proposes and writes, in the folder.
ROUTE_NAME = "route.yaml"
#: The folder *Export* writes into, next to the route file.
EXPORT_DIR = "gibbs_profile"
#: CSS class of the hidden Text a click on a bar is written into.
PICK_CSS = "gibbs-tab-pick"
#: The figure is never drawn wider than this on the page (CSS pixels).
FIGURE_MAX_PX = 760
#: The line under the figure.
FIGURE_HINT = ("<span style='color:#666'>Click a bar to see its "
               "structure below.</span>")
#: PNG resolution of the on-page figure.
FIGURE_DPI = 110

#: Binds clicks on the bar boxes once per page: event delegation on the
#: document, so a redrawn figure needs no new binding. Writes
#: ``<state>\t<n>`` (n counts clicks, so the same bar twice still changes
#: the value) into the pick Text and fires the events ipywidgets listens to.
PICK_JS = r"""
(function () {
  if (window.__delfinGibbsPick) { return; }
  window.__delfinGibbsPick = true;
  var n = 0;
  document.addEventListener("click", function (ev) {
    var spot = ev.target.closest && ev.target.closest(".gibbs-spot");
    if (!spot) { return; }
    var input = document.querySelector(".%s input");
    if (!input) { return; }
    n += 1;
    var text = spot.getAttribute("data-state") + "\t" + n;
    var desc = Object.getOwnPropertyDescriptor(
      Object.getPrototypeOf(input), "value");
    if (desc && desc.set) { desc.set.call(input, text); }
    else { input.value = text; }
    input.dispatchEvent(new Event("input", { bubbles: true }));
    input.dispatchEvent(new Event("change", { bubbles: true }));
    document.querySelectorAll(".gibbs-spot.chosen").forEach(
      function (e) { e.classList.remove("chosen"); });
    spot.classList.add("chosen");
  });
})();
""" % PICK_CSS

_FIGURE_CSS = (
    "<style>.gibbs-figure-box{position:relative;max-width:%dpx}"
    ".gibbs-figure-box img{width:100%%;display:block}"
    ".gibbs-spot{position:absolute;cursor:pointer;border-radius:4px}"
    ".gibbs-spot:hover{background:rgba(31,119,180,.12)}"
    ".gibbs-spot.chosen{outline:2px solid #1f77b4;"
    "background:rgba(31,119,180,.08)}</style>" % FIGURE_MAX_PX)
#: Export choices: the four tables of ``cli.DEFAULT_FORMATS`` and the figure.
FORMATS = ("json", "csv", "xlsx", "latex", "png", "svg")
#: Ticked at the start: the tables and the PNG figure.
DEFAULT_TICKED = ("json", "csv", "xlsx", "latex", "png")
#: The units dropdown: the route's own unit, or one of the two the CLI takes.
UNIT_CHOICES = (("unit of the route", ""), ("kcal/mol", "kcal/mol"),
                ("kJ/mol", "kJ/mol"))
#: The edit section's title, also what the status text points people to.
EDIT_TITLE = "Edit route"

UNSAVED = ("The edits under 'Edit route' are not saved. Press 'Save and "
           "redraw' first: the export reads route.yaml.")


def _boundary(ctx: Any):
    """The working boundary of the session form."""
    from delfin.dashboard.agent_sessions import working_boundary
    return working_boundary(ctx)


def _escape(text: Any) -> str:
    return html.escape(str(text), quote=True)


def _lines(title: str, items: Sequence[str], css: str) -> str:
    if not items:
        return ""
    body = "".join("<li>%s</li>" % _escape(item) for item in items)
    return ('<div class="gibbs-tab-%s"><b>%s</b><ul style="margin:2px 0">'
            '%s</ul></div>' % (css, _escape(title), body))


def table_html(table: Dict[str, Any]) -> str:
    """``export.table`` as an HTML table; a state without a number shows
    ``no number``, never a zero. Headers carry their units (the table's own
    column labels)."""
    from delfin.agent.energy_profile import _value_text

    columns = table.get("columns") or []
    head = "".join("<th style='padding:2px 10px;text-align:left'>%s</th>"
                   % _escape(c["label"]) for c in columns)
    rows = []
    for row in table.get("rows") or []:
        cells = []
        for column in columns:
            value = row["values"].get(column["id"])
            if value is None:
                text = "no number"
            elif column["id"] == "dg":
                text = _value_text(value)
            elif column["id"] == "total":
                text = ("%.8f" % value).replace("-", "−")
            else:
                text = str(value)
            cells.append("<td style='padding:2px 10px'>%s</td>"
                         % _escape(text))
        rows.append("<tr>%s</tr>" % "".join(cells))
    return ('<table class="gibbs-tab-table" style="border-collapse:collapse">'
            '<thead><tr>%s</tr></thead><tbody>%s</tbody></table>'
            % (head, "".join(rows)))


def pathways_text(pathways) -> str:
    """Pathways as the edit box shows them: ``label: A, B, C`` per line."""
    return "\n".join("%s: %s" % (p.label, ", ".join(p.states))
                     for p in pathways)


def parse_pathways(text: str, known: Sequence[str]):
    """The edit box back to pathways; refuses a name the route lacks."""
    from delfin.gibbs_profile.types import GibbsProfileError, Pathway
    out = []
    for number, line in enumerate((text or "").splitlines(), 1):
        if not line.strip():
            continue
        label, sep, rest = line.partition(":")
        if not sep:
            raise GibbsProfileError(
                f"pathway line {number}: write 'label: state, state, ...'")
        states = tuple(s.strip() for s in rest.split(",") if s.strip())
        unknown = [s for s in states if s not in known]
        if unknown:
            raise GibbsProfileError(
                f"pathway {label.strip()!r}: no state named "
                f"{', '.join(unknown)}")
        if len(states) < 2:
            raise GibbsProfileError(
                f"pathway {label.strip()!r} needs at least two states")
        out.append(Pathway(label=label.strip(), states=states))
    return tuple(out)


def figure_html(png: bytes, spots, chosen: Optional[str] = None) -> str:
    """The figure as an ``<img>`` with one clickable box per bar.

    ``spots`` as :func:`delfin.gibbs_profile.export.figure_spots` gives
    them (fractions of the figure, so the boxes scale with the image)."""
    import base64
    boxes = []
    for spot in spots:
        state = spot["state"]
        boxes.append(
            '<div class="gibbs-spot%s" data-state="%s" title="%s: %s" '
            'style="left:%.3f%%;top:%.3f%%;width:%.3f%%;height:%.3f%%">'
            '</div>' % (" chosen" if state == chosen else "", _escape(state),
                        _escape(state), _escape(spot["value"]),
                        100 * spot["left"], 100 * spot["top"],
                        100 * spot["width"], 100 * spot["height"]))
    return ('%s<div class="gibbs-figure-box"><img alt="profile" '
            'src="data:image/png;base64,%s">%s</div>'
            % (_FIGURE_CSS, base64.b64encode(png).decode("ascii"),
               "".join(boxes)))


class GibbsProfilePanel:
    """The tab's widgets and the actions behind its buttons."""

    def __init__(self, ctx: Any, *,
                 boundary: Optional[Callable[[], Any]] = None):
        self.ctx = ctx
        self._boundary = boundary or (lambda: _boundary(ctx))
        self._run_js = getattr(ctx, "run_js", None) or (lambda _s: None)
        self.profile = None
        self.route_path: Optional[Path] = None
        self._saved = None              # the route as route.yaml holds it
        self._vid = None
        start = str(getattr(ctx, "calc_dir", "") or Path.home())

        # 1. folder
        self.folder = widgets.Text(
            value=start, placeholder="folder of finished calculations",
            continuous_update=False,
            layout=widgets.Layout(width="70%"))
        self.open_button = widgets.Button(description="Open",
                                          button_style="primary",
                                          icon="folder-open")
        self.folder.add_class("gibbs-tab-folder")
        self.open_button.on_click(lambda _b: self._act(self.open))
        self.folder.observe(self._on_folder_entered, names="value")

        # 2. profile
        self.status = widgets.HTML("")
        self.figure = widgets.HTML("", layout=widgets.Layout(display="none"))
        self.figure.add_class("gibbs-tab-figure")
        self._png = b""
        self._spots: List[dict] = []
        self.pick = widgets.Text(value="",
                                 layout=widgets.Layout(display="none"))
        self.pick.add_class(PICK_CSS)
        self.pick.observe(self._on_pick, names="value")
        self.figure_hint = widgets.HTML(
            FIGURE_HINT, layout=widgets.Layout(display="none"))
        self.table = widgets.HTML("")
        self.state_choice = widgets.Dropdown(options=[], description="Structure")
        self.play = widgets.Button(description="Play", icon="play",
                                   disabled=True)
        self.pause = widgets.Button(description="Pause", icon="pause",
                                    disabled=True)
        self.play.on_click(lambda _b: self._frames(True))
        self.pause.on_click(lambda _b: self._frames("pause"))
        self.state_choice.add_class("gibbs-tab-structure")
        self.state_choice.observe(self._on_state, names="value")
        from delfin.dashboard import output_guard
        self.viewer = output_guard.guarded_output(
            layout=widgets.Layout(width="660px", height="470px"))
        self.viewer.add_class("gibbs-tab-viewer")
        self.structure_box = widgets.VBox(
            [widgets.HBox([self.state_choice, self.play, self.pause]),
             self.viewer], layout=widgets.Layout(display="none"))

        # 3. export
        self.formats = {name: widgets.Checkbox(
            value=name in DEFAULT_TICKED, description=name, indent=False,
            layout=widgets.Layout(width="70px")) for name in FORMATS}
        self.export_button = widgets.Button(description="Export",
                                            icon="download", disabled=True)
        self.export_button.on_click(lambda _b: self._act(self.export))
        self.export_note = widgets.HTML("")

        # Edit route (closed)
        self.route = widgets.Text(
            value="", description="Route file",
            placeholder="empty: <folder>/route.yaml",
            layout=widgets.Layout(width="70%"))
        self.out_dir = widgets.Text(
            value="", description="Export to",
            placeholder="empty: <route folder>/gibbs_profile",
            layout=widgets.Layout(width="70%"))
        self.units = widgets.Dropdown(options=UNIT_CHOICES, value="",
                                      description="Units")
        self.allow_missing = widgets.Checkbox(
            value=False, indent=False,
            description="Leave out states without an energy")
        self.reference = widgets.Dropdown(options=[], description="Reference")
        self.order = widgets.Select(options=[], rows=8,
                                    description="Order")
        self.up = widgets.Button(description="Up", icon="arrow-up",
                                 layout=widgets.Layout(width="80px"))
        self.down = widgets.Button(description="Down", icon="arrow-down",
                                   layout=widgets.Layout(width="80px"))
        self.up.on_click(lambda _b: self._move(-1))
        self.down.on_click(lambda _b: self._move(1))
        self.pathways = widgets.Textarea(
            value="", description="Pathways",
            placeholder="label: state, state, state  (one pathway per line)",
            layout=widgets.Layout(width="70%", height="90px"))
        self.check_button = widgets.Button(description="Check", icon="check")
        self.save_button = widgets.Button(description="Save and redraw",
                                          icon="save")
        self.propose_button = widgets.Button(description="Propose again",
                                             icon="magic")
        self.overwrite = widgets.Checkbox(
            value=False, indent=False,
            description="replace route.yaml (my edits are lost)")
        self.check_button.on_click(lambda _b: self._act(self.check))
        self.save_button.on_click(lambda _b: self._act(self.save))
        self.propose_button.on_click(lambda _b: self._act(self.propose_again))
        edit = widgets.VBox([
            self.route,
            widgets.HBox([self.units, self.allow_missing]),
            self.reference,
            widgets.HBox([self.order, widgets.VBox([self.up, self.down])]),
            self.pathways,
            widgets.HBox([self.check_button, self.save_button]),
            widgets.HBox([self.propose_button, self.overwrite]),
            self.out_dir])
        self.edit = widgets.Accordion(children=[edit], selected_index=None)
        self.edit.set_title(0, EDIT_TITLE)

        def step(text):
            return widgets.HTML("<b>%s</b>" % _escape(text))

        self.widget = widgets.VBox([
            step("1  Folder of finished calculations"),
            widgets.HBox([self.folder, self.open_button]),
            step("2  Profile"),
            self.status, self.figure, self.figure_hint, self.pick,
            self.table, self.structure_box,
            step("3  Export"),
            widgets.HBox([self.export_button]
                         + [self.formats[n] for n in FORMATS]),
            self.export_note,
            self.edit])

    # --- plumbing ----------------------------------------------------------

    def _act(self, action: Callable[[], None]) -> None:
        """Run one action in the kernel's own handler; say what failed.

        Not in a thread: widget output from a thread does not reach a
        Voila page (see the module docstring)."""
        try:
            action()
        except Exception as exc:  # noqa: BLE001 - shown, never swallowed
            from delfin.gibbs_profile.types import GibbsProfileError
            prefix = "" if isinstance(exc, GibbsProfileError) \
                else type(exc).__name__ + ": "
            self._say(prefix + str(exc), "error")

    def _say(self, text: str, kind: str = "info", extra: str = "") -> None:
        colour = {"error": "#b00020", "warn": "#8a6d00"}.get(kind, "inherit")
        self.status.value = ('<div style="color:%s">%s</div>%s'
                             % (colour, _escape(text), extra))

    def _on_folder_entered(self, change) -> None:
        if (change or {}).get("new"):
            self._act(self.open)

    def _allowed(self, path: Path) -> Path:
        from delfin.gibbs_profile.types import GibbsProfileError
        reason = self._boundary().refusal(path)
        if reason:
            raise GibbsProfileError(f"{path}: {reason}")
        return path

    def _route_root_allowed(self, route_path: Path) -> Path:
        """The route file's ``root`` -- the folder discovery walks -- inside
        the working boundary too. A route.yaml may name any folder as its
        root (``/``, ``../..``), and checking only the folder the file sits
        in would let it send discovery outside the boundary."""
        from delfin.gibbs_profile.route import load_route
        return self._allowed(Path(load_route(route_path).root))

    def _folder(self) -> Path:
        from delfin.gibbs_profile.types import GibbsProfileError
        text = (self.folder.value or "").strip()
        if not text:
            raise GibbsProfileError("Name the folder of finished calculations.")
        folder = Path(os.path.expanduser(text))
        self._allowed(folder)
        if not folder.is_dir():
            raise GibbsProfileError(f"{folder}: not a folder")
        return folder

    def _route_file(self) -> Path:
        text = (self.route.value or "").strip()
        path = (Path(os.path.expanduser(text)) if text
                else self._folder() / ROUTE_NAME)
        return self._allowed(path)

    def _out_dir(self) -> Path:
        text = (self.out_dir.value or "").strip()
        path = (Path(os.path.expanduser(text)) if text
                else self.route_path.parent / EXPORT_DIR)
        return self._allowed(path)

    # --- the main flow -------------------------------------------------------

    def open(self) -> None:
        """Load the folder's route, proposing one first if there is none."""
        from delfin.gibbs_profile import cli
        self.route.value = ""
        route_path = self._route_file()
        note = ""
        if not route_path.exists():
            result = cli.propose(self._folder(), route_path)
            note = (f"No route.yaml in the folder: proposed one from "
                    f"{result['records']} outputs and wrote it to "
                    f"{route_path}. Check it under '{EDIT_TITLE}'.")
        self._load(route_path, note=note)

    def _load(self, route_path: Path, *, note: str = "") -> None:
        from delfin.gibbs_profile import cli, export
        from delfin.gibbs_profile.route import load_route
        self._route_root_allowed(route_path)
        profile = cli.load_profile(route_path, units=self.units.value or None,
                                   allow_missing=self.allow_missing.value)
        self.profile = profile
        self.route_path = route_path
        self.route.value = str(route_path)
        self._saved = load_route(route_path)
        fig = export.figure(profile)
        self._spots = export.figure_spots(profile, fig)
        self._png = export.figure_bytes(profile, "png", dpi=FIGURE_DPI,
                                        fig=fig)
        self.figure.value = figure_html(self._png, self._spots)
        self.figure.layout.display = ""
        self.figure_hint.layout.display = ""
        self._run_js(PICK_JS)
        self.table.value = table_html(export.table(profile))
        # The edit section edits the route *file*: the built profile's route
        # is normalised (a closed cycle loses a repeated reference), and
        # filling the box from it read as an unsaved edit at once.
        self._fill_edit(self._saved)
        self._fill_structures(profile)
        self.export_button.disabled = False
        self.export_note.value = ("<span style='color:#666'>into %s</span>"
                                  % _escape(self._out_dir()))
        missing = ["no energy for %s; left out" % s for s in profile.missing]
        warnings = list(profile.warnings) + missing
        checks = [f"{s.name}: {s.label}" for s in profile.route.states
                  if (s.label or "").startswith("# CHECK")]
        head = profile.summary()
        if note:
            head = note + " " + head
        self._say(head, "warn" if note or checks else "info",
                  _lines("To check", checks, "checks")
                  + _lines("Warnings", warnings, "warnings"))

    def export(self) -> None:
        from delfin.gibbs_profile import cli
        from delfin.gibbs_profile.types import GibbsProfileError
        if self.route_path is None:
            raise GibbsProfileError("Open a folder first.")
        if self._edited() != self._saved:
            raise GibbsProfileError(UNSAVED)
        formats = [n for n in FORMATS if self.formats[n].value]
        if not formats:
            raise GibbsProfileError("Tick at least one format.")
        out_dir = self._out_dir()
        result = cli.export(self.route_path, out_dir, formats=formats,
                            units=self.units.value or None,
                            allow_missing=self.allow_missing.value)
        written: List[str] = list(result["written"].values())
        self.export_note.value = (
            "<span>Exported %d file(s) to %s</span>%s"
            % (len(written), _escape(out_dir),
               _lines("Written", written, "written")))

    # --- structures ----------------------------------------------------------

    def _fill_structures(self, profile) -> None:
        from delfin.dashboard.gibbs_profile_view import record_for
        names = [p.state for p in profile.points
                 if (record_for(profile, p.state) or None) is not None
                 and record_for(profile, p.state).xyz]
        self.structure_box.layout.display = "" if names else "none"
        first_ts = next((n for n in names
                         if record_for(profile, n).imag_mode), None)
        self.state_choice.options = names
        chosen = first_ts or (names[0] if names else None)
        if self.state_choice.value == chosen:
            self._show_state(chosen)
        else:
            self.state_choice.value = chosen

    def _on_state(self, change) -> None:
        state = (change or {}).get("new")
        if self._png:
            self.figure.value = figure_html(self._png, self._spots, state)
        self._act(lambda: self._show_state(state))

    def _on_pick(self, change) -> None:
        """A click on a bar (``<state>\t<n>`` from ``PICK_JS``)."""
        state = ((change or {}).get("new") or "").split("\t")[0]
        if state in self.state_choice.options:
            self.figure_hint.value = FIGURE_HINT
            self.state_choice.value = state
        elif state:
            self.figure_hint.value = (
                "<span style='color:#8a6d00'>%s has no structure to show "
                "(no output behind it).</span>" % _escape(state))

    def _show_state(self, state: Optional[str]) -> None:
        from delfin.dashboard.gibbs_profile_view import (
            DEFAULT_AMPLITUDE, imag_mode_frames, record_for)
        from delfin.dashboard.molecule_viewer import (
            render_xyz_static_div, ts_goat_viewer_bootstrap_js)
        record = record_for(self.profile, state) if state else None
        if record is None or not record.xyz:
            return
        has_mode = bool(record.imag_mode)
        frames = (imag_mode_frames(record.xyz, record.imag_mode,
                                   DEFAULT_AMPLITUDE) if has_mode else None)
        vid = render_xyz_static_div(self.viewer, record.xyz, width=640,
                                    height=440, frames=frames)
        self._vid = vid
        self.play.disabled = not (vid and has_mode)
        self.pause.disabled = True
        if vid:
            self._run_js(ts_goat_viewer_bootstrap_js(vid, width=640,
                                                     height=440))

    def _frames(self, mode) -> None:
        from delfin.dashboard.molecule_viewer import ts_goat_viewer_frames_js
        if self._vid:
            self._run_js(ts_goat_viewer_frames_js(self._vid, mode))
        self.pause.disabled = mode == "pause"

    # --- Edit route ----------------------------------------------------------

    def _fill_edit(self, route) -> None:
        names = [s.name for s in route.states]
        self.order.options = names
        self.reference.options = [s.name for s in route.states
                                  if s.computed]
        self.reference.value = route.reference \
            if route.reference in self.reference.options else None
        self.pathways.value = pathways_text(route.pathways)

    def _move(self, step: int) -> None:
        names = list(self.order.options)
        chosen = self.order.value
        if chosen not in names:
            return
        i = names.index(chosen)
        j = i + step
        if not 0 <= j < len(names):
            return
        names[i], names[j] = names[j], names[i]
        self.order.options = names
        self.order.value = chosen

    def _edited(self):
        """The route as the edit section now has it."""
        from dataclasses import replace
        if self._saved is None:
            return None
        route = self._saved
        by_name = {s.name: s for s in route.states}
        order = [n for n in self.order.options if n in by_name]
        states = tuple(by_name[n] for n in order) + tuple(
            s for s in route.states if s.name not in order)
        pathways = parse_pathways(self.pathways.value, list(by_name))
        return replace(route, states=states, pathways=pathways,
                       reference=self.reference.value or route.reference)

    def check(self) -> None:
        from delfin.gibbs_profile import cli
        route_path = self.route_path or self._route_file()
        self._route_root_allowed(route_path)
        result = cli.check(route_path)
        problems = result["problems"]
        if problems:
            head, kind = f"{len(problems)} problem(s) in {route_path}", "error"
        elif result["unused"]:
            head, kind = (f"{route_path} has no problems but leaves "
                          f"{len(result['unused'])} output(s) unused -- check "
                          f"that no step is missing", "warn")
        else:
            head, kind = (f"{route_path} is sound "
                          f"({len(result['states'])} states)", "info")
        if self._saved is not None and self._edited() != self._saved:
            head += ". The edits are not saved yet; this checked the file."
        self._say(head, kind, _lines("Problems", problems, "problems")
                  + _lines("Warnings", result["warnings"], "warnings"))

    def save(self) -> None:
        from delfin.gibbs_profile.route import dump_route
        from delfin.gibbs_profile.types import GibbsProfileError
        edited = self._edited()
        if edited is None:
            raise GibbsProfileError("Open a folder first.")
        route_path = self._route_file()
        dump_route(edited, route_path)
        self._load(route_path, note=f"Saved to {route_path}.")

    def propose_again(self) -> None:
        from delfin.gibbs_profile import cli
        from delfin.gibbs_profile.types import GibbsProfileError
        route_path = self._route_file()
        if route_path.exists() and not self.overwrite.value:
            raise GibbsProfileError(
                f"{route_path} exists. Tick 'replace route.yaml' to replace "
                f"it with a new proposal.")
        result = cli.propose(self._folder(), route_path)
        self.overwrite.value = False
        self._load(route_path, note=(
            f"Proposed again from {result['records']} outputs and wrote "
            f"{route_path}."))


def create_tab(ctx: Any):
    """Create the Gibbs Profile tab. Returns ``(widget, refs)``."""
    panel = GibbsProfilePanel(ctx)
    return panel.widget, {"gibbs_profile": panel}


try:  # Register additively; create_dashboard stays untouched.
    from delfin.dashboard.tab_registry import register_tab
    register_tab(TAB_ID, TAB_TITLE, create_tab, order=8150)
except Exception:  # pragma: no cover
    pass
