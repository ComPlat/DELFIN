"""Gibbs Profile tab: a folder of finished calculations -> route -> profile.

The tab only wires widgets around code that already exists:

* ``Propose`` -- :func:`delfin.gibbs_profile.cli.propose` reads the folder
  and writes a ``route.yaml`` (never over an existing one unless asked);
* ``Load`` -- :func:`delfin.gibbs_profile.cli.load_profile` builds the
  analysed profile, shown in :class:`~delfin.dashboard.gibbs_profile_view.
  ProfileView` (SVG, drag order, pathways, uncomputed TSs, 3D viewer) with
  the state table of :func:`delfin.gibbs_profile.export.table`;
* ``Check`` -- :func:`delfin.gibbs_profile.cli.check`;
* ``Save route`` -- :func:`delfin.gibbs_profile.route.dump_route` of the
  view's :meth:`~ProfileView.edited_route`;
* ``Export`` -- :func:`delfin.gibbs_profile.cli.export`, from the saved
  file only: an export with edits the file does not hold is refused, so a
  table never describes a route nobody can find on disk.

Nothing here computes an energy. Paths pass the working boundary of the
session form (:func:`delfin.dashboard.agent_sessions.working_boundary`)
before anything is read or written. It registers itself additively with
:func:`delfin.dashboard.tab_registry.register_tab`, so ``create_dashboard``
stays untouched; building the tab imports none of the readers.
"""
from __future__ import annotations

import html
import os
import threading
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence

import ipywidgets as widgets

TAB_ID = "gibbs_profile"
TAB_TITLE = "Gibbs Profile"

#: The route file ``Propose`` writes, and ``Load`` reads, in the folder.
ROUTE_NAME = "route.yaml"
#: The folder ``Export`` writes into, next to the route file.
EXPORT_DIR = "gibbs_profile"
#: Formats the export checkboxes offer, in ``cli.DEFAULT_FORMATS`` order.
FORMATS = ("json", "csv", "xlsx", "latex")
#: The units dropdown: the route's own unit, or one of the two the CLI takes.
UNIT_CHOICES = (("unit of the route", ""), ("kcal/mol", "kcal/mol"),
                ("kJ/mol", "kJ/mol"))

UNSAVED = ("The view holds changes the route file does not (order, "
           "pathways or an inserted TS). Press 'Save route' first: the "
           "export reads route.yaml.")


def _boundary(ctx: Any):
    """The working boundary of the session form, built once per check."""
    from delfin.dashboard.agent_sessions import working_boundary
    return working_boundary(ctx)


def _escape(text: Any) -> str:
    return html.escape(str(text), quote=True)


def _lines(title: str, items: Sequence[str], css: str) -> str:
    if not items:
        return ""
    body = "".join("<li>%s</li>" % _escape(item) for item in items)
    return ('<div class="gibbs-tab-%s"><b>%s</b><ul>%s</ul></div>'
            % (css, _escape(title), body))


def table_html(table: Dict[str, Any]) -> str:
    """``export.table`` as an HTML table; a state without a number shows
    ``no number``, never a zero. Headers carry their units (the table's own
    column labels)."""
    from delfin.dashboard.gibbs_profile_view import _number

    columns = table.get("columns") or []
    head = "".join("<th>%s</th>" % _escape(c["label"]) for c in columns)
    rows = []
    for row in table.get("rows") or []:
        cells = []
        for column in columns:
            value = row["values"].get(column["id"])
            if value is None:
                text = "no number"
            elif column["id"] == "dg":
                text = _number(value, 2)
            elif column["id"] == "total":
                text = _number(value, 8)
            else:
                text = str(value)
            cells.append("<td>%s</td>" % _escape(text))
        rows.append("<tr>%s</tr>" % "".join(cells))
    return ('<table class="gibbs-tab-table"><thead><tr>%s</tr></thead>'
            '<tbody>%s</tbody></table>' % (head, "".join(rows)))


class GibbsProfilePanel:
    """The tab's widgets and the five actions behind its buttons."""

    def __init__(self, ctx: Any, *, threaded: bool = True,
                 boundary: Optional[Callable[[], Any]] = None):
        self.ctx = ctx
        self._threaded = threaded
        self._boundary = boundary or (lambda: _boundary(ctx))
        self._lock = threading.Lock()
        start = str(getattr(ctx, "calc_dir", "") or Path.home())
        self.folder = widgets.Text(
            value=start, description="Folder",
            placeholder="folder of finished calculations",
            layout=widgets.Layout(width="60%"))
        self.route = widgets.Text(
            value="", description="Route",
            placeholder="route.yaml (empty: <folder>/route.yaml)",
            layout=widgets.Layout(width="60%"))
        self.overwrite = widgets.Checkbox(
            value=False, description="Propose may overwrite route.yaml",
            indent=False)
        self.units = widgets.Dropdown(options=UNIT_CHOICES, value="",
                                      description="Units")
        self.allow_missing = widgets.Checkbox(
            value=False, indent=False,
            description="Leave out states without an energy")
        self.propose_button = widgets.Button(description="Propose route",
                                             icon="magic")
        self.load_button = widgets.Button(description="Load profile",
                                          button_style="primary",
                                          icon="line-chart")
        self.check_button = widgets.Button(description="Check", icon="check")
        self.save_button = widgets.Button(description="Save route",
                                          icon="save", disabled=True)
        self.formats = {name: widgets.Checkbox(value=True, description=name,
                                               indent=False,
                                               layout=widgets.Layout(
                                                   width="80px"))
                        for name in FORMATS}
        self.out_dir = widgets.Text(
            value="", description="Export to",
            placeholder="empty: <route folder>/gibbs_profile",
            layout=widgets.Layout(width="60%"))
        self.export_button = widgets.Button(description="Export",
                                            icon="download")
        self.status = widgets.HTML("")
        self.table = widgets.HTML("")
        from delfin.dashboard.gibbs_profile_view import ProfileView
        self.view = ProfileView(run_js=getattr(ctx, "run_js", None))
        self.view_box = widgets.VBox([])
        self._loaded = None
        self._buttons = (self.propose_button, self.load_button,
                         self.check_button, self.export_button)
        self.propose_button.on_click(lambda _b: self._run(self.propose))
        self.load_button.on_click(lambda _b: self._run(self.load))
        self.check_button.on_click(lambda _b: self._run(self.check))
        self.save_button.on_click(lambda _b: self._run(self.save))
        self.export_button.on_click(lambda _b: self._run(self.export))
        self.widget = widgets.VBox([
            widgets.HTML("<b>Gibbs free-energy profile</b> from finished "
                         "calculations: propose or pick a route.yaml, load "
                         "the profile, check it, export it."),
            self.folder, self.route,
            widgets.HBox([self.propose_button, self.overwrite]),
            widgets.HBox([self.load_button, self.units, self.allow_missing]),
            widgets.HBox([self.check_button, self.save_button]),
            widgets.HBox([self.export_button]
                         + [self.formats[n] for n in FORMATS]),
            self.out_dir,
            self.status, self.view_box, self.table])

    # --- plumbing ----------------------------------------------------------

    def _run(self, action: Callable[[], None]) -> None:
        """One action at a time, off the kernel's message loop."""
        if not self._lock.acquire(blocking=False):
            self._say("Busy with the previous action.", "warn")
            return

        def work():
            for button in self._buttons:
                button.disabled = True
            try:
                action()
            except Exception as exc:  # noqa: BLE001 - shown, never swallowed
                from delfin.gibbs_profile.types import GibbsProfileError
                prefix = "" if isinstance(exc, GibbsProfileError) \
                    else type(exc).__name__ + ": "
                self._say(prefix + str(exc), "error")
            finally:
                for button in self._buttons:
                    button.disabled = False
                self._lock.release()

        if self._threaded:
            threading.Thread(target=work, daemon=True).start()
        else:
            work()

    def _say(self, text: str, kind: str = "info", extra: str = "") -> None:
        colour = {"error": "#b00020", "warn": "#8a6d00"}.get(kind, "inherit")
        self.status.value = ('<div style="color:%s">%s</div>%s'
                             % (colour, _escape(text), extra))

    def _allowed(self, path: Path) -> Path:
        from delfin.gibbs_profile.types import GibbsProfileError
        reason = self._boundary().refusal(path)
        if reason:
            raise GibbsProfileError(f"{path}: {reason}")
        return path

    def _folder(self) -> Path:
        from delfin.gibbs_profile.types import GibbsProfileError
        text = (self.folder.value or "").strip()
        if not text:
            raise GibbsProfileError("Name the folder of finished calculations.")
        folder = Path(os.path.expanduser(text))
        if not folder.is_dir():
            raise GibbsProfileError(f"{folder}: not a folder")
        return self._allowed(folder)

    def _route_path(self) -> Path:
        text = (self.route.value or "").strip()
        path = (Path(os.path.expanduser(text)) if text
                else self._folder() / ROUTE_NAME)
        return self._allowed(path)

    def _out_dir(self, route_path: Path) -> Path:
        text = (self.out_dir.value or "").strip()
        path = (Path(os.path.expanduser(text)) if text
                else route_path.parent / EXPORT_DIR)
        return self._allowed(path)

    def _dirty(self) -> bool:
        edited = self.view.edited_route()
        return edited is not None and edited != self._loaded

    # --- the five actions ----------------------------------------------------

    def propose(self) -> None:
        from delfin.gibbs_profile import cli
        from delfin.gibbs_profile.types import GibbsProfileError
        folder = self._folder()
        route_path = self._route_path()
        if route_path.exists() and not self.overwrite.value:
            raise GibbsProfileError(
                f"{route_path} exists. Load it, or tick 'Propose may "
                f"overwrite route.yaml' to replace it with a new proposal.")
        self._say(f"Reading {folder} ...")
        result = cli.propose(folder, route_path)
        self.route.value = str(route_path)
        self.overwrite.value = False
        self._say(f"{len(result['states'])} states from {result['records']} "
                  f"outputs written to {route_path}. Check the route, then "
                  f"load the profile.", "info",
                  _lines("Warnings", result["warnings"], "warnings"))

    def load(self) -> None:
        from delfin.gibbs_profile import cli, export
        route_path = self._route_path()
        self.route.value = str(route_path)
        self._say(f"Loading {route_path} ...")
        profile = cli.load_profile(route_path, units=self.units.value or None,
                                   allow_missing=self.allow_missing.value)
        self.view.show(profile)
        self._loaded = self.view.edited_route()
        self.view_box.children = (self.view.widget,)
        self.table.value = table_html(export.table(profile))
        self.save_button.disabled = False
        missing = ["no energy for %s; left out" % s for s in profile.missing]
        self._say(profile.summary(), "info",
                  _lines("Warnings", list(profile.warnings) + missing,
                         "warnings"))

    def check(self) -> None:
        from delfin.gibbs_profile import cli
        route_path = self._route_path()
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
        if self._dirty():
            head += ". The view holds unsaved changes; this checked the file."
        self._say(head, kind, _lines("Problems", problems, "problems")
                  + _lines("Warnings", result["warnings"], "warnings"))

    def save(self) -> None:
        from delfin.gibbs_profile.route import dump_route
        from delfin.gibbs_profile.types import GibbsProfileError
        edited = self.view.edited_route()
        if edited is None:
            raise GibbsProfileError("Load a profile first.")
        route_path = self._route_path()
        dump_route(edited, route_path)
        self._loaded = edited
        self._say(f"Route saved to {route_path}.")

    def export(self) -> None:
        from delfin.gibbs_profile import cli
        from delfin.gibbs_profile.types import GibbsProfileError
        if self._dirty():
            raise GibbsProfileError(UNSAVED)
        formats = [n for n in FORMATS if self.formats[n].value]
        if not formats:
            raise GibbsProfileError("Tick at least one format.")
        route_path = self._route_path()
        out_dir = self._out_dir(route_path)
        result = cli.export(route_path, out_dir, formats=formats,
                            units=self.units.value or None,
                            allow_missing=self.allow_missing.value)
        written: List[str] = list(result["written"].values())
        self._say(f"Exported {len(written)} file(s) to {out_dir}.", "info",
                  _lines("Written", written, "written")
                  + _lines("Warnings", result["warnings"], "warnings"))


def create_tab(ctx: Any):
    """Create the Gibbs Profile tab. Returns ``(widget, refs)``."""
    panel = GibbsProfilePanel(ctx)
    return panel.widget, {"gibbs_profile": panel}


try:  # Register additively; create_dashboard stays untouched.
    from delfin.dashboard.tab_registry import register_tab
    register_tab(TAB_ID, TAB_TITLE, create_tab, order=8150)
except Exception:  # pragma: no cover
    pass
