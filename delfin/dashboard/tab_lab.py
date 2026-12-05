"""The Lab tab: every module of the manifest, and the stops beside them.

The view and the handlers live in :mod:`delfin.lab.operator`; this is the
screen on top of it, in the shape the other dynamic tabs use
(``tab_review.py``, ``tab_swarm.py``): a ``create_tab(ctx) -> (widget,
refs)`` factory registered with :func:`delfin.dashboard.tab_registry
.register_tab`, and self-registered at the END of the module, after
``create_tab`` exists (registering before it did silently drop the tab).

What is on the screen
---------------------

* **Refresh** re-reads the installation. Everything shown comes from the
  lab's own files -- the pinned manifest, ``state.json``, the run
  checkpoints and ``audit.log`` -- never from a model, so the tab answers
  while the agent is absent, busy or hung.
* The table: one row per device of the manifest, grouped by module, with its
  state, the run's current step (and the run record's path), the last
  readback the kernel wrote for it, its interlocks, its pending approvals
  and its flags (hazardous, latched, held).
* **E-STOP ALL**: every module. **E-STOP &lt;module&gt;**: one module only.
  Both call :func:`delfin.lab.operator.global_stop` /
  :func:`~delfin.lab.operator.module_stop` in the tab's own process, which
  is :func:`delfin.lab.estop.trigger` with nothing in between -- so a stop
  needs no model turn and lands while the agent's turn is still running.
  The e-stop handler path imports nothing of ``delfin.agent``.
* **Reset** lifts the flag and restarts nothing: the runs whose checkpoints
  are not ``completed`` are named as still stopped (lab-control.md section
  6, "reset does not restart").
* **Approve &lt;id&gt;** per pending request, through
  :func:`delfin.lab.operator.approve` -- the one approval path, which is
  audited as ``approval_granted`` and refused inside an agent session.

Rejected: a tab that starts a run (a view is not a coordinator, and a run
started from a stop button's neighbour is the mistake the design forbids);
a tab that caches a kernel (a tab opened before the lab was configured would
show an empty lab for as long as it lives).
"""

from __future__ import annotations

import html as _html

try:
    import ipywidgets as widgets
    HAS_WIDGETS = True
except ImportError:                                   # pragma: no cover
    widgets = None
    HAS_WIDGETS = False

__all__ = ["create_tab", "render_view", "LAB_TAB_ID", "LAB_TAB_TITLE"]

LAB_TAB_ID = "lab"
LAB_TAB_TITLE = "Lab"


def render_view(doc: dict) -> str:
    """The table's HTML for one :func:`delfin.lab.operator.view` answer."""
    from delfin.lab import operator
    return operator.table_html(doc)


def _modules_of(doc: dict) -> list[str]:
    return [m["id"] for m in (doc.get("modules") or [])]


def create_tab(ctx=None):
    """Build the Lab tab. Returns ``(widget, refs)``."""
    from delfin.lab import operator as lab_operator

    state = {"doc": {}, "widgets": {}}

    out = widgets.HTML(value="")
    note = widgets.HTML(value="")
    refresh = widgets.Button(description="Refresh", button_style="")
    stop_all = widgets.Button(description="E-STOP ALL",
                              button_style="danger")
    clear = widgets.Button(description="Reset (restarts nothing)")
    module_box = widgets.HBox([])
    approve_box = widgets.HBox([])
    module_buttons = {}
    approve_buttons = {}

    def _say(text: str, colour: str = "#15803d") -> None:
        note.value = f"<span style='color:{colour}'>{_html.escape(text)}</span>"

    def _build_module_buttons(modules) -> None:
        for name, button in list(module_buttons.items()):
            if name not in modules:
                del module_buttons[name]
        made = []
        for name in modules:
            button = module_buttons.get(name)
            if button is None:
                button = widgets.Button(description=f"E-STOP {name}",
                                        button_style="warning")
                button.add_class("delfin-lab-stop")
                button.on_click(
                    lambda _b, _name=name: _stop_module(_name))
                module_buttons[name] = button
            made.append(button)
        module_box.children = tuple(made)

    def _build_approve_buttons(pending) -> None:
        wanted = {rec["id"]: rec for rec in pending or []}
        for rid in list(approve_buttons):
            if rid not in wanted:
                del approve_buttons[rid]
        made = []
        for rid, rec in wanted.items():
            button = approve_buttons.get(rid)
            if button is None:
                label = (f"Approve {rec.get('device')}.{rec.get('channel')} = "
                         f"{rec.get('value')} {rec.get('unit') or ''} ({rid})")
                button = widgets.Button(description=label.strip(),
                                        button_style="success")
                button.add_class("delfin-lab-approve")
                button.on_click(lambda _b, _rid=rid: _approve(_rid))
                approve_buttons[rid] = button
            made.append(button)
        approve_box.children = tuple(made)

    def _draw(read_now: bool = True) -> None:
        """Render the table. ``read_now=False`` re-renders WITHOUT reading.

        A handler that has just stopped the lab must not wait on the drivers:
        the redraw used to run ``operator.view``, which read every device on
        the thread the click is handled on (0.3 s each, and a Shelly read can
        block for 5 s). After a stop the readings are the least informative
        thing on the screen anyway -- every device is in its safe state by
        construction -- so the stop lands, the note says what happened, and
        the next Refresh is what re-reads.
        """
        try:
            state["doc"] = lab_operator.view(read_now=read_now)
        except Exception as exc:                       # a broken read must
            out.value = ("<p style='color:#b91c1c'>Lab unavailable: "
                         + _html.escape(str(exc)) + "</p>")   # not kill the tab
            return
        doc = state["doc"]
        out.value = render_view(doc)
        _build_module_buttons(_modules_of(doc))
        _build_approve_buttons(doc.get("approvals") or [])

    def _stop_failed(what: str, exc: BaseException) -> dict:
        """A stop that RAISED is the worst case, so it must be the loudest.

        Every failure path below used to return with no note at all: the
        handler propagated the exception and the person saw a button that
        appeared to do nothing, while the devices were still running. The
        message names the hardware stop first, then the command that reaches
        the same path without this screen.
        """
        reason = f"{type(exc).__name__}: {exc}"
        text = (f"E-STOP FAILED: {what} could not be sent ({reason}). The "
                "devices may still be running — use the HARDWARE STOP now, "
                "then `delfin-agent lab estop` in a terminal.")
        _say(text, "#b91c1c")
        return {"ok": False, "code": "estop_failed", "error": reason,
                "stopped": [], "message": text}

    def _stop_all(_button=None) -> dict:
        try:
            result = lab_operator.global_stop()
        except BaseException as exc:                    # a stop is never silent
            return _stop_failed("the global e-stop", exc)
        _say(result.get("message", ""),
             "#b91c1c" if not result.get("ok") or result.get("not_confirmed")
             else "#15803d")
        _draw(read_now=False)      # a click never waits on a driver
        return result

    def _stop_module(module: str) -> dict:
        try:
            result = lab_operator.module_stop(module)
        except BaseException as exc:                    # a stop is never silent
            return _stop_failed(f"the e-stop of {module!r}", exc)
        _say(result.get("message", ""),
             "#b91c1c" if not result.get("ok") or result.get("not_confirmed")
             else "#15803d")
        _draw(read_now=False)
        return result

    def _reset(_button=None) -> dict:
        try:
            result = lab_operator.reset()
        except BaseException as exc:               # a reset is a claim, too
            text = (f"RESET FAILED: the e-stop was NOT lifted "
                    f"({type(exc).__name__}: {exc}). Writes stay refused; "
                    "`delfin-agent lab estop --clear` does the same thing "
                    "without this screen.")
            _say(text, "#b91c1c")
            return {"ok": False, "code": "reset_failed", "message": text}
        _say(result.get("message", ""),
             "#15803d" if result.get("ok") else "#b91c1c")
        _draw(read_now=False)
        return result

    def _approve(request_id: str) -> dict:
        result = lab_operator.approve(request_id)
        _say(result.get("message", ""),
             "#15803d" if result.get("ok") else "#b91c1c")
        _draw()
        return result

    refresh.on_click(lambda _b: _draw())
    stop_all.on_click(_stop_all)
    stop_all.add_class("delfin-lab-estop")
    clear.on_click(_reset)
    clear.add_class("delfin-lab-reset")

    root = widgets.VBox([
        widgets.HBox([refresh, stop_all, clear]),
        note, module_box, approve_box, out,
    ])
    root.add_class("delfin-lab-panel")
    _draw()

    refs = {
        "lab_state": state,
        "lab_out": out,
        "lab_note": note,
        "lab_refresh": refresh,
        "lab_stop_all": stop_all,
        "lab_reset": clear,
        "lab_module_stops": module_buttons,
        "lab_approve_buttons": approve_buttons,
        "lab_stop_all_handler": _stop_all,
        "lab_stop_module_handler": _stop_module,
        "lab_reset_handler": _reset,
        "lab_approve_handler": _approve,
        "lab_redraw": _draw,
        "lab_view": lab_operator.view,
    }
    return root, refs


# Self-registered AFTER create_tab is defined (the tab_review.py / tab_swarm.py
# pattern): registered before it, the NameError is swallowed by the except and
# the tab silently never appears in the registry.
try:  # pragma: no cover - import-side effect
    from delfin.dashboard.tab_registry import register_tab
    register_tab(LAB_TAB_ID, LAB_TAB_TITLE, create_tab, order=59)
except Exception:  # registration must never break the import
    pass
