"""The dashboard start never races a background thread into an Output.

Field case (2026-12-01 13:04, a person's dashboard): a page load died with "An exception
occurred at the server (not the notebook)". Voila's log:

    executing init cell 'delfin-dashboard-init' (create_dashboard)
    nbclient/output_widget.py set_state -> nbclient/client.py
    remove_output_hook: self.output_hook_stack[msg_id].pop()
    IndexError: pop from empty list

The next load of the same page worked: not deterministic.

The race, verified against the installed ipywidgets 8.1.9 and nbclient
0.11.0 and reproduced deterministically by this file:

* ``create_dashboard`` writes to Output widgets through ``with out:``
  while the init cell executes. Each widget's ``msg_id`` trait change is
  synced and nbclient's ``OutputWidget.set_state`` maps a non-empty id
  to ``register_output_hook(msg_id, hook)`` -- ``output_hook_stack
  [msg_id].append(...)`` -- and an empty one to ``remove_output_hook``
  -- ``.pop()``. The list is keyed by the MESSAGE, not by the widget:
  every Output touched during the cell shares it.
* ipykernel keeps the executing message's header on the shared shell,
  so a background thread's ``with out:`` participates in the protocol
  too. A thread that is inside an Output while the init cell enters and
  leaves ANOTHER Output interleaves the two: the cell's exit pops the
  TOP of the message's hook list, which is now the thread's hook, and
  the thread's exit pops the cell's. nbclient 0.11.0 catches the
  mismatch with ``assert removed_hook == hook`` at that very line; a
  mirror whose hook was taken by the other widget's exit still holds its
  msg_id, releases it at the end of the message, and that pop finds the
  list empty: ``IndexError: pop from empty list`` -- the field's exact
  crash at the exact line (the field host's nbclient raised the IndexError
  where 0.11.0's assert fires; both are the same corrupted pop). A
  reload usually fixes it, because it is an interleaving.

The fix (delfin/dashboard/output_guard.py): create_dashboard opens an
init window; every Output the dashboard builds comes from
``output_guard.guarded_output``; while the window is open a write from
any thread other than the init thread either queues (``append_stdout``
/ ``append_stderr`` / ``append_display_data`` / ``clear_output`` /
``outputs =`` -- replayed in order by ``end_init``) or suppresses the
msg_id protocol entirely (``with widget:``), so the cell's hook stack
is never touched by a thread.

What is pinned here, and its state on each side:

  the bare ipywidgets interleaving DOES crash nbclient's
  remove_output_hook           -> MECHANISM: green on main AND branch
    (it pins the crash the guard must prevent; it would fail the day a
    future ipywidgets serialises the protocol by itself).
  the same race on guarded Outputs leaves the stack exact, raises
    nothing, and delivers the deferred write  -> main: no guard module.
    Branch: green.
  writes after the window behave as before        -> CONTROL: green on
    main AND branch.
  the init thread's own writes are never deferred -> CONTROL: green on
    main AND branch.
  every Output the product builds is guarded      -> counted from a
    real create_dashboard run (20+, more than any display cap).
  the package constructs no bare ipywidgets Output -> AST scan.
  create_dashboard opens and closes the window itself -> watched from
    inside the build, through the real entry point.

The nbclient side is the real code: NotebookClient's actual
``register_output_hook`` / ``remove_output_hook`` (including the 0.11.0
assert) are what raise. ``OutputWidget.set_state`` is reproduced
verbatim from nbclient 0.11.0 -- constructing nbclient's own class needs
a live kernel client, so only its three-line set_state is inlined as a
faithful fake; the crash site itself is nbclient's. The shell models
ipykernel: the executing message's header is visible from every thread
-- that is what lets a thread's ``with out:`` register at all.
"""
from __future__ import annotations

import ast
import gc
import pathlib
import threading

import nbclient
import nbformat
import pytest

ipywidgets = pytest.importorskip("ipywidgets")


def _G():
    """The guard module. On origin/main it does not exist, which is
    exactly why the tests that ask for it are red there."""
    from delfin.dashboard import output_guard
    return output_guard


class _NoGuard:
    """Stand-in used by the CONTROL tests on main: the window operations
    the guard adds do not exist there, and the plain-widget path those
    tests pin never consults it -- behaviour must be unchanged either
    way, which is what they assert."""

    @staticmethod
    def _reset_for_tests():
        pass

    @staticmethod
    def begin_init():
        pass

    @staticmethod
    def end_init():
        pass


def _G_or_none():
    try:
        return _G()
    except ImportError:
        return _NoGuard()


# ---------------------------------------------------------------------------
# The harness: real ipywidgets widgets, real nbclient hook stack.
# ---------------------------------------------------------------------------

class KernelShell:
    """ipykernel's executing-message context as ipywidgets sees it.

    ``get_parent`` returns the header of the cell being executed. In
    ipykernel this lives on the shared shell instance -- worker threads
    see it, which is exactly why a thread's ``with out:`` participates
    in the msg_id protocol and can corrupt the cell's hook stack.
    """

    class _Kernel:
        def send_response(self, *args, **kwargs):  # ipywidgets probes this
            pass

    def __init__(self, msg_id):
        self.kernel = KernelShell._Kernel()
        self._parent = {"header": {"msg_id": msg_id}}

    def get_parent(self):
        return self._parent

    def set_parent(self, parent):
        self._parent = parent

    def showtraceback(self, *args, **kwargs):
        pass


class OutputWidgetMirror:
    """Voila's mirror of one Output widget: nbclient 0.11.0
    ``OutputWidget.set_state`` reproduced verbatim (the register/remove
    calls below are nbclient's real code on the real hook stack; its own
    class needs a live kernel client to construct)."""

    def __init__(self, executor, comm_id):
        self.executor = executor
        self.comm_id = comm_id
        self.msg_id = ""

    def set_state(self, state):
        if "msg_id" in state:
            msg_id = state.get("msg_id")
            if msg_id:
                self.executor.register_output_hook(msg_id, self)
                self.msg_id = msg_id
            else:
                self.executor.remove_output_hook(self.msg_id, self)
                self.msg_id = msg_id


class Cell:
    """One Voila execution of the init cell around real Output widgets."""

    MSG_ID = "msg-init-cell"

    def __init__(self):
        nb = nbformat.v4.new_notebook()
        nb.cells = [nbformat.v4.new_code_cell("pass")]
        self.client = nbclient.NotebookClient(nb)
        self.mirrors = {}
        import ipywidgets.widgets.widget_output as wo
        self._wo = wo
        self._saved_get_ipython = wo.get_ipython

    def begin(self):
        """The kernel starts executing the init cell under MSG_ID."""
        self._wo.get_ipython = lambda: KernelShell(self.MSG_ID)

    def end(self):
        """End of the message: the page releases the hooks it wired --
        an empty msg_id update for every mirror still holding an id."""
        self._wo.get_ipython = self._saved_get_ipython
        for mirror in self.mirrors.values():
            if mirror.msg_id:
                mirror.set_state({"msg_id": ""})

    def wire(self, widget):
        """The page's widget manager opens an Output and mirrors it:
        every kernel-side msg_id change reaches set_state, as in Voila."""
        mirror = OutputWidgetMirror(self.client, f"comm-{id(widget)}")
        self.mirrors[id(widget)] = mirror

        def on_msg_id(change):
            mirror.set_state({"msg_id": change["new"]})

        widget.observe(on_msg_id, names="msg_id")
        return mirror

    def stack(self):
        return list(self.client.output_hook_stack[self.MSG_ID])


@pytest.fixture(autouse=True)
def _fresh_guard():
    try:
        _G()._reset_for_tests()
    except ImportError:
        pass                       # main: nothing to reset, nothing open
    yield
    try:
        _G()._reset_for_tests()
    except ImportError:
        pass


# ---------------------------------------------------------------------------
# The field case, made deterministic: the thread is INSIDE an Output
# while the init cell enters and leaves another one, then the thread
# exits. Interleaved enter/exit on one message's hook list.
# ---------------------------------------------------------------------------

def _interleaved_run(maker):
    G = _G_or_none()          # on main: no window exists, plain path runs
    cell = Cell()
    cell.begin()
    shared = maker()      # the Output the init cell itself writes (run_js)
    cell.wire(shared)
    tab = maker()         # another Output the page knows about
    cell.wire(tab)

    inside = threading.Event()
    leave = threading.Event()
    problems = []
    G.begin_init()
    try:
        def worker():
            try:
                with tab:
                    tab.append_stdout("from a thread\n")
                    inside.set()
                    leave.wait(5)
            except Exception as exc:  # noqa: BLE001
                problems.append(("thread", exc))

        t = threading.Thread(target=worker, name="delfin-fake-worker")
        try:
            with shared:                     # the init cell's own page-script
                shared.append_stdout("page script\n")
                t.start()
                inside.wait(5)               # thread is inside tab now
            # ^ exiting shared HERE -- while the thread's context is still
            #   open -- is where the interleaving bites: the cell's exit
            #   pops the TOP of the message's hook list, which on an
            #   unguarded widget is the THREAD's hook, not the cell's.
        except Exception as exc:  # noqa: BLE001
            problems.append(("cell exit", exc))
        leave.set()
        t.join(5)
    finally:
        G.end_init()
        try:
            cell.end()                       # the message ends: the page
            # <- the field's IndexError lands here when a mirror's hook was
            #    taken by the other widget's exit: its release pops a list
            #    that no longer holds it.
        except Exception as exc:  # noqa: BLE001
            problems.append(("end of message", exc))
    delivered = any("from a thread" in o.get("text", "")
                    for o in tab.outputs)
    return cell, shared, tab, problems, delivered


def test_the_bare_ipywidgets_interleaving_reproduces_the_field_crash():
    """MECHANISM (green on main and on the branch): with unguarded
    widgets the interleaved enter/exit corrupts nbclient's per-message
    hook list, and nbclient's OWN remove_output_hook raises -- the
    mismatched pop the field's traceback names (AssertionError where
    0.11.0 guards it with an assert, IndexError: pop from empty list
    where it does not). If a future ipywidgets serialises the protocol
    this test goes red -- correctly, because the guard would then be
    redundant."""
    _cell, _shared, _tab, problems, _ = _interleaved_run(ipywidgets.Output)
    assert problems, (
        "the bare-output interleaving no longer corrupts the hook stack -- "
        "either the protocol was serialised upstream or the harness modelled "
        "it wrongly; re-derive before trusting the guard's necessity")
    kinds = {type(e).__name__ for _where, e in problems}
    assert "AssertionError" in kinds or "IndexError" in kinds, (
        f"expected nbclient's remove_output_hook to reject the corrupted "
        f"pop, got: {problems!r}")


def test_the_same_race_on_guarded_outputs_leaves_the_stack_exact():
    """RED on main: the guard module does not exist, so no Output can be
    built guarded. GREEN on the branch: the identical scenario raises
    nothing anywhere, and after the cell ends the hook list the cell
    stood on is empty -- not robbed, not leaked."""
    cell, shared, tab, problems, _ = _interleaved_run(_G().guarded_output)
    assert not problems, (
        "a thread entered a guarded Output during the init window and "
        f"something still raised: {problems!r}")
    assert cell.stack() == [], (
        f"hooks leaked past the end of the cell: {cell.stack()!r}")


def test_the_deferred_thread_write_is_delivered_after_init():
    """The thread's line must not be lost -- end_init replays what the
    window deferred."""
    _cell, _shared, tab, problems, delivered = _interleaved_run(
        _G().guarded_output)
    assert not problems, f"guarded run raised: {problems!r}"
    assert delivered, (
        "the deferred write never reached the widget: "
        f"outputs={tab.outputs!r}")


# ---------------------------------------------------------------------------
# Controls: same machinery without the race -> green on BOTH sides.
# ---------------------------------------------------------------------------

def _guarded_maker():
    return _G().guarded_output()


@pytest.mark.parametrize("maker",
                         [ipywidgets.Output, _guarded_maker],
                         ids=["plain", "guarded"])
def test_a_thread_writing_while_no_cell_runs_is_never_disturbed(maker):
    """No init window open: immediate write, no error, content lands.
    The plain case is the CONTROL -- green on main and on the branch;
    the guarded case is red on main only because the guard module is not
    there to build the widget with."""
    G = _G_or_none()
    G._reset_for_tests()            # window explicitly closed
    cell = Cell()
    cell.begin()
    w = maker()
    cell.wire(w)
    errors = {}

    def worker():
        try:
            with w:
                w.append_stdout("a line\n")
        except Exception as exc:  # noqa: BLE001
            errors["thread"] = exc

    t = threading.Thread(target=worker)
    t.start()
    t.join(5)
    assert "thread" not in errors, f"post-init write raised: {errors!r}"
    assert any("a line" in o.get("text", "") for o in w.outputs)
    cell.end()


@pytest.mark.parametrize("maker",
                         [ipywidgets.Output, _guarded_maker],
                         ids=["plain", "guarded"])
def test_the_init_thread_writes_through_the_window_immediately(maker):
    """The init thread itself must never be deferred, or the page gets
    no scripts at all. The plain case is the CONTROL (green on both);
    the guarded case proves the branch keeps that behaviour inside the
    window (red on main: no guard to build with)."""
    G = _G_or_none()
    cell = Cell()
    cell.begin()
    w = maker()
    cell.wire(w)
    G.begin_init()
    try:
        with w:
            w.append_stdout("during init, now\n")
    finally:
        G.end_init()
    assert any("during init, now" in o.get("text", "") for o in w.outputs)
    cell.end()


def test_a_plain_output_widget_outside_the_dashboard_is_untouched():
    """The guard changes no ipywidgets behaviour for widgets it did not
    build: an ordinary Output is ordinary, on both sides (on main the
    no-window stand-in runs the same plain path)."""
    G = _G_or_none()
    cell = Cell()
    cell.begin()
    w = ipywidgets.Output()
    cell.wire(w)
    G.begin_init()
    try:
        with w:
            w.append_stdout("plain\n")
    finally:
        G.end_init()
    assert any("plain" in o.get("text", "") for o in w.outputs)
    assert not G.is_guarded(w) if hasattr(G, "is_guarded") else True
    cell.end()


# ---------------------------------------------------------------------------
# Coverage through the product: every Output create_dashboard builds is
# guarded, and the package builds Outputs through the guard only.
# ---------------------------------------------------------------------------

DASHBOARD_DIR = pathlib.Path(__file__).resolve().parent.parent / \
    "delfin" / "dashboard"


def test_create_dashboard_builds_only_guarded_outputs():
    """RED on main (no guard to build with). Population: every
    ipywidgets Output born during a real create_dashboard call through
    the product's own init entry point -- counted, not sampled. The
    dashboard page carries dozens of Outputs; the smallest display cap
    anywhere in the dashboard is 20, so this must clear it."""
    from delfin.dashboard import create_dashboard

    G = _G()
    G._reset_for_tests()
    before = {id(o) for o in gc.get_objects()
              if isinstance(o, ipywidgets.Output)}
    create_dashboard(backend="local")
    created = [o for o in gc.get_objects()
               if isinstance(o, ipywidgets.Output) and id(o) not in before]
    try:
        assert len(created) > 20, (
            f"the dashboard should build many Outputs, got {len(created)}")
        unguarded = [w for w in created if not G.is_guarded(w)]
        assert not unguarded, (
            f"{len(unguarded)} of {len(created)} Outputs bypass the guard: "
            + ", ".join(type(w).__name__ for w in unguarded[:5]))
    finally:
        created.clear()


def test_the_dashboard_package_never_constructs_bare_widgets_Output():
    """RED on main: every tab builds Outputs bare. AST scan: every
    Output() call in delfin/dashboard goes through
    output_guard.guarded_output -- a bare ipywidgets Output hands any
    thread that reaches it the unguarded msg_id protocol again. A name
    is accepted as the factory only when it is the guard's own."""
    offenders = []
    for path in sorted(DASHBOARD_DIR.glob("*.py")):
        if path.name == "output_guard.py":
            continue
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            name = f.attr if isinstance(f, ast.Attribute) else \
                (f.id if isinstance(f, ast.Name) else None)
            if name == "Output":
                offenders.append(f"{path.name}:{node.lineno}")
    assert not offenders, (
        "bare Output construction bypasses the guard: " + ", ".join(offenders))


def test_guarded_output_derives_from_ipywidgets_output_directly():
    """The deferred methods call the ipywidgets base by name (a lambda
    cannot use bare super()); a subclass between GuardedOutput and
    ipywidgets.Output would be silently skipped on the deferred path.
    GuardedOutput must sit directly above ipywidgets.Output."""
    cls = _G()._guarded_class()
    assert cls.__mro__[1] is ipywidgets.Output, (
        f"GuardedOutput's MRO changed: {cls.__mro__}")


def test_create_dashboard_opens_and_closes_the_window():
    """RED on main: create_dashboard never opens a window (no guard).
    The window is the product's: proven through the real entry point by
    watching from inside the build, not by reading source."""
    from delfin.dashboard import create_dashboard

    G = _G()
    G._reset_for_tests()
    assert not G.in_init()
    seen = {}

    from delfin.dashboard.context import DashboardContext
    real_init = DashboardContext.__init__

    def spy_init(self, *args, **kwargs):
        seen["window_open_during_build"] = G.in_init()
        return real_init(self, *args, **kwargs)

    DashboardContext.__init__ = spy_init
    try:
        create_dashboard(backend="local")
    finally:
        DashboardContext.__init__ = real_init
    assert seen.get("window_open_during_build") is True, (
        "create_dashboard built the page without opening the init window")
    assert not G.in_init(), "create_dashboard left the init window open"
    assert G.pending_count() == 0, "init window left deferred writes pending"
