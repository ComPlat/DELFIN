"""The init-cell Output guard: a background thread never races the cell.

Field case (2026-12-01, a person's dashboard): a dashboard load died with "An exception
occurred at the server (not the notebook)". Voila's log showed the init
cell ('delfin-dashboard-init', ``create_dashboard``) failing inside
nbclient's ``OutputWidget.set_state -> remove_output_hook ->
output_hook_stack[msg_id].pop()`` with ``IndexError: pop from empty
list``. The next load of the same page worked: not deterministic.

Why that happens (verified against the installed ipywidgets 8.1.9 and
nbclient 0.11.0 sources and a dynamic probe of this dashboard):

* ``ipywidgets.Output.__enter__`` sets the widget's ``msg_id`` trait to
  the kernel's current parent (the executing cell's message id);
  ``__exit__`` resets it to ``''`` when the enter/exit counter reaches
  zero. In Voila the frontend has already wired every Output it knows
  about to the id of the cell it is executing -- that is how Output
  capture works at all -- and ipywidgets' ``get_parent`` is thread-
  local: a background thread sees NO parent, so its ``__enter__`` sets
  nothing but its ``__exit__`` still resets ``msg_id`` to ``''``.
* Each ``msg_id`` change is synced to the frontend, which echoes a
  comm message back; nbclient's ``OutputWidget.set_state`` maps a
  non-empty id to ``register_output_hook`` (``output_hook_stack[id]
  .append``) and an empty one to ``remove_output_hook`` (``.pop()``),
  keeping its OWN copy of the id in ``self.msg_id``.
* So a background thread that runs a widget write (``with out:``,
  ``clear_output``, ``append_stdout``, ``out.outputs = ...``) while the
  init cell still executes resets a wired widget's ``msg_id`` to ``''``
  mid-cell: the echo pops that widget's hook early and nbclient's
  ``self.msg_id`` is now ``''``. When the cell ends and the frontend
  releases its hooks -- the normal end-of-execution step -- the same
  widget's second empty update pops ``output_hook_stack['']``, which
  was never registered: ``IndexError: pop from empty list``. It is a
  timing race, which is why a second load worked.

The fix is a property, not a patch at each call site:

* ``create_dashboard`` opens the init window (``begin_init``) and closes
  it on every exit path (``end_init``, in a ``finally``).
* Every Output the dashboard builds is made by :func:`guarded_output`,
  the only Output factory in ``delfin/dashboard`` (an AST test over the
  package keeps it that way).
* While the window is open, a write from any thread other than the init
  thread cannot touch the msg_id protocol or the trait:
  ``append_stdout`` / ``append_stderr`` / ``append_display_data`` /
  ``clear_output`` / ``outputs =`` are queued and replayed once, in
  order, on the init thread by ``end_init``; ``with widget:`` is
  entered in a per-thread suppressed mode that neither sets ``msg_id``
  nor moves the counter, so the cell's hook stays where it belongs.
  (A ``display`` inside such a suppressed block behaves exactly as it
  does today from a parentless thread: ipywidgets captures nothing
  outside the parent thread -- that is unchanged.)

After the window closes every write runs immediately, exactly as
before -- a thread that lands later is not in the race.

This module never imports ipywidgets at import time: the dashboard
package must stay importable without it.
"""
from __future__ import annotations

import threading
from typing import Callable, List

_lock = threading.Lock()
_pending: List[Callable[[], None]] = []
_in_init = False
_init_thread: int | None = None


# -- the init window --------------------------------------------------------

def begin_init() -> None:
    """Open the init window; the calling thread IS the init thread.

    Called by ``create_dashboard`` at entry. A second call while the
    window is open (an embedded rebuild) keeps the first window: closing
    early would re-open the race the window exists to prevent.
    """
    global _in_init, _init_thread
    with _lock:
        if not _in_init:
            _in_init = True
            _init_thread = threading.get_ident()


def end_init() -> None:
    """Close the window and flush what the threads deferred, in order.

    Called by ``create_dashboard`` on every exit path. Flushing replays
    the queued widget writes on the init thread after the window closed,
    so they take the normal (immediate) path with the cell finished.
    Items queued while flushing are drained too: a thread that raced
    the close is not lost.
    """
    global _in_init, _init_thread
    with _lock:
        _in_init = False
        _init_thread = None
        to_run, _pending[:] = list(_pending), []
    while to_run:
        fn = to_run.pop(0)
        try:
            fn()
        except Exception:  # a deferred widget write may legitimately fail
            pass
        with _lock:
            if _pending:
                to_run.extend(_pending)
                _pending.clear()


def in_init() -> bool:
    with _lock:
        return _in_init


def should_defer() -> bool:
    """Whether the CALLING thread must not touch an Output widget now."""
    with _lock:
        return _in_init and threading.get_ident() != _init_thread


def pending_count() -> int:
    with _lock:
        return len(_pending)


def _defer(fn: Callable[[], None]) -> None:
    with _lock:
        _pending.append(fn)


def _reset_for_tests() -> None:
    global _in_init, _init_thread
    with _lock:
        _in_init = False
        _init_thread = None
        _pending.clear()


# -- the guarded widget ------------------------------------------------------

#: per-thread stack of True/False: was each currently-open ``with`` of a
#: guarded Output suppressed (deferred) or a normal ipywidgets entry?
_modes = threading.local()


def _mode_stack() -> list:
    stack = getattr(_modes, "stack", None)
    if stack is None:
        stack = _modes.stack = []
    return stack


def _has_kernel(widget) -> bool:
    """ipywidgets' own test for 'in a kernel' (its __exit__ suppresses
    exceptions only when one is present)."""
    try:
        from IPython.core.interactiveshell import get_ipython
        ip = get_ipython()
        if ip and getattr(ip, "kernel", None) is not None:
            return True
    except Exception:
        pass
    comm = getattr(widget, "comm", None)
    if comm is not None and getattr(comm, "kernel", None) is not None:
        return getattr(comm.kernel, "send_response", None) is not None
    return False


_guarded_cls = None


def _guarded_class():
    """Build (once) the guarded Output subclass of the installed
    ipywidgets Output. Imported lazily: dashboard stays importable
    without ipywidgets."""
    global _guarded_cls
    if _guarded_cls is not None:
        return _guarded_cls
    import ipywidgets as widgets

    class GuardedOutput(widgets.Output):
        # -- context manager: a deferred thread's entry never touches
        #    the msg_id trait or the shared counter.
        def __enter__(self):
            if should_defer():
                _mode_stack().append(True)
                return self
            _mode_stack().append(False)
            return super().__enter__()

        def __exit__(self, etype, evalue, tb):
            stack = _mode_stack()
            suppressed = stack.pop() if stack else False
            if suppressed:
                if etype is not None:
                    return None
                return True if _has_kernel(self) else None
            return super().__exit__(etype, evalue, tb)

        # -- direct writes: queued, replayed in order by end_init.
        # The deferred path calls the base method directly (``super()``
        # with no arguments does not work inside a lambda), so a future
        # subclass between here and ipywidgets must extend this list --
        # the coverage test below is the reason this stays honest.
        def append_stdout(self, text):
            if should_defer():
                _defer(lambda: widgets.Output.append_stdout(self, text))
                return
            super().append_stdout(text)

        def append_stderr(self, text):
            if should_defer():
                _defer(lambda: widgets.Output.append_stderr(self, text))
                return
            super().append_stderr(text)

        def append_display_data(self, display_object):
            if should_defer():
                _defer(lambda: widgets.Output.append_display_data(
                    self, display_object))
                return
            super().append_display_data(display_object)

        def clear_output(self, *pargs, **kwargs):
            if should_defer():
                _defer(lambda: widgets.Output.clear_output(
                    self, *pargs, **kwargs))
                return
            super().clear_output(*pargs, **kwargs)

        def __setattr__(self, name, value):
            # ``out.outputs = ...`` is the third way an Output is
            # written (and the one used to CLEAR it without a kernel).
            # The trait assignment must not race the init cell's own
            # writes either -- it syncs state to the frontend too.
            if name == "outputs" and should_defer():
                _defer(lambda: _assign(self, name, value))
                return
            super().__setattr__(name, value)

    _guarded_cls = GuardedOutput
    return GuardedOutput


def _assign(widget, name, value):
    """Replay a deferred trait assignment on the base class."""
    import ipywidgets as widgets
    widgets.Output.__setattr__(widget, name, value)


def guarded_output(**kwargs):
    """The dashboard's Output factory: an ipywidgets Output that honours
    the init window. Keyword arguments pass through unchanged.

    Every Output built in ``delfin/dashboard`` goes through here (an
    AST test over the package enforces it), so the guarantee holds for
    every thread path without any call site knowing about the guard.
    """
    return _guarded_class()(**kwargs)


def is_guarded(widget) -> bool:
    """Whether ``widget`` is one of the guarded Outputs (False when the
    guarded class was never built -- ipywidgets absent)."""
    cls = _guarded_cls
    return cls is not None and isinstance(widget, cls)
