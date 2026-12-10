"""The in-process backend: an agent turn inside this process.

Two engines, one door. ``backend="real"`` builds ``engine.AgentEngine`` --
the object ``delfin-agent chat`` drives, with its own client and its own tool
loop. ``backend="fake"`` builds ``service.fake_engine.FakeEngine``, the
scripted stand-in the TUI is built and tested against, which needs no key and
touches no network.

The product's turn driver is ``repl.run_turn``; it is reused verbatim rather
than reimplemented, so the tool callbacks, the token accounting, the stop
reasons and the text sanitiser are all its work and cannot drift from the
terminal's.

Three facts shape everything below.

**The turn runs on its own thread.** Approval questions come from
``terminal_confirm.TerminalConfirmBroker``, whose ``_wait`` blocks with no
timeout by default -- which is what ``ProtocolBroker`` passes. Running the
turn on the caller's thread would deadlock the moment a ``permission.asked``
fires, because the caller holds the very thread the answer must come from.

**A synchronous ``run()`` has nobody to ask.** So it DECLINES a question it
cannot answer instead of waiting for one: the gate refuses that tool, the
turn carries on, and the refusal is on ``Result.denials``. That is the
product's own rule for a run nobody watches, and it fails closed -- a
question is never answered "yes" on the user's behalf.

**The fake engine announces tool calls; it does not perform them.** A real
engine's client executes its own tools. The scripted one only says what it
would have called, so on that backend the SDK performs the *local* tools
through the product's single tool entry, ``_DocToolExecutor.execute`` -- the
same entry ``boundaries.explain`` explains a refusal with, so the sandbox,
the deny list and the protected globs all still apply. Tools that reach the
network are deliberately not performed: this backend promises none.
"""

from __future__ import annotations

import json
import queue
import threading
import time
from pathlib import Path
from typing import Any, Callable, Iterator

from .events import Event, Result, SDKError

#: Tools the fake backend performs. An allow-list on purpose: these are
#: local and gated. A tool added to the product tomorrow is announced and
#: not performed here until someone decides it is local, which is the safe
#: direction for a backend that promises no network.
_LOCAL_TOOLS: frozenset[str] = frozenset(
    {"write_file", "edit_file", "multi_edit", "read_file", "list_files",
     "grep_file"}
)

#: How long a consumer waits for the next event before looking again at the
#: turn's state. Not a turn timeout: a turn that is thinking is legitimately
#: quiet, and this only lets the loop notice a finished or failed worker.
_POLL_S = 0.1

#: Closed onto a turn's queue once its worker has returned.
_END = object()


class _Turn:
    """One turn in flight: its thread, its event queue, its outcome."""

    def __init__(self, driver: "_Driver", prompt: str, *,
                 answerable: bool) -> None:
        self.driver = driver
        self.prompt = prompt
        self.answerable = answerable
        self.events: "queue.Queue[Any]" = queue.Queue()
        self.result: Result | None = None
        self.error = ""
        self.finished = threading.Event()
        self._thread = threading.Thread(
            target=self._work, name="sdk-turn", daemon=True)

    def start(self) -> None:
        self._thread.start()

    def _work(self) -> None:
        try:
            self.result = self.driver.run_turn(
                self.prompt, self.events.put, answerable=self.answerable)
        except BaseException as exc:                  # noqa: BLE001
            self.error = str(exc) or type(exc).__name__
        finally:
            self.finished.set()
            self.events.put(_END)

    def drain(self, timeout_s: float | None = None) -> Iterator[Event]:
        """The turn's events, in order, until it ends.

        A failed turn yields what it produced and then raises, so a caller
        that iterates to the end can never read a broken turn as complete.
        """
        deadline = (time.monotonic() + float(timeout_s)) if timeout_s else None
        while True:
            wait = _POLL_S
            if deadline is not None:
                left = deadline - time.monotonic()
                if left <= 0:
                    self.driver.stop()
                    raise SDKError(
                        f"the turn did not finish within {timeout_s} s")
                wait = min(wait, left)
            try:
                item = self.events.get(timeout=wait)
            except queue.Empty:
                if self.finished.is_set() and self.events.empty():
                    item = _END
                else:
                    continue
            if item is _END:
                break
            yield item
        self.finished.wait(timeout_s)
        if self.error:
            raise SDKError(f"the turn failed: {self.error}")


class _Driver:
    """The engine, plus what a program needs to drive and answer it."""

    def __init__(self, *, workspace: Path, engine: Any) -> None:
        self.workspace = workspace
        self.engine = engine
        self.broker: Any = None          # the running turn's broker, if any

    # -- the turn ----------------------------------------------------------
    def run_turn(self, prompt: str, push: Callable[[Any], None], *,
                 answerable: bool) -> Result:
        from .. import repl

        def emit(type_: str, **fields: Any) -> None:
            push(Event(type=type_, data=fields))

        # A broker PER TURN: it holds that turn's open questions, and its
        # emit closes over that turn's queue. One long-lived broker would
        # have to learn where the current turn's events go.
        self.broker = _broker(self.engine, emit) \
            if answerable and getattr(self.engine, "kit_permissions", None) \
            else None
        self._bind(answerable)
        transcript = self._transcript(emit)
        before = self._usage()
        try:
            turn = repl.run_turn(self.engine, prompt,
                                 sink=self._sink(transcript))
        finally:
            self._bind(False)
            self.broker = None
        after = self._usage()
        return Result(
            text=turn.text,
            tool_calls=list(turn.tool_calls),
            denials=list(getattr(turn, "denials", []) or []),
            usage={"input_tokens": max(0, after[0] - before[0]),
                   "output_tokens": max(0, after[1] - before[1]),
                   "cost_usd": round(max(0.0, after[2] - before[2]), 6)},
            session_id=str(getattr(self.engine, "session_id", "") or ""),
            error=str(getattr(turn, "error", "") or ""),
        )

    # -- approvals ---------------------------------------------------------
    def approve(self, request_id: str, choice: str) -> bool:
        """Answer an open ``permission.asked``; False if it ended meanwhile.

        ``choice`` is a key the request offered -- the protocol's own
        ``options`` on the event list them (``y``, ``n``, ``a``, ``s``,
        ``c``, ``d``) -- which is exactly what ``ProtocolBroker.answer``
        takes. An id that is not open, or a key that was not offered,
        raises: a key never shown must not mean "yes". That holds whether or
        not a turn is running -- a program answering a request it never saw
        has a bug, and "no broker yet" is not an excuse to report success.
        """
        from ..service.approvals import UnknownRequest

        if self.broker is None:
            raise SDKError(f"no open request {request_id!r}: no turn is "
                           f"waiting for an answer")
        from ..service.approvals import InvalidAnswer

        try:
            landed, _message = self.broker.answer(request_id, choice=choice)
        except (UnknownRequest, InvalidAnswer) as exc:
            raise SDKError(str(exc)) from exc
        return bool(landed)

    def stop(self) -> None:
        """Ask the engine to end the running turn (a timeout's doing)."""
        stop = getattr(self.engine, "request_stop", None)
        if callable(stop):
            try:
                stop()
            except Exception:                        # noqa: BLE001
                pass

    # -- wiring ------------------------------------------------------------
    def _bind(self, answerable: bool) -> None:
        """Point the engine's three approval channels at the right answer.

        ``answerable``: the caller can answer, so every question becomes a
        ``permission.asked`` event with an id ``approve()`` takes.

        Otherwise the channels are cleared, which is the product's own way
        of saying nobody can be asked -- ``cli._run_once`` and the benchmark
        leave them unbound for exactly this reason. The gate then answers
        inside its rules instead of waiting for a person: read-only commands
        pass, a write inside the workspace passes, anything needing an
        approval is refused and lands on ``Result.denials``. Deliberately
        NOT a callback that refuses: that would answer a question the
        caller was never shown, and the product reserves the unbound state
        for "unattended" so the two stay distinguishable.
        """
        perms = getattr(self.engine, "kit_permissions", None)
        bind = getattr(self.engine, "set_kit_confirm_callback", None)
        if perms is None or not callable(bind):
            return
        if answerable and self.broker is not None:
            if not bind(self.broker.callback):
                raise SDKError(
                    f"the {getattr(self.engine, 'provider', '')!r} backend "
                    f"carries no approval channel, so this turn cannot ask; "
                    f"pass unattended=True")
            perms.ask_user_callback = self.broker.ask_user
            perms.plan_approval_callback = self.broker.approve_plan
            return
        bind(None)
        perms.ask_user_callback = None
        perms.plan_approval_callback = None

    def _transcript(self, emit: Callable[..., None]) -> Any:
        """The worker's own transcript: RenderItem in, protocol events out.

        Reused so the events a program sees are the events a window sees --
        same grouping, same part ids, same closing.
        """
        from ..service.transcript import ProtocolTranscript

        transcript = ProtocolTranscript(emit)
        transcript.begin_turn(str(getattr(self.engine, "session_id", "")
                                  or "sdk"))
        return transcript

    def _sink(self, transcript: Any) -> Callable[[Any], None]:
        def sink(item: Any) -> None:
            if getattr(item, "kind", "") == "tool_use":
                self._perform(item)
            transcript.render(item)

        return sink

    # -- performing the fake backend's announced calls ---------------------
    def _perform(self, item: Any) -> None:
        name = str(getattr(item, "name", "") or "")
        if name not in _LOCAL_TOOLS:
            return
        try:
            args = json.loads(getattr(item, "text", "") or "{}")
        except ValueError:
            return
        if not isinstance(args, dict):
            return
        if getattr(self.engine, "provider", "") != "fake":
            # A real engine's client performs its own tools; only the
            # scripted one needs us to carry out what it announced.
            return
        try:
            self._gate()(name, args)
        except Exception:                            # noqa: BLE001
            # A refusal is the gate working. What it said is on the result
            # row the transcript already emitted; a scripted turn must not
            # die because one write was refused.
            return

    def _gate(self) -> Callable[[str, dict], Any]:
        """The product's tool entry, bound to a permissions object.

        The permissions object is the SDK's own, built for this workspace,
        so the sandbox, the deny list and the protected globs are the
        product's, in the permission mode the caller chose. No confirm
        callback on purpose: the scripted turn already asked through the
        ENGINE's confirm callback before it announced the call, so a second
        question here would put the same decision twice.
        """
        from ..api_client import KitToolPermissions, _DocToolExecutor

        # The mode the caller chose, read from the engine each time it is
        # built: a fixed "acceptEdits" let a plan-mode agent write files.
        perms = KitToolPermissions(
            workspace=self.workspace, confirm_callback=None,
            mode=str(getattr(getattr(self.engine, "kit_permissions", None),
                             "mode", "") or "default"))
        executor = _DocToolExecutor()

        def execute(name: str, args: dict) -> Any:
            return executor.execute(name, args, permissions=perms)

        return execute

    def _usage(self) -> tuple[int, int, float]:
        try:
            status = self.engine.get_status()
        except Exception:                            # noqa: BLE001
            return (0, 0, 0.0)
        return (int(status.get("input_tokens") or 0),
                int(status.get("output_tokens") or 0),
                float(status.get("cost_usd") or 0.0))


def build_driver(*, workspace: Path, backend: str, model: str, provider: str,
                 mode: str, permission_mode: str, effort: str,
                 add_dirs: tuple[str, ...],
                 read_dirs: tuple[str, ...]) -> _Driver:
    """The engine for this configuration.

    The approval broker is built per turn (``_Driver.run_turn``), because a
    broker holds one turn's open questions.
    """
    return _Driver(workspace=workspace, engine=_make_engine(
        workspace=workspace, backend=backend, model=model, provider=provider,
        mode=mode, permission_mode=permission_mode, effort=effort,
        add_dirs=add_dirs, read_dirs=read_dirs))


def _broker(engine: Any, emit: Callable[..., None]) -> Any:
    """A protocol broker whose questions are events with ids."""
    from ..service.approvals import ProtocolBroker

    key = str(getattr(engine, "session_id", "") or "")
    return ProtocolBroker(emit, session_id=key, session_key=key)


def _resolve_provider(provider: str, model: str) -> str:
    """The CLI's own provider resolution (flag, settings file, model id)."""
    import argparse

    from .. import cli

    return cli._resolve_provider(
        argparse.Namespace(provider=provider, model=model,
                           settings_defaults=True)) or "kit"


def _make_engine(*, workspace: Path, backend: str, model: str, provider: str,
                 mode: str, permission_mode: str, effort: str,
                 add_dirs: tuple[str, ...], read_dirs: tuple[str, ...]) -> Any:
    if backend == "fake":
        from ..service.fake_engine import FakeEngine

        engine = FakeEngine(str(workspace), mode=mode)
        if permission_mode:
            engine.set_kit_permission_mode(permission_mode)
        return engine
    if backend != "real":
        raise SDKError(f"unknown backend {backend!r}: 'real' or 'fake'")

    from ..engine import AgentEngine

    return AgentEngine(
        repo_dir=workspace,
        backend="api",
        provider=_resolve_provider(provider, model),
        model=model,
        mode=mode,
        permission_mode=permission_mode,
        effort=effort,
        extra_dirs=list(add_dirs) or None,
        read_only_dirs=list(read_dirs) or None,
    )


class InProcess:
    """The in-process half of ``Agent``: it owns the engine."""

    def __init__(self, *, workspace: Path, options: dict[str, Any]) -> None:
        self.workspace = workspace
        self.options = options
        self._driver: _Driver | None = None

    @property
    def driver(self) -> _Driver:
        if self._driver is None:
            self._driver = build_driver(workspace=self.workspace,
                                        **self.options)
        return self._driver

    @property
    def session_id(self) -> str:
        return str(getattr(self._driver.engine if self._driver else None,
                           "session_id", "") or "")

    def stream(self, prompt: str, *, unattended: bool = False,
               timeout_s: float | None = None) -> Iterator[Event]:
        """A turn's protocol events, with the caller able to answer.

        The turn runs on its own thread, so a ``permission.asked`` reaches
        the caller and ``approve()`` can land while the turn waits on it.
        """
        turn = _Turn(self.driver, prompt, answerable=not unattended)
        turn.start()
        try:
            yield from turn.drain(timeout_s)
        finally:
            # A consumer that walked away must not leave the turn blocking
            # on a question forever: ask it to stop.
            if not turn.finished.is_set():
                self.driver.stop()

    def run(self, prompt: str, *, unattended: bool = False,
            timeout_s: float | None = None) -> Result:
        """One whole turn, answered by nobody: questions are declined.

        Synchronous by definition, so there is no moment at which the
        caller could answer -- use ``stream()`` for a turn that may ask.
        A declined question is a refusal on the turn, never a silent yes.
        """
        turn = _Turn(self.driver, prompt, answerable=False)
        turn.start()
        for _event in turn.drain(timeout_s):
            pass
        if turn.result is None:                      # drained cleanly, no result
            raise SDKError("the turn produced no result")
        return turn.result

    def approve(self, request_id: str, choice: str) -> bool:
        """Answer an open ``permission.asked``; the broker decides.

        An id that is not open raises rather than answering ``False``: a
        program that answers a request it never saw has a bug, and reporting
        it as "not open" would hide it. ``False`` means only that the request
        ended some other way while this answer was on its way.
        """
        return self.driver.approve(request_id, choice)

    def may_act(self) -> bool:
        """Always True: an in-process engine answers to its own caller.

        The service's watch-only verdict exists because a socket cannot tell
        a person's window from a process an agent started. A program that
        built its own engine has no such boundary to be refused at.
        """
        return True
