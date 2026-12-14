"""The line-to-command flow: what a typed line means, and the dialog it raises.

Out of ``repl.py`` unchanged. The path a line takes from the composer to the
model is one thread of control -- dispatch a builtin, a user command, a skill
or a subagent command first, and only then hand the text to the model -- and
the approval dialog it raises on the way (a gated tool's question, rendered
above the prompt and answered with a keystroke) is the same thread waiting.
They were 696 lines inside a 3735-line ``TerminalAgent`` and are a unit:

* :meth:`TerminalAgentDialog._handle_line` -- the dispatch order, which is the
  dashboard's too (``/deploy`` has to mean the same thing on both surfaces);
* the command context (``_ctx``) and the auto-mode controller behind it;
* the ``!cmd`` escape and the ``#note`` remember, the two line prefixes;
* the dialog itself: ``_answer``/``_answer_request`` render one request and
  read the answer, ``_read_key``/``_read_answer`` read it, ``_allow`` and
  ``_refuse`` decide what an unanswered one becomes.

``TerminalAgent`` subclasses this module's mixin, so every method is the same
function object it was and every ``self.`` call across the boundary -- the
pump asking ``_answer``, the dialog asking ``_clear_bottom`` -- resolves
through the MRO exactly as before.

**Nothing here imports ``repl`` at import time.** The direction is
``repl -> repl_dialog``, which is what :mod:`delfin.agent.import_map` ratchets;
an import-time back-import would be the cycle the split exists to avoid. One
name IS read back through ``repl``, and only inside a function: ``_handle_line``
resolves ``_is_a_note`` as ``repl``'s global at CALL time (the ``repl_shell``
precedent), because a patch reaches the code that RESOLVES the name.
``_is_a_note`` stays a name of ``delfin.agent.repl`` -- the surface ratchet
pins it there, and its one definition is ``repl_shell``'s -- so a patch on
that name is the patch a moved caller has to honour. Bound to this module's
own import instead, such a patch was applied and never consulted --
measured, not reasoned.
Every other name is imported normally, and ``PUMP_TICK_S`` is DEFINED here
rather than read back: one definition, which ``repl`` imports under its old
name, not a copy that could drift.

Nothing here imports ``delfin/agent/api_client.py`` either: the section needs
the render rules (``repl_render``) and two text rules (``repl_shell``), and
neither pulls the client in.
"""

from __future__ import annotations

import threading
from pathlib import Path

from . import repl_render as rr
from .repl_shell import shell_escape

#: How long the pump waits on its queue before looking at the terminal again.
#: Defined here because ``_off_thread`` -- the one moved method that uses it --
#: joins a worker with it; ``repl`` re-imports it as ``_PUMP_TICK_S``.
PUMP_TICK_S = 0.05


class TerminalAgentDialog:
    """The mixin ``TerminalAgent`` is built from. No state of its own."""

    # -- what a typed line means ------------------------------------------
    def _handle_line(self, line: str) -> str:
        """Returns the text to send to the model, or "" when it was handled.

        Order matters and is the dashboard's: a builtin, then a user
        command, then a skill, then a subagent command, then the model.
        The same `/deploy` has to mean the same thing on both surfaces.
        """
        from . import repl as _repl
        from . import repl_commands as rc

        if line.startswith(rc.SHELL_PREFIX) and len(line) > 1:
            self._shell_out(line[1:].strip())
            return ""
        # Read through `repl` at CALL time, not off this module's import:
        # `_is_a_note` stays a name of `delfin.agent.repl` (the surface
        # ratchet pins it there), and a patch reaches the code that RESOLVES
        # the name. Bound at import here, such a patch would be applied and
        # never consulted -- green, measuring nothing (measured: this exact
        # call read this module's binding and took the real note path under a
        # patch). The proof test is the only patch site in the tree.
        if _repl._is_a_note(line):
            self._remember(line[1:].strip())
            return ""

        result = rc.dispatch(line, self._ctx())
        if not result.handled:
            near = rc.nearest_builtin(line)
            if near:
                # A typo of a command is not a question for the model: it
                # cost a turn and the answer was about the typo.
                head = line.strip().split()[0]
                self.transcript.chrome(self.transcript.theme.yellow(
                    f"unknown command {head} — did you mean {near}? "
                    "Nothing was sent; ↑ brings the line back."))
                return ""
            return rc.expand_at_references(line, self.opts.cwd)
        if result.output:
            for out_line in result.output.splitlines():
                self.transcript.chrome(out_line)
        if result.clear:
            self._start_fresh()
        if result.quit:
            self._quit = True
        if result.title:
            # The title the saves carry (the worker's setTitle sets the same).
            self.session_title = result.title
        return result.prompt

    def _ctx(self):
        from . import repl_commands as rc
        return rc.ReplContext(
            engine=self.engine, workspace=self.opts.cwd,
            session_id=str(getattr(self.engine, "session_id", "") or ""),
            # getattr: an agent built without __init__ (tests) has neither.
            ask=getattr(self, "_read_line", None), say=self._say_chrome,
            auto=self._auto_controller())

    # -- auto mode ---------------------------------------------------------
    def _auto_controller(self):
        """This session's auto_mode.AutoController, made on first use; None
        when it cannot be made. The queue probe is the user-first rule: a
        line waiting in ``queued`` refuses the iteration's next tool call."""
        ctl = self.__dict__.get("_auto")
        if ctl is None:
            try:
                from . import auto_mode
                engine = getattr(self, "engine", None)
                ctl = auto_mode.AutoController(
                    getattr(getattr(self, "opts", None), "cwd", None)
                    or Path.cwd(),
                    session_id=str(getattr(engine, "session_id", "") or ""))
            except Exception:
                return None
            self._auto = ctl
        if not getattr(ctl, "_probe_of", None) is self:
            try:
                ctl.user_waiting = lambda: bool(getattr(self, "queued", None))
                ctl._probe_of = self
            except Exception:
                pass
        return ctl

    def _say_auto(self, ctl) -> None:
        """Print what the controller has to say, as chrome. Never raises."""
        try:
            for note in ctl.pop_notices():
                for line in str(note).splitlines():
                    self.transcript.chrome(self.transcript.theme.dim(
                        "◆ " + line))
        except Exception:
            pass

    def _auto_note_user(self, *, steer: bool = False) -> None:
        ctl = self.__dict__.get("_auto")
        if ctl is None:
            return
        try:
            ctl.note_user_input(getattr(self, "engine", None), steer=steer)
        except Exception:
            pass

    def _auto_after_turn(self, result) -> None:
        """An auto turn ended: judge it; any other turn: note its end."""
        ctl = self.__dict__.get("_auto")
        if ctl is None:
            return
        try:
            if ctl.iteration is not None:
                ctl.finish_iteration(self.engine,
                                     getattr(result, "text", "") or "",
                                     getattr(result, "error", "") or "")
            else:
                ctl.note_turn_end()
        except Exception:
            pass
        self._say_auto(ctl)

    def _auto_wake(self, typed: str, woke: str) -> str:
        """The idle prompt's turn when auto mode is on: the controller's
        next iteration (wrapping a job wake into it), else the plain wake.
        A message from another session's operator is a person: it pauses
        auto mode and is delivered as it always was."""
        import time as _time

        ctl = self.__dict__.get("_auto")
        kind = self.__dict__.pop("_wake_kind", "")
        if ctl is None or not getattr(ctl, "enabled", False):
            return woke
        if woke and kind == "mail":
            self._auto_note_user()
            return woke
        now = _time.monotonic()
        if not woke and now - self.__dict__.get("_auto_last_look", -1e9) \
                < self._WAKE_EVERY_S:
            return ""
        self._auto_last_look = now
        try:
            self._auto_controller()
            prompt = ctl.next_prompt(self.engine, typed=typed,
                                     wake=str(woke or ""),
                                     pause_key=self._presence_key())
        except Exception:
            prompt = ""
        self._say_auto(ctl)
        return prompt or woke

    def _posture_hint(self) -> str:
        """The posture for the hint row, and auto mode's line when it is on."""
        posture = self._posture_now()
        ctl = self.__dict__.get("_auto")
        line = ""
        try:
            line = ctl.status_line() if ctl is not None else ""
        except Exception:
            line = ""
        if not line:
            return posture
        return f"{posture} · {line}" if posture else line

    def _say_chrome(self, text: str) -> None:
        """Print a handler's mid-command text as chrome, line by line."""
        for line in str(text or "").splitlines():
            self.transcript.chrome(line)

    def _start_fresh(self) -> None:
        try:
            self.engine.messages.clear()
        except Exception:
            pass

    def _shell_out(self, command: str) -> None:
        """`!cmd` runs through the AGENT's gate, not around it.

        A shell escape that skipped the deny-list and the approval prompt
        would be a way to do from the agent's prompt exactly what the
        agent may not do, which is worse than not having the affordance.
        The output joins the session, so the model can see what happened.
        """
        if not command:
            return
        # One implementation for both surfaces (shell_escape); the terminal
        # only adds its off-thread run and its colours.
        executor = getattr(self.engine, "run_gated_bash", None)
        if not callable(executor):
            self.transcript.chrome(self.transcript.theme.dim(
                shell_escape(self.engine, command)[0]))
            return
        out = self._off_thread(lambda: executor(command))
        if isinstance(out, Exception):
            self.transcript.chrome(
                self.transcript.theme.red(f"[error] {out}"))
            return
        for line in self._shell_lines(out):
            self.transcript.chrome("  " + line)

    @staticmethod
    def _shell_lines(out) -> list[str]:
        """What the user asked to see, not the envelope it arrived in.

        The tool returns a JSON result because that is what a MODEL needs;
        a person typing `!git status` wants the output of git status.
        """
        import json

        text = str(out or "")
        try:
            payload = json.loads(text)
        except (TypeError, ValueError):
            payload = None
        if isinstance(payload, dict):
            if payload.get("error"):
                return [f"refused: {payload['error']}"]
            parts = [str(payload.get("stdout", "") or ""),
                     str(payload.get("stderr", "") or "")]
            text = "\n".join(p for p in parts if p.strip())
            code = payload.get("exit_code")
            if code not in (0, None):
                text += f"\n(exit {code})"
        lines = rr.strip_control(text).splitlines()
        if len(lines) > 200:
            lines = lines[:200] + [f"… {len(lines) - 200} more lines"]
        return lines

    def _off_thread(self, work):
        """Run something that can hit the gate, and stay able to answer it.

        Anything routed through the permission gate may ask for approval,
        and the broker parks that question for THE MAIN THREAD to answer.
        Calling such work directly from the main thread is therefore a
        deadlock: the asker waits for the answerer, which is itself. So it
        runs on a worker while this thread keeps answering — the same
        arrangement a turn already uses, for the same reason.
        """
        box: list = []

        def _run():
            try:
                box.append(work())
            except Exception as exc:      # noqa: BLE001
                box.append(exc)

        worker = threading.Thread(target=_run, name="agent-gated", daemon=True)
        worker.start()
        while worker.is_alive() or not box:
            if self.broker is not None:
                pending = self.broker.take()
                if pending is not None:
                    # Entered for the prompt and released again as soon as
                    # it is answered: the span that needs cbreak is the
                    # keystroke, not the command that raised it.
                    raw = self._raw_for_prompt()
                    try:
                        self._answer(pending, raw)
                    finally:
                        self._release_prompt_raw(raw)
                    continue
            worker.join(timeout=PUMP_TICK_S)
            if not worker.is_alive():
                break
        return box[0] if box else None

    def _raw_for_prompt(self):
        """A keystroke reader for a prompt raised outside a turn.

        Entered here, released by ``_release_prompt_raw``, and the pairing
        is load-bearing twice: a reader that is never left holds the
        terminal in cbreak with echo off, so the next idle ``input()``
        shows nothing of what is typed — and every ``RawMode.__enter__``
        registers an atexit hook that only ``restore`` takes back, so an
        unreleased one leaves a hook behind per approval.
        """
        from . import repl_keys as rk
        raw = rk.RawMode(self._stdin)
        return raw.__enter__()

    @staticmethod
    def _release_prompt_raw(raw) -> None:
        """Give the terminal back, whatever the reader turned out to be."""
        restore = getattr(raw, "restore", None)
        if callable(restore):
            try:
                restore()
            except Exception:
                pass

    def _remember(self, text: str) -> None:
        """`#note` writes a memory, marked as the user's own."""
        if not text:
            return
        try:
            from . import memory_store
            # The names the store actually takes. It was called with
            # kind=/workspace=/author= and raised on every single note,
            # so "#" had never once worked on this path -- the error
            # about remembering was the only thing it ever produced.
            memory_store.save_typed_memory(
                text=text, memory_type="user", repo_root=self.opts.cwd,
                scope="project", source=memory_store.SOURCE_USER)
            self.transcript.chrome(self.transcript.theme.dim("remembered"))
        except Exception as exc:
            self.transcript.chrome(
                self.transcript.theme.red(f"could not remember: {exc}"))

    # -- approvals --------------------------------------------------------
    def _answer(self, req, raw) -> None:
        """Answer one request -- or refuse it, when the terminal leaves.

        A request taken off the queue is out of reach of ``abort_all``, so
        a session leaving from inside the dialog refuses it here. Left
        alone, the asking thread would wait out the request's expiry.
        """
        from . import repl_keys as rk

        try:
            self._answer_request(req, raw)
        except rk.TerminalLeft:
            try:
                if self.broker is not None:
                    self.broker.resolve(req, self._refuse(req))
            except Exception:
                pass
            raise

    def _answer_request(self, req, raw) -> None:
        """Render one request and read the answer. Main thread only.

        The worker is blocked inside the gate waiting on this, which is
        what makes reading from stdin here safe: nothing else can be
        writing to the terminal, and nothing else is reading from it.
        """
        from . import terminal_confirm as tc

        self._clear_bottom()
        # The status row is down while a dialog waits, so the dialog says
        # what the turn is doing: nothing, until this is answered.
        self.transcript.chrome(self.transcript.theme.dim(
            "⏸ waiting for your "
            + ("answer" if req.kind == tc.ASK else "approval")
            + " — the turn is paused until you answer"))
        if req.kind == tc.ASK:
            self._answer_question(req, raw)
            return

        suggestion = (self.broker.suggest_pattern(req.command)
                      if req.is_shell and req.command else "")
        options = tc.options_for(req, suggestion=suggestion)
        self.transcript.chrome(tc.render_request(
            req, theme=self.transcript.theme, width=self.transcript.width,
            options=options))

        allowed = {o.key for o in options}
        # What cannot be undone has a default, and it is no: Enter refuses.
        # Everywhere else Enter stays unclaimed (_read_key): a default yes
        # would turn approval into a rhythm.
        enter_refuses = req.kind == tc.CONFIRM and req.is_irreversible
        if enter_refuses:
            allowed |= {"\r", "\n"}
        while True:
            # Answered from outside (approvals approve/deny) while the
            # dialog was waiting: it is OVER. Reading on would take the
            # keys of the next prompt line -- a typed command acted as
            # [a] abort of a question long since answered, and the turn
            # it belonged to never ran. Check before every key: the
            # answer can land in the middle of the loop too.
            if getattr(req, "resolved", False):
                self._say_ended_elsewhere(req)
                return
            key = self._read_key(raw, allowed | {"\x1b"},
                                 stop=lambda: getattr(req, "resolved", False))
            if not key:
                continue                # answered while waiting: see above
            if key in ("\x1b", "n") or (enter_refuses and key in ("\r", "\n")):
                if self._apply(req, self._refuse(req)):
                    self.transcript.chrome(
                        self.transcript.theme.dim("  refused"))
                return
            if key == "?":
                self.transcript.chrome(tc.render_help(req, options))
                continue
            if key == "a":
                # This one first, the rest after: abort_all resolves
                # everything still queued, so asking it first would make
                # the answer to THIS request late by construction and the
                # line below would report an expiry that never happened.
                landed = self._apply(req, self._refuse(req))
                denied = self.broker.abort_all()
                self._stop_engine()
                extra = (f" and {len(denied)} other request(s) in flight"
                         if denied else "")
                head = ("! aborted — this was refused" if landed
                        else "! aborted")
                self.transcript.chrome(self.transcript.theme.yellow(
                    f"{head}{extra}, and the turn is ending"))
                return
            if key == "y":
                self._apply(req, self._allow(req))
                return
            if key == "c":
                if self._change_command(req, raw):
                    return
                continue
            if key == "d" and req.kind == tc.PLAN:
                if self._apply(req, {"approved": True, "new_mode": "default"}):
                    self.transcript.chrome(self.transcript.theme.cyan(
                        "approval → default"))
                return
            if key == "e" and req.kind == tc.PLAN:
                if self._apply(req,
                               {"approved": True, "new_mode": "acceptEdits"}):
                    self.transcript.chrome(self.transcript.theme.cyan(
                        "approval → acceptEdits"))
                return
            if key == "e":
                # The mode switch is a posture for the session, so it is
                # reported on its own terms — it happens whether or not the
                # answer to this request still had somewhere to land.
                ok, msg = self.broker.accept_edits()
                self.transcript.chrome(self.transcript.theme.cyan(f"  {msg}"))
                self._apply(req, self._allow(req))
                return
            if key == "R":
                ok, msg = self.broker.persist_read(tc.read_dir_for(req))
                self.transcript.chrome(
                    self.transcript.theme.cyan(f"  {msg}") if ok
                    else self.transcript.theme.red(f"  {msg}"))
                self._apply(req, self._allow(req))
                return
            if key == "s":
                ok, msg = self.broker.allow_for_session(
                    tc.session_pattern(req, suggestion))
                self.transcript.chrome(
                    self.transcript.theme.cyan(f"  {msg}") if ok
                    else self.transcript.theme.red(f"  {msg}"))
                self._apply(req, self._allow(req))
                return
            if key in ("A", "k"):
                pattern = (self.broker.exact_pattern(req.command) if key == "A"
                           else suggestion)
                if self._confirm_persist(pattern, raw):
                    ok, msg = self.broker.persist(pattern)
                    self.transcript.chrome(
                        self.transcript.theme.cyan(f"  {msg}") if ok
                        else self.transcript.theme.red(f"  {msg}"))
                self._apply(req, self._allow(req))
                return
            # Unreachable in practice: _read_key only ever returns a key
            # from `allowed`. Kept as a hard stop rather than a fallthrough
            # so a future key added to the menu and not to this chain
            # cannot silently mean "yes".
            self.transcript.chrome(self.transcript.theme.dim(
                "  that key does nothing here"))

    def _change_command(self, req, raw) -> bool:
        """Key c: the command, editable on one line; enter runs that
        version once instead (``TerminalConfirmBroker.change``), esc on an
        empty line goes back to the options. True when answered. A
        command holding a secret starts from an empty line
        (``terminal_confirm.editable_command``)."""
        from . import terminal_confirm as tc

        if raw is None or not getattr(raw, "active", False):
            self.transcript.chrome(self.transcript.theme.dim(
                "  changing a command needs the terminal's keys"))
            return False
        self.transcript.chrome(self.transcript.theme.dim(
            "  change the command, enter runs your version once "
            "(esc clears, esc again goes back):"))
        while True:
            got = self._read_answer(raw, set(), initial=tc.editable_command(req),
                                    stop=lambda: getattr(req, "resolved", False))
            if not isinstance(got, tuple):
                if getattr(req, "resolved", False):
                    self._say_ended_elsewhere(req)
                    return True
                return False            # esc on an empty line: the options
            try:
                landed = self.broker.change(req, got[1])
            except ValueError as exc:
                self.transcript.chrome(self.transcript.theme.yellow(f"  {exc}"))
                continue
            if landed:
                self.transcript.chrome(self.transcript.theme.cyan(
                    "  changed — your command runs once, exactly as typed"))
            else:
                self._say_ended_elsewhere(req)
            return True

    def _say_ended_elsewhere(self, req) -> None:
        """Close a dialog whose question something else already ended.

        An expiry resolves the request too, and it is not an answer from
        anywhere: say which of the two ended it. Nothing is applied -- the
        request is resolved, and a second answer would only be discarded
        and reported as late.
        """
        self._clear_bottom()
        if getattr(req, "expired", False):
            self.transcript.chrome(self.transcript.theme.yellow(
                "  too late — that request expired and was refused "
                "without you"))
        else:
            self.transcript.chrome(self.transcript.theme.dim(
                "  answered elsewhere"))

    def _apply(self, req, decision) -> bool:
        """Hand the answer to the broker, and say when it arrived too late.

        ``resolve`` discards an answer to a request that had already
        expired or been aborted — the gate was told "no" on the user's
        behalf and the model has moved on. Printing "refused" or
        "approval → default" regardless puts an effect on the screen that
        nothing applied, so every line that describes an answer is printed
        only when this returned True.
        """
        if self.broker.resolve(req, decision):
            return True
        self.transcript.chrome(self.transcript.theme.yellow(
            "  too late — that request had already expired and was refused "
            "without you, so this key changed nothing"))
        return False

    def _confirm_persist(self, pattern: str, raw) -> bool:
        """A second keystroke, against the consequence spelled out.

        Both facts surprise people, so both are on screen: it is GLOBAL
        (the merge rule takes allow-patterns from the user file only, and
        ignores a repository's) and it is PERMANENT.
        """
        if not pattern:
            return False
        self.transcript.chrome(
            f"  persist  {pattern}\n"
            "  Every future command matching it runs without asking — in "
            "this project and every other, in this session and every "
            "future one.")
        self.transcript.chrome("  [y] persist   [any other key] just this once")
        return self._read_key(raw, {"y", "n", "\x1b"}) == "y"

    def _answer_question(self, req, raw) -> None:
        """ask_user_question: a number key picks, a typed line answers.

        A digit on an empty line picks that option; any other printable
        key starts a free-text answer, sent with Enter
        (``approval_answers.typed_answer``: an option when the line names
        one, free text otherwise). Esc on an empty line skips the
        question; on a typed line it clears the line.
        """
        from .approval_answers import option_labels, typed_answer
        payload = req.payload or {}
        question = str(payload.get("question", "") or "(no question given)")
        # Labels, never str(dict): the options arrive normalised as
        # {label, description}, and their repr was shown AND returned.
        options = option_labels(payload.get("options"))[:9]
        self.transcript.chrome(self.transcript.theme.bold(f"? {question}"))
        for i, opt in enumerate(options, 1):
            self.transcript.chrome(f"  {i}. {rr.strip_control(opt)}")
        from . import terminal_confirm as tc
        outside = tc.outside_answer_line(getattr(req, "published", None),
                                         choice=True)
        if outside and options:
            self.transcript.chrome(self.transcript.theme.dim("  " + outside))
        if not options:
            self._apply(req, {"answers": []})
            return
        from .approval_answers import answer_hint
        self.transcript.chrome(self.transcript.theme.dim(
            "  " + answer_hint(len(options), bool(payload.get("multiSelect")))
            + " Enter sends, Esc skips."))
        allowed = {str(i) for i in range(1, len(options) + 1)} | {"\x1b"}
        while True:
            # Same as _answer_request: an answer from outside ends the
            # dialog, and later keys belong to the prompt that follows.
            if getattr(req, "resolved", False):
                self._say_ended_elsewhere(req)
                return
            key = self._read_answer(raw, allowed,
                                    stop=lambda: getattr(req, "resolved", False))
            if not key:
                continue                # answered while waiting
            if isinstance(key, tuple):  # ("text", line)
                from .approval_answers import range_problem
                problem = range_problem(key[1], payload)
                if problem:
                    self.transcript.chrome(self.transcript.theme.yellow("  " + problem))
                    continue
                if self._apply(req, typed_answer(key[1], payload)):
                    self.transcript.chrome(
                        f"  → {rr.strip_control(key[1])}")
                return
            if key == "\x1b":
                self._apply(req, {"answers": []})
                return
            self._apply(req, {"answers": [options[int(key) - 1]]})
            return

    def _read_answer(self, raw, allowed: set[str], *, stop=None,
                     initial: str = ""):
        """One choice key, or a typed line, for a choice question.

        Returns a key from ``allowed`` (a digit picks, Esc skips), a
        ``("text", line)`` tuple for a line ended with Enter, or "" when
        ``stop`` ended the wait. Digits only pick on an empty line; once
        typing has started they belong to the text. Without a terminal it
        is ``_read_key``: an unanswerable question is skipped, never
        answered with invented text.
        """
        from . import repl_keys as rk

        if raw is None or not getattr(raw, "active", False):
            return self._read_key(raw, allowed, stop=stop)
        line = initial
        if line:
            self._echo_answer(line)
        while True:
            if stop is not None and stop():
                return ""
            chunk = raw.read_ready(0.1)
            if not chunk:
                continue
            if chunk[0] == "\x1b":
                if not line:
                    return "\x1b"
                line = ""                # Esc / an arrow clears the line
                self._echo_answer(line)
                continue
            for ch in chunk:
                if ch == "\x04":
                    raise rk.TerminalLeft("ctrl+d", 0)
                if ch in ("\r", "\n"):
                    if line.strip():
                        self._echo_answer("", done=True)
                        return ("text", line.strip())
                    continue
                if ch in ("\x7f", "\x08"):
                    line = line[:-1]
                    continue
                if not line and ch in allowed:
                    return ch
                if ch.isprintable():
                    line += ch
            self._echo_answer(line)

    def _echo_answer(self, line: str, *, done: bool = False) -> None:
        """Show the answer being typed on one redrawn row (terminals only)."""
        if not self._can_redraw():
            return
        try:
            row = "" if done else "  > " + rr.strip_control(line)
            self.err.write("\r\x1b[2K" + row[: max(10, self.transcript.width - 1)])
            self.err.flush()
        except Exception:
            pass

    def _read_key(self, raw, allowed: set[str], *, stop=None) -> str:
        """One keystroke, from the reader the key layer already owns.

        ``stop`` is asked between the 0.1 s reads; when it says the
        question is over, the wait ends with "" and no key is taken. The
        dialog checked for an outside answer only BEFORE it started to
        wait, so an answer that landed during the wait -- the usual case,
        a supervisor answers a dialog that is already on screen -- left
        it reading on: the session never got back to its prompt, mail
        waiting there was never delivered, and the next key typed into
        the pane went to a question long since answered.
        """
        from . import repl_keys as rk

        if raw is not None and getattr(raw, "active", False):
            while True:
                if stop is not None and stop():
                    return ""
                chunk = raw.read_ready(0.1)
                if not chunk:
                    continue
                for ch in chunk:
                    if ch == "\x04":
                        # ctrl+d is leaving, not an unclaimed key: a dialog
                        # that ignored it waited on a terminal that was gone.
                        raise rk.TerminalLeft("ctrl+d", 0)
                    if ch in allowed:
                        return ch
                if chunk[0] == "\x1b":
                    return "\x1b"
                # Enter, arrows, anything unclaimed: ignored, never a
                # default. A default-yes turns approval into a rhythm, and
                # rhythm is what this whole layer exists to break.
        # No terminal to read from: an unanswerable prompt is a refusal,
        # never a silent yes — and the refusal has to be a key the caller
        # offered, because that is the chain it goes back into. A hardcoded
        # "n" reached `int(key)` on the question path, where the keys are
        # digits: the prompt raised instead of being answered and the
        # asking thread waited on a request nobody would resolve.
        for refusal in ("n", "\x1b"):
            if refusal in allowed:
                return refusal
        # Every caller offers one of those two. If one ever does not, Esc
        # still reads as "refuse" in each chain rather than as a choice.
        return "\x1b"

    @staticmethod
    def _allow(req):
        from . import terminal_confirm as tc
        return True if req.kind == tc.CONFIRM else req.decision

    @staticmethod
    def _refuse(req):
        from . import terminal_confirm as tc
        if req.kind == tc.PLAN:
            return {"approved": False, "new_mode": "plan"}
        if req.kind == tc.ASK:
            return {"answers": []}
        return False
