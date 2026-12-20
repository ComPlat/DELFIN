"""Self-Modification Guard broker for KIT-Toolbox coding-agent tools.

Since the per-action confirm dialog has been retired in favour of mode-
based control (mode chip in the dashboard) plus sandbox + denylist
enforcement, this broker now only handles the one remaining mandatory
case: the Self-Modification Guard. The guard fires whenever the agent
tries to write/edit a path that matches ``path_protected_globs`` (the
agent's own safety layer: api_client.py, kit_confirm.py, engine.py,
tab_agent.py, plus the remember_permission tool).

The agent stream runs in a worker thread; tool execution happens inline
on that worker. When the guard fires, the worker thread blocks while
the UI thread (Jupyter/ipywidgets) renders Approve/Deny buttons. This
module provides the threading bridge.

Usage in a dashboard tab::

    broker = KitConfirmBroker()
    panel  = broker.build_widget()        # ipywidgets container (slim)
    engine.set_kit_confirm_callback(broker.callback)

The mode dropdown / session-allowlist / counters / history panel from
earlier revisions has been removed — those were redundant with the KIT
mode chip and ``~/.delfin/settings.json`` and just added noise.
"""

from __future__ import annotations

import json
import threading
import time
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional


@dataclass
class _ConfirmRequest:
    seq: int
    tool_name: str
    args: dict
    preview: str
    event: threading.Event = field(default_factory=threading.Event)
    decision: Optional[bool] = None
    remember_pattern: Optional[str] = None
    persist_pattern: Optional[str] = None  # value for ~/.delfin/settings.json
    persist_kind: Optional[str] = None     # 'allow_pattern' or 'extra_dir'
    #: Where this request is parked for a supervisor, or None when the
    #: room could not be written. The window that asked is not the only
    #: way to answer it.
    published: Optional[Any] = None
    #: Set when the decision came from the room rather than from a click,
    #: with the reason a refusal carried.
    answered_from_outside: bool = False
    outside_reason: str = ""
    #: Expired by three answers without the code, not by absence: the
    #: window does not go "away" for it.
    code_spent: bool = False
    #: The command the user changed this request to ("Change…"), refused
    #: as asked for it; "" otherwise.
    changed_to: str = ""


class KitConfirmBroker:
    """Thread-safe broker between the agent worker and the UI thread.

    The ``callback`` method is the entry point passed to
    ``engine.set_kit_confirm_callback``. UI rendering is done lazily via
    ``build_widget`` (returns an ipywidgets VBox).
    """

    def __init__(self, default_timeout_s: float = 300.0,
                 persist_callback: Optional[Any] = None) -> None:
        self._lock = threading.Lock()
        self._pending: deque[_ConfirmRequest] = deque()
        self._history: list[_ConfirmRequest] = []
        self._seq = 0
        self._timeout_s = default_timeout_s
        # True when the most recent decision was a TIMEOUT (user absent),
        # not an actual click on deny. Consumers distinguish the two.
        # Per THREAD, not per broker. Requests arrive on whichever
        # thread is running tools -- the turn worker, a subagent, a
        # background job -- and they overlap. With one flag for all of
        # them, an answer to one request cleared the expiry of another,
        # and the expired one was then recorded as a REFUSAL: a path
        # permanently closed that the user never saw. The flag is read
        # off ``__self__`` by the gate, so it stays an attribute and
        # keeps its name; only its storage moved.
        self._timed_out = threading.local()
        # The command THIS thread's last dialog was changed to, and the
        # changes approved once (terminal_confirm.ChangeGrants).
        self._changed_to = threading.local()
        from .terminal_confirm import ChangeGrants
        self._changed = ChangeGrants()
        #: The session this broker belongs to, stamped on every request
        #: it parks in the inbox. Set by whoever builds the broker; "" is
        #: honest about not knowing rather than claiming someone else's.
        #: ``follow_session`` replaces the fixed value with a source read
        #: at request time.
        self._session_id = ""
        self._session_source: Optional[Any] = None
        # When a window expired with nobody answering, the moment it did.
        # Until it is cleared (a real decision) or a window has passed,
        # further requests are not made to wait again: the answer would be
        # the same, and each wait costs the agent the whole window. Two
        # sessions spent five minutes each this way on 2026-09-17, one of
        # them on a `git add`.
        self._away_since: Optional[float] = None
        self._on_request: Optional[Any] = None  # UI callback to refresh the panel
        # UI callback for an EXPIRED request: the panel clears itself when the
        # window closes, which looks to the user like the prompt vanished for
        # no reason. Signature: (title, waited_s) -> None; best-effort.
        self._on_timeout: Optional[Any] = None
        # Optional persistence hook: callable(kind, pattern) -> (ok, msg).
        # When a remember_permission request goes through the broker and the
        # user clicks "Allow + Permanent", the broker forwards the
        # suggested pattern here. The dashboard wires this to
        # engine.persist_kit_pattern so it survives across sessions.
        self._persist_callback: Optional[Any] = persist_callback
        # ipywidgets handles (lazy)
        self._panel: Any = None
        self._requests_box: Any = None
        self._toast: Any = None

    # -- public API --------------------------------------------------------

    @property
    def session_id(self) -> str:
        """The id stamped on a request raised now.

        Input: none. Output: the source's current value when
        ``follow_session`` bound one, else the value last assigned.
        A source that raises or returns nothing yields "" (unattributed),
        never the previous session's id.
        """
        source = getattr(self, "_session_source", None)
        if source is None:
            return str(getattr(self, "_session_id", "") or "")
        try:
            return str(source() or "")
        except Exception:
            return ""

    @session_id.setter
    def session_id(self, value: str) -> None:
        self._session_id = str(value or "")

    def follow_session(self, source: Optional[Any]) -> None:
        """Read the session id from *source* at each request.

        Input: a zero-argument callable returning the current session
        id, or None to return to the assigned value. Semantics: the
        dashboard builds one broker per tab and keeps it across engine
        rebuilds, session switches, restores and the engine minting a
        new id; a value copied once at construction is wrong after the
        first of these. Reading at request time costs one attribute
        lookup per approval.

        Rejected: stamping inside ``set_kit_confirm_callback`` (the tab
        also passes the callback to the engine constructor, and a copied
        id goes stale the same way); wrapping ``callback`` per engine
        (the gate reads ``last_timed_out`` off ``callback.__self__``).
        """
        self._session_source = source

    @property
    def last_timed_out(self) -> bool:
        """Whether THIS thread's last dialog expired rather than being
        refused. See the note in __init__ for why it is per thread."""
        return bool(getattr(self._timed_out, "value", False))

    @last_timed_out.setter
    def last_timed_out(self, value: bool) -> None:
        self._timed_out.value = bool(value)

    @property
    def last_changed_to(self) -> str:
        """The command THIS thread's last dialog was changed to, or "";
        the gate reads it to tell the model what to run instead."""
        return str(getattr(self._changed_to, "value", "") or "")

    @last_changed_to.setter
    def last_changed_to(self, value: str) -> None:
        self._changed_to.value = str(value or "")

    def change(self, req: "_ConfirmRequest", command: str) -> bool:
        """Refuse ``req`` as asked and approve ``command`` once instead,
        as ``TerminalConfirmBroker.change`` does. Raises ValueError for a
        change ``terminal_confirm.checked_change`` refuses (nothing is
        applied); False when the request was already decided."""
        from . import terminal_confirm as _tc
        text = _tc.checked_change(
            _tc.ConfirmRequest(kind=_tc.CONFIRM, tool=req.tool_name,
                               args=dict(req.args), preview=req.preview),
            command)
        entry = self._changed.add(req.tool_name, text)
        with self._lock:
            undecided = req.decision is None
            if undecided:
                req.changed_to = text
        if undecided and self.resolve(req, False):
            return True
        self._changed.discard(entry)
        return False

    #: How often the wait looks in the room for an answer left there.
    #: One second: the file is a stat and, at most, one small read, and
    #: an approval nobody is watching for is the case this exists for --
    #: a second of latency on it costs nothing a user can feel.
    _ROOM_POLL_S = 1.0

    def _publish_for_supervisors(self, req: "_ConfirmRequest",
                                 preview: str):
        """Park *req* in the approval room. Returns the path, or None.

        Never raises: the dialog has to work on a host where the room
        cannot be written, which is the same rule the attention event
        above follows.
        """
        try:
            from . import terminal_confirm as _tc
            return _tc.publish_waiting(
                surface=_tc.DASHBOARD,
                session_id=str(getattr(self, "session_id", "") or ""),
                session_key=str(getattr(self, "session_id", "") or ""),
                kind=_tc.CONFIRM,
                tool=str(req.tool_name or ""),
                command=str(req.args.get("command") or "") or None,
                preview=str(preview or ""),
                answer_at="dashboard or supervisor",
            )
        except Exception:
            return None

    def _wait_on_either_channel(self, req: "_ConfirmRequest") -> bool:
        """Wait for a click OR for an answer left in the room.

        Input: a parked request. Output: True when it was decided, False
        when the window closed with nobody answering. Semantics:
        identical to ``req.event.wait(timeout)`` except that an answer
        written into the room also ends the wait, and whichever arrives
        first decides.

        Why not two threads: the decision has to be made once. A reader
        thread racing the click would need the same lock the click takes,
        and the deadline is the only thing either of them shares -- so
        one thread waits on the Event in slices and reads the room
        between them.
        """
        deadline = time.monotonic() + self._timeout_s
        while True:
            left = deadline - time.monotonic()
            if left <= 0:
                return False
            if req.event.wait(timeout=min(self._ROOM_POLL_S, left)):
                return True             # a click; it set req.decision
            outside = self._answer_in_the_room(req)
            if outside is None:
                if req.published is not None:
                    from . import terminal_confirm as _tc
                    if _tc.code_spent(req.published):
                        req.code_spent = True
                        return False    # three unsigned answers: expired
                continue
            decision, reason = outside
            # The click path sets decision under the lock and then sets
            # the Event; this takes the same order, so a click arriving
            # in the same instant finds the request already decided and
            # resolve() discards it -- which is what it does for every
            # answer that arrives after its request was settled.
            with self._lock:
                if req.decision is None:
                    req.decision = bool(decision)
                    req.answered_from_outside = True
                    req.outside_reason = str(reason or "")
            req.event.set()
            return True

    def outside_answer_hint(self, req: "_ConfirmRequest") -> str:
        """The command and one-time code for answering *req* from another
        terminal, or "". Shown in this window's row only: the window is
        the human channel, and the code is in no file."""
        try:
            from . import terminal_confirm as _tc
            return _tc.outside_answer_line(getattr(req, "published", None))
        except Exception:
            return ""

    def _answer_in_the_room(self, req: "_ConfirmRequest"):
        """The answer left for *req*, or None. Never raises."""
        if req.published is None:
            return None
        try:
            from . import terminal_confirm as _tc
            return _tc.answer_left_for(req.published)
        except Exception:
            return None

    def _session_perms(self):
        """The followed engine's KitToolPermissions, or None (the tab
        follows the engine through ``follow_activity``)."""
        source = getattr(self, "_activity_source", None)
        try:
            followed = source() if callable(source) else source
        except Exception:
            return None
        return getattr(followed, "kit_permissions", None)

    def follow_activity(self, source: Optional[Any]) -> None:
        """Mark each wait for a decision on *source*'s activity state.

        Input: a zero-argument callable returning the current engine's
        ``activity.Activity`` (or the engine), or None. Read per request
        for the reason ``follow_session`` is: the tab keeps one broker
        across engine rebuilds. Output: while ``callback`` blocks, the
        activity reads "waiting for your approval".
        """
        self._activity_source = source

    def callback(self, tool_name: str, args: dict, preview: str) -> bool:
        """Called from the agent worker thread. Blocks until decided.

        The method the gate holds (it reads ``last_timed_out`` off its
        ``__self__``); the wait itself is ``_ask``, marked on the
        followed activity for its whole length.
        """
        from .activity import APPROVAL, awaiting_person
        self.last_changed_to = ""
        if self._changed.take(tool_name, args, preview):
            from .terminal_confirm import audit_changed_run
            self.last_timed_out = False
            audit_changed_run(tool_name, args,
                              session_id=str(getattr(self, "session_id", "") or ""))
            return True
        with awaiting_person(getattr(self, "_activity_source", None),
                             APPROVAL):
            return self._ask(tool_name, args, preview)

    def _ask(self, tool_name: str, args: dict, preview: str) -> bool:
        """Queue one request and block until decided or expired.

        With the per-action confirm dialog retired, this is now invoked
        only by the Self-Modification Guard (and ``remember_permission``,
        which uses the same threading bridge). No session-level allowlist
        is consulted — every call blocks for an explicit user decision.
        """
        with self._lock:
            self._seq += 1
            req = _ConfirmRequest(
                seq=self._seq,
                tool_name=tool_name,
                args=dict(args),
                preview=preview,
            )
            self._pending.append(req)

        # Notify UI (best-effort — UI may or may not be live).
        try:
            if self._on_request is not None:
                self._on_request()
        except Exception:
            pass
        self._refresh_panel()

        # Durable out-of-band attention event: an unattended user learns a
        # confirm is waiting (desktop/webhook/notify_command) instead of
        # discovering it in chat scrollback. Best-effort — the confirm
        # dialog must work even when the inbox cannot be written.
        attn_id = ""
        try:
            from .attention import emit_attention
            summary = (str(args.get("command", ""))
                       if tool_name == "bash" else str(args.get("path", "")))
            attn_id = emit_attention(
                "confirm_pending",
                title=f"Confirmation required: {tool_name}",
                detail=(preview or summary or "")[:400],
                # Whose request this was. Without it a later session
                # reads every stale entry in the inbox as its own: a
                # fresh CLI session that had only said "Hallo" was told
                # seven requests were waiting for it, and spent a turn
                # working out that they belonged to a session that had
                # ended hours before (2026-09-18).
                session_id=str(getattr(self, "session_id", "") or ""),
            )
        except Exception:
            attn_id = ""

        # Park the whole question where a supervisor can read and answer
        # it. The widget is not the only way in: a browser tab can be
        # reloaded, and when it is, the panel is rebuilt around a NEW
        # broker while this thread is still blocked on the old one's
        # Event -- so the request became unanswerable and died of the
        # timeout five minutes later, recorded as absence. The room is
        # the terminal's, already answered by `delfin-agent approvals`
        # and by file_confirm's checked reader, so one publish here puts
        # every dashboard approval on those surfaces too.
        req.published = self._publish_for_supervisors(req, preview)
        # Again, now that the row can show the code for an answer from
        # another terminal (outside_answer_hint).
        self._refresh_panel()

        # Block worker thread until decided or timeout -- unless a window
        # has just expired unanswered. Nobody is there to answer this one
        # either, and the inbox entry above is what the user acts on when
        # they return.
        with self._lock:
            away = self._away_since
        if away is not None and (time.monotonic() - away) < self._timeout_s:
            decided = False
        else:
            decided = self._wait_on_either_channel(req)

        with self._lock:
            try:
                self._pending.remove(req)
            except ValueError:
                pass
            self._history.append(req)
            if not decided and req.decision is None:
                req.decision = False  # blocks the action…
                # …but record that this was ABSENCE, not refusal. Callers
                # inspect this flag (via the bound method's __self__) so the
                # model is told "user away — ask later" instead of "user
                # denied — never retry", which previously poisoned the rest
                # of the session after every unattended 300s window.
                self.last_timed_out = True
                if self._away_since is None and not req.code_spent:
                    self._away_since = time.monotonic()
            else:
                self.last_timed_out = False
                # Somebody answered: they are back.
                self._away_since = None
            timed_out = self.last_timed_out
            if req.decision is False and not timed_out and req.changed_to:
                self.last_changed_to = req.changed_to

            persist_cb = self._persist_callback
            persist_pat = req.persist_pattern
            persist_kind = req.persist_kind

        # Tell the UI that the prompt EXPIRED rather than letting it
        # disappear silently — the user was deciding, not ignoring it.
        if timed_out and self._on_timeout is not None:
            try:
                self._on_timeout(getattr(req, "tool_name", "") or "an action",
                                 self._timeout_s)
            except Exception:
                pass

        # The record comes out of the room the moment this request is
        # settled -- including on a timeout, where nothing is waiting on
        # it any more and a row read as open is worse than no row at all.
        if req.published is not None:
            try:
                from . import terminal_confirm as _tc
                _tc.withdraw(req.published)
            except Exception:
                pass

        # An approval given where the window that asked could not show it
        # is exactly what the containment panel is for.
        if req.answered_from_outside:
            try:
                from .api_client import _record_security_event
                _record_security_event(
                    "approval_from_outside", req.tool_name or "?",
                    f"{self.session_id or '?'}: "
                    f"{'approved' if req.decision else 'refused'} from "
                    f"outside the dashboard window"
                    + (f" -- {req.outside_reason}" if req.outside_reason
                       else ""),
                    blocked=False)
            except Exception:
                pass

        # A real click resolves the inbox event; a TIMEOUT parks it (the
        # event stays pending) so the user can still act on it later from
        # the attention inbox in the dashboard. Best-effort.
        if attn_id and not timed_out:
            try:
                from .attention import resolve as _attn_resolve
                _attn_resolve(
                    attn_id,
                    answer="approved" if req.decision else "denied",
                    acknowledged=True,   # decision already delivered in-band
                )
            except Exception:
                pass

        # If the user clicked "Allow + Permanent", forward the value
        # to the engine's persist hook so it lands in settings.json AND
        # applies to the live perms (so the next call doesn't re-prompt).
        # Persist only fires when the user APPROVED — a deny + persist
        # combination is meaningless for our supported kinds.
        if persist_kind == "session_allow" and persist_pat and req.decision:
            from . import session_allow as _sa
            ok, msg = _sa.allow(self._session_perms(), persist_pat)
            self._set_toast(msg)
        elif persist_cb and persist_pat and req.decision:
            if persist_kind in ("extra_dir", "read_dir"):
                cb_kind = persist_kind
            else:
                cb_kind = "allow"
            try:
                ok, msg = persist_cb(cb_kind, persist_pat)
            except Exception as exc:
                ok, msg = False, f"persist failed: {exc}"
            self._set_toast(
                f"{'OK' if ok else 'FAIL'} persisted: {msg}"
            )
        # A plain "Allow (once)" on an outside-workspace read grants nothing
        # here. It used to hand the file's parent directory to the live
        # permissions as a WRITABLE root (bug 065503, "stop re-prompting per
        # file"), which is not what the dialog said and not what the user
        # clicked: approving a read of a file in $HOME made $HOME writable
        # for the session. The read gate now opens that directory for READS
        # itself (KitToolPermissions.add_session_read_dir), so the
        # re-prompting stays solved without a write grant nobody asked for.

        self._refresh_panel()
        return bool(req.decision)

    def pending_requests(self) -> list:
        """The requests still waiting, newest last. A copy."""
        with self._lock:
            return list(self._pending)

    def history(self) -> list:
        """The requests already settled, in the order they settled."""
        with self._lock:
            return list(self._history)

    def resolve(self, request, decision: bool, *,
                persist_pattern: Optional[str] = None,
                persist_kind: Optional[str] = None) -> bool:
        """Answer one parked request. Returns whether THIS answer decided it.

        Input: a request, or its ``seq``, and a decision. Output: True
        when this call is the one that settled it. Semantics: the FIRST
        answer decides and later ones are discarded; the request leaves
        the pending queue either way, and the thread blocked on it is
        woken.

        One resolver for both channels. A request can now be settled
        from a click OR from the approval room -- `delfin-agent
        approvals deny`, or a window that replaced this one after a
        reload -- and a click landing after that must not overwrite it: a
        refusal given by the supervisor would otherwise become an
        approval from a stale panel. With the decision taken in two
        places that rule would have to hold in both, which is how two
        copies of one answer come to disagree.
        """
        req = None
        with self._lock:
            if isinstance(request, int):
                for candidate in list(self._pending) + list(self._history):
                    if candidate.seq == request:
                        req = candidate
                        break
            else:
                req = request
            if req is None:
                return False
            first = req.decision is None
            if first:
                req.decision = bool(decision)
                if persist_pattern:
                    req.persist_pattern = persist_pattern
                    req.persist_kind = persist_kind
            # Drop it from the pending queue HERE, in the UI (click) thread,
            # so the row disappears on THIS click. The worker thread also
            # removes it (idempotent) and refreshes, but that refresh runs
            # off the UI thread and may not render -- leaving the row up until
            # a second click (bug 2026-06-25: the approve buttons needed two
            # clicks and the row did not disappear).
            try:
                self._pending.remove(req)
            except ValueError:
                pass
        req.event.set()
        self._refresh_panel()
        return first

    def resolve_all(self, decision: bool) -> int:
        """Answer every waiting request the same way. Returns how many
        this call decided. For a window that is going away with requests
        still on it, and for a test that wants the click path."""
        answered = 0
        for req in self.pending_requests():
            if self.resolve(req, decision):
                answered += 1
        return answered

    def set_persist_callback(self, callback) -> None:
        """Bind/unbind the persistence hook (callable(kind, pattern) -> (ok, msg))."""
        self._persist_callback = callback

    def snapshot(self) -> dict:
        """Inspect current state (for tests/CLI)."""
        with self._lock:
            return {
                "pending": [
                    {"seq": r.seq, "tool": r.tool_name, "args": r.args}
                    for r in self._pending
                ],
                "history": [
                    {"seq": r.seq, "tool": r.tool_name,
                     "decision": r.decision}
                    for r in self._history
                ],
            }

    # -- ipywidgets UI -----------------------------------------------------

    def build_widget(self):
        """Construct the Self-Modification-Guard panel (lazy import).

        The panel is collapsed (display:none) when no requests are pending
        so it doesn't clutter the chat — it pops into view only when the
        agent tries to edit a protected path and asks for approval.
        """
        try:
            import ipywidgets as widgets
        except Exception as exc:
            raise RuntimeError(f"ipywidgets is required for build_widget: {exc}")

        if self._panel is not None:
            return self._panel

        self._status_label = widgets.HTML(value="")
        self._requests_box = widgets.VBox([])
        self._toast = widgets.HTML(value="")
        # Header text + border are set per refresh: a scary red "Self-
        # Modification Guard" ONLY when a protected-core write is pending,
        # otherwise a neutral "Confirmation required" for ordinary bash /
        # file confirms — the red header previously fired for a plain mkdir
        # in a subagent worktree, where it reads as a false security alarm
        # (bug 2026-06-25).
        self._title_label = widgets.HTML(value="")

        self._panel = widgets.VBox(
            [
                self._title_label,
                self._toast,
                self._requests_box,
            ],
            layout=widgets.Layout(
                border="1px solid #c0c0c0",
                padding="6px",
                margin="6px 0",
                display="none",
            ),
        )
        self._refresh_panel()
        return self._panel

    def _is_self_mod_request(self, req) -> bool:
        """True only for a GENUINE self-modification: a write/edit to a
        protected core file, or persisting a permission rule. Ordinary bash
        confirms and outside-workspace reads are NOT self-mods and must not
        wear the red 'Self-Modification Guard' header."""
        tool = getattr(req, "tool_name", "")
        if tool in ("write_file", "edit_file", "multi_edit"):
            try:
                return _is_protected_path(req.args.get("path", ""))
            except Exception:
                return False
        return tool in ("remember_permission", "remember_permission_bundle")

    def _refresh_panel(self) -> None:
        if self._requests_box is None:
            return
        try:
            import ipywidgets as widgets  # noqa: F401
        except Exception:
            return

        rows = []
        with self._lock:
            pending = list(self._pending)

        for req in pending:
            rows.append(self._build_request_row(req, widgets))

        _self_mod = any(self._is_self_mod_request(r) for r in pending)
        try:
            self._requests_box.children = tuple(rows)
            title = getattr(self, "_title_label", None)
            if title is not None:
                if _self_mod:
                    title.value = (
                        "<b style='color:#c5221f'>🔒 Self-Modification Guard</b> "
                        "<small>(the agent is trying to change its own security "
                        "layer — approve each such action explicitly)</small>"
                    )
                else:
                    title.value = (
                        "<b>Confirmation required</b> "
                        "<small>(review and confirm each action below)</small>"
                    )
            # Auto-collapse when nothing is pending — the panel only matters
            # while the agent is waiting on a confirm decision. Red border only
            # for a real self-modification; neutral grey otherwise.
            if self._panel is not None:
                self._panel.layout.border = (
                    "1px solid #c5221f" if _self_mod else "1px solid #c0c0c0"
                )
                self._panel.layout.display = "" if pending else "none"
        except Exception:
            pass

    def persistence_for(self, req):
        """The same permanent option for the widget and the paired phone."""
        tool = req.tool_name
        cmd = req.args.get("command", "") if tool == "bash" else ""
        path_arg = req.args.get("path", "") if tool != "bash" else ""
        persist_pat = ""
        persist_kind = ""        # 'allow_pattern' / 'extra_dir' / ''
        persist_disabled_reason = ""
        from . import irreversible as _irr
        if _irr.is_irreversible(req.preview):
            # Nothing permanent for what cannot be undone: the gate puts
            # it to the person each time (_irreversible_needs_person), so
            # a saved pattern would only claim a grant that never holds.
            return "", "", ("This cannot be undone, so it is approved one "
                            "action at a time; no permanent rule covers it.")
        from .write_dialog import SHELL_WRITE_MARKER
        if tool == "bash" and SHELL_WRITE_MARKER in (req.preview or ""):
            # The files a command writes: a command rule does not answer
            # this dialog, the permission mode does.
            return "", "", (
                "A rule for the command does not stop questions about the "
                "files it writes. To stop being asked before every write, "
                "switch the Perms dropdown to 'Accept Edits'.")
        if tool == "bash":
            from . import session_allow as _sa
            persist_pat = _sa.offerable(
                _suggest_persist_pattern(cmd, self._session_perms()))
            persist_kind = "allow_pattern"
            if not persist_pat:
                persist_disabled_reason = (
                    "No short pattern can be derived from the bash "
                    "command — you can write one yourself in chat via "
                    "remember_permission(...)."
                )
        elif tool in ("write_file", "edit_file", "multi_edit"):
            # Two distinct cases — show the RIGHT reason for each, so the
            # user isn't told "protected file" for a perfectly normal edit.
            if _is_protected_path(path_arg):
                # Self-Mod-Guard: protected core files must be approved every
                # time; persisting that would defeat the guard's purpose.
                persist_disabled_reason = (
                    "Self-Modification Guard: writes to protected core files "
                    "(api_client.py, kit_confirm.py, engine.py, tab_agent.py) "
                    "must be approved explicitly every time. Click "
                    "'Allow (once)' for THIS action."
                )
            else:
                # Normal file: there is no per-file persist rule for edits.
                # The way to stop being asked is the permission MODE — point
                # the user there instead of a misleading 'protected' message.
                persist_disabled_reason = (
                    "There is no per-file persist rule for writes/edits. To "
                    "stop being asked before every edit: switch the Perms "
                    "dropdown to 'Accept Edits' — write/edit actions then run "
                    "without prompting (sandbox + self-modification guard "
                    "stay active)."
                )
        elif tool == "read_file":
            # An outside-workspace read. "Allow (once)" opens the directory
            # for READS for this session, and the read gate does that
            # itself. The PERMANENT button saves the same read-only grant
            # for every later session. It used to save an extra workspace
            # dir instead -- WRITABLE, in every later session -- so the
            # one click that meant "stop asking me about reading here"
            # handed over write access.
            from . import kit_settings as _ks
            persist_pat = _ks.read_grant_dir(path_arg)
            if persist_pat:
                persist_kind = "read_dir"
            else:
                persist_disabled_reason = (
                    "This is a home, system or key directory (or no "
                    "directory at all); reading there is approved one "
                    "request at a time. To work in it, add it under "
                    "'Erlaubte Verzeichnisse'.")
        elif tool in ("remember_permission", "remember_permission_bundle"):
            # The click IS the persistence — no separate permanent option.
            persist_disabled_reason = (
                "This tool action IS the persistence: clicking 'Allow (once)' "
                "writes the rule straight to settings.json. 'Deny' discards "
                "it."
            )

        return persist_pat, persist_kind, persist_disabled_reason

    def _build_request_row(self, req: _ConfirmRequest, widgets):
        # ---- 1. Classify the request and compute what (if anything) can
        # be persisted. The "Allow + Permanent" button must be actionable
        # when it makes sense, and CLEARLY explain why it is unavailable
        # when it isn't. ----------------------------------------------
        tool = req.tool_name
        cmd = req.args.get("command", "") if tool == "bash" else ""
        path_arg = req.args.get("path", "") if tool != "bash" else ""
        rationale = (req.args.get("rationale", "")
                     or req.args.get("description", "")).strip()

        persist_pat, persist_kind, persist_disabled_reason = self.persistence_for(req)

        # Every text of the request is shown through the one approval
        # renderer (cli_approve.redact_preview): escaped, not raw -- a
        # right-to-left override reorders a line in HTML as on a terminal --
        # and with credential lines masked.
        def _shown(text: str) -> str:
            try:
                from .cli_approve import redact_preview
                return redact_preview(text)
            except Exception:
                from . import repl_render as _rr
                return _rr.visible_escapes(text)

        # ---- 2. Header: tool name + path/cmd snippet + rationale ----
        # The subtitle is ONE row of inline HTML, where a line break draws
        # as a space: `true` + LF + `git stash pop` read as one command
        # there. The break is spelled and the cut is counted.
        def _row(text: str, width: int = 0) -> str:
            try:
                from .cli_approve import command_row
                return command_row(text, width=width)
            except Exception:
                from . import repl_render as _rr
                return _rr.one_row(text, width=width)

        if tool == "bash":
            subtitle = f'$&nbsp;<code>{_html_escape(_row(cmd, 200))}</code>'
        elif path_arg:
            subtitle = f'<code>{_html_escape(_row(path_arg))}</code>'
        else:
            subtitle = ""
        rationale_html = (
            f'<div style="font-size:11px; color:#9aa5b1; margin:2px 0;">'
            f'<i>Agent rationale:</i> {_html_escape(_shown(rationale))}</div>'
            if rationale else ""
        )

        # ---- 3. Preview ALWAYS visible (not inside <details>) -------
        # The gate's statement of what cannot be undone (irreversible) is
        # taken off the preview and shown above it, large and red, so it is
        # read before the command and before the buttons.
        from . import irreversible as _irr
        said, shown = _irr.split(req.preview)
        # Cut with a count, never a bare 6000-character slice that said
        # nothing about the rest (repl_render.cut_lines).
        from . import repl_render as _rr
        shown = "\n".join(_rr.cut_lines(_shown(shown).split("\n"),
                                         max_lines=200, width=2000))
        preview_pre = (
            f'<pre style="max-height:280px; overflow:auto; '
            f'font-size:11px; line-height:1.4; padding:6px; '
            f'background:rgba(127,127,127,0.06); '
            f'border-left:2px solid #94a3b8; margin:4px 0;">'
            f'{_html_escape(shown)}'
            f'</pre>'
        )
        if said is not None:
            red = said.irreversible
            items = "".join(f'<li>{_html_escape(s)}</li>'
                            for s in said.sentences())
            preview_pre = (
                f'<div style="border:2px solid {"#b91c1c" if red else "#b45309"}; '
                f'background:{"#fef2f2" if red else "#fffbeb"}; '
                f'color:{"#7f1d1d" if red else "#78350f"}; padding:8px 10px; '
                f'margin:4px 0; font-size:13px; line-height:1.45;">'
                f'<b>{_html_escape(said.head)}</b>'
                f'<ul style="margin:4px 0 0 18px; padding:0;">{items}</ul>'
                + ('<div style="font-size:11px; margin-top:4px;">Nothing here '
                   'is remembered: the next such action is asked again. With '
                   'no answer the request is refused.</div>' if red else "")
                + '</div>' + preview_pre)

        # A question that widens the agent's own permissions
        # (api_client._confirm_widening) opens with "⚠" and what a yes
        # means in plain words: that paragraph is shown above the details,
        # large and red, so it cannot be read as a routine approval.
        if req.preview.startswith("⚠"):
            said = req.preview.split("\n\n", 1)[0]
            preview_pre = (
                f'<div style="border:2px solid #b91c1c; background:#fef2f2; '
                f'color:#7f1d1d; padding:8px 10px; margin:4px 0; '
                f'font-size:13px; line-height:1.45; white-space:pre-wrap;">'
                f'<b>{_html_escape(said)}</b></div>' + preview_pre)

        hint = self.outside_answer_hint(req)
        hint_html = (
            f'<div style="font-size:11px; color:#9aa5b1; margin:2px 0;">'
            f'<code>{_html_escape(hint)}</code></div>' if hint else "")
        header = widgets.HTML(
            value=(
                f'<b>#{req.seq} &middot; {tool}</b>'
                f'{("&nbsp;&middot;&nbsp;" + subtitle) if subtitle else ""}'
                f'{rationale_html}'
                f'{preview_pre}'
                f'{hint_html}'
            )
        )

        # ---- 4. Permanent-status row: explicit target file --------
        target_path = ""
        try:
            from . import kit_settings as _ks
            target_path = str(_ks.USER_SETTINGS_PATH)
        except Exception:
            target_path = "~/.delfin/settings.json"
        persist_status: Any
        if persist_pat and self._persist_callback is not None:
            kind_label = (
                "bash allow-pattern" if persist_kind == "allow_pattern"
                else "WRITABLE workspace directory" if persist_kind == "extra_dir"
                else "READ-ONLY directory, no write access"
                if persist_kind == "read_dir"
                else persist_kind
            )
            persist_status = widgets.HTML(value=(
                f'<div style="font-size:10px; color:#6b7280; margin:2px 0;">'
                f'With <b>Allow + Permanent</b>: '
                f'<code>{_html_escape(persist_pat)}</code> '
                f'({kind_label}) → <code>{_html_escape(target_path)}</code>'
                f'</div>'
            ))
        elif persist_disabled_reason:
            persist_status = widgets.HTML(value=(
                f'<div style="font-size:10px; color:#a16207; margin:2px 0;">'
                f'<b>Allow + Permanent</b> not available: '
                f'{_html_escape(persist_disabled_reason)}'
                f'</div>'
            ))
        else:
            persist_status = widgets.HTML(value="")

        # ---- 5. Buttons --------------------------------------------
        approve = widgets.Button(
            description="Allow (once)", button_style="success",
            tooltip="Allow this one action. For an outside-workspace read it "
                    "also allows READING the other files in that directory "
                    "for this session — no write access, nothing saved. "
                    "Future sessions ask again.",
        )
        if req.preview.startswith("⚠"):
            # Here the click itself writes the permanent rule: "once" would
            # say the opposite of what it does.
            approve.description = "Grant permanently"
            approve.button_style = "danger"
            approve.tooltip = ("Writes this permission to the settings file: "
                               "it holds in every later session until "
                               "someone removes it there.")
        approve_persist = widgets.Button(
            description="Allow + Permanent",
            button_style="info",
            tooltip=(
                f"Allow the action AND write the rule to {target_path} "
                "(applies in future sessions without asking again). For an "
                "outside read it allows READING in that directory in every "
                "session — never writing."
            ),
            disabled=(not persist_pat or self._persist_callback is None),
        )
        deny = widgets.Button(description="Deny", button_style="danger")
        # The default "remember": this session only (session_allow). The
        # permanent rule stays the separate button beside it.
        approve_session = widgets.Button(
            description="Allow for session", button_style="info",
            tooltip=f"Allow this action, and commands matching {persist_pat} "
                    "until this session ends. Nothing is saved.")

        def _decide(ok: bool, persist: bool = False, session: bool = False):
            self.resolve(req, ok,
                         persist_pattern=persist_pat if persist or session
                         else None,
                         persist_kind=("session_allow" if session else
                                       persist_kind if persist else None))

        approve.on_click(lambda _b: _decide(True, persist=False))
        approve_session.on_click(lambda _b: _decide(True, session=True))
        approve_persist.on_click(lambda _b: _decide(True, persist=True))
        deny.on_click(lambda _b: _decide(False, persist=False))

        # Only show "Allow + Permanent" when something is actually persistable
        # AND a persist hook is wired. Otherwise it was rendered DISABLED — a
        # dead button that does nothing on click and leaves the dialog up
        # (reported as: the permanent option had no effect and the panel did
        # not close). Show only buttons that really act and dismiss the row.
        _can_persist = bool(persist_pat) and self._persist_callback is not None
        _session_ok = (persist_kind == "allow_pattern" and bool(persist_pat)
                       and self._session_perms() is not None)
        _buttons = ([approve] + ([approve_session] if _session_ok else [])
                    + ([approve_persist] if _can_persist else []) + [deny])
        if said is not None and said.irreversible:
            # No first button that means yes: Deny leads, and the yes
            # names what it is.
            approve.description = "Allow once (cannot be undone)"
            approve.button_style = "danger"
            approve.tooltip = ("Runs this one action. It cannot be undone; "
                               "nothing is remembered for the next one.")
            deny.button_style = ""
            _buttons = [deny, approve]
        # The decision buttons stay the last row; Change… sits above them.
        extra = self._change_controls(req, widgets)
        return widgets.VBox(
            [header,
             persist_status] + extra + [
             widgets.HBox(_buttons)],
            layout=widgets.Layout(
                border="1px solid #ccc",
                padding="6px",
                margin="2px 0",
            ),
        )

    def _change_controls(self, req: _ConfirmRequest, widgets) -> list:
        """"Change…" for a shell request: the command in a field to edit,
        and "Run changed command", which answers with it (``change``).

        Returns the row to add above the decision buttons (Change…, the
        hidden editor, its status line), or [] for any other request. Not
        offered on a widening question, which a change never answers.
        """
        from . import terminal_confirm as _tc
        probe = _tc.ConfirmRequest(kind=_tc.CONFIRM, tool=req.tool_name,
                                   args=dict(req.args), preview=req.preview)
        if (not probe.is_shell or not probe.command or probe.is_shell_write
                or req.preview.startswith("\u26a0")):
            return []
        change = widgets.Button(
            description="Change…",
            tooltip="Edit the command; your version runs instead, once, "
                    "exactly as typed. Every check still applies to it.")
        field = widgets.Textarea(
            value=_tc.editable_command(probe),
            placeholder="the command to run instead (type it in full)",
            layout=widgets.Layout(width="100%", height="64px"))
        run = widgets.Button(description="Run changed command", button_style="warning",
                             tooltip="Refuse the command as asked and run this one once.")
        status = widgets.HTML(value="")
        editor = widgets.VBox([field, run], layout=widgets.Layout(display="none"))

        def _open(_b):
            editor.layout.display = "flex"

        def _run(_b):
            try:
                landed = self.change(req, field.value)
            except ValueError as exc:
                status.value = (f'<div style="font-size:11px; color:#b91c1c;">'
                                f'not run: {_html_escape(str(exc))}</div>')
                return
            status.value = ("" if landed else
                            '<div style="font-size:11px; color:#6b7280;">'
                            'this request was already decided</div>')

        change.on_click(_open)
        run.on_click(_run)
        return [widgets.VBox([change, editor, status])]

    def _set_toast(self, msg: str) -> None:
        """Show a one-line status message in the panel (best-effort)."""
        if self._toast is None:
            return
        try:
            self._toast.value = f"<small style='color:#444'>{_html_escape(msg)}</small>"
        except Exception:
            pass


# -- helpers ---------------------------------------------------------------

def _html_escape(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
        .replace("'", "&#39;")
    )


def _is_protected_path(path_arg: str) -> bool:
    """True if ``path_arg`` is one of the self-mod-guarded core files.

    Used so the confirm dialog only shows the (intentional) 'cannot persist
    writes to protected files' reason for ACTUAL protected paths — normal
    files get the real guidance (switch to acceptEdits) instead.
    """
    if not path_arg:
        return False
    try:
        from .api_client import _DEFAULT_PATH_PROTECTED_GLOBS as _globs
    except Exception:
        _globs = ()
    import fnmatch
    p = str(path_arg).replace("\\", "/")
    for g in _globs:
        if p == g or p.endswith("/" + g) or fnmatch.fnmatch(p, "*/" + g) \
                or fnmatch.fnmatch(p, g):
            return True
    return False


def _suggest_persist_pattern(cmd: str, perms=None) -> str:
    """Regex form for ``~/.delfin/settings.json`` allow_patterns.

    Delegates to ``kit_settings.suggest_pattern_for_command`` so the same
    rules apply that the engine consumes on load. ``perms`` is the
    session's KitToolPermissions: with it, a compound command's rule
    covers the segments THIS session's gate asked about, its own rules
    included.
    """
    try:
        from .kit_settings import suggest_pattern_for_command
        return suggest_pattern_for_command(cmd, perms)
    except Exception:
        return ""
