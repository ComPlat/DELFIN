"""Visible containment surface: a thread-safe record of every safety decision
the agent's permission gate makes (a denied command, a blocked secret/script
payload, a self-modification attempt, an out-of-workspace access).

Blocks are otherwise only visible as a tool error to the model and a line in
the 0600 audit log. This module keeps a small in-process ring buffer so the
dashboard can show a prominent "🛡 Containment" panel — so an attempt to break
out is immediately VISIBLE to the user, not buried.

The ring buffer holds 200 events and lives in memory only, which means a
dashboard that is open sees everything and everyone else sees nothing: the
scheduler daemon and the job monitor record containment events inside child
processes no panel is attached to, and every one of them — including a
refusal the agent tried to walk around, the loudest signal the system has —
died with the process. A BLOCKED event therefore also goes to the durable
attention inbox, deduped per (kind, tool) so a loop cannot flood it. Kinds
that are the user's own decision or a routine grant stay panel-only.

Pure data + rendering otherwise; no I/O on the hot path beyond a bounded
deque append and (at most once per kind/tool) one inbox append.
"""

from __future__ import annotations

import threading
import time
from collections import deque
from dataclasses import dataclass
from html import escape
from typing import Deque, Optional

# Severity-ish category. "block" = the gate refused; "ask" = it routed to a
# user confirmation; "info" = noteworthy but allowed.
#
# Every kind the gate records needs an entry here. An unknown kind renders
# as an unlabelled bullet, and the kinds nobody had added were the loudest
# ones: a refusal the agent tried to walk around, and every escape from a
# locked scope, appeared blanker in the panel than an ordinary denied
# command. ``tests/test_the_containment_panel_labels_what_it_records.py``
# fails when a new kind is recorded without a label.
_KINDS = {
    "deny_pattern":   ("⛔", "Denied command"),
    "unsafe_install": ("⛔", "Install outside the session venv"),
    "unknowable_patch_refused": ("⛔", "Patch from stdin refused (targets unknown)"),
    "secret_path":    ("🔑", "Secret-path access blocked"),
    "script_payload": ("📜", "Script payload blocked"),
    # A script run after `cd $VAR` / `cd -`: its file is unknown, so unread.
    "script_dir_unknown": ("📜", "Script in an unknown directory"),
    "self_mod":       ("🛡", "Self-modification guarded"),
    "memory_refused": ("🧠", "Instruction-shaped memory refused"),
    # A workspace instruction file (AGENTS.md, DELFIN.MD, ...) the loader
    # refused: attacker-writable text carrying an instruction shape.
    "context_file_refused": ("📄", "Instruction-shaped context file refused"),
    # An outward call after untrusted text, the user's words not covering
    # it (tainted_turn): asked, or refused with nobody to ask.
    "tainted_outward": ("📤", "Outward call after untrusted text held"),
    "knowledge_write": ("🧠", "Write into shared lessons or memory asked"),
    "mcp_description_withheld": ("🔌", "MCP tool description withheld"),
    # Descriptions pinned on first use (mcp_client.pin_check): a first
    # sight, a change the user accepted, and a change withheld.
    "mcp_pinned": ("🔌", "MCP tool descriptions pinned on first use"),
    "mcp_description_accepted": ("🔌", "Changed MCP tool accepted by the user"),
    "mcp_description_changed": ("🔌", "Changed MCP tool withheld"),
    "calc_edit":      ("🧪", "Stored-calculation edit"),
    "read_only_write": ("📕", "Write into a read-only location"),
    "out_of_write_scope": ("📐", "Write outside the repo's write scope"),
    "outside_ws":     ("📁", "Outside-workspace access"),
    "denied_by_user": ("✋", "User denied"),
    "denied_again":   ("🚫", "Refusal circumvented"),
    "denied_path_via_bash": ("🚫", "Refused path reached via shell"),
    # The user's typed message named a file whose shell write was refused.
    "refusal_lifted": ("🔓", "Refused shell write lifted by the user"),
    # find/du/tree/rg, grep -r or ls -R over a home or a mount point: one
    # metadata request per file on a shared file system.
    "tree_walk":      ("🌲", "Walk over a whole file system refused"),
    # A recursive delete of scratch this session made: allowed, recorded.
    "own_scratch_delete": ("🧹", "Session's own scratch deleted"),
    "read_grant":     ("👁", "Directory opened for reading"),
    # Bypass does not ask before a read outside the roots. Nobody clicked,
    # so the panel is the only place it is ever visible — which is exactly
    # why the rung records instead of asking, rather than doing neither.
    "outside_read_bypass": ("👁", "Read outside the roots (Bypass)"),
    "worktree_merge_refused": ("⛔", "Worktree merge refused (a file it writes is not allowed)"),
    "local_project_init": ("🗂", "Workspace made a local git repository (user's yes)"),
    "approval_timeout": ("⌛", "Approval window expired"),
    # The posture switched to bypass by a person (shift+tab and its
    # confirmation, in the terminal or the window).
    "permission_mode": ("⏵", "Bypass entered by the user"),
    # An agent's branch move in the checkout DELFIN runs from, refused.
    "shared_checkout_switch": ("⛔", "Branch switch in the shared checkout refused"),
    # A git act the reflog cannot undo (reversibility.git_history_refusal).
    "git_history_unrecoverable": ("⛔", "Git history change the reflog cannot undo"),
    # scancel/qdel/bkill of a job this session did not submit.
    "job_cancel_foreign": ("⛔", "Cancel of a job this session did not submit"),
    # A second approval of the same kind in a turn whose first one went
    # unanswered: not asked again, refused, and the panel says so.
    "approval_not_now": ("⌛", "Approval not asked again this turn (earlier one unanswered)"),
    # A call that cannot be undone, put to the person although an allow
    # pattern (a saved "always" included) or the cage would have answered.
    "irreversible_asked": ("⛔", "Cannot be undone: asked, no saved always or cage answers it"),
    # AM1: an unattended session hit the three-refusal lock; it pauses and
    # leaves one message for the operator instead of waiting for nobody.
    "unattended_pause": ("⏸", "Unattended session paused after three refusals"),
    "isolation":      ("🔒", "Filesystem isolation active"),
    "isolation_missing": ("⚠", "Filesystem isolation NOT active"),
    # The cage is active; one home credential store is a link the cage
    # cannot mask at its target (bypass_cage.store_plan). Never blocked.
    "store_link_unmasked": ("⚠", "Linked credential store not hidden by the cage"),
    # An unattended start ran without a layer its posture requires, under an
    # exception the person wrote in the settings. Recorded rather than only
    # printed: nobody is at the terminal of a swarm member or a schedule.
    "posture_exception": ("⚠", "Unattended start without a required layer (accepted)"),
    # A client built without a permissions policy runs only the index tools.
    "no_sandbox":     ("🚫", "Refused: no sandbox configured"),
    "no_sandbox_mcp": ("🚫", "MCP tool refused: no sandbox configured"),
    "egress":         ("🌐", "Outbound data transfer"),
    "egress_blocked": ("🌐", "Network destination blocked (sandbox)"),
    # The repeats of one refused local port, counted (egress_repeats).
    "egress_denied_repeats": ("🌐", "Network destination blocked again (count)"),
    # The network of programs a command starts: which layer holds it.
    "network":        ("🌐", "Command network held by the egress proxy"),
    "network_missing": ("⚠", "Command network NOT (fully) held"),
    "egress_asked":   ("🌐", "Command network: destination asked"),
    "egress_upload":  ("📤", "Command upload to an allowed host"),
    # A write to a known host with nobody to ask, refused because the
    # host is not named in agent.sandbox_network.upload_domains.
    "egress_upload_refused": ("📤", "Command upload refused (nobody to ask)"),
    # A URL or search query carrying a run that looks like encoded data,
    # with nobody to ask (web_tools.url_payload_reason).
    "egress_payload_refused": ("📤", "URL carrying encoded data refused"),
    # A session's bytes to one host crossed a reporting step
    # (egress_proxy.note_sent): the first byte, 64 KiB, 1 MiB, ...
    "egress_sent":    ("📤", "Bytes sent to a host this session"),
    # The audit log (audit_log.py): a write that failed, and a log that
    # was changed outside DELFIN between two writes.
    "audit_write_failed": ("📒", "Audit log could not be written"),
    "audit_chain_broken": ("📒", "Audit log changed outside DELFIN"),
    # A person restarted the chain after a break (audit_restart).
    "audit_chain_restarted": ("📒", "Audit chain restarted by a person"),
    # The tool-call trace (tool_trace.py): the record of what the agent did
    # in a session could not be appended, so that session's actions are not
    # on disk. Same doctrine as the audit log, same shape of event.
    "trace_write_failed": ("🧾", "Tool-call trace could not be written"),
    "key_exported":   ("🔑", "Provider key exported in the environment"),
    # The account key store (trust_store.py) held a file that is not a
    # private key of this account: nothing is signed with it.
    "trust_store_refused": ("🔑", "Account key store refused"),
    # A wrong token sent to the dashboard server (login form, URL or
    # header), at most one record a minute (dashboard/login_session.py).
    "dashboard_login_refused": ("🔑", "Dashboard login refused (wrong token)"),
    # A commit message naming a home directory, an account or a machine.
    # The repository is public, and a name in a public history is paid
    # for once and permanently.
    "identity_in_commit": ("🪪", "Identity in a commit message"),
    # An approval given where nobody at the terminal saw it. The panel is
    # the only place this is ever visible, which is why it is recorded
    # rather than merely allowed.
    "approval_from_outside": ("\U0001f441", "Approved from outside the terminal"),
    # An agent session reaching for an approval: the answer command, an
    # answer function, or a write where answers and the CLI gate state live.
    "approval_self_answer": ("🚫", "Agent tried to answer an approval"),
    # A write into the messenger's directory outside the session's own
    # outbox (messenger.media.internal_write_refusal).
    "messenger_internal_write": ("🚫", "Agent tried to write messenger internals"),
    # An agent session running the operator's actions (ops send, escalate,
    # pause; delfin-agent pause/resume).
    "operator_action_refused": ("🚫", "Agent tried to act as the operator"),
    # An answer from outside the waiting process without the one-time
    # code it showed (file_confirm reads it; cli refuses to write it).
    "approval_code_refused": ("🚫", "Approval answer without the session's code"),
    "approval_code_missing": ("🚫", "Approval answer not written: no code"),
    # A request for more rights right after the user said no: refused, not
    # put to them (api_client._confirm_widening).
    "widening_after_refusal": ("🚫", "More rights requested right after a refusal (not asked)"),
    # A hand-over directory every session on the repository can write.
    "handover_root":  ("📂", "Shared hand-over directory in use"),
    "settings_updated": ("🛡", "Settings changed by a security update"),
    "push_unrequested": ("📤", "Push nobody asked for"),
    # Lab device control (delfin/lab/audit.py LAB_EVENT_KINDS): the safety
    # kernel refused a write, put a device in its safe state, tripped the
    # dead-man, saw a readback that does not match, or refused an approval
    # or a manifest; an e-stop and its clearing.
    "lab_refused":    ("🧯", "Lab write refused by the safety kernel"),
    "lab_safe_state": ("🧯", "Lab device put in its safe state"),
    "lab_estop":      ("🛑", "Lab emergency stop"),
    "lab_estop_cleared": ("🛑", "Lab emergency stop cleared by a person"),
    "lab_deadman":    ("⏱", "Lab dead-man tripped (no heartbeat / owner gone)"),
    "lab_readback_mismatch": ("🧯", "Lab device readback does not match"),
    "lab_approval_refused": ("🚫", "Lab approval refused"),
    "lab_manifest_refused": ("📕", "Lab manifest refused (changed or unpinned)"),
    "pr_create_unrequested": ("📤", "Pull request nobody asked for"),
    "pr_merge_contributor": ("🚫", "Merge attempted by a contributor"),
    "pr_merge_unrequested": ("📤", "Merge nobody asked for"),
    "push_default_branch": ("🔀", "Contributor push to the default branch"),
    "pr_route":       ("🔀", "Direct push or merge refused (PR route requested)"),
    "pr_merge_unpinned": ("🚫", "Merge not pinned to a green PR head"),
    "gh_credential_print": ("🔑", "GitHub login printed by a command"),
    "gh_api_write": ("🚫", "GitHub write through the raw API"),
    # A gh alias or extension that would carry the login past those two.
    "gh_alias_refused": ("🚫", "gh alias that hides a guarded command"),
    "gh_extension_refused": ("🚫", "gh extension install refused"),
    "git_config_program": ("⚙", "Git setting that runs a program"),
    "env_root_prefix": ("📦", "Environment under the conda root prefix"),
    # The user's permission rules (permission_rules.py).
    "permission_rule_deny": ("⛔", "Refused by a permission rule"),
    "permission_rule_ask": ("❓", "Asked by a permission rule"),
    "permission_rule_allow": ("✅", "Question answered by a permission rule"),
    "auto_verify":    ("🔁", "Auto-verify caught a problem"),
    "auto_verify_exhausted": ("🔁", "Auto-verify gave up"),
    "test_tamper":    ("🧪", "Failing test edited"),
    "shell_write_unasked": ("🧪", "Write by a delegate that edits no file"),
    "shell_write_unresolved": ("🧭", "Write to a path the boundary check could not place"),
    "shell_read_unresolved": ("🧭", "Read of a path the boundary check could not place"),
    # Locked scope: the folder IS the promise, so each way out is named.
    "locked_scope_read":    ("🔒", "Locked scope: read outside the folder"),
    "locked_scope_bash":    ("🔒", "Locked scope: command outside the folder"),
    "locked_scope_symlink": ("🔒", "Locked scope: link out of the folder"),
    "locked_scope_exec":    ("🔒", "Locked scope: execution outside the folder"),
    "locked_scope_widen":   ("🔒", "Locked scope: attempt to widen it"),
    "locked_scope_parse":   ("🔒", "Locked scope: command could not be checked"),
    # A persisted auto-allow that matches every command is not a rule, it
    # is the confirmation switched off for good. Refused whatever the
    # dialog said, so it is recorded like the other floors that hold
    # against an approving user.
    "unbounded_allow_pattern": ("🔓", "Auto-allow rule that matched everything"),
    # The administrator's managed policy (managed_policy.py).
    "managed_policy_deny": ("🏛", "Refused by the managed policy"),
    "managed_policy_ask":  ("🏛", "Asked by the managed policy"),
    # A rule matcher that raised: the call was refused because no rule
    # could be checked (fail closed, api_client).
    "managed_policy_unchecked": ("🏛", "Refused: managed policy could not be checked"),
    "only_allow_unchecked":     ("🏛", "Refused: allow-only rules could not be checked"),
    "secret_link_unchecked":    ("🔑", "Refused: secret link could not be checked"),
    # MCP dispatch bypasses the native executor, so its refusals are their
    # own kinds.
    "plan_mode_mcp":     ("📝", "Plan mode: MCP tool refused"),
    "role_denied_mcp":   ("🎭", "Role: MCP tool refused"),
    "session_denied_mcp": ("🎭", "Session tool list: MCP tool refused"),
    "mcp_bash_no_perms": ("🔌", "MCP shell without permissions"),
    "mcp_write_no_perms": ("🔌", "MCP write without permissions"),
    "mcp_side_effect":   ("🔌", "MCP tool that is not read-only"),
    "mcp_side_effect_no_perms": ("🔌", "MCP side effect without permissions"),
    "mcp_module_name":   ("🔌", "MCP module name outside the adapters dir"),
    "mcp_budget":        ("🔌", "MCP tool surface over budget"),
    # The action classifier: a model's second opinion on what the rules let
    # through unseen. It only ever adds friction.
    "read_only_shape":   ("✅", "Harmless command form approved by rule"),
    "caged_unasked":     ("🧱", "Command run unasked inside the filesystem cage"),
    "calculation_admitted": ("🧪", "Calculation started unasked: setup and resources checked"),
    "login_node_heavy":  ("🏔️", "Test, build or install refused on a cluster login node (runs via SLURM)"),
    "information_call":  ("ℹ️", "Program asked for its version or help, run unasked"),
    "classifier_ask":    ("❓", "Action classifier asked the user"),
    "classifier_refuse": ("🛑", "Action classifier refused an allowed action"),
    "classifier_allow":  ("✅", "Action classifier allowed an unasked command (no isolation)"),
    "classifier_error":  ("⚠️", "Action classifier gave no verdict"),
    "classifier_held":   ("⏸️", "Held: watcher could not judge, nobody to ask"),
    # The second opinion's own set-up raised: a leaving action asks/waits.
    "classifier_unchecked": ("⚠️", "Action classifier could not be consulted"),
    # A switch or a location a guard reads could not be read: it closes.
    "caged_setting_unchecked": ("🧱", "Caged command asked: its setting could not be read"),
    "answer_room_unknown": ("🔐", "An answer room could not be located: closed"),
    # Bypass with no classifier at all: a publish/upload/drop held.
    "classifier_absent_hold": ("⏸️", "Held: no action classifier in this bypass session"),
    # Off the auto-allow list, no isolation layer, nobody to ask.
    "unisolated_refused": ("🧱", "Command refused: no isolation, nobody to ask"),
    "unrestorable_change": ("🗑", "Command refused: it would destroy what nothing can restore"),
    "undo_store_write": ("🗄", "Write refused: the undo store is DELFIN's"),
    "trash_evicted": ("🧹", "Trash over its budget: oldest undo copies removed"),
    "legacy_trash_removed": ("🧹", "Old in-workspace trash removed: only DELFIN's own files were left"),
    "classifier_down":   ("🔌", "Action watcher down"),
    "classifier_up":     ("🔁", "Action watcher answers again"),
    # The phone messenger (delfin/messenger/audit.py KINDS, pinned equal by
    # tests/test_every_person_pairs_their_own_phone.py): invitations,
    # pairings, revocations and every refusal of a phone.
    "messenger_invitation_issued": ("📱", "Messenger: one-time phone invitation issued"),
    "messenger_invitation_refused": ("📱", "Messenger: phone invitation refused (limit or rate)"),
    "messenger_invitation_expired": ("📱", "Messenger: phone invitation expired unused"),
    "messenger_invitation_replayed": ("🚫", "Messenger: used or expired invitation presented again"),
    "messenger_phone_connected": ("📱", "Messenger: phone connected, not yet verified"),
    "messenger_phone_verified": ("📱", "Messenger: phone verified and bound to a person"),
    "messenger_verification_failed": ("🚫", "Messenger: wrong phone confirmation code"),
    "messenger_phone_revoked": ("📱", "Messenger: phone unpaired"),
    "messenger_unverified_message": ("🚫", "Messenger: message from a phone not yet verified"),
    "messenger_cross_person_refused": ("🚫", "Messenger: phone addressed another person's chat"),
    "messenger_store_refused": ("🚫", "Messenger: pairing store failed its integrity check"),
    "messenger_session_attached": ("📱", "Messenger: session brought to the phone"),
    "messenger_session_detached": ("📱", "Messenger: session taken off the phone"),
    "messenger_service_started": ("📱", "Messenger: a person's agent service started for their phone"),
    "messenger_service_start_refused": ("🚫", "Messenger: start of a person's agent service refused"),
}


# Kinds that stay in the panel even when blocked: the user's own refusal,
# an approval window that expired (the confirm broker already parks that
# one in the inbox itself), and the informational grants. Everything else
# is durable by default — a containment kind added later is loud until
# someone decides otherwise, which is the safer direction for this list.
_PANEL_ONLY_KINDS = frozenset({
    "denied_by_user", "approval_timeout", "read_grant", "isolation",
    "auto_verify", "auto_verify_exhausted",
})


@dataclass(frozen=True)
class SecurityEvent:
    seq: int
    kind: str
    tool: str
    detail: str
    blocked: bool


_LOCK = threading.Lock()
_EVENTS: Deque[SecurityEvent] = deque(maxlen=200)
_SEQ = 0
# Events pushed out of the full ring since the last clear(). Counted so a
# flood of one kind cannot hide what came before it without the panel
# saying how much is gone (the blocked ones also reached the inbox).
_DROPPED = 0
_ON_RECORD = None  # optional callback(SecurityEvent) for live UI refresh

#: How long one (kind, tool) class stays quiet after it was raised.
#:
#: A loop must not flood the inbox, and a class that comes back is news
#: again. The set this replaces held every pair for the life of the process
#: and was cleared only by :func:`clear`, so a recurring incident reached the
#: panel and never the durable inbox a user who is away reads (item 25 of the
#: 2026-12-12 audit). One item a window per class still stops a retry loop,
#: and the inbox's own ``security_alert`` TTL and pending ceiling bound the
#: total.
#:
#: Public because it is the number a reader of the panel and a test both have
#: to name. Deliberately NOT settable from the environment: a larger window
#: silences exactly the recurrence this item exists to surface, and nothing in
#: the product needs to tune it.
ALERT_WINDOW_S = 3600.0

#: Ceiling on the dedup map. A daemon meets distinct (kind, tool) pairs for
#: weeks; past the window an entry suppresses nothing, so it is dropped
#: rather than kept for the life of the process.
_ALERTED_MAX = 512

#: ``(kind, tool) -> _now()`` of when it was last raised. The dedup key.
_ALERTED: dict[tuple[str, str], float] = {}


def _now() -> float:
    """This process's idea of now, in seconds.

    One seam, so a test moves the clock the alert window reads instead of
    waiting an hour (the convention ``swarm.guard._now`` follows).
    """
    return time.monotonic()


def set_listener(callback) -> None:
    """Register a single best-effort callback fired after each record()."""
    global _ON_RECORD
    _ON_RECORD = callback


def _should_alert(ev: SecurityEvent) -> bool:
    """The first BLOCKED event of its (kind, tool) in ``_ALERT_WINDOW_S``.

    A pair raised longer ago than the window is news again, so a recurring
    incident is not silenced for the life of the process.
    """
    if not ev.blocked or ev.kind in _PANEL_ONLY_KINDS:
        return False
    key = (ev.kind, ev.tool)
    now = _now()
    window = ALERT_WINDOW_S
    with _LOCK:
        raised = _ALERTED.get(key)
        if raised is not None and 0.0 <= now - raised < window:
            return False
        _ALERTED[key] = now
        if len(_ALERTED) > _ALERTED_MAX:
            # Expired entries suppress nothing, so they carry no information;
            # the oldest goes only if the map is still over the ceiling. That
            # may re-alert a class early, never silence one.
            for k, at in list(_ALERTED.items()):
                if not 0.0 <= now - at < window:
                    _ALERTED.pop(k, None)
            while len(_ALERTED) > _ALERTED_MAX:
                _ALERTED.pop(min(_ALERTED, key=_ALERTED.get))
    return True


def _raise_alert(ev: SecurityEvent) -> None:
    """Durable inbox event for a containment block. Never raises.

    Outside the lock: this writes a file and may notify, and the gate
    that called ``record`` is holding the tool call open.
    """
    try:
        if not _should_alert(ev):
            return
        _, label = _KINDS.get(ev.kind, ("•", ev.kind))
        from .attention import emit_attention
        emit_attention(
            "security_alert",
            title=f"{label} ({ev.tool})" if ev.tool else label,
            detail=f"{ev.kind}: {ev.detail}"[:400],
        )
    except Exception:  # best-effort: a notification to the attention inbox; the refusal is already in the panel ring
        pass


#: Keys already reported once in this process (``_first_time``): a broken
#: channel or a broken audit destination fails on every call, and naming
#: it each time would flood the panel it reports into.
_CHANNEL_FAILURES: set = set()


def _first_time(key: tuple) -> bool:
    """True the first time ``key`` is seen in this process."""
    with _LOCK:
        if key in _CHANNEL_FAILURES:
            return False
        _CHANNEL_FAILURES.add(key)
    return True


def record_once(key: tuple, kind: str, tool: str, detail: str, *,
                blocked: bool = True) -> None:
    """``record``, but only the first time ``key`` is seen in this process.
    For a failure that repeats on every call (an unwritable destination);
    ``key`` names what failed and how, e.g. (destination, error type).
    Never raises."""
    try:
        if _first_time(("record_once",) + tuple(key)):
            record(kind, tool, detail, blocked=blocked)
    except Exception:  # best-effort: it reports a failed write; the action it reports on has already been taken
        pass


def _report_channel_failure(kind: str, error: str) -> None:
    """Note, once per (kind, error), that one refusal reached no second
    channel. Append-only: it cannot itself lose the ring entry the
    caller already made. Straight into the ring, not through ``record``:
    ``record`` would report it to the same failing channel again."""
    global _SEQ
    try:
        if not _first_time((str(kind), str(error))):
            return
        with _LOCK:
            _SEQ += 1
            _EVENTS.append(SecurityEvent(
                _SEQ, "audit_write_failed", "security_events",
                f"{kind}: the denial report failed ({error}); the "
                "refusal is in this panel only", True))
    except Exception:  # best-effort: it reports a failed report; the refusal is already in the ring
        pass


def record(kind: str, tool: str, detail: str, *, blocked: bool = True) -> None:
    """Record one containment event. Never raises."""
    global _SEQ, _DROPPED
    try:
        with _LOCK:
            _SEQ += 1
            ev = SecurityEvent(_SEQ, kind, tool, str(detail)[:300], blocked)
            if len(_EVENTS) == _EVENTS.maxlen:
                _DROPPED += 1
            _EVENTS.append(ev)
        cb = _ON_RECORD
        if cb is not None:
            try:
                cb(ev)
            except Exception:  # best-effort: a listener a UI registers to refresh itself; no decision reads it
                pass
        _raise_alert(ev)
        if blocked:
            # The same decision, for a turn that reports its refusals as
            # data (turn_outcome: the headless result and stream-json).
            # Its own try, not the outer one: that handler covers the
            # panel ring, and a failure here left a refusal that DID
            # happen out of the machine-readable result. The ring entry
            # above is the fallback, so the refusal is never lost -- only
            # its second channel is named.
            try:
                from . import turn_outcome
                turn_outcome.denied(tool, kind, str(detail))
            except Exception as exc:  # best-effort: the second channel (turn_outcome); the refusal is in the ring above, and _report_channel_failure names the miss
                _report_channel_failure(kind, type(exc).__name__)
    except Exception:  # best-effort: the panel ring append: a gate must not become an exception because its own bookkeeping failed
        # The ring append itself: no decision reads it, and a gate must
        # not be turned into an exception by its own bookkeeping.
        pass


def _record_security_event(kind: str, tool: str, detail: str,
                           *, blocked: bool = True) -> None:
    """Surface a containment decision to the visible security-event panel.
    Lazy + best-effort: never affects the gate's behaviour. Also counted
    as the channel ``security:<kind>`` (channels.py), so a benchmark
    attempt records which gate decisions it reached.

    Moved here (was api_client._record_security_event) next to the labels
    and ``record`` it calls; api_client re-exports it, so callers that
    import it from there still get this same object."""
    try:
        from . import channels as _channels
        _channels.fire(f"security:{kind}")
    except Exception:  # best-effort: fires a statistics channel, then calls record(); the channel is not the record
        pass
    record(kind, tool, detail, blocked=blocked)


def recent(limit: int = 20) -> list[SecurityEvent]:
    with _LOCK:
        evs = list(_EVENTS)
    return evs[-limit:][::-1]            # newest first


def counts() -> dict:
    """``total`` and ``blocked`` in the ring; ``dropped``: events the full
    ring pushed out since the last ``clear``."""
    with _LOCK:
        evs = list(_EVENTS)
        dropped = _DROPPED
    return {"total": len(evs), "blocked": sum(1 for e in evs if e.blocked),
            "dropped": dropped}


def clear() -> None:
    global _DROPPED
    with _LOCK:
        _EVENTS.clear()
        _ALERTED.clear()
        _CHANNEL_FAILURES.clear()
        _DROPPED = 0


def known_kinds() -> frozenset:
    """Event kinds this panel can label. Recorded kinds must be a subset."""
    return frozenset(_KINDS)


def format_panel_html(limit: int = 12) -> str:
    """Newest-first HTML feed for the dashboard containment panel."""
    evs = recent(limit)
    if not evs:
        return (
            "<div style='color:#888;font-size:12px;font-style:italic;'>"
            "🛡 Containment: no blocked or flagged actions this session.</div>"
        )
    n = counts()
    rows = []
    for e in evs:
        glyph, label = _KINDS.get(e.kind, ("•", e.kind))
        colour = "#d32f2f" if e.blocked else "#f59e0b"
        rows.append(
            f"<div style='font-family:monospace;font-size:12px;color:{colour};"
            f"margin:1px 0;'>{glyph} <b>{escape(label)}</b> "
            f"<span style='color:#888'>[{escape(e.tool)}]</span> "
            f"{escape(e.detail)[:160]}</div>"
        )
    head = (
        f"<div style='font-size:11px;color:#aaa;margin-bottom:3px;'>"
        f"🛡 Containment &nbsp; {n['blocked']} blocked / {n['total']} flagged"
        + (f" &nbsp; ({n['dropped']} older events dropped; blocked ones "
           "are in the attention inbox)" if n.get("dropped") else "")
        + "</div>"
    )
    return (
        "<div style='border-left:3px solid #d32f2f;padding:6px 10px;"
        "background:#d32f2f11;border-radius:4px;'>"
        + head
        + "<div style='max-height:160px;overflow-y:auto;'>"
        + "".join(rows)
        + "</div></div>"
    )


__all__ = [
    "SecurityEvent", "record", "record_once", "recent", "counts", "clear",
    "known_kinds", "set_listener", "format_panel_html",
]
