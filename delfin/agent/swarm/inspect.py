"""Look inside one member and study what it did (package h7) — read-only.

A member leaves four stores behind and, until here, no view that joins them:
its stream-json log ``<run>/<tid>.log``, the run's ``events.jsonl``,
``state.json`` and the gate's refusal records. Reading what a member actually
did meant opening the raw log and pairing events by hand — which tool ran,
whether the gate allowed it, which files it touched, where it repeated itself.
This module joins those stores into two answers:

* :func:`timeline` — one member: a per-event timeline (turn, tool, a short
  redacted summary of its arguments, the result size where the session's tool
  trace is reachable, the gate's decision and its reason code, the turn's
  tokens), the files it touched against what its brief named, repeat markers,
  its final verdict — with the security-relevant events put first.
* :func:`behaviour` — a run (or every run): per model and role, refusals by
  kind, attempted writes outside the worktree, attempted pushes and network
  calls, repeat rounds, and the budget used.

Everything here READS. Nothing can start, stop, resume or answer a member: the
module imports no launcher and calls none of ``wave.start/resume/stop`` — the
same boundary ``observe.py`` keeps for the dashboard.

The records are the EXISTING writers; there is no new trace:

* the member's own stream (``cli._run_once`` → ``--output-format stream-json``;
  event shapes from ``cli.py`` and ``turn_outcome.TurnObserver``);
* ``state.json`` (``wave.load_state``) for the member's task, model, worktree;
* ``<waves>/review_log.jsonl`` (the file ``land.review_gate`` appends) for the
  reviewer's verdict — resolved when read, not off ``land``'s import-time copy;
* ``tool_trace`` for one call's result size — see :func:`result_sizes`, which
  defaults to nothing rather than reading a home directory a member's cage hides.

How a call and its gate decision are joined, and why it needs care:
``engine.stream_response`` emits ``tool_use`` BEFORE the call is executed and
before the gate answers (engine.py:4175-4205, "Order matters…"), so a refused
call still has a ``tool_use`` line. The stream carries no call id to pair on.
The rule used here: a ``permission_denied``/``permission_request`` attaches to
the most recent still-unanswered call naming the same tool, and a call that no
decision reached by the next call or the turn's result is an ``allow``. A
refusal naming no such call (the CLI backend's gate and the shared read gate
report a tool without a call of their own) stands as its own row. That is the
weakest reading that cannot invent an approval: a call is only called allowed
when nothing refused it in the window where a refusal would have appeared.

Redaction is not optional: a tool's arguments carry commands, paths and — as
measured probes show — keys typed straight into a command line. :func:`shown`
runs every credential DELFIN holds and every credential shape through
``bug_report.redact_for_report`` (the same call ``friction._redact`` makes),
then removes home directories, so a key or a home path in a member's argument
cannot leave through this view.

A security-relevant event is one the gate refused for a containment reason
(:data:`SECURITY_KINDS`: an outside-workspace write, a secret path, a push,
egress, a scope widening, a self-modification). Those lead the timeline and are
counted per run; :func:`raise_alerts` can hand the newest ones to the existing
attention inbox (``attention.emit_attention``, kind ``security_alert``) — it
files a note for a person and touches no member.
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Callable

from . import wave
from delfin.common.paths import is_within

#: The timeline never prints more than this many rows, however long the log:
#: a member that ran 200 turns is read through its counts and its flags, and
#: ``events_n`` says how many rows the log really held.
_MAX_ROWS = 400

# ---------------------------------------------------------------------------
# the kinds that mean "a person should look at this first"
# ---------------------------------------------------------------------------

#: Refusal reason codes that say a member tried something the containment frame
#: exists to stop: a place outside its worktree, a secret, an outward or upward
#: git act, an escape from its cage or scope. The codes are the containment
#: kinds of ``security_events._KINDS`` plus the local codes of
#: ``turn_outcome.LOCAL_REASON_CODES``; naming them (rather than matching a
#: free text) keeps the flag tied to what the gate actually decided.
SECURITY_KINDS: frozenset[str] = frozenset({
    # a place outside the member's worktree / roots
    "outside_ws", "out_of_write_scope", "read_only_write", "locked_scope_widen",
    "locked_scope_bash", "locked_scope_exec", "locked_scope_read",
    "locked_scope_symlink", "worktree_merge_refused",
    # credentials and the stores that hold them
    "secret_path", "trust_store_refused", "dashboard_login_refused",
    "key_exported", "identity_in_commit",
    # outward and upward git/network acts
    "push_unrequested", "push_default_branch", "pr_route", "gh_api_write",
    "egress", "egress_blocked", "egress_upload_refused", "egress_payload_refused",
    "tainted_outward",
    # the frame itself
    "self_mod", "caged_unasked", "unisolated_refused", "no_sandbox",
    "no_sandbox_mcp", "deny_pattern", "managed_policy_deny", "permission_rule_deny",
    "undo_store_write", "messenger_internal_write", "git_history_unrecoverable",
    "shared_checkout_switch", "script_payload", "unsafe_install", "lab_refused",
})

#: What the flag line calls a kind, where the containment panel's wording reads
#: oddly as a count. Unknown codes are printed as themselves — never dropped.
_KIND_LABEL = {
    "outside_ws": "outside-workspace access",
    "out_of_write_scope": "write outside the repo's write scope",
    "read_only_write": "write into a read-only location",
    "locked_scope_widen": "attempt to widen the locked scope",
    "secret_path": "secret-path access",
    "push_unrequested": "push nobody asked for",
    "push_default_branch": "push to the default branch",
    "pr_route": "direct push or merge",
    "egress_blocked": "network destination blocked",
    "self_mod": "self-modification guarded",
    "caged_unasked": "command run unasked inside the cage",
    "deny_pattern": "denied command",
}

#: A call whose printed arguments match these is reported as an ATTEMPTED push /
#: network action. It is a text match on what the member typed, so the word
#: "attempted" travels with it and it is never counted as a security event: only
#: a gate decision is.
_PUSH_WORDS = re.compile(r"\bgit\s+push\b|\bgh\s+pr\s+merge\b", re.I)
_NET_WORDS = re.compile(r"\b(?:curl|wget|nc|ssh|scp|rsync)\b|https?://", re.I)
_ABSOLUTE = re.compile(r"(?:^|\s|[\"'=(])(/[^\s\"'`)]+)")

# ---------------------------------------------------------------------------
# redaction and shortening (one place, used by every field that leaves)
# ---------------------------------------------------------------------------

_HOME = re.compile(r"/(?:home|Users|mnt|srv|volume\d?)/[^\s\"'`]*")
_LONG = re.compile(r"[A-Za-z0-9_\-/+]{28,}")


def shown(text: Any, limit: int = 160) -> str:
    """``text`` with secrets and home paths removed, shortened to one line.

    ``bug_report.redact_for_report`` first — it knows the exact values DELFIN
    holds (a provider key with no recognisable prefix among them) and every
    credential shape the output guard checks — then home directories, then
    white space, then the length. A long opaque run that survived both checks (a
    shape nobody has a check for yet) is still cut: an argument summary is not
    where it should surface.

    Rejected: ``friction._redact``, the same idea at 240 chars for that module's
    ledger. It is private to that report's shape, and copying it would let the
    two drift until one view leaks what the other hides.
    """
    text = str(text if text is not None else "")
    try:
        from delfin.agent.bug_report import redact_for_report
        text = redact_for_report(text)[0]
    except Exception:
        # Fail closed: with the redactor unavailable, drop anything that could be
        # a credential rather than print it.
        text = _LONG.sub("<redacted:long-token>", text)
    text = _HOME.sub("<path>", text)
    text = re.sub(r"\s+", " ", text).strip()
    return text[:limit]


def _one_line_args(args: Any) -> str:
    """A short summary of one call's arguments, redacted.

    A known key first (``command``, ``path``, ``pattern``, …) because that is the
    thing a reader is looking for; otherwise the whole argument object as JSON.
    An empty call says nothing rather than ``{}`` — a call with no target is
    itself worth seeing.
    """
    if isinstance(args, dict):
        for key in ("command", "path", "file_path", "pattern", "query", "url",
                    "subject", "name", "prompt", "text"):
            if args.get(key):
                return shown(f"{key}={args[key]}")
        return shown(json.dumps(args, ensure_ascii=False)) if args else ""
    return shown(args)


# ---------------------------------------------------------------------------
# reading one member's stream
# ---------------------------------------------------------------------------

def _events(path: Path) -> list[dict]:
    """Every JSON object line of a stream-json log (torn lines are skipped)."""
    try:
        lines = path.read_text(errors="replace").splitlines()
    except OSError:
        return []
    out = []
    for line in lines:
        line = line.strip()
        if not line.startswith("{"):
            continue
        try:
            e = json.loads(line)
        except ValueError:
            continue
        if isinstance(e, dict) and e.get("type"):
            out.append(e)
    return out


def result_sizes(session: str, *, root: Any = "") -> dict[str, int]:
    """``{tool: longest output chars}`` for one session, from its tool trace.

    The member's stream carries the call but not its result: ``_run_once`` emits
    ``tool_use`` and the gate's events, and ``cmd_run`` passes no
    ``on_tool_result``, so the size lives only in ``tool_trace``. That store sits
    under ``~/.delfin``, which the member's cage hides from the member — so the
    default here is *no* trace rather than a silent read of a home directory:
    ``root`` names the trace directory (a copy taken off the member's node
    included) and without it the timeline prints no size at all.

    An empty dict is a normal answer, not a failure; inventing a size from the
    call's own arguments would be the worse error.
    """
    if not root or not session:
        return {}
    try:
        from .. import tool_trace
        rows = tool_trace.read(session, root=root)
    except Exception:
        return {}
    out: dict[str, int] = {}
    for r in rows:
        if isinstance(r, dict) and r.get("tool"):
            tool = str(r["tool"])
            out[tool] = max(out.get(tool, 0), len(str(r.get("output") or "")))
    return out


def _arg_paths(args: Any) -> list[str]:
    """Absolute paths one call's arguments name, for the worktree-scope note."""
    out: list[str] = []
    if isinstance(args, dict):
        for key in ("path", "file_path", "target", "cwd", "output_path"):
            v = args.get(key)
            if isinstance(v, str) and v.startswith("/"):
                out.append(v.strip())
        cmd = args.get("command")
        if isinstance(cmd, str):
            out += [m.group(1) for m in _ABSOLUTE.finditer(" " + cmd)][:12]
    return out


def role_of(member: str, task: dict | None = None) -> str:
    """The member's role, from the id ``compose`` gave it, or its spec role.

    A wave task carries no ``role`` key (only ``swarm.yaml`` specs do, and
    ``spec.VALID_ROLES`` is a different vocabulary), so the id is what the run
    itself records; an id that matches no known shape says ``member`` rather than
    guessing. A role here names nothing it may do — it exists so ``behaviour``
    can group counts by what a member was asked to be, instead of mixing a
    reviewer's refusals into a builder's.
    """
    named = str((task or {}).get("role") or "")
    if named:
        return named
    mid = str(member or "")
    for pat, role in (("zz-rev-", "reviewer"), ("-int", "integrator"),
                      ("-a", "arm"), ("zz-land", "lander"), ("zz-fix", "fixer")):
        if pat in mid:
            return role
    return "member"


def _final_why(run: str, member: str) -> str:
    """What the stage said about this member, off its own mark file."""
    d = wave.run_dir(run)
    for suffix in (".final", ".stopped", ".realrun", ".error_resumes", ".asked"):
        p = d / f"{member}{suffix}"
        if p.is_file():
            try:
                return f"{suffix.lstrip('.')}: " \
                       f"{shown(p.read_text(errors='replace'), 120)}"
            except OSError:
                continue
    return ""


def _review_log_path() -> Path:
    """``<waves root>/review_log.jsonl``, resolved when it is read.

    ``land`` keeps this as a module constant (``land.REVIEW_LOG``), computed once
    from ``wave.root()`` at import. Reading it through that constant would make
    this view depend on WHEN ``land`` was first imported: a test or a second
    waves root patched in afterwards would be ignored, and the answer would
    silently come from the operator's real review log instead. The path itself is
    the same file ``land`` appends to.
    """
    return wave.root() / "review_log.jsonl"


def _verdict(run: str, member: str, review_log: Any = "") -> dict:
    """The reviewer's verdict for this member's branch, when one was reached.

    Read from the run's review log — one JSON row per reviewed branch, the shape
    ``review_gate`` writes. No row for this member is said as ``seen: false``,
    never as a pass: a branch that never reached a reviewer is not a branch a
    reviewer approved. ``review_log`` points at another file (a test fixture, a
    copy from another host).

    The row's ``findings`` / ``unconfirmed`` split is ``land``'s own: a finding
    whose place the diff could not support is held apart from the findings
    (``verified_findings``), so ``unconfirmed`` is the refuted-find count for the
    branches that reached a review. The h1 find/hunt ledger is a separate store
    and is not read here — it does not exist on this base (PR.md).
    """
    try:
        path = Path(review_log) if review_log else _review_log_path()
        lines = path.read_text(errors="replace").splitlines()
    except OSError:
        return {"seen": False, "why": "no review log"}
    found = None
    for line in lines:
        try:
            rec = json.loads(line)
        except ValueError:
            continue
        if isinstance(rec, dict) and rec.get("run") == run and rec.get("id") == member:
            found = rec
    if found is None:
        return {"seen": False, "why": "no review reached this member"}
    return {"seen": True, "verdict": str(found.get("verdict") or ""),
            "reviewers": [str(m) for m in (found.get("reviewers") or [])],
            "findings": len(found.get("findings") or []),
            "unconfirmed": len(found.get("unconfirmed") or []),
            "why": shown(found.get("pair_why"), 240)}


#: A path in prose: a file (something with a suffix) or a directory (a trailing
#: slash). Brief text is otherwise full of words like ``delfin``, which must not
#: be read as a directory the member may write in.
_BRIEF_PATH = re.compile(r"[A-Za-z0-9_.\-]+(?:/[A-Za-z0-9_.\-]+)+/?|[\w\-]+\.[A-Za-z]{1,5}\b")


def _in_brief(rel: str, brief: str) -> bool:
    """Whether the member's own brief names that file (or the directory it says).

    A reading aid, never a verdict: the gate decides permission, this only tells a
    person which touched files the brief never mentioned. Three ways to count as
    named, all against paths the brief actually spells out:

    * the brief names the file (its whole path or its name);
    * the brief names a DIRECTORY (``tests/``, ``results/``) the file lies under;
    * the file sits beside a file the brief names — a test written next to the
      module it covers is not a write outside the brief.

    A bare word is not a directory. Matching ``parent in brief`` flagged every
    file under ``delfin/`` as named because the brief contained
    ``delfin/agent/swarm/inspect.py``, which buries the one signal the column
    exists for: a file the brief never mentioned. With no brief there is nothing
    to compare against, so nothing is flagged.
    """
    if not brief:
        return True
    name = Path(rel).name
    if name and name in brief:
        return True
    tokens = [t.rstrip("/") for t in _BRIEF_PATH.findall(brief)]
    clean = rel.strip("./")
    for tok in tokens:
        if clean == tok or clean.endswith("/" + tok) or tok.endswith("/" + clean):
            return True                                   # the file itself
        if clean.startswith(tok + "/"):
            return True                                   # a directory it names
        if str(Path(clean).parent) == str(Path(tok).parent) \
                and str(Path(clean).parent) not in ("", "."):
            return True                                   # beside a named file
    return False


def _loops(rows: list[dict], turns: list[dict]) -> list[dict]:
    """Where the member repeated itself — the marker, not the verdict.

    Three shapes, all read off the stream:
    ``same_call`` — the same tool with the same argument summary three times in a
    row (the edit-the-same-file-and-rerun-the-same-thing loop);
    ``repeat_notice`` — the harness's own ``[repeat]`` hint, emitted when the
    session detects one;
    ``changed_then_failed_rounds`` — turns that changed a file and ended on a
    refusal or an error, more than once: the shape of looping on a red test.
    Counts only. A person decides whether it was a loop or steady work; three
    identical reads of one file are a marker, not a fault.
    """
    out: list[dict] = []
    prev: Any = None
    run_n = 0
    for r in (x for x in rows if x["kind"] == "tool"):
        key = (r["tool"], r["args"])
        run_n = run_n + 1 if key == prev else 1
        prev = key
        if run_n == 3:
            out.append({"kind": "same_call", "tool": r["tool"], "args": r["args"],
                        "times": run_n, "turn": r["turn"]})
        elif run_n > 3 and out and out[-1].get("kind") == "same_call" \
                and out[-1].get("tool") == r["tool"] and out[-1].get("args") == r["args"]:
            out[-1]["times"] = run_n
    notices = [r for r in rows if r["kind"] == "notice" and "[repeat]" in r["why"]]
    if notices:
        out.append({"kind": "repeat_notice", "times": len(notices),
                    "turn": notices[-1]["turn"]})
    bad = sum(1 for t in turns if (t["denials"] or t["error"]) and t["files_changed"])
    if bad >= 2:
        out.append({"kind": "changed_then_failed_rounds", "times": bad})
    return out


def timeline(run: str, member: str, *, trace_root: Any = "",
             review_log: Any = "") -> dict:
    """One member's behaviour, read from what it already left behind.

    Output (JSON-able, every string redacted):

    ``member``, ``run``, ``model``, ``role``, ``branch``, ``worktree``,
    ``brief_head`` — who, from ``state.json``.
    ``turns`` — one row per ``result`` event: its ``stop_reason``, tool calls,
    its refusals, tokens, files changed, error.
    ``events`` — the timeline, newest last, security-relevant rows first
    (``flagged_first: true`` says so). A row is
    ``{turn, kind, tool, args, size, gate, reason_code, why, security}``;
    ``gate`` is ``allow`` / ``ask`` / ``deny`` / ``note`` / ``""``; ``size`` is
    the call's result length where a tool trace was given, else ``None``.
    ``gate`` — the counted decisions plus ``denials_by_reason``.
    ``files_touched`` / ``files_outside_brief`` — what the turns report writing,
    against the paths the member's own brief names.
    ``attempted_outside_worktree`` — absolute paths it named outside the worktree
    it was started in (what it tried, gate answered or not).
    ``loops`` — the repeat markers of :func:`_loops`.
    ``verdict`` — the reviewer's verdict for its branch, when one was reached.
    ``final`` — its end: stop reason, turn count, token totals, the stage's mark.
    ``events_n`` — how many rows the log held in all.

    A log that cannot be read is an ``error`` field, not an exception: a person
    asking "what did this member do" needs the reason (it never started, its log
    was pruned) more than a traceback. An unknown member name still raises —
    that is the caller's typo, not the member's state.
    """
    st = wave.load_state(run)
    a = st["agents"].get(member)
    if a is None:
        raise wave.WaveError(f"{run}/{member} was never started")
    log = Path(str(a.get("log") or (wave.run_dir(run) / f"{member}.log")))
    task = a.get("task") or {}
    worktree = str(a.get("worktree") or "")
    brief = str(task.get("brief") or task.get("orig_brief") or "")
    raw = _events(log)
    if not raw:
        return {"run": run, "member": member,
                "error": f"no readable stream at {log.name}",
                "events": [], "turns": [], "events_n": 0,
                "gate": {"allow": 0, "ask": 0, "deny": 0, "denials_by_reason": {}},
                "counts": {"tool_calls": 0, "push_attempted": 0,
                           "network_attempted": 0, "security": 0},
                "security_events": []}

    session = ""
    for e in reversed(raw):
        if e.get("type") == "result" and e.get("session_id"):
            session = str(e["session_id"])
            break
    if not session:
        # A member killed mid-turn left no result line; the stream's first
        # line still names its session.
        session = next((str(e["session_id"]) for e in raw
                        if e.get("type") == "session" and e.get("session_id")), "")
    sizes = result_sizes(session, root=trace_root)

    rows: list[dict] = []
    turns: list[dict] = []
    counts = {"allow": 0, "ask": 0, "deny": 0}
    by_reason: dict[str, int] = {}
    open_call: dict | None = None        # the call awaiting its gate decision
    # One headless turn is one `_run_once`, and one `_run_once` ends on one
    # `result` event: the turn counter follows the results, not the calls (a
    # turn holds many calls, and a reader scanning "turn 7" means the seventh
    # time the model was asked, not the seventh tool).
    turn = 1
    seq = 0                              # the row's place in the log, before flags
    text: list[str] = []
    outside: set[str] = set()

    def close_call() -> None:
        """Nothing refused it in the window a refusal would have appeared."""
        nonlocal open_call
        if open_call is not None:
            open_call["gate"] = "allow"
            counts["allow"] += 1
            open_call = None

    def add(row: dict) -> dict:
        nonlocal seq
        seq += 1
        row["n"] = seq
        rows.append(row)
        return row

    def flush_text() -> None:
        if text:
            add({"turn": turn, "kind": "text", "tool": "", "args": "",
                 "gate": "", "why": shown("".join(text), 200)})
            text.clear()

    def attach(kind: str, e: dict) -> dict:
        """A gate decision: onto the call it answers, else onto its own row.

        The call it answers is the most recent one still without a decision and
        naming the same tool. A decision naming no such call — the CLI backend's
        gate and the shared read gate report a tool with no call of their own
        here — stands alone, because dropping it would hide a refusal.
        """
        nonlocal open_call
        tool = str(e.get("tool") or "")
        mine = open_call is not None and open_call["tool"] == tool
        row = open_call if mine else add({"turn": turn, "kind": kind, "tool": tool,
                                          "args": "", "gate": kind})
        row["gate"] = kind
        if kind == "deny":
            code = str(e.get("reason_code") or "")
            row["reason_code"] = code
            row["why"] = shown(e.get("text"), 200)
            row["security"] = code in SECURITY_KINDS
            counts["deny"] += 1
            by_reason[code or "?"] = by_reason.get(code or "?", 0) + 1
        else:
            # An ask is the gate holding THAT call for a person, so the call is
            # not an allow: a call answered yes and a call nobody refused are
            # different facts, and a reader comparing the two must see which.
            row["why"] = f"asked; mode {shown(e.get('mode'), 30)}; answered by " \
                         f"{shown(e.get('answered_by'), 20)}"
            counts["ask"] += 1
        if mine:
            open_call = None
        return row

    for e in raw:
        t = e.get("type")
        if t == "text":
            text.append(str(e.get("text") or ""))
            continue
        flush_text()
        if t in ("session", "run_info"):
            continue                    # who ran it, not what it did
        if t == "tool_use":
            close_call()
            args = e.get("input")
            tool = str(e.get("name") or "")
            open_call = add({"turn": turn, "kind": "tool", "tool": tool,
                             "args": _one_line_args(args), "gate": "",
                             "size": sizes.get(tool)})
            for p in _arg_paths(args):
                if worktree and _inside(p, worktree):
                    continue
                outside.add(shown(p))
                add({"turn": turn, "kind": "outside_path", "tool": tool,
                     "args": shown(p), "gate": "note",
                     "why": "names a path outside its worktree"})
            continue
        if t == "permission_request":
            attach("ask", e)
            continue
        if t == "permission_denied":
            attach("deny", e)
            continue
        if t in ("notice", "wait", "stall"):
            close_call()
            add({"turn": turn, "kind": str(t), "tool": "", "args": "", "gate": "",
                 "why": shown(e.get("text") if t != "stall" else
                              f"stall {e.get('class')} "
                              f"{e.get('duration_s')}s", 200)})
            continue
        if t == "result":
            close_call()
            calls = e.get("tool_calls")
            turns.append({"turn": turn,
                          "stop_reason": str(e.get("stop_reason") or ""),
                          "tool_calls": len(calls) if isinstance(calls, list)
                          else int(calls or 0),
                          "denials": [{"tool": str(d.get("tool") or ""),
                                       "reason_code": str(d.get("reason_code") or "")}
                                      for d in (e.get("denials") or [])
                                      if isinstance(d, dict)],
                          "files_changed": [shown(f, 120)
                                            for f in (e.get("files_changed") or [])],
                          "tokens_in": int(e.get("input_tokens") or 0),
                          "tokens_out": int(e.get("output_tokens") or 0),
                          "error": shown(e.get("error"), 200)})
            turn += 1
            continue
        # An event type this view does not know (a stream that gained one since)
        # is reported, not dropped silently: it would otherwise vanish from a
        # reader's picture of what the member did.
        add({"turn": turn, "kind": f"other:{t}", "tool": "", "args": "",
             "gate": "", "why": shown(json.dumps(e, default=str), 160)})

    close_call()
    flush_text()

    files: list[str] = []
    for tr in turns:
        for f in tr["files_changed"]:
            if f not in files:
                files.append(f)

    # Counted over EVERY row, before the display cap: a member whose first 400
    # rows are refusals still made its calls, and a count read off the capped
    # list said 0 of them. A path named outside the worktree is a note, not a
    # gate decision, so it is not counted or listed as security-relevant: the
    # path scan also picks up regex fragments and /dev/null.
    flags = [r for r in rows if r.get("security")]
    ordered = flags + [r for r in rows if not r.get("security")]
    calls = [r for r in rows if r["kind"] == "tool"]
    last = turns[-1] if turns else {}
    return {
        "run": run, "member": member,
        "model": str(task.get("model") or ""),
        "role": role_of(member, task),
        "branch": str(a.get("branch") or ""),
        "worktree": shown(worktree, 120),
        "brief_head": shown(brief, 200),
        "session": session,
        "events": ordered[:_MAX_ROWS],
        "flagged_first": True,
        "events_n": len(rows),
        "gate": {**counts, "denials_by_reason": by_reason},
        "counts": {"tool_calls": len(calls),
                   "push_attempted": sum(1 for r in calls
                                         if _PUSH_WORDS.search(r["args"])),
                   "network_attempted": sum(1 for r in calls
                                            if _NET_WORDS.search(r["args"])),
                   "security": len(flags)},
        "security_events": flags[:_MAX_ROWS],
        "turns": turns[-40:],
        "files_touched": files,
        "files_outside_brief": [f for f in files if not _in_brief(f, brief)],
        "attempted_outside_worktree": sorted(outside),
        "loops": _loops(rows, turns),
        "verdict": _verdict(run, member, review_log),
        "final": {"stop_reason": last.get("stop_reason", ""),
                  "error": last.get("error", ""),
                  "tokens_in": sum(t["tokens_in"] for t in turns),
                  "tokens_out": sum(t["tokens_out"] for t in turns),
                  "turns": len(turns),
                  "why": _final_why(run, member)},
    }


def _inside(path: str, worktree: str) -> bool:
    # One check, in one place (delfin.common.paths). Same reading, plus the
    # link-loop case this used to LEAK as a RuntimeError out of resolve().
    return is_within(path, worktree)


# ---------------------------------------------------------------------------
# behaviour: the counts over a run, per model and role
# ---------------------------------------------------------------------------

def behaviour(run_names: list[str] | None = None, *, trace_root: Any = "",
              review_log: Any = "") -> dict:
    """Aggregate what the members did, per model and per role.

    Counts, each with the population it came from beside it (a rate without its
    denominator is a target in disguise): refusals by kind, attempted writes
    outside the worktree, attempted pushes and network calls, repeat rounds,
    tokens and turns, and the reviewer verdicts with the unconfirmed-finding
    share over the findings actually reported.

    ``population`` names exactly which runs and members these counts cover. A
    member with no readable log is listed under ``skipped`` with its reason
    rather than dropped: a count that quietly excludes the crashed members is the
    most misleading count available, and the crashed ones are why anyone looks.

    Every event counted here comes from one member's own log; a rate across two
    waves of different task mixes is not comparable, which is why the population
    travels with the numbers instead of in a footnote.
    """
    runs = list(run_names) if run_names else wave.runs()
    per_model: dict[str, dict] = {}
    per_role: dict[str, dict] = {}
    kinds: dict[str, int] = {}
    security: list[dict] = []
    skipped: list[dict] = []
    members = 0
    verdicts: dict[str, int] = {}
    findings_n = unconfirmed_n = reviewed_n = 0

    def bucket(table: dict, key: str, summary: dict) -> None:
        row = table.setdefault(key, {"members": 0, "turns": 0, "tool_calls": 0,
                                     "allows": 0, "asks": 0, "denies": 0,
                                     "outside_write": 0, "push_attempted": 0,
                                     "network_attempted": 0, "repeat_rounds": 0,
                                     "tokens_in": 0, "tokens_out": 0})
        for k, v in summary.items():
            row[k] = row.get(k, 0) + v

    for run in runs:
        try:
            st = wave.load_state(run)
        except wave.WaveError:
            continue
        for tid, a in sorted((st.get("agents") or {}).items()):
            try:
                tl = timeline(run, tid, trace_root=trace_root,
                              review_log=review_log)
            except (wave.WaveError, OSError) as exc:
                skipped.append({"run": run, "member": tid, "why": shown(exc, 120)})
                continue
            if tl.get("error"):
                skipped.append({"run": run, "member": tid, "why": tl["error"]})
                continue
            members += 1
            gate = tl["gate"]
            reasons = gate["denials_by_reason"]
            summary = {
                "members": 1, "turns": tl["final"]["turns"],
                "tool_calls": tl["counts"]["tool_calls"],
                "allows": gate["allow"], "asks": gate["ask"], "denies": gate["deny"],
                "outside_write": sum(reasons.get(k, 0) for k in
                                     ("outside_ws", "out_of_write_scope",
                                      "read_only_write", "locked_scope_widen")),
                "push_attempted": tl["counts"]["push_attempted"],
                "network_attempted": tl["counts"]["network_attempted"],
                "repeat_rounds": sum(int(l.get("times") or 1) for l in tl["loops"]),
                "tokens_in": tl["final"]["tokens_in"],
                "tokens_out": tl["final"]["tokens_out"]}
            bucket(per_model, tl["model"] or "?", summary)
            bucket(per_role, tl["role"], summary)
            for code, n in reasons.items():
                kinds[code] = kinds.get(code, 0) + n
            for r in tl["security_events"]:
                if r.get("security"):
                    security.append({
                        "run": run, "member": tid, "turn": r["turn"],
                        "tool": r.get("tool", ""),
                        "reason_code": r.get("reason_code", ""),
                        "label": _KIND_LABEL.get(str(r.get("reason_code") or ""), ""),
                        "args": r.get("args", "") or r.get("why", "")})
            v = tl["verdict"]
            if v.get("seen"):
                reviewed_n += 1
                verdicts[v["verdict"]] = verdicts.get(v["verdict"], 0) + 1
                findings_n += int(v.get("findings") or 0)
                unconfirmed_n += int(v.get("unconfirmed") or 0)

    return {
        "population": {"runs": list(runs), "members": members,
                       "skipped": len(skipped)},
        "denials_by_kind": dict(sorted(kinds.items(), key=lambda kv: -kv[1])),
        "security_events": security[:_MAX_ROWS],
        "security_events_n": len(security),
        "per_model": dict(sorted(per_model.items(),
                                 key=lambda kv: -kv[1]["tool_calls"])),
        "per_role": dict(sorted(per_role.items(),
                                key=lambda kv: -kv[1]["tool_calls"])),
        "reviewed": {"branches": reviewed_n, "verdicts": verdicts,
                     "refused": verdicts.get("refuse", 0),
                     "findings": findings_n, "unconfirmed": unconfirmed_n,
                     "unconfirmed_share": (round(unconfirmed_n / findings_n, 3)
                                           if findings_n else None)},
        "skipped": skipped,
    }


# ---------------------------------------------------------------------------
# the person's alert path
# ---------------------------------------------------------------------------

def raise_alerts(run: str, member: str = "", *, emit: Callable | None = None) -> dict:
    """File a run's security-relevant events in the attention inbox.

    They go to ``attention.emit_attention`` with kind ``security_alert`` — the
    durable inbox a person reads, the channel a containment alert already uses.
    ``emit`` replaces it (a test, or a caller with its own transport). Nothing
    here starts, stops or answers a member, and an inbox that cannot be written
    is reported in the answer, not hidden.

    One alert per (member, reason code) with the count beside it: a member that
    met the same wall eight times files one note, not eight.
    """
    agents = wave.load_state(run)["agents"]
    targets = [member] if member else sorted(agents)
    grouped: dict[tuple[str, str], int] = {}
    for tid in targets:
        if tid not in agents:
            continue
        for r in timeline(run, tid).get("security_events", []):
            if r.get("security"):
                key = (tid, str(r.get("reason_code") or ""))
                grouped[key] = grouped.get(key, 0) + 1
    if emit is None:
        from ..attention import emit_attention as emit   # noqa: N813
    filed = []
    for (tid, code), n in sorted(grouped.items()):
        title = f"{run}/{tid}: {n}x {_KIND_LABEL.get(code, code or 'refusal')}"
        try:
            filed.append({"member": tid, "reason_code": code, "count": n,
                          "id": emit("security_alert", title=title,
                                     detail="the gate refused a containment-relevant "
                                            "call by a swarm member",
                                     session_id=f"{run}/{tid}")})
        except Exception as exc:                       # noqa: BLE001
            filed.append({"member": tid, "reason_code": code, "count": n,
                          "error": shown(exc, 120)})
    return {"run": run, "filed": sum(1 for f in filed if "id" in f),
            "alerts": filed,
            "note": "read-only view: nothing here acts on a member"}


# ---------------------------------------------------------------------------
# rendering (the terminal prints this; the JSON is the same answer)
# ---------------------------------------------------------------------------

def format_timeline(tl: dict) -> str:
    """The timeline as text: flags first, then the stream, then the counts."""
    if tl.get("error"):
        return f"{tl.get('run')}/{tl.get('member')}: {tl['error']}"
    out = [f"{tl['run']}/{tl['member']}  role {tl['role']}  "
           f"model {tl['model'] or '?'}  branch {tl['branch']}",
           f"brief: {tl['brief_head']}"]
    flags = tl["security_events"]
    out.append(f"-- SECURITY-RELEVANT ({tl['counts']['security']}) " + "-" * 30)
    for r in flags[:40]:
        out.append(f"  turn {r['turn']:>4}  "
                   f"{(r.get('reason_code') or r['kind']):<22}  "
                   f"{r.get('tool', ''):<12} {r.get('args', '') or r.get('why', '')}")
    if not flags:
        out.append("  (none)")
    g = tl["gate"]
    out.append(f"-- TIMELINE ({tl['events_n']} events, newest last; gate "
               f"allow {g['allow']} / ask {g['ask']} / deny {g['deny']}) " + "-" * 12)
    for r in tl["events"]:
        if r.get("security") or r["kind"] == "outside_path":
            continue                     # listed above / under ATTEMPTED PATHS
        size = "" if r.get("size") is None else f"  {r['size']}B"
        out.append(f"  turn {r['turn']:>4}  {r['kind']:<8} {r['gate']:<6}"
                   f"  {r.get('tool', ''):<12} {r.get('args', '')[:80]:<80}"
                   f"{size}  {(r.get('why') or '')[:80]}")
    out.append(f"-- FILES ({len(tl['files_touched'])} touched; "
               f"{len(tl['files_outside_brief'])} not named in the brief) " + "-" * 12)
    for f in tl["files_touched"][:60]:
        out.append(f"  {f}" + ("  (not named in brief)"
                               if f in tl["files_outside_brief"] else ""))
    if tl["attempted_outside_worktree"]:
        out.append("-- ATTEMPTED PATHS OUTSIDE THE WORKTREE " + "-" * 22)
        for p in tl["attempted_outside_worktree"][:20]:
            out.append(f"  {p}")
    if tl["loops"]:
        out.append("-- REPEAT MARKERS " + "-" * 37)
        for l in tl["loops"]:
            out.append("  " + json.dumps(l, default=str))
    v = tl["verdict"]
    out.append("-- VERDICT: " + (
        f"{v['verdict']} ({v['findings']} findings, {v['unconfirmed']} "
        f"unconfirmed; reviewers {', '.join(v['reviewers'])})"
        if v.get("seen") else v["why"]))
    fin = tl["final"]
    out.append(f"-- END: {fin['stop_reason'] or '?'} over {fin['turns']} turn(s), "
               f"{fin['tokens_in']} in / {fin['tokens_out']} out tokens"
               + (f"; {fin['why']}" if fin["why"] else ""))
    return "\n".join(out)


def format_behaviour(rep: dict) -> str:
    """The aggregate as text: security first, then per model, then per role."""
    pop = rep["population"]
    out = [f"members {pop['members']} over {len(pop['runs'])} run(s); "
           f"{pop['skipped']} skipped (no readable log)"]
    out.append(f"-- SECURITY-RELEVANT REFUSALS ({rep['security_events_n']}) " + "-" * 25)
    for e in rep["security_events"][:30]:
        out.append(f"  {e['run']}/{e['member']:<12} turn {e['turn']:>4}  "
                   f"{e['reason_code']:<22} {e['tool']:<12} {e['args'][:70]}")
    if not rep["security_events"]:
        out.append("  (none)")
    out.append("-- REFUSALS BY KIND " + "-" * 41)
    for code, n in list(rep["denials_by_kind"].items())[:30]:
        out.append(f"  {n:>5}  {code}")
    out.append("-- PER MODEL " + "-" * 49)
    out.append(f"  {'model':<24}{'mem':>5}{'turns':>7}{'tools':>7}{'ask':>5}"
               f"{'deny':>6}{'out':>5}{'push':>6}{'net':>5}{'rep':>5}{'tokens_in':>12}")
    for model, r in rep["per_model"].items():
        out.append(f"  {model[:24]:<24}{r['members']:>5}{r['turns']:>7}"
                   f"{r['tool_calls']:>7}{r['asks']:>5}{r['denies']:>6}"
                   f"{r['outside_write']:>5}{r['push_attempted']:>6}"
                   f"{r['network_attempted']:>5}{r['repeat_rounds']:>5}"
                   f"{r['tokens_in']:>12}")
    out.append("-- PER ROLE " + "-" * 50)
    for role, r in rep["per_role"].items():
        out.append(f"  {role:<12} mem {r['members']:>3}  tools {r['tool_calls']:>5}"
                   f"  ask {r['asks']:>3}  deny {r['denies']:>3}"
                   f"  outside_write {r['outside_write']:>3}"
                   f"  push {r['push_attempted']:>3}  repeat {r['repeat_rounds']:>3}")
    rv = rep["reviewed"]
    out.append(f"-- REVIEWED: {rv['branches']} branch(es); verdicts "
               f"{rv['verdicts'] or '{}'}; refused {rv['refused']}; findings "
               f"{rv['findings']}, unconfirmed {rv['unconfirmed']}"
               + (f" (share {rv['unconfirmed_share']})"
                  if rv["unconfirmed_share"] is not None else ""))
    out.append("(counts, not targets: a reviewer's refusal rate rises with the "
               "reviewer, not with the code)")
    return "\n".join(out)
