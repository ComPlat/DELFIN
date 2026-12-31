"""Debrief: what a finished session cost the person, as findings.

A person reads a finished session by hand and writes fix tasks from it. On
2026-12-09 one research session needed 111 approval dialogs (42 of them for
invented file-proxy links, 10 for pages of one safety-data host), on top of
false "reaches outside" blocks, a ``task_get`` called with ``id`` instead of
``task_id``, two background sub-agents still running after the turn ended,
and ``sleep 60``/``sleep 90`` polling. All of that is already in the
session's own records; nobody had read them. This module reads them.

The finding, one row per distinct problem::

    {kind, signature, count, gate, tools, evidence, suggestion}

``count`` is the number of sightings and ``signature`` is what makes two
sightings one finding: ``kind`` + the gate + the tool + the normalised
target. So the same defect seen twice is ONE finding with two sightings,
which is the point -- a person fixes a cause, not 42 rows.

The kinds, and the record each is read from:

``repeat_approval``       ``permission.asked`` twice or more for the same
                          tool and target
``approval_then_refusal`` an approval dialog for a call the tool then
                          refused -- the person answered for nothing
``false_block``           a refusal whose named path/host is not a path the
                          call really names (``/ERROR/`` read as a path, a
                          ``word/word`` sed script)
``tool_arg_error``        a required-argument error, then a retry under a
                          different argument name
``stale_subagent``        a background run still running after the turn
                          that started it ended
``sleep_poll``            a ``bash sleep`` while a sub-agent of the session
                          was live
``invented_url``          a refused ``web_fetch`` for a host this session
                          never got an answer from
``loop``                  one tool with identical arguments 3+ times

Sources are ONLY the stores that already exist, through their existing
readers, so this is not a second event reader:

* the agent-service durable event log, read with
  ``session_audit.event_turns`` (the reader the behaviour watcher uses) and
  parsed here with the shapes in ``service/protocol.py``;
* ``session_store`` for the title, and ``bug_filing.resolve_session`` for
  ``latest``/prefix resolution -- the same rule ``--session`` resume uses;
* ``subagents.read_running(session=...)`` for this session's live runs;
* ``engine._tool_result_failed`` for "does this result report a refusal";
* ``friction_report.command_head`` for a command's head.

Privacy is a property of this module, not of its callers. A debrief never
carries what the person wrote, the body of a file, tool output beyond a
quoted refusal, the query string of a URL, a token, a host of a private
service or an account name. It carries counts, tool names, the gate that
spoke, the public host of a web target, and short excerpts of DELFIN's own
refusal texts -- which DELFIN wrote. :func:`redact_evidence` is the one gate
all evidence passes, and it fails CLOSED: text it cannot clean is dropped,
never kept unredacted.
"""

from __future__ import annotations

import json
import re
import time
import urllib.parse
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .output_guard import home_paths_in, scrub_secrets_certified
from .state_paths import ensure_dir, write_text_atomic

#: Kinds, in report order. A ``kind`` in the output is always one of these.
KINDS = (
    "repeat_approval",
    "repeat_refusal",
    "approval_then_refusal",
    "false_block",
    "tool_arg_error",
    "stale_subagent",
    "sleep_poll",
    "invented_url",
    "loop",
)

#: A finding carries at most this much evidence text.
EVIDENCE_MAX = 300

#: What a text carrying a credential shape becomes, whole. A fixed DELFIN
#: sentence, so it says where the evidence went without quoting any of it.
CREDENTIAL_WITHHELD = "[withheld: the text carried a credential]"

#: The largest transcript ``_read_events`` reads whole, in bytes. A session
#: log is the product's own output, and a runaway one can grow without
#: bound: the cap bounds the parser's memory, and a log over it is refused
#: (``ok=False`` -> ``marks.unreadable``) rather than answered clean.
MAX_LOG_BYTES = 100 << 20

#: The same tool with the same arguments this many times is a loop. It is
#: the threshold this repo already uses for "I've broken this 3 times"
#: (``failure_log.top_recurring(min_count=3)``), so a reader who knows one
#: number knows both.
LOOP_MIN = 3

#: A ``sleep`` of at least this many seconds, while a sub-agent of the
#: session was live, is polling rather than a pause the person asked for.
SLEEP_POLL_MIN_S = 20

#: One task proposal per kind, fixed text. A finding without a suggestion is
#: still a row the person has to think about, which is what this replaces.
SUGGESTIONS: dict[str, str] = {
    "repeat_approval": (
        "A standing grant per host or tool for the session instead of one "
        "dialog per call: the person answered the same question {count} "
        "times."),
    "repeat_refusal": (
        "The same gate refused the same call {count} times. Either the "
        "refusal names what still works and the run used it, or the gate "
        "is reading something that is not there (see false_block)."),
    "approval_then_refusal": (
        "Ask the person only after the gate that will judge the call has "
        "judged it: this dialog was answered for a call the tool refused."),
    "false_block": (
        "The gate read a path that the call never named. Teach the "
        "extraction what this shape really is (a regex, a word with a "
        "slash); the command itself was not the problem."),
    "tool_arg_error": (
        "The required argument arrived under another name. Accept the alias "
        "and name it in the error, so the retry is not a second guess."),
    "stale_subagent": (
        "Collect or cancel the background run before the turn ends, or say "
        "in the answer that it runs on and how it will be collected."),
    "sleep_poll": (
        "A wake collects a finished job without holding the turn; a sleep "
        "holds the turn for the whole wait and still has to be repeated."),
    "invented_url": (
        "Search first and fetch only a URL a result returned: a composed "
        "link is refused every time and costs the person a dialog."),
    "loop": (
        "The same call {count} times means the argument, not the attempt, is "
        "wrong. Read the last result before repeating it."),
}

# ---------------------------------------------------------------------------
# the gate that spoke: one vocabulary, read off the product's own texts
#
# (gate, pattern), first match wins, so this is the specificity order. Every
# text below is one the product actually writes -- ``api_client`` for the
# sandbox and the allow list, ``web_tools._check_url`` for egress,
# ``api_client._missing_required_argument`` for a missing argument. None is
# invented here.
# ---------------------------------------------------------------------------

GATES: tuple[tuple[str, re.Pattern[str]], ...] = (
    # "<key> is required for <tool>, and none arrived. This is about the
    # call, not about the data" -- api_client._missing_required_argument.
    ("required_argument", re.compile(
        r"is required for .{1,60}?and none arrived", re.I)),
    # web_tools._check_url, before anything is sent.
    ("egress", re.compile(
        r"refused to send this URL|network deny-list|private/loopback|"
        r"only http\(s\) URLs|URL has no host", re.I)),
    # "blocked: this command reaches outside <ws> through a link (...)",
    # "walks up out of", "is outside <ws>. This session works only ..."
    ("locked_scope", re.compile(
        r"reaches outside|walks up out of|is outside .{0,160}?this session "
        r"works", re.I)),
    # "blocked: '<cmd>' is not on the auto-allow list"
    ("allow_list", re.compile(r"not on the auto-allow list", re.I)),
    ("sandbox", re.compile(
        r"escapes? workspace|outside the allowed workspace|hidden from this "
        r"run", re.I)),
    ("deny_pattern", re.compile(r"deny[- ]pattern|denied by pattern", re.I)),
    ("person_refused", re.compile(
        r"the user refused|user declined|declined by the user", re.I)),
    ("no_person", re.compile(
        r"no confirm_?callback|nobody can be asked|no one to ask", re.I)),
    ("ceiling", re.compile(
        r"timed out|foreground ceiling|max-tokens", re.I)),
    ("read_before_write", re.compile(
        r"read_file|read baseline|refusing to overwrite", re.I)),
)

#: What the gate column says when no product text matched. Never blank: a
#: blank gate reads as "no gate", and a refusal always has one.
GATE_UNKNOWN = "other"

#: Text that may be quoted: a refusal DELFIN wrote. A tool's ``error`` is
#: product text; a tool's ``output`` is the world's text (a file body, a
#: page, a person's note) and only a sentence of it matching this may be
#: quoted, because that sentence is then DELFIN's and not theirs.
_QUOTABLE = re.compile(
    r"blocked:|refused|not on the auto-allow|is required for|"
    r"escapes workspace|reaches outside|deny-list|only http\(s\)|"
    r"workspace roots|was not run|no confirm|nobody can be asked",
    re.I)


def _cause_of(text: str) -> str:
    """The cause in a refusal: the tail after " was not run: ", if present.

    The audit log prefixes a reason with what was attempted; matching the
    prefix alone would pick the wrong gate.
    """
    marker = " was not run: "
    cut = text.find(marker)
    return text[cut + len(marker):] if cut >= 0 else text


def gate_of(text: str) -> str:
    """The gate that spoke, from the product's own refusal text.

    ``GATE_UNKNOWN`` when nothing matched, because a refusal always has a
    gate and "other" is an honest answer where blank is not.
    """
    cause = _cause_of(str(text or ""))
    for name, pat in GATES:
        if pat.search(cause):
            return name
    return GATE_UNKNOWN


# ---------------------------------------------------------------------------
# privacy: the one gate every piece of evidence passes
# ---------------------------------------------------------------------------

#: Credentials are NOT matched here. The repository's one scrubber
#: (``output_guard.scrub_secrets_certified``) is asked instead: it knows the
#: credential shapes (a GitHub ``ghp_`` token, an ``AKIA…`` access key, an
#: ``sk-ant-…`` key, a ``Bearer`` header) and every value DELFIN holds, where
#: a local ``key=``/``token:`` regex caught only the labelled ones and let the
#: bare shapes through (measured: a ``ghp_`` token in a first prompt reached
#: the written debrief whole). What is left below are the shapes output_guard
#: does not cover: an email account, a private host/IP name, a URL's query.
_EMAIL = re.compile(r"[\w.+-]+@[\w-]+\.[\w.-]+")
_PRIVATE_HOST = re.compile(
    r"(?i)\b(?:localhost|[\w-]+\.internal|[\w-]+\.local|[\w-]+\.lan|"
    r"[\w-]+\.corp)\b")
_PRIVATE_IP = re.compile(
    r"\b(?:10|127)\.\d{1,3}\.\d{1,3}\.\d{1,3}\b|"
    r"\b192\.168\.\d{1,3}\.\d{1,3}\b|"
    r"\b172\.(?:1[6-9]|2\d|3[01])\.\d{1,3}\.\d{1,3}\b")
_URL = re.compile(r"\bhttps?://[^\s'\"<>)\]]+", re.I)
#: A home path, however its leading slash was stripped (``normalise_target``
#: removes it, so ``target`` and ``signature`` carry ``home/<acct>/...`` with
#: no leading slash). ``home_paths_in`` needs the ``/home/`` prefix, so this
#: catches the stripped form too; the replacement is the same ``<user>`` token
#: the title carries. Used only where ``home_paths_in`` cannot see the text.
_HOME_PREFIX = re.compile(r"(?<![\w])(?:home|Users)/[^/\s\\]+")
#: C0 and C1 control bytes, DEL \x7f included: what a terminal acts on
#: rather than shows (ESC/CSI/OSC escape-injection shapes, BEL, CR/LF
#: forging), in one strip. Applied by ``redact_evidence`` and ``redacted``;
#: printable text, tab and the whitespace collapse are unaffected.
_CONTROLS = re.compile(r"[\x00-\x1f\x7f-\x9f\u200b\u200f\u2028\u2029]")


def public_url(url: str) -> str:
    """``scheme://host/path`` of ``url``: no query string, no fragment.

    A query string is where a search term, a session id or a pasted secret
    travels, so it never survives into a debrief. The path stays because it
    is what tells a person WHICH page kept being fetched (ten fetches of
    ``/sds/`` is the finding), and it is the server's text, not the
    person's. A private host is replaced whole: naming it is infrastructure.
    """
    try:
        parts = urllib.parse.urlsplit(str(url or "").strip())
        host = (parts.hostname or "").lower()
    except ValueError:
        return ""
    if not host:
        return ""
    if _PRIVATE_IP.search(host) or _PRIVATE_HOST.search(host):
        return "<private host>"
    try:
        port = f":{parts.port}" if parts.port else ""
    except ValueError:
        port = ""
    return f"{parts.scheme}://{host}{port}{parts.path or ''}"


def redact_evidence(text: Any, *, max_len: int = EVIDENCE_MAX) -> str:
    """``text`` safe to keep in a debrief, bounded to ``max_len``.

    Applied to every piece of evidence this module produces. It fails
    CLOSED: a value that cannot be cleaned at all yields "" rather than the
    raw text, because evidence that is merely *probably* clean is how a
    secret reaches a file a person then sends to somebody.
    """
    try:
        s = str(text or "")
    except Exception:
        return ""
    if not s:
        return ""
    try:
        # Credentials: the repository's one scrubber, asked and ANSWERED.
        # ``scrub_secrets_certified`` returns (value, certified); a pass that
        # could not run to completion is WITHHELD, not returned raw, so this
        # fails closed: an unscrubable value yields "" rather than the text.
        # The scrubber is asked as a CHECK, never used as a rewrite: a text
        # it would change carries a credential shape, and the whole text is
        # replaced by ``CREDENTIAL_WITHHELD`` rather than kept with the key
        # cut out. A partly scrubbed excerpt still holds whatever sat next to
        # the key (a second value of a shape the scrubber does not know), and
        # ``swarm.findings`` refuses a debrief carrying a credential shape
        # for the same reason. What this function returns is therefore built
        # from the input with only the non-credential rewrites below, so no
        # value the scrubber produced is ever printed or kept.
        cleaned, certified = scrub_secrets_certified(s)
        if not certified:
            return ""
        if cleaned != s:
            return CREDENTIAL_WITHHELD
        s = _URL.sub(lambda m: public_url(m.group(0)) or "<url>", s)
        s = _EMAIL.sub("<account>", s)
        # Home paths: output_guard's detector replaces the whole path with the
        # same ``<user>`` token the title carries. ``_HOME_PREFIX`` catches the
        # stripped form (``normalise_target`` removes the leading slash, so a
        # target/signature reads ``home/<acct>/...``) that ``home_paths_in``
        # cannot see.
        for hit in home_paths_in(s):
            s = s.replace(hit, "/home/<user>")
        s = _HOME_PREFIX.sub(lambda m: m.group(0).split("/")[0] + "/<user>", s)
        s = _PRIVATE_IP.sub("<private host>", s)
        s = _PRIVATE_HOST.sub("<private host>", s)
    except Exception:
        return ""
    # Terminal control characters (ESC, BEL, CSI, OSC-52, C0/C1) never
    # survive: render() prints evidence raw, so a redaction that keeps an
    # ESC byte is a terminal-escape injection. Replaced with a space (not
    # deleted) so CR/LF keep their word separation; the whitespace collapse
    # then normalises. The OSC/CSI payload text that remains is inert —
    # a terminal acts on the ESC byte, not on "52;c".
    s = _CONTROLS.sub(" ", s)
    s = " ".join(s.split())
    if len(s) > max_len:
        s = s[:max_len - 1].rstrip() + "…"
    return s


def _quotable(text: Any) -> str:
    """DELFIN's own refusal sentence from ``text``, or "".

    The refusal is what a person needs (it says which gate refused and
    why); everything else around it is the world's text and is dropped.
    """
    s = redact_evidence(text)
    return s if (s and _QUOTABLE.search(s)) else ""


# ---------------------------------------------------------------------------
# signatures: what makes two sightings one finding
# ---------------------------------------------------------------------------

_HEX = re.compile(r"\b[0-9a-f]{7,40}\b", re.I)
_NUM = re.compile(r"\b\d+\b")
_WS = re.compile(r"\s+")


def normalise_target(target: str) -> str:
    """``target`` with the parts that differ between two sightings removed.

    A commit sha, a line number and a temporary suffix change every time the
    same defect happens; keeping them would turn one finding into as many
    rows as sightings. What stays is the shape.

    The result passes through :func:`redact_evidence` before it is returned:
    a target is the path/url/name argument of a call, so it can carry a home
    path, a private host or a credential, and ``signature()`` embeds this
    value into the finding's stable key. Redacting here (the single funnel
    every target passes through) is what keeps ``target`` and ``signature``
    in the written debrief free of those — the leak the final tier measured
    was a ``repeat_refusal`` target carrying ``home/<acct>/...`` unredacted.
    """
    s = str(target or "").strip().replace("\\", "/")
    if not s:
        return ""
    s = _HEX.sub("<sha>", s)
    s = _NUM.sub("<n>", s)
    s = _WS.sub(" ", s)
    return redact_evidence(s.strip("/ "), max_len=120)


def signature(kind: str, gate: str, tool: str, target: str) -> str:
    """The stable key of a finding: kind, gate, tool, normalised target."""
    return "|".join((str(kind or ""), str(gate or GATE_UNKNOWN),
                     str(tool or ""), normalise_target(target)))


# ---------------------------------------------------------------------------
# reading the session
# ---------------------------------------------------------------------------

@dataclass
class Sighting:
    """One occurrence of a problem inside the session."""

    kind: str
    gate: str = GATE_UNKNOWN
    tool: str = ""
    target: str = ""
    evidence: str = ""
    ts: float = 0.0
    turn: str = ""
    line: int = 0


@dataclass
class SessionMarks:
    """What the debrief needs about the session as a whole."""

    session_id: str = ""
    title: str = ""
    turns: list = field(default_factory=list)
    #: every parsed event, in file order
    events: list = field(default_factory=list)
    #: the log exists but could not be read: a debrief says so, and never
    #: answers "no findings" about a file it did not open.
    unreadable: bool = False
    log_path: str = ""


def _read_events(path: Path) -> tuple[list[dict], bool]:
    """``(events, ok)`` -- every parsed line, and whether the read worked.

    ``ok`` False is not "a log with no findings": a debrief that cannot read
    its input must refuse rather than answer clean.
    """
    out: list[dict] = []
    try:
        if path.stat().st_size > MAX_LOG_BYTES:
            # A runaway or corrupt log over the cap is refused, not read:
            # the parser's memory is bounded and the debrief answers
            # "unreadable" (fail closed) rather than parsing an unbounded
            # input.
            return [], False
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return [], False
    unparsed = 0
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            ev = json.loads(line)
        except ValueError:
            unparsed += 1
            continue
        if isinstance(ev, dict):
            out.append(ev)
        else:
            unparsed += 1
    if unparsed and not out:
        # The file exists and holds lines, and NOT ONE of them could be read.
        # Answering ``ok`` here made ``debrief()`` report "this session has no
        # durable event log on this machine" about a log it just failed to
        # parse -- a false reason attached to a clean verdict, which is the
        # same failure as not reading the file at all. Refuse instead.
        return [], False
    return out, True


def read_session(ref: str, *, workspace: "str | Path" = "") -> SessionMarks:
    """The session ``ref`` names, with its event log and turns read.

    ``ref`` is ``latest`` (the newest session of ``workspace``), an exact
    id, or a unique id prefix -- resolved by ``bug_filing.resolve_session``,
    the same rule ``--session`` resume uses, so the two cannot disagree
    about which session "latest" means.
    """
    marks = SessionMarks()
    try:
        from . import bug_filing as _bf
        row = _bf.resolve_session(ref, workspace or Path.cwd())
    except Exception:
        row = None
    if row:
        marks.session_id = str(row.get("session_id") or "")
        marks.title = str(row.get("title") or "")
    elif str(ref or "").strip() not in ("", "latest"):
        # A session with no saved RECORD can still have an event log: the
        # service writes the log before the store's first save. But an id
        # that matches neither is not a session, and must be refused as an
        # unknown session rather than answered as one with no records.
        head = str(ref).strip()
        try:
            from .service import eventlog as _el_head
            if _el_head.log_path(head).is_file():
                marks.session_id = head
        except Exception:
            marks.session_id = ""
    if not marks.session_id:
        return marks
    try:
        from .service import eventlog as _el
        path = _el.log_path(marks.session_id)
    except Exception:
        return marks
    if not path.is_file():
        return marks
    marks.log_path = str(path)
    events, ok = _read_events(path)
    if not ok:
        marks.unreadable = True
        return marks
    marks.events = events
    try:
        from . import session_audit as _sa
        marks.turns, _requests = _sa.event_turns(path)
    except Exception:
        marks.turns = []
    return marks


# ---------------------------------------------------------------------------
# reading one call
# ---------------------------------------------------------------------------

def _input_of(ev: dict) -> dict:
    """The arguments of a ``tool.started`` event, as a dict."""
    raw = ev.get("input")
    if isinstance(raw, dict):
        return raw
    if isinstance(raw, str) and raw.strip():
        try:
            parsed = json.loads(raw)
        except ValueError:
            return {}
        return parsed if isinstance(parsed, dict) else {}
    return {}


def _error_of(ev: dict) -> str:
    """The product's refusal text of a ``tool.ended`` event, or "".

    Two routes, because the product has two. The live transcript stamps
    ``meta`` with the engine's verdict (``ok``/``error``, through
    ``on_tool_result_meta``); a log replayed from a saved conversation
    carries an empty ``meta`` and the verdict only in the output.
    ``engine._tool_result_failed`` is the authority on the output form.
    """
    meta = ev.get("meta")
    if isinstance(meta, dict):
        if meta.get("ok") is False:
            return str(meta.get("error") or "")
        if meta.get("ok") is True:
            return ""
    out = str(ev.get("output") or "")
    try:
        from .engine import AgentEngine
        failed, reason = AgentEngine._tool_result_failed(out)
    except Exception:
        return ""
    return reason if failed else ""


def _calls(marks: SessionMarks) -> list[tuple[int, str, str, dict, str]]:
    """``(line, type, tool, args, error)`` for every call event, in order.

    The ARGUMENTS live only on ``tool.started`` (protocol: ``tool.ended``
    carries ``output`` and ``meta``, ``tool.denied`` only ``name``), so the
    result rows carry the arguments of their own start, paired by
    ``callId``. Reading arguments off the result row yields {} every time --
    which reads as "the call had no object" in every rule that keys on one.
    """
    by_call: dict[str, tuple[str, dict]] = {}      # callId -> (tool, args)
    by_tool: dict[str, list[dict]] = {}            # tool -> unpaired args
    out = []
    for i, ev in enumerate(marks.events, start=1):
        kind = str(ev.get("type") or "")
        if kind not in ("tool.started", "tool.ended", "tool.denied"):
            continue
        name = str(ev.get("name") or "")
        args = _input_of(ev)
        cid = str(ev.get("callId") or "")
        if kind == "tool.started":
            if cid:
                by_call[cid] = (name, args)
            by_tool.setdefault(name, []).append(args)
        elif cid and cid in by_call:
            args = by_call.pop(cid)[1]
            pending = by_tool.get(name) or []
            if pending:
                pending.pop(0)
        else:
            # No callId (older records, a denied call the runner could not
            # pair): the oldest unpaired start of this tool is its own.
            pending = by_tool.get(name) or []
            args = pending.pop(0) if pending else {}
        out.append((i, kind, name, args, _error_of(ev)))
    return out


def _target_for(tool: str, args: dict) -> str:
    """The object of a call: what a person would call it.

    A bash call's object is its command head (``pytest``, ``git commit``:
    the words that say what was attempted, not the argument that differed);
    any other tool's is its path/url/name argument. Empty when the call has
    no object, which is a legitimate signature (the tool IS the target).
    """
    if not isinstance(args, dict):
        return ""
    command = str(args.get("command") or "")
    if command:
        try:
            from .friction_report import command_head
            return redact_evidence(command_head(command), max_len=120)
        except Exception:
            return normalise_target(command.split()[0])
    for key in ("path", "file_path", "url", "pattern", "name", "session_id",
                "key", "query", "calc_id", "task_id"):
        val = args.get(key)
        if isinstance(val, str) and val.strip():
            # A URL's PATH is kept by ``public_url`` and can carry a key as
            # well as a query can, so it passes the same gate as any target.
            return (redact_evidence(public_url(val), max_len=120)
                    if key == "url" else normalise_target(val))
    return ""


_TURN_END = "turn.ended"


def _ts(value: Any) -> float:
    """A timestamp, or 0.0. Delegates to the session reader's own reader so
    a NaN/inf stamp cannot poison a comparison (session_report._ts)."""
    from .session_report import _ts as _sr_ts
    return _sr_ts({"ts": value})


def _turn_of(marks: SessionMarks, line: int) -> str:
    """The turn label an event at ``line`` belongs to, or ""."""
    for turn in marks.turns or []:
        start = getattr(turn, "started_line", 0) or 0
        end = getattr(turn, "end_line", 0) or 0
        if start and start <= line and (not end or line <= end):
            try:
                return turn.label()
            except Exception:
                return ""
    return ""


def _last_turn_end(marks: SessionMarks) -> float:
    """When the last turn of the session ended, or 0.0 when unknown."""
    last = 0.0
    for ev in marks.events:
        if str(ev.get("type") or "") == _TURN_END:
            last = _ts(ev.get("ts")) or last
    return last


# ---------------------------------------------------------------------------
# the checks
# ---------------------------------------------------------------------------

def check_repeat_approval(marks: SessionMarks) -> list[Sighting]:
    """``permission.asked`` for the same tool and target more than once.

    The 42 invented file-proxy dialogs are 42 asks of one tool for one shape
    of target: one finding with 42 sightings, so the person sees the number
    that matters instead of scrolling a chat.
    """
    asks: dict[tuple[str, str], list[int]] = {}
    for i, ev in enumerate(marks.events, start=1):
        if str(ev.get("type") or "") != "permission.asked":
            continue
        tool = str(ev.get("tool") or "")
        if not tool:
            continue
        target = _target_for(tool, {"command": ev.get("command") or ""})
        asks.setdefault((tool, target), []).append(i)
    out: list[Sighting] = []
    for (tool, target), lines in asks.items():
        if len(lines) < 2:
            continue
        # One sighting per DIALOG, so the merged row's ``count`` is the
        # number of times the person was actually asked -- the number they
        # remember and the one the fix is measured against. One sighting
        # per group would report 1 for the same 42 dialogs.
        for line in lines:
            out.append(Sighting(
                kind="repeat_approval", tool=tool, target=target,
                evidence=redact_evidence(
                    f"{len(lines)} approval dialogs for {tool}"
                    + (f" on {target}" if target else "")),
                line=line, turn=_turn_of(marks, line)))
    return out


def check_repeat_refusal(marks: SessionMarks) -> list[Sighting]:
    """The same gate refusing the same call more than once.

    A refusal is correct once. Repeated, it is turns the session lost to a
    gate it could not satisfy -- the largest bucket the friction report
    ranks, and invisible here until now: only a refusal that a dialog
    preceded reached a finding, so six auto-allow misses left no trace.
    """
    seen: dict[str, list[int]] = {}
    for i, kind, tool, args, err in _calls(marks):
        if kind == "tool.started" or not err:
            continue
        gate = gate_of(err)
        if gate == GATE_UNKNOWN:
            continue          # a plain tool error, not a gate refusing
        sig = signature("repeat_refusal", gate, tool, _target_for(tool, args))
        seen.setdefault(sig, []).append(i)
    out: list[Sighting] = []
    for sig, lines in seen.items():
        if len(lines) < 2:
            continue
        parts = sig.split("|")
        for line in lines:
            out.append(Sighting(
                kind="repeat_refusal", gate=parts[1], tool=parts[2],
                target=parts[3] if len(parts) > 3 else "",
                evidence=redact_evidence(
                    f"the {parts[1]} gate refused {parts[2]} "
                    f"{len(lines)} times"),
                line=line, turn=_turn_of(marks, line)))
    return out


def check_approval_then_refusal(marks: SessionMarks) -> list[Sighting]:
    """A dialog shown for a call the tool then refused.

    The person's answer was spent on a call that was going to be refused
    anyway. The pair is an ask for a tool, then a refusal of that tool with
    no success of it in between: exactly "answered for nothing".
    """
    asked: dict[str, int] = {}
    for i, ev in enumerate(marks.events, start=1):
        if str(ev.get("type") or "") == "permission.asked":
            tool = str(ev.get("tool") or "")
            if tool:
                asked.setdefault(tool, i)
    out: list[Sighting] = []
    for i, kind, tool, args, err in _calls(marks):
        if kind == "tool.started" or not tool or tool not in asked:
            # The START decides nothing: a call is refused or it is not at
            # its RESULT. Consuming the ask here spent it on every call
            # that merely began.
            continue
        refused = kind == "tool.denied" or bool(err)
        if not refused:
            asked.pop(tool, None)   # it succeeded: the answer was spent well
            continue
        out.append(Sighting(
            kind="approval_then_refusal", gate=gate_of(err) if err else
            GATE_UNKNOWN, tool=tool, target=_target_for(tool, args),
            evidence=_quotable(err) or redact_evidence(
                f"approved, then refused: {tool}"),
            line=i, turn=_turn_of(marks, i)))
        asked.pop(tool, None)
    return out


#: The two refusal shapes that name a path the gate extracted.
_NAMED_PATH = re.compile(
    r"blocked: this command names (.+?), which is outside|"
    r"blocked: this command reaches outside .*? through a link \((.+?)\)")


def check_false_block(marks: SessionMarks) -> list[Sighting]:
    """A refusal whose named path is not a path the call really names.

    The gate extracts candidate paths from the command text, and
    ``api_client._bash_paths_outside`` says of itself that it is "coarser on
    purpose". A shape that merely looks like a path -- ``/ERROR/`` in a
    grep, a ``word/word`` sed script -- is read as one, the command is
    refused, and the person is handed a workaround for a defect that is
    invisible today: the model reports "the tool refused" and the person
    reads the same words.
    """
    out: list[Sighting] = []
    for i, kind, tool, args, err in _calls(marks):
        if kind != "tool.ended" or not err:
            continue
        m = _NAMED_PATH.search(err)
        if not m:
            continue
        cited = (m.group(1) or m.group(2) or "").strip().strip("'\"")
        command = str((args or {}).get("command") or "")
        if not cited or not _looks_like_a_pattern(cited, command):
            continue
        out.append(Sighting(
            kind="false_block", gate=gate_of(err), tool=tool,
            target=normalise_target(cited), evidence=_quotable(err),
            line=i, turn=_turn_of(marks, i)))
    return out


def _looks_like_a_pattern(cited: str, command: str = "") -> bool:
    """Whether ``cited`` is a shape read as a path, not a path really named.

    The scanner's own regex is ``(?<![:/\\w])(~?/[\\w.\\-+/]*[\\w.\\-+])``
    (``api_client._ABS_PATH_RE``): it cannot end on ``/``, so the first
    half of a regex between two slashes -- ``/ERROR/`` reported as
    ``/ERROR`` -- matches it. That is the defect, and it is why a cited
    string whose command continues with a ``/`` is the first test here.

    The rest are the other shapes no absolute path could be: a regex
    metacharacter inside it, or a relative ``word/word`` (a sed script, a
    date, a MIME type).
    """
    s = str(cited or "")
    if not s:
        return False
    if command:
        # Both spellings, and both halves: the scanner reports the first
        # half of a between-slashes word (`/ERROR/` -> `/ERROR`), and a
        # message may quote either. A cited string bounded by a slash on
        # either side in the command is that word, not a path.
        for probe in (s, s.rstrip("/")):
            if not probe:
                continue
            at = command.find(probe)
            while at >= 0:
                before = command[at - 1] if at > 0 else ""
                after = command[at + len(probe):at + len(probe) + 1]
                if before == "/" or after == "/":
                    return True
                at = command.find(probe, at + 1)
    if re.search(r"[*?\[\](){}|^$+\\]", s):
        return True
    return s.count("/") >= 2 and not s.startswith("/")


_MISSING = re.compile(r"(\w+) is required for (\w+), and none arrived")


def check_tool_arg_error(marks: SessionMarks) -> list[Sighting]:
    """A required-argument error, then a retry under a different name.

    ``task_get`` called with ``id`` instead of ``task_id`` and then called
    again with ``task_id``: the model paid a round trip for a name the
    product could have accepted. The pair is the finding; the error alone is
    a correct refusal.
    """
    out: list[Sighting] = []
    pending: dict[str, tuple[str, set, int]] = {}
    for i, kind, tool, args, err in _calls(marks):
        if kind != "tool.ended":
            continue
        if err:
            m = _MISSING.search(err)
            if m:
                pending[tool] = (m.group(1), set(args or {}), i)
            continue
        if tool not in pending:
            continue
        key, had, line = pending.pop(tool)
        # The retry named the key it was told about, under its real name:
        # that is the round trip the alias would have saved.
        if key in (args or {}) and key not in had:
            out.append(Sighting(
                kind="tool_arg_error", gate="required_argument", tool=tool,
                target=key,
                evidence=redact_evidence(
                    f"{tool}: {key} missing, retried with "
                    f"{', '.join(sorted(set(args or {}) - had)) or key}"),
                line=line, turn=_turn_of(marks, line)))
    return out


def check_loop(marks: SessionMarks) -> list[Sighting]:
    """One tool with identical arguments ``LOOP_MIN`` times or more."""
    seen: dict[tuple[str, str], list[int]] = {}
    for i, kind, tool, args, _err in _calls(marks):
        if kind != "tool.started" or not tool:
            continue
        try:
            shape = json.dumps(args, sort_keys=True, ensure_ascii=False)
        except (TypeError, ValueError):
            shape = str(args)
        seen.setdefault((tool, shape), []).append(i)
    out: list[Sighting] = []
    for (tool, _shape), lines in seen.items():
        if len(lines) < LOOP_MIN:
            continue
        # One sighting per CALL, so ``count`` is how many times the call was
        # repeated -- the number a person acts on.
        for line in lines:
            out.append(Sighting(
                kind="loop", tool=tool,
                evidence=redact_evidence(
                    f"{tool} with identical arguments {len(lines)} times"),
                line=line, turn=_turn_of(marks, line)))
    return out


#: "sleep 60", "sleep 1m", and the bare form inside a compound command.
_SLEEP = re.compile(r"(?:^|[;&|(`]|\s)sleep\s+(\d{1,6})(?![\d.])")


def check_sleep_poll(marks: SessionMarks, running: dict) -> list[Sighting]:
    """A ``bash sleep`` while a sub-agent of this session was live.

    The wait a wake exists for: ``sleep 60`` holds the turn for 60 seconds,
    then has to be repeated, while the finished run would have woken the
    session by itself. Only counted when a run of THIS session was live, so
    a sleep in a session with no sub-agent is left alone.
    """
    if not running:
        return []
    out: list[Sighting] = []
    for i, kind, tool, args, _err in _calls(marks):
        if kind != "tool.started" or "bash" not in (tool or "").lower():
            continue
        m = _SLEEP.search(str((args or {}).get("command") or ""))
        if not m:
            continue
        try:
            seconds = int(m.group(1))
        except (TypeError, ValueError):
            continue
        if seconds < SLEEP_POLL_MIN_S:
            continue
        out.append(Sighting(
            kind="sleep_poll", tool=tool, target=f"sleep {seconds}s",
            evidence=redact_evidence(
                f"sleep {seconds}s while {len(running)} background run(s) "
                f"were live"),
            line=i, turn=_turn_of(marks, i)))
    return out


def _host_key(url: str) -> str:
    """``scheme://host[:port]`` of ``url`` -- the host, never the path.

    Two pages of one host are one host: whether a host is real is a
    question about the host, and asking it per path would call a working
    host invented the moment a second URL on it was refused.
    """
    pub = public_url(url)
    if not pub or pub == "<private host>":
        return pub
    parts = pub.split("/", 3)
    return "/".join(parts[:3]) if len(parts) >= 3 else pub


def check_invented_url(marks: SessionMarks) -> list[Sighting]:
    """A refused ``web_fetch`` for a host this session never got an answer
    from.

    The model composes a plausible file-proxy link for a paper it never
    fetched, egress refuses it, and the person is asked to approve it anyway
    -- 42 times in the 2026-12-09 session. The test is not "the URL looks
    odd" but: refused, and this session got no successful fetch from that
    host, so nothing here says the link exists.
    """
    out: list[Sighting] = []
    known: set[str] = set()
    for i, kind, tool, args, err in _calls(marks):
        short = (tool or "").rsplit("__", 1)[-1]
        if short != "web_fetch":
            continue
        url = str((args or {}).get("url") or "")
        host = _host_key(url)
        if kind == "tool.ended" and not err:
            # The HOST answered, whatever path: a refusal for another page
            # of it is a real page that failed, not an invented one.
            known.add(host)
            continue
        refused = kind == "tool.denied" or (kind == "tool.ended" and err)
        if not refused or not host or host in known:
            continue
        out.append(Sighting(
            kind="invented_url",
            gate=gate_of(err) if err else GATE_UNKNOWN, tool=short,
            target=public_url(url) or host,
            evidence=_quotable(err) or redact_evidence(
                f"web_fetch refused for {host}, a host this session never "
                f"fetched from"),
            line=i, turn=_turn_of(marks, i)))
    return out


def check_stale_subagent(marks: SessionMarks, running: dict) -> list[Sighting]:
    """A background run still running after the turn that started it ended.

    The turn ended, the answer was written, and work it started is still
    going: nothing collected it in that turn and nothing says it will be.
    Read from the live registry scoped by ``owner_session``, so another
    session's runs are never implicated.
    """
    ended = _last_turn_end(marks)
    out: list[Sighting] = []
    for entry in (running or {}).values():
        if not isinstance(entry, dict):
            continue
        started = _ts(entry.get("started_at"))
        if ended and started and started <= ended:
            kind = str(entry.get("type") or "run")
            out.append(Sighting(
                kind="stale_subagent", tool="subagent", target=kind,
                evidence=redact_evidence(
                    f"background {kind} still running after the last turn "
                    f"ended"),
                ts=started))
    return out


# ---------------------------------------------------------------------------
# live runs of this session
# ---------------------------------------------------------------------------

def running_of_session(session_id: str) -> tuple[dict, bool]:
    """``(runs, ok)``: the live runs ``session_id`` owns, and whether the
    registry could be read.

    Uses ``subagents.read_running(session=...)`` -- the registry's own
    session-scoped read, so a run owned by nobody or by another session is
    never implicated. ``ok`` False is NOT "no runs": a caller that cannot
    read the registry must say so, not treat it as a clean session.
    """
    if not session_id:
        return {}, True
    try:
        from . import subagents as _sa
        return _sa.read_running(session=session_id) or {}, True
    except Exception:
        return {}, False


# ---------------------------------------------------------------------------
# assembling the debrief
# ---------------------------------------------------------------------------

def build_findings(marks: SessionMarks, *, running: dict = None,
                   runs_readable: bool = True) -> list[dict]:
    """Every finding of ``marks``, one row per signature, ranked by count."""
    running = running if isinstance(running, dict) else {}
    sightings: list[Sighting] = []
    sightings.extend(check_repeat_approval(marks))
    sightings.extend(check_repeat_refusal(marks))
    sightings.extend(check_approval_then_refusal(marks))
    sightings.extend(check_false_block(marks))
    sightings.extend(check_tool_arg_error(marks))
    sightings.extend(check_loop(marks))
    sightings.extend(check_invented_url(marks))
    sightings.extend(check_sleep_poll(marks, running))
    sightings.extend(check_stale_subagent(marks, running))

    merged: dict[str, dict] = {}
    for s in sightings:
        # A tool NAME and a turn id are the transcript's text too: a model can
        # emit any name and the event log records it, so both pass the gate
        # before the name becomes part of the stable key.
        s.tool = redact_evidence(s.tool, max_len=120)
        s.turn = redact_evidence(s.turn, max_len=120)
        sig = signature(s.kind, s.gate, s.tool, s.target)
        row = merged.get(sig)
        if row is None:
            merged[sig] = {
                "kind": s.kind,
                "signature": sig,
                "count": 1,
                "gate": s.gate or GATE_UNKNOWN,
                "tools": [s.tool] if s.tool else [],
                "target": s.target,
                "evidence": s.evidence,
                "suggestion": "",
                "turns": [s.turn] if s.turn else [],
                "lines": [s.line] if s.line else [],
            }
            continue
        row["count"] += 1
        if s.tool and s.tool not in row["tools"]:
            row["tools"].append(s.tool)
        if s.turn and s.turn not in row["turns"]:
            row["turns"].append(s.turn)
        if s.line and s.line not in row["lines"]:
            row["lines"].append(s.line)
        if not row["evidence"] and s.evidence:
            row["evidence"] = s.evidence

    order = {k: i for i, k in enumerate(KINDS)}
    out = sorted(merged.values(),
                 key=lambda r: (order.get(r["kind"], 99), -r["count"],
                                r["signature"]))
    for row in out:
        # One last pass through the gate, after merging: a row that took a
        # target from a later sighting must not keep it raw.
        row["evidence"] = redact_evidence(row["evidence"])
        row["count"] = max(1, int(row["count"]))
        row["suggestion"] = SUGGESTIONS.get(row["kind"], "").format(
            count=row["count"])
        if not runs_readable and row["kind"] in ("stale_subagent",
                                                 "sleep_poll"):
            row["suggestion"] = (
                "The background-run registry could not be read, so this row "
                "is incomplete. " + row["suggestion"])
    return out


def debrief(ref: str, *, workspace: "str | Path" = "") -> dict:
    """The debrief of one session, as the dict written to disk.

    ``ok`` is False with a ``reason`` when the session could not be read.
    That is a refusal, never an empty finding list: a debrief that reports
    "no problems" about a log it could not open is the one failure mode this
    module exists to avoid.
    """
    marks = read_session(ref, workspace=workspace)
    out: dict[str, Any] = {
        "session_id": marks.session_id,
        # The title is the person's FIRST PROMPT, verbatim
        # (``session_store`` takes ``text[:80]`` of the first user message),
        # and this file is documented to travel between machines (``scp`` of
        # ``~/.delfin/debriefs/*.json``). So it goes through the same scrubber
        # as the evidence: a home path, an account, an address or a private
        # host name in a prompt is exactly what the verb promises not to
        # carry. ``log`` is the file NAME, not the absolute path -- the path is
        # the per-user home this file must not name, and no reader needs it:
        # the debrief is produced on that machine.
        "title": redact_evidence(marks.title, max_len=120),
        "created_at": time.time(),
        "log": Path(marks.log_path).name if marks.log_path else "",
        "findings": [],
        "notes": [],
    }
    if not marks.session_id:
        out["ok"] = False
        out["reason"] = f"no session matched {ref!r}"
        return out
    if marks.unreadable:
        out["ok"] = False
        out["reason"] = ("the session's event log exists but could not be "
                         "read, so nothing is reported about it")
        return out
    if not marks.events:
        out["ok"] = True
        out["reason"] = ("this session has no durable event log on this "
                         "machine, so there is nothing to debrief")
        return out

    running, readable = running_of_session(marks.session_id)
    out["findings"] = build_findings(marks, running=running,
                                     runs_readable=readable)
    out["ok"] = True
    out["counts"] = {kind: sum(1 for f in out["findings"]
                               if f["kind"] == kind) for kind in KINDS}
    out["turns"] = len(marks.turns or [])
    if not readable:
        out["notes"].append(
            "the background-run registry could not be read, so the "
            "stale_subagent and sleep_poll rows are incomplete")
    return out


def debrief_dir() -> Path:
    """Where debriefs are kept: ``~/.delfin/debriefs``."""
    from .state_paths import state_root
    return state_root() / "debriefs"


def write_debrief(data: dict) -> Path | None:
    """Write ``data`` to ``~/.delfin/debriefs/<id>.json``, owner-only.

    Returns the path, or None when it could not be written: a caller that
    asked for a file and did not get one must be able to tell.
    """
    safe = "".join(c for c in str(data.get("session_id") or "")
                   if c.isalnum() or c in "-_")
    if not safe:
        return None
    try:
        path = ensure_dir(debrief_dir()) / f"{safe}.json"
        kept = printable(data)
        kept.pop("written", None)
        write_text_atomic(
            path, json.dumps(kept, ensure_ascii=False, indent=2) + "\n")
    except Exception:
        return None
    return path


#: The fields of one finding a debrief carries, and of the debrief itself.
_FINDING_TEXT = ("kind", "signature", "gate", "target", "evidence",
                 "suggestion")
_DEBRIEF_TEXT = ("session_id", "title", "log", "reason")


def _ints(values: Any) -> list[int]:
    out = []
    for v in values if isinstance(values, (list, tuple)) else ():
        try:
            out.append(int(v))
        except (TypeError, ValueError):
            continue
    return out


def printable(data: dict, *, written: str = "") -> dict:
    """The debrief as it is printed and kept: named fields, each one gated.

    Built field by field from ``data`` -- never a copy of it -- so a key a
    later change adds to ``data`` is not printed until it is named here. Every
    text passes :func:`redact_evidence` again (idempotent on a text that
    already passed it), numbers are numbers, and ``written`` is the path this
    process composed under :func:`debrief_dir`. ``--json``, the terminal
    rendering and the kept file are all this object.
    """
    def text(value: Any, limit: int = EVIDENCE_MAX) -> str:
        return redact_evidence(value, max_len=limit)

    view: dict[str, Any] = {
        k: text(data.get(k), 120 if k == "title" else EVIDENCE_MAX)
        for k in _DEBRIEF_TEXT if k in data}
    view["ok"] = bool(data.get("ok"))
    try:
        view["created_at"] = float(data.get("created_at") or 0.0)
    except (TypeError, ValueError):
        view["created_at"] = 0.0
    findings = []
    for f in data.get("findings") or []:
        if not isinstance(f, dict):
            continue
        row: dict[str, Any] = {k: text(f.get(k)) for k in _FINDING_TEXT}
        row["count"] = max(1, (_ints([f.get("count")]) or [1])[0])
        row["tools"] = [text(t, 120) for t in f.get("tools") or []]
        row["turns"] = [text(t, 120) for t in f.get("turns") or []]
        row["lines"] = _ints(f.get("lines"))
        findings.append(row)
    view["findings"] = findings
    view["notes"] = [text(n) for n in data.get("notes") or []]
    if "counts" in data:
        counts = data.get("counts") or {}
        view["counts"] = {k: (_ints([counts.get(k)]) or [0])[0]
                          for k in KINDS}
    if "turns" in data:
        view["turns"] = (_ints([data.get("turns")]) or [0])[0]
    view["written"] = str(written or "")
    return view


def render(data: dict) -> str:
    """The debrief as lines a person reads in a terminal."""
    sid = str(data.get("session_id") or "?")
    title = str(data.get("title") or "")
    out = [f"debrief of session {sid}" + (f" — {title}" if title else "")]
    if not data.get("ok"):
        out.append(f"  refused: {data.get('reason') or 'unreadable'}")
        return "\n".join(out)
    findings = data.get("findings") or []
    if not findings:
        out.append("  no findings: this session shows none of the patterns")
    for f in findings:
        tools = ",".join(f.get("tools") or []) or "-"
        out.append(f"  {f['kind']:<22} x{f['count']:<3} "
                   f"gate={str(f.get('gate') or '-'):<18} "
                   f"tool={tools:<12} {f.get('evidence') or ''}")
        if f.get("suggestion"):
            out.append(f"      -> {f['suggestion']}")
    for note in data.get("notes") or []:
        out.append(f"  note: {note}")
    out.append(f"  written: {data.get('written') or '(not written)'}")
    return "\n".join(out)


__all__ = [
    "KINDS",
    "GATES",
    "SUGGESTIONS",
    "EVIDENCE_MAX",
    "LOOP_MIN",
    "SLEEP_POLL_MIN_S",
    "GATE_UNKNOWN",
    "gate_of",
    "public_url",
    "redact_evidence",
    "CREDENTIAL_WITHHELD",
    "printable",
    "normalise_target",
    "signature",
    "read_session",
    "running_of_session",
    "build_findings",
    "debrief",
    "debrief_dir",
    "write_debrief",
    "render",
]
