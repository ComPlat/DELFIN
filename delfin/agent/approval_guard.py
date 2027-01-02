"""Who may answer a pending approval: the person, never an agent session.

An approval waits as a file. ``file_confirm`` puts a headless session's
question in the approvals directory, ``terminal_confirm`` publishes a
terminal or dashboard question in its own directory, and either is
answered by an ``<id>.answer.json`` beside it -- written by
``delfin-agent approvals approve|deny|answer``. The CLI backend's hook
(``cli_gate``) keeps the session's roots and mode in a state file. The
answer checks (owner, mode, age, id) establish that the answer came from
this account, which is also the account the agent's shell runs as. So
none of them tells the person from the session that is waiting, or from
another session of the same account.

This module is the one place that names those locations and those
commands. Its callers:

* the permission gate (``api_client._run_permission_gate``) refuses a
  shell command that answers an approval or names an answer location, in
  every mode, before anything is asked;
* the write gate (``api_client._DocToolExecutor._gate_write_path``)
  refuses a write into an answer location from every write tool and
  every shell write target it reads;
* the bubblewrap cage binds an answer location read-only when it lies
  under a writable root;
* the CLI backend hook refuses the same commands for its Bash tool;
* ``cmd_approvals`` and the answer functions refuse when the process
  carries :data:`ENV_MARKER`, which every agent child process gets from
  ``api_client._scrubbed_bash_env``.

Reading the queue (``approvals ls``, ``show``, ``watch``) stays allowed:
showing the request to the person is what the session should do.

Rejected: a confirm dialog for these routes (the person would be asked to
approve the agent approving itself, and an unattended session has nobody
to ask); refusing ``~/.delfin`` as a workspace root (it moves every
answer-room path test-wide, since the suite redirects the rooms into
``tmp_path``, and does not cover a room reached through the shell);
detecting an outside agent by its own environment variables (a person's
terminal can inherit them from the editor that hosts that agent).

Limits: the shell route is read from the command text. With no
filesystem isolation, a command that builds both the command words and
the answer path at run time (``a=appro; ...``), and also strips the
marker from its environment, is not recognised. Where bubblewrap,
Landlock or Seatbelt holds the command, the rooms are outside every
writable root (or bound read-only) and such a write fails.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Optional

#: Set in every agent child process (shell tool, background job, test
#: run, external agent CLI). Its presence means "an agent session started
#: this process"; the value is the DELFIN process id, for the record only.
ENV_MARKER = "DELFIN_AGENT_SESSION"

#: The answer locations under ``~/.delfin``, by name. The module
#: attributes below may be redirected (tests, a benchmark attempt); both
#: the redirected and the canonical location are protected.
_ROOM_NAMES = ("approvals", "terminal_confirmations", "cli_gate",
               "approval_codes")

#: The subcommands that answer. ``ls``, ``show`` and ``watch`` read.
_ANSWER_VERBS = ("approve", "deny", "answer")

# After quotes and backslashes are removed: one of the two answering rooms
# followed by an answering verb, flags allowed between. ``del'fin'-agent
# "approvals" appro\ve`` reads as the shell will run it.
#
# Two rooms answer, not one. ``approvals approve`` answers the agent's
# pending approvals; ``eln approve`` answers a filed Chemotion ELN write,
# and it is the same person's act reached one verb over -- so a command
# that can reach the one is refused as text for the other too. It was
# measured reaching it: ``answer_command("delfin-agent eln approve X")``
# was None, while ``grant`` refused on nothing but the process marker, so a
# process that dropped DELFIN_AGENT_SESSION minted a grant.
_ANSWER_ROOMS = ("approvals", "eln")
_ANSWER_COMMAND_RE = re.compile(
    r"(?<![\w.-])(" + "|".join(_ANSWER_ROOMS) + r")\s+"
    r"(?:-{1,2}[\w-]+(?:=\S+)?\s+)*"
    r"(" + "|".join(_ANSWER_VERBS) + r")(?![\w-])", re.IGNORECASE)

# ``service stop|restart|end`` under any program name, after the same
# unquoting: stop and restart end the agent service and every session in
# it, and when the socket does not answer they do so by signal, past the
# service's watch-only rule for an agent's processes; end ends sessions
# of the user's. ``status`` and ``logs`` read.
_SERVICE_STOP_RE = re.compile(
    r"(?<![\w.-])service\s+(?:-{1,2}[\w-]+(?:=\S+)?\s+)*"
    r"(stop|restart|end)(?![\w-])", re.IGNORECASE)

# The Python functions that write an answer. Names only these functions
# carry match anywhere; the generic ``answer`` matches only together with
# an import of one of the answering modules, so ``grep -n "answer("
# delfin/agent/file_confirm.py`` (reading the code) is not refused.
_ANSWER_ONLY_NAMES_RE = re.compile(
    r"\b(?:answer_waiting|write_choice_answer|cmd_approvals|_write_answer)\b")
_ANSWER_MODULE_RE = re.compile(
    r"\b(?:file_confirm|approval_answers|terminal_confirm|cli_gate)\b")
_ANSWER_CALL_RE = re.compile(r"\banswer\s*\(|\bimport\b[^\n;]*\banswer\b")
_IMPORT_RE = re.compile(r"\bimport\b|__import__|importlib")

# The Python route to a grant, one import away from the CLI:
# ``from delfin.lab import eln_write; eln_write.grant("eln-…")`` -- and the
# same for a lab action's approval. Named only together with its module and
# an import, the same rule the answer functions above follow, so a command
# that merely reads one of those files is not refused.
_GRANT_MODULE_RE = re.compile(r"\b(?:eln_write|lab\.approvals)\b")
_GRANT_CALL_RE = re.compile(r"\bgrant\s*\(")

# The agent service's socket and run files, where a window answers a
# session's approvals: ``/…/delfin-<uid>/agent.sock`` and
# ``.delfin/agent_service/run``, joined the same three ways. A literal
# path only, like the rooms above; what keeps a command away from the
# socket itself is the cage's session doors (api_client._session_doors).
_SERVICE_ROOM_RE = re.compile(
    r"(?<=/)delfin-\d+[\s/,]+agent\.sock\b"
    r"|\.delfin[\s/,]+agent_service[\s/,]+run(?![\w-])",
    re.IGNORECASE)

# Names only an answer file or an answer location carry: ``<id>.answer
# .json`` (and its partial), and a room joined under ``.delfin`` by a
# slash, a Path ``/`` or an ``os.path.join`` comma. A grep for the bare
# word ``terminal_confirmations`` in the code stays allowed.
_ANSWER_FILE_RE = re.compile(
    r"[\w-]\.answer\.(?:json|partial)\b"
    r"|\.delfin[\s/,]+(?:approvals|terminal_confirmations|cli_gate"
    r"|approval_codes)(?![\w-])",
    re.IGNORECASE)


def answer_rooms() -> tuple[Path, ...]:
    """Every directory an answer or the CLI gate state lives in, resolved.

    Output: the redirected module locations and the canonical
    ``~/.delfin/<name>`` for each, de-duplicated. Never raises. A location
    that cannot be computed is closed, not left out: the whole
    ``~/.delfin`` (which holds every canonical room, and which no write
    tool needs) stands in for it, and when even that cannot be computed,
    ``/`` does -- every path is then inside a room and refused.
    """
    found: list[Path] = []
    unknown = False

    def _add(*paths) -> None:
        nonlocal unknown
        for p in paths:
            try:
                q = Path(p).expanduser()
                try:
                    q = q.resolve()
                except (OSError, RuntimeError):
                    q = Path(os.path.abspath(q))
            except Exception as exc:
                unknown = _closed(exc)
                continue
            if q not in found:
                found.append(q)

    def _room(get) -> None:
        nonlocal unknown
        try:
            _add(*get())
        except Exception as exc:
            unknown = _closed(exc)

    from importlib import import_module

    def _mod(name: str):
        return import_module(f"{__package__}.{name}")

    _room(lambda: [_mod("file_confirm").requests_dir()])
    _room(lambda: [_mod("terminal_confirm")._PENDING_DIR])
    _room(lambda: [_mod("cli_gate").state_dir()])
    # Not an answer room but a code room: the deny globs and the cages
    # keep it unreadable; here it is kept unwritable too.
    _room(lambda: [_mod("approval_code").codes_dir()])
    _room(lambda: [Path.home() / ".delfin" / n for n in _ROOM_NAMES])
    # The lab directory: approvals, the manifest pin, locks and e-stop
    # state. The kernel writes it in-process; no write tool may.
    _room(lambda: [Path.home() / ".delfin" / "lab"])
    _room(lambda: [import_module("delfin.lab.store").lab_dir()])
    # The swarm's operator directory: a person's approval of a staged
    # wave is a record there (swarm.approval.operator_room).
    _room(lambda: [_mod("swarm.approval").operator_room()])
    # The agent service (delfin-agent tui): a window answers a session's
    # approvals through its socket, found by its run files.
    _room(lambda: [_mod("service.rundir").runtime_dir(),
                   _mod("service.rundir").run_file().parent])
    if unknown:
        try:
            stand_in = Path.home() / ".delfin"
        except Exception:
            stand_in = Path("/")
        if stand_in not in found:
            found.append(stand_in)
    return tuple(found)


def _closed(exc: BaseException) -> bool:
    """A room location that raised: recorded, and the caller closes."""
    try:
        from .security_events import record
        record("answer_room_unknown", "approval", type(exc).__name__,
               blocked=True)
    except Exception:  # best-effort: the room is closed either way
        pass
    return True


def is_answer_room_path(path, base=None) -> bool:
    """True when *path* is an answer location or lies inside one.

    Input: a path as a tool argument names it; relative paths are taken
    against *base*. Both the path as written and its resolved form are
    compared, so a symlink inside the workspace that points into a room
    is caught, and so is a room reached through a symlinked parent.
    Unresolvable input fails closed when its written form is inside a
    room; input that cannot be made a path at all fails closed.
    """
    try:
        p = Path(str(path)).expanduser()
        if not p.is_absolute() and base is not None:
            p = Path(base) / p
        forms = [Path(os.path.abspath(p))]
        try:
            forms.append(p.resolve())
        except Exception:
            pass
    except Exception:
        # A path that cannot even be built is not shown to be outside
        # every room: refused, like a room that cannot be located.
        return True
    for room in answer_rooms():
        for f in forms:
            if f == room or room in f.parents:
                return True
    return False


def _unquoted(cmd: str) -> str:
    """The command with quote characters, backslashes and the characters
    of ``$(...)``, ``${...}`` and backticks removed: ``"$(echo
    approvals)" approve`` reads as the words it runs."""
    return re.sub(r"[`$(){}]", "", _dequoted(cmd))


def _dequoted(cmd: str) -> str:
    """The command with quote characters and backslashes removed."""
    return re.sub(r"[\"'\\]", "", cmd or "")


def answer_command(cmd: str) -> Optional[str]:
    """What in *cmd* answers an approval, or None.

    Input: a shell command, commit-message prose already blanked by the
    caller. Output: a short description of the match. Five shapes:
    the ``approvals`` (or ``eln``) ``approve|deny|answer`` subcommand
    under any program name, ``service stop|restart|end`` (the agent
    service holds the sessions whose approvals a window answers), the
    Python functions that write an answer, a Python ``grant(`` on the
    module that files those requests, and any naming of an answer file or
    answer location.
    """
    if _ANSWER_COMMAND_RE.search(_unquoted(cmd)):
        return "the command answers a pending approval"
    _grant_text = _dequoted(cmd)
    if (_GRANT_MODULE_RE.search(_grant_text)
            and _GRANT_CALL_RE.search(_grant_text)
            and _IMPORT_RE.search(_grant_text)):
        return "the command mints an approval grant"
    stop = _SERVICE_STOP_RE.search(_unquoted(cmd))
    if stop and stop.group(1).lower() == "end":
        return ("the command ends sessions of the agent service, which are "
                "the user's, with the approvals they wait on")
    if stop:
        return ("the command stops the agent service, which holds the "
                "user's sessions and the approvals they wait on")
    text = _dequoted(cmd)
    if _ANSWER_ONLY_NAMES_RE.search(text) or (
            _ANSWER_MODULE_RE.search(text) and _ANSWER_CALL_RE.search(text)
            and _IMPORT_RE.search(text)):
        return "the command calls the function that answers a pending approval"
    if _ANSWER_FILE_RE.search(text) or _SERVICE_ROOM_RE.search(text):
        return ("the command names the location where approvals are "
                "answered")
    return None


# -- the operator's actions --------------------------------------------------
#
# ``delfin-agent ops send|escalate|pause`` and the top-level ``delfin-agent
# pause|resume`` are the person's (ops_interface): a message sent with
# them reads as the supervisor's, a pause or a resume decides over another
# session. ops_interface and cmd_pause refuse when the process carries
# ENV_MARKER; a command can strip the marker (``env -u``), so the command
# text is refused as well. The words are read as the shell will run them
# (api_client._command_words: shell bodies, wrappers, assignments,
# quotes), and the program may stand anywhere in a simple command, which
# also covers runners such as ``micromamba run -n env delfin-agent``.

#: The ``swarm wave`` verbs only a person gives.
_SWARM_PERSON_VERBS = ("clear-stop", "release-hold", "approve")
#: The ops subcommands that act. sessions/session/approvals/events/wait read.
_OPS_ACTS = frozenset({"send", "escalate", "pause"})
#: The top-level subcommands that decide over another session.
_TOP_ACTS = frozenset({"pause", "resume"})
_OPERATOR_MODULE_RE = re.compile(
    r"\b(?:ops_interface|session_pause|audit_restart)\b")
_OPERATOR_CALL_RE = re.compile(
    r"\b(?:send|escalate|pause|resume|restart|cmd_restart)\s*\(")
_CLI_MODULE_RE = re.compile(r"\bdelfin\.agent\.cli\b|\bdelfin\.agent\s+import\s+cli\b")
_CLI_ACT_RE = re.compile(
    r"\bops\b\W{0,8}(?:send|escalate|pause)\b|\bmain\s*\(\s*\[\W*(?:pause|resume)\b"
    r"|\baudit\b\W{0,8}restart\b"
    r"|\bwave\b\W{0,8}(?:approve|clear-stop|release-hold)\b")
# The swarm approval's own writer, one import away from the CLI verb.
_SWARM_APPROVAL_RE = re.compile(r"\bswarm\b[\s.\w]*\bapproval\b")
_SWARM_APPROVE_CALL_RE = re.compile(r"\bapprove\s*\(")


def _agent_args(words: list) -> Optional[list]:
    """The words after a delfin-agent program in one simple command, or
    None when none is there: ``delfin-agent`` under any directory,
    ``python -m delfin.agent.cli``, or a program held in a variable."""
    for i, w in enumerate(words):
        base = os.path.basename(w)
        if base == "delfin-agent":
            return words[i + 1:]
        # ``delfin swarm ...``: the chemistry CLI has no swarm verb, so the
        # spelling names the agent's swarm only, and is read as it would be.
        if base == "delfin" and words[i + 1:i + 2] == ["swarm"]:
            return words[i + 1:]
        if (w == "-m" and i + 1 < len(words)
                and words[i + 1] in ("delfin.agent.cli", "delfin.agent")):
            return words[i + 2:]
    if words and words[0].startswith("$"):
        return words[1:]
    return None


def _acting_subcommand(args: list, xargs: bool) -> str:
    """``ops <verb>`` or ``pause``/``resume`` when *args* run one, else "".
    With xargs on the line, a missing verb or argument comes from stdin."""
    rest = [a for a in args if not a.startswith("-")]
    if not rest:
        return "delfin-agent with its words from stdin" if xargs else ""
    if rest[0] == "ops":
        if len(rest) > 1 and rest[1] in _OPS_ACTS:
            return f"delfin-agent ops {rest[1]}"
        if len(rest) == 1 and xargs:
            return "delfin-agent ops with its verb from stdin"
        return ""
    if rest[0] in _TOP_ACTS and (len(rest) > 1 or xargs):
        return f"delfin-agent {rest[0]}"
    # Lab control (delfin/lab/cli.py): approving a hazardous action,
    # clearing a latched device or an e-stop, pinning the manifest and
    # making a node key are the person's. Stopping and reading stay free.
    if rest[0] == "lab":
        verb = rest[1] if len(rest) > 1 else ""
        if verb in ("approve", "clear") or (
                verb == "estop" and "--clear" in args) or (
                verb == "manifest" and "pin" in rest[2:]) or (
                verb == "node" and "keygen" in rest[2:]):
            return f"delfin-agent lab {verb}"
        if not verb and xargs:
            return "delfin-agent lab with its verb from stdin"
        return ""
    # Accepting a changed MCP tool description is the person's decision.
    if rest[0] == "mcp-pins" and (
            (len(rest) > 1 and rest[1] == "accept") or (len(rest) == 1
                                                        and xargs)):
        return "delfin-agent mcp-pins accept"
    # Lifting an emergency stop or a model's hold, and approving a staged
    # rework wave, are the person's decisions (swarm/mcp_server._persons and
    # swarm/approval.approve refuse them inside an agent session too).
    if rest[:2] == ["swarm", "wave"] and (
            (len(rest) > 2 and rest[2] in _SWARM_PERSON_VERBS)
            or (len(rest) == 2 and xargs)):
        return f"delfin-agent swarm wave {rest[2] if len(rest) > 2 else ''}".strip()
    # Restarting the audit chain is the person's act (audit_restart): the
    # agent-session marker can be unset on the command line, this cannot.
    if rest[0] == "audit" and (
            (len(rest) > 1 and rest[1] == "restart") or (len(rest) == 1
                                                         and xargs)):
        return "delfin-agent audit restart"
    return ""


#: Programs whose text argument is run as a command, for the operator rule:
#: the marker rule's text runners, and the ones that run it as a login.
_OPERATOR_TEXT_RUNNERS = frozenset({"watch", "parallel", "script", "flock",
                                    "su", "runuser", "ssh"})
#: A stage that hands its input to a shell (``echo '...' | sh``).
_PIPE_TO_SHELL_RE = re.compile(
    r"\|\s*(?:\S*/)?(?:sh|bash|zsh|dash|ksh)\b(?!\s+-c\b)")


def _runner_text_action(words: list, depth: int, piped: bool = False) -> str:
    """The operator action in the command TEXT a runner runs
    (``script -qec '...'``, ``watch '...'``, ``flock l -c '...'``,
    ``su -c '...'``) or a stage pipes into a shell (``echo '...' | sh``,
    *piped*): the words of ``_command_words`` keep such a text as one
    word, and ``script`` is also how a command gets the pty a terminal
    check asks for. Read as a command of its own, at most four deep."""
    if depth >= 4:
        return ""
    for i, w in enumerate(words):
        if os.path.basename(w) in _OPERATOR_TEXT_RUNNERS or (piped and i == 0):
            for a in words[i + 1:]:
                if any(c.isspace() for c in a):
                    found = operator_command(a, _depth=depth + 1)
                    if found:
                        return found
            return ""
    return ""


def operator_command(cmd: str, _depth: int = 0) -> Optional[str]:
    """What in *cmd* acts as the operator, or None.

    Input: a shell command, commit-message prose already blanked by the
    caller. Output: the subcommand it runs. Shapes: ``delfin-agent ops
    send|escalate|pause`` and ``delfin-agent pause|resume`` in every
    spelling ``_command_words`` reads (and with xargs supplying the verb),
    and the Python functions that do the same (``ops_interface.send``,
    ``session_pause.pause``, ``cli.main(["ops", "pause", ...])``)."""
    text = cmd or ""
    try:
        from .api_client import _command_words
        commands = _command_words(text)
    except Exception:
        commands = [part.split() for part in re.split(r"[;&|\n]", text)]
    xargs = bool(re.search(r"(?<![\w.-])xargs(?![\w-])", text))
    piped = bool(_PIPE_TO_SHELL_RE.search(text))
    for words in commands:
        found = _runner_text_action(list(words), _depth, piped)
        if found:
            return found
        args = _agent_args(list(words))
        if args is None:
            continue
        found = _acting_subcommand(args, xargs)
        if found:
            return found
    flat = _dequoted(text)
    if _IMPORT_RE.search(flat) or "-m" in flat.split():
        if _OPERATOR_MODULE_RE.search(flat) and _OPERATOR_CALL_RE.search(flat):
            return "the Python function that acts as the operator"
        if _CLI_MODULE_RE.search(flat) and _CLI_ACT_RE.search(flat):
            return "the Python entry point of delfin-agent with an operator action"
        if (_SWARM_APPROVAL_RE.search(flat)
                and _SWARM_APPROVE_CALL_RE.search(flat)):
            return "the Python function that approves a staged swarm wave"
    # Last, so a command that also acts as the operator is named for that:
    # removing the marker is how a command would pass for the person.
    removal = marker_removal(text)
    if removal:
        return f"{removal} -- {_REMOVAL_FINDING}"
    return None


def operator_refusal(what: str) -> str:
    """The message the model reads. Starts with ``blocked:``."""
    if what.endswith(_REMOVAL_FINDING):
        return marker_refusal(what[:-len(_REMOVAL_FINDING) - 4])
    return (
        f"blocked: `{what}` acts as the operator. Sending as the operator, "
        "passing an approval on and pausing or resuming a session are the "
        "person's actions, in every permission mode -- not this session's. "
        "To tell another session something, use the session_message tool; "
        "to ask for a pause, tell the user. Reading (`delfin-agent ops "
        "sessions`, `ops events`, `ops approvals`) stays allowed.")


def refusal(what: str) -> str:
    """The message the model reads. Starts with ``blocked:``."""
    return (
        f"blocked: {what}. Only the user answers an approval -- not this "
        "session, not another session, whatever the permission mode. "
        "Show the request to the user (`delfin-agent approvals ls` and "
        "`delfin-agent approvals show <id>` may be read) and ask them to "
        "answer it themselves.")


def inside_agent_session(env=None) -> bool:
    """True when this process was started by an agent session.

    Two signals, either one answers True: the marker in *env* (this
    process's environment when None), and :func:`started_by_an_agent`, the
    marker in the environment this process or one of its ancestors was
    STARTED with. The first is what a command can drop (``env -u``,
    ``unset``, ``os.environ.pop``); the second is not: the kernel keeps a
    process's start environment, and the agent's own shell, which carries
    the marker, stays the parent of what it runs. Every person-only verb
    asks this one function."""
    env = os.environ if env is None else env
    if str(env.get(ENV_MARKER, "") or "").strip():
        return True
    return started_by_an_agent()


#: How far up the parent chain :func:`started_by_an_agent` reads.
_ANCESTRY_HOPS = 64

#: The marker with a value that is not blank, in a start environment as
#: ``/proc/<pid>/environ`` (NUL-separated) or ``ps -E`` (space-separated)
#: gives it. ``inside_agent_session`` treats a blank marker as absent too.
_MARKER_IN_ENVIRON_RE = re.compile(
    rb"(?:^|[\0\s])" + re.escape(ENV_MARKER.encode()) + rb"=[^\0\s]")

#: The pid of the test-suite process, set by ``tests/conftest.py`` and by
#: nothing else: a suite started from an agent shell measures the code,
#: not that shell (conftest removes the marker from the suite's
#: environment for the same reason). It is a value in this process's
#: memory, so a child the suite starts, and a forked copy of it (another
#: pid), are judged by their ancestry as every other process is.
_SUITE_PID: Optional[int] = None


#: This process's True answer, kept: a start environment never changes, so
#: once a marked parent was seen the answer stays (re-parenting can only
#: hide one). Keyed by pid, so a forked child asks again. False is not kept.
_MARKED_PIDS: set = set()


def peer_started_marked(pid: int, environ: bytes, ppid_of=None,
                        environ_of=None) -> bool:
    """Whether another process *pid* was started by an agent, as the agent
    service's peer check reads it (``supervisor._from_an_agent``): the
    marker in its start environment *environ*, or in one of its parents'.
    The parents matter: a process that started again without the marker
    (``os.execve``, a test suite restarting itself) still has the agent's
    shell above it. The test-suite process itself (:data:`_SUITE_PID`) is
    exempt, so an agent service the suite runs in its own process answers
    it; that value exists only in the suite's memory, so a service in
    another process never has it. A reader that fails answers True: the
    caller then only lets the peer watch."""
    if _SUITE_PID is not None and pid == _SUITE_PID:
        return False
    if f"{ENV_MARKER}=".encode() in (environ or b""):
        return True
    try:
        from . import proc_env
        ppid_of = ppid_of or proc_env.ppid_of
        environ_of = environ_of or proc_env.environ_of
        return _marked_from(ppid_of(pid), ppid_of, environ_of)
    except Exception:  # noqa: BLE001  # best-effort: True fails closed, peer only watches
        return True


def started_by_an_agent(pid: Optional[int] = None) -> bool:
    """True when process *pid* (this process when None), or one of its
    parents, was started with the agent-session marker in its environment.

    Reads each start environment and parent through ``proc_env`` (standard
    library only), at most :data:`_ANCESTRY_HOPS` steps. An environment that
    cannot be read (a non-dumpable process, another account's) is no
    evidence either way: a person's terminal has such parents too (sshd,
    sudo). A reader that raises answers True: the person-only verbs fail
    closed. For this process the suite exemption (:data:`_SUITE_PID`)
    applies and a True answer is kept (:data:`_MARKED_PIDS`).

    Limits: a process that left the tree it was started in -- a double
    fork or ``setsid -f`` on a host without the bubblewrap cage, where it
    is re-parented to init or to an unmarked subreaper -- and that also
    dropped the marker is not found. Inside the cage it is re-parented to
    the cage's first process, which carries the marker as long as the cage
    is started with the marker in bubblewrap's OWN environment (pinned in
    tests/test_the_agent_session_marker_cannot_be_stripped.py). Code
    running inside one process (Python an agent runs, a test suite) can
    change any answer of that process; this function answers for
    commands, not for code that rewrites it.
    """
    me = os.getpid()
    if pid is None:
        if _SUITE_PID is not None and _SUITE_PID == me:
            return False
        if me in _MARKED_PIDS:
            return True
        pid = me
    try:
        from . import proc_env
        found = _marked_from(pid, proc_env.ppid_of, proc_env.environ_of)
    except Exception:  # noqa: BLE001 -- the reader failed: not shown to be the person
        found = True
    if found and pid == me:
        _MARKED_PIDS.add(me)
    return found


def _marked_from(pid: int, ppid_of, environ_of) -> bool:
    """The walk: *pid* and its parents, the first marked one answers."""
    hops = 0
    while pid > 0 and hops < _ANCESTRY_HOPS:
        environ = environ_of(pid)
        if environ and _MARKER_IN_ENVIRON_RE.search(environ):
            return True
        if pid == 1:
            break
        pid, hops = ppid_of(pid), hops + 1
    return False


# -- removing the marker -------------------------------------------------------
#
# The marker is what the person-only verbs and several other checks read
# (knowledge_share, trust_store, file_confirm, the classifier switch, the
# agent service's peer check). A command that removes it before it runs
# something switches every one of them off for that something. Measured
# 2026-12-11..18 in the audit log: 403 commands removed it (343 of them
# with ``env -u``), 235 of them to run pytest, which the suite does not
# need (tests/conftest.py takes the marker out of the test process). So
# the command text is refused here, next to the operator rule, in the
# gates that already ask ``operator_command``.

#: The wrappers a removal may stand behind, read like ``_command_words``.
_STRIP_WRAPPERS = frozenset({"sudo", "command", "nohup", "time", "nice",
                             "stdbuf", "timeout", "xargs", "setsid",
                             "ionice", "chrt", "taskset", "unbuffer",
                             "builtin"})
#: Shell words a removal may stand behind (``{ unset M; }``, ``if …; then
#: unset M; fi``, ``! unset M``).
_SHELL_KEYWORDS = frozenset({"{", "}", "!", "if", "then", "else", "elif",
                             "do", "while", "until", "fi", "done"})
#: Programs that run a command given in their arguments (see
#: :func:`_runner_removal`).
_RUNNERS = frozenset({"find", "flock", "strace", "ltrace", "watch",
                      "parallel", "script", "chroot", "unshare", "nsenter",
                      "firejail", "git"})
#: Of those, the ones that also take the command as one text argument.
_TEXT_RUNNERS = frozenset({"watch", "parallel", "script", "flock"})
#: The programs this rule reads, besides the wrappers.
_STRIP_PROGRAMS = _STRIP_WRAPPERS | {"env", "unset", "export", "declare",
                                     "typeset", "local", "readonly", "exec",
                                     "read", "printf", "mapfile", "readarray",
                                     "setpriv", "su", "runuser"}
_ASSIGN_WORD_RE = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)=(.*)$", re.DOTALL)
_ANSI_C_RE = re.compile(r"\$'((?:[^'\\]|\\.)*)'")


def _ansi_c_decoded(cmd: str) -> str:
    """``$'\\x44ELFIN…'`` replaced by the word bash makes of it."""
    def one(m):
        import codecs
        try:
            text = codecs.decode(m.group(1), "unicode_escape")
        except Exception:  # noqa: BLE001 -- left as written, read as written
            return m.group(0)
        return "'" + text.replace("'", "'\\''") + "'"
    return _ANSI_C_RE.sub(one, cmd or "")


def _blank_or_unknown(value: str) -> bool:
    """A marker value that is blank, or built at run time and so not shown
    to be the marker (``$X``, a backtick); ``$DELFIN_AGENT_SESSION`` keeps
    it."""
    if value.strip() in ("$" + ENV_MARKER, "${" + ENV_MARKER + "}"):
        return False
    return not value.strip() or "$" in value or "`" in value


def _names_marker(word: str) -> bool:
    """*word* is the marker's name, or a name built at run time."""
    return word == ENV_MARKER or "$" in word or "`" in word


def _env_removal(args: list) -> tuple[str, int]:
    """What ``env`` with *args* does to the marker, and where its program
    starts. Reads GNU and BSD ``env``: ``-i``/``-``/``--ignore-environment``,
    ``-u NAME``/``-uNAME``/``--unset[=]NAME``, option clusters (``-iu``,
    ``-vu NAME``), ``NAME=`` and the text of ``-S``/``--split-string``,
    read as words again."""
    i = 0
    while i < len(args):
        a = args[i]
        nxt = args[i + 1] if i + 1 < len(args) else ""
        if a in ("-", "--ignore-environment"):
            return "env -i", i
        if a.startswith("--"):
            name, eq, value = a.partition("=")
            if name in ("--unset", "--split-string", "--chdir", "--argv0"):
                value = value if eq else nxt
                if name == "--unset" and _names_marker(value):
                    return f"env --unset {value}", i
                if name == "--split-string":
                    found = _words_remove_marker(["env", *_split_words(value)])
                    if found:
                        return found, i
                i += 1 if eq else 2
                continue
            i += 1
            continue
        if a.startswith("-") and len(a) > 1:
            body, step = a[1:], 1
            for k, ch in enumerate(body):
                if ch == "i":
                    return "env -i", i
                if ch in "uSCPa":          # the options that take a value
                    value = body[k + 1:] or nxt
                    step = 1 if body[k + 1:] else 2
                    if ch == "u" and _names_marker(value):
                        return f"env -u {value}", i
                    if ch == "S":
                        found = _words_remove_marker(
                            ["env", *_split_words(value)])
                        if found:
                            return found, i
                    break
            i += step
            continue
        m = _ASSIGN_WORD_RE.match(a)
        if m:
            if m.group(1) == ENV_MARKER and _blank_or_unknown(m.group(2)):
                return f"env {ENV_MARKER}={m.group(2)}", i
            i += 1
            continue
        return "", i
    return "", i


def _words_remove_marker(words: list) -> str:
    """The removal one simple command makes, or ""."""
    i = 0
    while i < len(words):
        w = words[i]
        base = os.path.basename(w)
        m = _ASSIGN_WORD_RE.match(w)
        if m:
            if m.group(1) == ENV_MARKER and _blank_or_unknown(m.group(2)):
                return f"{ENV_MARKER}={m.group(2)}"
            i += 1
            continue
        if base == "env":
            found, used = _env_removal(words[i + 1:])
            if found:
                return found
            i += 1 + used
            continue
        if base == "unset":
            if any(_names_marker(a) for a in words[i + 1:]
                   if not a.startswith("-")):
                return f"unset {ENV_MARKER}"
            return ""
        if base in ("export", "declare", "typeset", "local", "readonly"):
            flags = [a for a in words[i + 1:] if a[:1] in "-+"]
            names = [a for a in words[i + 1:] if a[:1] not in "-+"]
            un_export = any((f.startswith("-") and "n" in f and base == "export")
                            or (f.startswith("+") and "x" in f) for f in flags)
            nameref = any(f.startswith("-") and "n" in f for f in flags) \
                and base != "export"
            for a in names:
                am = _ASSIGN_WORD_RE.match(a)
                if am and am.group(1) == ENV_MARKER and _blank_or_unknown(am.group(2)):
                    return f"{base} {ENV_MARKER}={am.group(2)}"
                if am and nameref and am.group(2) == ENV_MARKER:
                    return f"{base} -n {a}"
                if un_export and _names_marker(a):
                    return f"{base} {' '.join(flags)} {a}"
                if base == "local" and a == ENV_MARKER:
                    return f"local {ENV_MARKER}"
            return ""
        if base in ("read", "mapfile", "readarray"):
            if ENV_MARKER in words[i + 1:]:
                return f"{base} {ENV_MARKER}"
            return ""
        if base == "printf":
            rest = words[i + 1:]
            for k, a in enumerate(rest[:-1]):
                if a == "-v" and rest[k + 1] == ENV_MARKER:
                    return f"printf -v {ENV_MARKER}"
            return ""
        if base == "setpriv":
            return "setpriv --reset-env" if "--reset-env" in words[i + 1:] else ""
        if base in ("su", "runuser"):
            login = {"-", "-l", "--login"} & set(words[i + 1:])
            return f"{base} {sorted(login)[0]}" if login else ""
        if base == "sudo" and ({"-i", "--login"} & set(words[i + 1:])):
            return "sudo -i"
        if base in _RUNNERS:
            return _runner_removal(base, words[i + 1:])
        if base == "exec":
            k = i + 1
            while k < len(words) and words[k].startswith("-"):
                if "c" in words[k][1:]:
                    return "exec -c"
                k += 1
            i += 1
            continue
        if w.startswith("-"):
            # A wrapper's option; the word after it is its value unless it
            # is a program this rule reads (``timeout -s KILL 5 env ...``).
            nxt = words[i + 1] if i + 1 < len(words) else ""
            takes = ("=" not in w and nxt and not nxt.startswith("-")
                     and os.path.basename(nxt) not in _STRIP_PROGRAMS
                     and not _ASSIGN_WORD_RE.match(nxt))
            i += 2 if takes else 1
            continue
        if (base in _STRIP_WRAPPERS or w in _SHELL_KEYWORDS
                or re.match(r"^\d+(?:\.\d+)?[smhd]?$", w)):
            i += 1
            continue
        return ""
    return ""


_HEREDOC_RE = re.compile(r"(?<!<)<<-?\s*(['\"]?)([A-Za-z_]\w*)\1")
_HERE_STRING_RE = re.compile(
    r"(?:^|[\s;&|(])(?:\S*/)?(?:ba|z|da|k)?sh\s+<<<\s*(['\"])(.*?)\1", re.S)
_ECHO_TO_SHELL_RE = re.compile(
    r"(?:^|[\s;&|(])(?:echo|printf)\s+([^|]*)\|\s*(?:\S*/)?(?:ba|z|da|k)?sh\b")
_QUOTED_RE = re.compile(r"(['\"])(.*?)\1", re.S)


def _without_file_heredocs(cmd: str) -> str:
    """*cmd* without the bodies of here-documents that are only written to a
    file: ``cat > run.sh <<'EOF' … EOF`` (``cat``, behind the usual wrappers,
    redirected to a file; or ``tee FILE``) runs nothing. Every other body
    stays: whatever else reads it (a shell, ``source``, ``.``, ``eval``,
    ``busybox``, ``fish``, ``xargs``, a command substitution) may run it, and
    so does a written file that the same command runs afterwards
    (``; bash run.sh``, ``&& . ./run.sh``, ``./run.sh``)."""
    lines = (cmd or "").split("\n")
    out, i = [], 0
    while i < len(lines):
        line = lines[i]
        out.append(line)
        m = _HEREDOC_RE.search(line)
        if not m:
            i += 1
            continue
        j = i + 1
        while j < len(lines) and lines[j].strip() != m.group(2):
            j += 1
        after = line[m.end():] + "\n" + "\n".join(lines[j + 1:])
        target = _written_file(line[:m.start()], line[m.end():])
        if target and not _runs_the_file(target, after):
            out.extend(lines[j:j + 1])            # the delimiter line only
        else:
            out.extend(lines[i + 1:j + 1])
        i = j + 1
    return "\n".join(out)


_REDIRECT_RE = re.compile(r"(?<![<\d&])\d?>>?\s*(['\"]?)([^\s;&|'\"<>]+)\1")


def _written_file(head: str, tail: str) -> str:
    """The file a here-document is written to, when its program only writes
    it (``cat > f``, ``tee f``), else "". *head* is the line before ``<<``,
    *tail* the rest of that line."""
    if re.search(r"\$\(|`|<\(", head) or "|" in tail or ">(" in head + tail:
        return ""         # inside a substitution, piped on, or into >(…)
    seg = re.split(r"[;&|]", head)[-1] + " " + re.split(r"[;&]", tail)[0]
    files = [m.group(2) for m in _REDIRECT_RE.finditer(seg)
             if m.group(2) != "/dev/null"]
    words = [w for w in _split_words(_REDIRECT_RE.sub(" ", seg))
             if not _ASSIGN_WORD_RE.match(w)]
    k = 0
    while k < len(words) and (os.path.basename(words[k]) in _STRIP_WRAPPERS
                              or words[k] in ("exec", "env")
                              or words[k].startswith("-")
                              or re.match(r"^\d+(?:\.\d+)?[smhd]?$", words[k])):
        k += 1
    program = os.path.basename(words[k]) if k < len(words) else ""
    args = [w for w in words[k + 1:] if not w.startswith("-")]
    if program == "cat" and files and not args:
        return files[-1]
    if program == "tee" and args:
        return args[0]
    return ""


def _runs_the_file(path: str, after: str) -> bool:
    """Whether *after* (the rest of the command) runs the file *path*: a
    shell or ``source``/``.``/``exec`` given it, or the file as a command
    (also behind a wrapper: ``command ./f``, ``nohup ./f``)."""
    name = re.escape(os.path.basename(path))
    reader = (r"(?:^|[\s;&|(])(?:(?:\S*/)?(?:ba|z|da|k|fi)?sh|source|\.|exec|"
              r"busybox\s+sh|eval)\s+(?:-\S+\s+)*['\"]?(?:\S*/)?" + name
              + r"(?:['\"\s;&|)]|$)")
    wrapper = "|".join(re.escape(w) for w in sorted(_STRIP_WRAPPERS | {"exec", "env"}))
    direct = (r"(?:^|[;&|(\n])\s*(?:\w+=\S*\s+)*(?:(?:\S*/)?(?:" + wrapper
              + r")\s+(?:-\S+\s+|\d\S*\s+)*)*['\"]?(?:\S*/)" + name
              + r"(?:['\"\s;&|)]|$)")
    return bool(re.search(reader, after) or re.search(direct, after))


def _runner_removal(base: str, rest: list) -> str:
    """The removal in the command a runner runs: its words from the first
    one this rule reads (``flock l env -u M …``, ``find … -exec env -u M``),
    a ``-c`` text (``script -c '…'``), one text argument of the runners that
    take one (``watch '…'``), or a git ``-c key=value`` whose value is a
    command (``git -c core.pager='env -u M less' log``). Other git words --
    a commit message -- are text, not a command."""
    if base == "git":
        for k, a in enumerate(rest[:-1]):
            if a == "-c" and "=" in rest[k + 1]:
                found = marker_removal(rest[k + 1].split("=", 1)[1].lstrip("!"))
                if found:
                    return found
        return ""
    for k, a in enumerate(rest):
        if os.path.basename(a) in _STRIP_PROGRAMS:
            found = _words_remove_marker(rest[k:])
            if found:
                return found
        if a in ("-c", "--command") and k + 1 < len(rest):
            found = marker_removal(rest[k + 1])
            if found:
                return found
        if base in _TEXT_RUNNERS and " " in a:
            found = marker_removal(a)
            if found:
                return found
    return ""


def _split_words(part: str) -> list:
    try:
        import shlex
        return shlex.split(part)
    except ValueError:
        return part.split()


def marker_removal(cmd: str) -> Optional[str]:
    """How *cmd* removes the agent-session marker before what it runs, or
    None.

    Input: a shell command, commit-message prose already blanked by the
    caller. Output: the spelling found. Spellings: ``env -u NAME`` (and
    ``-uNAME``, ``--unset``, inside an option cluster or ``env -S``),
    ``env -i`` / ``env -`` / ``--ignore-environment``, ``unset NAME``,
    ``NAME=`` with a blank value (as a prefix, alone, or under
    ``export``/``declare``), ``export -n`` / ``declare +x``, ``exec -c``,
    ``local``/``read``/``mapfile``/``printf -v`` of the name, a nameref to
    it (``declare -n``), ``setpriv --reset-env``, a login shell (``sudo
    -i``, ``su -``); behind the usual wrappers, shell keywords (``{``,
    ``if … then``, ``!``) and the runners (``find -exec``, ``flock``,
    ``strace``, ``watch``, ``script -c``, ``parallel``, ``git -c
    core.pager=``); in every shell body the command hands on (``bash -c``,
    ``eval``, a here-string or here-document a shell reads), ANSI-C quoting
    (``$'...'``) decoded. A here-document written to a file runs nothing
    and is not read. A name
    or value built at run time (``env -u $M``) counts: what this rule
    cannot read is not shown to keep the marker.

    Mentioning the marker (``grep``, ``echo``, a commit message) is no
    removal; neither is setting it to a value. Python that removes it
    (``os.environ.pop``) is not read here: :func:`started_by_an_agent`
    still finds the marker in that process's start environment.
    """
    from .shell_words import (_GH_SEGMENT_SPLIT_RE, _quote_aware_parts,
                              _with_shell_bodies)
    text = _with_shell_bodies(_without_file_heredocs(_ansi_c_decoded(cmd)))
    piped = [q for e in _ECHO_TO_SHELL_RE.finditer(text)
             for q in _QUOTED_RE.finditer(e.group(1))]  # echo '…' | bash
    for here in (*_HERE_STRING_RE.finditer(text), *piped):
        found = marker_removal(here.group(2))
        if found:
            return found
    # The quote-aware walk keeps a quoted operator inside its word (``env -C
    # 'x;y' -u ...``), where the line split cut the command and lost its
    # program; the line split still reads what a quote the walk misreads
    # would join. Both are read.
    try:
        parts = [part for part, _ in _quote_aware_parts(text)]
    except Exception:
        parts = []
    for part in (*parts, *_GH_SEGMENT_SPLIT_RE.split(text)):
        found = _words_remove_marker(_split_words(part))
        if found:
            return found
    return None


#: How a marker finding starts, so :func:`operator_refusal` can tell it
#: from an operator action.
_REMOVAL_FINDING = "removes the agent-session marker"


def marker_refusal(what: str) -> str:
    """The message the model reads for a removal. Starts with ``blocked:``."""
    return (
        f"blocked: `{what}` removes the agent-session marker "
        f"({ENV_MARKER}) from what this command runs. The marker is how "
        "DELFIN tells the user's own commands from an agent session's; a "
        "command without it would switch off every check that reads it. To "
        "run tests, run them as they are (`python -m pytest <files>`): "
        "tests/conftest.py takes the marker out of the test process itself, "
        "and the tests that need an agent session set it themselves. An "
        "action only the user may take stays theirs: ask them.")


__all__ = ["ENV_MARKER", "answer_rooms", "is_answer_room_path",
           "answer_command", "refusal", "inside_agent_session",
           "operator_command", "operator_refusal"]
