"""Emit scratch/approval_guard.py.patch: the settle refusal, as a unified diff.

The module is on the self-modification guard, so the change ships as a patch a
person applies in review (scratch/PR.md). This script writes the patch only; it
does not touch delfin/agent/approval_guard.py.
"""
import difflib
import pathlib

TARGET = "delfin/agent/approval_guard.py"
path = pathlib.Path(TARGET)
old = path.read_text()

# --- 1. the rule, next to the answering-room rule it extends -----------------
anchor_old = '''_ANSWER_ROOMS = ("approvals", "eln")
_ANSWER_COMMAND_RE = re.compile(
    r"(?<![\\w.-])(" + "|".join(_ANSWER_ROOMS) + r")\\s+"
    r"(?:-{1,2}[\\w-]+(?:=\\S+)?\\s+)*"
    r"(" + "|".join(_ANSWER_VERBS) + r")(?![\\w-])", re.IGNORECASE)
'''
assert old.count(anchor_old) == 1, "the _ANSWER_COMMAND_RE anchor moved"

anchor_new = anchor_old + '''
# ``lab upload <run> --settle ...`` settles a request whose reply was lost:
# eln_upload.settle decides whether a write that may already exist on the
# server is repeated, and its docstring says no model may decide that about
# its own action. The room-and-verb rule above cannot see it -- ``upload`` is
# not an answering verb, and ``settle`` is a flag -- and the only guard there
# was the process marker, which the command itself can drop. Measured on main:
# ``answer_command("env -u DELFIN_AGENT_SESSION delfin-agent lab upload run-1
# --settle absent")`` was None, so a process that stripped the marker settled
# a lost upload.
#
# ``--settle`` is a flag of that one subcommand only (delfin/lab/cli.py), and
# the words around it are what a wrapper rewrites, so the rule reads the same
# two words the CLI dispatches on, then the flag: ``lab upload`` before it,
# quotes and backslashes already removed (``--sett\\le``, ``"lab" upload``).
# A window bounds how far apart they may lie, so the rule stays local to one
# command line instead of matching a flag mentioned far away. Reading stays
# allowed: a grep for ``--settle`` alone names no ``lab upload``.
_SETTLE_RE = re.compile(
    r"(?<![\\w.-])lab\\s+upload\\b[\\s\\S]{0,200}?-{1,2}settle(?![\\w-])",
    re.IGNORECASE)
'''
new = old.replace(anchor_old, anchor_new, 1)

# --- 2. the check, in answer_command -----------------------------------------
check_old = '''    if _ANSWER_COMMAND_RE.search(_unquoted(cmd)):
        return "the command answers a pending approval"
'''
assert new.count(check_old) == 1, "the answer_command anchor moved"

check_new = check_old + '''    if _SETTLE_RE.search(_dequoted(cmd)):
        return "the command settles a lost ELN upload"
'''
new = new.replace(check_old, check_new, 1)

# --- 3. the docstring says what it now refuses -------------------------------
doc_old = '''    caller. Output: a short description of the match. Five shapes:
    the ``approvals`` (or ``eln``) ``approve|deny|answer`` subcommand
    under any program name, ``service stop|restart|end`` (the agent
'''
assert new.count(doc_old) == 1, "the docstring anchor moved"
doc_new = '''    caller. Output: a short description of the match. Six shapes:
    the ``approvals`` (or ``eln``) ``approve|deny|answer`` subcommand
    under any program name, a ``lab upload --settle`` (the answer about a
    request whose reply was lost), ``service stop|restart|end`` (the agent
'''
new = new.replace(doc_old, doc_new, 1)

diff = "".join(difflib.unified_diff(
    old.splitlines(keepends=True), new.splitlines(keepends=True),
    fromfile="a/" + TARGET, tofile="b/" + TARGET, n=3))
header = f"diff --git a/{TARGET} b/{TARGET}\n"
pathlib.Path("scratch/approval_guard.py.patch").write_text(header + diff)
print(header + diff)
