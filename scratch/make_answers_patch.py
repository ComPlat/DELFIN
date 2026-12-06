"""Emit scratch/approval_answers.py.patch: preview_line keeps every line.

approval_answers.py is on the self-modification guard, so the change ships as
a patch a person applies in review. This script writes the patch only.
"""
import difflib
import pathlib

TARGET = "delfin/agent/approval_answers.py"
path = pathlib.Path(TARGET)
old = path.read_text()

old_fn = '''def preview_line(record: dict, width: int = 80) -> str:
    """One line saying what a pending request is about (Phase 3).

    The subject is the command, else the path, else the question of a
    choice request -- the three things an operator decides on. Clipped
    to *width* with an ellipsis so a long command cannot push the rest
    of the listing off the pane.
    """
    subject = str(record.get("command") or "").strip()
    if not subject:
        subject = str(record.get("path") or "").strip()
    if not subject:
        payload = record.get("payload")
        if isinstance(payload, dict):
            subject = str(payload.get("question") or "").strip()
    if not subject:
        subject = str(record.get("preview") or "").strip()
    subject = " ".join(subject.split())
    if len(subject) > width:
        subject = subject[:max(0, width - 1)] + "…"
    return subject
'''
assert old.count(old_fn) == 1, "the preview_line anchor moved"

new_fn = '''def preview_line(record: dict, width: int = 80) -> str:
    """One line saying what a pending request is about (Phase 3).

    The subject is the command, else the path, else the question of a
    choice request -- the three things an operator decides on.

    The subject is rendered by ``repl_render.render_run_command`` first, so a
    control character or an invisible character inside a command cannot decide
    how it reads. Folding onto one line is the listing's own job, and folding
    is where a later line used to disappear: the command's line breaks were
    collapsed into spaces and the result was cut at *width*, so a long first
    line hid every line after it. A multi-line command therefore says how many
    lines it has -- the operator reads that there is more and asks for the
    whole request -- and the cut keeps both ends (``truncate_middle``), so one
    ellipsis cannot swallow a later word.
    """
    from . import repl_render as _rr

    subject = str(record.get("command") or "")
    if not subject.strip():
        subject = str(record.get("path") or "")
    if not subject.strip():
        payload = record.get("payload")
        if isinstance(payload, dict):
            subject = str(payload.get("question") or "")
    if not subject.strip():
        subject = str(record.get("preview") or "")
    subject = _rr.render_run_command(subject.strip())
    lines = subject.splitlines() or [""]
    if len(lines) > 1:
        # A visible break marker, so two commands never read as one phrase.
        whole = " \u23ce ".join(" ".join(l.split()) for l in lines)
        if len(whole) <= width:
            return whole
        # It does not fit: the first line, then HOW MANY lines there are, so
        # a later command cannot vanish behind one ellipsis.
        more = len(lines) - 1
        tail = f" (+{more} more line{'s' if more > 1 else ''})"
        room = max(10, width - len(tail))
        return _rr.truncate_middle(" ".join(lines[0].split()), room) + tail
    folded = " ".join(lines[0].split())
    if len(folded) > width:
        folded = _rr.truncate_middle(folded, width)
    return folded
'''

new = old.replace(old_fn, new_fn, 1)

diff = "".join(difflib.unified_diff(
    old.splitlines(keepends=True), new.splitlines(keepends=True),
    fromfile="a/" + TARGET, tofile="b/" + TARGET, n=3))
header = f"diff --git a/{TARGET} b/{TARGET}\n"
pathlib.Path("scratch/approval_answers.py.patch").write_text(header + diff)
print(header + diff)
