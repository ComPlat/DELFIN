"""Route a steering note to one wave member, by the full (run, member) pair.

A note is written for ONE member: "widen the tolerance", "the reviewer found
three defects", "your branch was moved". Routing it by anything less than the
pair ``(run, member)`` is how it reaches the wrong one, and the address forms
that look like a shortcut are exactly the ones that lose the run:

* a bare member id -- ``a2`` exists in every run that composes an ``a2``, so
  one address is several members;
* a presence key or a session title -- ``session_messages._inbox`` is a
  LOSSY filename (``run/a2`` and ``run_a2`` are one file, and the name is
  truncated to 80 characters), and ``session_presence`` keys one record per
  name, so two members of the same name in two runs overwrite each other's
  record;
* the newest, the only, or the "current" member -- a guess about which one
  the caller meant.

So this module resolves the pair EXACTLY and nowhere else. Everything it
cannot resolve is refused with the reason and delivered to nobody: an
unknown run, an unknown member (with the ids the run does have, so a typo is
distinguishable from an empty run), and a member that is still running --
there is no steer channel into a headless member session, and a note queued
into an inbox it never reads would be a ``sent: true`` for nothing.

Delivery is the one path a wave member already takes a note from:
``wave.resume`` builds the note into the brief of the session it starts
again, exactly as a stage does when it resumes a member with what it found.
"""

from __future__ import annotations

from . import wave

#: How long a note may be. The brief of a resumed session carries it, and a
#: note is a paragraph of steering, not a file: past this it is not a note
#: any more and the caller should write the file into the worktree.
MAX_NOTE = 4000


class NoteRefused(wave.WaveError):
    """A note whose target does not resolve. The text is the reason, and it
    names the target that failed, so a caller can tell a typo from an empty
    run from a running member."""


def _bad_control(value: str, *, allow_newline_tab: bool) -> str:
    """The first control character in ``value`` that is not allowed, or "".

    A note reaches the member's prompt and the run's log, and the target is
    part of a file path: a NUL cannot be written to either, and a CR or other
    control character can forge a line. Text may keep ``\n`` and ``\t``; a
    run id or a member id may keep neither.
    """
    for ch in value:
        if ord(ch) < 32 or ord(ch) == 127:
            if allow_newline_tab and ch in "\n\t":
                continue
            return ch
    return ""


def resolve(run: str, tid: str) -> dict:
    """The member record of ``run``/``tid``, or :class:`NoteRefused`.

    EXACT on both halves: the run must be one the waves root holds and the
    member must be one that run started. No suffix, no prefix, no case fold,
    no "closest" match -- a near miss is refused and the ids the run does
    have are named, because a note delivered to the wrong member is worse
    than one that was never sent.
    """
    run = str(run or "").strip()
    tid = str(tid or "").strip()
    if not run:
        raise NoteRefused(
            "a note needs the run it belongs to: a wave member is addressed "
            "by its full (run, member) pair, and a bare member id is one "
            "address for the same id in every run")
    if not tid:
        raise NoteRefused(
            f"a note to run {run!r} needs a member id: pass the member it is "
            "for, and `wave status` lists them")
    try:
        wave.run_dir(run)
    except wave.WaveError as exc:
        raise NoteRefused(str(exc)) from None
    if run not in wave.runs():
        raise NoteRefused(
            f"no run {run!r} under the waves root, so the note has no target "
            f"and was delivered to nobody (`wave runs` lists them)")
    agents = wave.load_state(run).get("agents")
    agents = agents if isinstance(agents, dict) else {}
    if tid not in agents:
        have = sorted(agents)
        raise NoteRefused(
            f"run {run!r} never started a member {tid!r}: the note has no "
            f"target and was delivered to nobody"
            + (f" (its members are {', '.join(have)})" if have else
               " (it has started no member yet)"))
    return dict(agents[tid] or {})


def note(run: str, tid: str, text: str, *, fresh: bool = False,
         after_stop: bool = False) -> dict:
    """Deliver ``text`` to ``run``/``tid`` and report what happened.

    ``{"run", "id", "sent", "queued"}``. ``sent`` means the note is on the
    way to THAT member: its session was started with it, or -- when the caps
    have no room -- it sits on the resume queue, which is keyed by the same
    exact ``(run, id)`` pair and launches it with this entry's text. A note
    the caps queue is therefore still addressed to one member, not left in a
    mailbox a member never reads.

    A member that is still running is refused rather than queued (see the
    module docstring), and a target that does not resolve raises
    :class:`NoteRefused` -- nothing is written anywhere in either case.

    ``wait_for_room=False``: a note is a person's or a lead's nudge, not a
    stage's obligation, so it never blocks the caller for the host's room.
    """
    raw_run = str(run or "")
    raw_tid = str(tid or "")
    raw_text = str(text or "")
    for label, value, allow in (("run id", raw_run, False),
                                ("member id", raw_tid, False),
                                ("note", raw_text, True)):
        bad = _bad_control(value, allow_newline_tab=allow)
        if bad:
            raise NoteRefused(
                f"the {label} contains the control character {bad!r}, which "
                "is refused before any target is resolved: nothing was sent")
    run = raw_run.strip()
    tid = raw_tid.strip()
    body = raw_text.strip()
    if not body:
        raise NoteRefused("a note with no text is not a note: nothing was sent")
    if len(body) > MAX_NOTE:
        raise NoteRefused(
            f"the note is {len(body)} characters; a note carries at most "
            f"{MAX_NOTE} (write the rest into the member's worktree instead)")
    record = resolve(run, tid)
    if wave.member_alive(record):
        raise NoteRefused(
            f"{run}/{tid} is running: there is no steer channel into a live "
            "member session, so the note was not queued anywhere. It reaches "
            "the member when it ends and is resumed, or stop it first with "
            "`wave stop`")
    if wave.resume_queued(run, tid):
        # The queued entry carries the note it was queued with; a second note
        # would either be dropped (the old note runs) or silently overwrite
        # the first. Say so instead of answering sent for a text that waits
        # behind the entry already there.
        raise NoteRefused(
            f"{run}/{tid} is already queued for a resume: its queued note is "
            "the one that will be delivered, so this note was not added. "
            "Wait for the queue to launch it, or withdraw it first")
    got = wave.resume(run, tid, body, fresh=fresh, after_stop=after_stop,
                      wait_for_room=False)
    got = got if isinstance(got, dict) else {}
    queued = bool(got.get("queued"))
    sent = bool(got.get("resumed")) or queued
    why = "" if sent else str(got.get("why") or "not resumed")
    # The run's own log names the delivery with the pair that was asked for,
    # from the same record the note went to: a note that landed somewhere
    # else leaves no such line, and a reader can see which member got it.
    wave.record(run, "note_sent" if sent else "note_refused", str(tid),
                sent=sent, queued=queued, why=why[:200], chars=len(body))
    if not sent:
        raise NoteRefused(
            f"{run}/{tid} could not be started for the note ({why}), so it "
            "was delivered to nobody")
    return {"run": str(run), "id": str(tid), "sent": True, "queued": queued}
