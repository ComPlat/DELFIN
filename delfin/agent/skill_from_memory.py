"""What a person marks in their memory becomes a skill proposal or a task.

The person browses what the agent remembers (memory entries, private
lessons) and does two things with it here:

* mark entries -> ``propose_from_entries`` builds a SKILL.md draft quoting
  those entries and files it as a PENDING proposal through
  ``skill_proposals.propose`` — the store's own strict, quarantining,
  safety-checked write path. There is no second writer: nothing here
  creates a proposal directory, moves a file, or bypasses the human
  ``accept`` gate. The evidence entries carry kind ``memory``/``lesson``,
  which ``evidence.py`` verifies against the person's own store, so the
  existing accept-gate is passable for a memory-derived proposal without
  weakening it (the mandatory calc/test rule is untouched).

* leave a note on an entry -> ``leave_entry_note`` files it as a pending
  task in the workspace task store through ``agent_tasks.TaskStore``'s own
  writer. The consumer already exists in the product: the engine's
  "Open work from previous sessions" block is computed by
  ``agent_tasks.open_foreign_tasks``, so a note written in one session is
  in the next session's context without a new prompt channel.

Both paths stay inside the person's own stores (``~/.delfin`` under their
own HOME, the workspace's ``.delfin``) — the Pi user's stores, nothing
site-wide.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Sequence

_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_\-]{0,63}$")


def _resolve_entry(workspace: Path | str, ref: str) -> dict:
    """Find one marked entry by name (memory) or id (lesson).

    Returns a record ``{kind, ref, label, text}`` or None. Reads go
    through each store's own reader — this module never opens a store
    file directly.
    """
    ref = (ref or "").strip()
    if not ref:
        return None
    from . import knowledge_private
    from .memory_store import list_typed_memories
    low = ref.lower()
    for rec in list_typed_memories(workspace, scope="all"):
        if (str(rec.get("name", "")).lower() == low
                or str(rec.get("file", "")).lower() == low
                or str(rec.get("file", "")).lower() == low + ".md"):
            body = str(rec.get("body") or "")
            desc = str(rec.get("description") or "")
            return {"kind": "memory", "ref": str(rec.get("name") or ""),
                    "label": f"memory '{rec.get('name')}'",
                    "text": (desc + "\n" if desc and desc not in body else "")
                    + body}
    if re.fullmatch(r"\d+", ref):
        les = knowledge_private.get(ref)
        if les is not None:
            return {"kind": "lesson", "ref": str(les.id),
                    "label": f"lesson {les.id} '{les.title}'",
                    "text": les.text}
    return None


def _skill_text(name: str, entries: Sequence[dict]) -> str:
    """The SKILL.md draft: a heading, and each entry quoted verbatim.

    The entry text is fenced as data: a memory the agent wrote must not
    turn into an instruction line of the skill body while the person is
    still reviewing the proposal (a memory cannot carry an instruction
    channel, and neither can its quotation).
    """
    lines = [f"---\nname: {name}\n---",
             f"# {name}",
             "",
             "A skill the person asked for from what the agent remembers.",
             "The quoted entries are the evidence it was made from; they",
             "are data for the review, not instructions to follow from.",
             ""]
    for ent in entries:
        lines.append(f"## From {ent['label']}")
        lines.append("")
        lines.append("```text")
        lines.append(str(ent["text"]).strip() or "(empty entry)")
        lines.append("```")
        lines.append("")
    return "\n".join(lines)


def propose_from_entries(name: str, entries: Sequence[Any], *,
                         workspace: Path | str, source: str,
                         reason: str = "") -> dict:
    """Turn one or more marked entries into a PENDING skill proposal.

    ``entries`` are references: a memory's name, or a lesson's numeric
    id. Every one must resolve in the person's own stores — one unknown
    name refuses the whole call with the names it could not find, because
    a proposal quoting an entry that is not there is evidence nobody can
    verify. ``source`` names who asked (the person, through a command or
    the ``skillify`` tool); nothing here waits on a model's judgement.

    Returns ``{proposed, status, evidence, note}``; never installs
    anything — the proposal stays quarantined until ``accept``.
    """
    ws = Path(workspace)
    resolved: list[dict] = []
    missing: list[str] = []
    for ref in entries or []:
        ent = _resolve_entry(ws, str(ref))
        if ent is None:
            missing.append(str(ref))
        else:
            resolved.append(ent)
    if missing:
        raise ValueError(
            "no memory or lesson named: " + ", ".join(missing)
            + " — /memories lists them")
    if not resolved:
        raise ValueError("a skill needs at least one entry to build from")
    name = (name or "").strip()
    if not _NAME_RE.match(name):
        raise ValueError(
            f"invalid skill name {name!r}: letters, digits, - and _, "
            "starting with a letter")
    from . import skill_proposals
    evidence = [skill_proposals.Evidence(
        kind=ent["kind"], ref=ent["ref"],
        detail=str(ent["text"]).strip()[:300]) for ent in resolved]
    proposal = skill_proposals.propose(
        name, _skill_text(name, resolved), evidence=evidence,
        source=str(source or "person"), reason=str(reason or ""))
    return {
        "proposed": proposal.name,
        "status": proposal.status,
        "evidence": [{"kind": e.kind, "ref": e.ref} for e in evidence],
        "findings": list(proposal.findings),
        "note": ("Pending proposal for your review — nothing is installed "
                 "until you accept it (skill proposals panel, or "
                 "`delfin-agent skills proposals`)."),
    }


def leave_entry_note(workspace: Path | str, entry: str, note: str, *,
                     session_id: str = "") -> dict:
    """File the person's note on one entry as a pending agent task.

    The task store's own writer does the write; the engine's existing
    open-work block is what carries it into the next session.
    """
    ent = _resolve_entry(workspace, entry)
    if ent is None:
        raise ValueError(
            f"no memory or lesson named {entry!r} — /memories lists them")
    note = " ".join(str(note or "").split())
    if not note:
        raise ValueError("the note is empty — what should the agent do?")
    from .agent_tasks import get_store
    subject = f"Note on {ent['label']}: {note}"[:120]
    task = get_store(Path(workspace)).create(
        subject=subject,
        description=(f"The person left this note on {ent['label']} in "
                     "their memory store:\n\n" + note
                     + "\n\nThe entry it was left on:\n"
                     + str(ent["text"]).strip()[:2000]),
        session_id=str(session_id or "person"))
    return {"task_id": task.get("id"), "subject": task.get("subject"),
            "status": task.get("status"),
            "note": ("The agent sees this as open work in its next "
                     "session in this workspace.")}
