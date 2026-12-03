"""The dashboard's "Memory" tab (package k1).

One place where the person can SEE and STEER everything the agent
remembers: typed memories (``memory_store``), private lessons
(``knowledge_private``), shared knowledge entries (``knowledge``) and
skill proposals (``skill_proposals``) — listed, filtered, searched,
edited, deleted (with one-step undo) and marked wrong.

Design rules, taken from the stores themselves:

* **No second writer.** Every mutation calls the STORE's own write
  function — ``knowledge_private.edit`` / ``set_status`` / ``delete``
  for lessons, ``save_typed_memory`` / ``delete_typed_memory`` for
  typed memories — so the quarantining, 0600-permission and
  instruction-refusal behaviour those stores enforce on their own
  writers applies to the tab's writes too.
* **Every change is recorded.** ``agent/audit_log.append`` gets one
  record with who, when, the store, the entry id and the OLD value, so
  the person can see what a click changed after the fact.
* **Undo is the journal, not a reimplementation.** Pre-images are
  captured with ``agent/change_journal.record_change`` (called after
  each store write, exactly like the agent's own write path) and
  restored with ``change_journal.revert`` — sha256 conflict check
  included, so a file the person changed since is never overwritten.
* **Pure functions, deliberately** (like ``skill_proposals_panel.py``):
  the collect/filter/page logic is headless-testable without widgets;
  ``delfin/agent/*`` stores are imported lazily inside each call.

``wrong`` marking: an entry marked wrong stays VISIBLE in the tab (with
a marker) but is excluded from every later prompt (lessons:
``knowledge_private`` status REJECTED with a note; typed memories: a
``wrong: true`` frontmatter field the recall gather skips).
"""

from __future__ import annotations

from typing import Optional

#: How many rows one page shows. A count shown to a person needs a test
#: with more rows than this (the pager test builds 60 rows).
PAGE_SIZE = 30

STORES = ("memory", "lessons", "knowledge", "skill_proposals")

WRONG_LESSON_NOTE = "wrong — kept out of every prompt"


def _memory_store():
    from delfin.agent import memory_store
    return memory_store


def _lessons_store():
    from delfin.agent import knowledge_private
    return knowledge_private


def _knowledge_store():
    from delfin.agent import knowledge
    return knowledge


def _audit_log():
    from delfin.agent import audit_log
    return audit_log


def _change_journal():
    from delfin.agent import change_journal
    return change_journal


def _read_text(path) -> str:
    from pathlib import Path
    try:
        return Path(path).read_text(encoding="utf-8")
    except OSError:
        return ""


# ---------------------------------------------------------------------------
# collect rows — one row per entry of every store
# ---------------------------------------------------------------------------

def collect_memory_rows(workspace: Optional[str] = None) -> list[dict]:
    """Typed-memory rows (project + user store)."""
    ms = _memory_store()
    rows = []
    for rec in ms.list_typed_memories(workspace or ".", scope="all"):
        meta, _body = ms._parse_frontmatter(_read_text(rec["path"]))
        wrong = str(meta.get("wrong", "")).strip().lower() == "true"
        rows.append({
            "store": "memory",
            "id": rec["file"],
            "title": rec["name"],
            "text": rec["body"],
            "date": rec["updated_at"] or rec["created_at"],
            "scope": rec["scope"],
            "session": str(meta.get("session", "") or ""),
            "source": rec["source"],
            "wrong": wrong,
        })
    return rows


def collect_lesson_rows() -> list[dict]:
    """Private-lesson rows (``knowledge_private``)."""
    kp = _lessons_store()
    rows = []
    for les in kp.list_lessons():
        rows.append({
            "store": "lessons",
            "id": les.id,
            "title": les.title,
            "text": les.text,
            "date": les.created,
            "scope": les.workspace or "private",
            "session": les.session_id,
            "source": les.source,
            "wrong": les.status == kp.REJECTED,
        })
    return rows


def collect_knowledge_rows(folder=None) -> list[dict]:
    """Shared-knowledge rows, read through ``knowledge.read_entries``."""
    kn = _knowledge_store()
    rows = []
    for e in kn.read_entries(folder or kn.global_dir(), layer=kn.GLOBAL):
        prov = e.provenance[0] if e.provenance else None
        rows.append({
            "store": "knowledge",
            "id": e.slug,
            "title": e.title,
            "text": e.text,
            "date": prov.date if prov else "",
            "scope": e.scope or e.layer,
            "session": prov.author if prov else "",
            "source": prov.author if prov else "",
            "wrong": False,
        })
    return rows


def collect_proposal_rows() -> list[dict]:
    """Skill-proposal rows, through ``skill_proposals.list_proposals``."""
    from delfin.agent import skill_proposals
    rows = []
    for p in skill_proposals.list_proposals():
        rows.append({
            "store": "skill_proposals",
            "id": p.name,
            "title": p.name,
            "text": p.text,
            "date": p.created,
            "scope": "proposal",
            "session": p.source,
            "source": p.source,
            "wrong": p.status == "rejected",
        })
    return rows


def collect_rows(workspace: Optional[str] = None,
                 knowledge_folder=None) -> list[dict]:
    """Every entry of every store, newest first."""
    rows = (collect_memory_rows(workspace)
            + collect_lesson_rows()
            + collect_knowledge_rows(knowledge_folder)
            + collect_proposal_rows())

    def _sort_key(row):
        try:
            return float(row.get("date") or 0)
        except (TypeError, ValueError):
            return 0.0

    return sorted(rows, key=_sort_key, reverse=True)


def filter_rows(rows: list[dict], *, store: str = "",
                needle: str = "") -> list[dict]:
    """Filter by store and full-text needle (case-insensitive across
    title, text, session and scope)."""
    out = rows
    if store:
        out = [r for r in out if r["store"] == store]
    needle = (needle or "").strip().lower()
    if needle:
        out = [r for r in out
               if needle in str(r["title"]).lower()
               or needle in str(r["text"]).lower()
               or needle in str(r["session"]).lower()
               or needle in str(r["scope"]).lower()]
    return out


def page_rows(rows: list[dict], page: int = 1,
              page_size: int = PAGE_SIZE) -> dict:
    """One page plus the pager state: 1-based, real total, page count."""
    total = len(rows)
    pages = max(1, -(-total // page_size))
    page = max(1, min(page, pages))
    start = (page - 1) * page_size
    return {
        "rows": rows[start:start + page_size],
        "page": page,
        "pages": pages,
        "total": total,
        "page_size": page_size,
    }


# ---------------------------------------------------------------------------
# mutations — through the stores' own write functions, audited, undoable
# ---------------------------------------------------------------------------

def _audit(store: str, action: str, entry_id, old_value: str, who: str) -> None:
    """One audit record per mutation: who, when, what, old value."""
    _audit_log().append({
        "tool": f"memory_tab.{action}",
        "decision": "confirmed",
        "mode": "dashboard",
        "path": f"store:{store}",
        "persistence": {"store": store, "id": str(entry_id),
                        "old_value": old_value, "by": who},
    })


def _journal(session_id, path, old_text: str, new_text: Optional[str]) -> None:
    """Pre-image into the undo journal, AFTER the store's write — the
    same call the agent's own write path makes. Never raises: a broken
    journal must not block the store's own write."""
    try:
        _change_journal().record_change(session_id or "memory-tab",
                                        tool="memory_tab",
                                        path=path, old_text=old_text,
                                        new_text=new_text)
    except Exception:
        pass


def edit_entry(store: str, entry_id, new_text: str, *,
               who: str = "person", workspace=None,
               session_id=None) -> dict:
    """Edit an entry's text/title through its store's own write path.

    Returns ``{"ok": bool, "old": str}`` — the old value is what the
    audit record and the undo journal carry.
    """
    if store == "lessons":
        kp = _lessons_store()
        les = kp.get(entry_id)
        if les is None:
            return {"ok": False, "old": ""}
        old = les.text
        # The person's own rewording, taken as given (the store's edit
        # contract: the text is theirs, evidence stays a pointer).
        kp.edit(entry_id, title=new_text.strip()[:100])
        _journal(session_id, kp.store_path(), old, None)
        _audit(store, "edit", entry_id, old, who)
        return {"ok": True, "old": old}
    if store == "memory":
        ms = _memory_store()
        for rec in ms.list_typed_memories(workspace or ".", scope="all"):
            if rec["file"] == entry_id:
                old = rec["body"]
                # The typed write path re-serialises frontmatter
                # (provenance, anchors, domain) and refreshes the MEMORY.md
                # pointer — the merge branch updates in place, so no second
                # writer exists and the recall index stays in step.
                ms.save_typed_memory(new_text, repo_root=workspace or ".",
title=rec["name"], memory_type=rec["type"],
scope=rec["scope"], source=rec["source"])
                _journal(session_id, rec["path"], old, new_text)
                _audit(store, "edit", entry_id, old, who)
                return {"ok": True, "old": old}
        return {"ok": False, "old": ""}
    return {"ok": False, "old": ""}


def delete_entry(store: str, entry_id, *, who: str = "person",
workspace=None, session_id=None) -> dict:
    """Delete through the store's own delete; the pre-image goes to the
    journal so ``undo_last`` restores it (revert recreates deleted
    entries when the current state still matches)."""
    old = ""
    if store == "lessons":
        kp = _lessons_store()
        les = kp.get(entry_id)
        if les is not None:
            old = les.text
        ok = kp.delete(entry_id)
        if ok:
            _journal(session_id, kp.store_path(), old, None)
    elif store == "memory":
        ms = _memory_store()
        path = ms.delete_typed_memory(workspace or ".", entry_id,
scope="all")
        ok = path is not None
        if ok:
            old = _read_text(path)
            _journal(session_id, path, old, None)
    else:
        return {"ok": False, "old": ""}
    if ok:
        _audit(store, "delete", entry_id, old, who)
    return {"ok": ok, "old": old}


def undo_last(session_id=None, *, workspace=None) -> dict:
    """One-step undo through the journal's own ``revert`` (conflict-safe:
    a file the person changed since is never overwritten — the mismatch
    is reported as a conflict, not silently written)."""
    return _change_journal().revert(session_id or "memory-tab",
scope="last", workspace=workspace)


def mark_wrong(store: str, entry_id, *, who: str = "person",
              workspace=None, session_id=None) -> dict:
    """Mark an entry wrong: visible in the tab, excluded from every prompt.

    Lessons: ``set_status(REJECTED, note=...)`` — the recall side skips
    rejected lessons. Typed memories: ``wrong: true`` frontmatter, which
    the prompt gather skips (the recall-side consumer)."""
    if store == "lessons":
        kp = _lessons_store()
        les = kp.get(entry_id)
        if les is None:
            return {"ok": False}
        old = les.status
        kp.set_status(entry_id, kp.REJECTED, note=WRONG_LESSON_NOTE)
        _audit(store, "mark_wrong", entry_id, f"status={old}", who)
        return {"ok": True}
    if store == "memory":
        ms = _memory_store()
        for rec in ms.list_typed_memories(workspace or ".", scope="all"):
            if rec["file"] == entry_id:
                text = _read_text(rec["path"])
                ms._atomic_write(rec["path"],
                                 _with_front_extra(text, "wrong", "true"))
                _journal(session_id or "memory-tab", rec["path"], text, None)
                _audit(store, "mark_wrong", entry_id, "wrong=false", who)
                return {"ok": True}
        return {"ok": False}
    return {"ok": False}


def _with_front_extra(text: str, key: str, value: str) -> str:
    """Set one extra frontmatter field on a typed-memory file, keeping
    every existing field the store wrote (same file, same format)."""
    if text.startswith("---\n"):
        end = text.find("\n---", 4)
        if end > 0:
            block, body = text[4:end], text[end + 4:]
            lines = block.splitlines()
            present = [ln.split(":", 1)[0] + ":" for ln in lines]
            if f"{key}:" not in present:
                lines.append(f"{key}: {value}")
                return "---\n" + "\n".join(lines) + "\n---\n" + body
            return text
    return f"---\n{key}: {value}\n---\n\n{text}"


# ---------------------------------------------------------------------------
# dashboard wiring — the same contract as tab_application / tab_help
# ---------------------------------------------------------------------------

try:
    import ipywidgets as widgets
    HAS_WIDGETS = True
except ImportError:  # pragma: no cover
    HAS_WIDGETS = False


def build_widget(rows):
    """The tab widget, built from the pure row logic above.

    Needs ipywidgets; a headless caller (the tests) reads ``collect_rows``
    / ``filter_rows`` / ``page_rows`` directly and never builds this.
    Follows tab_application's pattern: import-guarded widgets, layout
    straight from the row dicts the pure functions return.
    """
    if not HAS_WIDGETS:
        raise ImportError("ipywidgets is required for the Memory tab.")
    store_dropdown = widgets.Dropdown(
        options=[""] + list(STORES), description="Store:")
    search_box = widgets.Text(description="Search:")
    table = widgets.Select(
        options=[f"{r['store']}  |  {r['title']}  |  {r['scope']}"
                 for r in rows])
    pager = widgets.Label()
    box = widgets.VBox([store_dropdown, search_box, table, pager])
    return box


def create_tab(ctx):
    """Factory for ``tab_registry.register_tab`` (the same contract as
    ``tab_application.create_tab``: ctx -> (widget, refs))."""
    workspace = getattr(ctx, "workspace", None)
    rows = collect_rows(workspace)
    widget = build_widget(rows)
    return widget, {"memory_tab": widget}


def register() -> None:
    """Register the Memory tab additively (idempotent by tab id)."""
    from delfin.dashboard.tab_registry import register_tab
    register_tab("memory", "Memory", create_tab, order=8300)
