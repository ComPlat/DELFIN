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

import json
from pathlib import Path
from typing import Optional

#: How many rows one page shows. A count shown to a person needs a test
#: with more rows than this (the pager test builds 60 rows).
PAGE_SIZE = 30

STORES = ("memory", "lessons", "knowledge", "skill_proposals")

WRONG_LESSON_NOTE = "wrong — kept out of every prompt"

#: Where the person's own knowledge verdicts live — ONE definition, in the
#: store that reads them. Per person, under the home resolved at CALL time:
#: a path computed at import time keeps pointing at the home the process
#: started with. The shared pack is public content tracked in git; one
#: person's click must not rewrite it, so the verdict lands there instead.
def _wrong_verdicts_path():
    from delfin.agent.knowledge import wrong_verdicts_path
    return wrong_verdicts_path()


def _atomic_write_json(path: Path, data: dict) -> None:
    """The store's own atomic JSON write (bash_jobs' — the codebase's
    established crash-safe pattern, reused rather than redefined)."""
    from delfin.agent.bash_jobs import _atomic_write_json as _write
    _write(path, data)


def _now_iso() -> str:
    import datetime as _dt
    return _dt.datetime.now().isoformat()


def _record_person_verdict(slug: str, layer: str) -> None:
    """Record the person's verdict for a GLOBAL knowledge entry under
    ``~/.delfin`` — the pack itself is never written. Called by
    ``mark_wrong`` when the entry lives in the installed shared layer;
    per-person, so nobody else's install and nobody else's checkout sees
    this click."""
    try:
        path = _wrong_verdicts_path()
        data = {}
        if path.exists():
            try:
                loaded = json.loads(
                    path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    data = loaded
            except (OSError, ValueError):
                data = {}
        data[str(slug)] = {"wrong": True, "layer": str(layer),
                           "recorded_at": _now_iso()}
        path.parent.mkdir(parents=True, exist_ok=True)
        _atomic_write_json(path, data)
    except OSError:
        pass


def _insert_wrong_line(raw: str) -> str:
    """Insert ``wrong: true`` into the RAW entry text (frontmatter kept
    byte-for-byte, unknown keys and the tail beyond any read limit kept).
    The rewrite-from-parse path loses both; this inserts one line."""
    text = raw if raw.endswith("\n") else raw + "\n"
    if text.startswith("---\n"):
        end = text.find("\n---", 4)
        if end > 0:
            return (text[:end] + "\nwrong: true" + text[end:])
    return "---\nwrong: true\n---\n" + text


def _remove_wrong_line(raw: str) -> str:
    """Remove the ``wrong: true`` line the verdict insert added (unmark)."""
    lines = raw.splitlines()
    return "\n".join(l for l in lines if l.strip() != "wrong: true") + "\n"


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


def collect_knowledge_rows(folder=None, layer=None) -> list[dict]:
    """Shared-knowledge rows, read through ``knowledge.read_entries``."""
    kn = _knowledge_store()
    rows = []
    for e in kn.read_entries(folder or kn.global_dir(),
                             layer=layer or kn.GLOBAL):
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
            # The person's verdict, read from the entry itself: the store
            # keeps a wrong entry in ``read_entries`` (this listing) while
            # ``candidate_entries`` — the one list both prompt blocks are
            # built from — withholds it.
            "wrong": e.wrong,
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
    """Every entry of every store the person's agent writes, newest first.

    Knowledge is listed from BOTH layers the person's stores own: the
    shared pack (read-only rows — git-tracked public content) and the
    workspace's own ``.delfin/knowledge`` project layer, which is the
    layer their edits land in.
    """
    kn = _knowledge_store()
    rows = (collect_memory_rows(workspace)
            + collect_lesson_rows()
            + collect_knowledge_rows(knowledge_folder)
            + collect_proposal_rows())
    if workspace:
        rows += collect_knowledge_rows(kn.project_dir(workspace),
                                       layer=kn.PROJECT)

    def _sort_key(row):
        date = row.get("date")
        try:
            return float(date or 0)
        except (TypeError, ValueError):
            pass
        # Knowledge provenance dates are ISO strings ("2026-12-01") and
        # proposal dates are ISO datetimes, while memory/lesson dates are
        # epoch floats — "newest first" must order all of them, so an ISO
        # string is mapped back onto its epoch.
        try:
            import datetime as _dt
            return _dt.datetime.fromisoformat(str(date)).timestamp()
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
        # The pre-image is the WHOLE store file, not one lesson's text:
        # undo of this edit must restore lessons.json as it was, and a
        # journal holding only the edited lesson's text would leave undo
        # writing that text over the whole store — the lenient read then
        # returns nothing and the next propose starts from an empty store
        # (every other lesson lost). Same shape as delete_entry below.
        pre_store = _read_text(kp.store_path())
        # The person's own rewording, taken as given (the store's edit
        # contract: the text is theirs, evidence stays a pointer) — split
        # into the lesson's fields, because the edited text is the whole
        # "Situation/Lesson/Why" wording, not a title. The store's own
        # edit also lifts a REJECTED status back to PRIVATE: rewording a
        # wrong-marked lesson is how the person retracts it.
        situation, lesson, why = kp._split(new_text)
        kp.edit(entry_id, situation=situation, lesson=lesson, why=why)
        _journal(session_id, kp.store_path(), pre_store,
                 _read_text(kp.store_path()))
        _audit(store, "edit", entry_id, old, who)
        return {"ok": True, "old": old}
    if store == "memory":
        ms = _memory_store()
        for rec in ms.list_typed_memories(workspace or ".", scope="all"):
            if rec["file"] == entry_id:
                if rec.get("wrong"):
                    # A wrong-marked memory is withheld from prompts; a
                    # rewording could quietly bring the flagged claim back
                    # into one. The person clears the verdict first.
                    return {"ok": False, "old": "",
                            "reason": "marked wrong — clear the verdict first"}
                old = rec["body"]
                # The pre-image is the raw FILE text (frontmatter included)
                # read BEFORE the edit: undo must restore name, type,
                # created_at, source, anchors, wrong and the MEMORY.md
                # hook — a bare body written over the composed file strips
                # every field and the recall pointer with it.
                pre_text = _read_text(rec["path"])
                # The store's own in-place edit (never dedup, never a
                # second file): the entry keeps its name, created_at and
                # source while body, description and index hook follow the
                # person's new wording.
                try:
                    updated = ms.edit_typed_memory(
                        workspace or ".", entry_id, new_text,
                        scope=rec["scope"], source=rec["source"])
                except ms.MemoryRefused as exc:
                    return {"ok": False, "old": "",
                            "reason": f"store refused: {exc}"}
                if updated is None:
                    return {"ok": False, "old": ""}
                _journal(session_id, rec["path"], pre_text,
                         _read_text(rec["path"]))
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
        pre_store = _read_text(kp.store_path())
        ok = kp.delete(entry_id)
        if ok:
            # Pre/post of the JSON store file itself, so the journal's
            # sha256 guard describes the state revert must find.
            _journal(session_id, kp.store_path(), pre_store,
                     _read_text(kp.store_path()))
    elif store == "memory":
        ms = _memory_store()
        # Read the pre-image BEFORE the store deletes the file: a
        # deletion's post state is the file's absence, so the journal
        # must hold the bytes while they still exist. record_deletion's
        # revert then recreates the file (it verifies absence first).
        pre_bytes = b""
        for rec in ms.list_typed_memories(workspace or ".", scope="all"):
            if rec["file"] == entry_id:
                try:
                    pre_bytes = open(rec["path"], "rb").read()
                except OSError:
                    pre_bytes = b""
                break
        path = ms.delete_typed_memory(workspace or ".", entry_id,
                                      scope="all")
        ok = path is not None
        if ok:
            old = pre_bytes.decode("utf-8", "replace")
            try:
                _change_journal().record_deletion(
                    session_id or "memory-tab", tool="memory_tab",
                    path=path, pre_bytes=pre_bytes)
            except Exception:
                pass
    else:
        return {"ok": False, "old": ""}
    if ok:
        _audit(store, "delete", entry_id, old, who)
    return {"ok": ok, "old": old}


def undo_last(session_id=None, *, workspace=None) -> dict:
    """One-step undo through the journal's own ``revert`` (conflict-safe:
    a file the person changed since is never overwritten — the mismatch
    is reported as a conflict, not silently written).

    ``workspace`` is accepted for the caller-uniform signature but NOT
    passed to revert's workspace filter: every memory-tab path lives in
    ``~/.delfin``, which that filter would report as "outside workspace"
    and refuse to restore. Conflict safety here is the journal's sha256
    guard, which holds regardless.
    """
    result = _change_journal().revert(session_id or "memory-tab",
                                      scope="last")
    _restore_memory_index_line(result)
    return result


def _restore_memory_index_line(revert_result: dict) -> None:
    """After a restored memory FILE, put its MEMORY.md pointer back.

    The store's delete removes both the file and the index line; the
    journal restores the file (its bytes were the deleted object), and
    this restores the pointer the recall index reads — through the
    store's own ``_update_memory_index``, so the format is the store's.
    Without it an undone memory would sit in the store invisible to the
    recall gather, which lists through MEMORY.md.
    """
    ms = _memory_store()
    for path_str in revert_result.get("reverted", []):
        p = Path(path_str)
        if p.parent.name != "memory" or p.name == "MEMORY.md":
            continue
        index = p.parent / "MEMORY.md"
        try:
            if p.name in index.read_text(encoding="utf-8"):
                continue   # undo of an EDIT: the pointer never left
            meta, body = ms._parse_frontmatter(
                p.read_text(encoding="utf-8"))
        except OSError:
            continue
        mtype = (meta.get("type") or ms._type_from_filename(p.name)
                 or "project")
        ms._update_memory_index(
            p.parent, memory_type=mtype,
            title=meta.get("name") or p.stem,
            filename=p.name,
            hook=(meta.get("description") or body.strip()[:100]).strip())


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
        # Journaled like the edit above, so "Undo last" reverts THIS
        # verdict and not some unrelated earlier entry.
        pre_store = _read_text(kp.store_path())
        kp.set_status(entry_id, kp.REJECTED, note=WRONG_LESSON_NOTE)
        _journal(session_id, kp.store_path(), pre_store,
                 _read_text(kp.store_path()))
        _audit(store, "mark_wrong", entry_id, f"status={old}", who)
        return {"ok": True}
    if store == "memory":
        # The store's own frontmatter rewrite: it keeps every other
        # field through parse/compose/atomic-write and refreshes
        # updated_at — the tab does not serialise memory files itself.
        ms = _memory_store()
        old_text = ""
        target_path = ""
        rec_scope = "all"
        for rec in ms.list_typed_memories(workspace or ".", scope="all"):
            if rec["file"] == entry_id:
                target_path = rec["path"]
                old_text = _read_text(target_path)
                rec_scope = rec["scope"]
                break
        else:
            # No row in any scope: answering here keeps the store from
            # being asked with a scope nothing bound. Before this, the
            # miss fell through to ``scope=rec_scope`` and raised
            # UnboundLocalError instead of the {"ok": False} the tab's
            # caller reads.
            return {"ok": False}
        rec = ms.set_memory_wrong(workspace or ".", entry_id,
                                wrong=True, scope=rec_scope)
        if rec is None:
            return {"ok": False}
        new_text = _read_text(target_path) if target_path else ""
        if new_text and new_text != old_text:
            _journal(session_id, target_path, old_text, new_text)
        _audit(store, "mark_wrong", entry_id, "wrong=true", who)
        return {"ok": True}
    if store == "knowledge":
        # The shared pack (GLOBAL — the installed
        # delfin/agent/pack/knowledge folder) is public content tracked
        # in git: one person's click must never rewrite it. On a shared
        # install that would hide the entry for every person and dirty
        # the checkout, so the GLOBAL layer is refused and the verdict
        # is recorded per person under ~/.delfin instead. The person's
        # own project layer (workspace/.delfin/knowledge) is where
        # their writes belong.
        kn = _knowledge_store()
        if workspace:
            folders = [(kn.project_dir(workspace), kn.PROJECT)]
        else:
            folders = []
        for folder, layer in folders:
            for e in kn.read_entries(folder, layer=layer):
                if e.slug != entry_id or e.wrong:
                    continue
                # The RAW text is the pre-image and the post-image:
                # read_entries caps its read at 16,000 chars and
                # render_entry drops unknown keys, so rewriting from
                # the parse loses the tail of a large entry and any
                # frontmatter key it does not model (a 30 kB entry
                # lost its tail and its license: key that way, and
                # undo could not restore them). Instead: read the
                # file whole, insert the one wrong line, write
                # atomically, journal the raw bytes both sides.
                entry_path = Path(e.path) if e.path else folder / f"{e.slug}.md"
                try:
                    raw_pre = entry_path.read_text(encoding="utf-8")
                except OSError:
                    return {"ok": False}
                raw_post = _insert_wrong_line(raw_pre)
                from delfin.agent.memory_store import _atomic_write
                _atomic_write(entry_path, raw_post)
                _journal(session_id, entry_path, raw_pre, raw_post)
                _audit(store, "mark_wrong", entry_id, "wrong: true", who)
                return {"ok": True}
        # Not in the person's own layer: a shared-pack entry? Refuse the
        # write and record the verdict per person — the pack itself is
        # never touched.
        for e in kn.read_entries(kn.global_dir(), layer=kn.GLOBAL):
            if e.slug == entry_id:
                _record_person_verdict(entry_id, kn.GLOBAL)
                _audit(store, "mark_wrong", entry_id,
                       "wrong (per-person verdict; shared pack untouched)",
                       who)
                return {"ok": False,
                        "reason": "the shared pack is not writable — "
                                  "your verdict is recorded for you"}
        return {"ok": False}
    return {"ok": False}


# ---------------------------------------------------------------------------
# dashboard wiring — the same contract as tab_application / tab_help
# ---------------------------------------------------------------------------

try:
    import ipywidgets as widgets
    HAS_WIDGETS = True
except ImportError:  # pragma: no cover
    HAS_WIDGETS = False


def _row_label(row: dict) -> str:
    mark = "  [wrong]" if row.get("wrong") else ""
    return f"{row['store']}  |  {row['title']}  |  {row['scope']}{mark}"


def build_widget(rows, *, workspace=None):
    """The tab widget, built from the pure row logic above.

    Needs ipywidgets; a headless caller (the tests) reads ``collect_rows``
    / ``filter_rows`` / ``page_rows`` directly and drives the buttons
    through ``.click()`` like the other dashboard tests do. The buttons
    are the product callers of ``edit_entry`` / ``delete_entry`` /
    ``mark_wrong`` / ``undo_last`` — every click goes through the stores'
    own write paths, then re-lists from the store so what the person sees
    is the store's state, never the widget's.
    """
    if not HAS_WIDGETS:
        raise ImportError("ipywidgets is required for the Memory tab.")

    state = {"rows": list(rows), "page": 1, "all": list(rows)}

    store_dropdown = widgets.Dropdown(
        options=[""] + list(STORES), description="Store:")
    search_box = widgets.Text(description="Search:")
    table = widgets.Select(options=[_row_label(r) for r in rows], rows=12)
    detail = widgets.Textarea(description="Text:", rows=4,
                              layout=widgets.Layout(width="95%"))
    pager = widgets.Label()
    status = widgets.Label()
    prev_btn = widgets.Button(description="<",
                              layout=widgets.Layout(width="50px"))
    next_btn = widgets.Button(description=">",
                              layout=widgets.Layout(width="50px"))
    edit_btn = widgets.Button(description="Edit", button_style="primary")
    delete_btn = widgets.Button(description="Delete", button_style="danger")
    wrong_btn = widgets.Button(description="Mark wrong")
    undo_btn = widgets.Button(description="Undo last")

    def _selected():
        if table.index is None or not state["rows"]:
            return None
        idx = (state["page"] - 1) * PAGE_SIZE + table.index
        if idx >= len(state["rows"]):
            return None
        return state["rows"][idx]

    def _render():
        shown = page_rows(state["rows"], state["page"])
        state["page"] = shown["page"]
        table.options = [_row_label(r) for r in shown["rows"]]
        pager.value = (f"page {shown['page']} of {shown['pages']} "
                       f"({shown['total']} entries)")
        row = _selected()
        detail.value = row["text"] if row else ""

    def _refilter(*_):
        state["rows"] = filter_rows(state["all"],
                                    store=store_dropdown.value,
                                    needle=search_box.value)
        state["page"] = 1
        _render()

    def _reload_after(fn, *args):
        res = fn(*args, workspace=workspace)
        status.value = ("done" if res.get("ok")
                        else str(res.get("reason", "not found")))
        state["all"] = collect_rows(workspace)
        _refilter()

    def _on_edit(_b):
        row = _selected()
        if row and detail.value:
            _reload_after(edit_entry, row["store"], row["id"], detail.value)

    def _on_delete(_b):
        row = _selected()
        if row:
            _reload_after(delete_entry, row["store"], row["id"])

    def _on_wrong(_b):
        row = _selected()
        if row:
            _reload_after(mark_wrong, row["store"], row["id"])

    def _on_undo(_b):
        _reload_after(undo_last)

    def _on_page(step):
        def _handler(_b):
            state["page"] = max(1, state["page"] + step)
            _render()
        return _handler

    def _on_select(change):
        row = _selected()
        detail.value = row["text"] if row else ""

    prev_btn.on_click(_on_page(-1))
    next_btn.on_click(_on_page(+1))
    edit_btn.on_click(_on_edit)
    delete_btn.on_click(_on_delete)
    wrong_btn.on_click(_on_wrong)
    undo_btn.on_click(_on_undo)
    store_dropdown.observe(_refilter, names="value")
    search_box.observe(_refilter, names="value")
    table.observe(_on_select, names="index")
    _render()

    box = widgets.VBox([
        widgets.HBox([store_dropdown, search_box]),
        table,
        detail,
        widgets.HBox([prev_btn, next_btn, pager]),
        widgets.HBox([edit_btn, delete_btn, wrong_btn, undo_btn]),
        status,
    ])
    # Named handles for headless driving (tests), the pattern the submit
    # editor's refs use: refs["wrong"].click() exercises the real handler.
    refs = {
        "store_dropdown": store_dropdown, "search_box": search_box,
        "table": table, "detail": detail, "pager": pager,
        "status": status, "prev": prev_btn, "next": next_btn,
        "edit": edit_btn, "delete": delete_btn, "wrong": wrong_btn,
        "undo": undo_btn,
    }
    box.refs = refs
    return box


def create_tab(ctx):
    """Factory for ``tab_registry.register_tab`` (the same contract as
    ``tab_application.create_tab``: ctx -> (widget, refs))."""
    workspace = getattr(ctx, "workspace", None)
    rows = collect_rows(workspace)
    widget = build_widget(rows, workspace=workspace)
    return widget, {"memory_tab": widget, **getattr(widget, "refs", {})}


def register() -> None:
    """Register the Memory tab additively (idempotent by tab id)."""
    from delfin.dashboard.tab_registry import register_tab
    register_tab("memory", "Memory", create_tab, order=8300)


# Self-registration, the same pattern as tab_application / tab_help: the
# dashboard's startup discovery (tab_registry._BUILTIN_DYNAMIC_TABS)
# imports this module, and the import itself puts the tab in the registry.
# The except swallows one thing only: a register_tab() clash that must not
# break the whole dashboard at import time. The cost is a silently absent
# tab; tests/test_memory_tab_lists_every_store.py pins the startup call, so
# that failure is a red test, not a silent loss.
try:
    register()
except Exception:  # pragma: no cover
    pass
