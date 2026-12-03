"""The Memory tab: every store the person's agent writes, in one place.

Package k1. The person must be able to SEE and STEER what the agent
remembers: list memory / lessons / knowledge / skill proposals from the
dashboard, edit, delete with one-step undo, and mark an entry wrong so it
is kept on disk (visible, marked) but withheld from every later prompt.

The tests drive the PRODUCT entry points, not helpers:
- the dashboard startup call ``tab_registry.registered_tab_specs(ctx)``
  (the call at delfin/dashboard/__init__.py:665) — this is how the tab
  reaches the page, and how its absence on main reads as red;
- the engine's recall builder
  ``PromptLoader._load_external_memory_context`` — what the agent's NEXT
  turn sees, with no restart;
- ``knowledge.load_block`` / ``candidate_entries`` — the two shared-
  knowledge prompt blocks;
- the tab's buttons through ``.click()`` (the submit_editor pattern).

RED on origin/main: this file is absent there (collection error), and the
registry spec for "memory" does not exist there either.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import knowledge as kn
from delfin.agent import knowledge_private as kp
from delfin.agent import memory_store as ms
from delfin.agent import skill_proposals as sp
from delfin.agent.prompt_loader import PromptLoader
from delfin.dashboard import tab_registry as R
from delfin.dashboard import tab_memory as TM


@pytest.fixture(autouse=True)
def _home(tmp_path, monkeypatch):
    """Every store lives under the patched home (they read Path.home()
    at call time — that is the documented contract)."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", lambda: home)
    return home


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    r.mkdir()
    return r


def _seed_memory(repo, body="feedback: always run the fast suite first."):
    ms.save_typed_memory(body, repo_root=repo, title="Fast suite first")
    recs = ms.list_typed_memories(repo, scope="all")
    assert recs, "fixture: typed memory not written"
    return recs


def _seed_lesson():
    return kp.propose(
        "Situation: a timer fired too early. Lesson: short-timer "
        "reminders cannot be scheduled. Why: the scheduler floor is 60 s.",
        evidence=["test:tests/test_memory_tab_lists_every_store.py"],
        source="agent", title="Short timers")


def _seed_knowledge(folder: Path, slug="short-timers",
                    lesson="short-timer reminders cannot be scheduled",
                    scope="always"):
    folder.mkdir(parents=True, exist_ok=True)
    e = kn.Entry(slug=slug, title="Short timers", topic="testing",
                 scope=scope,
                 provenance=[kn.Provenance(author="tester",
                                           date="2026-12-01",
                                           evidence="test:x")],
                 review_by="2030-01-01",
                 situation="A timer under a minute was requested.",
                 lesson=lesson, why="The scheduler floor is 60 s.")
    kn.write_entry(folder, e)
    return e


def _seed_proposal():
    return sp.propose("loop-the-scan",
                      "When scanning many folders, batch the extract calls.",
                      evidence=[{"kind": "test",
                                 "ref":
                                 "tests/test_memory_tab_lists_every_store.py"}],
                      source="agent")


# ---------------------------------------------------------------------------
# 1. reachability — the dashboard startup call must see the tab
# ---------------------------------------------------------------------------

class _Ctx:
    workspace = "."

    def __init__(self, workspace="."):
        self.workspace = workspace


def test_dashboard_startup_lists_the_memory_tab():
    # The EXACT call create_dashboard makes (__init__.py:665). Red on
    # main: no spec with id "memory" exists there.
    specs = R.registered_tab_specs(_Ctx())
    mem = [s for s in specs if s["id"] == "memory"]
    assert mem, f"no memory tab in {sorted(s['id'] for s in specs)}"
    assert mem[0]["title"] == "Memory"
    assert mem[0]["available"] is True, mem[0]["reason"]


def test_control_registry_contract_holds_on_both_sides():
    # Control case: passes on main AND on the branch — the built-in
    # discovery route is untouched by this package.
    ids = {t.id for t in R.registered_tabs()}
    assert "pipelines" in ids          # tab_application, self-registered


# ---------------------------------------------------------------------------
# 2. listing — one row per entry of every store, newest first
# ---------------------------------------------------------------------------

def test_collect_rows_covers_every_store(repo):
    _seed_memory(repo)
    les = _seed_lesson()
    kfolder = repo / "kn"
    _seed_knowledge(kfolder)
    prop = _seed_proposal()

    rows = TM.collect_rows(workspace=str(repo), knowledge_folder=kfolder)
    by_store = {}
    for r in rows:
        by_store.setdefault(r["store"], []).append(r)
    for store in ("memory", "lessons", "knowledge", "skill_proposals"):
        assert by_store.get(store), f"store {store} listed nothing"
    m = by_store["memory"][0]
    assert {"store", "id", "title", "text", "date", "scope", "session",
            "source", "wrong"} <= set(m)
    assert "fast suite" in m["text"].lower()
    assert by_store["lessons"][0]["id"] == les.id
    assert by_store["knowledge"][0]["id"] == "short-timers"
    assert by_store["skill_proposals"][0]["id"] == prop.name

    # newest first across mixed date shapes (epoch floats AND ISO dates):
    # a memory saved now must precede a knowledge row dated 2026-12-01.
    def _key(r):
        d = r["date"]
        try:
            return float(d or 0)
        except (TypeError, ValueError):
            import datetime as _dt
            try:
                return _dt.datetime.fromisoformat(str(d)).timestamp()
            except (TypeError, ValueError):
                return 0.0

    keys = [_key(r) for r in rows]
    assert keys == sorted(keys, reverse=True), \
        f"rows not newest-first: {[(r['store'], r['date']) for r in rows]}"
    k = TM.page_rows(rows)  # page_rows re-sorts nowhere: order is kept
    # The knowledge row is dated 2026-12-01 (old); memory/lesson were
    # seeded seconds ago. The ISO string must sort by its epoch — last,
    # not first-as-text and not dropped to 0.0 among the unknowns.
    assert k["rows"][-1]["store"] == "knowledge"


def test_filter_and_fulltext_search(repo):
    _seed_memory(repo, body="feedback: the pager needs -q flags.")
    _seed_lesson()
    rows = TM.collect_rows(workspace=str(repo),
                           knowledge_folder=repo / "none")
    only_mem = TM.filter_rows(rows, store="memory")
    assert only_mem and all(r["store"] == "memory" for r in only_mem)
    hit = TM.filter_rows(rows, needle="PAGER")     # case-insensitive
    assert any("pager" in r["text"].lower() for r in hit)
    miss = TM.filter_rows(rows, needle="zebra-not-here")
    assert miss == []


def test_paging_reports_the_real_total_above_the_cap(repo):
    # A count shown to a person needs a test with MORE rows than any
    # display cap: 2*PAGE_SIZE+1 memories. The bodies carry enough unique
    # tokens to stay below the store's dedup similarity bar — writing 61
    # paraphrases of one sentence would legitimately merge to one entry.
    n = 2 * TM.PAGE_SIZE + 1
    for i in range(n):
        ms.save_typed_memory(
            f"reference: note {i} "
            + " ".join(f"w{i}k{k}" for k in range(6))
            + " common tail words here to anchor the shape",
            repo_root=repo, title=f"Note {i}")
    rows = TM.collect_rows(workspace=str(repo),
                           knowledge_folder=repo / "none")
    mem_rows = TM.filter_rows(rows, store="memory")
    assert len(mem_rows) == n, f"{len(mem_rows)} listed of {n} written"
    page1 = TM.page_rows(mem_rows, page=1)
    assert page1["total"] == n
    assert page1["pages"] == 3
    assert len(page1["rows"]) == TM.PAGE_SIZE
    page3 = TM.page_rows(mem_rows, page=3)
    assert len(page3["rows"]) == n - 2 * TM.PAGE_SIZE
    assert page3["rows"] != page1["rows"]


# ---------------------------------------------------------------------------
# 3. edit / delete+undo / mark wrong — through the stores' own writers
# ---------------------------------------------------------------------------

def _prompt_memory_block(repo):
    """What the agent's NEXT turn sees — the engine's real recall call."""
    loader = PromptLoader()
    loader.workspace_root = repo
    return loader._load_external_memory_context(
        max_chars=6000, task_text="")


def test_edit_shows_in_the_next_prompt_without_restart(repo):
    recs = _seed_memory(repo, body="feedback: always run the slow suite.")
    entry_id = recs[0]["file"]
    assert "slow suite" in _prompt_memory_block(repo)   # before

    res = TM.edit_entry("memory", entry_id,
                        "feedback: always run the fast suite instead.",
                        workspace=str(repo))
    assert res["ok"], res
    block = _prompt_memory_block(repo)                   # next turn, no restart
    assert "fast suite instead" in block
    assert "run the slow suite" not in block
    # the audit record carries who and the OLD value
    audit = (Path.home() / ".delfin" / "audit.log")
    lines = [json.loads(x) for x in
             audit.read_text(encoding="utf-8").splitlines() if x.strip()]
    tab_lines = [x for x in lines
                 if str(x.get("tool", "")).startswith("memory_tab.edit")]
    assert tab_lines and "slow suite" in json.dumps(tab_lines[-1])


def test_delete_then_undo_restores_the_row_and_the_index(repo):
    recs = _seed_memory(repo)
    entry_id = recs[0]["file"]
    mem_dir = Path(recs[0]["path"]).parent

    res = TM.delete_entry("memory", entry_id, workspace=str(repo))
    assert res["ok"], res
    assert not (mem_dir / entry_id).exists()
    assert not any(r["id"] == entry_id
                   for r in TM.collect_memory_rows(str(repo)))

    undo = TM.undo_last(workspace=str(repo))
    assert undo["reverted"], undo
    assert (mem_dir / entry_id).exists()
    assert any(r["id"] == entry_id
               for r in TM.collect_memory_rows(str(repo)))
    # the MEMORY.md pointer is back, so recall sees the undone memory
    assert entry_id in (mem_dir / "MEMORY.md").read_text(encoding="utf-8")
    assert "fast suite" in _prompt_memory_block(repo)


def test_mark_wrong_keeps_the_row_but_leaves_the_prompt(repo):
    recs = _seed_memory(repo,
                        body="feedback: short-timer reminders can be "
                             "scheduled freely.")
    entry_id = recs[0]["file"]
    assert "short-timer" in _prompt_memory_block(repo)     # before

    res = TM.mark_wrong("memory", entry_id, workspace=str(repo))
    assert res["ok"], res

    rows = TM.collect_memory_rows(str(repo))
    marked = [r for r in rows if r["id"] == entry_id]
    assert marked and marked[0]["wrong"] is True      # visible, marked
    # the file is still on disk, with every other field kept
    text = Path(recs[0]["path"]).read_text(encoding="utf-8")
    assert "wrong: true" in text
    assert "name:" in text and "created_at:" in text

    block = _prompt_memory_block(repo)                 # next turn, no restart
    assert "short-timer" not in block                  # withheld from prompts

    # and editing a marked memory is refused until the verdict is cleared
    refused = TM.edit_entry("memory", entry_id, "back by surprise",
                            workspace=str(repo))
    assert not refused["ok"] and "wrong" in refused.get("reason", "")


def test_wrong_mark_on_lessons_and_knowledge_reaches_the_blocks(tmp_path):
    les = _seed_lesson()
    res = TM.mark_wrong("lessons", les.id)
    assert res["ok"], res
    assert kp.get(les.id).status == kp.REJECTED
    rows = TM.collect_lesson_rows()
    assert [r for r in rows if r["id"] == les.id][0]["wrong"] is True

    # The person's own knowledge layer: <workspace>/.delfin/knowledge —
    # the layer mark_wrong reaches through its workspace argument (the
    # git-tracked shared pack is public content and not writable here).
    ws = tmp_path / "ws"
    kproject = kn.project_dir(ws)
    _seed_knowledge(kproject, scope="project")
    block_before = kn.load_block(task_text="short-timer reminder",
                                 workspace=ws, is_delfin_workspace=False)
    assert "short-timer" in block_before
    res = TM.mark_wrong("knowledge", "short-timers", workspace=str(ws))
    assert res["ok"], res
    # read_entries (the tab's channel) keeps it, marked:
    kept = kn.read_entries(kproject)
    assert [e for e in kept if e.slug == "short-timers"][0].wrong is True
    # candidate_entries (the one list BOTH prompt blocks build from) and
    # both blocks withhold it:
    assert not [e for e in kn.candidate_entries(
        workspace=ws, is_delfin_workspace=False) if e.wrong]
    assert "short-timer" not in kn.load_block(
        task_text="short-timer reminder", workspace=ws,
        is_delfin_workspace=False)
    assert "Short timers" not in kn.index_block(
        workspace=ws, is_delfin_workspace=False)


# ---------------------------------------------------------------------------
# 4. the buttons are the product callers (click, like submit_editor does)
# ---------------------------------------------------------------------------

def test_widget_buttons_act_through_the_stores(repo):
    if not TM.HAS_WIDGETS:
        pytest.fail("ipywidgets is a core dependency (pyproject); the "
                    "Memory tab must build.")
    _seed_memory(repo, body="feedback: the wrong button must mark wrong.")
    rows = TM.collect_rows(workspace=str(repo),
                           knowledge_folder=repo / "none")
    widget, refs = TM.create_tab(_Ctx(workspace=str(repo)))
    assert widget is not None
    table, wrong_btn, status = refs["table"], refs["wrong"], refs["status"]
    assert table.options, "tab listed nothing"
    # select the memory row, click the real button
    mem_idx = [i for i, o in enumerate(table.options)
               if o.startswith("memory")][0]
    table.index = mem_idx
    wrong_btn.click()
    assert status.value == "done", status.value
    recs = ms.list_typed_memories(repo, scope="all")
    assert all(r["wrong"] for r in recs)
    # undo click restores the verdict through the store as well
    refs["undo"].click()
    recs = ms.list_typed_memories(repo, scope="all")
    assert recs and not any(r["wrong"] for r in recs)
