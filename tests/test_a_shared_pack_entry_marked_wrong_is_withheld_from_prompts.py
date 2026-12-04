"""A shared-pack entry marked wrong leaves every prompt, though the pack is not

Package r1 / wave w121. Marking an entry wrong in the Memory tab has one
meaning: it stays on disk (visible, marked) and leaves every later prompt.
For the person's own layers the mark travels in the entry's file. The
installed shared pack is public content tracked in git and is not
writable, so the click records the verdict per person under the home
store instead — and the entry must STILL leave the prompt blocks.

RED on origin/land/w105: the verdict was written to
``~/.delfin/knowledge/wrong_verdicts.json`` and nothing read it, while
``candidate_entries`` withheld only entries carrying ``wrong: true`` in
their own file. The click answered "your verdict is recorded for you" and
the entry kept arriving in the prompt. Before that, the click tried to
rewrite the pack itself, which hid the entry for every person on a
shared install and dirtied the checkout.

The control case passes on both sides: the person's OWN project layer
still carries the mark in the file, so it is withheld by ``e.wrong``
without consulting the per-person store at all. A test that only checked
the new store would pass on a tree where the old path still worked.

The population here is a GLOBAL-layer entry of the installed pack plus the
per-person store under a patched home — not a project workspace, whose
mark travels in its own file.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import knowledge as kn
from delfin.dashboard import tab_memory as TM


@pytest.fixture(autouse=True)
def _home(tmp_path, monkeypatch):
    """The per-person store resolves its path at CALL time, under
    ``Path.home()`` — the documented contract of every store here."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", lambda: home)
    return home


@pytest.fixture
def pack(tmp_path, monkeypatch):
    """A stand-in for the installed shared pack.

    ``global_dir()`` is the in-tree pack — a test that seeds into it writes
    tracked content into the checkout. Readers here take the folder as an
    argument, but the Memory tab resolves it through the store, so the
    fixture points the store at the stand-in as well.
    """
    p = tmp_path / "pack"
    p.mkdir()
    monkeypatch.setattr(kn, "global_dir", lambda: p)
    return p


def _seed_pack(pack, slug="shared-floor", scope="always"):
    """A GLOBAL-layer entry, written into the stand-in pack's folder."""
    e = kn.Entry(slug=slug, title="Scheduler floor",
                 topic="testing", scope=scope,
                 provenance=[kn.Provenance(
                     author="tester", date="2026-12-01",
                     evidence="test:tests/test_a_shared_pack_entry_"
                              "marked_wrong_is_withheld_from_prompts.py")],
                 review_by="2030-01-01",
                 situation="A sub-minute timer was requested.",
                 lesson="the scheduler floor is sixty seconds",
                 why="the scheduler rounds up to its floor.")
    kn.write_entry(pack, e)
    return kn.Entry(**{**e.__dict__, "path": pack / f"{slug}.md"})


def _block(pack, task="scheduler floor"):
    return kn.load_block(task_text=task, is_delfin_workspace=True,
                         global_dir=pack)


def test_the_shared_pack_keeps_its_bytes_and_the_entry_leaves_the_prompt(pack):
    e = _seed_pack(pack)
    its_file = Path(e.path)
    before = its_file.read_text(encoding="utf-8")

    # The entry is in the prompt to begin with (a green assertion that can
    # fail: the lesson text is what a prompt block renders).
    assert "the scheduler floor is sixty seconds" in _block(pack)

    res = TM.mark_wrong("knowledge", e.slug)

    # The pack is public content: the click refuses the write and says why.
    assert res["ok"] is False, res
    assert "recorded" in (res.get("reason") or ""), res

    # The pack's own bytes are untouched — nobody else's install moved.
    assert its_file.read_text(encoding="utf-8") == before

    # The verdict landed per person ...
    verdicts = json.loads(kn.wrong_verdicts_path().read_text("utf-8"))
    assert verdicts[e.slug]["wrong"] is True

    # ... AND the entry left every prompt block. This is the assertion the
    # base fails: it wrote the verdict and read nothing.
    assert e.slug in kn.read_wrong_verdicts()
    assert e.slug not in [x.slug for x in kn.candidate_entries(
        is_delfin_workspace=True, global_dir_=pack)]
    assert "the scheduler floor is sixty seconds" not in _block(pack)
    assert "Scheduler floor" not in kn.index_block(
        is_delfin_workspace=True, global_dir=pack)

    # A SECOND verdict must append, not fail: the store is read before it is
    # written, and a store that cannot be re-read loses the first verdict.
    other = _seed_pack(pack, slug="second-floor")
    res2 = TM.mark_wrong("knowledge", other.slug)
    assert res2["ok"] is False, res2
    both = json.loads(kn.wrong_verdicts_path().read_text("utf-8"))
    assert sorted(both) == sorted([e.slug, other.slug])
    assert "the second floor is sixty seconds" not in _block(pack, "floor")


def test_the_persons_own_layer_still_withholds_it_without_the_store(tmp_path):
    """Control case: passes on both sides.

    A project-layer entry carries the mark in its own file, so it is
    withheld by ``e.wrong`` alone. It pins that the fix did not make the
    per-person store the ONLY way an entry is withheld.
    """
    ws = tmp_path / "ws"
    folder = kn.project_dir(ws)
    folder.mkdir(parents=True, exist_ok=True)
    kn.write_entry(folder, kn.Entry(
        slug="own-floor", title="Own floor", topic="testing",
        scope="project",
        provenance=[kn.Provenance(author="tester", date="2026-12-01",
                                  evidence="test:x")],
        review_by="2030-01-01",
        situation="A sub-minute timer was requested.",
        lesson="the own floor is sixty seconds", why="floor."))

    res = TM.mark_wrong("knowledge", "own-floor", workspace=str(ws))
    assert res["ok"] is True, res

    kept = kn.read_entries(folder)
    assert [x for x in kept if x.slug == "own-floor"][0].wrong is True
    assert "own-floor" not in [x.slug for x in kn.candidate_entries(
        workspace=ws, is_delfin_workspace=False)]
    # ... and the per-person store was not the mechanism. Read through the
    # store's own path when it offers one: on the base there is none, so
    # the file is the only thing both sides can agree on. Either way the
    # answer is the same — nothing was recorded per person.
    path_of = getattr(kn, "wrong_verdicts_path", None)
    store = path_of() if path_of else (
        Path.home() / ".delfin" / "knowledge" / "wrong_verdicts.json")
    assert not store.exists()


def test_marking_a_memory_that_is_in_no_scope_answers_instead_of_raising(tmp_path):
    """A miss answers ``{"ok": False}`` — it does not raise.

    Not red on the base: the base's memory branch passes a literal
    ``scope="all"``, so it answers there too, and a red/green pair is not
    available for this one. It is red on the ARM branch before the fix —
    measured as ``UnboundLocalError: cannot access local variable
    'rec_scope'`` — so it stands as a guard against that version coming
    back, not as evidence of a base defect.
    """
    empty = tmp_path / "nowhere"
    empty.mkdir()
    # Both calls must ANSWER. The second is the one that would carry state
    # from the first, so a store that cannot be re-read shows up here.
    assert TM.mark_wrong("memory", "no-such-row", workspace=str(empty)) == {"ok": False}
    assert TM.mark_wrong("memory", "no-such-row", workspace=str(empty)) == {"ok": False}
