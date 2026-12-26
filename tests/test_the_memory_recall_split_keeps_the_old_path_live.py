"""The memory-recall split keeps the old path live and the built prompt identical.

``delfin/agent/prompt_loader.py`` was 3,607 lines.  Cluster C05 of
``scratch/SPLITPLAN.md`` (19 top-level helpers that rank recalled memories,
collapse superseded subjects and fit the MEMORY.md index, 411 lines) moved
verbatim into ``delfin/agent/memory_selection.py`` and the parent re-exports
every moved name.

What is pinned here:

* every moved name lives in the new module and the old path hands back the
  SAME object (``is``, not ``==``), so a monkeypatch on the old path still
  reaches the code that runs;
* the new module imports nothing back from ``prompt_loader`` -- the split is
  one-way and importable alone;
* a patch on the old path bites the real recall chain
  (``PromptLoader._load_external_memory_context`` -> ``_filter_memory_index``);
* the BUILT system prompt for a workspace whose store holds two notes on one
  subject is byte-identical to the golden rendered on ``origin/main`` before
  the move.  The four ``prompt_surface`` goldens render with an EMPTY memory
  store, so this is the surface C05 feeds.

Red on ``origin/main`` for the named reason: ``delfin.agent.memory_selection``
does not exist there, so every import below fails.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
GOLDEN = REPO / "tests" / "fixtures" / "prompt_surface_memory" / "memory_prompt.txt"

#: Every top-level name cluster C05 moved, in source order.
MOVED = [
    "_CLOSED_CLASS",
    "_topical_tokens",
    "_SUBJECT_SIMILARITY",
    "_RECENCY_TOKENS",
    "_subject_signature",
    "_same_subject",
    "_names_a_different_subject",
    "_created_at",
    "_supersede_note",
    "_drop_superseded_subjects",
    "_MEMORY_INDEX_BUDGET_SHARE",
    "_MEMORY_INDEX_MIN_CHARS",
    "_RELATIVE_RELEVANCE_FLOOR",
    "MEMORY_CONTEXT_HARD_CAP",
    "_INDEX_POINTER_RE",
    "_INDEX_COUNT_RE",
    "_pointer_name",
    "_fit_memory_index",
    "_filter_memory_index",
]

#: The child stamps two notes on one subject with fixed timestamps, renders the
#: solo surface through the product builder with ``prompt_surface``'s pinned
#: fake environment, and prints the system prompt.  No host path, no clock and
#: no per-process fence key can leak into the bytes (TZ is pinned to UTC).
_CHILD = r'''
import os, sys, pathlib
from delfin.agent import prompt_surface as PS
from delfin.agent import memory_store as ms

PS._pin_fake_environment()
ws = "prompt-surface-memory-workspace"
store = ms._delfin_memory_dir(pathlib.Path(ws).resolve())
store.mkdir(parents=True, exist_ok=True)
(store / "feedback_test-repeats.md").write_text(
    "---\nname: test-repeats\ndescription: run the tests three times\n"
    "created_at: 1700000200\nupdated_at: 1700000200\nuse_count: 1\n"
    "domain: code\nsource: user\nmetadata:\n  type: feedback\n---\n\n"
    "run the tests three times before you believe a timing.\n", encoding="utf-8")
(store / "feedback_test-repeats-old.md").write_text(
    "---\nname: test-repeats-old\ndescription: run the tests twice\n"
    "created_at: 1700000100\nupdated_at: 1700000100\nuse_count: 1\n"
    "domain: code\nsource: user\nmetadata:\n  type: feedback\n---\n\n"
    "run the tests twice before you believe a timing.\n", encoding="utf-8")
(store / "MEMORY.md").write_text(
    "# Project Memory\n\n## feedback\n"
    "- [Test repeats rule](feedback_test-repeats.md) \u2014 run the tests three times\n"
    "- [Test repeats rule old](feedback_test-repeats-old.md) \u2014 run the tests twice\n",
    encoding="utf-8")
loader = PS.make_loader()
loader.workspace_root = pathlib.Path(ws)
surface = next(s for s in PS.surface_specs() if s.name == "repl")
mode_data = loader.load_mode(surface.mode_id)
text = loader.build_system_prompt(
    role_id=surface.role_id, mode_id=surface.mode_id,
    mode_description=mode_data.get("description", ""),
    route=mode_data.get("route", []), role_index=0, prior_outputs=None,
    memory_context="", task_text="how often should I repeat the tests?",
    session_key=PS.FAKE_SESSION, live_state="", model=PS.FAKE_MODEL,
    permission_mode=surface.permission_mode, conversation_text="",
    session_language="", session_id=PS.FAKE_SESSION)
sys.stdout.write(text)
'''


def _render_memory_prompt(tmp_path: Path) -> str:
    """Render the memory-bearing solo prompt from this checkout in a child."""
    home = tmp_path / "home"
    state = tmp_path / "state"
    home.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["HOME"] = str(home)
    env["DELFIN_STATE"] = str(state)
    env["TZ"] = "UTC"
    env["PYTHONPATH"] = str(REPO)
    proc = subprocess.run(
        [sys.executable, "-c", _CHILD],
        cwd=str(REPO), env=env, capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    return proc.stdout


# ---------------------------------------------------------------------------
# the move happened and the old path hands back the new module's objects
# ---------------------------------------------------------------------------

def test_the_recall_helpers_now_live_in_their_own_module():
    """Red on origin/main: memory_selection does not exist before the move."""
    from delfin.agent import memory_selection as ms
    from delfin.agent import prompt_loader as pl

    for name in MOVED:
        assert hasattr(ms, name), f"{name} did not move to memory_selection"
        assert hasattr(pl, name), f"{name} disappeared from prompt_loader"


def test_the_old_path_and_the_new_module_are_one_object():
    """``is``, not ``==``: a copy would leave a patch on the old path dead."""
    from delfin.agent import memory_selection as ms
    from delfin.agent import prompt_loader as pl

    for name in MOVED:
        old, new = getattr(pl, name), getattr(ms, name)
        assert old is new, (
            f"prompt_loader.{name} is not memory_selection.{name}; the parent "
            f"copied it instead of re-importing it, so a monkeypatch on the "
            f"old path no longer reaches the code that runs")


def test_the_new_module_imports_alone_and_not_back_from_prompt_loader(tmp_path):
    """The direction is prompt_loader -> memory_selection, never the reverse."""
    code = (
        "import sys\n"
        "import delfin.agent.memory_selection as m\n"
        "assert 'delfin.agent.prompt_loader' not in sys.modules, "
        "'memory_selection imported prompt_loader at import time'\n"
        "print(m.__file__)\n"
    )
    home = tmp_path / "home"
    home.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["HOME"] = str(home)
    env["DELFIN_STATE"] = str(tmp_path / "state")
    env["PYTHONPATH"] = str(REPO)
    proc = subprocess.run([sys.executable, "-c", code], cwd=str(REPO),
                          env=env, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr[-1500:]
    assert "memory_selection.py" in proc.stdout


def test_a_patch_on_the_old_path_bites_the_recall_chain(monkeypatch, tmp_path):
    """A patch on prompt_loader._filter_memory_index reaches the caller.

    Driven through ``PromptLoader._load_external_memory_context`` -- the
    product call that builds the External Memory block -- with a two-note
    store and a task that keeps only one note, so the moved filter is called.
    """
    from delfin.agent import prompt_loader as pl

    mem = tmp_path / "memory"
    mem.mkdir()
    (mem / "MEMORY.md").write_text(
        "# Project Memory\n- [Alpha](alpha.md)\n- [Beta](beta.md)\n",
        encoding="utf-8")
    (mem / "alpha.md").write_text("alpha quantum calculation detail",
                                  encoding="utf-8")
    (mem / "beta.md").write_text("beta cooking recipe", encoding="utf-8")

    calls = []
    real = pl._filter_memory_index

    def spy(*a, **k):
        calls.append(1)
        return real(*a, **k)

    monkeypatch.setattr(pl, "_filter_memory_index", spy)
    out = pl.PromptLoader(tmp_path)._load_external_memory_context(
        memory_root=mem, task_text="quantum calculation")

    assert calls, (
        "a patch on prompt_loader._filter_memory_index did not reach the "
        "recall caller -- the callers moved away from the name tests patch")
    assert "quantum" in out.lower()
    assert "cooking" not in out.lower()


# ---------------------------------------------------------------------------
# the built memory-bearing prompt is byte-identical to the origin/main render
# ---------------------------------------------------------------------------

def test_the_memory_bearing_prompt_matches_the_golden_rendered_on_main(tmp_path):
    """The golden in tests/fixtures/prompt_surface_memory was rendered from the
    origin/main tree before the move; the branch renders the same bytes."""
    assert GOLDEN.is_file(), (
        "tests/fixtures/prompt_surface_memory/memory_prompt.txt is missing "
        "(red on origin/main: the fixture is added by the split)")
    rendered = _render_memory_prompt(tmp_path)
    golden = GOLDEN.read_text(encoding="utf-8")
    assert "--- External Memory ---" in golden, (
        "the fixture must exercise the memory block the split moves")
    assert rendered == golden, (
        "the built memory-bearing prompt drifted from the origin/main bytes")


def test_the_golden_really_exercises_the_moved_collapse(tmp_path):
    """The golden contains the supersede note the moved cluster produces."""
    rendered = _render_memory_prompt(tmp_path)
    assert "the store holds an older note on this subject" in rendered
    assert "feedback_test-repeats-old.md" in rendered
    assert "run the tests twice before you believe a timing." not in rendered


def test_a_partial_match_note_survives_the_relevance_floor(tmp_path):
    """Control (green on both trees): the moved constant's value is what keeps
    a note scoring ~0.4 of the best one.  Floor 0.1 keeps it; a floor pushed
    near 1.0 drops it.  Kills the mutant that swaps the constant."""
    from delfin.agent import prompt_loader as pl

    mem = tmp_path / "memory"
    mem.mkdir()
    (mem / "MEMORY.md").write_text(
        "# Project Memory\n\n- [A](a.md)\n- [B](b.md)\n- [C](c.md)\n",
        encoding="utf-8")
    (mem / "a.md").write_text(
        "configure the virtualenv for the quantum package with these exact "
        "dependencies", encoding="utf-8")
    (mem / "b.md").write_text(
        "virtualenv quantum package notes from last week", encoding="utf-8")
    (mem / "c.md").write_text(
        "cooking recipe for bread with flour and water", encoding="utf-8")
    out = pl.PromptLoader(tmp_path)._load_external_memory_context(
        memory_root=mem,
        task_text="how do I configure the virtualenv for the quantum package")
    assert pl._RELATIVE_RELEVANCE_FLOOR == 0.1
    assert "notes from last week" in out, (
        "the partial-match note was dropped; the relevance floor no longer "
        "admits what the ranking kept")
    assert "bread" not in out


# ---------------------------------------------------------------------------
# branch killers for the moved helpers: a test that fails when a decisive
# line of the moved cluster is flipped (subject collapse, index fitting,
# pointer filtering)
# ---------------------------------------------------------------------------

def _note(title: str, rel: str, created: int, body: str) -> tuple:
    return (title, rel, f"---\ncreated_at: {created}\n---\n{body}\n")


def test_same_subject_rejects_empty_and_distinct_subjects():
    from delfin.agent import memory_selection as ms

    assert ms._same_subject("x", "y") is False, (
        "two empty subject signatures must not be called one subject")
    assert ms._same_subject("x", "first") is False
    assert ms._same_subject("env for the gpu partition",
                            "env for the cpu partition") is False, (
        "a title word outside the recency list names a different subject")
    assert ms._same_subject("The old environment of this project",
                            "The environment of this project today") is True, (
        "a recency word does not make a different subject")


def test_the_collapse_returns_the_single_entry_list_as_it_came():
    from delfin.agent import memory_selection as ms

    one = [_note("Only note", "only.md", 100, "fact one")]
    out, _tokens = ms._drop_superseded_subjects(one)
    assert out is one, "a one-entry list must take the short-circuit"


def test_two_notes_on_one_subject_collapse_to_the_newest_with_a_note():
    from delfin.agent import memory_selection as ms

    old = _note("The repeats rule old", "old.md", 100, "run tests twice")
    new = _note("The repeats rule", "new.md", 200, "run tests three times")
    out, tokens = ms._drop_superseded_subjects([old, new])
    assert len(out) == 1, "one subject must collapse to one shown note"
    assert out[0][1] == "new.md"
    assert "older note on this subject" in out[0][2]
    assert "share a timestamp" not in out[0][2]
    assert "run tests twice" not in out[0][2]
    assert sorted(tokens) == ["new.md"]


def test_two_unrelated_notes_are_returned_untouched():
    from delfin.agent import memory_selection as ms

    u1 = _note("Alpha topic", "alpha.md", 100, "value alpha")
    u2 = _note("Beta topic", "beta.md", 100, "value beta")
    out, _tokens = ms._drop_superseded_subjects([u1, u2])
    assert out == [u1, u2], (
        "a singleton group must be passed through without a rewrite")


def test_tied_timestamps_show_both_notes_and_say_so():
    from delfin.agent import memory_selection as ms

    t1 = _note("Tie note", "tie1.md", 100, "value one")
    t2 = _note("Tie note", "tie2.md", 100, "value two")
    out, _tokens = ms._drop_superseded_subjects([t1, t2])
    assert len(out) == 2
    assert "share a timestamp" in out[0][2]
    assert "see also tie2.md" in out[0][2]


def test_fit_memory_index_returns_the_chunk_untouched_under_the_allowance():
    from delfin.agent import memory_selection as ms

    chunk = "# Project Memory\n## feedback\n- [A](a.md)"
    assert ms._fit_memory_index(chunk, ["a.md"], len(chunk)) == chunk
    assert ms._fit_memory_index(chunk, ["a.md"], 10000) == chunk
    assert ms._fit_memory_index(chunk, ["a.md"], 0) == chunk


def test_fit_memory_index_trims_in_ranked_order_with_one_count_line():
    from delfin.agent import memory_selection as ms

    label = "# Project Memory"
    a = "- [A](a.md)"
    b = "- [B](b.md)"
    chunk = f"{label}\n{a}\n{b}"
    allow = len(label) + 1 + len(b)
    assert ms._fit_memory_index(chunk, ["b.md", "a.md"], allow) == (
        f"{label}\n{b}\n... and 1 more memories, not listed here \u2014 "
        "ask about a subject to have its memory recalled")


def test_fit_memory_index_drops_an_old_count_line_and_omits_zero_hidden():
    from delfin.agent import memory_selection as ms

    label = "# Project Memory"
    a = "- [A](a.md)"
    count = ("... and 9 more memories, not listed here \u2014 "
             "ask about a subject to have its memory recalled")
    chunk = f"{label}\n{a}\n{count}"
    allow = len(label) + 1 + len(a)
    assert ms._fit_memory_index(chunk, ["a.md"], allow) == f"{label}\n{a}", (
        "an earlier count line and a zero-hidden line must not appear")


def test_fit_memory_index_keeps_a_fact_typed_straight_into_the_index():
    from delfin.agent import memory_selection as ms

    label = "# Project Memory"
    a = "- [A](a.md)"
    b = "- [B](b.md)"
    count = ("... and 9 more memories, not listed here \u2014 "
             "ask about a subject to have its memory recalled")
    chunk = (f"{label}\n## feedback\nremember to drink water\n{count}\n"
             f"{a}\n{b}")
    allow = len(label) + 1 + len(a)
    assert ms._fit_memory_index(chunk, ["a.md", "b.md"], allow) == (
        f"{label}\n... and 3 more memories, not listed here \u2014 "
        "ask about a subject to have its memory recalled"), (
        "the heading is structure; the typed fact and both pointers count")


def test_filter_memory_index_leaves_the_chunk_alone_when_nothing_was_dropped():
    from delfin.agent import memory_selection as ms

    chunk = "# Project Memory\n- [Keep](keep.md)\n- [Withheld](withheld.md)\n"
    assert ms._filter_memory_index(chunk, ["keep.md"], dropped=0) == chunk


def test_filter_memory_index_drops_withheld_pointers_and_names_the_count():
    from delfin.agent import memory_selection as ms

    chunk = ("# Project Memory\n## feedback\n- [Keep](keep.md)\n"
             "- [Withheld](withheld.md)\nnote typed by hand")
    out = ms._filter_memory_index(chunk, ["keep.md"], dropped=1)
    assert "withheld.md" not in out
    assert out == ("# Project Memory\n## feedback\n- [Keep](keep.md)\n"
                   "note typed by hand\n... and 1 more memories, not listed "
                   "here \u2014 ask about a subject to have its memory recalled")
