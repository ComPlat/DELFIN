"""Every forget route certifies its removal; every kept memory field is scanned.

Four defects left after the memory boundary moved into ``memory_guard``, each
measured on the tree before this file:

* the dashboard's ``/forget`` searched the project store and fell back to the
  user-wide one only when the project store had no match, so a name in BOTH
  stores lost its project copy, the user-wide copy stayed in every later
  prompt, and the chat said "deleted";
* the model's ``forget`` tool answered ``"deleted"`` with nothing that told a
  verified removal from one nobody checked;
* a swarm finding's ``evidence`` pointer was written beside the text with only
  a format check, which admits any 160 non-space characters, so a token rode
  into the run's store as ``doc:<token>``;
* a cited line was cut to the anchor length BEFORE it was scrubbed, so a held
  key with no prefix was split, the exact-value pass no longer matched it, and
  its first part was kept in the memory file.

The tokens are assembled at run time, so no literal here matches a secret shape.
"""

from __future__ import annotations

import gc
import inspect
import json
import types
from pathlib import Path

import pytest

from delfin.agent import memory_guard as mg
from delfin.agent import memory_store as ms
from delfin.agent import output_guard as og

PROVIDER_TOKEN = "sk-" + "live-" + "a1B2c3D4e5F6g7H8i9J0kLmN"


def _home(tmp_path, monkeypatch) -> Path:
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", lambda: home)
    return home


def _seed_both_stores(tmp_path, monkeypatch, phrase: str) -> tuple[Path, str]:
    """The same memory in the project store AND the user-wide store."""
    _home(tmp_path, monkeypatch)
    ws = tmp_path / "repo"
    ws.mkdir()
    ms.save_typed_memory(f"global: user: {phrase}", repo_root=ws,
                         allow_scope_prefix=True)
    _path, slug, _type = ms.save_typed_memory(f"user: {phrase}", repo_root=ws)
    return ws, slug


def _uncertifiable_scan(monkeypatch):
    """The listings that find the files work; the verification listing fails."""
    real_list = ms.list_typed_memories
    calls = {"n": 0}

    def list_then_fail(repo_root, scope="project"):
        calls["n"] += 1
        if calls["n"] <= 2:
            return real_list(repo_root, scope=scope)
        raise OSError("the store could not be read again")

    monkeypatch.setattr(ms, "list_typed_memories", list_then_fail)


# ---------------------------------------------------------------------------
# 1. The dashboard's /forget
# ---------------------------------------------------------------------------

@pytest.fixture
def dashboard(tmp_path, monkeypatch):
    """The dashboard's own slash dispatcher and the chat it writes into."""
    pytest.importorskip("ipywidgets")
    import threading

    from delfin.agent import scheduler as S
    from delfin.dashboard import tab_agent
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setattr(threading.Thread, "start", lambda self: None)
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir(exist_ok=True)

    def build(ws: Path):
        ctx = DashboardContext(calc_dir=tmp_path / "calc",
                               archive_dir=tmp_path / "archive",
                               office_dir=tmp_path / "office", repo_dir=ws)
        ctx.run_js = lambda script: None
        tab_agent.create_tab(ctx)
        # The dispatcher of THIS tab, picked by the ctx it closes over: an
        # earlier test in the same process leaves other tabs alive, and the
        # order of gc.get_objects() is no creation order -- the last match
        # was another tab's dispatcher, whose project store is elsewhere.
        handle = [o for o in gc.get_objects()
                  if isinstance(o, types.FunctionType)
                  and o.__qualname__
                  == "create_tab.<locals>._handle_slash_command"
                  and o.__module__ == tab_agent.__name__
                  and inspect.getclosurevars(o).nonlocals.get("ctx") is ctx]
        assert len(handle) == 1, f"{len(handle)} dispatchers hold this ctx"
        handle = handle[0]
        system = inspect.getclosurevars(handle).nonlocals[
            "_append_system_message"]
        append = inspect.getclosurevars(system).nonlocals[
            "_append_chat_message"]
        state = inspect.getclosurevars(append).nonlocals["state"]

        def run(line: str) -> str:
            before = len(state["chat_messages"])
            handle(line)
            return "\n".join(str(m.get("content", ""))
                             for m in state["chat_messages"][before:])
        return run

    return build


def test_the_dashboard_forget_removes_the_copy_in_both_stores(
        tmp_path, monkeypatch, dashboard):
    """RED before: the project copy went, the user-wide copy stayed.

    The input that would make this fail: a /forget that stops at the first
    store with a match.
    """
    ws, slug = _seed_both_stores(tmp_path, monkeypatch,
                                 "prefers the conventional cell setting")
    run = dashboard(ws)

    out = run(f"/forget {slug}")

    assert ms.list_typed_memories(ws, scope="user") == [], (
        f"the user-wide copy survived the dashboard /forget: {out!r}")
    assert ms.list_typed_memories(ws, scope="project") == []
    assert "removal certified" in out, out


def test_the_dashboard_forget_says_when_it_could_not_certify(
        tmp_path, monkeypatch, dashboard):
    """RED before: the chat said "deleted." for a removal nobody checked."""
    ws, slug = _seed_both_stores(tmp_path, monkeypatch,
                                 "keeps the reference geometry fixed")
    run = dashboard(ws)
    _uncertifiable_scan(monkeypatch)

    out = run(f"/forget {slug}")

    assert "NOT CERTIFIED" in out, out


def test_the_dashboard_forget_global_keeps_the_project_copy(
        tmp_path, monkeypatch, dashboard):
    """CONTROL: ``/forget global <name>`` still reaches the user store only."""
    ws, slug = _seed_both_stores(tmp_path, monkeypatch,
                                 "reports energies in kJ/mol")
    run = dashboard(ws)

    run(f"/forget global {slug}")

    assert ms.list_typed_memories(ws, scope="user") == []
    assert [r["name"] for r in ms.list_typed_memories(ws, scope="project")] \
        == [slug]


def test_the_dashboard_forget_of_an_unknown_name_says_so(
        tmp_path, monkeypatch, dashboard):
    """CONTROL: a miss is reported as a miss."""
    _home(tmp_path, monkeypatch)
    ws = tmp_path / "repo"
    ws.mkdir()
    out = dashboard(ws)("/forget never-existed")
    assert "no memory named" in out.lower() and "never-existed" in out, out


# ---------------------------------------------------------------------------
# 2. The model's forget tool
# ---------------------------------------------------------------------------

def _tool_forget(ws: Path, name: str) -> dict:
    from delfin.agent import api_client as A
    from delfin.agent.api_client import KitToolPermissions

    perms = KitToolPermissions(workspace=ws, mode="bypassPermissions")
    return json.loads(A._doc_executor.execute("forget", {"name": name}, perms))


def test_the_forget_tool_reports_a_certified_removal(tmp_path, monkeypatch):
    """RED before: the answer carried no certification at all."""
    ws, slug = _seed_both_stores(tmp_path, monkeypatch,
                                 "uses def2-TZVP for final energies")

    out = _tool_forget(ws, slug)

    assert out["status"] == "deleted", out
    assert out["certified"] is True, out
    assert "not_certified_because" not in out
    assert ms.list_typed_memories(ws, scope="all") == []


def test_the_forget_tool_reports_an_uncertified_removal(tmp_path, monkeypatch):
    """RED before: ``{"status": "deleted"}`` for a removal nobody verified."""
    ws, slug = _seed_both_stores(tmp_path, monkeypatch,
                                 "prefers D4 over D3BJ")
    _uncertifiable_scan(monkeypatch)

    out = _tool_forget(ws, slug)

    assert out["status"] == "deleted", out
    assert out["certified"] is False, out
    assert "did not run" in out["not_certified_because"], out
    assert "NOT CERTIFIED" in out["result"], out


# ---------------------------------------------------------------------------
# 3. A swarm finding's evidence
# ---------------------------------------------------------------------------

def test_a_token_in_the_swarm_evidence_is_refused(tmp_path, monkeypatch):
    """RED before: ``doc:<token>`` passed and was written to entries.jsonl."""
    from delfin.agent import swarm_memory as sm

    monkeypatch.setattr(sm, "_root", lambda: tmp_path / "swarm")
    with pytest.raises(sm.SwarmRefused) as caught:
        sm.append("run-1", author="a", text="the converged geometry is in",
                  evidence=f"doc:{PROVIDER_TOKEN}")

    assert any("evidence carries a credential" in r
               for r in caught.value.reasons), caught.value.reasons
    for path in (tmp_path / "swarm").rglob("*"):
        if path.is_file():
            assert PROVIDER_TOKEN not in path.read_text(encoding="utf-8")


def test_an_unscanned_swarm_evidence_is_refused(monkeypatch):
    """A scan that did not finish on the evidence is not "clean" either."""
    from delfin.agent import swarm_memory as sm

    real = og.scrub_secrets_certified

    def evidence_unscannable(text, **kw):
        if text.startswith("doc:"):
            return og.WITHHELD, False
        return real(text, **kw)

    monkeypatch.setattr(og, "scrub_secrets_certified", evidence_unscannable)
    reasons = sm._refusals("a plain finding", "doc:notes/run.md")
    assert any("evidence was not searched" in r for r in reasons), reasons


def test_a_clean_swarm_finding_is_still_written(tmp_path, monkeypatch):
    """CONTROL: scanning the evidence does not refuse an ordinary pointer."""
    from delfin.agent import swarm_memory as sm

    monkeypatch.setattr(sm, "_root", lambda: tmp_path / "swarm")
    entry = sm.append("run-1", author="a", text="B3LYP converged in 14 cycles",
                      evidence="test:tests/x.py::t")
    assert entry.evidence == "test:tests/x.py::t"


# ---------------------------------------------------------------------------
# 4. The anchor is scrubbed whole, then cut
# ---------------------------------------------------------------------------

def test_a_held_key_split_by_the_anchor_cut_is_not_kept(tmp_path,
                                                         monkeypatch):
    """RED before: the cut came first, so a held key with no prefix was split,
    the exact-value pass did not match the half, and the half was stored.

    The input that would make this fail: an anchor taken from a cut line.
    """
    held = "a3f29c1b7e4d8a6f0b2c5d9e1a4f7c3b" * 2   # shapeless, 64 chars
    monkeypatch.setattr("delfin.agent.web_tools._known_secret_values",
                        lambda: [held])
    repo = tmp_path / "repo"
    repo.mkdir()
    pad = "x" * (ms._ANCHOR_MAX_CHARS - 20)
    (repo / "conf.py").write_text(f"{pad} = '{held}'\n", encoding="utf-8")

    anchors = ms.collect_reference_anchors("see conf.py:1", repo)

    assert anchors == {}, anchors
    assert all(held[:16] not in a for a in anchors.values())


def test_a_clean_cited_line_still_gets_its_anchor(tmp_path):
    """CONTROL: a line without a credential keeps its anchor, cut as before."""
    repo = tmp_path / "repo"
    repo.mkdir()
    line = "def optimise(geometry):  # " + "y" * 200
    (repo / "opt.py").write_text(line + "\n", encoding="utf-8")

    anchors = ms.collect_reference_anchors("see opt.py:1", repo)

    assert anchors == {"opt.py:1": line[:ms._ANCHOR_MAX_CHARS]}


# ---------------------------------------------------------------------------
# 5. One traversal rule
# ---------------------------------------------------------------------------

def test_delete_in_every_store_walks_the_scopes_forget_walks(monkeypatch):
    """The 'all' traversal is the one table ``forget_typed_memory`` reads."""
    seen = []
    monkeypatch.setitem(mg._SCOPES, "all", ("user",))
    mg.delete_in_every_store(lambda _r, _n, scope: seen.append(scope),
                             Path("."), "x")
    assert seen == ["user"]
