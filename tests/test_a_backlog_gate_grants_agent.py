"""Granting containment gates of the agent decide through ``is_within``.

Each gate below grants something to a path inside its root: a file moved
through the remote working folder, a schedule's file, a write that skips
the gate as a scratch sink, a handover file, a page's own resource, an
automation's script, a file bundled into a bug report, a patched file, a
manifest, a project instruction file, a memory file. Each decided with
``Path.resolve``/``os.path.realpath``, which keep a symlink loop where it
sits (``realpath`` always, ``resolve`` from Python 3.13) and keep a name
lexically once it passes PATH_MAX -- both read as inside. The owner
answers a place it cannot tell ``False`` (tests/_containment_rig.py).
Every case is also red for the swapped face (``is_within_or_unknown``).
"""
from __future__ import annotations

import os
import sys
import types
from contextlib import contextmanager
from pathlib import Path

import pytest

from _containment_rig import chain, deep, link_out_past_path_max, loop


@contextmanager
def short_link_out(root: Path, target: Path):
    """A name under ``root`` shorter than PATH_MAX that the kernel resolves
    to ``target`` while ``realpath`` gives up past PATH_MAX and keeps it
    under ``root``: ``root/A`` -> ``root/SEG^11``, eleven more SEG levels,
    then ``out`` -> ``target``."""
    with deep(root, 22) as (fd, made):
        os.symlink(str(target), "out", dir_fd=fd)
        made.append("out")
        os.symlink(str(root / chain(11)), str(root / "A"))
        name = f"{root}/A/{chain(11)}/out"
        try:
            assert len(name) < 4096
            assert os.path.realpath(name).startswith(str(root) + "/")
            assert os.stat(name).st_ino == os.stat(str(target)).st_ino
            yield name
        finally:
            os.unlink(str(root / "A"))


def _rel(name: str, root: Path) -> str:
    return name[len(str(root)) + 1:]


# ---------------------------------------------------------------------------
# remote_gate.inside / workspace_dir
# ---------------------------------------------------------------------------

class TestRemoteGateInside:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.remote_gate import Refused, inside
        (tmp_path / "w" / "sub").mkdir(parents=True)
        w = tmp_path / "w"
        assert inside(w, "sub/f") == (w / "sub" / "f").resolve()
        assert inside(w, "") == w.resolve()
        with pytest.raises(Refused, match="leaves"):
            inside(w, "../x")
        os.symlink(str(tmp_path), str(w / "up"))
        with pytest.raises(Refused, match="leaves"):
            inside(w, "up/x")
        with pytest.raises(Refused, match="relative"):
            inside(w, "/etc/passwd")

    def test_a_link_loop_leaves_the_folder(self, tmp_path):
        from delfin.agent.remote_gate import Refused, inside
        w = tmp_path / "w"
        w.mkdir()
        loop(w / "loop")
        with pytest.raises(Refused, match="leaves"):
            inside(w, "loop/x")

    def test_a_link_out_past_path_max_leaves_the_folder(self, tmp_path):
        from delfin.agent.remote_gate import Refused, inside
        w, out = tmp_path / "w", tmp_path / "out"
        w.mkdir()
        out.mkdir()
        with link_out_past_path_max(w, out) as name:
            with pytest.raises(Refused, match="leaves"):
                inside(w, _rel(name, w))


class TestRemoteGateWorkspaceDir:
    @pytest.fixture
    def home(self, tmp_path, monkeypatch):
        h = tmp_path / "home"
        h.mkdir()
        monkeypatch.setattr(Path, "home", lambda: h)
        return h

    def test_plain_answers_hold(self, home, tmp_path):
        from delfin.agent.remote_gate import Refused, workspace_dir
        assert workspace_dir({"workspace": "remote"}) == home / "remote"
        assert workspace_dir({"workspace": str(home / "a" / "b")}) == \
            home / "a" / "b"
        with pytest.raises(Refused, match="inside the home"):
            workspace_dir({"workspace": str(tmp_path / "else")})
        with pytest.raises(Refused, match="not be the home"):
            workspace_dir({"workspace": str(home)})

    def test_a_looping_folder_is_not_inside_the_home(self, home):
        from delfin.agent.remote_gate import Refused, workspace_dir
        loop(home / "loop")
        with pytest.raises(Refused, match="inside the home"):
            workspace_dir({"workspace": "loop"})

    def test_a_folder_linked_out_past_path_max_is_not_inside(
            self, home, tmp_path):
        from delfin.agent.remote_gate import Refused, workspace_dir
        out = tmp_path / "out"
        out.mkdir()
        with link_out_past_path_max(home, out, tail="") as name:
            with pytest.raises(Refused, match="inside the home"):
                workspace_dir({"workspace": name})


# ---------------------------------------------------------------------------
# watch_checks._inside
# ---------------------------------------------------------------------------

class TestWatchChecksInside:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.schedules import ScheduleError
        from delfin.agent.watch_checks import _inside
        w = tmp_path / "w"
        w.mkdir()
        assert _inside(str(w), "f") == w / "f"
        assert _inside(str(w), ".") == w
        with pytest.raises(ScheduleError, match="outside"):
            _inside(str(w), "../f")
        os.symlink(str(tmp_path), str(w / "up"))
        with pytest.raises(ScheduleError, match="outside"):
            _inside(str(w), "up/f")

    def test_a_link_loop_is_outside(self, tmp_path):
        from delfin.agent.schedules import ScheduleError
        from delfin.agent.watch_checks import _inside
        w = tmp_path / "w"
        w.mkdir()
        loop(w / "loop")
        with pytest.raises(ScheduleError, match="outside"):
            _inside(str(w), "loop")

    def test_a_link_out_past_path_max_is_outside(self, tmp_path):
        from delfin.agent.schedules import ScheduleError
        from delfin.agent.watch_checks import _inside
        w, out = tmp_path / "w", tmp_path / "out"
        w.mkdir()
        out.mkdir()
        with link_out_past_path_max(w, out) as name:
            with pytest.raises(ScheduleError, match="outside"):
                _inside(str(w), _rel(name, w))


# ---------------------------------------------------------------------------
# shell_reach.ephemeral_sink
# ---------------------------------------------------------------------------

class TestEphemeralSink:
    @pytest.fixture
    def scratch(self, tmp_path, monkeypatch):
        from delfin.agent import api_client as ac
        s = tmp_path / "scratch"
        s.mkdir()
        monkeypatch.setattr(ac, "_BASH_SCRATCH_PREFIXES",
                            (str(s) + "/", "/dev/"))
        monkeypatch.setattr(ac, "_BASH_SCRATCH_EXACT", frozenset())
        return s

    def test_plain_answers_hold(self, scratch, tmp_path):
        from delfin.agent.shell_reach import ephemeral_sink
        ws = tmp_path / "ws"
        ws.mkdir()
        assert ephemeral_sink(str(scratch / "f"), ws) is True
        assert ephemeral_sink(str(scratch), ws) is True
        assert ephemeral_sink(str(ws / "f"), ws) is False
        assert ephemeral_sink("/dev/null", ws) is True
        os.symlink(str(ws), str(scratch / "toward_ws"))
        assert ephemeral_sink(str(scratch / "toward_ws" / "f"), ws) is False
        # a workspace in scratch: nothing there is a sink
        assert ephemeral_sink(str(scratch / "f"), scratch / "w") is False

    def test_a_link_loop_is_no_sink(self, scratch, tmp_path):
        from delfin.agent.shell_reach import ephemeral_sink
        loop(scratch / "loop")
        assert ephemeral_sink(str(scratch / "loop"), tmp_path) is False
        assert ephemeral_sink(str(scratch / "loop" / "f"), tmp_path) is False

    def test_a_link_out_past_path_max_is_no_sink(self, scratch, tmp_path):
        from delfin.agent.shell_reach import ephemeral_sink
        ws = tmp_path / "ws"
        ws.mkdir()
        with link_out_past_path_max(scratch, ws) as name:
            assert ephemeral_sink(name, ws) is False

    def test_a_workspace_whose_place_is_unknown_revokes_the_sink(
            self, scratch, tmp_path):
        # The inner check REVOKES the grant (a workspace in scratch), so a
        # workspace that cannot be placed may lie in scratch: no sink.
        from delfin.agent.shell_reach import ephemeral_sink
        ws = loop(tmp_path / "wsloop")
        assert ephemeral_sink(str(scratch / "f"), ws) is False


# ---------------------------------------------------------------------------
# exchange.contains
# ---------------------------------------------------------------------------

class TestExchangeContains:
    @pytest.fixture
    def room(self, tmp_path, monkeypatch):
        from delfin.agent import exchange
        r = tmp_path / "repo" / ".delfin" / "handover"
        r.mkdir(parents=True)
        monkeypatch.setattr(exchange, "directory_for",
                            lambda ws, create=True: r)
        return r

    def test_plain_answers_hold(self, room, tmp_path):
        from delfin.agent.exchange import contains
        assert contains(room / "note.md", tmp_path) is True
        assert contains(room, tmp_path) is True
        assert contains(tmp_path / "x", tmp_path) is False
        os.symlink(str(tmp_path), str(room / "out"))
        assert contains(room / "out" / "x", tmp_path) is False

    def test_a_link_loop_is_not_inside(self, room, tmp_path):
        from delfin.agent.exchange import contains
        loop(room / "loop")
        assert contains(room / "loop", tmp_path) is False

    def test_a_link_out_past_path_max_is_not_inside(self, room, tmp_path):
        from delfin.agent.exchange import contains
        out = tmp_path / "out"
        out.mkdir()
        with link_out_past_path_max(room, out) as name:
            assert contains(name, tmp_path) is False


# ---------------------------------------------------------------------------
# artifact_check._own (inside _browser_errors): a page's own resources
# ---------------------------------------------------------------------------

class TestArtifactOwnResources:
    """The headless check aborts a request outside the page's directory
    and then reports nothing (the page reached out). A fake browser asks
    the route handler for each URL and logs one console error."""

    @pytest.fixture
    def browser(self, monkeypatch):
        urls: list[str] = []

        class Route:
            def __init__(self, url):
                self.request = types.SimpleNamespace(url=url)

            def continue_(self):
                pass

            def abort(self):
                pass

        class Page:
            def __init__(self, ctx):
                self.ctx, self.handlers = ctx, {}

            def on(self, ev, fn):
                self.handlers[ev] = fn

            def goto(self, *_a, **_k):
                for u in urls:
                    self.ctx.route_fn(Route(u))
                self.handlers["console"](
                    types.SimpleNamespace(type="error", text="boom"))

            def wait_for_timeout(self, _ms):
                pass

        class Ctx:
            def route(self, _pat, fn):
                self.route_fn = fn

            def new_page(self):
                return Page(self)

        class Browser:
            def new_context(self, **_k):
                return Ctx()

            def close(self):
                pass

        class PW:
            chromium = types.SimpleNamespace(launch=lambda **_k: Browser())

            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

        api = types.ModuleType("playwright.sync_api")
        api.sync_playwright = lambda: PW()
        pkg = types.ModuleType("playwright")
        pkg.sync_api = api
        monkeypatch.setitem(sys.modules, "playwright", pkg)
        monkeypatch.setitem(sys.modules, "playwright.sync_api", api)
        return urls

    def _page(self, tmp_path):
        d = tmp_path / "site"
        d.mkdir()
        page = d / "index.html"
        page.write_text("<html></html>", encoding="utf-8")
        return d, page

    def test_plain_answers_hold(self, browser, tmp_path):
        from delfin.agent.artifact_check import _browser_errors
        d, page = self._page(tmp_path)
        (d / "a.js").write_text("", encoding="utf-8")
        browser[:] = [(d / "a.js").as_uri(), "data:x"]
        assert _browser_errors(page) != []
        browser[:] = [(tmp_path / "b.js").as_uri()]
        assert _browser_errors(page) == []
        browser[:] = ["https://example.org/x.js"]
        assert _browser_errors(page) == []

    def test_a_looping_resource_is_not_the_page_s_own(self, browser,
                                                       tmp_path):
        from delfin.agent.artifact_check import _browser_errors
        d, page = self._page(tmp_path)
        loop(d / "loop.js")
        browser[:] = [(d / "loop.js").as_uri()]
        assert _browser_errors(page) == []

    def test_a_resource_linked_out_past_path_max_is_not_own(
            self, browser, tmp_path):
        from delfin.agent.artifact_check import _browser_errors
        d, page = self._page(tmp_path)
        out = tmp_path / "out"
        out.mkdir()
        with link_out_past_path_max(d, out) as name:
            browser[:] = ["file://" + name]
            assert _browser_errors(page) == []


# ---------------------------------------------------------------------------
# automations.get_automation
# ---------------------------------------------------------------------------

class TestGetAutomation:
    @pytest.fixture
    def store(self, tmp_path, monkeypatch):
        from delfin.agent import automations
        s = tmp_path / "store"
        s.mkdir()
        monkeypatch.setattr(automations, "_automations_dir", lambda: s)
        return s

    def test_plain_answers_hold(self, store, tmp_path):
        from delfin.agent.automations import get_automation
        (store / "good").mkdir()
        (store / "good" / "version").write_text("3", encoding="utf-8")
        got = get_automation("good")
        assert got is not None and got.version == 3
        assert get_automation("none") is None
        (tmp_path / "planted").mkdir()
        os.symlink(str(tmp_path / "planted"), str(store / "linked"))
        assert get_automation("linked") is None

    def test_a_dir_linked_out_past_path_max_is_not_one(self, store,
                                                        tmp_path):
        from delfin.agent.automations import get_automation
        planted = tmp_path / "planted"
        planted.mkdir()
        with short_link_out(store, planted) as name:
            os.symlink(name, str(store / "evil"))
            assert (store / "evil").is_dir()
            assert get_automation("evil") is None

    def test_a_looping_name_is_not_one(self, store):
        from delfin.agent.automations import get_automation
        loop(store / "loop")
        assert get_automation("loop") is None


# ---------------------------------------------------------------------------
# bug_report._resolve_referenced
# ---------------------------------------------------------------------------

class TestBugReportReferenced:
    def test_plain_answers_hold(self, tmp_path, monkeypatch):
        from delfin.agent.bug_report import _resolve_referenced
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "a.py").write_text("x", encoding="utf-8")
        (tmp_path / "secret").write_text("k", encoding="utf-8")
        monkeypatch.chdir(ws)
        assert _resolve_referenced("a.py", ws) == ((ws / "a.py"), "workspace")
        assert _resolve_referenced("../secret", ws) == (
            None, "outside-workspace")
        assert _resolve_referenced("missing.py", ws) == (None, "")
        assert _resolve_referenced("../missing", ws) == (None, "")
        os.symlink(str(tmp_path / "secret"), str(ws / "s"))
        assert _resolve_referenced("s", ws) == (None, "outside-workspace")

    def test_a_file_linked_out_past_path_max_is_outside(
            self, tmp_path, monkeypatch):
        from delfin.agent.bug_report import _resolve_referenced
        ws = tmp_path / "ws"
        ws.mkdir()
        secret = tmp_path / "secret"
        secret.write_text("k", encoding="utf-8")
        monkeypatch.chdir(ws)
        with short_link_out(ws, secret) as name:
            assert _resolve_referenced(_rel(name, ws), ws) == (
                None, "outside-workspace")

    def test_a_looping_name_is_not_bundled(self, tmp_path, monkeypatch):
        from delfin.agent.bug_report import _resolve_referenced
        ws = tmp_path / "ws"
        ws.mkdir()
        monkeypatch.chdir(ws)
        loop(ws / "loop")
        path, _via = _resolve_referenced("loop", ws)
        assert path is None


# ---------------------------------------------------------------------------
# patch_apply._apply_python
# ---------------------------------------------------------------------------

def _new_file_diff(rel: str) -> str:
    return f"--- /dev/null\n+++ b/{rel}\n@@ -0,0 +1 @@\n+hello\n"


class TestApplyPython:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.patch_apply import _apply_python
        ws = tmp_path / "ws"
        ws.mkdir()
        res = _apply_python(ws, _new_file_diff("new.txt"), check_only=False)
        assert res["status"] == "ok", res
        assert (ws / "new.txt").read_text(encoding="utf-8") == "hello"
        os.symlink(str(tmp_path), str(ws / "up"))
        res = _apply_python(ws, _new_file_diff("up/x.txt"), check_only=True)
        assert res["status"] == "check_failed"
        assert "escapes workspace" in res["error"]

    def test_a_looping_target_escapes(self, tmp_path):
        from delfin.agent.patch_apply import _apply_python
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "loop")
        res = _apply_python(ws, _new_file_diff("loop"), check_only=False)
        assert res["status"] == "check_failed", res
        assert res["error"] == "path escapes workspace: loop"
        assert os.path.islink(ws / "loop")

    def test_a_target_linked_out_past_path_max_escapes(self, tmp_path):
        from delfin.agent.patch_apply import _apply_python
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        with link_out_past_path_max(ws, out, tail="x.txt") as name:
            rel = _rel(name, ws)
            res = _apply_python(ws, _new_file_diff(rel), check_only=True)
            assert res["status"] == "check_failed", res
            assert res["error"] == f"path escapes workspace: {rel}"


# ---------------------------------------------------------------------------
# project_introspect._scan_manifests
# ---------------------------------------------------------------------------

class TestScanManifests:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.agent.project_introspect import _scan_manifests
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "requirements.txt").write_text("numpy\n", encoding="utf-8")
        out = _scan_manifests(ws)
        assert out["requirements.txt"]["packages"] == ["numpy"]
        (tmp_path / "x.txt").write_text("evil\n", encoding="utf-8")
        (ws / "requirements.txt").unlink()
        os.symlink(str(tmp_path / "x.txt"), str(ws / "requirements.txt"))
        info = _scan_manifests(ws)["requirements.txt"]
        assert info.get("outside_workspace") is True
        assert "packages" not in info
        (ws / "requirements.txt").unlink()
        (ws / "real.txt").write_text("rdkit\n", encoding="utf-8")
        os.symlink(str(ws / "real.txt"), str(ws / "requirements.txt"))
        assert _scan_manifests(ws)["requirements.txt"]["packages"] == [
            "rdkit"]
        (ws / "requirements.txt").unlink()
        os.symlink(str(ws / "gone.txt"), str(ws / "requirements.txt"))
        assert _scan_manifests(ws)["requirements.txt"] == {"present": False}

    def test_a_manifest_linked_out_past_path_max_is_not_read(self,
                                                              tmp_path):
        from delfin.agent.project_introspect import _scan_manifests
        ws = tmp_path / "ws"
        ws.mkdir()
        evil = tmp_path / "x.txt"
        evil.write_text("evil\n", encoding="utf-8")
        with short_link_out(ws, evil) as name:
            os.symlink(name, str(ws / "requirements.txt"))
            info = _scan_manifests(ws)["requirements.txt"]
            assert info.get("outside_workspace") is True
            assert "packages" not in info

    def test_a_looping_manifest_is_not_read(self, tmp_path):
        from delfin.agent.project_introspect import _scan_manifests
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "requirements.txt")
        assert "packages" not in _scan_manifests(ws)["requirements.txt"]


# ---------------------------------------------------------------------------
# project_memory.discover_project_memory_files
# ---------------------------------------------------------------------------

class TestProjectMemoryFiles:
    def _names(self, ws):
        from delfin.agent.project_memory import discover_project_memory_files
        return [p for p in discover_project_memory_files(ws)
                if str(p).startswith(str(ws))]

    def test_plain_answers_hold(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "AGENTS.md").write_text("rules", encoding="utf-8")
        assert self._names(ws) == [ws / "AGENTS.md"]
        (tmp_path / "key").write_text("k", encoding="utf-8")
        (ws / "AGENTS.md").unlink()
        os.symlink(str(tmp_path / "key"), str(ws / "AGENTS.md"))
        assert self._names(ws) == []

    def test_a_file_linked_out_past_path_max_is_not_loaded(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        key = tmp_path / "key"
        key.write_text("k", encoding="utf-8")
        with short_link_out(ws, key) as name:
            os.symlink(name, str(ws / "AGENTS.md"))
            assert (ws / "AGENTS.md").is_file()
            assert self._names(ws) == []

    def test_a_looping_file_is_not_loaded(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "AGENTS.md")
        assert self._names(ws) == []


# ---------------------------------------------------------------------------
# prompt_loader._gather_memory_entries
# ---------------------------------------------------------------------------

class TestGatherMemoryEntries:
    def _gather(self, base):
        from delfin.agent.prompt_loader import PromptLoader
        loader = PromptLoader.__new__(PromptLoader)
        return loader._gather_memory_entries(base, "")

    def _store(self, tmp_path, rel):
        base = tmp_path / "mem"
        base.mkdir()
        (base / "MEMORY.md").write_text(f"- [Note]({rel})\n",
                                        encoding="utf-8")
        return base

    def test_plain_answers_hold(self, tmp_path):
        base = self._store(tmp_path, "note.md")
        (base / "note.md").write_text("inside body", encoding="utf-8")
        _idx, entries = self._gather(base)
        assert [e[2] for e in entries] == ["inside body"]
        (tmp_path / "out.md").write_text("outside body", encoding="utf-8")
        base2 = tmp_path / "m2"
        base2.mkdir()
        (base2 / "MEMORY.md").write_text("- [N](../out.md)\n",
                                         encoding="utf-8")
        assert self._gather(base2)[1] == []

    def test_a_file_linked_out_past_path_max_is_not_read(self, tmp_path):
        base = self._store(tmp_path, "evil.md")
        out = tmp_path / "out.md"
        out.write_text("outside body", encoding="utf-8")
        with short_link_out(base, out) as name:
            os.symlink(name, str(base / "evil.md"))
            assert self._gather(base)[1] == []

    def test_a_looping_file_is_not_read(self, tmp_path):
        base = self._store(tmp_path, "loop.md")
        loop(base / "loop.md")
        assert self._gather(base)[1] == []
