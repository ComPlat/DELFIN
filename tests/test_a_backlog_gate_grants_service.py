"""Granting containment gates of the service, swarm and remote modules
decide through ``delfin.common.paths.is_within``.

Each gate below grants something to a path inside its root: a file of a
revision written under the export, a completion offered, a worktree
merged, a test cell counted as the branch's proof, a file read for the
import check, a file wait registered, a folder served by Voila, a socket
connected, a file copied into a bundle, a key file accepted, a folder sent
to a cluster. A path whose place cannot be told -- a link loop, a link
``realpath`` stops following past PATH_MAX, a component too long to be
inspected -- is not inside, so the gate refuses it by its own check.
``realpath``/``resolve`` kept each of them where it sits and called it
inside.
"""
from __future__ import annotations

import asyncio
import os
from pathlib import Path

import pytest

from _containment_rig import link_out_past_path_max, loop, short_name_back_in

#: A name longer than NAME_MAX: ``readlink`` answers ENAMETOOLONG, so it may
#: be a link; ``realpath`` keeps it as written and lets the next ``..``
#: remove it.
LONG = "x" * 300


# ---------------------------------------------------------------------------
# quality.export_rev: a blob is written only strictly inside the export
# ---------------------------------------------------------------------------

class TestExportRev:
    def _export(self, monkeypatch, tmp_path, blobs, dest):
        from delfin.agent import quality
        monkeypatch.setattr(quality, "rev_blobs", lambda repo, rev: blobs)
        return quality.export_rev(tmp_path, "HEAD", dest)

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        dest = tmp_path / "dest"
        self._export(monkeypatch, tmp_path, [("a/b.txt", b"x")], dest)
        assert (dest / "a" / "b.txt").read_bytes() == b"x"
        with pytest.raises(ValueError, match="leaves the export"):
            self._export(monkeypatch, tmp_path, [("../y", b"x")], dest)
        assert not (tmp_path / "y").exists()

    def test_a_looping_blob_path_leaves_the_export(self, monkeypatch,
                                                  tmp_path):
        dest = tmp_path / "dest"
        dest.mkdir()
        loop(dest / "loop")
        with pytest.raises(ValueError, match="leaves the export"):
            self._export(monkeypatch, tmp_path, [("loop/x", b"x")], dest)

    def test_a_link_out_past_path_max_leaves_the_export(self, monkeypatch,
                                                        tmp_path):
        dest, out = tmp_path / "dest", tmp_path / "out"
        dest.mkdir()
        out.mkdir()
        with link_out_past_path_max(dest, out) as name:
            rel = name[len(str(dest)) + 1:]
            with pytest.raises(ValueError, match="leaves the export"):
                self._export(monkeypatch, tmp_path, [(rel, b"x")], dest)
        assert list(out.iterdir()) == []


# ---------------------------------------------------------------------------
# the two @-completers: nothing is offered from where the place is unknown
# ---------------------------------------------------------------------------

def _repl(fragment, ws):
    from delfin.agent.repl_commands import complete_path
    return complete_path(fragment, ws)


def _choices(fragment, ws):
    from delfin.agent.service.choices import complete_path
    return complete_path(fragment, ws)


@pytest.mark.parametrize("complete", [_repl, _choices])
class TestCompleters:
    def test_plain_answers_hold(self, complete, tmp_path):
        ws = tmp_path / "ws"
        (ws / "sub").mkdir(parents=True)
        (ws / "sub" / "abc.py").write_text("x", encoding="utf-8")
        (tmp_path / "secret").mkdir()
        (tmp_path / "secret" / "abc.key").write_text("x", encoding="utf-8")
        assert complete("sub/a", ws) == ["sub/abc.py"]
        assert complete("../secret/a", ws) == []
        os.symlink(str(tmp_path / "secret"), str(ws / "out"))
        assert complete("out/a", ws) == []

    def test_a_looping_folder_offers_nothing(self, complete, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "loop")
        assert complete("loop/a", ws) == []

    def test_a_link_out_past_path_max_offers_nothing(self, complete,
                                                     tmp_path):
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        (out / "abc.key").write_text("x", encoding="utf-8")
        with link_out_past_path_max(ws, out, tail="") as name:
            rel = name[len(str(ws)) + 1:]
            assert complete(rel + "/a", ws) == []

    def test_a_component_too_long_to_inspect_offers_nothing(self, complete,
                                                            tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "abc.py").write_text("x", encoding="utf-8")
        assert complete(f"{LONG}/../a", ws) == []


# ---------------------------------------------------------------------------
# bridge: a phone merge stays in the phone folder; a person's own tree
# ---------------------------------------------------------------------------

class TestBridgeMerge:
    def _merge(self, tmp_path, path):
        from delfin.agent.service.bridge import Bridge
        b = Bridge.__new__(Bridge)
        root = tmp_path / "phone"
        asked = []
        b._workspaces_root = lambda: str(root)

        async def _request(method, params):
            asked.append(params)
            return {"merged": True}
        b._request = _request
        return asyncio.run(b._cmd_merge({"path": str(path)})), asked

    def test_plain_answers_hold(self, tmp_path):
        (tmp_path / "phone" / "wt").mkdir(parents=True)
        reply, asked = self._merge(tmp_path, tmp_path / "phone" / "wt")
        assert reply == {"ok": True, "merged": True}
        assert asked == [{"path": os.path.realpath(
            str(tmp_path / "phone" / "wt"))}]
        (tmp_path / "other").mkdir()
        reply, asked = self._merge(tmp_path, tmp_path / "other")
        assert "error" in reply and asked == []

    def test_a_looping_path_is_not_merged(self, tmp_path):
        (tmp_path / "phone").mkdir()
        lp = loop(tmp_path / "phone" / "loop")
        reply, asked = self._merge(tmp_path, lp)
        assert "error" in reply and asked == []

    def test_a_link_out_past_path_max_is_not_merged(self, tmp_path):
        (tmp_path / "phone").mkdir()
        (tmp_path / "owner").mkdir()
        with link_out_past_path_max(tmp_path / "phone",
                                    tmp_path / "owner") as name:
            reply, asked = self._merge(tmp_path, name)
        assert "error" in reply and asked == []


class TestBridgeOwnTree:
    def _own(self, monkeypatch, tmp_path, workspace, person=""):
        from delfin.agent.service.bridge import Bridge
        from delfin.messenger import people
        home = tmp_path / "account"
        monkeypatch.setattr(people, "account_home", lambda: home)
        monkeypatch.setattr(people, "home",
                            lambda name, *a, **k: home / "people" / name)
        b = Bridge.__new__(Bridge)
        b.person = person
        return b._in_own_tree(str(workspace))

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        acc = tmp_path / "account"
        (acc / "proj").mkdir(parents=True)
        (acc / "people" / "ann" / "w").mkdir(parents=True)
        (tmp_path / "else").mkdir()
        assert self._own(monkeypatch, tmp_path, acc / "proj") is True
        assert self._own(monkeypatch, tmp_path, acc) is True
        assert self._own(monkeypatch, tmp_path, acc / "people" / "ann") \
            is False
        assert self._own(monkeypatch, tmp_path, tmp_path / "else") is False
        assert self._own(monkeypatch, tmp_path, acc / "people" / "ann" / "w",
                         person="ann") is True
        assert self._own(monkeypatch, tmp_path, acc / "proj",
                         person="ann") is False

    def test_a_looping_workspace_is_not_own(self, monkeypatch, tmp_path):
        acc = tmp_path / "account"
        acc.mkdir()
        lp = loop(acc / "loop")
        assert self._own(monkeypatch, tmp_path, lp) is False

    def test_a_link_out_past_path_max_is_not_own(self, monkeypatch,
                                                 tmp_path):
        acc = tmp_path / "account"
        acc.mkdir()
        (tmp_path / "else").mkdir()
        with link_out_past_path_max(acc, tmp_path / "else") as name:
            assert self._own(monkeypatch, tmp_path, name) is False

    def test_a_looping_workspace_is_not_a_persons_own(self, monkeypatch,
                                                      tmp_path):
        ann = tmp_path / "account" / "people" / "ann"
        ann.mkdir(parents=True)
        lp = loop(ann / "loop")
        assert self._own(monkeypatch, tmp_path, lp, person="ann") is False

    def test_a_link_out_past_path_max_is_not_a_persons_own(self, monkeypatch,
                                                           tmp_path):
        ann = tmp_path / "account" / "people" / "ann"
        ann.mkdir(parents=True)
        (tmp_path / "else").mkdir()
        with link_out_past_path_max(ann, tmp_path / "else") as name:
            assert self._own(monkeypatch, tmp_path, name, person="ann") \
                is False

    def test_a_place_under_people_that_cannot_be_told_is_not_the_owners(
            self, monkeypatch, tmp_path):
        # The owner's tree leaves ~/people out: inside it REFUSES, so a
        # place that may lie there is not the owner's. The workspace sits
        # in the account textually (is_within grants it), and only the
        # people check cannot say: its root is a loop.
        acc = tmp_path / "account"
        (acc / "proj").mkdir(parents=True)
        loop(acc / "people")
        assert self._own(monkeypatch, tmp_path, acc / "proj") is False

    def test_a_short_name_into_people_is_not_the_owners(self, monkeypatch,
                                                         tmp_path):
        acc = tmp_path / "account"
        (acc / "people" / "ann").mkdir(parents=True)
        with short_name_back_in(acc, acc / "people" / "ann") as name:
            assert self._own(monkeypatch, tmp_path, name) is False


# ---------------------------------------------------------------------------
# land: a proof row's test cell names a file of the branch's own tree
# ---------------------------------------------------------------------------

class TestProofCell:
    def _why(self, tree, test):
        from delfin.agent.swarm.land import _proof_cell_refusal
        return _proof_cell_refusal(tree, test)

    def test_plain_answers_hold(self, tmp_path):
        tree = tmp_path / "tree"
        (tree / "tests").mkdir(parents=True)
        assert self._why(tree, "tests/test_x.py") == ""
        assert self._why(tree, "") == ""
        assert "leaves" in self._why(tree, "../x.py")
        assert "absolute" in self._why(tree, str(tmp_path / "x.py"))

    def test_a_looping_cell_proves_nothing(self, tmp_path):
        tree = tmp_path / "tree"
        tree.mkdir()
        loop(tree / "loop")
        assert self._why(tree, "loop/test_x.py") != ""

    def test_a_link_out_past_path_max_proves_nothing(self, tmp_path):
        tree = tmp_path / "tree"
        tree.mkdir()
        (tmp_path / "harness").mkdir()
        with link_out_past_path_max(tree, tmp_path / "harness",
                                    "test_x.py") as name:
            assert "leaves" in self._why(tree, name[len(str(tree)) + 1:])

    def test_a_component_too_long_to_inspect_proves_nothing(self, tmp_path):
        tree = tmp_path / "tree"
        tree.mkdir()
        assert "leaves" in self._why(tree, f"{LONG}/../test_x.py")


# ---------------------------------------------------------------------------
# turn_verification._read: a workspace file, strictly inside, is read
# ---------------------------------------------------------------------------

class TestTurnVerificationRead:
    def _read(self, ws, rel):
        from delfin.agent.turn_verification import TurnVerification
        return TurnVerification(workspace=str(ws))._read(rel)

    def test_plain_answers_hold(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "a.py").write_text("import x\n", encoding="utf-8")
        (tmp_path / "s.py").write_text("secret", encoding="utf-8")
        assert self._read(ws, "a.py") == "import x\n"
        assert self._read(ws, "../s.py") == ""

    def test_a_looping_file_is_not_read(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "loop")
        assert self._read(ws, "loop/a.py") == ""

    def test_a_link_out_past_path_max_is_not_read(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(ws, tmp_path / "o", "s.py") as name:
            assert self._read(ws, name[len(str(ws)) + 1:]) == ""

    def test_a_component_too_long_to_inspect_is_not_read(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "a.py").write_text("import x\n", encoding="utf-8")
        assert self._read(ws, f"{LONG}/../a.py") == ""


# ---------------------------------------------------------------------------
# wait_registry: a file wait stays inside the session's workspace
# ---------------------------------------------------------------------------

class TestFileWait:
    def _resolve(self, monkeypatch, ws, raw):
        from delfin.agent.wait_registry import _resolve_workspace_path
        monkeypatch.chdir(ws)
        return _resolve_workspace_path(raw)

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        assert self._resolve(monkeypatch, ws, "out/done.txt") == \
            ws.resolve() / "out" / "done.txt"
        os.symlink(str(tmp_path), str(ws / "up"))
        with pytest.raises(ValueError, match="escapes"):
            self._resolve(monkeypatch, ws, "up/x")

    def test_a_looping_wait_escapes(self, monkeypatch, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "loop")
        with pytest.raises(ValueError, match="escapes"):
            self._resolve(monkeypatch, ws, "loop/x")

    def test_a_link_out_past_path_max_escapes(self, monkeypatch, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(ws, tmp_path / "o") as name:
            with pytest.raises(ValueError, match="escapes"):
                self._resolve(monkeypatch, ws, name[len(str(ws)) + 1:])


# ---------------------------------------------------------------------------
# cli_voila: the cwd is served only when it lies strictly inside the home
# ---------------------------------------------------------------------------

class TestVoilaRoot:
    def _root(self, monkeypatch, tmp_path, cwd):
        from delfin import cli_voila
        cache = tmp_path / "cache"
        cache.mkdir(exist_ok=True)
        monkeypatch.delenv("DELFIN_VOILA_ROOT_DIR", raising=False)
        monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
        monkeypatch.setattr(Path, "cwd", lambda: Path(cwd))
        monkeypatch.setattr(cli_voila, "_broad_roots", lambda: set())
        monkeypatch.setattr(cli_voila, "_secure_cache_dir",
                            lambda name: cache)
        try:
            return cli_voila._default_voila_root()
        except RuntimeError:  # Python < 3.13: resolve() raises on a loop
            return None

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        home = tmp_path / "home"
        (home / "proj").mkdir(parents=True)
        assert self._root(monkeypatch, tmp_path, home / "proj") == \
            (home / "proj").resolve()
        assert self._root(monkeypatch, tmp_path, home) == \
            (tmp_path / "cache").resolve()
        assert self._root(monkeypatch, tmp_path, tmp_path) == \
            (tmp_path / "cache").resolve()

    def test_a_looping_cwd_is_not_served(self, monkeypatch, tmp_path):
        home = tmp_path / "home"
        home.mkdir()
        lp = loop(home / "loop")
        got = self._root(monkeypatch, tmp_path, lp)
        assert got in (None, (tmp_path / "cache").resolve())

    def test_a_cwd_past_path_max_is_not_served(self, monkeypatch, tmp_path):
        home = tmp_path / "home"
        home.mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(home, tmp_path / "o", "") as name:
            assert self._root(monkeypatch, tmp_path, name) == \
                (tmp_path / "cache").resolve()


# ---------------------------------------------------------------------------
# activation.ask_dashboard: the endpoint lies in the person's runtime dir
# ---------------------------------------------------------------------------

class TestDashboardEndpoint:
    def _ask(self, monkeypatch, endpoint, within):
        from delfin.messenger import activation
        monkeypatch.setattr(activation, "record",
                            lambda sid, directory=None: {"endpoint": endpoint})
        return activation.ask_dashboard("s1", "ping", {}, within=within)

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        run = tmp_path / "run"
        run.mkdir()
        with pytest.raises(ValueError, match="outside"):
            self._ask(monkeypatch, str(tmp_path / "x.sock"), run)
        # inside: the gate lets it through to the (absent) socket
        with pytest.raises(OSError):
            self._ask(monkeypatch, str(run / "x.sock"), run)

    def test_a_looping_endpoint_is_refused(self, monkeypatch, tmp_path):
        run = tmp_path / "run"
        run.mkdir()
        lp = loop(run / "x.sock")
        with pytest.raises(ValueError, match="outside"):
            self._ask(monkeypatch, str(lp), run)

    def test_a_link_out_past_path_max_is_refused(self, monkeypatch,
                                                 tmp_path):
        run = tmp_path / "run"
        run.mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(run, tmp_path / "o", "x.sock") as name:
            with pytest.raises(ValueError, match="outside"):
                self._ask(monkeypatch, name, run)


# ---------------------------------------------------------------------------
# repro_bundle._inside_run: an input path stays inside the run folder
# ---------------------------------------------------------------------------

class TestReproInput:
    def _inside(self, run, rel):
        from delfin.repro_bundle import _inside_run
        return _inside_run(run, rel)

    def test_plain_answers_hold(self, tmp_path):
        run = tmp_path / "run"
        (run / "in").mkdir(parents=True)
        assert self._inside(run, "in/a.inp") == run / "in" / "a.inp"
        with pytest.raises(RuntimeError, match="leaves"):
            self._inside(run, "../x")

    def test_a_looping_run_folder_exports_nothing(self, tmp_path):
        run = loop(tmp_path / "run")
        with pytest.raises(RuntimeError, match="does not resolve"):
            self._inside(run, "a.inp")

    def test_a_link_out_past_path_max_exports_nothing(self, tmp_path):
        run = tmp_path / "run"
        run.mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(run, tmp_path / "o", "a.inp") as name:
            # Python < 3.13: is_symlink() raises ENAMETOOLONG first
            with pytest.raises((RuntimeError, OSError)):
                self._inside(run, name[len(str(run)) + 1:])


# ---------------------------------------------------------------------------
# clusters._files_out_of_reach: key files lie where no agent route writes
# ---------------------------------------------------------------------------

class TestFilesOutOfReach:
    @pytest.fixture(autouse=True)
    def _ctun(self):
        pytest.importorskip("cluster_tunnel")

    def _problems(self, monkeypatch, tmp_path, path):
        from delfin.remote import clusters
        state = tmp_path / "state"
        state.mkdir(exist_ok=True)
        monkeypatch.setattr(clusters, "state_dirs",
                            lambda: [str(state.resolve())])
        monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
        try:
            from cluster_tunnel import wsl as ctun_wsl
            monkeypatch.setattr(ctun_wsl, "enabled", lambda: False)
        except Exception:
            pass
        return clusters._files_out_of_reach([("key", str(path))])

    def test_plain_answers_hold(self, monkeypatch, tmp_path):
        (tmp_path / "home" / ".ssh").mkdir(parents=True)
        assert self._problems(monkeypatch, tmp_path,
                              tmp_path / "state" / "k") == []
        assert self._problems(monkeypatch, tmp_path,
                              tmp_path / "home" / ".ssh" / "id") == []
        assert "outside" in self._problems(monkeypatch, tmp_path,
                                           tmp_path / "k")[0]

    def test_a_looping_key_path_is_a_problem(self, monkeypatch, tmp_path):
        (tmp_path / "state").mkdir()
        lp = loop(tmp_path / "state" / "k")
        assert len(self._problems(monkeypatch, tmp_path, lp)) == 1

    def test_a_link_out_past_path_max_is_a_problem(self, monkeypatch,
                                                   tmp_path):
        (tmp_path / "state").mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(tmp_path / "state", tmp_path / "o",
                                    "k") as name:
            assert len(self._problems(monkeypatch, tmp_path, name)) == 1


# ---------------------------------------------------------------------------
# remote/jobs._job: a job folder lies strictly inside the workspace
# ---------------------------------------------------------------------------

class TestJobFolder:
    @pytest.fixture(autouse=True)
    def _ctun(self):
        pytest.importorskip("cluster_tunnel")

    def _job(self, ws, folder):
        from delfin.remote import jobs
        return jobs._job(ws.resolve(), {"folder": str(folder)},
                         lambda *a, **k: None, 1)

    def test_plain_answers_hold(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (tmp_path / "other").mkdir()
        job, why = self._job(ws, tmp_path / "other")
        assert job is None and "not a folder inside" in why
        job, why = self._job(ws, ws)
        assert job is None and "not a folder inside" in why

    def test_a_looping_folder_is_refused(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        lp = loop(ws / "loop")
        job, why = self._job(ws, lp)
        assert job is None and why

    def test_a_link_out_past_path_max_is_refused(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        (tmp_path / "o").mkdir()
        with link_out_past_path_max(ws, tmp_path / "o", "") as name:
            job, why = self._job(ws, name)
        assert job is None and why
