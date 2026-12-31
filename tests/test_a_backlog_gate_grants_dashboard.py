"""Granting containment gates of the dashboard, the document server and the
Gibbs discovery answer through ``delfin.common.paths.is_within``.

Each gate below GRANTS something to a path inside its root (a read, an
upload, an entry in the explorer, a write to the index). A path whose
place cannot be told is outside for such a gate. Two such paths, measured
on Python 3.11 and 3.13:

* a link loop inside the root: ``Path.resolve`` keeps it where it sits on
  3.13 (inside) and raises ``RuntimeError`` on 3.11;
* a SHORT name inside the root whose link chain expands past PATH_MAX and
  whose last link leads out: ``realpath`` stops following there and reads
  it inside, the kernel opens the file outside (:func:`short_name_out`).

Where a gate then uses only the resolved value (a read of the realpath
answer), neither path reaches anything outside; there the face of the
check is pinned with a simulated case-folding file system
(:func:`folding`), on which the refusing face would call a case variant
the text puts outside "inside".
"""
from __future__ import annotations

import ast
import os
import zipfile
from contextlib import contextmanager
from pathlib import Path

import pytest

from _containment_rig import chain, deep, loop

HERE = Path(__file__).resolve().parent.parent


@contextmanager
def short_name_out(root: Path, target: Path):
    """``root/A/SEG^11/L``: ``A`` -> ``root/SEG^11``, eleven more SEG levels
    below it, then ``L`` -> ``target``. Shorter than PATH_MAX; ``realpath``
    gives up past PATH_MAX and reads it under ``root``; the kernel opens
    ``target``."""
    with deep(root, 22) as (fd, made):
        os.symlink(str(target), "L", dir_fd=fd)
        made.append("L")
        os.symlink(str(root / chain(11)), str(root / "A"))
        rel = f"A/{chain(11)}/L"
        name = f"{root}/{rel}"
        try:
            assert len(name) < 4096
            assert os.stat(name).st_ino == os.stat(str(target)).st_ino
            assert os.path.realpath(name).startswith(str(root) + "/")
            yield rel
        finally:
            os.unlink(str(root / "A"))


@pytest.fixture
def folding(monkeypatch, tmp_path):
    """``os.stat`` folds case below ``tmp_path`` the way APFS/NTFS do."""
    real_stat = os.stat
    cut = len(str(tmp_path))

    def folding_stat(p, *a, **k):
        text = os.fspath(p)
        if isinstance(text, str) and text.startswith(str(tmp_path)):
            text = text[:cut] + text[cut:].lower()
        return real_stat(text, *a, **k)

    monkeypatch.setattr(os, "stat", folding_stat)


# ---------------------------------------------------------------------------
# chat_artifacts._files_named_in_answer: a file the answer names is shown
# ---------------------------------------------------------------------------

class TestFilesNamedInAnswer:
    def _named(self, text, ws):
        from delfin.dashboard.chat_artifacts import _files_named_in_answer
        return _files_named_in_answer(text, ws)

    def test_plain_answers_hold(self, tmp_path):
        ws, out = tmp_path / "ws", tmp_path / "out"
        ws.mkdir()
        out.mkdir()
        (ws / "a.csv").write_text("x", encoding="utf-8")
        (out / "b.csv").write_text("x", encoding="utf-8")
        os.symlink(str(out / "b.csv"), str(ws / "b.csv"))
        assert self._named("see a.csv and b.csv", ws) == [ws.resolve() / "a.csv"]

    def test_a_looping_name_is_not_shown(self, tmp_path):
        ws = tmp_path / "ws"
        ws.mkdir()
        loop(ws / "l.csv")
        assert self._named("see l.csv", ws) == []

    def test_a_case_variant_outside_by_text_is_not_shown(self, tmp_path,
                                                         folding):
        ws = tmp_path / "ws"
        ws.mkdir()
        (ws / "a.csv").write_text("x", encoding="utf-8")
        assert self._named("see ../WS/a.csv", ws) == []


# ---------------------------------------------------------------------------
# ketcher._member_target: where an archive member is written
# ---------------------------------------------------------------------------

class TestKetcherMemberTarget:
    def _target(self, root, tail):
        from delfin.dashboard.ketcher import _member_target
        return _member_target(root, zipfile.ZipInfo(tail), tail)

    def test_plain_answers_hold(self, tmp_path):
        from delfin.dashboard.ketcher import _UnsafeArchive
        root = tmp_path / "ed"
        root.mkdir()
        assert self._target(root, "a/b.js") == root.resolve() / "a" / "b.js"
        os.symlink(str(tmp_path), str(root / "out"))
        with pytest.raises(_UnsafeArchive, match="outside the editor"):
            self._target(root, "out/x.js")

    def test_a_looping_member_is_refused(self, tmp_path):
        from delfin.dashboard.ketcher import _UnsafeArchive
        root = tmp_path / "ed"
        root.mkdir()
        loop(root / "l")
        with pytest.raises(_UnsafeArchive, match="outside the editor"):
            self._target(root, "l/x.js")

    def test_a_short_name_out_past_path_max_is_refused(self, tmp_path):
        from delfin.dashboard.ketcher import _UnsafeArchive
        root, out = tmp_path / "ed", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        with short_name_out(root, out) as rel:
            with pytest.raises(_UnsafeArchive, match="outside the editor"):
                self._target(root, rel + "/x.js")


# ---------------------------------------------------------------------------
# tab_calculations_browser: three gates nested in create_tab
# ---------------------------------------------------------------------------

def _nested(name: str, root: Path):
    """The nested def ``name`` of tab_calculations_browser.create_tab, run
    from its own source with ``_calc_dir`` answering ``root``."""
    from delfin.common import paths
    from delfin.dashboard import upload_limits
    src = (HERE / "delfin/dashboard/tab_calculations_browser.py").read_text(
        encoding="utf-8")
    fn = next(n for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.FunctionDef) and n.name == name)
    ns = {"Path": Path, "os": os, "is_within": paths.is_within,
          "is_within_or_unknown": paths.is_within_or_unknown,
          "resolved_within": paths.resolved_within,
          "_calc_dir": lambda: root, "_upload_limits": upload_limits}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), "<nested>", "exec"),
         ns)
    return ns[name]


class TestCalcLinkLeavesRoot:
    def test_plain_answers_hold(self, tmp_path, monkeypatch):
        monkeypatch.delenv("DELFIN_BROWSER_FOLLOW_LINKS", raising=False)
        root = tmp_path / "calc"
        (root / "job").mkdir(parents=True)
        os.symlink(str(tmp_path), str(root / "out"))
        leaves = _nested("_calc_link_leaves_root", root)
        assert leaves(root / "job") is False
        assert leaves(root) is False
        assert leaves(root / "out") is True
        monkeypatch.setenv("DELFIN_BROWSER_FOLLOW_LINKS", "1")
        assert leaves(root / "out") is False

    def test_a_loop_leaves_the_root(self, tmp_path, monkeypatch):
        monkeypatch.delenv("DELFIN_BROWSER_FOLLOW_LINKS", raising=False)
        root = tmp_path / "calc"
        root.mkdir()
        loop(root / "l")
        assert _nested("_calc_link_leaves_root", root)(root / "l") is True

    def test_a_short_name_out_past_path_max_leaves(self, tmp_path,
                                                   monkeypatch):
        monkeypatch.delenv("DELFIN_BROWSER_FOLLOW_LINKS", raising=False)
        root, out = tmp_path / "calc", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        leaves = _nested("_calc_link_leaves_root", root)
        with short_name_out(root, out) as rel:
            assert leaves(root / rel) is True


class TestCalcReadStagedUpload:
    def test_plain_answers_hold(self, tmp_path):
        read = _nested("_calc_read_staged_upload_payload", tmp_path)
        batch = tmp_path / "batch"
        batch.mkdir()
        (batch / "a.xyz").write_bytes(b"1\n")
        assert read(batch, "a.xyz") == b"1\n"
        assert read(batch, "/a.xyz") == b"1\n"
        with pytest.raises(ValueError, match="escapes"):
            read(batch, "../x")
        with pytest.raises(ValueError, match="empty"):
            read(batch, "")
        with pytest.raises(FileNotFoundError):
            read(batch, "none.xyz")

    def test_a_looping_name_escapes(self, tmp_path):
        read = _nested("_calc_read_staged_upload_payload", tmp_path)
        batch = tmp_path / "batch"
        batch.mkdir()
        loop(batch / "l.xyz")
        with pytest.raises(ValueError, match="escapes"):
            read(batch, "l.xyz")

    def test_a_short_name_out_past_path_max_escapes(self, tmp_path):
        read = _nested("_calc_read_staged_upload_payload", tmp_path)
        batch, out = tmp_path / "batch", tmp_path / "out"
        batch.mkdir()
        out.mkdir()
        with short_name_out(batch, out) as rel:
            with pytest.raises(ValueError, match="escapes"):
                read(batch, rel + "/x.xyz")


class TestCalcResolveWithinRoot:
    def test_plain_answers_hold(self, tmp_path):
        root = tmp_path / "calc"
        (root / "a").mkdir(parents=True)
        within = _nested("_calc_resolve_within_root", root)
        assert within(root / "a" / "f") == root.resolve() / "a" / "f"
        assert within(root) == root.resolve()
        with pytest.raises(ValueError, match="inside explorer root"):
            within(tmp_path / "x")

    def test_a_loop_is_refused(self, tmp_path):
        root = tmp_path / "calc"
        root.mkdir()
        loop(root / "l")
        with pytest.raises(ValueError, match="inside explorer root"):
            _nested("_calc_resolve_within_root", root)(root / "l")

    def test_a_short_name_out_past_path_max_is_refused(self, tmp_path):
        root, out = tmp_path / "calc", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        within = _nested("_calc_resolve_within_root", root)
        with short_name_out(root, out) as rel:
            with pytest.raises(ValueError, match="inside explorer root"):
                within(root / rel / "f")


# ---------------------------------------------------------------------------
# tab_literature._resolve_literature_path
# ---------------------------------------------------------------------------

class TestLiteraturePath:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.dashboard.tab_literature import _resolve_literature_path
        root = tmp_path / "lit"
        (root / "p").mkdir(parents=True)
        assert _resolve_literature_path(root, "p") == root.resolve() / "p"
        assert _resolve_literature_path(root, "") == root.resolve()
        assert _resolve_literature_path(root, root / "p") == root.resolve() / "p"
        with pytest.raises(ValueError, match="inside literature root"):
            _resolve_literature_path(root, "../x")
        with pytest.raises(ValueError, match="inside literature root"):
            _resolve_literature_path(root, tmp_path)

    def test_a_loop_is_refused(self, tmp_path):
        from delfin.dashboard.tab_literature import _resolve_literature_path
        root = tmp_path / "lit"
        root.mkdir()
        loop(root / "l")
        with pytest.raises(ValueError, match="inside literature root"):
            _resolve_literature_path(root, "l")

    def test_a_short_name_out_past_path_max_is_refused(self, tmp_path):
        from delfin.dashboard.tab_literature import _resolve_literature_path
        root, out = tmp_path / "lit", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        with short_name_out(root, out) as rel:
            with pytest.raises(ValueError, match="inside literature root"):
                _resolve_literature_path(root, rel)


# ---------------------------------------------------------------------------
# doc_server.calc_indexer._metals_in: the geometry read for the index
# ---------------------------------------------------------------------------

GEOM = "2\n\nFe 0 0 0\nCl 0 0 2.2\n"


class TestMetalsIn:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.doc_server.calc_indexer import _metals_in
        f, out = tmp_path / "calc", tmp_path / "out"
        f.mkdir()
        out.mkdir()
        (f / "input.txt").write_text(GEOM, encoding="utf-8")
        (out / "g.xyz").write_text(GEOM, encoding="utf-8")
        os.symlink(str(out / "g.xyz"), str(f / "link.xyz"))
        assert _metals_in(f, {}) == ["Fe"]
        assert _metals_in(f, {"input_file": "link.xyz"}) is None

    def test_a_looping_geometry_is_not_read(self, tmp_path):
        from delfin.doc_server.calc_indexer import _metals_in
        f = tmp_path / "calc"
        f.mkdir()
        loop(f / "input.txt")
        assert _metals_in(f, {}) is None

    def test_a_short_name_out_past_path_max_is_not_read(self, tmp_path):
        from delfin.doc_server.calc_indexer import _metals_in
        f, out = tmp_path / "calc", tmp_path / "out"
        f.mkdir()
        out.mkdir()
        (out / "g.xyz").write_text(GEOM, encoding="utf-8")
        with short_name_out(f, out / "g.xyz") as rel:
            assert _metals_in(f, {"input_file": rel}) is None


# ---------------------------------------------------------------------------
# doc_server.indexer.shared_index_reason: a link out of the home is read-only
# ---------------------------------------------------------------------------

class TestSharedIndexReason:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.doc_server.indexer import shared_index_reason
        home, owner = tmp_path / "home", tmp_path / "owner"
        home.mkdir()
        owner.mkdir()
        (home / "own.json").write_text("{}", encoding="utf-8")
        (owner / "doc_index.json").write_text("{}", encoding="utf-8")
        assert shared_index_reason(home / "own.json", home) == ""
        os.symlink(str(home / "own.json"), str(home / "in.json"))
        assert shared_index_reason(home / "in.json", home) == ""
        os.symlink(str(owner / "doc_index.json"), str(home / "idx.json"))
        assert "read-only" in shared_index_reason(home / "idx.json", home)

    def test_a_looping_index_is_not_written(self, tmp_path):
        from delfin.doc_server.indexer import shared_index_reason
        home = tmp_path / "home"
        home.mkdir()
        loop(home / "idx.json")
        assert shared_index_reason(home / "idx.json", home) != ""

    def test_a_link_out_past_path_max_is_read_only(self, tmp_path):
        from delfin.doc_server.indexer import shared_index_reason
        home, owner = tmp_path / "home", tmp_path / "owner"
        home.mkdir()
        owner.mkdir()
        (owner / "doc_index.json").write_text("{}", encoding="utf-8")
        with short_name_out(home, owner / "doc_index.json") as rel:
            os.symlink(str(home / rel), str(home / "idx.json"))
            assert "read-only" in shared_index_reason(home / "idx.json", home)


# ---------------------------------------------------------------------------
# gibbs_profile.discover: outputs read, include folders admitted
# ---------------------------------------------------------------------------

class TestGibbsOutputs:
    def _found(self, root):
        from delfin.gibbs_profile.discover import _outputs
        skipped: list = []
        return [p.name for p in _outputs(root, (), skipped)], skipped

    def test_plain_answers_hold(self, tmp_path):
        root, out = tmp_path / "root", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        (root / "a.out").write_text("x", encoding="utf-8")
        (out / "b.out").write_text("x", encoding="utf-8")
        os.symlink(str(out / "b.out"), str(root / "b.out"))
        found, skipped = self._found(root)
        assert found == ["a.out"]
        assert any("links outside" in why for _p, why in skipped)

    def test_a_looping_output_is_skipped(self, tmp_path):
        root = tmp_path / "root"
        root.mkdir()
        loop(root / "l.out")
        found, skipped = self._found(root)
        assert found == []
        assert any("links outside" in why for _p, why in skipped)

    def test_an_output_out_past_path_max_is_skipped(self, tmp_path):
        root, out = tmp_path / "root", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        (out / "b.out").write_text("x", encoding="utf-8")
        with short_name_out(root, out / "b.out") as rel:
            os.symlink(str(root / rel), str(root / "b.out"))
            found, _skipped = self._found(root)
            assert "b.out" not in found


class TestGibbsInclude:
    def test_plain_answers_hold(self, tmp_path):
        from delfin.gibbs_profile.discover import GibbsProfileError, discover
        root = tmp_path / "root"
        (root / "sub").mkdir(parents=True)
        (tmp_path / "out").mkdir()
        assert discover(root, include=["sub"]) == []
        os.symlink(str(tmp_path / "out"), str(root / "ext"))
        with pytest.raises(GibbsProfileError, match="outside the root"):
            discover(root, include=["ext"])
        with pytest.raises(GibbsProfileError, match="does not have"):
            discover(root, include=["none"])

    def test_a_looping_include_is_outside(self, tmp_path):
        from delfin.gibbs_profile.discover import GibbsProfileError, discover
        root = tmp_path / "root"
        root.mkdir()
        loop(root / "l")
        with pytest.raises(GibbsProfileError, match="outside the root"):
            discover(root, include=["l"])

    def test_an_include_out_past_path_max_is_outside(self, tmp_path):
        from delfin.gibbs_profile.discover import GibbsProfileError, discover
        root, out = tmp_path / "root", tmp_path / "out"
        root.mkdir()
        out.mkdir()
        with short_name_out(root, out) as rel:
            with pytest.raises(GibbsProfileError, match="outside the root"):
                discover(root, include=[rel])
