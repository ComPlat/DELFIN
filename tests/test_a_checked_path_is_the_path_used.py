"""A gate that checks a path and then uses it uses the path it checked.

The containment check follows the links of a candidate
(``delfin.common.paths.resolve_links``). A gate that then resolves the
candidate a second time (``Path.resolve``, ``os.path.realpath``) to read,
write or hand it on asks a second resolver at a later moment: a link the
check followed may lead elsewhere by then. The gates below answer with
the path the check judged, resolved once (``resolved_within``).

The rig: ``root/sub`` is a link to ``root/real`` (inside), and a wrapper
round the gate's containment names repoints ``root/sub`` to ``outside``
the moment the check has answered. A gate that resolves again reaches
``outside``; one that uses the checked path stays in ``root/real``.
"""
from __future__ import annotations

import ast
import os
import zipfile
from pathlib import Path

import pytest

from delfin.common import paths

HERE = Path(__file__).resolve().parent.parent
_NAMES = ("is_within", "resolved_within", "contained_path")


def _layout(root: Path, outside: Path, leaf: str = "f") -> Path:
    """``root/real/<leaf>`` ("inside"), ``outside/<leaf>`` ("outside") and
    ``root/sub`` -> ``root/real``; returns the checked target."""
    (root / "real").mkdir(parents=True)
    outside.mkdir(parents=True, exist_ok=True)
    (root / "real" / leaf).write_text("inside", encoding="utf-8")
    (outside / leaf).write_text("outside", encoding="utf-8")
    os.symlink(str(root / "real"), str(root / "sub"))
    return (root / "real" / leaf).resolve()


def _repoint(link: Path, to: Path) -> None:
    os.unlink(str(link))
    os.symlink(str(to), str(link))


def _wrap(real, link: Path, to: Path, before: bool = False):
    def wrapped(*a, **k):
        if before:
            _repoint(link, to)
        answer = real(*a, **k)
        if answer and not before:
            _repoint(link, to)
        return answer
    return wrapped


def _swap_after_check(monkeypatch, mod, link: Path, to: Path,
                      before: bool = False) -> None:
    for name in _NAMES:
        real = getattr(mod, name, None)
        if real is not None:
            monkeypatch.setattr(mod, name, _wrap(real, link, to, before))


def test_resolved_within_is_the_checked_answer(tmp_path):
    root, out = tmp_path / "r", tmp_path / "o"
    want = _layout(root, out)
    assert paths.resolved_within(root / "sub" / "f", root) == want
    assert paths.resolved_within(root, root) == root.resolve()
    assert paths.resolved_within(root, root, include_root=False) is None
    assert paths.resolved_within(out / "f", root) is None
    os.symlink(str(root / "loop"), str(root / "loop"))
    assert paths.resolved_within(root / "loop" / "x", root) is None
    assert paths.resolved_within("", root) is None
    assert paths.resolved_within(root / "f", "") is None
    assert paths.resolved_within("a\0b", root) is None


# --- gates that return the path ---------------------------------------------

def test_ketcher_member_target(tmp_path, monkeypatch):
    from delfin.dashboard import ketcher
    root, out = tmp_path / "ed", tmp_path / "o"
    want = _layout(root, out)
    _swap_after_check(monkeypatch, ketcher, root / "sub", out)
    assert ketcher._member_target(root, zipfile.ZipInfo("sub/f"), "sub/f") == want


def test_literature_path(tmp_path, monkeypatch):
    from delfin.dashboard import tab_literature
    root, out = tmp_path / "lit", tmp_path / "o"
    want = _layout(root, out)
    _swap_after_check(monkeypatch, tab_literature, root / "sub", out)
    assert tab_literature._resolve_literature_path(root, "sub/f") == want


@pytest.mark.parametrize("fn,const", [("acceptance_path", "_ACCEPTANCE_DIR"),
                                      ("setup_path", "_SETUP_DIR")])
def test_benchmark_script_paths(tmp_path, monkeypatch, fn, const):
    from delfin.agent import benchmark_runner as br
    base = tmp_path / getattr(br, const)
    out = tmp_path / "o"
    want = _layout(base, out)
    _swap_after_check(monkeypatch, br, base / "sub", out)
    assert getattr(br, fn)("sub/f", root=tmp_path) == want


def test_remote_gate_inside(tmp_path, monkeypatch):
    from delfin.agent import remote_gate
    root, out = tmp_path / "w", tmp_path / "o"
    want = _layout(root, out)
    _swap_after_check(monkeypatch, remote_gate, root / "sub", out)
    assert remote_gate.inside(root, "sub/f") == want


def test_remote_gate_workspace_dir(tmp_path, monkeypatch):
    from delfin.agent import remote_gate
    home, out = tmp_path / "h", tmp_path / "o"
    (home / "real" / "ws").mkdir(parents=True)
    (out / "ws").mkdir(parents=True)
    os.symlink(str(home / "real"), str(home / "sub"))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    _swap_after_check(monkeypatch, remote_gate, home / "sub", out)
    got = remote_gate.workspace_dir({"workspace": "sub/ws"})
    assert got == (home / "real" / "ws").resolve()


def test_wait_registry_file_wait(tmp_path, monkeypatch):
    from delfin.agent import wait_registry
    root, out = tmp_path / "w", tmp_path / "o"
    want = _layout(root, out)
    monkeypatch.chdir(root)
    _swap_after_check(monkeypatch, wait_registry, root / "sub", out)
    assert wait_registry._resolve_workspace_path("sub/f") == want


def test_watch_checks_inside(tmp_path, monkeypatch):
    from delfin.agent import watch_checks
    root, out = tmp_path / "w", tmp_path / "o"
    want = _layout(root, out)
    _swap_after_check(monkeypatch, watch_checks, root / "sub", out)
    assert watch_checks._inside(str(root), "sub/f") == want


def test_bug_report_referenced_file(tmp_path, monkeypatch):
    from delfin.agent import bug_report
    root, out = tmp_path / "w", tmp_path / "o"
    want = _layout(root, out)
    _swap_after_check(monkeypatch, bug_report, root / "sub", out)
    assert bug_report._resolve_referenced("sub/f", root) == (want, "workspace")


def test_chat_artifacts_named_file(tmp_path, monkeypatch):
    from delfin.dashboard import chat_artifacts
    root, out = tmp_path / "w", tmp_path / "o"
    want = _layout(root, out, "f.csv")
    _swap_after_check(monkeypatch, chat_artifacts, root / "sub", out)
    got = chat_artifacts._files_named_in_answer("see sub/f.csv", root)
    assert got == [want]


# --- gates that read or write through the path ------------------------------

def test_turn_verification_reads_the_checked_file(tmp_path, monkeypatch):
    # Here the file was resolved BEFORE the check: ``sub`` leads out at
    # that moment and back in when the check looks.
    from delfin.agent import turn_verification as tv
    root, out = tmp_path / "w", tmp_path / "o"
    _layout(root, out)
    _repoint(root / "sub", out)
    _swap_after_check(monkeypatch, tv, root / "sub", root / "real",
                      before=True)
    obj = tv.TurnVerification.__new__(tv.TurnVerification)
    obj.workspace = str(root)
    assert obj._read("sub/f") == "inside"


def test_quality_export_writes_where_it_checked(tmp_path, monkeypatch):
    from delfin.agent import quality
    dest, out = tmp_path / "x", tmp_path / "o"
    (dest / "real").mkdir(parents=True)
    out.mkdir()
    os.symlink(str(dest / "real"), str(dest / "sub"))
    monkeypatch.setattr(quality, "rev_blobs",
                        lambda repo, rev: [("sub/f", b"blob")])
    _swap_after_check(monkeypatch, quality, dest / "sub", out)
    quality.export_rev(tmp_path, "HEAD", dest)
    assert (dest / "real" / "f").read_bytes() == b"blob"
    assert not (out / "f").exists()


def _nested(name: str, root: Path, link: Path, to: Path):
    """The nested def ``name`` of tab_calculations_browser.create_tab, with
    its containment names wrapped by the repointing rig."""
    from delfin.dashboard import upload_limits
    src = (HERE / "delfin/dashboard/tab_calculations_browser.py").read_text(
        encoding="utf-8")
    fn = next(n for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.FunctionDef) and n.name == name)
    ns = {"Path": Path, "os": os, "_calc_dir": lambda: root,
          "_upload_limits": upload_limits}
    for n in _NAMES:
        if hasattr(paths, n):
            ns[n] = _wrap(getattr(paths, n), link, to)
    exec(compile(ast.Module(body=[fn], type_ignores=[]), "<nested>", "exec"),
         ns)
    return ns[name]


def test_calc_resolve_within_root(tmp_path):
    root, out = tmp_path / "calc", tmp_path / "o"
    want = _layout(root, out)
    within = _nested("_calc_resolve_within_root", root, root / "sub", out)
    assert within(root / "sub" / "f") == want


def test_calc_staged_upload_reads_the_checked_file(tmp_path):
    root, out = tmp_path / "batch", tmp_path / "o"
    _layout(root, out)
    read = _nested("_calc_read_staged_upload_payload", root, root / "sub", out)
    assert read(root, "sub/f") == b"inside"


@pytest.mark.parametrize("fn", ["record_memory_recall", "record_stale_hits"])
def test_memory_store_rewrites_the_checked_file(tmp_path, monkeypatch, fn):
    from delfin.agent import memory_store as ms
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    repo = tmp_path / "repo"
    repo.mkdir()
    mdir = ms._memory_dir_for_scope(repo, "project")
    mdir.mkdir(parents=True, exist_ok=True)
    out = tmp_path / "o"
    _layout(mdir, out, "f.md")
    _swap_after_check(monkeypatch, ms, mdir / "sub", out)
    assert getattr(ms, fn)(repo, {"sub/f.md"}) == 1
    assert (out / "f.md").read_text(encoding="utf-8") == "outside"
    assert (mdir / "real" / "f.md").read_text(encoding="utf-8") != "inside"
