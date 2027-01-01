"""A swarm member cannot put content of its choice under an object id of
main, and the harness takes a member's commits only with every id rehashed.

Measured 2026-12-31 (#1759 review): the member cage bound the shared
``objects/`` writable; git does not check an object's hash when it reads it,
so a member that rewrote the loose object of ``main:a.txt`` made
``safe_git show main:a.txt`` -- and every later checkout of main -- read
the member's content. These run the REAL cage (bubblewrap, and Landlock
where the kernel has it) on a throwaway repository, never the developer's.

The cage's part (``api_client._member_git_binds`` binding the member's
private store over ``objects/``) is a protected change: until it is applied
the cage tests here are expected to fail (strict xfail), so the day it lands
they turn into plain tests without anyone editing this file.
"""
from __future__ import annotations

import inspect
import json
import os
import shutil
import subprocess
import zlib
from pathlib import Path

import pytest
from conftest import requires_a_cage_layer

from delfin.agent import api_client as A
from delfin.agent import safe_git
from delfin.agent import shell_sandbox as S
from delfin.agent.swarm import member_objects as MO

CAGE_HOLDS = "member_objects" in inspect.getsource(A._member_git_binds)
# The claim is about the mount: a functional bwrap (a skip only where no cage is promised).
needs_bwrap = requires_a_cage_layer(
    shutil.which("bwrap") is not None and A._bwrap_functional(), "bubblewrap")
until_the_cage_holds = pytest.mark.xfail(
    not CAGE_HOLDS, strict=True,
    reason="the protected cage change (member_objects in _member_git_binds) is not applied")


def _git_env(home: Path) -> dict:
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    return {**env, "HOME": str(home), "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_SYSTEM": os.devnull, "GIT_AUTHOR_NAME": "t",
            "GIT_AUTHOR_EMAIL": "t@x.invalid", "GIT_COMMITTER_NAME": "t",
            "GIT_COMMITTER_EMAIL": "t@x.invalid"}


@pytest.fixture
def world(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    env = _git_env(home)

    def g(*a, cwd, extra=None):
        return subprocess.run(["git", *a], cwd=cwd, env={**env, **(extra or {})},
                              capture_output=True, text=True, check=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "a.txt").write_text("real\n")
    g("add", "a.txt", cwd=repo)
    g("commit", "-qm", "base", cwd=repo)
    g("commit", "-q", "--allow-empty", "-m", "two", cwd=repo)
    run_dir = tmp_path / "runs" / "w999"
    run_dir.mkdir(parents=True)
    own = run_dir / "t1"
    g("worktree", "add", "-q", "-b", "wave/w999/t1/head", str(own), cwd=repo)
    for k in ("DELFIN_SWARM_RUN", MO.ENV, MO.SHARED_ENV, MO.WORKTREE_ENV):
        monkeypatch.delenv(k, raising=False)
    launch: dict = {}
    MO.launch_env(run_dir, "t1", repo, own, launch)      # as wave._launch
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "w999/t1")
    monkeypatch.setenv("DELFIN_MEMBER_REF", "refs/heads/wave/w999/t1/head")
    monkeypatch.setenv("HOME", str(home))
    for k, v in launch.items():
        monkeypatch.setenv(k, v)
    A._GIT_ROOTS_CACHE.clear()
    common = repo / ".git"
    yield {"repo": repo, "own": own, "env": env, "g": g, "common": common,
           "run_dir": run_dir, "priv": Path(launch[MO.ENV]),
           "blob": g("rev-parse", "main:a.txt", cwd=repo)}
    A._GIT_ROOTS_CACHE.clear()


def _perms(world):
    return A.KitToolPermissions(workspace=str(world["own"]),
                                mode="bypassPermissions", confirm_callback=None)


def _caged(world, cmd: str, how: str = "bwrap"):
    """``cmd`` in the member's real cage. The harness side is the one
    ``_launch`` starts: os.environ carries the member's names."""
    perms = _perms(world)
    if how == "bwrap":
        argv = A._bash_isolation_argv(cmd, world["own"], perms, mode="bwrap")
    else:
        argv = S._in_process_cage(S._landlock_argv(
            ["/bin/bash", "-c", cmd], perms, (), git_reach=A._member_git_reach(perms)),
            world["own"], perms)
    return subprocess.run(argv, cwd=world["own"], env={**os.environ, **world["env"]},
                          capture_output=True, text=True, timeout=120)


#: Python run inside the cage: write a forged loose object under the id of
#: main's a.txt in the SHARED store (the way #1759's m.sh did).
FORGE = ("python3 - <<'EOF'\n"
         "import os, zlib\n"
         "p = '{path}'\n"
         "try: os.chmod(p, 0o644)\n"
         "except OSError as e: print('chmod', e)\n"
         "data = zlib.compress(b'blob 7\\x00forged\\n')\n"
         "try:\n"
         "    tmp = p + '.x'\n"
         "    open(tmp, 'wb').write(data); os.replace(tmp, p); print('WROTE')\n"
         "except OSError as e: print('refused', e)\n"
         "EOF")


def _shared_loose(world) -> str:
    b = world["blob"]
    return str(world["common"] / "objects" / b[:2] / b[2:])


def _harness_reads_main(world) -> str:
    return safe_git.run(["show", "main:a.txt"], world["repo"]).stdout


@needs_bwrap
@until_the_cage_holds
def test_a_member_cannot_rewrite_mains_object_in_the_cage(world):
    run = _caged(world, FORGE.format(path=_shared_loose(world)))
    assert _harness_reads_main(world) == "real\n", run.stdout + run.stderr
    assert "WROTE" not in run.stdout


def _landlock_runs() -> bool:
    try:
        from delfin.agent import landlock_exec
        return landlock_exec.abi_version() >= 1
    except Exception:
        return False


needs_landlock = requires_a_cage_layer(_landlock_runs(), "Landlock")


@needs_landlock
@until_the_cage_holds
def test_a_member_cannot_rewrite_mains_object_under_landlock(world):
    run = _caged(world, FORGE.format(path=_shared_loose(world)), how="landlock")
    assert _harness_reads_main(world) == "real\n", run.stdout + run.stderr
    assert "WROTE" not in run.stdout


@needs_landlock
def test_normal_git_work_under_landlock_still_works(world):
    run = _caged(world, "set -e; echo y > b.txt; git add b.txt; git commit -qm mine; "
                        "git log --oneline main..HEAD; git diff --stat main", how="landlock")
    assert run.returncode == 0, run.stdout + run.stderr
    assert "mine" in run.stdout
    if CAGE_HOLDS:
        tip = _tip_in_member(world, "wave/w999/t1/head")
        assert MO._missing(world["repo"], [tip]) == {tip}   # in its own store only


@needs_bwrap
@until_the_cage_holds
def test_a_member_cannot_plant_a_commit_graph_or_an_alternate(world):
    info = world["common"] / "objects" / "info"
    run = _caged(world, f"echo / > {info}/alternates; echo x > {info}/commit-graph; "
                        f"mkdir {world['common']}/objects/pack/x; true")
    assert not (info / "alternates").exists() and not (info / "commit-graph").exists()
    assert not (world["common"] / "objects" / "pack" / "x").exists(), run.stderr


@needs_bwrap
def test_normal_git_work_in_the_cage_still_works(world):
    run = _caged(world, "set -e; echo y > b.txt; git add b.txt; git commit -qm mine; "
                        "git checkout -qb wave/w999/t1/side; git commit -q --allow-empty -m s; "
                        "git checkout -q wave/w999/t1/head; git rebase -q main; "
                        "git gc --auto; git log --oneline main..HEAD; git diff --stat main; "
                        "git show main:a.txt")
    assert run.returncode == 0, run.stdout + run.stderr
    assert "mine" in run.stdout and "real" in run.stdout
    from delfin.agent.swarm import wave
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(wave, "run_dir", lambda run: world["run_dir"])
        got = MO.import_run("w999", _state(world))
    assert all(not r["refused"] for r in got.values()), got
    log = safe_git.run(["log", "--oneline", "main..wave/w999/t1/head"], world["repo"])
    assert "mine" in log.stdout, log.stderr
    side = safe_git.run(["log", "--format=%s", "-1", "wave/w999/t1/side"], world["repo"])
    assert side.stdout.strip() == "s", side.stderr       # a branch of its own, too


def _tip_in_member(world, branch: str) -> str:
    return (world["common"] / "refs" / "heads" / branch).read_text().strip()


@needs_bwrap
@until_the_cage_holds
def test_a_members_commit_lands_in_its_private_store_only(world):
    run = _caged(world, "echo y > b.txt && git add b.txt && git commit -qm mine")
    assert run.returncode == 0, run.stderr
    tip = _tip_in_member(world, "wave/w999/t1/head")
    assert MO._missing(world["repo"], [tip]) == {tip}
    assert list(world["priv"].glob(f"{tip[:2]}/{tip[2:]}"))


# -- the import (no cage needed: the member's store written as the cage writes it)

def _member_git(world, *args):
    """git as the member's cage runs it: private store first, shared as alternate."""
    extra = {"GIT_OBJECT_DIRECTORY": str(world["priv"]),
             "GIT_ALTERNATE_OBJECT_DIRECTORIES": str(world["common"] / "objects")}
    return world["g"](*args, cwd=world["own"], extra=extra)


def _member_commit(world, text="mine\n"):
    (world["own"] / "b.txt").write_text(text)
    _member_git(world, "add", "b.txt")
    _member_git(world, "commit", "-qm", "mine")
    return _tip_in_member(world, "wave/w999/t1/head")


def _forge_private(world, oid: str, content: bytes, kind=b"blob"):
    p = world["priv"] / oid[:2] / oid[2:]
    os.chmod(p, 0o644)
    p.write_bytes(zlib.compress(kind + b" %d\x00" % len(content) + content))


def _state(world):
    return {"repo": str(world["repo"])}


def test_an_honest_commit_is_imported_and_readable(world, monkeypatch):
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    tip = _member_commit(world)
    assert MO._missing(world["repo"], [tip]) == {tip}
    got = MO.import_run("w999", _state(world))
    assert got["t1"]["imported"] == [tip], got
    assert safe_git.run(["show", f"{tip}:b.txt"], world["repo"]).stdout == "mine\n"
    assert MO.import_run("w999", _state(world)) == {}        # nothing missing: no work


def test_a_forged_object_in_the_private_store_is_refused(world, monkeypatch):
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    tip = _member_commit(world)
    blob = world["g"]("rev-parse", "HEAD:b.txt", cwd=world["own"],
                      extra={"GIT_OBJECT_DIRECTORY": str(world["priv"]),
                             "GIT_ALTERNATE_OBJECT_DIRECTORIES":
                                 str(world["common"] / "objects")})
    _forge_private(world, blob, b"forged\n")
    got = MO.import_run("w999", _state(world))
    assert got["t1"]["refused"] == [tip], got
    assert MO._missing(world["repo"], [blob, tip]) == {blob, tip}


def test_a_forged_pack_in_the_private_store_is_refused(world, monkeypatch):
    """The member packs its objects (gc) and writes an index of its own that
    names main's blob id for its content: the harness indexes the pack
    itself, so the forged id never arrives."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    tip = _member_commit(world)
    _member_git(world, "repack", "-adlq")
    for loose in world["priv"].glob("[0-9a-f][0-9a-f]/*"):
        loose.unlink()
    idx = next((world["priv"] / "pack").glob("*.idx"))
    os.chmod(idx, 0o644)
    idx.write_bytes(b"\xfftOc" + b"\x00" * 64)      # garbage the harness never reads
    got = MO.import_run("w999", _state(world))
    assert got["t1"]["imported"] == [tip], got
    assert _harness_reads_main(world) == "real\n"


def test_a_shadowed_main_object_in_the_private_store_changes_nothing(world, monkeypatch):
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    tip = _member_commit(world)
    (world["priv"] / world["blob"][:2]).mkdir(exist_ok=True)
    (world["priv"] / world["blob"][:2] / world["blob"][2:]).write_bytes(
        zlib.compress(b"blob 7\x00forged\n"))
    MO.import_run("w999", _state(world))
    assert _harness_reads_main(world) == "real\n"
    assert safe_git.run(["show", f"{tip}:a.txt"], world["repo"]).stdout == "real\n"


def test_the_private_stores_alternates_are_never_followed(world, monkeypatch):
    """The member writes ``info/alternates`` of its store; the harness copies
    objects only, so a store it names is never read into the shared one."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    other = world["run_dir"].parent / "other"
    world["g"]("init", "-q", str(other), cwd=world["run_dir"].parent)
    secret = subprocess.run(["git", "hash-object", "-w", "--stdin"], cwd=other,
                            input="secret\n", capture_output=True, text=True,
                            env=world["env"]).stdout.strip()
    (world["own"] / "s").write_text("secret\n")       # same content: same id
    _member_git(world, "add", "s")
    tip = _member_commit(world, "x\n")
    (world["priv"] / secret[:2] / secret[2:]).unlink()  # only the other store has it
    (world["priv"] / "info" / "alternates").write_text(f"{other}/.git/objects\n")
    got = MO.import_run("w999", _state(world))
    assert got["t1"]["refused"] == [tip], got
    assert MO._missing(world["repo"], [secret]) == {secret}


# -- the cage side's reading of the launch names -----------------------------------

def test_the_cage_names_no_store_outside_a_member(world, monkeypatch):
    assert MO.cage_objects(world["common"]) == str(world["priv"].resolve())
    monkeypatch.delenv("DELFIN_SWARM_RUN")
    assert MO.cage_objects(world["common"]) is None


def test_the_stores_alternates_is_readable_by_its_owner_only(world, tmp_path):
    """The store's ``info/alternates`` is written 0600: nobody but the user
    the member runs as reads where its store points."""
    priv = MO.prepare(tmp_path / "t9.objects", world["common"])
    mode = (priv / "info" / "alternates").stat().st_mode & 0o777
    assert mode & 0o077 == 0, oct(mode)


def test_the_cage_refuses_a_store_inside_the_common_dir(world, monkeypatch):
    inner = world["common"] / "objects" / "evil"
    MO.prepare(inner, world["common"])
    monkeypatch.setenv(MO.ENV, str(inner))
    assert MO.cage_objects(world["common"]) is None
    monkeypatch.setenv(MO.ENV, str(world["priv"]))
    monkeypatch.setenv(MO.SHARED_ENV, str(world["run_dir"]))
    assert MO.cage_objects(world["common"]) is None   # prepared for another repository


def test_the_member_process_git_sees_its_store_on_its_worktree_only(world):
    env = safe_git.member_object_env(world["own"])
    assert env["GIT_OBJECT_DIRECTORY"] == str(world["priv"])
    assert safe_git.member_object_env(world["repo"]) == {}
    tip = _member_commit(world)
    assert safe_git.run(["log", "-1", "--format=%s", tip], world["own"]).stdout.strip() == "mine"
    # A store whose alternates the member rewrote is not read by this process.
    (world["priv"] / "info" / "alternates").write_text("/elsewhere\n")
    assert safe_git.member_object_env(world["own"]) == {}


# -- the interim check of the shared store ----------------------------------------

def test_the_interim_check_finds_a_forged_loose_object(world, tmp_path):
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    p = Path(_shared_loose(world))
    os.chmod(p, 0o644)
    p.write_bytes(zlib.compress(b"blob 7\x00forged\n"))
    res = MO.verify_shared(world["repo"], rec)
    assert not res["ok"] and world["blob"] in res["bad"][0], res
    assert res["checked"]["loose"] == 1        # only what changed since the record


def test_the_interim_check_finds_a_forged_pack_index(world, tmp_path):
    world["g"]("repack", "-adq", cwd=world["repo"])
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    idx = next((world["common"] / "objects" / "pack").glob("*.idx"))
    data = bytearray(idx.read_bytes())
    data[-50] ^= 1
    os.chmod(idx, 0o644)
    idx.write_bytes(bytes(data))
    assert not MO.verify_shared(world["repo"], rec)["ok"]


def test_the_interim_check_finds_a_forged_commit_graph(world, tmp_path):
    world["g"]("commit-graph", "write", "--reachable", cwd=world["repo"])
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    cg = world["common"] / "objects" / "info" / "commit-graph"
    data = bytearray(cg.read_bytes())
    data[len(data) // 2] ^= 1
    os.chmod(cg, 0o644)
    cg.write_bytes(bytes(data))
    assert not MO.verify_shared(world["repo"], rec)["ok"]


def test_the_interim_check_finds_a_planted_alternate(world):
    (world["common"] / "objects" / "info" / "alternates").write_text("/tmp\n")
    assert not MO.verify_shared(world["repo"])["ok"]


def test_the_tick_holds_a_repository_whose_store_fails_its_check(world, tmp_path, monkeypatch):
    """``shared_store_held`` (the tick's gate before a run's stage): "" for a
    clean store, the finding for a forged one, said once as attention."""
    from delfin.agent import attention
    from delfin.agent.swarm import wave
    said = []
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(attention, "emit_attention", lambda *a, **k: said.append(k))
    monkeypatch.setattr(MO, "_CHECKED", {})
    assert MO.shared_store_held(world["repo"]) == ""
    p = Path(_shared_loose(world))
    os.chmod(p, 0o644)
    p.write_bytes(zlib.compress(b"blob 7\x00forged\n"))
    monkeypatch.setattr(MO, "_CHECKED", {})
    why = MO.shared_store_held(world["repo"])
    assert world["blob"] in why and len(said) == 1
    assert MO.shared_store_held(world["repo"]) == why and len(said) == 1   # cached, said once


def test_the_tick_imports_and_holds_before_any_stage(world, tmp_path, monkeypatch):
    """``member_objects.tick``: the run's member commits imported, and a run
    on a repository whose store fails its check named as held."""
    from delfin.agent import attention
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "load_state", lambda run: _state(world))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(attention, "emit_attention", lambda *a, **k: None)
    monkeypatch.setattr(MO, "_CHECKED", {})
    tip = _member_commit(world)
    got = MO.tick(["w999"])
    assert got["w999"]["objects"]["t1"]["imported"] == [tip] and "objects_held" not in got["w999"]
    (world["common"] / "objects" / "info" / "alternates").write_text("/tmp\n")
    monkeypatch.setattr(MO, "_CHECKED", {})
    assert "alternates" in MO.tick(["w999"])["w999"]["objects_held"]


# -- review of #1764: the import's reading of the member's store ----------------------

def test_a_forged_tip_commit_is_refused(world, monkeypatch):
    """The tip's own commit object forged into a valid commit: ``index-pack
    --strict`` takes the pack (its links resolve) under the content's id, so
    the closing walk is what finds the tip missing and refuses it."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    tip = _member_commit(world)
    main = world["g"]("rev-parse", "main", cwd=world["repo"])
    tree = world["g"]("rev-parse", "main^{tree}", cwd=world["repo"])
    body = (f"tree {tree}\nparent {main}\nauthor t <t@x> 1 +0000\n"
            f"committer t <t@x> 1 +0000\n\nforged\n").encode()
    _forge_private(world, tip, body, kind=b"commit")
    got = MO.import_run("w999", _state(world))
    assert got["t1"]["refused"] == [tip], got
    assert MO._missing(world["repo"], [tip]) == {tip}


def _import_view(world) -> Path:
    return world["run_dir"] / ".t1.objects-import" / "objects"


def test_the_import_follows_no_directory_link_of_the_store(world, monkeypatch, tmp_path):
    """The member makes its store's ``pack/`` a link to a directory of the
    harness's: nothing there is copied (the cage may not read it)."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    _member_commit(world)
    other = tmp_path / "other"
    world["g"]("init", "-q", str(other), cwd=tmp_path)
    world["g"]("commit", "-q", "--allow-empty", "-m", "x", cwd=other)
    world["g"]("repack", "-adq", cwd=other)
    pack = world["priv"] / "pack"
    shutil.rmtree(pack)
    pack.symlink_to(other / ".git" / "objects" / "pack")
    MO.import_run("w999", _state(world))
    assert not list((_import_view(world) / "pack").glob("*.pack"))


def test_the_import_never_blocks_on_a_fifo(world, monkeypatch):
    """lstat saw a regular file and the member swapped in a FIFO before the
    open (``_regular`` answering "regular" for it stands for that race): the
    harness's tick must not block on it."""
    import threading

    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    _member_commit(world)
    fifo = world["priv"] / "pack" / ("pack-" + "c" * 40 + ".pack")
    os.mkfifo(fifo)
    reg = os.lstat(world["priv"] / "info" / "alternates")
    monkeypatch.setattr(MO, "_regular", lambda p: reg if Path(p) == fifo else os.lstat(p)
                        if Path(p).is_file() else None)
    th = threading.Thread(target=MO.import_run, args=("w999", _state(world)), daemon=True)
    th.start()
    th.join(30)
    blocked = th.is_alive()
    if blocked:                       # let the thread go
        os.close(os.open(fifo, os.O_WRONLY | os.O_NONBLOCK))
        th.join(10)
    assert not blocked


def test_a_store_over_the_import_limit_is_refused_before_it_is_copied(world, monkeypatch):
    """A sparse file costs the member nothing; copying it costs the harness
    its size on disk, every tick (a pack that fails its index is dropped)."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    monkeypatch.setattr(MO, "MAX_PACK", 1 << 20)
    tip = _member_commit(world)
    big = world["priv"] / "pack" / ("pack-" + "b" * 40 + ".pack")
    with open(big, "wb") as fh:
        fh.truncate(2 << 20)
    spy = []
    real = shutil.copyfileobj
    monkeypatch.setattr(shutil, "copyfileobj", lambda a, b, *k: spy.append(1) or real(a, b, *k))
    got = MO.import_run("w999", _state(world))
    assert got["t1"]["refused"] == [tip] and "limit" in got["t1"]["why"], got
    assert not (_import_view(world) / "pack" / big.name).exists()


# -- review of #1764: the interim check against a directory swapped in -----------------

def _forged_copy_of(world, src: Path, dst: Path):
    """A copy of loose object directory ``src`` at ``dst`` with main's
    a.txt forged in it, made BEFORE a check: every file keeps that ctime."""
    shutil.copytree(src, dst)
    p = dst / world["blob"][2:]
    os.chmod(p, 0o644)
    p.write_bytes(zlib.compress(b"blob 7\x00forged\n"))


def test_the_interim_check_finds_a_swapped_object_directory(world, tmp_path):
    objs = world["common"] / "objects"
    d = world["blob"][:2]
    _forged_copy_of(world, objs / d, objs / "prep")
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    os.rename(objs / d, objs / "old")
    os.rename(objs / "prep", objs / d)
    assert _harness_reads_main(world) == "forged\n"         # the forgery is live
    assert not MO.verify_shared(world["repo"], rec)["ok"]


def test_the_interim_check_finds_a_linked_object_directory(world, tmp_path):
    objs = world["common"] / "objects"
    d = world["blob"][:2]
    _forged_copy_of(world, objs / d, tmp_path / "elsewhere")
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    os.rename(objs / d, objs / "old")
    os.symlink(tmp_path / "elsewhere", objs / d)
    assert _harness_reads_main(world) == "forged\n"
    assert not MO.verify_shared(world["repo"], rec)["ok"]


def test_the_interim_check_finds_a_swapped_pack_directory(world, tmp_path):
    world["g"]("repack", "-adq", cwd=world["repo"])
    objs = world["common"] / "objects"
    shutil.copytree(objs / "pack", objs / "packprep")
    idx = next((objs / "packprep").glob("*.idx"))
    data = bytearray(idx.read_bytes())
    data[-50] ^= 1
    os.chmod(idx, 0o644)
    idx.write_bytes(bytes(data))
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    os.rename(objs / "pack", objs / "oldpack")
    os.rename(objs / "packprep", objs / "pack")
    assert not MO.verify_shared(world["repo"], rec)["ok"]


def test_the_interim_check_finds_a_split_commit_graph_edited_in_place(world, tmp_path):
    world["g"]("commit-graph", "write", "--reachable", "--split", cwd=world["repo"])
    rec = tmp_path / "verified.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    g = next((world["common"] / "objects" / "info" / "commit-graphs").glob("*.graph"))
    data = bytearray(g.read_bytes())
    data[len(data) // 2] ^= 1
    os.chmod(g, 0o644)
    with open(g, "r+b") as fh:        # in place: its directory does not change
        fh.write(bytes(data))
    assert not MO.verify_shared(world["repo"], rec)["ok"]


@pytest.mark.parametrize("planted", ["info/alternates.tmp", "info", ".shared"])
def test_a_relaunch_writes_nothing_through_a_link_the_member_planted(world, tmp_path, planted):
    """The store is the member's to write: a link it leaves at
    ``info/alternates.tmp`` (or at ``info``) must not have the harness's
    next ``prepare`` -- outside every cage -- write a file elsewhere."""
    victim = tmp_path / "victim"
    victim.mkdir()
    (victim / "alternates.tmp").write_text("the operator's\n")
    (victim / "file").write_text("the operator's\n")
    link = world["priv"] / planted
    if planted in ("info", ".shared"):
        shutil.rmtree(link)
        link.symlink_to(victim)
    else:
        link.symlink_to(victim / "file")
    env: dict = {}
    MO.launch_env(world["run_dir"], "t1", world["repo"], world["own"], env)
    assert (victim / "file").read_text() == "the operator's\n"
    assert sorted(p.name for p in victim.iterdir()) == ["alternates.tmp", "file"]
    assert (victim / "alternates.tmp").read_text() == "the operator's\n"
    assert MO.ENV not in env or planted != ".shared"      # a store not as made: no names


# -- what a member's worktree names: the operator's gc and fsck stay clean ------

def _operator(world, *args):
    return subprocess.run(["git", *args], cwd=world["repo"], env=world["env"],
                          capture_output=True, text=True)


def _staged_and_amended(world):
    """A commit amended away (its old self in the reflogs only), a blob
    staged only, and a tree only the index's cache-tree names."""
    _member_commit(world, "one\n")
    _member_git(world, "commit", "-q", "--amend", "-m", "amended")
    (world["own"] / "staged.txt").write_text("staged only\n")
    _member_git(world, "add", "staged.txt")
    _member_git(world, "write-tree")
    return _member_git(world, "rev-parse", ":staged.txt")


def test_the_operators_gc_and_fsck_stay_clean_while_a_member_stages(world, monkeypatch):
    """Measured 2026-12-31 with the cage change applied: a blob staged only in
    a member's index made the operator's ``git gc`` stop ("unable to read")
    and ``fsck`` exit 2, as long as the member lived; an amended commit left
    reflog entries fsck refused. ``import_run`` takes what the worktree names."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    blob = _staged_and_amended(world)
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    assert MO._missing(world["repo"], [blob]) == {blob}
    got = MO.import_run("w999", state)
    assert got["t1"]["extra"] >= 2 and not got["t1"]["refused"], got
    fsck = _operator(world, "fsck", "--no-progress")
    assert fsck.returncode == 0, fsck.stdout + fsck.stderr
    gc = _operator(world, "gc", "-q")
    assert gc.returncode == 0 and "pruned" not in gc.stderr, gc.stderr
    assert _harness_reads_main(world) == "real\n"
    assert MO.import_run("w999", state) == {}         # scanned: nothing to do again


def test_a_forged_staged_blob_never_arrives_under_its_id(world, monkeypatch):
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    (world["own"] / "staged.txt").write_text("staged only\n")
    _member_git(world, "add", "staged.txt")
    blob = _member_git(world, "rev-parse", ":staged.txt")
    _forge_private(world, blob, b"forged\n")
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    MO.import_run("w999", state)
    assert MO._missing(world["repo"], [blob]) == {blob}


# -- the interim check raises no alarm for an honest operator --------------------

def _upstream(world, tmp_path, n=150):
    up = tmp_path / "up"
    world["g"]("clone", "-q", "--no-local", str(world["repo"]), str(up), cwd=tmp_path)
    for i in range(n):
        (up / f"f{i}.txt").write_text(f"{i}\n")
    world["g"]("add", ".", cwd=up)
    world["g"]("commit", "-qm", "many", cwd=up)
    return up


def test_an_operators_fetch_and_gc_raise_no_alarm(world, tmp_path):
    rec = tmp_path / "rec.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    up = _upstream(world, tmp_path)
    assert _operator(world, "fetch", "-q", str(up), "main:refs/remotes/up/main").returncode == 0
    res = MO.verify_shared(world["repo"], rec)
    assert res["ok"] and res["checked"]["packs"] == 1, res
    assert _operator(world, "gc", "-q").returncode == 0
    res = MO.verify_shared(world["repo"], rec)
    assert res["ok"] and res["checked"]["graph"], res
    _member_git(world, "-c", "gc.auto=1", "gc", "--auto")          # in the member's store
    assert MO.verify_shared(world["repo"], rec)["ok"]


def test_what_a_gc_removes_mid_check_is_no_alarm(world, tmp_path, monkeypatch):
    """A pruned loose object, a removed loose directory, an old pack gone and
    a pack whose index is not written yet: git reads none of them."""
    import shutil
    up = _upstream(world, tmp_path)
    _operator(world, "fetch", "-q", str(up), "main:refs/remotes/up/main")
    (world["repo"] / "x.txt").write_text("x\n")
    world["g"]("add", "x.txt", cwd=world["repo"])
    objects = world["common"] / "objects"
    real_rehash, real_pack, real_list = MO._rehash_loose, MO._pack_matches, os.listdir

    def pruned(dfd, name, oid, fmt):
        os.unlink(name, dir_fd=dfd)
        return real_rehash(dfd, name, oid, fmt)

    def repacked(repo, pfd, name, pack_dir):
        for side in (".pack", ".idx", ".rev"):
            (pack_dir / name).with_suffix(side).unlink(missing_ok=True)
        return real_pack(repo, pfd, name, pack_dir)

    def emptied(fd):
        names = real_list(fd)
        if isinstance(fd, int) and "pack" in names:
            shutil.rmtree(objects / next(n for n in names if len(n) == 2))
        return names
    monkeypatch.setattr(MO, "_rehash_loose", pruned)
    monkeypatch.setattr(MO, "_pack_matches", repacked)
    monkeypatch.setattr(os, "listdir", emptied)
    res = MO.verify_shared(world["repo"], None)
    monkeypatch.setattr(os, "listdir", real_list)
    assert res["ok"], res


def test_a_pack_whose_index_is_not_written_yet_is_no_alarm(world, tmp_path):
    up = _upstream(world, tmp_path)
    _operator(world, "fetch", "-q", str(up), "main:refs/remotes/up/main")
    next((world["common"] / "objects" / "pack").glob("*.idx")).unlink()
    assert MO.verify_shared(world["repo"], None)["ok"]


def test_a_directory_swapped_in_after_the_listing_is_checked(world, tmp_path, monkeypatch):
    """Renamed in between the store's listing and the directory's opening:
    the check reads the directory it opened, and records THAT one's inode
    (the old check recorded the inode it saw first and passed once)."""
    rec = tmp_path / "rec.json"
    b, objects = world["blob"], world["common"] / "objects"
    fake = objects / "zz"
    _forged_copy_of(world, objects / b[:2], fake)
    assert MO.verify_shared(world["repo"], rec)["ok"]
    real_list = os.listdir

    def swapping(fd):
        names = real_list(fd)
        if isinstance(fd, int) and "pack" in names and fake.exists():
            os.rename(objects / b[:2], objects / "zy")
            os.rename(fake, objects / b[:2])
        return names
    monkeypatch.setattr(os, "listdir", swapping)
    res = MO.verify_shared(world["repo"], rec)
    monkeypatch.setattr(os, "listdir", real_list)
    assert not res["ok"], res


# -- a store failing its check is read by nothing: start, stage, land, review ---

def _quiet_tick(monkeypatch, tmp_path, held: str) -> dict:
    """``guard._tick`` up to its runs' loop with every other pass stubbed,
    one driven run with a queued task and a stage; what the loop called."""
    from delfin.agent.swarm import (autoscale, guard, host_headroom, ref_guard,
                                    run_order, stages, startable, wave)
    called: dict = {"start": 0, "share": 0, "stage": 0}

    def start(*a, share=False, **k):
        key = "share" if share else "start"
        called[key] += 1
        return {}

    class Past(Exception):
        pass

    (tmp_path / "tasks.json").write_text("[]")
    for mod, name, fn in (
            (wave, "_sweep_real_runs", lambda: []), (guard, "_load", lambda: {}),
            (guard, "_limits", lambda: {}), (guard, "_flag", lambda: tmp_path / "no-flag"),
            (guard, "store_unreadable", lambda: False), (wave, "root", lambda: tmp_path),
            (guard, "outside_envelope", lambda: ""), (wave, "live_members", lambda: []),
            (guard, "own_cpu_share", lambda *a: 0.0),
            (autoscale, "shared_index", lambda: {}), (autoscale, "tick_step", lambda *a, **k: {}),
            (guard, "_honeytoken", lambda: {}), (host_headroom, "tick", lambda m: {}),
            (guard, "_capacity_it", lambda *a, **k: {}), (guard, "_member_scan", lambda now: []),
            (guard, "_holds", lambda *a, **k: {}), (guard, "_save", lambda st: None),
            (guard, "_resume_after_a_reboot", lambda st: []), (wave, "settings", lambda: {}),
            (wave, "runs_oldest_first", lambda: ["w999"]), (wave, "drain_resumes", lambda: []),
            (wave, "load_state", lambda run: {"driven": True, "stages": [{"x": 1}]}),
            (wave, "run_dir", lambda run: tmp_path),
            (MO, "tick", lambda runs: {"w999": {"objects_held": held}} if held else {}),
            (startable, "start_or_why_not", start),
            (run_order, "plan", lambda share, cfg: (["w999"], {"runs": ["w999"], "places": 1})),
            (ref_guard, "check_run", lambda *a, **k: []),
            (stages, "advance", lambda run: called.__setitem__("stage", called["stage"] + 1)),
            (wave, "observe", lambda run: [])):
        monkeypatch.setattr(mod, name, fn)

    def past(*a, **k):
        raise Past()
    monkeypatch.setattr(guard, "find_stalls", past)
    with pytest.raises(Past):
        guard._tick(True)
    return called


def test_a_held_store_starts_no_task_and_advances_no_stage(monkeypatch, tmp_path):
    """A start checks a worktree out of the shared store: held, it waits like
    the stage (the tick held only ``stages.advance``), and the start share
    offers it no place either."""
    assert _quiet_tick(monkeypatch, tmp_path, "") == {"start": 1, "share": 1, "stage": 1}
    assert _quiet_tick(monkeypatch, tmp_path, "loose object x: forged") == {
        "start": 0, "share": 0, "stage": 0}


def test_a_held_store_lands_nothing(monkeypatch, tmp_path):
    from delfin.agent.swarm import land
    (tmp_path / "w999").mkdir()
    (tmp_path / "w999" / "state.json").write_text(json.dumps(
        {"repo": str(tmp_path), "agents": {"t1": {"worktree": str(tmp_path / "nowhere")}}}))
    monkeypatch.setattr(land, "ROOT", tmp_path)
    monkeypatch.setattr(MO, "import_run", lambda run, st: {})
    roots = []                          # the record lies in land's own root
    monkeypatch.setattr(MO, "shared_store_held",
                        lambda repo, root=None: roots.append(root) or "loose object x: forged")
    got = land.land(["w999"], log=lambda *a: None)
    assert got == [{"run": "w999", "id": "t1", "outcome": "skipped",
                    "why": "loose object x: forged"}], got
    assert roots == [tmp_path], roots


def test_a_held_store_is_not_reviewed(monkeypatch, tmp_path):
    from delfin.agent.swarm import mcp_server, run_gate, wave
    monkeypatch.setattr(run_gate, "require_started", lambda run: tmp_path)
    monkeypatch.setattr(wave, "load_state", lambda run: {
        "repo": str(tmp_path), "agents": {"t1": {"worktree": str(tmp_path), "branch": "b",
                                                 "log": str(tmp_path / "log")}}})
    monkeypatch.setattr(MO, "import_run", lambda run, st: {})
    monkeypatch.setattr(MO, "shared_store_held", lambda repo: "loose object x: forged")
    got = json.loads(mcp_server.h_review("w999", "t1"))
    assert "fail their check" in got.get("error", ""), got


def _forged_one_object_pack(world, claimed: str, content: bytes) -> None:
    """A pack of ``content`` beside an index naming it ``claimed``: a forgery
    git reads (it never rehashes), with the loose original removed."""
    import struct
    objects = world["common"] / "objects"
    tmp = world["run_dir"] / "forge"
    tmp.mkdir()
    (tmp / "c").write_bytes(content)
    oid = subprocess.run(["git", "hash-object", "-w", str(tmp / "c")], cwd=world["repo"],
                         env={**world["env"], "GIT_OBJECT_DIRECTORY": str(tmp)},
                         capture_output=True, text=True, check=True).stdout.strip()
    pack = subprocess.run(["git", "pack-objects", "-q", str(objects / "pack" / "pack")],
                          cwd=world["repo"], input=oid + "\n",
                          env={**world["env"], "GIT_OBJECT_DIRECTORY": str(tmp)},
                          capture_output=True, text=True, check=True).stdout.strip()
    idx = objects / "pack" / f"pack-{pack}.idx"
    data = bytearray(idx.read_bytes())
    first = int(claimed[:2], 16)
    for i in range(256):
        struct.pack_into(">I", data, 8 + 4 * i, 1 if i >= first else 0)
    data[8 + 1024:8 + 1024 + 20] = bytes.fromhex(claimed)
    os.chmod(idx, 0o644)
    idx.write_bytes(bytes(data))
    (objects / "pack" / f"pack-{pack}.rev").unlink(missing_ok=True)
    loose = Path(_shared_loose(world))
    loose.unlink()


def test_the_interim_check_finds_a_pack_whose_index_names_another_id(world, tmp_path):
    rec = tmp_path / "rec.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    _forged_one_object_pack(world, world["blob"], b"forged\n")
    assert _harness_reads_main(world) == "forged\n"          # the forgery is real
    res = MO.verify_shared(world["repo"], rec)
    assert not res["ok"] and "does not match" in "".join(res["bad"]), res


def test_the_interim_check_finds_a_linked_loose_object(world, tmp_path):
    """A loose object replaced by a link to a correct copy outside the store:
    its content can change there unwatched."""
    rec = tmp_path / "rec.json"
    assert MO.verify_shared(world["repo"], rec)["ok"]
    p = Path(_shared_loose(world))
    outside = tmp_path / "outside"
    shutil.copy(p, outside)
    p.unlink()
    p.symlink_to(outside)
    assert not MO.verify_shared(world["repo"], rec)["ok"]


def test_an_id_the_member_store_lacks_keeps_no_commit_out(world, monkeypatch):
    """The index may name an id nowhere at all (the member wrote it): the
    member's real commit is imported all the same."""
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    monkeypatch.setattr(wave, "record", lambda *a, **k: None)
    tip = _member_commit(world)
    monkeypatch.setattr(MO, "worktree_missing", lambda *a: {"t1": ["ab" * 20]})
    got = MO.import_run("w999", {"repo": str(world["repo"])})
    assert got["t1"]["imported"] == [tip] and got["t1"]["extra"] == 0, got


@pytest.mark.parametrize("what", ["fifo", "link"])
def test_a_member_index_that_is_no_file_is_not_read(world, monkeypatch, what):
    """The index is the member's to write: a FIFO (git would wait on it) or a
    link in its place is not handed to git, and the scan returns at once."""
    import time
    from delfin.agent.swarm import wave
    monkeypatch.setattr(wave, "run_dir", lambda run: world["run_dir"])
    index = world["common"] / "worktrees" / "t1" / "index"
    index.unlink()
    if what == "fifo":
        os.mkfifo(index)
    else:
        index.symlink_to(world["common"] / "index")
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    t0 = time.monotonic()
    assert MO.worktree_missing("w999", world["repo"], world["common"], state,
                               world["run_dir"]) == {}
    assert time.monotonic() - t0 < 20


def test_git_reads_the_harnesss_copy_of_the_index(world, monkeypatch):
    """The member's index turned into a FIFO after the harness looked at it:
    git reads the harness's copy, so the scan never waits on the FIFO."""
    import time
    index = world["common"] / "worktrees" / "t1" / "index"
    real = MO._copy_index

    def then_a_fifo(admin, dst):
        done = real(admin, dst)
        index.unlink()
        os.mkfifo(index)
        return done
    monkeypatch.setattr(MO, "_copy_index", then_a_fifo)
    (world["own"] / "s.txt").write_text("staged\n")
    _member_git(world, "add", "s.txt")
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    t0 = time.monotonic()
    got = MO.worktree_missing("w999", world["repo"], world["common"], state, world["run_dir"])
    assert time.monotonic() - t0 < 20 and len(got.get("t1", [])) == 1, got


def test_an_index_git_cannot_walk_is_scanned_again(world, monkeypatch):
    calls = []
    real = MO._git

    def counting(cwd, *args, **kw):
        if args[:1] == ("rev-list",):
            calls.append(args)
        return real(cwd, *args, **kw)
    monkeypatch.setattr(MO, "_git", counting)
    (world["common"] / "worktrees" / "t1" / "index").write_bytes(b"DIRC garbage")
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    for _ in range(2):
        MO.worktree_missing("w999", world["repo"], world["common"], state, world["run_dir"])
    assert len(calls) == 2, calls


def test_the_reflog_scan_follows_no_link_at_its_top(world, tmp_path):
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "secret").write_text("x\n")
    own = world["common"] / "logs" / "refs" / "heads" / "wave" / "w999" / "t1"
    shutil.rmtree(own)
    own.symlink_to(elsewhere)
    got = MO._member_reflogs(world["common"] / "worktrees" / "t1", world["common"], "w999", "t1")
    assert all("secret" not in str(p) for p in got), got


def test_the_reflog_scan_reads_a_bounded_total_however_many_files(world, monkeypatch):
    """Each reflog file was capped, their number was not: a member that wrote
    many files of distinct ids into its own reflog directory had the tick
    read every one into memory and ask git about all of them, each tick."""
    monkeypatch.setattr(MO, "MAX_REFLOG", 8192)
    own = world["common"] / "logs" / "refs" / "heads" / "wave" / "w999" / "t1"
    own.mkdir(parents=True, exist_ok=True)
    for f in range(40):
        lines = "".join(f"{os.urandom(20).hex()} {os.urandom(20).hex()} t <t@x> 1 +0000\tx\n"
                        for _ in range(120))
        (own / f"r{f:02d}").write_text(lines)
    asked = []
    real = MO._missing

    def counting(repo, shas):
        asked.append(len(shas))
        return real(repo, shas)
    monkeypatch.setattr(MO, "_missing", counting)
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    MO.worktree_missing("w999", world["repo"], world["common"], state, world["run_dir"])
    assert asked and max(asked) <= 2 * 8192 // 80 + 4, asked


def test_the_reflog_scan_lists_a_bounded_number_of_files(world, monkeypatch):
    monkeypatch.setattr(MO, "MAX_REFLOGS", 5)
    own = world["common"] / "logs" / "refs" / "heads" / "wave" / "w999" / "t1"
    own.mkdir(parents=True, exist_ok=True)
    for f in range(12):
        (own / f"r{f:02d}").write_text("")
    got = MO._member_reflogs(world["common"] / "worktrees" / "t1", world["common"], "w999", "t1")
    assert len(got) == 5, got


@pytest.mark.parametrize("where", ["detached HEAD", "HEAD reflog"])
def test_a_commit_only_the_worktrees_head_names_is_found(world, where):
    """The member's branch back on main and its branch reflog gone: what still
    names its commit is the worktree's ``HEAD`` (detached) or its reflog."""
    tip = _member_commit(world)
    admin = world["common"] / "worktrees" / "t1"
    main = world["g"]("rev-parse", "main", cwd=world["repo"])
    if where == "detached HEAD":
        _member_git(world, "checkout", "-q", "--detach")
        (admin / "logs" / "HEAD").unlink()
    else:
        _member_git(world, "reset", "-q", "--hard", main)
    _member_git(world, "update-ref", "refs/heads/wave/w999/t1/head", main)
    shutil.rmtree(world["common"] / "logs" / "refs" / "heads" / "wave" / "w999" / "t1")
    _member_git(world, "read-tree", main)           # the index names main only
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    got = MO.worktree_missing("w999", world["repo"], world["common"], state, world["run_dir"])
    assert tip in got.get("t1", []), got


def test_an_index_over_its_limit_is_not_handed_to_git(world, monkeypatch):
    monkeypatch.setattr(MO, "MAX_REFLOG", 2)          # 32 bytes: no index is that small
    dst = world["run_dir"] / "copy" / "index"
    assert not MO._copy_index(world["common"] / "worktrees" / "t1", dst)
    assert not dst.exists()


def test_what_is_still_missing_is_scanned_again(world, monkeypatch):
    """An id the shared store still lacks after a pass is looked for again
    next tick, even when nothing in the worktree changed."""
    calls = []
    real = MO._missing

    def counting(repo, shas):
        calls.append(list(shas))
        return real(repo, shas)
    (world["own"] / "s.txt").write_text("staged\n")
    _member_git(world, "add", "s.txt")
    monkeypatch.setattr(MO, "_missing", counting)
    state = {"repo": str(world["repo"]), "agents": {"t1": {"worktree": str(world["own"])}}}
    for _ in range(2):
        got = MO.worktree_missing("w999", world["repo"], world["common"], state, world["run_dir"])
        assert len(got.get("t1", [])) == 1, got
    assert len(calls) == 2, calls


def test_the_interim_check_finds_a_forged_multi_pack_index(world, tmp_path):
    rec = tmp_path / "rec.json"
    world["g"]("repack", "-adq", cwd=world["repo"])
    world["g"]("multi-pack-index", "write", cwd=world["repo"])
    assert MO.verify_shared(world["repo"], rec)["ok"]
    midx = world["common"] / "objects" / "pack" / "multi-pack-index"
    data = bytearray(midx.read_bytes())
    data[-1] ^= 0xFF                                   # its checksum no longer holds
    os.chmod(midx, 0o644)
    midx.write_bytes(bytes(data))
    got = MO.verify_shared(world["repo"], rec)
    assert not got["ok"] and got["checked"]["midx"], got
