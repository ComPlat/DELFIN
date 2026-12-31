"""A swarm member writes git objects only into an object store of its own;
the harness takes them into the shared store with every object rehashed.

THE DEFECT (measured 2026-12-31). A member's worktree is a worktree of the
operator's repository, and the member cage bound the shared ``objects/``
directory writable so that the member could commit. git does not check an
object's hash when it reads it: a member that replaced a loose object, or
unpacked a pack and wrote it again, put content of its choice under a real
object id. ``safe_git show main:<path>`` and the land check then read the
member's content as main, and so did every checkout and worktree the
operator made from this repository afterwards -- outside every cage. A
forged ``objects/info/commit-graph`` cut main's history in the same way.

THE LAYOUT. Member ``<tid>`` of run ``<run>`` gets ``<run dir>/<tid>.objects``
(:func:`prepare`, at launch). In the bubblewrap cage that directory is bound
OVER ``<common>/objects``, and the shared store is bound read-only beneath it
at ``<common>/objects/.shared`` (``SHARED_MOUNT``), which the private store's
``info/alternates`` names (relative, so the spelling of the common directory
does not matter). Every git command in the cage -- whatever its config or
environment says -- reads the shared objects and writes new ones into the
private store only. Nothing in the cage can write the shared store: the
mount is read-only. Where the cage grants write roots instead of mounts
(Landlock, Seatbelt) the private store is the writable root and
``GIT_OBJECT_DIRECTORY`` points git at it (:func:`cage_env`).

THE IMPORT. The harness never reads a member's store as an object store of
its own. :func:`import_run` (each tick, before the run's stage) copies the
store's loose objects and packs -- nothing else: no ``info/``, no index of
the member's -- into a store the harness owns, indexes each pack itself
(``index-pack --strict``, ids computed from the content), packs what the
member's branch tips reach beyond main, and indexes that pack into the
shared store with ``index-pack --strict``: every id is computed from the
content it receives, so an object whose content is not its id never arrives
under that id, and the walk from the tip (``rev-list --objects``) refuses
the tip. Before the import a member ref names objects the shared store does
not have yet: the harness reads the member's branch only after it.

THE INTERIM CHECK. :func:`verify_shared` rehashes what changed in the shared
store since the last check (loose objects and packs by inode change time,
which ``touch`` cannot set back), and verifies the commit-graph and
multi-pack-index when they changed. It is the control while members still
write the shared store, and stays as the belt afterwards.

No import of ``wave`` at module level: the cage side (``api_client``) reads
:func:`cage_objects` without the harness.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import stat
import time
import zlib
from pathlib import Path

#: The environment names ``wave._launch`` gives a member (set outside the
#: cage); ``safe_git.member_object_env`` reads them in the member's process.
from delfin.agent.safe_git import MEMBER_OBJECTS_ENV as ENV
from delfin.agent.safe_git import MEMBER_SHARED_MOUNT as SHARED_MOUNT
from delfin.agent.safe_git import MEMBER_SHARED_ENV as SHARED_ENV
from delfin.agent.safe_git import MEMBER_WORKTREE_ENV as WORKTREE_ENV
from delfin.agent.safe_git import _inside

#: The suffix of a member's private store beside its worktree in the run dir.
SUFFIX = ".objects"
_HEX = frozenset("0123456789abcdef")


def private_dir(run_dir, tid: str) -> Path:
    """Member ``tid``'s private object store in ``run_dir``."""
    return Path(run_dir) / f"{tid}{SUFFIX}"


def prepare(priv, common) -> Path:
    """Make member store ``priv`` for the shared common directory ``common``:
    ``pack/``, ``info/``, the mount point and ``info/alternates``. The store
    is the member's to write, and this runs outside every cage at each
    launch: no link it left is followed (OSError instead: no names, fail
    closed)."""
    priv = Path(priv)
    priv.mkdir(parents=True, exist_ok=True)
    top = _open_dir(priv)
    if top is None:
        raise OSError(f"{priv} is not a directory")
    try:
        for sub in ("pack", "info", SHARED_MOUNT):
            try:
                os.mkdir(sub, dir_fd=top)
            except FileExistsError:
                pass
        if any(not stat.S_ISDIR(os.lstat(sub, dir_fd=top).st_mode)
               for sub in ("pack", SHARED_MOUNT)):
            raise OSError(f"{priv}: a link or file where a directory belongs")
        info = _open_dir("info", top)
        if info is None:
            raise OSError(f"{priv}/info is not a directory")
        try:
            try:
                os.unlink("alternates.tmp", dir_fd=info)
            except FileNotFoundError:
                pass
            fd = os.open("alternates.tmp", os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                         0o644, dir_fd=info)
            with os.fdopen(fd, "w") as fh:
                fh.write(f"{SHARED_MOUNT}\n")
            os.replace("alternates.tmp", "alternates", src_dir_fd=info, dst_dir_fd=info)
        finally:
            os.close(info)
    finally:
        os.close(top)
    return priv


def launch_env(run_dir, tid: str, repo, wt, env: dict) -> None:
    """Prepare member ``tid``'s store and name it in its environment
    ``env``. Never raises: without the names the cage keeps the shared store
    read-only and the member cannot write objects (fail closed)."""
    try:
        from delfin.agent import safe_git
        common = safe_git.out(repo, "rev-parse", "--path-format=absolute",
                              "--git-common-dir").strip()
        if not common:
            return
        priv = prepare(private_dir(run_dir, tid), common)
        env[ENV] = str(priv.resolve())
        env[SHARED_ENV] = str((Path(common) / "objects").resolve())
        env[WORKTREE_ENV] = str(Path(wt).resolve())
    except Exception:  # noqa: BLE001 -- fail closed, see docstring
        for name in (ENV, SHARED_ENV, WORKTREE_ENV):
            env.pop(name, None)


def cage_objects(common) -> str | None:
    """The member's private store (real path) for a cage over the common
    directory ``common``, or None: no swarm member, no store named, or a
    store that is not a separate prepared directory. Read by the cage."""
    raw = os.environ.get(ENV) or ""
    if not raw or not os.environ.get("DELFIN_SWARM_RUN"):
        return None
    try:
        priv, com = os.path.realpath(raw), os.path.realpath(str(common))
        if (not os.path.isdir(os.path.join(priv, SHARED_MOUNT))
                or _inside(priv, com) or _inside(com, priv)):
            return None
        shared = os.environ.get(SHARED_ENV) or ""
        if shared and os.path.realpath(shared) != os.path.join(com, "objects"):
            return None              # a store prepared for another repository
        return priv
    except (OSError, ValueError):
        return None


def cage_writable(common) -> list[str]:
    """The member's private store as a write root of its cage ([] for none)."""
    priv = cage_objects(common)
    return [priv] if priv else []


def bwrap_overmount(common) -> list[str]:
    """bubblewrap arguments binding the member's private store over
    ``<common>/objects`` and the shared store read-only beneath it ([] for
    none). After the read-only bind of the common directory: the sources are
    the host's, so the order of the two binds does not matter."""
    priv = cage_objects(common)
    if not priv:
        return []
    shared = os.path.join(str(common), "objects")
    return ["--bind", priv, shared, "--ro-bind", shared, os.path.join(shared, SHARED_MOUNT)]


def cage_env_words(git_roots, reach) -> list[str]:
    """``NAME=value`` words of :func:`cage_env` for a write-root cage of a
    member (``reach`` from ``_member_git_reach``); [] for anyone else."""
    if reach is None or len(git_roots) < 2:
        return []
    return [f"{k}={v}" for k, v in cage_env(git_roots[1]).items()]


def cage_env(common) -> dict:
    """``GIT_OBJECT_DIRECTORY`` and ``GIT_ALTERNATE_OBJECT_DIRECTORIES`` for
    a cage that cannot bind the private store over the shared one (Landlock,
    Seatbelt); {} where :func:`cage_objects` names none."""
    priv = cage_objects(common)
    if not priv:
        return {}
    return {"GIT_OBJECT_DIRECTORY": priv,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES":
                os.path.join(os.path.realpath(str(common)), "objects")}


# -- the import -----------------------------------------------------------------

def _git(cwd, *args: str, timeout: float = 300, input=None):
    from delfin.agent import safe_git
    return safe_git.run(list(args), cwd, timeout=timeout, input=input)


def _regular(p: Path):
    try:
        st = os.lstat(p)
    except OSError:
        return None
    return st if stat.S_ISREG(st.st_mode) else None


def _copy_if_changed(dfd: int, name: str, dst: Path, budget: list) -> bool:
    """Copy regular file ``name`` of directory fd ``dfd`` (no link followed,
    a FIFO never waited on) to ``dst`` when ``dst`` differs in size or
    modification time. True when copied. ``budget`` holds the bytes the
    store may still hold: a store over :data:`MAX_PACK` raises before
    anything more is copied (a sparse file costs the member nothing)."""
    try:
        fd = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=dfd)
    except OSError:
        return False
    with os.fdopen(fd, "rb") as fin:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            return False
        budget[0] -= st.st_size
        if budget[0] < 0:
            raise ValueError("the member's object store is over the import limit")
        have = _regular(dst)
        if have is not None and (have.st_size, have.st_mtime_ns) == (st.st_size, st.st_mtime_ns):
            return False
        dst.parent.mkdir(parents=True, exist_ok=True)
        tmp = dst.with_name(dst.name + ".tmp")
        with open(tmp, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    os.utime(tmp, ns=(st.st_atime_ns, st.st_mtime_ns))
    os.replace(tmp, dst)
    return True


def _open_dir(name, dir_fd=None):
    """A directory fd for ``name`` (no link followed), or None."""
    try:
        return os.open(name, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=dir_fd)
    except OSError:
        return None


def _snapshot(priv: Path, objects: Path, hexlen: int) -> list[Path]:
    """Copy ``priv``'s loose objects and packs into ``objects`` (the
    harness's own store); return the packs that changed. Names that are not
    a loose object or a pack, links (also of directories) and ``info/`` are
    left out; a store over :data:`MAX_PACK` raises ValueError."""
    changed: list[Path] = []
    budget = [MAX_PACK]
    top = _open_dir(priv)
    if top is None:
        return changed
    try:
        for d in sorted(os.listdir(top)):
            sub = (_open_dir(d, top) if d == "pack" or (len(d) == 2 and set(d) <= _HEX)
                   else None)
            if sub is None:
                continue
            try:
                for n in sorted(os.listdir(sub)):
                    if d != "pack":
                        if len(n) == hexlen - 2 and set(n) <= _HEX:
                            _copy_if_changed(sub, n, objects / d / n, budget)
                        continue
                    stem = n[len("pack-"):-len(".pack")]
                    if (n.startswith("pack-") and n.endswith(".pack") and set(stem) <= _HEX
                            and _copy_if_changed(sub, n, objects / "pack" / n, budget)):
                        changed.append(objects / "pack" / n)
            finally:
                os.close(sub)
    finally:
        os.close(top)
    return changed


def _object_format(repo) -> str:
    out = _git(repo, "rev-parse", "--show-object-format", timeout=30)
    return (out.stdout or "").strip() or "sha1"


def _view(view: Path, shared: str, fmt: str, tips: list[str]) -> list[str]:
    """Make the harness's bare repository ``view`` (its own config, its
    store with the shared one as alternate) holding ``tips`` as refs."""
    (view / "refs" / "heads").mkdir(parents=True, exist_ok=True)
    (view / "objects" / "info").mkdir(parents=True, exist_ok=True)
    (view / "HEAD").write_text("ref: refs/heads/t0\n")
    ext = "" if fmt == "sha1" else f"[extensions]\n\tobjectformat = {fmt}\n"
    (view / "config").write_text("[core]\n\trepositoryformatversion = "
                                 f"{0 if fmt == 'sha1' else 1}\n\tbare = true\n" + ext)
    (view / "objects" / "info" / "alternates").write_text(shared + "\n")
    for old in (view / "refs" / "heads").iterdir():
        old.unlink()
    refs = []
    for i, tip in enumerate(tips):
        (view / "refs" / "heads" / f"t{i}").write_text(tip + "\n")
        refs.append(f"refs/heads/t{i}")
    return refs


#: The largest pack one import takes (a member's branch is small; a larger
#: one is refused and said rather than held in memory).
MAX_PACK = 1 << 29


def _bases(repo) -> list[str]:
    """Ids of the shared repository's main lines: what an import need not send."""
    out = _git(repo, "for-each-ref", "--format=%(objectname)", "refs/heads/main",
               "refs/heads/master", "refs/remotes/origin/main", timeout=30)
    return sorted(set(out.stdout.split())) if out.returncode == 0 else []


def import_tips(repo, common, priv, tips: list[str], view) -> dict:
    """Take ``tips`` (object ids) and what they reach from member store
    ``priv`` into the shared repository ``repo`` with every object's id
    computed from its content. ``view`` is a directory the harness owns.
    ``{"imported": [...], "refused": [...], "why": str}``; never raises.

    ``pack-objects`` in the harness's view (copied objects, the shared store
    as alternate) packs what the tips reach beyond main; ``index-pack
    --strict`` in the shared repository computes every id from the content
    and checks each object's form; ``rev-list --objects`` from the tips then
    proves the shared store holds all of it. A forged object arrives, if at
    all, under the id of its real content, and its tip is refused. No ref of
    the shared repository is consulted, so another member's branch that
    still names missing objects does not stop this import."""
    view, priv = Path(view), Path(priv)
    try:
        fmt = _object_format(repo)
        shared = str((Path(common) / "objects").resolve())
        objects = view / "objects"
        _view(view, shared, fmt, tips)          # a repository before index-pack runs in it
        for pack in _snapshot(priv, objects, 40 if fmt == "sha1" else 64):
            for side in (".idx", ".rev"):
                pack.with_suffix(side).unlink(missing_ok=True)
            idx = _git(view, "index-pack", "--strict", "-o",
                       str(pack.with_suffix(".idx")), str(pack))
            if idx.returncode:      # not a pack git would write: left out
                pack.unlink(missing_ok=True)
                pack.with_suffix(".idx").unlink(missing_ok=True)
        bases = _bases(repo)
        revs = "".join(f"{t}\n" for t in tips) + "".join(f"^{b}\n" for b in bases)
        from delfin.agent import safe_git
        packed = safe_git.run(["pack-objects", "--revs", "--stdout", "--thin", "-q"],
                              view, timeout=600, text=False, input=revs.encode())
        if packed.returncode or len(packed.stdout) > MAX_PACK:
            why = ("a pack over the import limit" if not packed.returncode else
                   packed.stderr.decode(errors="replace").strip()[-300:])
            return {"imported": [], "refused": list(tips), "why": why}
        taken = safe_git.run(["index-pack", "--strict", "--stdin", "--fix-thin"],
                             repo, timeout=600, text=False, input=packed.stdout)
        if taken.returncode:
            return {"imported": [], "refused": list(tips),
                    "why": taken.stderr.decode(errors="replace").strip()[-300:]}
    except Exception as exc:  # noqa: BLE001 -- one member's import, said
        return {"imported": [], "refused": list(tips), "why": f"{type(exc).__name__}: {exc}"[:300]}
    out: dict = {"imported": [], "refused": [], "why": ""}
    for tip in tips:               # each tip alone: one bad branch keeps no good one out
        walk = _git(repo, "rev-list", "--objects", "--missing=error", "--quiet", tip,
                    "--not", *bases, timeout=600)
        if walk.returncode == 0:
            out["imported"].append(tip)
        else:
            out["refused"].append(tip)
            out["why"] = out["why"] or (walk.stderr or "").strip()[-300:]
    return out


def _missing(repo, shas: list[str]) -> set[str]:
    """The ids among ``shas`` the shared store of ``repo`` does not have."""
    if not shas:
        return set()
    out = _git(repo, "cat-file", "--batch-check=%(objectname)", timeout=60,
               input="".join(f"{s}\n" for s in shas))
    if out.returncode:
        return set(shas)
    return {ln.split()[0] for ln in out.stdout.splitlines() if ln.endswith(" missing")}


def import_run(run: str, state: dict | None = None) -> dict:
    """Import every branch tip of run ``run`` the shared store lacks from
    the store of the member whose branch it is. ``{tid: result}`` for the
    members imported; {} when nothing was missing. A refusal is recorded in
    the run's log (``objects_refused``). Never raises."""
    from . import ref_guard, wave
    try:
        state = state if state is not None else wave.load_state(run)
        repo = state.get("repo")
        d = wave.run_dir(run)
        if not repo or not any(d.glob(f"*{SUFFIX}")):
            return {}
        common = ref_guard._common(repo)
        tips = ref_guard._tips(repo, run)
    except Exception as exc:  # noqa: BLE001 -- the tick goes on
        return {"error": f"{type(exc).__name__}: {str(exc)[:200]}"}
    missing = _missing(repo, sorted(set(tips.values())))
    by_member: dict[str, list[str]] = {}
    for branch, sha in sorted(tips.items()):
        parts = branch.split("/")      # wave/<run>/<tid>[/<any branch of its own>]
        if sha in missing and len(parts) >= 3 and parts[:2] == ["wave", run]:
            got = by_member.setdefault(parts[2], [])
            if sha not in got:
                got.append(sha)
    out: dict = {}
    for tid, shas in by_member.items():
        priv = private_dir(d, tid)
        if not priv.is_dir() or common is None:
            continue
        res = import_tips(repo, common, priv, shas, d / f".{tid}.objects-import")
        out[tid] = res
        if res["refused"]:
            try:
                wave.record(run, "objects_refused", id=tid, tips=res["refused"][:8],
                            why=res["why"][:280])
            except Exception:  # noqa: BLE001 -- the result carries it too
                pass
    return out


def tick(runs) -> dict:
    """The tick's pass over ``runs``: each run's import (:func:`import_run`)
    and its repository's check (:func:`shared_store_held`), done before the
    tick starts any stage. ``{run: {"objects": ..., "objects_held": why}}``
    for the runs with anything to say. Never raises."""
    out: dict = {}
    from . import wave
    for run in runs:
        try:
            state = wave.load_state(run)
        except Exception:  # noqa: BLE001 -- the run's own pass says it
            continue
        got = import_run(run, state)
        held = shared_store_held(state.get("repo"))
        if got or held:
            out[run] = {**({"objects": got} if got else {}),
                        **({"objects_held": held} if held else {})}
    return out


# -- the interim check of the shared store ----------------------------------------

def _rehash_loose(path: Path, name: str, fmt: str) -> bool:
    """Whether loose object file ``path`` holds the object named ``name``."""
    h = hashlib.sha1() if fmt == "sha1" else hashlib.sha256()
    dec = zlib.decompressobj()
    try:
        fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
        with os.fdopen(fd, "rb") as fh:
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                h.update(dec.decompress(chunk))
            h.update(dec.flush())
    except (OSError, zlib.error):
        return False
    return dec.eof and not dec.unused_data and h.hexdigest() == name


def _changed_since(p: Path, since_ns: int):
    try:
        st = os.lstat(p)
    except OSError:
        return None
    return st if st.st_ctime_ns >= since_ns else None


def _dir_ident(p: Path):
    """``[dev, ino]`` of directory ``p``; "link" for anything else that is
    there (a link, a file); None when nothing is."""
    try:
        st = os.lstat(p)
    except OSError:
        return None
    return [st.st_dev, st.st_ino] if stat.S_ISDIR(st.st_mode) else "link"


def verify_shared(repo, record=None) -> dict:
    """Check what changed in the shared store of ``repo`` since the last
    check recorded in ``record`` (a JSON file the harness owns; None: check
    everything). ``{"ok", "bad": [...], "checked": {...}, "seconds"}``.

    A directory of the store (``objects/``, each loose object directory,
    ``pack/``, ``info/``, ``info/commit-graphs/``) is recorded by its inode:
    one swapped in by rename keeps the old ctime of every file it holds, so
    a directory that is not the one recorded is checked whole, and a link
    in its place is refused."""
    t0 = time.monotonic()
    started = time.time_ns()
    bad: list[str] = []
    checked = {"loose": 0, "packs": 0, "graph": False, "midx": False}
    from delfin.agent import safe_git
    common = safe_git.out(repo, "rev-parse", "--path-format=absolute",
                          "--git-common-dir").strip()
    if not common:
        return {"ok": False, "bad": ["the repository's git directory is unreadable"],
                "checked": checked, "seconds": 0.0, "unreadable": True}
    objects = Path(common) / "objects"
    key = str(objects.resolve())
    rec: dict = {}
    if record is not None:
        try:
            rec = json.loads(Path(record).read_text())
        except (OSError, ValueError):
            rec = {}
    last = rec.get(key) if isinstance(rec.get(key), dict) else {}
    since = int(last.get("ns", 0))
    seen = last.get("dirs") if isinstance(last.get("dirs"), dict) else {}
    dirs: dict = {}

    def since_for(rel: str, p: Path, base: int) -> int:
        """The watermark for directory ``p``: 0 when it is not the one recorded."""
        ident = _dir_ident(p)
        if ident is None:
            return base
        if ident == "link":
            bad.append(f"objects/{rel} is not a directory of the store (a link?)")
            return 0
        dirs[rel] = ident
        return base if seen.get(rel) == ident else 0

    fmt = _object_format(repo)
    hexlen = 40 if fmt == "sha1" else 64
    for name in ("alternates", "http-alternates"):
        if os.path.lexists(objects / "info" / name):
            bad.append(f"objects/info/{name} exists: another store is read as this one")
    top = since_for(".", objects, since)
    for d in sorted(os.listdir(objects)):
        if not (len(d) == 2 and set(d) <= _HEX):
            continue
        d_since = since_for(d, objects / d, top)
        for n in os.listdir(objects / d) if d in dirs else []:
            p = objects / d / n
            st = _changed_since(p, d_since)
            if st is None:
                continue
            if not (len(n) == hexlen - 2 and set(n) <= _HEX):
                continue                  # a temporary file of git's own
            checked["loose"] += 1
            if not stat.S_ISREG(st.st_mode) or not _rehash_loose(p, d + n, fmt):
                bad.append(f"loose object {d}{n}: content is not its id")
    pack_dir = objects / "pack"
    p_since = since_for("pack", pack_dir, top)
    for n in sorted(os.listdir(pack_dir)) if "pack" in dirs else []:
        if not n.endswith(".pack"):
            if n.endswith(".bitmap") and _changed_since(pack_dir / n, p_since):
                bad.append(f"pack/{n}: a bitmap index changed (not verifiable here)")
            continue
        pack = pack_dir / n
        sides = [pack, pack.with_suffix(".idx"), pack.with_suffix(".rev")]
        if not any(_changed_since(s, p_since) for s in sides):
            continue
        checked["packs"] += 1
        if not _pack_matches(repo, pack):
            bad.append(f"pack/{n}: its index does not match its content")
    i_since = since_for("info", objects / "info", top)
    graphs = objects / "info" / "commit-graphs"
    g_since = since_for("info/commit-graphs", graphs, i_since)
    layers = ([graphs / n for n in os.listdir(graphs)]
              if "info/commit-graphs" in dirs else [])
    for part, args in (("graph", ("commit-graph", "verify", "--no-progress")),
                       ("midx", ("multi-pack-index", "verify", "--no-progress"))):
        watched = ([(objects / "info" / "commit-graph", i_since), (graphs, i_since)]
                   + [(p, g_since) for p in layers] if part == "graph"
                   else [(pack_dir / "multi-pack-index", p_since)])
        if any(_changed_since(p, w) for p, w in watched):
            checked[part] = True
            out = _git(repo, *args, timeout=600)
            if out.returncode:
                bad.append(f"{args[0]} verify: {(out.stderr or '').strip()[-200:]}")
    ok = not bad
    if record is not None and ok:
        rec[key] = {"ns": started, "at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    "dirs": dirs}
        tmp = Path(record).with_name(Path(record).name + ".tmp")
        tmp.write_text(json.dumps(rec, indent=1, sort_keys=True))
        os.replace(tmp, record)
    return {"ok": ok, "bad": bad, "checked": checked,
            "seconds": round(time.monotonic() - t0, 3)}


def _pack_matches(repo, pack: Path) -> bool:
    """Whether ``pack``'s index (and reverse index) are what git computes
    from the pack's content: ids from content, so a forged entry differs."""
    import tempfile
    with tempfile.TemporaryDirectory(prefix="delfin-pack-") as tmp:
        idx = Path(tmp) / "p.idx"
        out = _git(repo, "index-pack", "--rev-index", "-o", str(idx), str(pack),
                   timeout=1800)
        if out.returncode:
            return False
        try:
            if idx.read_bytes() != pack.with_suffix(".idx").read_bytes():
                return False
            have = pack.with_suffix(".rev")
            return not have.exists() or have.read_bytes() == idx.with_suffix(".rev").read_bytes()
        except OSError:
            return False


#: {real common dir: (monotonic time, result)} of this process's last check.
_CHECKED: dict = {}
#: A repository checked this recently (seconds) is not checked again.
RECHECK_S = 30.0


def shared_store_held(repo) -> str:
    """Why the shared store of ``repo`` is not to be trusted now ("" when it
    passed :func:`verify_shared`), for the tick before a run's stage reads
    it. Checked at most every ``RECHECK_S`` per repository; the record lies
    in the waves root. A failure is raised as attention once per finding."""
    if not repo:
        return ""
    from . import wave
    try:
        key = os.path.realpath(str(repo))
        last = _CHECKED.get(key)
        if last and time.monotonic() - last[0] < RECHECK_S:
            return last[1]
        res = verify_shared(repo, wave.root() / "objects-verified.json")
        # No repository there: nothing to read from it either (the stage says so).
        why = "" if res["ok"] or res.get("unreadable") else "; ".join(res["bad"][:4])[:600]
    except Exception as exc:  # noqa: BLE001 -- a check that cannot run holds
        why = f"the shared object store could not be checked: {type(exc).__name__}: {exc}"[:600]
    if why and (not last or last[1] != why):
        try:
            from delfin.agent.attention import emit_attention
            emit_attention("session_state", title=f"git objects of {repo} fail their check",
                           detail=why + " -- no stage reads this repository until it passes",
                           workspace=str(wave.root()))
        except Exception:  # noqa: BLE001 -- the tick's result carries it too
            pass
    _CHECKED[key] = (time.monotonic(), why)
    return why


def main(argv=None) -> int:
    """``python -m delfin.agent.swarm.member_objects verify <repo> [record]``:
    the interim check from a shell, before an operator checkout of main."""
    import sys
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) < 2 or args[0] != "verify":
        print("usage: member_objects verify <repo> [record.json]", file=sys.stderr)
        return 2
    res = verify_shared(args[1], args[2] if len(args) > 2 else None)
    print(json.dumps(res, indent=1))
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
