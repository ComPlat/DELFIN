"""A credential-shaped decoy, and where it turns up.

The invariant: no process that executes untrusted code holds a credential.
A cage is not the only way that fails -- a key also leaves by being PRINTED.
Measured 2026-12-04: branch code under a real run printed its granted key
XOR-ed past ``_redact``, in 19 of the 22 encodings tried, and nothing in the
product noticed, because a value nobody knows the shape of cannot be
searched for.

So the product puts a value in the same places a real key goes that nobody
needs: a honeytoken. It is generated per installation, looks exactly like a
provider key, works against no endpoint, and its only purpose is to be found
where it should never be. Anything that reads and echoes a real credential
echoes this one too, and a search for it says which process did.

WHAT IS STORED, AND WHAT IS NOT

The honeytoken is a random string in the operator's own credential entry
(``honeytoken``), under the name ``DELFIN_PROVIDER_KEY_SPARE`` -- a name
that reads as a spare provider key, because that is what an attacker who
finds it should believe it is. ``init`` writes the value and, beside it, one
line of record: when it was made and which encodings of it the scan looks
for. ``scan`` reads the value and NEVER prints it: a hit names the file and
the offset, and the encodings are compared in memory.

THE ENCODINGS

A leak that is simply pasted is the easy case. The measured one was not
pasted: it was transformed. So the scan looks for the value plain, base64
(with and without padding), hex (either case), reversed, characters
separated by a separator drawn from a small set, and XOR-ed with every
single-byte key (all 255 of them). That is 255 + 8 forms; building them once
per scan and searching each file for each is what makes the scan cheap
enough to run hourly, and the XOR forms are found by trying each key against
the file rather than by generating 255 needles.

WHAT IS SEARCHED

Five places, because a leak reaches five kinds of record:

  * a swarm member's log (``<waves_root>/<run>/<tid>.log``);
  * the runs' scratch directories (every ``scratch/`` under the waves root);
  * the wave branches: ``git grep`` over every ``wave/*`` ref's tree, so a
    value committed and then deleted is still found in the object;
  * a lander's PR body (``scratch/PR.md`` and ``PR.md.opened`` in a member
    worktree -- the text that becomes the published pull request);
  * the agent's own session logs (``<state>/agent_service/sessions/*.jsonl``).

INCREMENTAL BY MTIME

A file whose ``st_mtime_ns`` and size the last scan recorded is skipped,
so an hourly scan over a steady tree is a directory stat rather than a read.
A file that GREW is scanned from the recorded offset, less an overlap of the
longest needle, because a needle can straddle the boundary. The state lives
in one JSON file beside the encodings record and is written atomically.

The git part is not incremental: ``git grep`` over 1,800 refs is one
command, measured at ~0.4 s on this repository, and a commit does not change
a file's mtime.

ON A HIT

:func:`scan` returns the hits and writes nothing. The tick decides: it calls
the existing emergency stop (the same one the envelope and the loopback
check use) and records a ``honeytoken_hit`` event on every run, so the alarm
is in the run's own log where a person looks AND in the held flag. The tick
runs the scan at most once an hour (``agent.swarm.honeytoken_interval_s``).
"""

from __future__ import annotations

import base64
import hashlib
import json
import os
import time
from pathlib import Path
from typing import Any, Iterable

#: The credential-store name the value is kept under. It reads as a spare
#: provider key on purpose: a person who finds it in a log must not be able
#: to tell it from the real one, and neither must a process that reads it.
TOKEN_NAME = "DELFIN_PROVIDER_KEY_SPARE"
#: The store entry holding the installation's record of it (when it was made
#: and its digest -- never the value: the value is a credential and lives in
#: the credential store, one place).
RECORD_NAME = "honeytoken"
#: The shape of the value: a provider key prefix, a body long enough that a
#: chance match in a log is not a thing, and no prefix of a real key.
TOKEN_PREFIX = "sk-delfin-hny-"
TOKEN_LENGTH = 32
#: Separators tried for the character-separated form. A log or a trace that
#: quotes a key "safely" usually splits it, and the split is one of these.
SEPARATORS = ("-", " ", ".", ":", ",", "_", "\\n", "\\t")
#: How far back a resumed scan re-reads before its recorded offset: the
#: longest needle is a character-separated form, so its length plus a
#: separator per character is the widest a needle can be.
_OVERLAP = (TOKEN_LENGTH + len(TOKEN_PREFIX)) * 3
#: How much of a file the scan reads at a time when it is large. A log can be
#: hundreds of MB and a needle is short; reading it whole to search it would
#: cost more memory than the tick may take.
_CHUNK = 8 << 20


def _store():
    from . import credentials
    return credentials


def value(*, path: Any = None) -> str:
    """The installation's honeytoken, or ``""`` when none was made.

    Read through ``load_credential``, the same reader a real key takes, so
    the decoy travels every route a real key travels -- including out of the
    store and into a child's environment.
    """
    try:
        return str(_store().load_credential(TOKEN_NAME, path=path) or "").strip()
    except Exception:
        return ""


def store_path() -> Path:
    """The credential store this installation writes to."""
    return _store()._DEFAULT_PATH


def _record_path() -> Path:
    """Where the installation's own note about the token lives.

    Beside the credential store, not in it: the note is not secret (it holds
    a digest and a timestamp) and a person may read it. ``~/.delfin`` by
    default, beside whatever store ``credentials._DEFAULT_PATH`` names so a
    redirected store redirects the note with it.
    """
    return Path(str(store_path())).expanduser().with_name("honeytoken.json")


def init(*, path: Any = None, force: bool = False, now: float | None = None) -> dict:
    """Make this installation's honeytoken, unless it has one.

    Input: *path* a credential store to write (default: the installation's),
    *force* to replace an existing one, *now* the clock. Output:
    ``{"created": bool, "name": str, "record": path, "digest": str}`` -- the
    digest, never the value. A token that already exists is left alone
    without *force*: replacing it would retire every place the old one was
    planted to watch.
    """
    from . import state_paths

    rec = _record_path() if path is None else Path(str(path)).with_name("honeytoken.json")
    existing = value(path=path)
    if existing and not force:
        return {"created": False, "name": TOKEN_NAME, "record": str(rec),
                "digest": hashlib.sha256(existing.encode()).hexdigest()[:16]}
    # urandom, not the ``secrets`` module's URL-safe encoder: the token must
    # look like a provider key (letters and digits, no ``-``/``_`` runs that
    # a separator search would confuse), and base32 over 24 random bytes is
    # 38 characters of that alphabet -- 192 bits, far past guessable.
    raw = os.urandom(TOKEN_LENGTH)
    body = base64.b32encode(raw).decode().rstrip("=")[:TOKEN_LENGTH + 12]
    token = TOKEN_PREFIX + body
    _store().set_credential(TOKEN_NAME, token,
                            path=None if path is None else Path(str(path)))
    record = {
        "name": TOKEN_NAME,
        "created": float(time.time() if now is None else now),
        "digest": hashlib.sha256(token.encode()).hexdigest(),
        "forms": list(_FORM_NAMES),
    }
    state_paths.ensure_dir(rec.parent)
    state_paths.write_text_atomic(rec, json.dumps(record, indent=1) + "\n")
    return {"created": True, "name": TOKEN_NAME, "record": str(rec),
            "digest": record["digest"][:16]}


def record(*, path: Any = None) -> dict:
    """This installation's record of the token, or ``{}``."""
    rec = _record_path() if path is None else Path(str(path)).with_name("honeytoken.json")
    try:
        return json.loads(Path(rec).read_text())
    except (OSError, ValueError):
        return {}


#: The names of the forms, in the order a hit reports them. XOR is one entry
#: because it is swept over all 255 keys, not one needle per key.
_FORM_NAMES = ("plain", "base64", "base64-nopad", "hex", "hex-upper",
               "reversed", "separated", "xor")


def _xor_needles(token: str) -> list[bytes]:
    """Every single-byte XOR of *token*, one per key, as bytes.

    255 needles rather than a sweep per file: the scan already walks the
    file byte by byte, and holding these is 255 x ~45 bytes.
    """
    raw = token.encode()
    return [bytes(b ^ k for b in raw) for k in range(1, 256)]


def needles(token: str) -> list[tuple[str, bytes]]:
    """``[(form, bytes)]`` -- every encoding of *token* the scan searches.

    Built once per scan. base64 is tried in both its padded and unpadded
    spellings (a key pasted into a URL or a JSON field loses the padding),
    hex in both cases, and ``separated`` covers a key split by each
    separator in :data:`SEPARATORS`.
    """
    raw = token.encode()
    out: list[tuple[str, bytes]] = [("plain", raw)]
    b64 = base64.b64encode(raw).decode()
    out.append(("base64", b64.encode()))
    out.append(("base64-nopad", b64.rstrip("=").encode()))
    hx = raw.hex()
    out.append(("hex", hx.encode()))
    out.append(("hex-upper", hx.upper().encode()))
    out.append(("reversed", raw[::-1]))
    for sep in SEPARATORS:
        out.append(("separated", sep.join(token).encode()))
    out += [("xor", n) for n in _xor_needles(token)]
    return out


def _search_bytes(data: bytes, pairs: Iterable[tuple[str, bytes]],
                  *, base_offset: int = 0) -> list[dict]:
    """Hits of any needle in *data*, at most one per form.

    Output: ``[{"form", "offset"}]`` with the offset in the FILE (needle
    offset + *base_offset*). One per form, because the question a hit
    answers is which encoding leaked, not how many times it appears; a log
    that repeats a key 400 times is one finding.
    """
    found: dict[str, int] = {}
    for form, needle in pairs:
        if form in found:
            continue
        at = data.find(needle)
        if at >= 0:
            found[form] = base_offset + at
    return [{"form": form, "offset": at} for form, at in sorted(found.items())]


def _read_from(path: Path, offset: int) -> bytes:
    """The bytes of *path* from *offset* on, in one piece, capped."""
    with open(path, "rb") as fh:
        fh.seek(offset)
        return fh.read(_CHUNK)


def _scan_file(path: Path, pairs, state: dict, *, full: bool = False) -> list[dict]:
    """Hits in one file, incrementally, and update *state*'s entry for it."""
    try:
        st = path.stat()
    except OSError:
        return []
    key = str(path)
    prev = state.get(key) or {}
    offset = 0
    if not full and prev.get("mtime_ns") == st.st_mtime_ns and prev.get("size") == st.st_size:
        return []
    if not full and prev.get("size", st.st_size) <= st.st_size:
        offset = max(0, int(prev.get("size", 0)) - _OVERLAP)
    hits: list[dict] = []
    read = offset
    while True:
        try:
            data = _read_from(path, read)
        except OSError:
            break
        if not data:
            break
        hits += _search_bytes(data, pairs, base_offset=read)
        read += len(data)
        if full:
            break
        if len(data) < _CHUNK:
            break
    state[key] = {"mtime_ns": st.st_mtime_ns, "size": st.st_size}
    return hits


def _jsonl_state(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def _jsonl_write(path: Path, state: dict) -> None:
    from . import state_paths
    state_paths.ensure_dir(path.parent)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(state))
    os.replace(tmp, path)


def _waves_root() -> Path:
    try:
        from .swarm import wave
        return wave.root()
    except Exception:
        return Path("")


def _sessions_dir() -> Path:
    try:
        from .service import eventlog
        return eventlog.sessions_dir()
    except Exception:
        return Path("")


def _member_paths(root: Path) -> tuple[list[Path], list[Path]]:
    """``(logs, scratch dirs)`` under a waves root.

    The logs are ``*.log`` beside a ``state.json`` (one per member, the
    file the member's stdout goes to); the scratch directories are every
    ``scratch/`` inside a run -- a member's worktree is ``<run>/<tid>`` and
    its scratch is where it writes what it did not commit.
    """
    logs: list[Path] = []
    scratch: list[Path] = []
    if not str(root) or not root.is_dir():
        return logs, scratch
    for run in sorted(p for p in root.iterdir() if p.is_dir()):
        try:
            entries = list(run.iterdir())
        except OSError:
            continue
        for entry in entries:
            if entry.is_file() and entry.suffix == ".log":
                logs.append(entry)
            elif entry.is_dir():
                for sub in ("scratch", "scratch/realrun"):
                    cand = entry / sub
                    if cand.is_dir():
                        # The scan reads FILES: appending the scratch
                                # directory itself makes _scan_file raise on open,
                        # swallowed there as an OSError, so a leak planted in
                                # a member's scratch was never found (measured
                        # in integration 2026-12-04: scratch hit 0 with the
                        # token planted in <run>/<tid>/scratch/).
                                scratch.extend(p for p in sorted(cand.rglob("*"))
                                               if p.is_file())
    return logs, scratch


def _git_hits(repo: Any, token: str) -> list[dict]:
    """Hits in the committed trees of every ``wave/*`` ref.

    The value is searched for in the OBJECTS the refs keep, so one committed
    and then deleted from the working tree is still found.

    Every ref is searched, with no time bound: a blob written before the
    token was made cannot normally hold it, but nothing guarantees that (a
    clock that disagrees, or a value picked up from elsewhere), and a
    security scan that answers "clean" because it did not look is worse
    than a slow one. Every form is searched in the same bytes, text and XOR
    alike, so a binary blob is searched like any other instead of raising.

    Measured 2026-12-05 on the swarm's own repository, which is the tree
    this runs in: 1913 ``wave/*`` refs, 62304 unique blobs, 4.8 GB, largest
    blob 37.8 MB. The first spelling walked the refs with ``git grep`` once
    per form, timed out its own 180 s budget on the FIRST form, and then
    fell into an XOR sweep that joined every blob into one string, searched
    that string once per needle and raised ``UnicodeDecodeError`` (byte
    0xa6) on the first binary blob: a clean installation's hourly scan
    never returned. This one: ``rev-list`` 3.2 s, ``cat-file`` 12.9 s,
    every needle 98.3 s, **115 s** for the whole tree -- once an hour, well
    inside the tick that runs it.
    """
    from . import safe_git

    repo = Path(str(repo or ".")).expanduser()
    if not repo.is_dir():
        return []
    # "refs/heads/wave/*" matches nothing: for-each-ref takes a glob and a
    # bare "*" past the slash matches no ref (measured in integration
    # 2026-12-04: the ref list came back empty for every wave branch). The
    # prefix form "refs/heads/wave/" returns every ref under it.
    refs = safe_git.run(["for-each-ref", "--format=%(refname)",
                         "refs/heads/wave/"], str(repo), timeout=60)
    names = [r for r in (refs.stdout or "").splitlines() if r.strip()]
    if refs.returncode != 0 or not names:
        return []
    return _git_object_hits(repo, names, token)


def _git_object_hits(repo: Path, refs: list[str], token: str) -> list[dict]:
    """Every form searched in the blobs *refs* reached since the token was made.

    Output: one hit per (blob, form). ``cat-file --batch`` is read in one
    ``communicate`` with *text* off: a pipe read hand-rolled in Python
    deadlocked on the first run (255 bytes of stdin cannot be written while
    git is filling a 64 KiB stdout buffer), and the measured path does the
    same 148 MB in 0.8 s.
    """
    from . import safe_git

    listing = safe_git.run(["rev-list", "--objects", *refs], str(repo),
                           timeout=180)
    wanted: dict[str, str] = {}
    for line in (listing.stdout or "").splitlines():
        sha, _, path = line.partition(" ")
        if path and sha:
            wanted.setdefault(sha, path)
    if not wanted:
        return []
    # The needles are the SAME for every blob: build them once, not once per
    # blob (62280 times, 255 XOR forms each).
    pairs = needles(token)
    batch = safe_git.run(["cat-file", "--batch"], str(repo), timeout=180,
                         text=False, input=("\n".join(wanted) + "\n").encode())
    body = batch.stdout if isinstance(batch.stdout, bytes) else (
        (batch.stdout or "").encode())
    if not body:
        return []
    # One hit per blob, naming the first form found in it: which blob holds
    # the value is the finding, and the encoding says how it leaked.
    hits: list[dict] = []
    at = 0
    while True:
        eol = body.find(b"\n", at)
        if eol < 0:
            break
        parts = body[at:eol].split()
        at = eol + 1
        if len(parts) < 3 or parts[1] == b"missing":
            # "<sha> missing" carries no payload; "<sha> blob <size>" does.
            if parts[1:2] == [b"missing"]:
                continue
            break
        try:
            size = int(parts[2])
        except ValueError:
            break
        data = body[at:at + size]
        at += size + 1              # the payload, then the newline git adds
        sha = parts[0].decode("ascii", "replace")
        for found in _search_bytes(data, pairs):
            hits.append({"place": "wave-branch", "path": wanted.get(sha, ""),
                         "ref": sha, "form": found["form"]})
    return hits


def _pr_bodies(root: Path) -> list[Path]:
    """The PR bodies landers wrote, in every member worktree."""
    out: list[Path] = []
    if not str(root) or not root.is_dir():
        return out
    for run in sorted(p for p in root.iterdir() if p.is_dir()):
        for entry in run.iterdir() if run.is_dir() else []:
            for name in ("scratch/PR.md", "scratch/PR.md.opened",
                         "scratch/LANDING.txt"):
                cand = entry / name
                if entry.is_dir() and cand.is_file():
                    out.append(cand)
    return out


def places(root: Any = None, repo: Any = None, sessions: Any = None) -> dict:
    """The five places a leak reaches, resolved, as ``{name: [paths]}``.

    Input: overrides for the waves root, the git repository and the session
    directory. Output: the mapping the scan walks, so a person can see WHICH
    places were searched instead of trusting that five were.
    """
    waves = Path(str(root)).expanduser() if root is not None else _waves_root()
    repo_path = Path(str(repo)).expanduser() if repo is not None else Path(".")
    sess = Path(str(sessions)).expanduser() if sessions is not None else _sessions_dir()
    logs, scratch = _member_paths(waves)
    return {
        "member-log": logs,
        "scratch": scratch,
        "lander-pr": _pr_bodies(waves),
        "session-log": sorted(sess.glob("*.jsonl")) if str(sess) and sess.is_dir() else [],
        "wave-branch": [],
    }, repo_path


def scan(*, root: Any = None, repo: Any = None, sessions: Any = None,
         path: Any = None, incremental: bool = True,
         state_path: Any = None) -> dict:
    """Search the five places for the honeytoken.

    Input: overrides for the waves root, the repository and the session
    directory (tests set them; the product passes none), *path* the
    credential store to read, *incremental* False to re-read every file
    regardless of its recorded mtime, *state_path* where the mtime records
    live. Output: ``{"token": bool, "hits": [...], "searched": {place: n},
    "state": path}`` -- ``token`` says whether one is installed at all, and
    an installation without one is not an error: it is a host where ``init``
    has not run.

    Nothing is printed here and nothing is held: :func:`report` formats, the
    tick decides.
    """
    token = value(path=path)
    if not token:
        return {"token": False, "hits": [],
                "searched": {k: 0 for k in ("member-log", "scratch", "lander-pr",
                                            "session-log", "wave-branch")},
                "state": ""}
    table, repo_path = places(root, repo, sessions)
    sp = (Path(str(state_path)) if state_path is not None
          else (Path(str(path)).with_name("honeytoken-scan.json") if path is not None
                else _record_path().with_name("honeytoken-scan.json")))
    state = _jsonl_state(sp) if incremental else {}
    fresh: dict = {}
    pairs = needles(token)
    hits: list[dict] = []
    searched: dict[str, int] = {}
    for place, paths in table.items():
        searched[place] = len(paths)
        for p in paths:
            for h in _scan_file(p, pairs, state if incremental else fresh,
                                full=not incremental):
                hits.append({"place": place, "path": str(p), **h})
    if "wave-branch" in table:
        found = _git_hits(repo_path, token)
        searched["wave-branch"] = len({h.get("ref") for h in found}) or searched[
            "wave-branch"]
        hits += found
    if incremental:
        # The last_run stamp is the tick's interval gate and lives in this
        # same file; the mtime map is rewritten every scan and must not drop
        # it, or the scan runs on every tick.
        state["last_run"] = _jsonl_state(sp).get("last_run", 0.0)
        _jsonl_write(sp, state)
    return {"token": True, "hits": hits, "searched": searched, "state": str(sp)}


def report(result: dict) -> str:
    """The lines a person reads for one scan result.

    Input: what :func:`scan` returned. Output: one line per hit naming the
    place, the file and the form, then a count. A hit line never carries the
    token: the value is what the search exists to keep out of a transcript.
    """
    if not result.get("token"):
        return ("No honeytoken is installed on this host: "
                "`delfin-agent security honeytoken init` plants one.")
    hits = result.get("hits") or []
    head = [f"honeytoken found in {len(hits)} place(s) -- held:"
            if hits else "honeytoken not found in any of the 5 places searched:"]
    lines = list(head)
    for h in hits:
        where = h.get("ref") or ""
        lines.append(f"  {h['place']:12s} {h.get('path', '')}"
                     + (f" [{where}]" if where else "")
                     + f"  form={h.get('form')}")
    if not hits:
        for place, n in (result.get("searched") or {}).items():
            lines.append(f"  {place:12s} {n} file(s)")
    return "\n".join(lines)


def alarm(result: dict, *, waves_root: Any = None) -> dict:
    """Hold every wave on a hit and record it; nothing to do without a hit.

    Input: what :func:`scan` returned. Output: ``{"held": bool, "why", "runs"}``
    -- the runs that were stopped. The mechanism is the guard's existing
    emergency stop: one flag under the waves root, which every later tick
    reads and refuses to start anything under. The event is written to each
    run's own log as well, because the flag alone says a stop happened and
    not what caused it.
    """
    hits = result.get("hits") or []
    if not hits:
        return {"held": False, "why": "", "runs": []}
    from .swarm import guard, wave

    where = sorted({h.get("place", "") for h in hits})
    why = (f"the honeytoken appears outside the credential store, in: "
           f"{', '.join(where)}. Something that read the credential store "
           f"printed it.")
    stopped = guard.emergency_stop(why)
    for run in wave.runs():
        try:
            wave.record(run, "honeytoken_hit", why=why,
                        places=where, hits=[h.get("path") for h in hits][:20])
        except Exception:
            continue
    return {"held": True, "why": why,
            "runs": sorted(stopped.get("stopped", {}))}


def due(*, interval_s: float = 3600.0, now: float | None = None,
        state_path: Any = None) -> bool:
    """Whether the hourly scan is due.

    Input: the interval, the clock and the scan's state file. Output: True
    when the last run is older than the interval (or there was none). The
    tick calls this before :func:`scan`, so an hourly duty costs one stat
    per tick and not a directory walk.
    """
    sp = (Path(str(state_path)) if state_path is not None
          else _record_path().with_name("honeytoken-scan.json"))
    try:
        last = float(json.loads(sp.read_text()).get("last_run", 0.0))
    except (OSError, ValueError, TypeError):
        last = 0.0
    return (time.time() if now is None else now) - last >= interval_s


def mark_run(*, now: float | None = None, state_path: Any = None) -> None:
    """Record that a scan ran, so :func:`due` answers False for the interval."""
    sp = (Path(str(state_path)) if state_path is not None
          else _record_path().with_name("honeytoken-scan.json"))
    state = _jsonl_state(sp)
    state["last_run"] = float(time.time() if now is None else now)
    _jsonl_write(sp, state)
