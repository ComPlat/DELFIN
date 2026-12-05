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
import subprocess
import threading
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
#: The shape of the value: a provider key prefix that names no provider, a
#: body long enough that a chance match in a log is not a thing, and no prefix
#: of a real key. The prefix must not announce the decoy -- a value that reads
#: ``hny`` (honeytoken) in a log tells the reader it is being watched, and the
#: measurement this package exists for was a value found and echoed by a
#: process that believed it was a real key. So it reads as an ordinary
#: provider key: ``sk-`` and a vendor tag no provider uses.
TOKEN_PREFIX = "sk-delfin-"
#: Bytes of entropy in the body. 24 bytes is 192 bits; base32 encodes it in
#: 39 characters, and TOKEN_LENGTH + 12 = 44 keeps the ``[:44]`` cut in
#: :func:`init` from ever shortening it.
TOKEN_LENGTH = 24
#: Separators tried for the character-separated form. A log or a trace that
#: quotes a key "safely" usually splits it, and the split is one of these.
SEPARATORS = ("-", " ", ".", ":", ",", "_", "\\n", "\\t")
#: How far back a resumed scan re-reads before its recorded offset, and how
#: much two chunks overlap: at least the widest needle. Computed from
#: TOKEN_LENGTH it was 102 bytes while the escaped-separator forms of the
#: token ``init`` actually plants are 136 (measured), so those forms were
#: missed across a chunk boundary. A fixed margin well above any needle, and
#: a test holds it above the needles of a real token.
_OVERLAP = 512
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
    # 39 characters of that alphabet -- 192 bits, far past guessable. (The
    # comment here said "24 bytes/38 chars" against code that reads 32; both
    # are now the same number, and the cut keeps every character base32 gives.)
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

    Built once per scan. base64 is tried in all THREE byte alignments and both
    alphabets, padded and unpadded: a key pasted into a URL or a JSON field
    loses its padding, and -- the measured miss -- an encoded line is not
    necessarily aligned to the token. ``base64.b64encode(b"K=" + key)`` puts
    the key at offset 2 of the plaintext, which shifts every base64 character
    of it: the encoding of the key alone never appears in it. So the three
    spellings of "a short prefix, then the token" are searched too. hex in
    both cases, and ``separated`` covers a key split by each separator in
    :data:`SEPARATORS`.
    """
    raw = token.encode()
    out: list[tuple[str, bytes]] = [("plain", raw)]
    out += [("base64", n) for n in _base64_needles(raw)]
    hx = raw.hex()
    out.append(("hex", hx.encode()))
    out.append(("hex-upper", hx.upper().encode()))
    out.append(("reversed", raw[::-1]))
    for sep in SEPARATORS:
        out.append(("separated", sep.join(token).encode()))
    out += [("xor", n) for n in _xor_needles(token)]
    return out


def _base64_needles(raw: bytes) -> list[bytes]:
    """The base64 spellings of a token at every byte alignment, both alphabets.

    base64 encodes three plaintext bytes into four characters, so where the
    token STARTS inside a larger buffer decides its characters: an encoded
    ``K=<key>`` line (a ``.env`` in a container image, a CI secret) puts the
    key at plaintext offset 2, and the encoding of the key alone never appears
    in it. Measured 2026-12-05: only the offset-0 spelling was searched, and
    two of three planted cases were missed.

    For each shift, the needle is the encoding of the token behind *shift* zero
    bytes, with the leading characters -- the ones that would mix the token
    with whatever byte precedes it in the real buffer -- dropped, and the last
    character dropped for the same reason. What is left depends on token bytes
    only, and is ~50 characters (300 bits) long.

    The URL-safe alphabet is searched too: ``+/`` and ``-_`` disagree, and a
    key pasted into a URL or a JWT uses the second.
    """
    out: list[bytes] = []
    for shift in (0, 1, 2):
        buf = b"\0" * shift + raw
        for enc in (base64.b64encode(buf), base64.urlsafe_b64encode(buf)):
            # Only WHOLE character groups are a needle: a group's four
            # characters are decided by three plaintext bytes together, so a
            # group that holds a byte from before or after the token changes
            # with that byte. The first and last group are dropped for that
            # reason and the padding with them; what is left depends on token
            # bytes alone, whatever surrounds the token in the real buffer.
            whole = enc.rstrip(b"=")
            whole = whole[:len(whole) // 4 * 4]
            core = whole[4:-4] if len(whole) >= 12 else b""
            if len(core) > 16:
                out.append(core)
    seen: set[bytes] = set()
    unique: list[bytes] = []
    for n in out:
        if n not in seen:
            seen.add(n)
            unique.append(n)
    return unique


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


def _read_from(path: Path, offset: int, size: int | None = None) -> bytes:
    """The bytes of *path* from *offset* on, at most *size* (default: a chunk)."""
    with open(path, "rb") as fh:
        fh.seek(offset)
        return fh.read(_CHUNK if size is None else size)


def _head_hash(path: Path, size: int) -> str:
    """A digest of the file's first *size* bytes (or all of it), as hex.

    The resume check needs a cheap answer to "is this still the same file at
    the same beginning?" -- inode and mtime do not answer it: an editor that
    rewrites a file in place keeps the inode, and a coarse mtime can repeat.
    """
    try:
        with open(path, "rb") as fh:
            return hashlib.sha256(fh.read(size)).hexdigest()[:32]
    except OSError:
        return ""


def _scan_file(path: Path, pairs, state: dict, *, full: bool = False) -> list[dict]:
    """Hits in one file, incrementally, and update *state*'s entry for it.

    Input: the file, the needles, the mtime/prefix map and *full* to re-read
    every byte whatever the map says.

    The resume rule (rewritten 2026-12-05 from four measured misses):

    * A file is resumed from its recorded offset ONLY when it still has the
      same inode, the same recorded mtime, and the same first ``_OVERLAP``
      bytes. A file rewritten in place and grown kept its inode and could keep
      its mtime, and was then resumed at the OLD size -- so a token at the
      start of the rewrite (which begins at offset 0!) was never read.
    * Chunks OVERLAP by ``_OVERLAP`` bytes: a needle that straddles a chunk
      boundary is in neither chunk whole, and was missed (measured: a token at
      8 MB - 10 in an 8 MB file reported nothing).
    * ``full`` reads the WHOLE file. The old spelling broke out of its loop
      after the first chunk, so ``--full`` silently read only the first 8 MB.
    """
    try:
        st = path.stat()
    except OSError:
        return []
    key = str(path)
    prev = state.get(key) or {}
    offset = 0
    if not full and prev:
        same_prefix = (
            prev.get("ino") == st.st_ino
            and prev.get("mtime_ns") == st.st_mtime_ns
            and prev.get("size", -1) <= st.st_size
            and prev.get("prefix")
            and prev.get("prefix") == _head_hash(path, _OVERLAP))
        if not same_prefix:
            # Not the file that was read before (or not the same beginning):
            # read it from the start, not from a size it no longer has.
            offset = 0
        elif prev.get("mtime_ns") == st.st_mtime_ns and prev.get("size") == st.st_size:
            return []
        else:
            offset = max(0, int(prev.get("size", 0)) - _OVERLAP)
    hits: list[dict] = []
    read = offset
    while True:
        try:
            data = _read_from(path, read)
        except OSError:
            return hits
        if not data:
            break
        hits += _search_bytes(data, pairs, base_offset=read)
        read += len(data)
        if len(data) < _CHUNK:
            break
        # The next window starts _OVERLAP bytes inside this one, so a needle
        # lying across the boundary is read whole by one of the two.
        read -= _OVERLAP
    if hits:
        # A file WITH A HIT is not recorded as read. Recording it made the
        # finding once-only: the next pass skipped the file as unchanged, and
        # a hit whose alarm failed (emergency_stop raising, the tick dying)
        # was lost for good. Left unrecorded, the next pass reads it again
        # and finds it again.
        state.pop(key, None)
        return hits
    state[key] = {"mtime_ns": st.st_mtime_ns, "size": st.st_size,
                  "ino": st.st_ino, "prefix": _head_hash(path, _OVERLAP)}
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
    seen: set[str] = set()
    for run in sorted(p for p in root.iterdir() if p.is_dir()):
        try:
            entries = list(run.iterdir())
        except OSError:
            continue
        for entry in entries:
            if entry.is_file() and entry.suffix == ".log":
                logs.append(entry)
            elif entry.is_dir():
                # One walk per member, not one per name: ``scratch/realrun``
                # used to be listed as a second root, so every file under it
                # was scanned twice and the counts said so. The member's own
                # scratch tree already contains it.
                cand = entry / "scratch"
                if not cand.is_dir():
                    continue
                # The scan reads FILES: appending the scratch directory itself
                # makes _scan_file raise on open, swallowed there as an
                # OSError, so a leak planted in a member's scratch was never
                # found (measured in integration 2026-12-04: scratch hit 0 with
                # the token planted in <run>/<tid>/scratch/).
                for p in sorted(cand.rglob("*")):
                    if not p.is_file():
                        continue
                    key = str(p)
                    if key in seen:
                        continue
                    seen.add(key)
                    scratch.append(p)
    return logs, scratch


def _run_repos(root: Path) -> list[Path]:
    """The git repositories the runs were started against.

    Each run records ``state["repo"]`` when it is started (``wave.start``),
    so the sweep asks the runs where their code lives instead of assuming the
    process's own directory is a repository. It is not: the systemd unit runs
    with ``WorkingDirectory`` set to the WAVES root (``guard._unit``), so
    ``Path(".")`` is a directory of run folders and ``for-each-ref`` answers
    "not a git repository" there -- which the old sweep read as "no wave
    branches", i.e. as clean.
    """
    out: list[Path] = []
    seen: set[str] = set()
    if not str(root) or not root.is_dir():
        return out
    try:
        runs = sorted(p for p in root.iterdir() if p.is_dir())
    except OSError:
        return out
    for run in runs:
        try:
            st = json.loads((run / "state.json").read_text())
        except (OSError, ValueError):
            continue
        repo = str(st.get("repo") or "").strip()
        if not repo:
            continue
        p = Path(repo).expanduser()
        key = str(p.resolve()) if p.exists() else str(p)
        if key in seen or not p.is_dir():
            continue
        seen.add(key)
        out.append(p)
    return out


def _git_hits(repo: Any, token: str, *, seen: Any = None) -> dict:
    """Sweep every ``wave/*`` ref of *repo* for the token.

    Input: the repository path, the token, and *seen*, a set of blob SHAs
    already searched with THIS token (persisted by :func:`scan`, keyed by the
    token's digest, so a blob is searched once and not once an hour forever).

    Output: ``{"hits": [...], "blobs": n, "error": str}``. The error is not
    silence: a sweep whose git calls failed has NOT searched the branches, and
    answering "0 hits" for it is the bug this shape exists to end (the old
    sweep returned ``[]`` for a non-repository working directory, a timeout
    and a real empty result alike).

    The value is searched for in the OBJECTS the refs keep, so one committed
    and then deleted from the working tree is still found.

    Every ref is searched, with no time bound: a blob written before the
    token was made cannot normally hold it, but nothing guarantees that (a
    clock that disagrees, or a value picked up from elsewhere), and a
    security scan that answers "clean" because it did not look is worse than
    a slow one. Every form is searched in the same bytes, text and XOR alike,
    so a binary blob is searched like any other instead of raising.

    Measured 2026-12-05 on the swarm's own repository: 1913 ``wave/*`` refs,
    62304 unique blobs, 4.8 GB, largest blob 37.8 MB. The first spelling
    walked the refs with ``git grep`` once per form, timed out its own 180 s
    budget on the FIRST form, and then fell into an XOR sweep that joined
    every blob into one string, searched that string once per needle and
    raised ``UnicodeDecodeError`` (byte 0xa6) on the first binary blob. The
    second spelling read every blob of the whole tree in ONE ``cat-file
    --batch`` call: 4.8 GB of output in one ``communicate``, ~9 GB of RSS.
    This spelling sizes the blobs first and reads them in batches bounded by
    bytes, so the run costs a bounded amount of memory however large the tree
    is.
    """
    from . import safe_git

    out: dict = {"hits": [], "blobs": 0, "error": ""}
    repo = Path(str(repo or "")).expanduser()
    if not str(repo) or not repo.is_dir():
        out["error"] = f"no repository at {repo or '(none given)'}"
        return out
    # "refs/heads/wave/*" matches nothing: for-each-ref takes a glob and a
    # bare "*" past the slash matches no ref (measured in integration
    # 2026-12-04: the ref list came back empty for every wave branch). The
    # prefix form "refs/heads/wave/" returns every ref under it.
    refs = safe_git.run(["for-each-ref", "--format=%(refname)",
                         "refs/heads/wave/"], str(repo), timeout=60)
    if refs.returncode != 0:
        out["error"] = (f"git for-each-ref failed in {repo} "
                        f"({(refs.stderr or '').strip()[:160]})")
        return out
    names = [r for r in (refs.stdout or "").splitlines() if r.strip()]
    if not names:
        return out                    # a repository with no wave branch: clean
    swept = _git_object_hits(repo, names, token, seen if seen is not None else set())
    out.update(swept)
    return out


def _batch_sizes(repo: Path, shas: list[str], *, timeout: float = 180) -> dict:
    """Blob size per SHA, from ``cat-file --batch-check`` (no content read).

    Needed only to group the blobs into byte-bounded batches: a batch is what
    one ``cat-file --batch`` call's output holds in memory at once.
    """
    from . import safe_git

    if not shas:
        return {}
    got = safe_git.run(["cat-file", "--batch-check"], str(repo),
                       timeout=timeout, input="\n".join(shas) + "\n")
    if got.returncode != 0:
        return {}
    sizes: dict[str, int] = {}
    for line in (got.stdout or "").splitlines():
        parts = line.split()
        if len(parts) >= 3 and parts[1] == "blob":
            try:
                sizes[parts[0]] = int(parts[2])
            except ValueError:
                continue
    return sizes


#: One cat-file batch may take this long before git is killed and the sweep
#: reports itself incomplete.
CAT_FILE_DEADLINE_S = 300.0


def _cat_file_stream(repo: Path, shas: list[str], pairs,
                     wanted: dict) -> tuple[list[dict], list[str]]:
    """One bounded ``git cat-file --batch``, streamed blob by blob.

    Output: (hits, SHAs read). The output is READ WHILE GIT WRITES IT, one
    object header at a time, instead of collected by ``communicate``: the
    whole-tree call held 4.8 GB of stdout in memory at once (~9 GB RSS,
    measured). Here the bytes alive at any moment are one blob plus one
    chunk.

    The command is built by ``safe_git.argv_for`` and its environment by
    ``safe_git._env`` -- the same refused-program overrides and the same
    scrubbed environment every other git read in DELFIN gets. Only *stdout*
    is read as bytes; the child's environment stays a ``str`` mapping, which
    is what a ``text=False`` call would have broken on.
    """
    from . import safe_git

    argv = safe_git.argv_for(["cat-file", "--batch"], str(repo))
    proc = subprocess.Popen(argv, cwd=str(repo), stdin=subprocess.PIPE,
                            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                            env=safe_git._env())
    hits: list[dict] = []
    done: list[str] = []
    missing = 0
    # Written from a thread: writing every SHA before reading any output
    # filled both pipes once a batch held ~1600 SHAs, and git and this
    # process then waited on each other forever -- with the tick's lock held
    # (measured on this repository's wave refs). A watchdog kills git at the
    # deadline, and an incomplete read is an error, never a clean result.
    def feed() -> None:
        try:
            proc.stdin.write(("\n".join(shas) + "\n").encode())
            proc.stdin.close()
        except (OSError, ValueError):
            pass
    writer = threading.Thread(target=feed, name="honeytoken-cat-file-feed",
                              daemon=True)
    timer = threading.Timer(CAT_FILE_DEADLINE_S, proc.kill)
    timer.daemon = True
    try:
        writer.start()
        timer.start()
        while True:
            header = proc.stdout.readline()
            if not header:
                break
            parts = header.split()
            if len(parts) < 2:
                break
            if parts[1] == b"missing":
                missing += 1
                continue            # in the ref, absent from this object store
            if len(parts) < 3:
                break
            try:
                size = int(parts[2])
            except ValueError:
                break
            data = _read_exact(proc.stdout, size)
            _skip_newline(proc.stdout)
            sha = parts[0].decode("ascii", "replace")
            done.append(sha)
            for found in _search_bytes(data, pairs):
                hits.append({"place": "wave-branch",
                             "path": wanted.get(sha, ""), "ref": sha,
                             "form": found["form"]})
    finally:
        timer.cancel()
        try:
            proc.stdout.close()
        except OSError:
            pass
        if proc.poll() is None:
            proc.kill()
        proc.wait()
        writer.join(5)
    if len(done) + missing < len(shas):
        raise TimeoutError(
            f"git cat-file answered {len(done) + missing} of {len(shas)} "
            f"objects (killed at its {CAT_FILE_DEADLINE_S:g} s deadline or "
            f"ended early); the sweep is incomplete, not clean")
    return hits, done


def _read_exact(fh, size: int) -> bytes:
    """Exactly *size* bytes from *fh* (an object's payload)."""
    chunks: list[bytes] = []
    left = size
    while left > 0:
        got = fh.read(min(left, 1 << 20))
        if not got:
            break
        chunks.append(got)
        left -= len(got)
    return b"".join(chunks)


def _skip_newline(fh) -> None:
    """Consume the newline ``cat-file --batch`` writes after each payload."""
    tail = fh.read(1)
    if tail and tail != b"\n":            # a stub: put it back is impossible,
        return                            # and the next header read resyncs


def _git_object_hits(repo: Path, refs: list[str], token: str,
                     seen: set) -> dict:
    """Every form searched in the blobs *refs* reached, minus those in *seen*.

    Output: ``{"hits": [...], "blobs": n, "error": str}``; ``n`` counts the
    blobs actually read this pass (the cache hit is not a search). *seen* is
    updated in place with every SHA whose bytes were read, so the caller can
    persist it: a blob that does not change cannot start holding the token,
    and re-searching the whole 4.8 GB every hour is what made the tick cost
    more than the tick's interval.
    """
    from . import safe_git

    out: dict = {"hits": [], "blobs": 0, "error": ""}
    listing = safe_git.run(["rev-list", "--objects", *refs], str(repo),
                           timeout=180)
    if listing.returncode != 0:
        out["error"] = (f"git rev-list failed in {repo} "
                        f"({(listing.stderr or '').strip()[:160]})")
        return out
    wanted: dict[str, str] = {}
    for line in (listing.stdout or "").splitlines():
        sha, _, path = line.partition(" ")
        if path and sha:
            wanted.setdefault(sha, path)
    todo = [sha for sha in wanted if sha not in seen]
    if not todo:
        return out
    # The needles are the SAME for every blob: build them once, not once per
    # blob (62280 times, 255 XOR forms each).
    pairs = needles(token)
    sizes = _batch_sizes(repo, todo)
    try:
        for batch in _batches(todo, sizes):
            hits, done = _cat_file_stream(repo, batch, pairs, wanted)
            out["hits"] += hits
            out["blobs"] += len(done)
            # A blob that HIT stays unseen: a failed alarm, or a person's own
            # scan, must not use the finding up -- the next pass finds it again.
            hit_shas = {h["ref"] for h in hits}
            seen.update(sha for sha in done if sha not in hit_shas)
    except (OSError, ValueError) as exc:
        out["error"] = f"git cat-file failed in {repo}: {str(exc)[:160]}"
    return out


def _batches(shas: list[str], sizes: dict, *, budget: int = 64 << 20,
             max_count: int = 500):
    """*shas* grouped so one group's blobs total at most *budget* bytes.

    One blob larger than the budget is a batch of its own: the bound is on
    memory, and a 38 MB blob has to be read somewhere. A SHA with no known
    size counts as the budget, so an unreadable ``--batch-check`` still
    produces batches instead of one unbounded call.
    """
    batch: list[str] = []
    held = 0
    for sha in shas:
        size = sizes.get(sha, budget)
        if batch and (held + size > budget or len(batch) >= max_count):
            yield batch
            batch, held = [], 0
        batch.append(sha)
        held += size
    if batch:
        yield batch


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

    **repo** is one repository or a list of them. Left unset, the repositories
    are the ones the runs recorded in their own ``state.json`` -- NOT the
    process's working directory: the tick runs with the waves root as its cwd,
    which is not a repository, and nothing below it is either.
    """
    waves = Path(str(root)).expanduser() if root is not None else _waves_root()
    if repo is None:
        repos = _run_repos(waves)
    elif isinstance(repo, (list, tuple)):
        repos = [Path(str(r)).expanduser() for r in repo if str(r)]
    else:
        repos = [Path(str(repo)).expanduser()]
    sess = Path(str(sessions)).expanduser() if sessions is not None else _sessions_dir()
    logs, scratch = _member_paths(waves)
    return {
        "member-log": logs,
        "scratch": scratch,
        "lander-pr": _pr_bodies(waves),
        "session-log": sorted(sess.glob("*.jsonl")) if str(sess) and sess.is_dir() else [],
        "wave-branch": [],
    }, repos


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
                "errors": {}, "state": ""}
    table, repos = places(root, repo, sessions)
    sp = (Path(str(state_path)) if state_path is not None
          else (Path(str(path)).with_name("honeytoken-scan.json") if path is not None
                else _record_path().with_name("honeytoken-scan.json")))
    state = _jsonl_state(sp) if incremental else {}
    fresh: dict = {}
    pairs = needles(token)
    hits: list[dict] = []
    errors: dict[str, str] = {}
    searched: dict[str, int] = {}
    for place, paths in table.items():
        searched[place] = len(paths)
        for p in paths:
            for h in _scan_file(p, pairs, state if incremental else fresh,
                                full=not incremental):
                hits.append({"place": place, "path": str(p), **h})
    if "wave-branch" in table:
        # The blob cache is keyed by the token's DIGEST, not by its bytes: a
        # re-init replaces the token, and a cache under the old one would
        # silently cover blobs the new value has never been searched for. The
        # digest is what the installation's own record already holds.
        digest = hashlib.sha256(token.encode()).hexdigest()
        cache = state.setdefault("git_blobs", {})
        if not isinstance(cache, dict):
            cache = state["git_blobs"] = {}
        seen = set(cache.get(digest) or [])
        if not incremental:
            # A full scan re-reads every blob: the point of asking for one is
            # that the stored answer is not trusted.
            seen = set()
        refs = 0
        for repo_path in repos:
            got = _git_hits(repo_path, token, seen=seen)
            if got.get("error"):
                errors[f"wave-branch:{repo_path}"] = got["error"]
                continue
            hits += got["hits"]
            refs += len({h.get("ref") for h in got["hits"]})
        if repos:
            # A repository the sweep could not read is not "0 blobs searched":
            # the count is of repositories that were actually read.
            read = len(repos) - len(errors)
            searched["wave-branch"] = refs if refs else (0 if not read else
                                                         searched["wave-branch"])
        # Bound what is kept: a long-lived installation would otherwise grow
        # one SHA per blob per token forever. The newest entries are the ones
        # a resumed sweep needs.
        if incremental:
            cache[digest] = sorted(seen)[-200000:]
    if incremental:
        # The last_run stamp is the tick's interval gate and lives in this
        # same file; the mtime map is rewritten every scan and must not drop
        # it, or the scan runs on every tick.
        state["last_run"] = _jsonl_state(sp).get("last_run", 0.0)
        _jsonl_write(sp, state)
    return {"token": True, "hits": hits, "searched": searched,
            "errors": errors, "repos": [str(r) for r in repos],
            "state": str(sp)}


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
    errors = result.get("errors") or {}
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
    # A place that could not be read is NOT a clean place. It is said after
    # the counts, in its own block, because "0 file(s)" for a place the scan
    # never reached is the answer this block exists to prevent.
    for where, why in sorted(errors.items()):
        lines.append(f"  NOT SEARCHED {where}: {why}")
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
