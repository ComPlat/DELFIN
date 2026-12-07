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


def xor_search(token: str) -> tuple[bytes, bytes] | None:
    """``(token_bytes, pairwise_signature)`` for the single XOR search.

    Output: what :func:`_search_bytes` needs to find the token under ANY of
    the 255 single-byte keys in one comparison over the bytes. None when the
    token is too short for a signature to mean anything (one byte has no
    adjacent pair).
    """
    raw = token.encode()
    sig = _xor_signature(raw)
    if not sig:
        return None
    return raw, sig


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
    # The XOR form is NOT in this list. Its 255 keys are one needle after the
    # pairwise transform (see ``_pairwise``), so it is searched once by
    # ``_search_bytes(..., xor=xor_search(token))`` instead of 255 times here.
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


def _pairwise(data: bytes) -> bytes:
    """``data[i] ^ data[i+1]`` for every ``i`` -- one array XOR, not 255.

    This is the whole trick behind the XOR form's cost. All 255 single-byte
    keys are the SAME needle after this transform::

        (t[i] ^ k) ^ (t[i+1] ^ k) == t[i] ^ t[i+1]

    the key cancels. So one signature, ``_xor_signature``, covers all 255 keys
    in one comparison over the bytes -- instead of 255 needles searched one
    after another through ``bytes.find``, which was measured at 64 % of a whole
    pass (2026-12-05: 540000 ``.find`` calls, 2.02 s of a 3.15 s pass over a
    64 MiB tree; 20.3 MiB/s, i.e. 1060 s extrapolated to the operator's
    21.5 GB). The match on the pairwise array is where the token XOR some key
    BEGINS; the key itself is read off the first byte there, and
    :func:`_search_bytes` verifies every candidate rather than trusting it.

    numpy is used when it is importable (it is a declared dependency) because
    it XORs an 8 MiB chunk in 0.8 ms where the big-int spelling takes 36.8 ms
    (measured, both on 8 MiB). Without numpy the big-int spelling is the same
    answer 46x slower -- still 5.7x faster than the 255 needles it replaces --
    so a host with a broken numpy pays in speed, never in coverage.
    """
    if len(data) < 2:
        return b""
    try:
        import numpy as _np
    except Exception:
        pass
    else:
        arr = _np.frombuffer(data, dtype=_np.uint8)
        return (arr[:-1] ^ arr[1:]).tobytes()
    head = int.from_bytes(data, "big")
    tail = int.from_bytes(data[1:], "big")
    return ((head ^ (tail << 8)) >> 8).to_bytes(len(data) - 1, "big")


def _xor_signature(raw: bytes) -> bytes:
    """The pairwise XOR of the token: the same bytes under all 255 keys."""
    return bytes(a ^ b for a, b in zip(raw, raw[1:]))


def _xor_hit(data: bytes, token: bytes, signature: bytes) -> int:
    """Where *token* XOR some single byte begins in *data*, or -1.

    Every candidate the fast array comparison offers has its key READ OFF the
    first byte and its whole needle recomputed -- because a pairwise match
    fixes the key to exactly one value, and a needle fixed at every one of its
    bytes is the token or is not: ``data[at] ^ token[0]`` gives the key, and
    then the remaining ``width - 1`` bytes must equal ``token[i] ^ key``.

    The comment here used to call the confirmation "necessary, not sufficient"
    and blame a repeated-byte run. That was wrong for a 45-byte needle: a
    constant pairwise array matches at every offset of such a run, but the key
    read off the first byte then fixes every one of the other 44 bytes, so an
    offset inside a run cannot pass unless it holds the token. The comparison
    below is therefore EXACT, and is kept because it is what makes the answer
    exact at the price of one comparison per candidate -- not because the
    pairwise match might otherwise be trusted.

    *data* may be exactly as long as *token*: a file whose whole content is
    the needle is a hit, and was one before this search existed.
    """
    if not signature or len(data) < len(token):
        return -1
    width = len(token)
    pw = _pairwise(data)
    at = pw.find(signature)
    while at >= 0:
        if at + width <= len(data):
            key = data[at] ^ token[0]
            # Key 0 is the PLAIN token, not the XOR form. The form is defined
            # as the 255 single-byte keys in ``range(1, 256)`` -- one needle
            # per key, the token XOR that key -- and the scan has always
            # reported it that way, so a plain token must not also be reported
            # as an XOR hit. Searching those 255 needles one by one was 255
            # full comparisons per chunk; this reads every key off one pass,
            # because ``(t[i]^k) ^ (t[i+1]^k)`` is ``t[i]^t[i+1]`` for every k.
            if key and data[at:at + width] == bytes(b ^ key for b in token):
                return at
        at = pw.find(signature, at + 1)
    return -1


def _search_bytes(data: bytes, pairs: Iterable[tuple[str, bytes]],
                  *, base_offset: int = 0,
                  xor: tuple[bytes, bytes] | None = None) -> list[dict]:
    """Hits of any needle in *data*, at most one per form.

    Output: ``[{"form", "offset"}]`` with the offset in the FILE (needle
    offset + *base_offset*). One per form, because the question a hit
    answers is which encoding leaked, not how many times it appears; a log
    that repeats a key 400 times is one finding.

    *pairs* is every exact form EXCEPT the 255 XOR needles, which arrive as
    *xor* = ``(token_bytes, pairwise_signature)`` and are searched once through
    :func:`_xor_hit`. The 255 keys share one needle after the pairwise
    transform, so searching them separately was 255 full comparisons per chunk
    for one answer -- 64 % of a measured whole pass. ``xor`` None means this
    buffer cannot hold the token, and no XOR search is attempted.
    """
    found: dict[str, int] = {}
    for form, needle in pairs:
        if form in found:
            continue
        at = data.find(needle)
        if at >= 0:
            found[form] = base_offset + at
    if xor is not None and "xor" not in found:
        at = _xor_hit(data, xor[0], xor[1])
        if at >= 0:
            found["xor"] = base_offset + at
    return [{"form": form, "offset": at} for form, at in sorted(found.items())]


def _search_stream(read, pairs, *, hits: list[dict] | None = None,
                   xor: tuple[bytes, bytes] | None = None,
                   budget: "_Budget | None" = None, base_offset: int = 0,
                   stop_when_hit: bool = False) -> tuple[list[dict], int, bool]:
    """Chunks off *read*, searched as they come, overlapping by ``_OVERLAP``.

    Input: *read*, a callable ``read(n) -> bytes`` that returns at most ``n``
    bytes and b"" at the end of the stream; the needles; *hits* a list to append
    to (so a hit found before a read error is not lost); the pass's *budget*;
    *base_offset*, the stream offset of the first byte (a resumed file starts
    mid-file); and *stop_when_hit*, which ends the read at the chunk where
    something was found -- what a bounded file pass wants, because a hit there
    holds the wave and the rest of the file is re-read next pass anyway.

    Output: ``(hits, consumed, ended)``. *consumed* is how many bytes came off
    the stream, and *ended* True means the stream ran out (or reached its own
    limit) rather than the allowance.

    ONE implementation for the three places a needle is searched in bytes that
    do not fit in memory -- a large file, a category of git blob, and a resumed
    file -- so the overlap that makes a needle across a chunk boundary visible
    cannot be right in one of them and missing in another (measured: a token at
    8 MB - 10 in an 8 MB file reported nothing before the overlap existed).

    The overlap is carried in memory (the last ``_OVERLAP`` bytes of the window
    just searched), not re-read from the source: a git object stream cannot be
    seeked, and re-reading a file to see the same bytes twice costs the pass
    twice those bytes.
    """
    out: list[dict] = [] if hits is None else hits
    start = len(out)
    consumed = 0
    tail = b""
    ended = False
    while True:
        if budget is not None and budget.exhausted():
            break
        want = _CHUNK if budget is None else budget.chunk_size()
        if want <= 0:
            break
        data = read(want)
        if not data:
            ended = True
            break
        if budget is not None:
            budget.bytes_read += len(data)
        window = tail + data
        out += _search_bytes(window, pairs,
                             base_offset=base_offset + consumed - len(tail),
                             xor=xor)
        if budget is not None:
            budget.bytes_examined += len(window)
        consumed += len(data)
        # A SHORT read is not the end of the stream. It is not: ``read(n)`` on
        # a pipe (git's stdout) returns what is available, which can be less
        # than n with a great deal still to come, and treating that as EOF
        # would end a blob's search early -- a detection gap, in the one code
        # path that exists to close them. Only an EMPTY read ends the stream.
        tail = window[-_OVERLAP:]
        if stop_when_hit and len(out) > start:
            break
    return out, consumed, ended


def _window_hash(path: Path, end: int, size: int) -> str:
    """A digest of the *size* bytes of *path* that END at *end*, as hex.

    With *end* == *size* it is the digest of the file's first bytes: inode and
    mtime cannot say "still the same beginning" (an editor that rewrites a file
    in place keeps the inode, and a coarse mtime can repeat). At a resume
    point it covers the bytes just before it.
    A log that is being appended to must be resumable without re-reading it
    from byte 0 (measured 2026-12-06: a 64 MiB log with one line appended per
    slice was re-read from 0 by every slice -- 30 slices, 480 MiB, never
    finished), but an append does not touch the bytes BEFORE the recorded
    offset. Hashing that last window proves they are still the bytes that
    were searched, which the mtime cannot: an append always changes it.
    """
    start = max(0, end - size)
    try:
        with open(path, "rb") as fh:
            fh.seek(start)
            return hashlib.sha256(fh.read(max(0, end - start))).hexdigest()[:32]
    except OSError:
        return ""


class _Budget:
    """One pass's byte and time allowance, and what it actually spent.

    A pass that cannot finish must say so instead of running until something
    else kills it: the measured first pass ran 1200 s and was killed, and a
    killed pass recorded nothing. So the pass carries an allowance and stops
    inside it, leaving the resume point behind. ``max_bytes`` None means no
    byte bound and ``max_seconds`` None means no time bound; the tick passes
    both, a person's ``--full`` scan passes none.

    ``bytes_read`` is what came off disk (or out of git); ``bytes_examined``
    is what the XOR search compared -- the pairwise array, one byte per
    adjacent pair, where the base compared ``len(data)`` once PER KEY. The two
    are counted apart because the byte bound must bound I/O and the second
    number is the one that ratchets the XOR cost.
    """

    __slots__ = ("max_bytes", "deadline", "bytes_read", "bytes_examined")

    def __init__(self, max_bytes: int | None = None,
                 max_seconds: float | None = None) -> None:
        self.max_bytes = None if max_bytes is None else max(0, int(max_bytes))
        self.deadline = (None if max_seconds is None
                         else time.monotonic() + max(0.0, float(max_seconds)))
        self.bytes_read = 0
        self.bytes_examined = 0

    def out_of_time(self) -> bool:
        return self.deadline is not None and time.monotonic() >= self.deadline

    def left(self) -> int | None:
        """Bytes still allowed, or None when there is no byte bound."""
        if self.max_bytes is None:
            return None
        return max(0, self.max_bytes - self.bytes_read)

    def exhausted(self) -> bool:
        left = self.left()
        return self.out_of_time() or (left is not None and left <= 0)

    def chunk_size(self) -> int:
        """How much to read next: a chunk, capped by what the pass has left."""
        left = self.left()
        return _CHUNK if left is None else min(_CHUNK, left)


#: Files that are only ever appended to: a grown one may be resumed although
#: its mtime changed. Every other file needs an unchanged mtime to resume.
_APPEND_ONLY_SUFFIXES = (".log", ".jsonl")


def _resume_offset(path: Path, prev: dict, st, *, full: bool) -> tuple[int, bool]:
    """``(offset, done)`` for *path* given its recorded entry and its stat.

    *done* True means the file is unchanged since it was read right through,
    so there is nothing to do. The resume rule (rewritten 2026-12-05 from four
    measured misses, and 2026-12-06 for a file that is still being written):

    * Resuming needs the same inode, ``read_to <= size``, the same first
      ``_OVERLAP`` bytes, and the same ``_OVERLAP`` bytes ENDING at
      ``read_to``. A file rewritten in place kept its inode and could keep its
      mtime, and was then resumed at the OLD size -- so a token at the start of
      the rewrite (which begins at offset 0!) was never read. The two window
      hashes are what make the offset trustworthy without the mtime.
    * The mtime is NOT required for a resume of an APPEND-ONLY file
      (``_APPEND_ONLY_SUFFIXES``) that grew; every other file needs it, since
      a middle edit leaves both window hashes intact. A member log is APPENDED to
      between slices, and an append always changes the mtime; requiring it made
      every slice re-read such a log from byte 0 (measured 2026-12-06: a 64 MiB
      log with one line appended per slice, 16 MiB slices -- 30 slices, 480 MiB
      read, never finished). An append changes neither the prefix nor the
      window that ends at ``read_to``, so the resume point still holds, and it
      is the two hashes -- not the mtime -- that prove it.
    * The offset is the byte the previous pass REACHED (``read_to``), not the
      size it had: a pass that stopped in the middle of a file resumes there,
      which is what makes an interrupted pass cost nothing extra. A completed
      file that has since been appended to resumes from its old end minus the
      overlap, so the seam is read whole.
    * *done* still needs the recorded mtime: a rewrite to exactly the same
      size leaves both window hashes intact and changes the middle, so no hash
      at either end can excuse skipping it. Re-reading such a file costs one
      read; calling it done would be a hole in the search.
    """
    if full or not isinstance(prev, dict) or not prev:
        return 0, False
    try:
        read_to = int(prev.get("read_to", prev.get("size", 0)) or 0)
    except (TypeError, ValueError):
        return 0, False            # a damaged entry re-reads, never skips
    same_prefix = (
        prev.get("ino") == st.st_ino
        and prev.get("size", -1) <= st.st_size
        and read_to <= st.st_size
        and bool(prev.get("prefix"))
        and prev.get("prefix") == _window_hash(path, _OVERLAP, _OVERLAP))
    if same_prefix and read_to > 0:
        # The bytes before the resume point must be the bytes that were read:
        # an append does not touch them, a rewrite does.
        same_prefix = (bool(prev.get("window"))
                       and prev.get("window") == _window_hash(path, read_to,
                                                              _OVERLAP))
    if not same_prefix:
        # Not the file that was read before (or not the same beginning):
        # read it from the start, not from a size it no longer has.
        return 0, False
    complete = bool(prev.get("complete"))
    try:
        size = int(prev.get("size", -1))
    except (TypeError, ValueError):
        return 0, False            # a damaged entry re-reads, never skips
    # ctime as well as mtime: os.utime can put an mtime back after an edit,
    # nothing a user runs can put a ctime back.
    unchanged = (prev.get("mtime_ns") == st.st_mtime_ns
                 and prev.get("ctime_ns") == st.st_ctime_ns)
    if complete and size == st.st_size and unchanged:
        return 0, True
    # Resume only where the bytes before the offset cannot have changed: an
    # unchanged mtime, or an APPEND-ONLY file (a log, a session journal) that
    # grew. Anything else re-reads from 0: an in-place edit in the MIDDLE keeps
    # the inode, the prefix and the window at the offset, and a token written
    # there was missed for good by a resume (review of #1085: offset 100000 of
    # a 200 KB file, three passes clean).
    # Strictly LONGER: a same-size change to a log is an edit, not an append.
    # The residual risk of the rule: an edit in the middle of a .log/.jsonl
    # that ALSO appends is not re-read. Those files are written by DELFIN's
    # own appenders; anything else must keep its ctime to be resumed.
    grew = st.st_size > size
    if not (unchanged or (grew and path.suffix in _APPEND_ONLY_SUFFIXES)):
        return 0, False
    return max(0, read_to - _OVERLAP), False


def _scan_file(path: Path, pairs, state: dict, *, full: bool = False,
               xor: tuple[bytes, bytes] | None = None,
               budget: _Budget | None = None) -> tuple[list[dict], str]:
    """``(hits, error)`` for one file, and update *state*'s entry for it.

    Input: the file, the exact needles, the mtime/prefix map, *full* to re-read
    every byte whatever the map says, *xor* the single-pass XOR search, and
    *budget* the allowance this pass must stay inside.

    The state entry is written AS THE FILE IS READ, after every chunk, not once
    at the end of the pass: a pass that is killed (the measured 1200 s abort)
    leaves ``read_to`` behind, and the next pass continues from that byte. An
    entry with ``complete`` False is a file that has NOT been searched right
    through, and :func:`scan` reports it as unread rather than as clean.

    Chunks OVERLAP by ``_OVERLAP`` bytes: a needle that straddles a chunk
    boundary is in neither chunk whole, and was missed (measured: a token at
    8 MB - 10 in an 8 MB file reported nothing).

    *error* is non-empty when the file could not be READ (a permission, a
    vanished file, a device that fails mid-read). It used to be swallowed: a
    chmod-000 scratch file holding the token answered ``hits []`` and the pass
    called itself complete (measured 2026-12-06). An unreadable file is not a
    clean file, so the caller records the error and counts the file unread.
    """
    try:
        st = path.stat()
    except OSError as exc:
        return [], f"{type(exc).__name__}: {str(exc)[:120]}"
    key = str(path)
    prev = state.get(key) or {}
    offset, done = _resume_offset(path, prev, st, full=full)
    if done:
        return [], ""
    # A file that hit in an EARLIER pass is re-answered here, not re-read from
    # byte 0: its hits are in the entry, and the pass continues after them --
    # but only when the pass RESUMES; a file read again from 0 (rewritten,
    # recreated) answers with what it holds now, or a cleaned log held for
    # ever (review of #1085).
    carried = prev.get("hits") if isinstance(prev.get("hits"), list) else []
    hits: list[dict] = ([h for h in carried
                         if isinstance(h, dict) and h.get("form")]
                        if offset else [])
    consumed = [0]          # bytes this pass got off the file
    error = [""]

    def partial(hit_forms: list[dict] | None = None) -> None:
        """Record the byte reached as an INCOMPLETE entry (never a clean one).

        ``hit_forms`` are the hits this file has already yielded, so the next
        pass re-reports them (and keeps holding) instead of reading the file
        again from byte 0 to find them.
        """
        reached = offset + consumed[0]
        state[key] = {"mtime_ns": st.st_mtime_ns, "ctime_ns": st.st_ctime_ns,
                      "size": st.st_size,
                      "ino": st.st_ino, "complete": False, "read_to": reached,
                      "prefix": prev.get("prefix") or _window_hash(path, _OVERLAP, _OVERLAP),
                      "window": (_window_hash(path, reached, _OVERLAP)
                                 if reached else ""),
                      "hits": _unique_hits(hit_forms or [])}

    fh = None
    try:
        fh = open(path, "rb")
    except OSError as exc:
        # NOT a clean file: not one byte of it was searched.
        error[0] = f"{type(exc).__name__}: {str(exc)[:120]}"
    if fh is not None:
        with fh:
            try:
                fh.seek(offset)
            except OSError as exc:
                error[0] = f"{type(exc).__name__}: {str(exc)[:120]}"
            else:
                try:
                    hits, consumed[0], _ended = _search_stream(
                        fh.read, pairs, hits=hits, xor=xor, budget=budget,
                        base_offset=offset,
                        # Only a BOUNDED pass stops at the hit: a person's
                        # unbounded scan promises every byte, and a second form
                        # later in the same file is a second finding.
                        stop_when_hit=budget is not None)
                except OSError as exc:
                    # The read failed part way: what was read is searched, the
                    # rest is not, and the file is recorded incomplete.
                    error[0] = f"{type(exc).__name__}: {str(exc)[:120]}"
    if error[0]:
        partial(hits)
        return hits, error[0]
    reached = offset + consumed[0]
    if budget is not None and budget.exhausted() and reached < st.st_size:
        # Out of allowance mid-file: the byte reached goes on disk so the next
        # pass continues from it, and this file is unread, never clean. Its
        # hits go with it: a slice that ran out in the chunk holding the hit
        # reported it once and then forgot it (review of #1085).
        partial(hits)
        return hits, ""
    if hits:
        # A file WITH A HIT is NOT recorded as searched-and-clean: recording it
        # as clean made the finding once-only (the next pass skipped the file
        # as unchanged, and a hit whose alarm failed -- emergency_stop raising,
        # the tick dying -- was lost for good). It IS recorded as where the
        # pass got to, WITH its hits, so that a file whose hit lies before its
        # end does not cost every remaining slice a read from byte 0 -- with a
        # small budget, such a file consumed the whole pass, every pass
        # (measured 2026-12-06). ``complete`` False keeps it from ever reading
        # as clean, and the next pass re-reports the recorded hits and starts
        # at the first byte this pass did not search, so the finding holds
        # until a pass gets past it.
        partial(hits)
        return hits, ""
    if reached < st.st_size:
        # The file is LONGER than what was read and nothing stopped us: it grew
        # between the stat and the read, or the read came up short. Either way
        # the bytes past *reached* were not searched, so it is not complete.
        partial()
        return hits, ""
    state[key] = {"mtime_ns": st.st_mtime_ns, "ctime_ns": st.st_ctime_ns,
                      "size": st.st_size,
                  "ino": st.st_ino, "complete": True, "read_to": st.st_size,
                  "prefix": _window_hash(path, _OVERLAP, _OVERLAP),
                  "window": _window_hash(path, st.st_size, _OVERLAP)}
    return hits, ""


def _unique_hits(hits: list[dict]) -> list[dict]:
    """``{"form", "offset"}`` of each hit once: a resumed slice re-reads the
    overlap and found a recorded hit again (2, 3, 4 ... copies per pass)."""
    seen, out = set(), []
    for h in hits:
        key = (h.get("form"), h.get("offset"))
        if key not in seen:
            seen.add(key)
            out.append({"form": h["form"], "offset": h.get("offset")})
    return out


def _jsonl_state(path: Path) -> dict:
    """The resume state; a damaged file or entry reads as "not read yet".

    Never as "read": an entry that is not a dict is dropped (the file is then
    read from 0), and a state that is not an object is empty. Raising here
    held the swarm on every tick until someone deleted the file.
    """
    try:
        got = json.loads(path.read_text())
    except (OSError, ValueError):
        return {}
    if not isinstance(got, dict):
        return {}
    out = {k: v for k, v in got.items()
           if isinstance(v, dict) or k in _CACHE_KEYS + ("last_run",)}
    try:
        cache = json.loads(_cache_path(path).read_text())
    except (OSError, ValueError):
        cache = {}
    if isinstance(cache, dict):
        out.update({k: v for k, v in cache.items() if k in _CACHE_KEYS})
    return out


def _jsonl_write(path: Path, state: dict) -> None:
    from . import state_paths
    state_paths.ensure_dir(path.parent)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(state))
    os.replace(tmp, path)


def _checkpoint(path: Path, state: dict, *, keep_cache: bool = False) -> None:
    """Write the resume state out now, or raise :class:`_CheckpointFailed`.

    Called from inside the pass, not once at the end: the measured first pass
    ran 1200 s and the process was killed, and a state file written only at the
    end meant the next pass started at the beginning again.

    The blob cache (``git_blobs``) and the object list (``git_listing``) are
    LEFT OUT unless *keep_cache*: together they are ~62 000 SHAs and ~62 000
    path entries, ~2.7 MB and more of JSON on the operator's installation, and
    they change once per git sweep, not once per file. Rewriting them inside
    the pass made a 2 000-file tree with a production-sized cache cost more per
    slice than the slice had: measured 2026-12-06, the tick's 20 s slice never
    completed a pass over 2 000 x 2 KB files, coverage went backwards (unread
    1175 -> 1303), and 20 000 small files never completed at all. The
    end-of-pass write keeps them, which is where they change.

    A failed write is NOT swallowed into a clean-looking pass. ``_jsonl_write``
    raises (a full disk, a read-only state directory); :func:`scan` catches
    this and reports the pass as NOT complete, because a pass whose progress
    never reached disk cannot be resumed and has not done what it claims.
    """
    body = {k: v for k, v in state.items() if k not in _CACHE_KEYS}
    try:
        if keep_cache:
            # A file of their own, written only here: a checkpoint inside the
            # pass rewrote the state WITHOUT them, and a pass killed after it
            # lost the whole blob cache (review of #1085).
            _jsonl_write(_cache_path(path),
                         {k: state[k] for k in _CACHE_KEYS if k in state})
        _jsonl_write(path, body)
    except (OSError, ValueError, TypeError) as exc:
        raise _CheckpointFailed(
            f"the resume state could not be written: "
            f"{type(exc).__name__}: {str(exc)[:120]}") from exc


#: The parts of the state that change once per git sweep, kept in a file of
#: their own (:func:`_cache_path`) so a checkpoint never drops them.
_CACHE_KEYS = ("git_blobs", "git_listing")


def _cache_path(path: Path) -> Path:
    return path.with_name(path.name + ".cache")


class _CheckpointFailed(RuntimeError):
    """A pass whose progress cannot reach disk is an incomplete pass."""


#: A checkpoint is written at most this often, and at least this many bytes
#: apart -- a pass that reads nothing (a tree of empty files, a tree already
#: searched) checkpoints once a second rather than once a file.
_CHECKPOINT_S = 1.0
#: ...or when this many bytes have been read since the last one.
_CHECKPOINT_BYTES = 64 << 20


class _Checkpointer:
    """Writes the resume state when it CHANGED and the write is due.

    The pass used to checkpoint after every file, changed or not, cache and
    all: see :func:`_checkpoint` for what that measured. This keeps the resume
    guarantee (a killed pass leaves its progress on disk) at a cost that does
    not grow with the number of files: one write a second at most, one per
    64 MiB read, and one at the end of the pass whatever happened.

    ``save(force=True)`` is the end-of-pass write. ``dirty`` is set by the
    caller when it changed *state*; nothing is written when it is not, so a
    tree of already-searched files costs no disk writes at all.
    """

    __slots__ = ("path", "state", "dirty", "_at", "_bytes", "_seen",
                 "_written")

    def __init__(self, path: Path, state: dict) -> None:
        self.path = path
        self.state = state
        self.dirty = False
        self._at = time.monotonic()
        self._bytes = 0
        self._seen = 0
        self._written = False

    def read(self, budget: "_Budget") -> None:
        """Charge what the pass has read SINCE the last call."""
        self._bytes += budget.bytes_read - self._seen
        self._seen = budget.bytes_read

    def save(self, *, force: bool = False) -> bool:
        """Write when due (or *force*). True when it wrote. Raises like
        :func:`_checkpoint` when the write fails."""
        if not self.dirty and not force:
            return False
        now = time.monotonic()
        # The FIRST change is written at once, not a second later: a pass
        # killed in its first second would otherwise leave nothing behind, and
        # the whole point of the checkpoint is that it survives a kill.
        if self._written and not force \
                and (now - self._at) < _CHECKPOINT_S \
                and self._bytes < _CHECKPOINT_BYTES:
            return False
        _checkpoint(self.path, self.state)
        self._at = now
        self._bytes = 0
        self.dirty = False
        self._written = True
        return True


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


def _git_hits(repo: Any, token: str, *, seen: Any = None,
              budget: _Budget | None = None, listing: dict | None = None) -> dict:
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

    out: dict = {"hits": [], "blobs": 0, "incomplete": False, "error": ""}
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
    swept = _git_object_hits(repo, names, token, seen if seen is not None else set(),
                             budget=budget, listing=listing)
    out.update(swept)
    return out


#: One cat-file batch may take this long before git is killed and the sweep
#: reports itself incomplete.
CAT_FILE_DEADLINE_S = 300.0


def _cat_file_stream(repo: Path, shas: list[str], pairs,
                     wanted: dict, *, xor=None,
                     budget: _Budget | None = None
                     ) -> tuple[list[dict], list[str], bool]:
    """One bounded ``git cat-file --batch``, streamed blob by blob.

    Output: ``(hits, SHAs read, stopped)``. The output is READ WHILE GIT WRITES
    IT, one object header at a time, instead of collected by ``communicate``:
    the whole-tree call held 4.8 GB of stdout in memory at once (~9 GB RSS,
    measured). Here the bytes alive at any moment are one chunk of one blob.

    A blob larger than ``_CHUNK`` is searched AS IT ARRIVES through
    :func:`_search_stream`, so the memory a batch costs is the chunk and not
    the largest blob: a 512 MiB blob committed on a ``wave/*`` branch (a member
    can commit one) used to be read whole before the budget was charged --
    512 MiB of RSS on a 64 MiB slice (measured 2026-12-06).

    *stopped* is True when the pass's allowance ended the read -- by TIME as
    well as by bytes. That distinction is the whole reason the flag exists: a
    time stop used to fall through to ``raise TimeoutError``, the caller threw
    the batch's ``seen`` away, and three passes each read the SAME first ~100
    of 300 blobs without ever reaching the rest (measured 2026-12-06).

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
    stopped = False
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
            if budget is not None and budget.exhausted():
                stopped = True
                break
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
            sha = parts[0].decode("ascii", "replace")
            # Capped at the payload's own size: the newline git writes after
            # it and the next object's header belong to the caller, not to
            # this search.
            left = [size]

            def read_payload(n: int) -> bytes:
                if left[0] <= 0:
                    return b""
                got = proc.stdout.read(min(n, left[0]))
                left[0] -= len(got)
                return got

            found, read_bytes, ended = _search_stream(
                read_payload, pairs, xor=xor, budget=budget)
            for hit in found:
                hits.append({"place": "wave-branch",
                             "path": wanted.get(sha, ""), "ref": sha,
                             "form": hit["form"]})
            if not ended:
                # The allowance ended this blob mid-way: the blob is NOT read
                # and stays unseen, and git is not asked for the next one.
                stopped = True
                break
            _skip_newline(proc.stdout)
            if read_bytes < size:
                # The payload was shorter than its own header: git died or the
                # stream ended early. The next header read would resync on
                # payload bytes, so this batch stops here (not clean).
                break
            done.append(sha)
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
    if stopped:
        # The allowance, not git: the SHAs read are returned so their `seen`
        # survives, and the caller reports the rest as unread.
        return hits, done, True
    if len(done) + missing < len(shas):
        raise TimeoutError(
            f"git cat-file answered {len(done) + missing} of {len(shas)} "
            f"objects (killed at its {CAT_FILE_DEADLINE_S:g} s deadline or "
            f"ended early); the sweep is incomplete, not clean")
    return hits, done, False


def _skip_newline(fh) -> None:
    """Consume the newline ``cat-file --batch`` writes after each payload."""
    tail = fh.read(1)
    if tail and tail != b"\n":            # a stub: put it back is impossible,
        return                            # and the next header read resyncs


def _git_object_hits(repo: Path, refs: list[str], token: str,
                     seen: set, *, budget: _Budget | None = None,
                     listing: dict | None = None) -> dict:
    """Every form searched in the blobs *refs* reached, minus those in *seen*.

    Output: ``{"hits": [...], "blobs": n, "incomplete": bool, "error": str,
    "listing": {...}}``; ``n`` counts the blobs actually read this pass (the
    cache hit is not a search). *seen* is updated in place with every SHA whose
    bytes were read, so the caller can persist it: a blob that does not change
    cannot start holding the token, and re-searching the whole 4.8 GB every
    hour is what made the tick cost more than the tick's interval.

    *budget* is the pass's allowance. ``incomplete`` True means the allowance
    ran out with objects still unread -- those blobs are NOT clean, and the
    caller reports the place as unread. The SHAs read up to that point are
    still in *seen*, so the next pass continues with the rest instead of
    reading this repository from the first blob again.

    *listing* is the object list a PREVIOUS slice of the same pass left behind
    (``{"stamp", "objects"}``), and the one this call produces is returned
    under ``"listing"`` for the next slice. ``rev-list --objects`` costs 5.7 s
    on the operator's repository, and a 20 s slice paying that again every
    slice spent 28 % of the tick's allowance on the same answer. The stamp is
    the refs' own ``name sha`` list: every way a new blob becomes reachable is
    a commit, and a commit moves its ref, so a matching stamp means the list
    is the list a re-run would give. The caller drops the entry when a pass
    completes, so a fresh pass always re-lists.
    """
    from . import safe_git

    out: dict = {"hits": [], "blobs": 0, "incomplete": False, "error": "",
                 "listing": None, "read": []}
    # The refs' NAMES AND SHAS: names alone matched after a commit on an
    # existing branch, and the pass reused the old list and called itself
    # clean without the new blob (review of #1085).
    shas = safe_git.run(["rev-parse", *sorted(refs)], str(repo), timeout=60)
    stamp = (hashlib.sha256(
        "\n".join(f"{r} {s}" for r, s in zip(sorted(refs), shas.stdout.split()))
        .encode()).hexdigest()[:32] if shas.returncode == 0 else "")
    objects: dict[str, str] = {}
    if listing and listing.get("stamp") == stamp \
            and isinstance(listing.get("objects"), dict):
        objects = dict(listing["objects"])
    if not objects:
        listing_got = safe_git.run(["rev-list", "--objects", *refs], str(repo),
                                   timeout=180)
        if listing_got.returncode != 0:
            out["error"] = (f"git rev-list failed in {repo} "
                            f"({(listing_got.stderr or '').strip()[:160]})")
            return out
        for line in (listing_got.stdout or "").splitlines():
            sha, _, path = line.partition(" ")
            if path and sha:
                objects.setdefault(sha, path)
        out["listing"] = {"stamp": stamp, "objects": objects}
    wanted = objects
    todo = [sha for sha in wanted if sha not in seen]
    if not todo:
        return out
    # The needles are the SAME for every blob: build them once, not once per
    # blob (62280 times, 255 XOR forms each).
    pairs = needles(token)
    xsearch = xor_search(token)
    try:
        for batch in _batches(todo):
            if budget is not None and budget.exhausted():
                out["incomplete"] = True
                break
            hits, done, stopped = _cat_file_stream(repo, batch, pairs, wanted,
                                                   xor=xsearch, budget=budget)
            out["hits"] += hits
            out["blobs"] += len(done)
            out["read"] += done
            # A blob that HIT stays unseen: a failed alarm, or a person's own
            # scan, must not use the finding up -- the next pass finds it again.
            hit_shas = {h["ref"] for h in hits}
            seen.update(sha for sha in done if sha not in hit_shas)
            if stopped:
                # The allowance ended this batch -- by TIME as well as by
                # bytes, and `stopped` is the batch's own word for it (asking
                # the budget again here would charge the clock a second time
                # for one decision). What was read keeps its `seen` -- that is
                # the progress the next slice builds on -- and the rest is
                # unread.
                out["incomplete"] = True
                break
    except (OSError, ValueError) as exc:
        out["error"] = f"git cat-file failed in {repo}: {str(exc)[:160]}"
    if not out["incomplete"] and budget is not None and budget.exhausted():
        # The allowance is gone and there are objects this pass never read.
        out["incomplete"] = any(sha not in seen for sha in todo)
    return out


def _batches(shas: list[str], *, max_count: int = 500):
    """*shas* in groups of at most *max_count*, so one git process is bounded.

    The groups used to be bounded by BYTES as well (a blob larger than the
    group was a group of its own), because a batch's blobs were held in memory
    at once. They are not any more -- :func:`_cat_file_stream` searches each
    blob as it arrives through :func:`_search_stream`, so the memory a blob
    costs is one chunk whatever its size -- and sizing every blob first was a
    second ``cat-file --batch-check`` over ~62 000 SHAs on every slice, which
    is why it is gone.
    """
    batch: list[str] = []
    for sha in shas:
        if batch and len(batch) >= max_count:
            yield batch
            batch = []
        batch.append(sha)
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
          state_path: Any = None, max_bytes: int | None = None,
          max_seconds: float | None = None) -> dict:
    """Search the five places for the honeytoken, inside an allowance.

    Input: overrides for the waves root, the repository and the session
    directory (tests set them; the product passes none), *path* the
    credential store to read, *incremental* False to re-read every file
    regardless of its recorded mtime, *state_path* where the mtime records
    live, and the pass's allowance -- *max_bytes* and *max_seconds*, either of
    which may be None for "no bound" (a person's scan).

    Output: ``{"token", "hits", "searched", "errors", "complete", "unread",
    "bytes_read", "bytes_examined", "state", ...}``.

    **A place the pass did not reach is NOT a clean place.** *complete* False
    means the allowance ran out before every file was read right through, and
    *unread* says where: ``{place: n}`` files not read to the end (a file the
    pass stopped inside counts here, and so does every file after it).
    :func:`report` prints it and the CLI exits non-zero on it, because the
    answer "0 files for member-log" for a place that was never opened is the
    one this whole instrument exists to prevent.

    Progress is on disk after every chunk (``read_to`` per file, see
    :func:`_scan_file`), so the pass after an interrupted one continues from
    the byte it stopped on rather than from the beginning. *incremental* False
    ignores the records and re-reads every byte, which is what ``--full`` is
    for and what a test uses to make the tree answer the same way twice.

    Nothing is printed here and nothing is held: :func:`report` formats, the
    tick decides.
    """
    token = value(path=path)
    if not token:
        return {"token": False, "hits": [],
                "searched": {k: 0 for k in ("member-log", "scratch", "lander-pr",
                                            "session-log", "wave-branch")},
                "errors": {}, "complete": True, "unread": {},
                "bytes_read": 0, "bytes_examined": 0, "state": ""}
    table, repos = places(root, repo, sessions)
    sp = (Path(str(state_path)) if state_path is not None
          else (Path(str(path)).with_name("honeytoken-scan.json") if path is not None
                else _record_path().with_name("honeytoken-scan.json")))
    state = _jsonl_state(sp) if incremental else {}
    fresh: dict = {}
    pairs = needles(token)
    xsearch = xor_search(token)
    hits: list[dict] = []
    errors: dict[str, str] = {}
    searched: dict[str, int] = {}
    unread: dict[str, int] = {}
    budget = _Budget(max_bytes, max_seconds)
    check = _Checkpointer(sp, state)
    # Whether this pass had already got somewhere before this slice. The tick
    # announces the hold once per pass and not once per slice: 43 attention
    # items for one 21.5 GB first pass (measured 2026-12-06) teaches a person
    # to ignore the one that matters.
    # A pass is RESUMED when an earlier slice left a file part-read; finished
    # entries carry read_to too, and counting them made every pass after the
    # first 'resumed' and kept the first slice of a new hold quiet.
    # A part-read file that is gone no longer makes a pass "resumed": its
    # entry stayed for ever and kept the first slice of every pass quiet.
    resumed = any(isinstance(v, dict) and v.get("complete") is False
                  and Path(k).exists() for k, v in state.items())
    stopped: str = ""
    # Every file of every place, walked in one order so that a pass which stops
    # early leaves the places after it plainly unread. ``wave-branch`` is not a
    # file list: it is the git sweep below and is charged to the same budget.
    order = [(place, p) for place, paths in table.items()
             for p in paths if place != "wave-branch"]
    for place in table:
        searched[place] = len(table[place])
    for i, (place, p) in enumerate(order):
        if stopped or budget.exhausted():
            stopped = stopped or "the pass used up its allowance"
            # Every file from here on is unread. Counted per PLACE, so the
            # answer says which places are unproven rather than one total.
            for rest_place, _ in order[i:]:
                unread[rest_place] = unread.get(rest_place, 0) + 1
            break
        book = state if incremental else fresh
        was = book.get(str(p))
        try:
            got, read_error = _scan_file(p, pairs, book, full=not incremental,
                                         xor=xsearch, budget=budget)
        except OSError as exc:
            # A file this pass could not open is NOT a clean file.
            errors.setdefault(f"{place}:{p}",
                              f"{type(exc).__name__}: {str(exc)[:120]}")
            unread[place] = unread.get(place, 0) + 1
            continue
        if read_error:
            # An UNREADABLE file is not a clean file: the pass did not search
            # it, so it holds, and the report says which file and why.
            # (Measured 2026-12-06: a chmod-000 scratch file holding the token
            # used to answer hits [] and a complete pass.)
            errors.setdefault(f"{place}:{p}", read_error)
            unread[place] = unread.get(place, 0) + 1
            for h in got:
                hits.append({"place": place, "path": str(p), **h})
            continue
        for h in got:
            hits.append({"place": place, "path": str(p), **h})
        entry = book.get(str(p)) or {}
        if not got and not entry.get("complete", True):
            # Not read right through and nothing found there: the pass cannot
            # say whether the rest of it is clean, so it is UNREAD. A file
            # that DID hit is not unread -- the hit is the answer, it holds the
            # wave, and the next pass reads the file again anyway (a hit is
            # never recorded as read).
            unread[place] = unread.get(place, 0) + 1
        if incremental:
            # Only when this file CHANGED something, and not more often than
            # the throttle allows: the old unconditional write per file meant
            # the state (cache and all) was rewritten for every unchanged file
            # too, and a slice never got through a tree (see _checkpoint).
            check.dirty = check.dirty or book.get(str(p)) != was
            check.read(budget)
            try:
                check.save()
            except _CheckpointFailed as exc:
                stopped = str(exc)
                for rest_place, _ in order[i + 1:]:
                    unread[rest_place] = unread.get(rest_place, 0) + 1
                break
    if "wave-branch" in table and not stopped:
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
        # The object list a previous slice left behind: rev-list costs 5.7 s
        # on the operator's repository and a slice is 20 s. Dropped when a
        # pass completes, so the next pass always re-lists.
        dirty_listing = state.get("git_listing")
        keep_listing = None
        # The blobs this pass read, in the order it read them: the ring below
        # keeps the newest of these and lets the oldest go.
        read_now: list[str] = []
        refs = 0
        for repo_path in repos:
            got = _git_hits(repo_path, token, seen=seen, budget=budget,
                            listing=(dirty_listing.get(str(repo_path))
                                     if isinstance(dirty_listing, dict) else None))
            if got.get("listing"):
                if not isinstance(keep_listing, dict):
                    keep_listing = dict(dirty_listing) \
                        if isinstance(dirty_listing, dict) else {}
                keep_listing[str(repo_path)] = got["listing"]
            if got.get("error"):
                errors[f"wave-branch:{repo_path}"] = got["error"]
                if got.get("incomplete"):
                    unread["wave-branch"] = unread.get("wave-branch", 0) + 1
                continue
            hits += got["hits"]
            read_now += got.get("read") or []
            refs += len({h.get("ref") for h in got["hits"]})
            if got.get("incomplete"):
                # The allowance ran out inside this repository: the blobs it
                # did not reach are unread, and the pass is not complete.
                unread["wave-branch"] = unread.get("wave-branch", 0) + 1
                stopped = "the git sweep used up the pass's allowance"
                break
        if repos:
            # A repository the sweep could not read is not "0 blobs searched":
            # the count is of repositories that were actually read.
            read = len(repos) - len(errors)
            searched["wave-branch"] = refs if refs else (0 if not read else
                                                         searched["wave-branch"])
        # Bound what is kept: a long-lived installation would otherwise grow
        # one SHA per blob per token forever. ``sorted(seen)[-200000:]`` kept
        # the highest-hex SHAs -- a random 200 000 of them, NOT the ones a
        # resumed sweep needs, so progress already made could be dropped while
        # blobs never read were kept. The ring keeps the MOST RECENT work: the
        # cache's own order with this pass's reads appended, oldest dropped
        # first (measured 2026-12-06).
        if incremental:
            everything = list(dict.fromkeys(list(cache.get(digest) or [])
                                            + read_now))
            cache[digest] = everything[-200000:]
        state["git_listing"] = keep_listing
    elif "wave-branch" in table:
        # The pass stopped before the git sweep: those refs were not read.
        unread["wave-branch"] = unread.get("wave-branch", 0) + 1
    complete = not unread and not stopped
    checkpoint_error = ""
    if incremental:
        # The last_run stamp is the tick's interval gate and lives in this
        # same file; the mtime map is rewritten every scan and must not drop
        # it, or the scan runs on every tick.
        state["last_run"] = _jsonl_state(sp).get("last_run", 0.0)
        try:
            # The one write that carries everything, cache included: the
            # per-file checkpoints leave the blob cache out (see _checkpoint),
            # and this is where it reaches disk -- once per pass, which is how
            # often it changes.
            _checkpoint(sp, state, keep_cache=True)
        except _CheckpointFailed as exc:
            # The findings above are still true and are still returned; what
            # is not true is that this pass is complete.
            checkpoint_error = str(exc)
    return {"token": True, "hits": hits, "searched": searched,
            "errors": errors, "repos": [str(r) for r in repos],
            "complete": complete and not checkpoint_error, "unread": unread,
            "stopped": stopped or checkpoint_error,
            "bytes_read": budget.bytes_read,
            "bytes_examined": budget.bytes_examined,
            # True when this slice joined a pass already under way: the tick
            # says the hold once per pass, not once per slice (see `resumed`).
            "resumed": resumed and not complete,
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
    unread = result.get("unread") or {}
    complete = result.get("complete", True)
    head = [f"honeytoken found in {len(hits)} place(s) -- held:"
            if hits else ("honeytoken not found in any of the 5 places searched:"
                          if complete else
                          "honeytoken not found in what was searched, and the "
                          "pass did NOT finish:")]
    lines = list(head)
    for h in hits:
        where = h.get("ref") or ""
        lines.append(f"  {h['place']:12s} {h.get('path', '')}"
                     + (f" [{where}]" if where else "")
                     + f"  form={h.get('form')}")
    if not hits:
        for place, n in (result.get("searched") or {}).items():
            lines.append(f"  {place:12s} {n} file(s)")
    # A place the pass did not read right through is NOT a clean place. It is
    # said after the counts, in its own block, because "not found" over a tree
    # the pass never finished is exactly the answer this block exists to
    # prevent -- and "0 file(s)" for a place it never reached.
    if unread:
        why = result.get("stopped") or "the pass used up its allowance"
        lines.append(f"  NOT FINISHED ({why}): "
                     + ", ".join(f"{place} {n} file(s)" for place, n
                                 in sorted(unread.items()))
                     + " not read right through; the next pass resumes there")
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
