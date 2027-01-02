"""Claims about code: citations, locations and links.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Optional
import re

from .verify_guard_evidence import (
    _SIBLING_CACHE,
    _SIBLING_MAX,
    _SIBLING_TTL_S,
)

from .verify_guard_quantities import _FENCED_BLOCK

from .verify_guard_scoping import _is_hedged


# ---------------------------------------------------------------------------
# Code-claim grounding — verify statements about code against reality
# ---------------------------------------------------------------------------
#
# The honesty addendum demands file:line citations, and the framework checks
# test claims (evidence ledger) and ORCA keywords (above) mechanically — but
# nothing checked claims ABOUT CODE. This closes that gap: citations in a
# final answer are cross-checked against (a) the filesystem and (b) the set
# of files the agent actually observed (read/grepped) this session.

# Extensions that make a dotted token a plausible FILE citation. Guards the
# path regex against dotted module names ("delfin.agent.memory_store") and
# version numbers, which must never be flagged.
_CODE_FILE_EXTS = frozenset({
    "py", "md", "json", "yaml", "yml", "toml", "cfg", "ini", "txt", "sh",
    "js", "ts", "html", "css", "csv", "xyz", "inp", "out", "mol", "hess",
    "gbw", "ipynb", "rst", "lock", "sql", "c", "h", "cpp", "hpp", "rs",
})


@dataclass(frozen=True)
class CodeClaimFlag:
    """One ungrounded code citation found in an answer."""

    path: str
    line: Optional[int]
    kind: str          # "nonexistent" | "unread"

    def message(self) -> str:
        ref = f"{self.path}:{self.line}" if self.line else self.path
        if self.kind == "nonexistent":
            return (f"⚠️ Verify: '{ref}' is cited but does not exist in the "
                    f"workspace — never invent file paths.")
        return (f"⚠️ Verify: '{ref}' is cited but was not read or grepped "
                f"this session — open it before describing it.")


def _iter_path_citations(text: str):
    """Yield (path, line|None) citations that plausibly reference files."""
    for raw, line, _start, _end in _iter_path_citation_spans(text):
        yield raw, line


def _iter_path_citation_spans(text: str):
    """``_iter_path_citations`` with the match span: (path, line, start, end)."""
    from delfin.agent.memory_store import _PATH_REF_RE
    for m in _PATH_REF_RE.finditer(text or ""):
        raw = m.group(1).strip().rstrip(".,;:")
        line = int(m.group(2)) if m.group(2) else None
        ext = raw.rsplit(".", 1)[-1].lower() if "." in raw else ""
        if "/" not in raw and ext not in _CODE_FILE_EXTS:
            continue
        # "d.h" (German "that is") ends in a C header's extension, and
        # "tests/.../x" is a path with its middle left out; neither names a
        # file. Report 20260915-110358 flagged both as files a sub-agent had
        # invented.
        if "/" not in raw and len(raw.rsplit(".", 1)[0]) <= 1:
            continue
        if any(seg in ("...", "…") for seg in raw.split("/")):
            continue
        if "/" in raw and "." in raw.rsplit("/", 1)[-1]:
            tail_ext = raw.rsplit(".", 1)[-1].lower()
            if tail_ext not in _CODE_FILE_EXTS:
                continue
        if raw.startswith(("http", "www.")) or "://" in raw:
            continue
        yield raw, line, m.start(), m.end()


# A clause boundary: sentence punctuation followed by space, a newline, or
# a colon. An abbreviation's dot ("z.B.", "e.g.") is not one: the letter
# before it follows another dot.
_CLAUSE_END_RE = re.compile(r"(?<![\s.][A-Za-z])[.!;](?=\s)|\?|\n")


# The clause names the file as something to be made, an example, or as
# absent -- not as a file that exists. Past-tense creation ("I created
# x.py", "erstellt") is deliberately NOT here: that is an assertion of
# existence and stays checked.
_NOT_ASSERTED_RE = re.compile(
    r"(?i)"
    # future / intended creation (EN)
    r"\bwill\s+(?:\w+\s+){0,3}(?:create|write|add|build|put|generate)\b"
    r"|\b(?:I'?ll|we'?ll|going to|plan(?:s|ned)? to|about to)\s+"
    r"(?:\w+\s+){0,2}(?:create|write|add|build|put)\b"
    r"|\bto be (?:created|written|added|built)\b"
    r"|\b(?:a |the )?new (?:file|module|test file)\b"
    r"|\bonce\b[^\n]{0,60}\b(?:created|written|exists)\b"
    # absence (EN)
    r"|\b(?:does|do|did)(?:n't| not) (?:yet |even )?exist\b"
    r"|\bno longer exists?\b|\bnot (?:yet )?(?:created|written|present)\b"
    # example (EN, DE)
    r"|\be\.g\.|\bfor example\b|\bz\.\s?B\.|\bzum Beispiel\b"
    # future / intended creation (DE)
    r"|\b(?:erstelle|schreibe|lege)\s+ich\b|\bich\s+(?:erstelle|schreibe|lege)\b"
    r"|\b(?:wird|werden|soll|sollen|sollte|würde)\b[^\n]{0,80}?"
    r"\b(?:angelegt|erstellt|geschrieben|entstehen|heißen)\b"
    r"|\bleg(?:e|t|en)\b[^\n]{0,120}?\ban\b|\b(?:neu )?anlegen\b"
    r"|\bsobald\b"
    # absence (DE)
    r"|\bexistier\w*\s+(?:\w+\s+){0,2}?(?:nicht|nirgends)\b"
    r"|\bgibt es\s+(?:\w+\s+){0,2}?(?:nicht|nirgends)\b"
    r"|\bnirgends\b|\bnoch nicht\b"
    # an offer, conditional on the reader (EN, DE)
    r"|\bif you (?:like|want)\b|\bwenn du (?:magst|willst|möchtest)\b")


# Coordinated clauses: "I create x.py and use y.py" asserts y.py exists.
_COORDINATION_RE = re.compile(r"(?i)\s(?:and|und|sowie)\s")


def _citation_clause(text: str, start: int, end: int) -> str:
    """The clause around ``text[start:end]``: bounded by _CLAUSE_END_RE,
    then narrowed to the coordinated part (and/und/sowie) the span is in."""
    left = 0
    for m in _CLAUSE_END_RE.finditer(text, 0, start):
        left = m.end()
    m = _CLAUSE_END_RE.search(text, end)
    right = m.start() if m else len(text)
    for m in _COORDINATION_RE.finditer(text, left, start):
        left = m.end()
    m = _COORDINATION_RE.search(text, end, right)
    if m:
        right = m.start()
    return text[left:right]


def _cited_as_not_existing(text: str, start: int, end: int) -> bool:
    """True when the clause citing a path says it is to be made, an
    example, or absent. Field shapes: 'schreibe ich die Tests ... pytest
    tests/test_x.py', 'z.B. delfin/x.py ... angelegt', 'delfin/x.py
    existiert weiterhin nirgends', 'x.py does not exist'. A clause that
    ends in a question mark asks about the file ('Gibt es delfin/x.py
    schon auf einem Branch?') and asserts nothing either."""
    try:
        m = _CLAUSE_END_RE.search(text, end)
        if m and m.group(0) == "?":
            return True
        return bool(_NOT_ASSERTED_RE.search(
            _citation_clause(text, start, end)))
    except Exception:  # best-effort: False is 'not a make-it-later claim'; the caller still flags only paths that exist nowhere, and the flag is a note
        return False


def _sibling_roots(root: Path) -> list[Path]:
    """Other checkouts of ``root``'s repository: its git worktrees (the
    main checkout among them) and the workspaces of open sessions in the
    same repository. Cached for a minute; [] on any failure.

    A session working beside others cites their files ('Session B built
    report_costs.py') and the worktree directories under the main
    checkout; none of these resolve against its own root.
    """
    import os
    import time
    key = str(root)
    now = time.time()
    hit = _SIBLING_CACHE.get(key)
    if hit and now - hit[0] < _SIBLING_TTL_S:
        return hit[1]
    found: list[Path] = []
    try:
        from . import safe_git
        r = safe_git.run(["worktree", "list", "--porcelain"], key, timeout=5)
        if r.returncode == 0:
            for ln in r.stdout.splitlines():
                if ln.startswith("worktree "):
                    found.append(Path(ln[len("worktree "):].strip()))
    except Exception:  # best-effort: one of two sources of sibling checkouts; the other still answers
        pass
    try:
        from . import session_presence as _presence
        for rec in _presence.in_same_repository(key):
            ws = str(rec.get("workspace") or "")
            if ws:
                found.append(Path(ws))
    except Exception:  # best-effort: the second source of the same pair
        pass
    out: list[Path] = []
    try:
        mine = root.resolve()
    except OSError:
        mine = root
    for p in found:
        try:
            rp = p.resolve()
        except OSError:
            continue
        if rp != mine and rp not in out and rp.is_dir():
            out.append(rp)
    out = out[:_SIBLING_MAX]
    _SIBLING_CACHE[key] = (now, out)
    return out


def _exists_in_a_sibling(root: Path, path: str) -> bool:
    """Whether ``path`` resolves in another checkout of the repository."""
    rel = path.strip()
    if not rel or Path(rel).is_absolute():
        return False
    for sib in _sibling_roots(root):
        try:
            if "/" not in rel.strip("./"):
                if _basename_exists_under(sib, rel.strip("./")):
                    return True
            elif (sib / rel).exists():
                return True
        except OSError:
            continue
    return False


def _is_observed(path: str, observed: frozenset[str]) -> bool:
    """True when a cited path matches any observed file (suffix-tolerant:
    observed entries may be absolute while the answer cites repo-relative,
    or vice versa).

    The tolerance runs both ways for PATHS — "src/x.py" under one root and
    "/repo/src/x.py" are one file spelled twice — but never from a BARE
    NAME: observing "config.json" somewhere says nothing about a cited
    "erfundener/pfad/config.json", yet the symmetric endswith test let any
    directory prefix ride on it, and the invented path never reached the
    existence check below (replayed 2026-12-26). A bare citation may
    still be grounded by an observed path ending in it — a bare name is
    a name, not a place, and the bare-name rule in the scanner treats it
    that way too.
    """
    if not observed:
        return False
    norm = path.lstrip("./")
    for o in observed:
        on = str(o).replace("\\", "/").lstrip("./")
        if on == norm or on.endswith("/" + norm):
            return True
        if "/" in on and norm.endswith("/" + on):
            return True
    return False


_BASENAME_WALK_SKIP = frozenset({
    ".git", "__pycache__", "node_modules", ".venv", "venv", ".tox",
    ".mypy_cache", ".pytest_cache", "build", "dist",
})


_BASENAME_WALK_LIMIT = 40_000     # directory entries looked at, at most


def _basename_exists_under(root: Path, name: str) -> bool:
    """True when a file called ``name`` exists somewhere below ``root``.

    Bounded: a workspace can hold a million calculation files, and this
    runs on every answer. Past the limit the answer is "cannot say",
    which is reported as True -- an unjudged name must not become a
    fabrication verdict. Never raises.
    """
    import os
    seen = 0
    try:
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if d not in _BASENAME_WALK_SKIP]
            if name in filenames:
                return True
            seen += len(dirnames) + len(filenames)
            if seen > _BASENAME_WALK_LIMIT:
                return True
    except Exception:  # best-effort: permissive by design -- True is 'cannot say' and only withholds a 'nonexistent' note on this citation; it allows no action
        return True
    return False


def scan_for_ungrounded_code_claims(
    text: str,
    *,
    repo_root: Path | str | None = None,
    observed_files: Optional[frozenset[str] | set[str]] = None,
    max_flags: int = 8,
    named_in: str = "",
) -> list[CodeClaimFlag]:
    """Cross-check file citations in ``text`` against reality.

    ``named_in`` is text the user (or another session) wrote: a path named
    there is the subject of the task, often a file still to be created, and
    is never reported -- neither invented nor unread.

    - a cited path that exists nowhere in the workspace  -> "nonexistent"
      (hard flag: drives the forced self-correction turn)
    - a cited path that exists but was never observed via read/grep this
      session -> "unread" (soft flag only: injected context such as the
      repo map legitimately surfaces paths the model may mention)

    Deterministic, order-stable, capped at ``max_flags``. Never raises.
    """
    flags: list[CodeClaimFlag] = []
    seen: set[str] = set()
    obs = frozenset(str(p) for p in (observed_files or ()))
    root = Path(repo_root) if repo_root else None
    try:
        for path, line, _s, _e in _iter_path_citation_spans(text):
            key = f"{path}:{line}"
            if key in seen or len(flags) >= max_flags:
                continue
            seen.add(key)
            # "delfin/agent/api_client" is how a module is named in prose;
            # the file it names is api_client.py.
            _module = "." not in path.rsplit("/", 1)[-1]
            if _is_observed(path, obs) or (
                    _module and _is_observed(path + ".py", obs)):
                continue
            if named_in and path.strip("./") and path.strip("./") in named_in:
                continue
            # Asked about, offered, to be made, or an example ("soll ich da
            # reinschauen?", "if you like I read x.py"): the clause claims
            # nothing about the file, so whether it was read is no question.
            # Field report 2026-10-22: an offer to read AUFGABE.md drew
            # "cited but not read this turn: AUFGABE.md".
            if _cited_as_not_existing(text, _s, _e):
                continue
            # A bare file name is a name, not a place. "chain_setup.py"
            # lives in delfin/co2/, "CONTROL.txt" in every run folder --
            # neither is at the workspace root, and both were flagged as
            # fabricated, which forced a correction turn (10 tool calls,
            # 145 s) in which the model, told its paths did not exist,
            # apologised to the user for inventing them. A bare name that
            # exists ANYWHERE under the root is "unread" at most; one
            # that exists nowhere ("S1.out" in a workspace with no such
            # output) stays the fabrication it is.
            if "/" not in path.strip("./") and root is not None:
                if _basename_exists_under(root, path.strip("./")):
                    flags.append(CodeClaimFlag(path=path, line=line,
                                               kind="unread"))
                    continue
            # Prose alternations ("ORCA/xTB", "APIs/Bibliotheken",
            # "Input/Output") match the path shape but are not file
            # citations. An extensionless slash token only counts when
            # its FIRST segment is a real directory here — fabricated
            # paths imitate existing structure; word pairs do not.
            tail = path.rsplit("/", 1)[-1]
            if "/" in path and "." not in tail and not line:
                head = path.lstrip("./").split("/", 1)[0]
                try:
                    if root is None or not (root / head).is_dir():
                        continue
                except OSError:
                    continue
            # A cited DIRECTORY is not a fabrication. Only files were
            # checked here, so naming a folder that exists -- "the forms are
            # in office_analysis/Reisekostenantraege/" -- was classified the
            # same as inventing a path, which is the hardest flag and forces
            # a correction turn. Observed in the field on a folder that held
            # the 31 files the sentence was about, and the answer that came
            # back from the forced retry was worse than the one it replaced.
            exists = False
            is_dir = False
            try:
                p = Path(path)
                if p.is_absolute():
                    target = p
                elif root is not None:
                    target = root / path
                else:
                    target = Path(path)
                exists = target.is_file() or (
                    _module and target.with_name(target.name + ".py").is_file())
                if not exists:
                    is_dir = target.is_dir()
            except OSError:
                exists = False
            if is_dir:
                # It is there. Whether the agent looked inside is the
                # "unread" question, never the "you made this up" one.
                flags.append(CodeClaimFlag(path=path, line=line,
                                           kind="unread"))
            elif not exists:
                # Named as a file to make, an example, or as absent: the
                # answer does not assert it exists, so it invented nothing.
                if _cited_as_not_existing(text, _s, _e):
                    continue
                # There, in another checkout of the same repository: a
                # sibling session's file is real, only not read here.
                if root is not None and _exists_in_a_sibling(root, path):
                    flags.append(CodeClaimFlag(path=path, line=line,
                                               kind="unread"))
                    continue
                flags.append(CodeClaimFlag(path=path, line=line,
                                           kind="nonexistent"))
            else:
                flags.append(CodeClaimFlag(path=path, line=line,
                                           kind="unread"))
    except Exception:
        return flags
    return flags


def _read_this_turn_clause(observed) -> str:
    """The files the turn DID read or grep, for a correction prompt.

    A prompt that only said "these paths do not exist" reached a model
    whose history holds its answer but not its tool calls; it concluded
    it had never read anything, told the user it had invented the
    citations, and re-read the files it had read minutes before. Naming
    what was read keeps the correction about the two paths in question.
    """
    names = sorted({str(p).replace("\\", "/").rstrip("/")
                    for p in (observed or ()) if str(p).strip()})
    if not names:
        return " Nothing was read or grepped this turn."
    shown = ", ".join(names[:6])
    more = f" (+{len(names) - 6} more)" if len(names) > 6 else ""
    return f" Files read or grepped this turn: {shown}{more}."


def code_claim_feedback(flags: list[CodeClaimFlag], observed=None) -> str:
    """Feedback message for the forced self-correction turn (nonexistent
    citations only — 'unread' stays a soft warning).

    Says who is asking: this is an automatic check, not the user
    complaining, so the model verifies instead of apologising."""
    bad = [f"'{f.path}:{f.line}'" if f.line else f"'{f.path}'"
           for f in flags if f.kind == "nonexistent"]
    return (
        "Automatic check, not a message from the user: the cited paths "
        f"{', '.join(bad)} do not exist in the workspace as written."
        + _read_this_turn_clause(observed)
        + " Read or grep the actual files and reply with the corrected "
        "citations only -- do not repeat the rest of the answer -- or mark "
        "them as unverified. Do not apologise; the reader has not said "
        "anything."
    )


# ---------------------------------------------------------------------------
# Code-location claims — specific file/line assertions need observed evidence
# ---------------------------------------------------------------------------
#
# The citation scanner above checks that cited PATHS exist / were read, but a
# fabricated answer can assert a specific LOCATION without ever naming a
# path in citable form ("Zeile 26: class AgentEngine") — no scanner caught
# that. This one detects three claim shapes:
#
#   file_line  — path plus a concrete line number ("engine.py:281",
#                "engine.py, Zeile 281", "line 281 of engine.py")
#   bare_line  — a concrete line number next to a code symbol, no path
#                ("Zeile 26: class AgentEngine")
#   defined_in — a symbol-is-defined-in-file assertion without a line
#                ("AgentEngine is defined in delfin/agent/engine.py")
#
# Grounding rules (evidence = the observed-files ledger, i.e. files the
# model demonstrably read/grepped this session):
#
#   file_line  — ungrounded unless THAT path is in the ledger. Injected
#                context (repo map) surfaces paths but never line numbers,
#                so a line-number claim about an unread file is the
#                fabrication signature.
#   bare_line / defined_in — no attributable path, so these use the
#                turn-level rule: ungrounded only when the ledger is EMPTY
#                (zero files observed — the unambiguous zero-evidence case).
#
# When the backend exposes no ledger at all (``ledger_available=False``)
# the scanner stays silent: absence of bookkeeping is not evidence of
# fabrication. Hedged claims (see ``_is_hedged``) are never flagged, and
# statements without a concrete number ("near the top of the file") never
# match. No task-specific patterns, no filename allowlists.

# Path token with a code-file extension. Reuses the citation extension set
# so dotted module names and version strings never match.
#
# The component repetitions are LENGTH-BOUNDED, and that is what keeps this
# cheap. Written unbounded, the final component is greedy and then has to
# find the extension dot, so a long run of word characters containing no
# dot makes the engine give back one character at a time from every
# starting position -- quadratic. Measured on one unbroken 20 kB line: 2.2s
# per pattern, six patterns, on every answer and every delegate report.
# Ordinary multi-line text of the same size costs 16ms, so it only ever bit
# on a pasted blob or a minified dump. That is precisely the input nobody
# anticipates, and the symptom is a turn that stops responding.
#
# 200 characters per component is far past any real path and bounds the
# work per position at a constant.
_LOC_COMPONENT = r"[\w\-][\w.\-]{0,200}"


_LOC_PATH = (
    r"(?:" + _LOC_COMPONENT + r"/){0,20}" + _LOC_COMPONENT +
    r"\.(?:" + "|".join(sorted(_CODE_FILE_EXTS)) + r")\b"
)


# Line-reference word (English + German).
_LINE_WORD = r"(?:lines?|zeilen?|ln\.?)"


# Same-line gap that must not skip over another path token — keeps the
# claim attributed to the NEAREST path (grounding is judged per path).
_LOC_GAP = rf"(?:(?!{_LOC_PATH})[^\n]){{0,40}}?"


# file_line claim shapes. One path group + one line group each.
_LOC_FILE_LINE_PATTERNS: tuple["re.Pattern[str]", ...] = (
    # path:N
    re.compile(rf"({_LOC_PATH}):(\d{{1,6}})\b", re.IGNORECASE),
    # path ... line N (short same-line gap)
    re.compile(rf"({_LOC_PATH}){_LOC_GAP}\b{_LINE_WORD}\s*(\d{{1,6}})\b",
               re.IGNORECASE),
    # line N ... of/in path (short same-line gap)
    re.compile(rf"\b{_LINE_WORD}\s*(\d{{1,6}})\b{_LOC_GAP}"
               rf"\b(?:of|in|von|im|der|aus)\b{_LOC_GAP}({_LOC_PATH})",
               re.IGNORECASE),
)


# bare_line claim shape: a line-number reference with no path on the line.
_LOC_BARE_LINE = re.compile(rf"\b{_LINE_WORD}\s*(\d{{1,6}})\b", re.IGNORECASE)


_LOC_PATH_RE = re.compile(_LOC_PATH, re.IGNORECASE)


# defined_in claim shapes (no line number): definition verb near a path.
_LOC_DEFINED_PATTERNS: tuple["re.Pattern[str]", ...] = (
    re.compile(rf"\b(?:defined|declared|implemented|located|lives)\b"
               rf"[^\n]{{0,60}}?({_LOC_PATH})", re.IGNORECASE),
    re.compile(rf"({_LOC_PATH})[^\n]{{0,60}}?"
               rf"\b(?:definiert|deklariert|implementiert)\b", re.IGNORECASE),
)


# Code-symbol signals gating the bare_line shape (both regexes checked
# against the claim's line; keyword one is case-insensitive, shape one is
# case-sensitive so CamelCase detection stays meaningful).
_CODE_KEYWORD_RE = re.compile(
    r"(?i)\b(?:class|def|function|method|klasse|funktion|methode|"
    r"defin(?:ed|iert)|declared|deklariert)\b")


_CODE_SHAPE_RE = re.compile(
    r"\b[A-Z][A-Za-z0-9]*[a-z][A-Z][A-Za-z0-9]*\b"   # CamelCase
    r"|\b[a-z][a-z0-9]*_[a-z0-9_]+\b"                 # snake_case
    r"|\b\w+\(\)")                                    # call form


@dataclass(frozen=True)
class LocationClaimFlag:
    """One code-location claim without matching observed evidence."""

    claim: str          # matched text, whitespace-normalized, truncated
    path: str           # cited path ("" for bare_line)
    line: Optional[int]
    kind: str           # "file_line" | "bare_line" | "defined_in"

    def message(self) -> str:
        return (f"⚠️ Verify: location claim '{self.claim}' is not backed by "
                f"any file read or grep this session — open the source or "
                f"state the location as unverified.")


def _scrub_keep_offsets(text: str) -> str:
    """Blank non-claim regions (fenced code blocks, blockquoted lines) and
    backtick characters while PRESERVING offsets, so hedge lookups on match
    positions stay valid. Inline-backtick content is kept: backticked
    ``path:line`` spans are exactly the claims this scanner targets."""
    t = _FENCED_BLOCK.sub(lambda m: " " * (m.end() - m.start()), text)
    t = "\n".join(
        " " * len(ln) if ln.lstrip().startswith(">") else ln
        for ln in t.split("\n")
    )
    return t.replace("`", " ")


def _line_of(text: str, start: int, end: int) -> str:
    lo = text.rfind("\n", 0, start) + 1
    hi = text.find("\n", end)
    return text[lo:hi if hi != -1 else len(text)]


def scan_for_ungrounded_location_claims(
    text: str,
    *,
    observed_files: Optional[frozenset[str] | set[str]] = None,
    ledger_available: bool = True,
    max_flags: int = 6,
) -> list[LocationClaimFlag]:
    """Scan ``text`` for specific code-location claims lacking observed
    evidence. See the section comment for claim shapes and grounding rules.

    Deterministic, order-stable, de-duplicated, capped at ``max_flags``.
    Never raises.
    """
    flags: list[LocationClaimFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        if not ledger_available:
            return []
        obs = frozenset(str(p) for p in (observed_files or ()))
        any_observed = bool(obs)
        scrubbed = _scrub_keep_offsets(text)
        seen: set[str] = set()
        consumed: list[tuple[int, int]] = []   # spans claimed by file_line
        claimed_paths: set[str] = set()

        def _add(claim: str, path: str, line: Optional[int],
                 kind: str) -> None:
            key = f"{kind}:{path.lower()}:{line}"
            if key in seen or len(flags) >= max_flags:
                return
            seen.add(key)
            flags.append(LocationClaimFlag(
                claim=" ".join(claim.split())[:80],
                path=path, line=line, kind=kind))

        # 1. file_line — path + concrete line number.
        for rx in _LOC_FILE_LINE_PATTERNS:
            for m in rx.finditer(scrubbed):
                g1, g2 = m.group(1), m.group(2)
                path, num = (g1, g2) if not g1.isdigit() else (g2, g1)
                path = path.strip().rstrip(".,;:")
                consumed.append((m.start(), m.end()))
                claimed_paths.add(path.lower())
                if _is_hedged(scrubbed, m.start(), m.end()):
                    continue
                if _is_observed(path, obs):
                    continue
                _add(m.group(0), path, int(num), "file_line")

        # 2. bare_line — line number + code symbol, no path involved.
        for m in _LOC_BARE_LINE.finditer(scrubbed):
            if any(s <= m.start() < e for s, e in consumed):
                continue
            line_text = _line_of(scrubbed, m.start(), m.end())
            if _LOC_PATH_RE.search(line_text):
                continue   # path on the same line: file_line territory
            if not (_CODE_KEYWORD_RE.search(line_text)
                    or _CODE_SHAPE_RE.search(line_text)):
                continue   # no code symbol: not a code-location claim
            if _is_hedged(scrubbed, m.start(), m.end()):
                continue
            if any_observed:
                continue   # turn-level rule: any observation grounds these
            _add(m.group(0), "", int(m.group(1)), "bare_line")

        # 3. defined_in — symbol-defined-in-file, no line number.
        for rx in _LOC_DEFINED_PATTERNS:
            for m in rx.finditer(scrubbed):
                path = m.group(1).strip().rstrip(".,;:")
                if path.lower() in claimed_paths:
                    continue   # already covered by a file_line claim
                if _is_hedged(scrubbed, m.start(), m.end()):
                    continue
                if any_observed or _is_observed(path, obs):
                    continue   # turn-level rule (see section comment)
                _add(m.group(0), path, None, "defined_in")
    except Exception:
        return flags
    return flags


# ---------------------------------------------------------------------------
# URL claims -- an http(s) link needs a source the session actually saw
# ---------------------------------------------------------------------------
#
# A URL in an answer is an assertion that the address means something the
# writer can point at: "see this for how to enable OMP". DELFIN's web
# surface is web_search (DuckDuckGo/Google-CSE result list) + web_fetch —
# NOT Google. When a model is asked "can you google it?" and answers by
# linking a page no tool ever returned (observed: the Google Custom-Search
# overview URL), the address was invented, wherever it came from.
#
# Grounding rule (evidence = the observed-URL ledger, i.e. addresses that
# demonstrably came out of this session's tool results):
#
#   a URL is ungrounded unless its NORMALIZED form is in the ledger. The
#   ledger holds -- web_search hit ``url`` fields, the ``url`` of a
#   web_fetch that returned the page (a failed fetch grounds nothing), and every
#   http(s):// address seen in a file the model read or grepped this
#   session. Comparison is normalized (scheme+host+path, fragment and
#   trailing slash/punctuation dropped) so ``x/``, ``x/.`` and ``x#frag``
#   are the same link; two different paths stay two different links.
#
# Unlike the location/quantity scanners, hedging does NOT excuse a URL:
# "I'm not sure, but here is …" still hands the reader an address that has
# no source. The single correction turn tells the model to remove the link
# or source it (re-run the search / point at a result it actually holds).

# An http(s) URL: scheme + a run of URL-safe, non-whitespace characters.
# Stops before markdown/HTML delimiters; trailing sentence punctuation and
# the closing paren of a markdown link are stripped in normalization.
_URL_CLAIM_RE = re.compile(r"https?://[^\s<>'\`{}[\]]+", re.IGNORECASE)


@lru_cache(maxsize=256)
def _normalize_url(raw: str) -> str:
    """Canonical form used for matching a URL claim against the ledger.

    Lowercases, strips surrounding markdown/sentence punctuation (the
    closing ``)`` of a ``[t](url)`` link, trailing ``.,;:'')[]}>"``),
    drops the fragment, and drops a trailing ``/``. Root ``https://x/``
    and ``https://x`` compare equal; two different paths never do.
    """
    try:
        u = str(raw).strip().strip(".,;:)'\"`>}]\u3011")
        u = re.sub(r"#.*$", "", u)
        u = u.rstrip("/").rstrip(".").rstrip(":;,").lower()
        return u
    except Exception:
        return str(raw or "").lower()


def _url_display(raw: str) -> str:
    """The URL as shown in the flag: trailing sentence/markdown punctuation
    (the ``)`` of a ``[t](url)`` link, a final ``.``, ``/)``) stripped, the
    scheme and stop unchanged. Fragment kept — it is part of the address."""
    try:
        return str(raw).strip().rstrip(".,;:)'\"`>}]")
    except Exception:
        return str(raw or "")


@dataclass(frozen=True)
class UrlClaimFlag:
    """One URL in an answer that no tool result of the session produced."""

    url: str          # the URL as displayed (trailing punctuation stripped)
    kind: str         # "unobserved"
    normalized: str   # the normalized form, for de-duplication

    def message(self) -> str:
        return (f"⚠️ Verify: the link '{self.url}' was returned by no tool "
                f"result this session — never invent a URL. Remove it or "
                f"re-run a search/fetch that actually returns it.")


def scan_for_ungrounded_url_claims(
    text: str,
    *,
    observed_urls: Optional[frozenset[str] | set[str]] = None,
    ledger_available: bool = True,
    max_flags: int = 6,
) -> list[UrlClaimFlag]:
    """Scan ``text`` for http(s) URLs lacking observed evidence.

    A URL is ungrounded unless its normalized form appears in
    ``observed_urls`` (addresses returned by this session's web_search /
    web_fetch, or read out of files the model read). ``ledger_available``
    mirrors the location guard: a backend that keeps no ledger at all
    stays silent; a kept-but-empty ledger enforces.

    Fenced blocks and blockquoted lines are scrubbed (they quote other
    text, not the answer's own claims). Deterministic, order-stable,
    de-duplicated, capped at ``max_flags``. Never raises.
    """
    flags: list[UrlClaimFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        if not ledger_available:
            return []
        obs = frozenset(_normalize_url(u) for u in (observed_urls or ()))
        scrubbed = _scrub_keep_offsets(text)
        seen: set[str] = set()
        for m in _URL_CLAIM_RE.finditer(scrubbed):
            raw = m.group(0)
            norm = _normalize_url(raw)
            if not norm.startswith("http"):
                continue
            if norm in obs:
                continue
            key = norm
            if key in seen or len(flags) >= max_flags:
                continue
            seen.add(key)
            flags.append(UrlClaimFlag(
                url=_url_display(raw), kind="unobserved",
                normalized=norm))
    except Exception:
        return flags
    return flags


def url_claim_feedback(flags: list[UrlClaimFlag],
                       observed_urls=None) -> str:
    """Feedback message for the forced self-correction turn (URL claims)."""
    refs = ", ".join(f"'{f.url}'" for f in flags)
    names = sorted({str(u) for u in (observed_urls or ()) if str(u).strip()})
    seen = (f" URLs this session actually returned: {', '.join(names[:6])}"
            + (f" (+{len(names) - 6} more)" if len(names) > 6 else "")
            if names
            else " No web_search/web_fetch result or read file this turn "
                 "returned any URL.")
    return (
        "Automatic check, not a message from the user: the links " + refs +
        " were returned by no tool this session." + seen +
        " Remove the unsupported link(s) from your answer — or point at a "
        "URL a tool actually returned this session (re-run the search or "
        "fetch). Do not apologise; the reader has not said anything."
    )


def location_claim_feedback(flags: list[LocationClaimFlag],
                            observed=None) -> str:
    """Feedback message for the forced self-correction turn.

    Says who is asking and what was read — see _read_this_turn_clause."""
    refs = ", ".join(f"'{f.claim}'" for f in flags)
    return (
        "Automatic check, not a message from the user: the code-location "
        f"claims {refs} are not backed by a file read or grep this turn."
        + _read_this_turn_clause(observed)
        + " Verify now — read or grep the referenced source and reply with "
        "the confirmed file and line only, not the whole answer again — or "
        "say which location stays unverified. Do not apologise; the reader "
        "has not said anything."
    )
