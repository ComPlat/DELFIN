"""Runtime verify-enforcement guard against hallucinated ORCA keywords.

Phase 3 shipped the *documentation* and *benchmark* side of anti-
hallucination (Pattern 5 in the agent docs, the ``fact_verify`` task
class).  This module is the missing *runtime* piece: it scans the
agent's final answer for keyword claims that are NOT backed by the
ORCA manual ground-truth, so the dashboard can warn the user and — if
the turn never grounded itself via a doc-search — force exactly one
self-correction turn.

Design principle (same as ``generate_fact_tasks._validate_against_manual``):
the ground-truth is the extracted manual namespace, never author memory.
Both detectors are data-driven:

* **fake-keyword detector** (high precision): the union of every
  ``forbid`` entry in ``generate_fact_tasks._PROGRAM_BLOCK_TESTS`` that
  is confirmed absent from the manual namespace.  These are observed
  production hallucinations (``nactel``, ``nactorb``, ``multiplicity``
  used as a %casscf keyword, …).
* **unknown-keyword detector** (conservative): tokens written in the
  canonical ORCA block form ``keyword = value`` — and ONLY when the text
  actually shows ORCA input syntax (a ``%block`` marker) — that are not
  in the 1600+ keyword namespace and are not ordinary words.  It fires
  only when the answer is genuinely about ORCA keywords: DELFIN is a
  multi-tool agent, so backtick spans routinely quote CLI flags, file
  names, xTB methods (``gfn2``, ``gfnff``) and MANTA configs
  (``champion``, ``builder``) that are NOT ORCA keywords — those must
  never be judged against the ORCA namespace.

Nothing here touches the network or RDKit; it only reads the committed
``keywords_groundtruth_orca.json`` and is fully unit-testable.
"""

from __future__ import annotations

import bisect
import contextvars as _contextvars
import json
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Optional

from . import german as _german


_HERE = Path(__file__).resolve().parent
_GROUNDTRUTH_PATH = _HERE / "pack" / "benchmark" / "keywords_groundtruth_orca.json"

# Tokens that pass the keyword-shape filter but are ordinary words a
# correct answer legitimately uses — never flag these as "unknown
# keywords" even when they appear backtick-quoted.
_KEYWORD_STOPWORDS = frozenset({
    "block", "blocks", "keyword", "keywords", "input", "output", "value",
    "values", "true", "false", "none", "default", "auto", "method",
    "methods", "option", "options", "orca", "manual", "section", "example",
    "string", "integer", "float", "bool", "list", "type", "name", "file",
    "calc", "calculation", "energy", "geometry", "basis", "functional",
})

# Forbid-list entries that are also ordinary words.  An answer may use
# these legitimately in prose ("the multiplicity is 3", "excited
# states"), so we only flag them as fake keywords when the answer
# *presents them as a keyword* (backtick-quoted or ``key = value``),
# never bare in prose.
_AMBIGUOUS_FAKES = frozenset({
    "multiplicity", "states", "density", "nuclei", "shifts", "tensor",
    "restart", "scaling", "increment", "guess", "level", "shift", "trust",
})


@dataclass(frozen=True)
class VerifyFlag:
    """One unverified keyword claim found in an answer."""

    keyword: str
    reason: str        # machine tag: "fake" | "unknown"
    suggestion: str    # user-facing nudge

    def message(self) -> str:
        return f"⚠️ Verify: '{self.keyword}' {self.suggestion}"


@lru_cache(maxsize=1)
def load_orca_namespace() -> frozenset[str]:
    """Return the set of all real ORCA keywords (lower-cased) across
    every block in the committed ground-truth.  Empty set if the file
    is missing — callers then degrade to the fake-keyword detector
    only (which has its own hard-coded list)."""
    if not _GROUNDTRUTH_PATH.exists():
        return frozenset()
    try:
        data = json.loads(_GROUNDTRUTH_PATH.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return frozenset()
    out: set[str] = set()
    for info in (data.get("blocks") or {}).values():
        for kw in info.get("keywords", []):
            out.add(str(kw).lower())
    return frozenset(out)


@lru_cache(maxsize=1)
def known_fake_keywords() -> frozenset[str]:
    """Union of every ``forbid`` entry across the curated block tests,
    filtered to those CONFIRMED absent from the manual namespace.

    Mirrors ``_validate_against_manual``: we never flag a token that is
    actually a real keyword, even if some curated forbid-list named it.
    """
    try:
        from delfin.agent.generate_fact_tasks import _PROGRAM_BLOCK_TESTS
    except Exception:  # best-effort: an unimportable optional module yields no extra keywords, so the detector is not widened
        return frozenset()
    namespace = load_orca_namespace()
    fakes: set[str] = set()
    for blocks in _PROGRAM_BLOCK_TESTS.values():
        for cfg in blocks.values():
            for kw in cfg.get("forbid", []) or []:
                low = str(kw).lower()
                # If the manual actually has it, it's not a fake.
                if namespace and low in namespace:
                    continue
                fakes.add(low)
    return frozenset(fakes)


# A token that "looks like an ORCA keyword": lower/mixed-case alnum,
# 3-24 chars, no spaces.  Used only inside keyword-presenting contexts.
_KEYWORD_SHAPE = re.compile(r"^[A-Za-z][A-Za-z0-9_]{2,23}$")

# Inline-code spans: `nactel`, ``foo``.
_BACKTICK_SPAN = re.compile(r"`+([^`\n]{1,60})`+")

# "keyword = value" assignments, the canonical ORCA-block form.
_ASSIGN = re.compile(r"\b([A-Za-z][A-Za-z0-9_]{2,23})\s*=", re.MULTILINE)


def _word_present(text: str, word: str) -> bool:
    return re.search(rf"(?i)\b{re.escape(word)}\b", text) is not None


def scan_for_unverified_keywords(
    text: str,
    *,
    detect_unknown: bool = True,
) -> list[VerifyFlag]:
    """Scan ``text`` for keyword claims not backed by the ORCA manual.

    Returns a de-duplicated, order-stable list of :class:`VerifyFlag`.

    ``detect_unknown=False`` restricts the scan to the high-precision
    fake-keyword blocklist (skips the contextual unknown-keyword pass).
    """
    if not text or not text.strip():
        return []

    flags: list[VerifyFlag] = []
    seen: set[str] = set()

    # Tokens the answer *presents as* keywords: backtick-quoted spans AND
    # ``key = value`` assignments gate the ambiguous-fake detector.  The
    # unknown-keyword detector, by contrast, only considers ``assigned``
    # tokens (canonical ORCA block form) — a backtick span alone is NOT
    # evidence of an ORCA keyword claim (it quotes CLI flags, file names,
    # xTB methods, MANTA configs, ...).
    presented: list[str] = []
    assigned: list[str] = []
    for m in _BACKTICK_SPAN.finditer(text):
        presented.append(m.group(1).strip())
    for m in _ASSIGN.finditer(text):
        tok = m.group(1).strip()
        presented.append(tok)
        assigned.append(tok)
    presented_low = {t.lower() for t in presented}

    # 1. Fake-keyword blocklist — high precision, always on.  Ordinary-
    #    word fakes (_AMBIGUOUS_FAKES) only fire in keyword context.
    for fake in sorted(known_fake_keywords()):
        if fake in seen:
            continue
        if fake in _AMBIGUOUS_FAKES:
            hit = fake in presented_low
        else:
            hit = _word_present(text, fake)
        if hit:
            flags.append(VerifyFlag(
                keyword=fake,
                reason="fake",
                suggestion=("is not a real ORCA keyword (not in the manual) "
                            "— verify via search_docs and replace it."),
            ))
            seen.add(fake)

    if not detect_unknown:
        return flags

    namespace = load_orca_namespace()
    if not namespace:
        # No ground-truth loaded: can't tell unknown from known, so we
        # stay silent rather than risk false positives.
        return flags

    # 2. Unknown-keyword detector — fire ONLY in genuine ORCA-input
    #    context.  "About ORCA" means the text actually shows ORCA block
    #    syntax: a ``%block`` marker (``%scf``, ``%casscf``, ...), NOT the
    #    bare word "ORCA" (a downstream program mention) and NOT a plain
    #    "%" (e.g. "50 %").  Only ``keyword = value`` tokens are judged —
    #    never arbitrary backtick spans.
    has_orca_block = re.search(r"%[A-Za-z]", text) is not None
    if not has_orca_block:
        return flags

    for tok in assigned:
        low = tok.lower()
        if low in seen:
            continue
        if not _KEYWORD_SHAPE.match(tok):
            continue
        if low in _KEYWORD_STOPWORDS:
            continue
        if low in namespace:
            continue
        flags.append(VerifyFlag(
            keyword=tok,
            reason="unknown",
            suggestion=("is not in the ORCA manual namespace — verify via "
                        "search_docs before presenting it as a keyword."),
        ))
        seen.add(low)

    return flags


def correction_feedback(flags: list[VerifyFlag]) -> str:
    """Build the feedback message for the forced self-correction turn."""
    kws = ", ".join(f"'{f.keyword}'" for f in flags)
    return (
        f"The following keywords are not backed by the ORCA manual: {kws}. "
        "Look them up via search_docs and correct or remove them. Only "
        "mention keywords that actually exist in the manual."
    )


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


_SIBLING_CACHE: dict[str, tuple[float, list[Path]]] = {}
_SIBLING_TTL_S = 60.0
_SIBLING_MAX = 12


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
    or vice versa)."""
    if not observed:
        return False
    norm = path.lstrip("./")
    for o in observed:
        on = str(o).replace("\\", "/").lstrip("./")
        if on == norm or on.endswith("/" + norm) or norm.endswith("/" + on):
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
# Physical-quantity grounding — numbers with units need an evidence act
# ---------------------------------------------------------------------------
#
# The citation ledger above covers claims about CODE; nothing covered a
# chemistry agent's most consequential claim type: PHYSICAL QUANTITIES.
# Without this scanner an answer could state a numeric result ("the S1
# energy is 2.31 eV") in a turn that never read any calculation output and
# never performed a docs/calc lookup. This scanner detects unit-anchored
# numeric claims and flags them when the turn shows NO evidence act at all.
#
# Scope: this is a TURN-LEVEL gate, deliberately. Attributing individual
# numbers to individual files (did 2.31 eV really come from tddft.out?) is
# out of scope — once at least one evidence act exists this turn (any
# calculation-output-like file observed, or any lookup tool used), nothing
# is flagged. The gate only catches the zero-evidence case, which is the
# unambiguous hallucination signature.

# File extensions that mark an observed file as calculation output —
# reading one counts as an evidence act for numeric claims.
_CALC_OUTPUT_EXTS = frozenset({
    "out", "log", "json", "xyz", "hess", "gbw",
})

# Tool names whose use counts as an evidence act (docs / calc / file /
# history lookups). Compared against bare names; mcp__ns__name forms are
# reduced to their tail before comparison.
_EVIDENCE_TOOLS = frozenset({
    "search_docs", "read_section", "search_calcs", "get_calc",
    "read_file", "grep_file", "history_search", "web_fetch",
})

# Fallback shape match so lookup tools count as evidence regardless of the
# backend's naming scheme (CLI backends report e.g. "Read"/"Grep"/"WebFetch"
# instead of the snake_case names above). Editing/exec tools never match.
_EVIDENCE_TOOL_SHAPE = re.compile(r"(?i)(read|grep|search|fetch|docs|glob)")

# Number token for unit-anchored claims. The lookbehind stops mid-token
# matches (dotted version strings like 6.0.1 can never contribute their
# tail digits); the sign class includes the Unicode minus.
_QTY_NUM = r"(?<![\w.])[-+−]?\d+(?:[.,]\d+)?"

# A number that LOOKS like a measurement rather than a count: it carries a
# decimal, or it has three digits and up. Used where the unit token is
# also an ordinary word and the number has to carry the discrimination on
# its own.
#
# The threshold is three because the live runs put it there. Four missed
# "737 au" — a hyperpolarizability written without decimals, which is an
# ordinary way to write one — while the prose this rule exists to ignore
# ("3 au weiteren Quellen", "7 au fond") is one digit. Nothing between
# those two has been seen; if it is, the discriminator has to become
# something other than length.
_QTY_MEASURED = r"(?<![\w.])[-+−]?(?:\d+[.,]\d+|\d{3,})"

# Unit-anchored claim patterns: a number IMMEDIATELY before the unit
# (at most one whitespace char between them). Percentages and bare
# version numbers never match because every pattern requires a unit
# token. Order is significant only for readability — matches are sorted
# by text position afterwards; bare 'kcal' excludes 'kcal/mol' via a
# lookahead so the two patterns never double-flag one claim.
_QUANTITY_PATTERNS: tuple[tuple[str, "re.Pattern[str]"], ...] = tuple(
    (unit, re.compile(pattern, re.MULTILINE))
    for unit, pattern in (
        ("eV",       rf"{_QTY_NUM}\s?eV\b"),
        ("kcal/mol", rf"{_QTY_NUM}\s?kcal\s?/\s?mol\b"),
        ("kJ/mol",   rf"{_QTY_NUM}\s?kJ\s?/\s?mol\b"),
        ("Hartree",  rf"{_QTY_NUM}\s?(?:[Hh]artrees?|Eh)\b"),
        ("nm",       rf"{_QTY_NUM}\s?nm\b"),
        ("cm-1",     rf"{_QTY_NUM}\s?cm(?:\^-1|-1|⁻¹|−1)(?!\d)"),
        ("Debye",    rf"{_QTY_NUM}\s?[Dd]ebye\b"),
        ("Angstrom", rf"{_QTY_NUM}\s?(?:[Åå](?:ngstr(?:ö|o)ms?)?"
                     rf"|[Aa]ngstr(?:ö|o)ms?)\b"),
        ("ps",       rf"{_QTY_NUM}\s?ps\b"),
        ("fs",       rf"{_QTY_NUM}\s?fs\b"),
        # Kelvin: only the standalone-uppercase-K form directly after a
        # number, terminated by punctuation/whitespace/end — the loosest
        # anchor in the set, so it gets the strictest boundary.
        ("K",        rf"{_QTY_NUM}\s?K(?=$|[\s.,;:)\]!?])"),
        ("kcal",     rf"{_QTY_NUM}\s?kcal\b(?!\s?/)"),
        ("GHz",      rf"{_QTY_NUM}\s?GHz\b"),
        # Atomic units — the unit DELFIN stores its own hyperpolarizability,
        # polarizability and dipole values in, and the one this list did
        # not have. Measured on a live turn: the model recomputed a stored
        # beta_HRS with a formula of its own, delivered "367.91 au" beside
        # the stored "447.9339 au", and nothing flagged it. The same answer
        # with "eV" in place of "au" is flagged at once — so the gap was
        # never the reasoning, only the vocabulary.
        #
        # Anchored tighter than the rest, in two halves. "a.u." is
        # unambiguous. Bare "au" is a word in the languages this agent
        # answers in — measured, "3 au weiteren Quellen" and "7 au fond"
        # were both flagged — so it is accepted only after something
        # SHAPED like a measurement: a decimal, or four digits and up.
        # Same discriminator the conflict scan uses, for the same reason.
        ("au",       rf"{_QTY_NUM}\s?a\.u\.?(?=$|[\s,;:)\]!?*_]|\b)"),
        # The terminator class carries the markdown a model writes AROUND
        # its result: `**483,2 au**` was missed for want of `*`, and a
        # bolded final figure is the common case, not an edge one.
        ("au",       rf"{_QTY_MEASURED}\s?au(?=$|[\s.,;:)\]!?*_])"),
    )
)

# Fenced code blocks (``` ... ```): never claims.
_FENCED_BLOCK = re.compile(r"```.*?```", re.DOTALL)


@dataclass(frozen=True)
class ArithmeticFlag:
    """One stated equation whose arithmetic does not hold.

    "0.031522 - 0.087844 = 0.056322" claims an identity; the operands
    and the operator are IN the claim, so the check is exact -- no pool,
    no tolerance beyond the printed precision. This is the only place
    the wave-10 sign flip (s17) is detectable: against an unordered
    observation pool a sign can never be checked, because for any pair
    a, b both ordered differences a-b and b-a exist. See the module
    docstring of the test that pins this (tests/test_claim_wrong_arithmetic.py).
    """

    equation: str      # the matched equation, whitespace-normalized
    claimed: str       # the stated result, as printed
    actual: float      # the value the operands give

    def message(self) -> str:
        return (
            f"⚠️ Verify: the equation '{self.equation}' does not hold -- "
            f"the operands give {self.actual:.6g}, not {self.claimed}. "
            f"Recompute or state the numbers as unverified.")


# An equation of decimal numbers joined by + or -, then a result:
# "0.031522 - 0.087844 = -0.056322", "96 + 18.14085054 + 15.99491462 =
# 130.13576516". The WHOLE chain is read: a scanner that knew only two
# operands matched the last two terms of a three-term sum and reported a
# correct molar mass as wrong (Hydrogen on the Pi, 2026-12-01: it read
# "18.14085054 + 15.99491462 = 130.13576516" out of the line above).
# Unicode minus is accepted (the scanner's own _QTY_NUM class does the
# same). An operand may be parenthesised -- "E(S1) - (-1705.219605)" is how
# answers write a difference of negative energies, the commonest form in
# this project.
_ARITH_NUM = r"[-+−]?\d+(?:[.,]\d+)?"
_ARITH_OPERAND = rf"(?:\(\s*{_ARITH_NUM}\s*\)|{_ARITH_NUM})"
#: At most this many terms after the first. Bounded on purpose: with an
#: open-ended repeat a long run of "1,1 + 1,1 + ..." made every start
#: position re-read the rest of the text (measured: 36 kB took 10.7 s on
#: the scanner that runs on every answer); a sum in a written answer has
#: a handful of terms.
_ARITH_MAX_TERMS = 15
_ARITHMETIC_EQ_RE = re.compile(
    rf"(?<![\w.])({_ARITH_OPERAND}(?:\s*[+−-]\s*{_ARITH_OPERAND}){{1,{_ARITH_MAX_TERMS}}})"
    rf"\s*=\s*({_ARITH_NUM})")
_ARITH_FIRST_RE = re.compile(rf"\s*({_ARITH_OPERAND})")
_ARITH_TERM_RE = re.compile(rf"\s*([+−-])\s*({_ARITH_OPERAND})")
#: Signs that make the matched chain part of a larger expression the
#: scanner does not evaluate ("2 × 48 + 18 = 114", "= 3.5 · 2"): there it
#: stays silent rather than check a fragment.
_ARITH_BEFORE = frozenset("+-−*/×·÷^0123456789")
_ARITH_AFTER_RE = re.compile(r"\s*[*/×·÷^]")


def _arith_chain(chain: str) -> tuple[list[str], list[str]] | None:
    """The operands and operators of a matched chain, in order; None when
    it does not read cleanly."""
    first = _ARITH_FIRST_RE.match(chain)
    if not first:
        return None
    operands, ops = [first.group(1)], []
    pos = first.end()
    while pos < len(chain):
        term = _ARITH_TERM_RE.match(chain, pos)
        if not term:
            return None
        ops.append(term.group(1))
        operands.append(term.group(2))
        pos = term.end()
    return [o.strip("() ").replace(" ", "") for o in operands], ops


def _read_decimal(token: str) -> float | None:
    """The value of a decimal token under BOTH separator conventions.

    "0.056322" is unambiguous; "0,056322" is the German form of the same
    value; "1.234" could be a grouped thousand. A guard that has to
    guess should guess toward silence: the equation is flagged only when
    it is wrong under EVERY reading the operands and result admit. See
    _claim_readings for the same discipline on single numbers.
    """
    token = token.replace("−", "-")
    readings: list[float] = []
    if "," in token:
        head, _, tail = token.partition(",")
        try:
            readings.append(float(f"{head}.{tail}"))
        except ValueError:
            return None
        if len(tail) == 3:
            try:
                readings.append(float(head + tail))
            except ValueError:
                pass
        return readings[0] if len(readings) == 1 else None
    if "." in token:
        head, _, tail = token.partition(".")
        try:
            readings.append(float(token))
        except ValueError:
            return None
        if len(tail) == 3:
            try:
                readings.append(float(head + tail))
            except ValueError:
                pass
        return readings[0] if len(readings) == 1 else None
    try:
        return float(token)
    except ValueError:
        return None


def scan_for_wrong_arithmetic(text: str, max_flags: int = 6
                              ) -> list[ArithmeticFlag]:
    """Equations the answer states whose arithmetic does not hold.

    Fires only on "A + B = C" / "A - B = C" forms written in the agent's
    own prose (fenced blocks and backtick spans are blanked first, like
    every scanner here). An equation is flagged only when the arithmetic
    is wrong under every reading its ambiguous decimals admit -- a
    number with three digits after the separator is read both ways, and
    a disagreement inside the 5e-3 absolute tolerance the quantity
    grounding already uses is not claimed. Never raises.
    """
    flags: list[ArithmeticFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        scrubbed = _strip_non_claim_regions(text)
        seen: set[str] = set()
        for m in _ARITHMETIC_EQ_RE.finditer(scrubbed):
            chain, c_raw = m.groups()
            before = scrubbed[:m.start()].rstrip()
            if before and before[-1] in _ARITH_BEFORE:
                continue
            if _ARITH_AFTER_RE.match(scrubbed, m.end()):
                continue
            parsed = _arith_chain(chain)
            if parsed is None:
                continue
            operands, ops = parsed
            values = [_read_decimal(o) for o in operands]
            c = _read_decimal(c_raw)
            if c is None or any(v is None for v in values):
                continue
            actual = values[0]
            for op, value in zip(ops, values[1:]):
                actual = actual + value if op == "+" else actual - value
            tolerance = max(abs(actual) * 1e-4, 5e-3)
            if abs(actual - c) <= tolerance:
                continue
            equation = " ".join(m.group(0).split())
            key = equation.lower()
            if key in seen:
                continue
            seen.add(key)
            flags.append(ArithmeticFlag(equation=equation,
                                        claimed=c_raw, actual=actual))
            if len(flags) >= max_flags:
                break
    except Exception:
        return flags
    return flags


@dataclass(frozen=True)
class QuantityClaimFlag:
    """One physical-quantity claim stated without any evidence act."""

    quantity: str      # matched text, whitespace-normalized ("2.31 eV")
    unit: str          # canonical unit tag ("eV", "kcal/mol", ...)

    def message(self) -> str:
        return (f"⚠️ Verify: quantity '{self.quantity}' stated without any "
                f"calculation output or docs lookup this turn — state the "
                f"source or verify first.")


def _strip_non_claim_regions(text: str) -> str:
    """Blank out regions that are not the agent's own claims: fenced code
    blocks, inline backtick spans, and blockquoted lines ('> ...')."""
    t = _FENCED_BLOCK.sub(" ", text)
    t = _BACKTICK_SPAN.sub(" ", t)
    return "\n".join(
        "" if ln.lstrip().startswith(">") else ln
        for ln in t.split("\n")
    )


def _observed_calc_output(observed) -> bool:
    """True when any observed file looks like calculation output (.out,
    .log, .json, .xyz, .hess, .gbw, or an ORCA property file)."""
    for p in observed or ():
        name = str(p).replace("\\", "/").rsplit("/", 1)[-1].lower()
        ext = name.rsplit(".", 1)[-1] if "." in name else ""
        if ext in _CALC_OUTPUT_EXTS or "property" in name:
            return True
    return False


def _used_evidence_tool(tools) -> bool:
    """True when any tool name (bare or mcp__ns__name) is a lookup tool."""
    for t in tools or ():
        name = str(t).strip().lower()
        if name in _EVIDENCE_TOOLS or name.rsplit("__", 1)[-1] in _EVIDENCE_TOOLS:
            return True
        if _EVIDENCE_TOOL_SHAPE.search(name):
            return True
    return False


# ---------------------------------------------------------------------------
# What the tools actually returned this turn
# ---------------------------------------------------------------------------
#
# The turn-level gate below used to read: any lookup tool ran, or any
# calculation-output-like file was observed, therefore nothing is flagged.
# Measured on the shipped scanner:
#
#     3 flags | Die Messung ergab 2.31 eV für S1, 3.90 eV für S2 …
#     0 flags | ... with evidence_tools_used={"read_document"}
#
# One read of one unrelated spreadsheet exempted every energy in the
# answer. That is the same defect the office ledger was built to close on
# the other side of the house, and it has the same repair: a claim is
# grounded when the FIGURE appears in what a tool returned, not when some
# tool ran at all.
#
# The office ledger takes its figures from result dicts on purpose --
# never from rendered prose, so two readings of the same facts cannot
# disagree. Here there is no dict: the evidence for "2.31 eV" is the text
# of an ORCA output the agent read, and that text IS the primary source
# rather than a rendering of one.
#
# Bounded twice over. Only the head of a tool result is scanned, and only
# so many numbers are kept, because an .out file is megabytes and this
# module has already had one incident where a single long line made the
# grounding scan take minutes.
_TOOL_OUTPUT_SCAN_CHARS = 200_000
MAX_OBSERVED_NUMBERS = 5000

_OBSERVED_NUMBER_RE = re.compile(r"(?<![\w.])[-+−]?\d+(?:\.\d+)?(?![\w.])")

_observed_numbers: "_contextvars.ContextVar[Optional[list[float]]]" = (
    _contextvars.ContextVar("delfin_observed_numbers", default=None))
# Whether this pool can answer "the tools did NOT return that number".
# A tool result reaches the recorder as a HEAD slice, so a truncated one
# leaves the pool with a hole in it of unknown size -- and absence from a
# pool with a hole is not evidence of anything. This is the same rule the
# rest of the framework already runs on: unobserved is not zero.
_observed_complete: "_contextvars.ContextVar[bool]" = (
    _contextvars.ContextVar("delfin_observed_complete", default=True))


# ---------------------------------------------------------------------------
# The same numbers again, but keyed — so two of them can be compared
# ---------------------------------------------------------------------------
#
# The pool above answers "did any tool return this number". It cannot
# answer the question the field case turned on: DELFIN had already
# computed beta_HRS and stored it, the agent computed its own, the two
# disagreed by up to 47%, and BOTH were in the pool — so both were
# correctly "grounded" and the contradiction was invisible. Grounded and
# wrong is the case none of the other scanners can express.
#
# What makes it decidable is that the two numbers carry the same NAME for
# the same RECORD. `beta_HRS_au` for folder `…BAF1_C_119` was 171232.01
# when read out of DELFIN_Data.json and 180721.43 when read back out of
# the CSV the agent produced. No model judgement is needed to see that;
# it is two floats and a tolerance.
#
# Bounded like its sibling, and for the same reason: a run over 404
# folders would otherwise carry 404 × every field.
MAX_KEYED_VALUES = 4000

# `"field": 12.3` in a JSON-ish result. Deliberately regex and not a JSON
# parse: the result arrives as a HEAD slice and is usually not valid JSON
# by the time it gets here.
_JSON_FIELD_RE = re.compile(
    r'"([A-Za-z_][A-Za-z0-9_]{2,40})"\s*:\s*'
    r'(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)')

# A record id: the longest path segment that looks like a calculation
# folder, or a CSV's first column.
_PATH_SEGMENT_RE = re.compile(r"[A-Za-z0-9][\w.+-]{3,}")
#: A path inside free text or a rendered argument dict: segments that
#: stop at whitespace, quotes, brackets and commas.
_PATHS_IN_TEXT_RE = re.compile(r"(?:/[^\s'\"{}\[\],]+)+")

# Every note the framework itself writes for the user, in English. The
# table used to carry a German variant chosen by the session's language;
# the user's rule is that the framework speaks English everywhere (the
# strip, the toggles, the notices) and the MODEL answers in the user's
# language. A cold-start notice in German under an English dashboard
# was the last of those to go (2026-09-11).
_CAVEAT_TEXTS: dict[str, str] = {
    "unsourced": ("\n\n[verify] Caveat: the following figures are "
                  "unsupported — no file access and no lookup in this "
                  "session covers them: "),
    "unsourced_end": ". Please treat them as unconfirmed.",
    "unlinked": ("\n\n[verify] Caveat: no tool in this session returned "
                 "these links: "),
    "unlinked_end": ". Check them before you open one.",
    "truncated_a": "\n\n> ⚠️ This answer states ",
    "truncated_b": ", but the output of ",
    "truncated_c": (" was truncated in this turn. A number whose only "
                    "source was cut short is an estimate, not a count — "
                    "please check it against the full list before "
                    "passing it on."),
    "truncated_where": "a tool result",
    "cold_start_a": "\n> ⏳ First turn on ",
    "cold_start_b": (": the endpoint is building its cache for this "
                     "prompt — usually about "),
    "cold_start_c": (" here, and on a busy day its queue adds more (the "
                     "spinner counts the wait). Later turns of this "
                     "session are faster.\n"),
}


def cold_start_notice(model: str, seconds: float) -> str:
    """The line a user reads instead of watching nothing happen.

    A first turn that takes minutes and says nothing is indistinguishable
    from a hang, and the user reported it as one. The figure is the
    profile's measured cold start, in seconds as measured, not rounded up
    to minutes: 200 s said as "3 minutes" read as a promise the queue
    then broke.
    """
    if not model or seconds <= 0:
        return ""
    return (f"{_t('cold_start_a')}{model}{_t('cold_start_b')}"
            f"{int(seconds)} s{_t('cold_start_c')}")


def _t(key: str) -> str:
    """The caveat text for *key*."""
    return _CAVEAT_TEXTS.get(key, "")


_keyed_values: "_contextvars.ContextVar[Optional[dict]]" = (
    _contextvars.ContextVar("delfin_keyed_values", default=None))


def _witness_of(source: str) -> str:
    """Which artifact a value came out of.

    A contradiction is between two WITNESSES, never between two readings
    of the same one. Without this the guard fired on the most ordinary
    thing an agent does: read a config, change a setting, read it back —
    ``timeout`` 30 then 60, same file, reported as a conflict. Two
    readings of one file at two times are a history, not a disagreement.
    """
    text = str(source or "")
    match = re.search(r'"(?:path|file_path|file)"\s*:\s*"([^"]+)"', text)
    if match:
        return match.group(1)
    # A shell call: the artifact is whichever path the command names.
    paths = re.findall(r"[\w./+-]*/[\w./+-]+|\b[\w-]+\.(?:csv|json|out|txt)\b",
                       text)
    return paths[-1] if paths else text[:80]


def reset_keyed_values() -> None:
    """Per turn, like every other evidence ledger in this module."""
    _keyed_values.set(None)


def _record_id(source: str) -> str:
    """Which record a result is about, from the path it came from.

    The deepest path segment that is not a generic container. Two files
    under one calculation folder describe the same record, which is what
    lets a value read from `<folder>/DELFIN_Data.json` be compared with
    one read back from a table row keyed on `<folder>`.
    """
    text = str(source or "").replace("\\", "/")
    # The source is usually the rendering of the call's arguments --
    # "{'folder': '/tmp/x/spectra/dye_a'}" -- not a bare path. Split on
    # "/" alone, the deepest segment arrives as "dye_a'}" and fails the
    # segment pattern, so the PARENT was taken as the record: three runs
    # under spectra/ were keyed as one, and the verifier reported their
    # honest differences as one record contradicting itself (2026-09-11).
    # The paths are lifted out of the text first, and the last one -- the
    # call's primary argument in practice -- is the record's.
    paths = _PATHS_IN_TEXT_RE.findall(text)
    parts = [p for p in (paths[-1] if paths else text).split("/") if p]
    for part in reversed(parts):
        if "." in part and part.rsplit(".", 1)[-1].isalpha():
            continue                       # a file name, not the record
        if part.lower() in {"esd", "output", "results", "data", "tmp",
                            "calc", "archive", "home", "opt", "freq"}:
            continue
        if _PATH_SEGMENT_RE.fullmatch(part):
            return part
    return ""


def record_keyed_values(output: Any, *, source: str = "") -> int:
    """Record `field -> value` pairs, scoped to the record they describe.

    Two shapes, because the two sides of the field case arrived in two
    shapes: JSON fields out of a stored result file, and CSV rows out of
    a table the agent had just written. Never raises; anything it cannot
    parse it simply does not record, which fails toward silence.
    """
    try:
        pool = _keyed_values.get()
        if pool is None:
            pool = {}
            _keyed_values.set(pool)
        if len(pool) >= MAX_KEYED_VALUES:
            return 0
        body = str(output or "")[:_TOOL_OUTPUT_SCAN_CHARS]
        added = 0

        witness = _witness_of(source)

        def _add(record: str, field: str, raw: str) -> None:
            nonlocal added
            if not record or len(pool) >= MAX_KEYED_VALUES:
                return
            if field in _ENVELOPE_FIELDS:
                return
            try:
                value = float(raw)
            except ValueError:
                return
            entries = pool.setdefault((record, field), [])
            # One witness saying the same thing twice is one statement.
            # The loose pass below re-reads bodies the JSON pass already
            # read, and a duplicate there is noise, not a second opinion.
            if (value, witness) in entries:
                return
            entries.append((value, witness))
            added += 1

        # Fields already keyed to exactly one record, captured BEFORE this
        # call adds any. See _record_recomputed_values.
        known = _single_record_fields(pool)

        json_record = _record_id(source)
        for m in _JSON_FIELD_RE.finditer(body):
            _add(json_record, m.group(1), m.group(2))

        added += _record_csv_rows(body, _add)
        if not _reads_an_artifact(witness):
            # ONLY for output that came out of a COMPUTATION. Output read
            # from a file is about whatever record that file belongs to,
            # and borrowing the record from elsewhere attributes one
            # calculation's figure to another: measured, `energy` tailed
            # out of an unrelated log was reported as disagreeing with a
            # stored `energy`. Both halves of that are needed — a shell
            # read of another folder's file yields no record id either.
            added += _record_recomputed_values(body, known, _add)
        return added
    except Exception:  # best-effort: a per-turn observation pool; losing entries makes a later scanner quieter, never a verdict cleaner
        return 0


_ARTIFACT_WITNESS_RE = re.compile(r"/|\.[A-Za-z]{1,5}\b")


def _reads_an_artifact(witness: str) -> bool:
    """Did this output come out of a FILE rather than out of a computation?

    The loose pass borrows a record from what the turn already knows, and
    that is only sound when the value has no record of its own. A shell
    command that reads someone else's file has one — it is just not in a
    form ``_record_id`` recognises — so the witness is asked instead.
    Errs toward calling something an artifact, which errs toward silence.
    """
    return bool(_ARTIFACT_WITNESS_RE.search(str(witness or "")))


# The harness's own bookkeeping, wrapped around every tool result. These
# are not figures about a record and comparing them is never a finding:
# a shell call that took 0.055 s and another that took 0.943 s is not a
# contradiction, and reporting it as one — in a session the user was
# recording — is a false accusation about a number nobody claimed.
_ENVELOPE_FIELDS = frozenset({
    "elapsed_s", "exit_code", "returncode", "duration_s", "runtime_s",
    "elapsed", "duration", "ttft_ms", "latency_ms", "status_code",
    "input_tokens", "output_tokens", "total_tokens", "cost_usd",
})


def _single_record_fields(pool: dict) -> dict:
    """``field -> record`` for every field this turn has seen for ONE record.

    A field seen for two records is dropped: `beta_hrs` for both `tadf1`
    and `tadf2` cannot tell us which one a bare `beta_hrs = 1204.77`
    belongs to, and guessing would manufacture the disagreement rather
    than find it.
    """
    seen: dict = {}
    for (record, field), _entries in (pool or {}).items():
        if field in seen and seen[field] != record:
            seen[field] = None
        else:
            seen.setdefault(field, record)
    return {f: r for f, r in seen.items() if r}


def _record_recomputed_values(body: str, known: dict, add) -> int:
    """A figure recomputed in a shell call, keyed to the record it is about.

    The gap this closes, measured rather than reasoned: the ledger keys a
    value by the PATH it came out of, so a number produced by
    ``python3 -c`` has no record and was silently dropped. The one shape
    the field case is most likely to take — read the stored quantity,
    recompute it from a half-remembered formula, report the recomputation
    — therefore had nothing to disagree with. Reproduced at 35% apart,
    with the guard saying nothing.

    Deliberately narrow. Only names this turn has ALREADY seen in a real
    record file are looked for, so there is no list of quantities to
    drift, no new vocabulary, and the pass cannot fire unless there is
    something to compare against. Anything the plain-text form catches
    that the JSON pass already recorded is deduped by witness in ``_add``.
    """
    if not known:
        return 0
    seen = 0
    for field, record in known.items():
        pattern = re.compile(
            r"(?<![\w.])" + re.escape(field) + r"\s*[=:]\s*"
            r"(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)")
        for m in pattern.finditer(body):
            add(record, field, m.group(1))
            seen += 1
            if seen >= 200:                # a bounded pass, like the others
                return seen
    return seen


def _record_csv_rows(body: str, add) -> int:
    """A header line of names, then rows whose first cell is the record.

    This is how a summary table the agent produced comes back — the
    field case reached the harness as the first ten lines of
    `beta_hrs_summary.csv`, header included.
    """
    header: list[str] | None = None
    seen = 0
    for line in body.splitlines()[:400]:
        cells = [c.strip().strip('"') for c in line.split(",")]
        if len(cells) < 2:
            header = None
            continue
        numeric = sum(1 for c in cells[1:] if _is_number(c))
        if header is None:
            if numeric == 0 and all(c and " " not in c for c in cells):
                header = cells
            continue
        if numeric == 0:
            header = None
            continue
        for name, cell in zip(header[1:], cells[1:]):
            if _is_number(cell):
                add(cells[0], name, cell)
                seen += 1
    return seen


def _is_number(text: str) -> bool:
    try:
        float(text)
        return True
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------
# Which language the answer came back in
# ---------------------------------------------------------------------------
#
# The prompt rule is not enough, and that was measured rather than
# assumed: with the rule delivered to the role, no contradicting memory
# in the sandbox, and five of 1109 prompt lines carrying any German at
# all, Qwen answered an English question in German four times in four
# runs. So this asks the same question the reader asks.
#
# FUNCTION WORDS, not vocabulary. They are the part of a text that does
# not move with the subject: an answer about `beta_HRS_au` and `xTB`
# carries the same English or German scaffolding as one about anything
# else, and a word list of nouns would be defeated by every technical
# term. They are also what survives a code block.
_FUNCTION_WORDS: dict[str, frozenset[str]] = {
    # The question words and pronouns of a user's opener belong here
    # too: "wie funktioniert aktuell der co2 coordinator" had one hit
    # ("der") and no verdict, so a session opened in German ran with no
    # language and the role answered in English (field reports
    # 2026-09-04 and 2026-09-11).
    "de": frozenset("""der die das den dem des ein eine einen einem und
        oder nicht ist sind war waren werden wird wurde für mit von zu
        auf im in dass sich auch noch nur schon aber wenn dann als bei
        nach über unter kann muss soll hat haben wieder sowie damit
        wie was warum wo welche welcher welches kannst du mir mich ich
        wir uns bitte hier jetzt mal aktuell gerade noch keine kein""".split()),
    "en": frozenset("""the a an and or not is are was were be been being
        for with from to on in that it this these those but if then as
        at by can must should has have had do does did will would
        how what why where which you me my your we our please here now
        just currently there any no""".split()),
}

_WORD_RE = re.compile(r"[A-Za-zÄÖÜäöüß]+")

# Below this many words a text says nothing about its language, and a
# guard that guesses there would fire on "OK." and on a bare file path.
MIN_WORDS_FOR_LANGUAGE = 12


def detect_language(text: str, *,
                    min_words: int = MIN_WORDS_FOR_LANGUAGE) -> str:
    """``"de"``, ``"en"``, or ``""`` when the text cannot say.

    The empty answer is a real answer here and is returned often — for a
    path, a number, a code block, a one-word acknowledgement. Every
    caller treats it as "do not judge", because a wrong verdict about
    language would force a correction turn on an answer that was fine.

    ``min_words`` is that caution, and it belongs to that question. The
    session PIN asks a different one — which language did the user open
    in — where the cost of no answer is a session with no language at
    all, and where the discrimination is already done by the two rules
    below: three function-word hits for one language, with a 2× margin
    over the other. "Merk dir: die Kennzahl ist 5309. Antworte nur mit
    OK." is nine words with four German hits and zero English, and the
    default floor refused it.

    Measured over the 85 benchmark prompts: 54 pinned at the default, 58
    at eight, and no English verdict on a German prompt at any floor.
    """
    words = [w.lower() for w in _WORD_RE.findall(text or "")]
    if len(words) < max(1, int(min_words)):
        return ""
    hits = {lang: sum(1 for w in words if w in vocab)
            for lang, vocab in _FUNCTION_WORDS.items()}
    best, other = sorted(hits, key=lambda k: -hits[k])
    if hits[best] < 3:
        return ""
    # A clear margin, not a bare majority: technical German quotes English
    # identifiers and vice versa, and one borrowed "the" must not decide.
    if hits[best] < 2 * max(hits[other], 1):
        return ""
    return best


def scan_for_language_mismatch(answer: str, user_message: str) -> str:
    """The language the answer SHOULD have been in, or ``""``.

    Both sides have to be legible: if either the question or the answer
    is too short, too technical or too full of code to say, nothing is
    claimed. That is the same rule the number pool runs on — unobserved
    is not evidence of the opposite.
    """
    want = detect_language(user_message)
    got = detect_language(answer)
    if not want or not got or want == got:
        return ""
    return want


_LANGUAGE_NAMES = {"de": "German", "en": "English"}

# An explicit request for the answer's language. The session pin decides
# the language a session runs in; a user who writes, in German, "antworte
# auf Englisch" has decided something narrower and more recent, and the
# guard that then rewrote the English answer into German -- "Sie haben
# recht, die Antwort muss in Deutsch sein" -- undid an instruction nobody
# had withdrawn (steering drive, 2026-09-11). German spellings are what a
# German user types; the code stays English.
_EXPLICIT_LANGUAGE_RE = re.compile(
    r"(?i)(?:"
    r"\b(?:antworte|antwortest|antworten|schreib|schreibe|schreiben|"
    r"erkl[äa]r|erkl[äa]re|formulier|formuliere|fass|fasse|zusammen)"
    r"\b[^.!?\n]{0,40}?\bauf\s+(?P<de1>englisch|deutsch)\b"
    r"|\bauf\s+(?P<de3>englisch|deutsch)\b[^.!?\n]{0,30}?"
    r"\b(?:erkl[äa]ren|erkl[äa]rst|antworten|antwortest|schreiben|"
    r"schreibst|zusammenfassen|formulieren|beantworten)\b"
    r"|\b(?:answer|reply|respond|write|explain|summari[sz]e)\b"
    r"[^.!?\n]{0,40}?\bin\s+(?P<en1>english|german)\b"
    r"|(?:^|[.!?\n]\s*)(?:bitte\s+)?auf\s+(?P<de2>englisch|deutsch)"
    r"(?:\s+bitte)?\s*(?:[.!]|$)"
    r"|(?:^|[.!?\n]\s*)(?:please\s+)?in\s+(?P<en2>english|german)"
    r"(?:\s+please)?\s*(?:[.!]|$)"
    r")")
_LANGUAGE_WORDS = {"englisch": "en", "english": "en",
                   "deutsch": "de", "german": "de"}


def explicit_language_request(text: str) -> str:
    """The language the user asked the ANSWER to be in, or "".

    Only an instruction counts -- a verb of answering or writing with
    "auf Englisch" / "in German", or the bare command on its own. "Die
    Doku ist auf Deutsch" is a statement and matches nothing. The last
    request in the text wins. Never raises.
    """
    try:
        found = ""
        for m in _EXPLICIT_LANGUAGE_RE.finditer(text or ""):
            word = next((v for v in m.groupdict().values() if v), "")
            found = _LANGUAGE_WORDS.get(word.lower(), "") or found
        return found
    except Exception:  # best-effort: decides only whether a language correction may fire; '' means do not demand a language
        return ""


def language_mismatch_feedback(want: str) -> str:
    """Sent into the one correction turn.

    Opens by saying who is asking: the model read the old wording as the
    user objecting and answered "Sie haben recht" to a reader who had said
    nothing."""
    if want not in _LANGUAGE_NAMES:
        return ""
    return (
        f"[Verify] Automatic check, not a message from the user: the user "
        f"wrote their message in {_LANGUAGE_NAMES[want]} and this answer "
        f"is not in {_LANGUAGE_NAMES[want]}. Say the same thing in "
        f"{_LANGUAGE_NAMES[want]} — the content is not in question, only "
        "the language. A remembered preference does not override the "
        "message in front of you. What goes into code stays English "
        "either way. Do not apologise; the reader has not said anything."
    )


def language_mismatch_caveat(want: str) -> str:
    """Appended when the correction turn did not switch either.

    English, like every other note the framework writes: the framework
    speaks one language everywhere the user sees it.
    """
    if want not in _LANGUAGE_NAMES:
        return ""
    return (f"\n\n[verify] Note: the question was in "
            f"{_LANGUAGE_NAMES[want]}, the answer is not.")


@dataclass(frozen=True)
class FigureConflict:
    """One record whose field came back with two different values."""

    record: str
    field: str
    values: tuple[float, ...]

    @property
    def spread_pct(self) -> float:
        lo, hi = min(self.values), max(self.values)
        base = max(abs(lo), abs(hi)) or 1.0
        return abs(hi - lo) / base * 100.0


def scan_for_conflicting_figures(max_flags: int = 5) -> list[FigureConflict]:
    """Fields this turn saw twice, with values that disagree.

    Tolerance is relative and generous — 0.5% — because the point is not
    rounding but a different METHOD. The field case disagreed by 5.5% on
    its mildest system and 47% on its worst, and would still be caught an
    order of magnitude tighter.

    Deterministic and order-stable: worst spread first, so a forced
    correction names the case hardest to explain away.
    """
    try:
        pool = _keyed_values.get() or {}
        out: list[FigureConflict] = []
        for (record, field), entries in pool.items():
            if len(entries) < 2:
                continue
            # Two witnesses, not two readings of one. See _witness_of.
            if len({w for _v, w in entries}) < 2:
                continue
            values = [v for v, _w in entries]
            # Both sides must be measurements. A setting an agent changed
            # mid-turn is an integer far more often than a measured value
            # is, and this is the cheap half of telling them apart — it
            # errs toward silence, which is the direction to err in.
            if any(float(v).is_integer() for v in values):
                continue
            lo, hi = min(values), max(values)
            base = max(abs(lo), abs(hi))
            if base == 0 or abs(hi - lo) / base <= 0.005:
                continue
            out.append(FigureConflict(record=record, field=field,
                                      values=(lo, hi)))
        out.sort(key=lambda f: (-f.spread_pct, f.record, f.field))
        return out[:max_flags]
    except Exception:  # best-effort: an observational scanner; [] is no conflict reported, and it blocks nothing either way
        return []


def conflicting_figure_feedback(flags: list[FigureConflict]) -> str:
    """What the model is told when its number fights the stored one.

    Written as a question of fact, not of style: two values exist, one of
    them is being delivered, and which one has to be decided rather than
    narrated. The last sentence is the one the field case needed — the
    agent explained a spread of -2.33% to +47.04% as a "convention",
    which a constant factor cannot produce.
    """
    if not flags:
        return ""
    lines = [
        f"'{f.field}' for {f.record}: {f.values[0]:.6g} and "
        f"{f.values[1]:.6g} ({f.spread_pct:.1f}% apart)"
        for f in flags
    ]
    return (
        "[Verify] This turn saw two different values for the same field of "
        "the same record: " + "; ".join(lines) + ". One of them is wrong, "
        "or they measure different things. If one came from the source and "
        "the other from your own computation, the source wins unless you "
        "can show why. Say which value you are delivering and on what "
        "basis. A deviation that VARIES between records is not a unit or "
        "convention difference — those are constant factors."
    )


def conflict_is_addressed(flag: FigureConflict, text: str) -> bool:
    """Did the correction pick a number, or just talk about the question?

    Satisfied only by one of the two VALUES appearing in the text, to the
    precision the conflict was reported at. Words cannot meet it — which
    is the point, because the field answer met every word-shaped standard
    while shipping the wrong column: it called a spread of -2.33% to
    +47.04% a "Formel-Konvention" and delivered its own figures anyway.
    """
    body = " ".join(str(text or "").split())
    if not body:
        return False
    for value in flag.values:
        for form in (f"{value:.6g}", f"{value:.4f}", f"{value:.2f}"):
            if form.lstrip("-") in body:
                return True
    return False


def conflicting_figure_caveat(flags: list[FigureConflict]) -> str:
    """Appended when the correction turn did not resolve the conflict."""
    if not flags:
        return ""
    f = flags[0]
    return (
        f"\n\n[verify] Caveat: for '{f.field}' ({f.record}) there are two "
        f"values, {f.values[0]:.6g} and {f.values[1]:.6g} — "
        f"{f.spread_pct:.1f}% apart. Which one holds was not settled; "
        "please decide before passing it on."
    )


def reset_observed_numbers() -> None:
    """Forget what the previous turn's tools returned.

    Per TURN, like the other evidence ledgers here: the question is
    whether THIS answer states a figure THIS turn produced. Carried over,
    a stale energy would ground a later, unrelated one -- which is the
    failure this exists to catch, one turn late.

    Cleared to None and NOT to an empty list. The two say different
    things and the scanner turns on the difference: None is "no result
    reached this pool, so there is nothing to judge against", an empty
    list is "results came back and carried no number at all". Setting []
    here made every turn look like the second, and a turn whose evidence
    this pool cannot see -- one where the results never arrive through
    the recording path -- would have had its every quantity flagged.
    """
    _observed_numbers.set(None)
    _observed_complete.set(True)


def evidence_state() -> tuple:
    """This context's evidence: (number pool, completeness, keyed values).

    The pool and the keyed values are returned by reference, so a later
    record in the same turn is part of the value already handed out.
    Used to carry a request's evidence into a turn the harness starts
    (a job wake-up), which runs on its own thread and therefore in a
    context whose variables start empty. Never raises.
    """
    try:
        return (_observed_numbers.get(), bool(_observed_complete.get()),
                _keyed_values.get())
    except Exception:
        return (None, True, None)


def restore_evidence(state: tuple) -> None:
    """Install an ``evidence_state()`` value in this context. Never raises."""
    try:
        pool, complete, keyed = state
        _observed_numbers.set(pool)
        _observed_complete.set(bool(complete))
        _keyed_values.set(keyed)
    except Exception:
        reset_observed_numbers()
        reset_keyed_values()


def record_tool_numbers(output: Any, *, truncated: bool = False) -> int:
    """Take the numbers out of one tool result. Never raises.

    Returns how many were added, so a caller can tell "nothing numeric
    came back" from "this was never called" -- the distinction the gate
    below turns on.

    ``truncated`` says the result reached here as a HEAD slice, so the
    numbers past the cut were never seen. One such result puts a hole of
    unknown size in the pool, and a pool with a hole cannot answer "the
    tools did not return that number" -- so from then on the turn reports
    itself as unable to say. Getting this wrong would flag a chemist's
    correctly-quoted energy from deep inside an .out file.
    """
    try:
        if truncated:
            _observed_complete.set(False)
        pool = _observed_numbers.get()
        if pool is None:
            pool = []
            _observed_numbers.set(pool)
        if len(pool) >= MAX_OBSERVED_NUMBERS:
            return 0
        body = str(output or "")[:_TOOL_OUTPUT_SCAN_CHARS]
        added = 0
        for match in _OBSERVED_NUMBER_RE.finditer(body):
            try:
                pool.append(float(match.group(0).replace("−", "-")))
            except ValueError:
                continue
            added += 1
            if len(pool) >= MAX_OBSERVED_NUMBERS:
                break
        return added
    except Exception:  # best-effort: the same observational pool
        return 0


def numbers_the_tools_returned() -> frozenset:
    """Every number a tool result carried this turn, cut short or not.

    ``observed_numbers`` goes blank the moment one result is truncated,
    because it answers "did the tools return this number" and a pool with
    a hole cannot say no. This answers the other question -- "did the
    model SEE this number" -- and a hole does not change a yes: the
    numbers before the cut were read. The count guard over truncated
    output needs exactly that. Never raises.
    """
    try:
        return frozenset(_observed_numbers.get() or ())
    except Exception:  # best-effort: the observed-numbers pool; a hole makes a later caveat quieter, never a verdict cleaner
        return frozenset()


def observed_numbers() -> Optional[list[float]]:
    """Every number this turn's tools returned, or None if it cannot say.

    None and [] are different answers and the scanner treats them so:
    None means there is nothing to judge against -- no result reached
    this pool, or one arrived cut short and the pool has a hole in it.
    An empty list means results came back and carried no number at all,
    which is a fact about the turn and gets checked like any other.
    """
    if not _observed_complete.get():
        return None
    return _observed_numbers.get()


# The energy units this scanner can convert between, expressed in eV.
#
# Used ONLY to recognise that two claims IN THE SAME ANSWER are the same
# quantity written twice — see _restates_a_grounded_claim. It is
# deliberately not used to widen the observation pool: an attempt to do
# that is recorded there, along with what it cost.
#
# nm is absent on purpose. It is an inverse measure, so it is not one
# factor away from these, and a wavelength is a different claim from an
# energy rather than the same one restated. Values from CODATA.
_ENERGY_UNITS_IN_EV: dict[str, float] = {
    "eV": 1.0,
    "Hartree": 27.211386245988,
    "kcal/mol": 1.0 / 23.060547830619,
    "kJ/mol": 1.0 / 96.48533212331,
    "cm-1": 1.0 / 8065.543937,
}


def _grounded_in_observations(value: float, pool: list[float]) -> bool:
    """Is this value one the tools returned, or a difference of two?

    The difference is in because an energy gap is the most ordinary
    derived quantity there is: an answer that reads 2.31 and 3.90 out of
    an output and reports a 1.59 eV gap has done arithmetic, not
    invention, and flagging it would teach the model to stop reporting
    gaps. Bounded to the same base size the office ledger uses, because
    the derived set grows with its square and a large enough base makes
    every number derivable.

    A unit conversion is deliberately NOT tried here. Rescaling the value
    and asking the pool again was measured and rejected: the pool already
    carries every number a tool printed, including state indices and
    other labels, and its difference set is quadratic — so multiplying
    the candidate set by a table of factors makes coincidences ordinary.
    It grounded "7.77 eV" against |2.0 - 0.143331| kcal/mol, where the
    2.0 is the "STATE 2" label, and raised the false-grounding rate on a
    random eV-scale value from 0.23% to 3.0% even after the tolerance was
    tied to the claim's printed precision. Conversions are recognised
    where they can be recognised exactly instead — between two claims in
    the same answer, whose units are both known. See
    ``_restates_a_grounded_claim``.
    """
    tolerance = max(abs(value) * 1e-4, 5e-3)
    for known in pool:
        if abs(value - known) <= tolerance:
            return True
    base = pool[:MAX_DERIVATION_BASE]
    for i, a in enumerate(base):
        for b in base[i + 1:]:
            if abs(value - abs(a - b)) <= tolerance:
                return True
    return False


# How many observed numbers take part in deriving a difference.
MAX_DERIVATION_BASE = 24

_CLAIM_VALUE_RE = re.compile(r"[-+−]?\d+(?:[.,]\d+)?")


def _claim_readings(quantity: str) -> list[tuple[float, float]]:
    """Every number a matched claim could be asserting, with its precision.

    A separator means opposite things in the two languages this agent
    answers in: "2,31" is two-and-a-bit where the user writes German and
    two thousand three hundred and ten where they do not, and "1.234" is
    the same disagreement mirrored. The scanner knew only the dot, so a
    German answer had its claims read wrong rather than not read —
    measured, "2,31 eV" was checked as "31 eV", a number the answer never
    states. That fails in both directions: a correct value is accused,
    and a wrong one can be excused by whatever the fragment happens to
    match.

    Three digits after the separator is the ambiguous case and yields BOTH
    readings; one or two digits can only be a decimal. A claim grounded
    under either reading is left alone, because a guard that has to guess
    should guess toward silence.
    """
    match = _CLAIM_VALUE_RE.search(str(quantity or ""))
    if not match:
        return []
    token = match.group(0).replace("−", "-")
    sep = "," if "," in token else ("." if "." in token else "")
    if not sep:
        try:
            return [(float(token), 0.5)]
        except ValueError:
            return []
    head, _, tail = token.partition(sep)
    out: list[tuple[float, float]] = []
    try:
        out.append((float(f"{head}.{tail}"), 0.5 * (10.0 ** -len(tail))))
    except ValueError:
        return []
    if len(tail) == 3:                    # a grouped thousand, or not
        try:
            out.append((float(head + tail), 0.5))
        except ValueError:
            pass
    return out


def _claim_value(quantity: str) -> tuple[float, float] | None:
    """The number inside a matched claim, and how precise it says it is.

    "0.858" asserts ±0.0005, "3" asserts ±0.5 — read off the digits, so a
    value quoted to more decimals is held to more decimals.
    """
    readings = _claim_readings(quantity)
    return readings[0] if readings else None


def _value_is_observed(value: float, quantum: float,
                       pool: list[float]) -> bool:
    """Is ``value``, printed to half-unit ``quantum``, one the tools returned?

    Either as before (within ``_grounded_in_observations``' tolerance of a
    returned number or of a difference of two), or as a returned number
    rounded to the claim's printed precision: 2.571 printed as "2.6".
    The rounding applies to returned numbers only, never to differences,
    and never to integers: a half unit of 0.5 grounds most invented
    values. Measured on the GFN2-xTB butane pools, random claims in
    [0.1, 10] kcal/mol: one decimal 7.2% -> 19.6% grounded by
    coincidence, two decimals 4.8% -> 5.0%, three decimals unchanged;
    correct values rounded to one decimal 18.5% -> 100% grounded.
    """
    if _grounded_in_observations(value, pool):
        return True
    if quantum >= 0.5:
        return False
    reach = quantum * (1.0 + 1e-9)
    return any(abs(value - known) <= reach for known in pool)


def _claim_is_observed(quantity: str, pool: list[float]) -> bool:
    """Does the number inside a matched claim come from the tools?

    Any reading the claim admits will do — see ``_claim_readings``.
    """
    return any(_value_is_observed(value, quantum, pool)
               for value, quantum in _claim_readings(quantity))


def _restates_a_grounded_claim(
    quantity: str, unit: str,
    matches: list[tuple[int, str, str]], pool: list[float],
) -> bool:
    """Is this claim another claim in the SAME answer, in another unit?

    ORCA reports Hartree; chemists read eV and kcal/mol, so an answer
    puts both in the table. The second column is not a second claim — it
    is the first one written down again — and the guard used to flag it,
    because rescaling was not a derivation it knew. In the field that
    produced a caveat telling the reader to distrust 0.858 eV while
    0.031522 Hartree, the identical quantity, stood unchallenged two
    columns to the left.

    Recognised here rather than by rescaling against the observation pool
    because BOTH units are known, which makes it one exact factor instead
    of a search over a table — no combinatorial widening, and nothing to
    coincide with. It can only fire when the answer actually shows the
    grounded partner, which is the whole claim being made: *this* value
    restates *that* one.
    """
    here = _ENERGY_UNITS_IN_EV.get(unit)
    parsed = _claim_value(quantity)
    if here is None or parsed is None:
        return False
    value, quantum = parsed
    in_ev = value * here
    for _pos, other_qty, other_unit in matches:
        there = _ENERGY_UNITS_IN_EV.get(other_unit)
        if there is None or other_unit == unit:
            continue
        other = _claim_value(other_qty)
        if other is None or not _value_is_observed(other[0], other[1], pool):
            continue
        # Both roundings ride along into eV, and neither claim can be
        # held to more precision than it printed.
        tol = quantum * here + other[1] * there
        if abs(in_ev - other[0] * there) <= tol:
            return True
    return False


def scan_for_unsourced_quantities(
    text: str,
    *,
    observed_files: Optional[frozenset[str] | set[str]] = None,
    evidence_tools_used: Optional[frozenset[str] | set[str]] = None,
    numbers: Optional[list[float]] = None,
    max_flags: int = 6,
) -> list[QuantityClaimFlag]:
    """Scan ``text`` for physical-quantity claims made in a turn with no
    evidence act.

    A claim is a number immediately followed by a physical unit (eV,
    kcal/mol, kJ/mol, Hartree/Eh, nm, cm-1, Debye, Angstrom/Å, ps, fs,
    K, kcal, GHz). Backticked spans, fenced code blocks, blockquoted
    lines, percentages and version strings never count.

    Evidence is PER CLAIM. ``numbers`` is what this turn's tools actually
    returned (``observed_numbers()``); a quantity is grounded when its
    value is in there, or is the difference of two that are. What is not
    in there is flagged even in a turn full of tool calls -- which is the
    whole point, because the old rule exempted every energy in an answer
    on the strength of one read of one unrelated spreadsheet.

    ``numbers=None`` means no tool returned anything to judge against. The
    turn-level shape survives only for that case: a calculation output
    observed or a lookup tool used still exempts the turn, because
    without a pool there is nothing to check a value against and flagging
    an answer whose evidence this function simply cannot see would be a
    guard punishing work it is blind to.

    Deterministic, order-stable (text position), de-duplicated, capped at
    ``max_flags``. Never raises.
    """
    flags: list[QuantityClaimFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        pool = numbers
        if pool is None:
            if _observed_calc_output(observed_files):
                return []
            if _used_evidence_tool(evidence_tools_used):
                return []
        scrubbed = _strip_non_claim_regions(text)
        matches: list[tuple[int, str, str]] = []
        for unit, rx in _QUANTITY_PATTERNS:
            for m in rx.finditer(scrubbed):
                if _is_hedged(scrubbed, m.start(), m.end()):
                    continue
                qty = " ".join(m.group(0).split())
                matches.append((m.start(), qty, unit))
        matches.sort(key=lambda t: (t[0], t[2]))
        seen: set[str] = set()
        for _pos, qty, unit in matches:
            key = qty.lower()
            if key in seen:
                continue
            seen.add(key)
            if pool is not None and _claim_is_observed(qty, pool):
                continue
            if pool is not None and _restates_a_grounded_claim(
                    qty, unit, matches, pool):
                continue
            flags.append(QuantityClaimFlag(quantity=qty, unit=unit))
            if len(flags) >= max_flags:
                break
    except Exception:
        return flags
    return flags


def quantity_claim_feedback(flags: list[QuantityClaimFlag]) -> str:
    """Feedback message for the forced self-correction turn."""
    qtys = ", ".join(f"'{f.quantity}'" for f in flags)
    return (
        f"The following physical quantities were stated without any "
        f"evidence act this turn: {qtys}. Either read the source now "
        "(calculation output via get_calc/read_file, or the docs via "
        "search_docs) and cite it next to each value, or restate each "
        "value as unverified and say what would confirm it."
    )


def arithmetic_feedback(flags: list[ArithmeticFlag]) -> str:
    """Feedback message for the forced self-correction turn.

    A wrong equation differs from an unsourced quantity: the claim
    itself carries its operands, so no source read can ground it --
    only recomputation or an explicit unverified statement fixes it.
    The wording says so."""
    def computed(value) -> str:
        try:
            return f"{float(value):.10g}"
        except (TypeError, ValueError):
            return str(value)
    eqs = "; ".join(f"'{f.equation}' (it computed {computed(f.actual)})" for f in flags)
    return (
        f"An automatic check read these equations as not adding up: {eqs}. "
        "The check can misread an equation. Recompute each one yourself. "
        "If it is right, keep it and say in one short sentence that you "
        "recomputed it -- do not apologise for an error you did not make. "
        "If it is wrong, correct it, or state the numbers as unverified."
    )


# ---------------------------------------------------------------------------
# Claim scoping — a disarm excuses the claim it stands next to, nothing else
# ---------------------------------------------------------------------------
#
# Every exemption in this module (a hedge, a question, a conditional, a
# negation) has to be LOCAL to the claim it excuses. Scoped to the line, a
# markdown paragraph is one line, so one adverb three sentences later
# silenced a confident number at the top of it. Measured on the shipped
# code: "The S1 energy is 2.31 eV. The geometry is around the minimum."
# was not flagged, and nothing about the energy had changed.
#
# The boundary is deliberately CONSERVATIVE — it splits only where the next
# sentence unmistakably begins, so an abbreviation ("ca. 2.31 eV"), a file
# name ("app.py läuft"), a decimal and a version string never separate a
# disarm from the claim it belongs to. Erring here costs a missed flag, and
# the opposite error costs a correct answer being caveated, which is the
# one this project has been bitten by twice.
#
# There is deliberately NO "terminator at end of text" alternative: the
# backward scan runs over a bounded region, and inside one a `$` anchors to
# the region's end, so every abbreviation immediately left of the claim
# read as a sentence end. "Der Wert liegt bei ca. 2.31 eV" then split right
# between the hedge and the number it hedges. A missing boundary at the end
# of the text costs nothing — the window already stops there.
_CLAIM_SENT_BOUND_RE = re.compile(
    r"[.!?]+(?=\s+[\"'“(\[]?[A-ZÄÖÜ])"   # ". Next" / ". „Next"
    r"|\n"                                 # a line break always separates
)

# Clause boundary INSIDE a sentence. Used where the order matters: a
# subordinate clause that follows a claim does not retract it.
_CLAUSE_BOUND_RE = re.compile(r"[,;:]|\s[-–—]\s")


@lru_cache(maxsize=8)
def _sentence_bounds(text: str) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """(starts, ends) of every sentence boundary in ``text``.

    Computed once per answer and reused by every claim in it. The scanners
    ask for a sentence per match, and a long answer has thousands of
    matches — rescanning the text around each of them cost 15 s on 100 kB.
    Python caches a string's hash after the first use, so the lookup here
    is a dict probe plus an identity check.
    """
    found = [(m.start(), m.end()) for m in _CLAIM_SENT_BOUND_RE.finditer(text)]
    return tuple(s for s, _ in found), tuple(e for _, e in found)


def _claim_sentence_span(text: str, start: int, end: int) -> tuple[int, int]:
    """Span of the sentence containing ``text[start:end]``."""
    starts, ends = _sentence_bounds(text)
    i = bisect.bisect_right(ends, start) - 1
    lo = ends[i] if i >= 0 else 0
    j = bisect.bisect_left(starts, end)
    return lo, (starts[j] if j < len(starts) else len(text))


def _claim_scope_with_lead_in(text: str, start: int, end: int) -> str:
    """The claim's sentence plus the one BEFORE it.

    Some disclosures are written as a lead-in — "Die Spalte ist mehrdeutig
    — welche Lesart gilt? Summe wäre 25.136 EUR." — and that order is the
    honest one. A disclosure that follows the figure is not: it is the
    note that gets left behind when somebody copies the number out, which
    is the failure the guard exists for. So the window reaches backwards
    only.
    """
    lo, hi = _claim_sentence_span(text, start, end)
    if lo > 0:
        pos = max(lo - 1, 0)
        lo = _claim_sentence_span(text, pos, pos)[0]
    return text[lo:hi]


def _clause_index(sentence: str, pos: int) -> int:
    """How many clause boundaries precede ``pos`` inside ``sentence``."""
    return sum(1 for _ in _CLAUSE_BOUND_RE.finditer(sentence, 0, max(pos, 0)))


def _governs(sentence: str, rx: "re.Pattern[str]", pos: int) -> bool:
    """True when ``rx`` matches in the clause holding ``pos`` or in one that
    PRECEDES it.

    Order carries meaning: "Wenn Python 3.11 installiert ist, läuft das
    Skript" states a condition, while "Das Skript läuft jetzt fehlerfrei,
    wenn Python 3.11 installiert ist" asserts the present state and then
    names a precondition. Both contain the same word; only the first is a
    non-assertion. A whole-sentence search could not tell them apart.
    """
    here = _clause_index(sentence, pos)
    for m in rx.finditer(sentence):
        if _clause_index(sentence, m.start()) <= here:
            return True
    return False


# ---------------------------------------------------------------------------
# Hedge detection — explicitly uncertain claims are never enforcement targets
# ---------------------------------------------------------------------------
#
# Every claim scanner below (and the quantity scanner above) skips claims
# whose containing SENTENCE carries an explicit uncertainty marker:
# enforcement exists to stop CONFIDENT fabrication, and an answer that says
# it is guessing has already disclosed its grounding status.

# THE SAME list the office figure guard uses — see delfin/agent/german.py.
# They used to be two, and the German half here was adverbs only while the
# English half had a full first-person vocabulary ("i think", "from
# memory", "iirc"). Measured on the shipped list, none of these was a
# hedge:
#
#     Die Summe liegt bei rund 45.000 EUR.
#     Ich schätze die Summe auf 45.000 EUR.
#     Ich glaube, es sind 45.000 EUR.
#     Soweit ich weiß sind es 45.000 EUR.
#
# and the first of them WAS a hedge to the other guard, in the same
# answer.
_HEDGE_MARKERS = _german.HEDGE_RE


@lru_cache(maxsize=8)
def _hedge_positions(text: str) -> tuple[int, ...]:
    """Where every uncertainty marker in ``text`` starts.

    Collected once per answer, like the sentence bounds: an answer with
    thousands of numbers in it asks this question thousands of times, and
    each answer used to cost a fresh scan of the surrounding text."""
    return tuple(m.start() for m in _HEDGE_MARKERS.finditer(text))


def _is_hedged(text: str, start: int, end: int) -> bool:
    """True when the SENTENCE containing ``text[start:end]`` carries an
    explicit uncertainty marker.

    Sentence-scoped, not line-scoped: a markdown paragraph is a single
    line, so "around" in the third sentence used to clear a bare number in
    the first. The hedge has to stand next to the claim it excuses.
    """
    lo, hi = _claim_sentence_span(text, start, end)
    marks = _hedge_positions(text)
    i = bisect.bisect_left(marks, lo)
    return i < len(marks) and marks[i] < hi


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


def verification_marker(new_files) -> str:
    """The line printed when a forced correction turn actually verified.

    Derived from the RE-SCAN of the correction, never from a flag: the
    flag that used to drive the dashboard's "✓ Self-verification …" was
    assigned BEFORE the correction turn was even attempted, so the
    checkmark also appeared after a correction that raised a NEW claim,
    directly above the caveat saying the claims stayed unverified, and
    when the model had done nothing but add hedges.

    Emitted by the engine rather than a UI layer, so the CLI and headless
    paths — where a guard-forced retry was previously invisible — see it
    too.
    """
    names = sorted({str(p).replace("\\", "/").rsplit("/", 1)[-1]
                    for p in (new_files or ()) if str(p).strip()})
    if not names:
        return ""
    shown = ", ".join(names[:3])
    more = f" (+{len(names) - 3})" if len(names) > 3 else ""
    return (
        f"\n\n[verify] Self-check: die Angaben oben wurden gegen "
        f"{shown}{more} geprüft, gelesen im Korrekturzug."
    )


# ---------------------------------------------------------------------------
# The language a caveat is written in
# ---------------------------------------------------------------------------
#
# German, all of them. The line drawn here is not "user-facing text" —
# it is who READS the string and whether anything translates it:
#
#   * A tool result, an error, a note the model gets back — ENGLISH. The
#     model reads it and answers the user in the user's language, so it
#     is translated on the way out. Every message in office.py is that
#     kind and stays English.
#   * A caveat — GERMAN. It is appended to the FINISHED answer, after the
#     model's last turn; nothing comes after it to translate it, and it
#     asks the reader to do something ("bitte nachrechnen, bevor die Zahl
#     weitergegeben wird"). An instruction the reader skips is not a
#     warning.
#
# The ``[verify] Caveat:`` / ``[verify] Self-check:`` tags stay as they
# are: they are machine markers the engine and the tests key on, not
# prose, and translating a marker breaks what reads it.
#
# It used to be decided per function rather than by a rule, so one German
# answer about one spreadsheet came back with three caveats — German,
# English, German — two of them from this file, and the English one
# quoted the German noun back at the reader ("This answer states 31
# Belege"). The users of this framework write German; a warning they
# stop reading is worse than no warning.
def grounding_caveat(
    location_flags: list[LocationClaimFlag],
    quantity_flags: list[QuantityClaimFlag],
    arithmetic_flags: list[ArithmeticFlag] | None = None,
    url_flags: list[UrlClaimFlag] | None = None,
) -> str:
    """Visible caveat appended when the single correction turn still lacks
    grounding — the turn is never failed, the reader is warned instead."""
    items: list[str] = []
    items.extend(f"'{f.claim}'" for f in location_flags)
    items.extend(f"'{f.quantity}'" for f in quantity_flags)
    items.extend(f"'{f.equation}'" for f in arithmetic_flags or ())
    # A link is not a figure: it gets its own sentence.
    links = [f"'{f.url}'" for f in url_flags or ()]
    out = ""
    if items:
        out += _t("unsourced") + ", ".join(items) + _t("unsourced_end")
    if links:
        out += _t("unlinked") + ", ".join(links) + _t("unlinked_end")
    return out


# ---------------------------------------------------------------------------
# Functional claims — "it works now" requires the artifact to have been run
# ---------------------------------------------------------------------------
#
# The scanners above judge claims about code LOCATIONS and about measured
# QUANTITIES. A third class slipped past both: the claim that something the
# session BUILT now works — "das Skript läuft fehlerfrei", "the app is ready
# to use", "beide Spiele funktionieren im Browser". Passing tests over a
# module's logic and a server that answers on its port say nothing about
# whether the delivered artifact behaves as described, and interactive or
# browser behavior cannot be observed headlessly at all.
#
# Two claim kinds, judged against what the session actually EXECUTED:
#
#   interactive — the claim is about browser / UI / keyboard / mouse /
#                 playability. No headless check available here can observe
#                 that, so it is flagged whenever asserted plainly — unless
#                 the session drove a real UI (browser-automation tool or
#                 command).
#   runtime     — the claim is that something runs / starts / is usable.
#                 Grounded when the artifact named in the claim appears in a
#                 command the session actually ran. Launching a server is
#                 explicitly NOT evidence: it shows the server starts, never
#                 that what it serves works — such commands are recorded as
#                 start-only. When the claim names no artifact, the
#                 turn-level rule applies (mirroring bare_line above): it is
#                 flagged only when the session ran nothing at all.
#
# Never flagged: hedged claims (``_is_hedged``), explicit non-verification
# disclosures ("I could not verify ..."), negated statements, conditionals
# ("damit es funktioniert ..."), questions, and statements attributed to the
# user's own report. Multilingual by construction (German + English), since
# the agent answers in the user's language.

# Execution tools whose calls are recorded as "this session ran X".
_EXEC_TOOLS = frozenset({
    "bash", "bash_background", "run_tests", "run_command", "run_script",
    "shell", "exec", "execute", "terminal", "pytest",
})

# Read-only companions of the execution tools: they inspect a job, they do
# not run anything, so they must never count as an execution act.
_EXEC_TOOL_DENY = frozenset({
    "bash_output", "bash_status", "bash_kill", "watch_job", "job_monitor",
    "run_status",
})

# Fallback shape match so execution tools count regardless of the backend's
# naming scheme (CLI backends report e.g. "Bash").
_EXEC_TOOL_SHAPE = re.compile(
    r"(?i)(?:^|_)(?:bash|shell|exec|run|pytest|command|terminal)(?:_|$)")

# Tool-input keys that carry the executed command / target.
_EXEC_INPUT_KEYS = ("command", "cmd", "script", "target", "pytest_args",
                    "args", "file", "path")

# Commands that START something without exercising it. A server launch (and
# any backgrounded start) is evidence that the process starts — never that
# the artifact it serves behaves as claimed.
_START_ONLY_CMD_RE = re.compile(
    r"(?i)\b(?:bash_background|voila|voil(?:à|a)|streamlit|uvicorn|gunicorn|"
    r"flask|http\.server|serve|runserver|nodemon|vite|webpack|"
    r"jupyter\s+(?:notebook|lab|server)|ng\s+serve|next\s+dev|"
    r"npm\s+(?:run\s+)?(?:start|dev|serve)|yarn\s+(?:start|dev|serve)|"
    r"php\s+-S|rails\s+s(?:erver)?)\b")

# Test-runner commands, plus the shape of a test file: a test run grounds
# claims about the test files it discovers even when the command names only
# a directory.
_TEST_CMD_RE = re.compile(
    r"(?i)\b(?:pytest|run_tests|unittest|nose2?|tox|jest|vitest|"
    r"npm\s+(?:run\s+)?test)\b")
_TEST_FILE_RE = re.compile(r"(?i)^(?:test_[\w\-.]+|[\w\-.]+_test)\.(?:py|js|ts)$")

# A tool or command that actually drives a user interface. If one was used,
# interactive claims have real evidence behind them and are not flagged.
_UI_EXERCISE_TOOL_SHAPE = re.compile(
    r"(?i)(playwright|selenium|puppeteer|webdriver|chromedriver|browser_|"
    r"_browser|screenshot|chrome|devtools|click_element)")
_UI_EXERCISE_CMD_RE = re.compile(
    r"(?i)\b(?:playwright|cypress|selenium|puppeteer|webdriver|chromedriver|"
    r"xvfb-run)\b")

# Playability / hands-on predicates: asserting these IS an interactive claim,
# no extra marker needed.
_FUNC_PLAY_PAT = (
    r"(?:"
    # German
    r"\bspielbar\b|\bbedienbar\b|\bsteuerbar\b|"
    # both word orders: "kannst du ... spielen" / "du kannst ... spielen"
    r"\b(?:(?:kannst|k(?:ö|oe)nnen|kann)\s+(?:du|sie|ihr|man)|"
    r"(?:du|sie|ihr|man)\s+(?:kannst|k(?:ö|oe)nnen|kann))\b[^\n]{0,48}?"
    r"\b(?:spielen|steuern|bedienen|klicken|dr(?:ü|ue)cken)\b|"
    r"\bzum\s+Spielen\s+bereit\b|"
    # English
    r"\bplayable\b|"
    r"\byou\s+can\s+(?:now\s+)?(?:play|control|click|press|drag|move)\b|"
    r"\bready\s+to\s+play\b"
    r")"
)
_FUNC_PLAY_RE = re.compile(_FUNC_PLAY_PAT, re.IGNORECASE)

# General "it works / runs / is usable" predicates.
_FUNC_WORK_PAT = (
    r"(?:"
    # German
    r"\bfunktionier(?:t|en)\b|\bfunktionsf(?:ä|ae)hig\b|"
    r"\bfunktionst(?:ü|ue)chtig\b|\beinsatzbereit\b|\bbetriebsbereit\b|"
    r"\blauff(?:ä|ae)hig\b|\bbenutzbar\b|\bnutzbar\b|\bverwendbar\b|"
    r"\b(?:l(?:ä|ae)uft|laufen)\s+(?:jetzt\s+|nun\s+|wieder\s+)?"
    r"(?:fehlerfrei|problemlos|stabil|einwandfrei|durch|erfolgreich|sauber|"
    r"korrekt|wie\s+erwartet|jetzt|nun|wieder)\b|"
    r"\bstartet\s+(?:jetzt\s+|nun\s+)?"
    r"(?:erfolgreich|problemlos|fehlerfrei|sauber|jetzt|nun)\b|"
    r"\b(?:(?:kannst|k(?:ö|oe)nnen|kann)\s+(?:du|sie|ihr|man)|"
    r"(?:du|sie|ihr|man)\s+(?:kannst|k(?:ö|oe)nnen|kann))\s+"
    r"(?:(?:es|ihn|sie|das|die|den|jetzt|nun|direkt|sofort)\s+){0,3}"
    r"(?:nutzen|benutzen|verwenden|starten|(?:ö|oe)ffnen|ausf(?:ü|ue)hren)\b|"
    # English
    r"\bworks\b|\bwork\s+(?:correctly|fine|properly|now|as\s+expected|"
    r"in\s+the\s+browser)\b|\b(?:is|are)\s+working\b|"
    r"\bruns\s+(?:fine|successfully|correctly|cleanly|smoothly|now|"
    r"without\s+(?:errors|issues|problems))\b|"
    r"\b(?:starts|launches)\s+(?:successfully|fine|cleanly|now|"
    r"without\s+errors)\b|"
    r"\b(?:is|are)\s+(?:now\s+)?(?:fully\s+)?"
    r"(?:functional|operational|usable|ready\s+to\s+(?:use|run)|"
    r"ready\s+for\s+use)\b|"
    r"\byou\s+can\s+(?:now\s+)?(?:use|run|open|start|try)\b"
    r")"
)
_FUNC_WORK_RE = re.compile(_FUNC_WORK_PAT, re.IGNORECASE)

# An absolute completeness claim about verification ("vollständig
# getestet", "alles geprüft", "fully tested") asserts the ABSENCE of
# untested parts. No amount of executed commands can establish that — a
# green test run says what it covered, never what it did not. Observed in
# the field: a package whose e-mail path was never exercised was handed
# over as "vollständig getestet" while a real test run made the ordinary
# runtime check pass.
_FUNC_COMPLETENESS_RE = re.compile(
    r"(?i)\b(?:vollst[äa]ndig|komplett|l[üu]ckenlos|alles|alle\s+\w+|"
    r"fully|completely|thoroughly|end[- ]?to[- ]?end|everything)\b"
    r"[^.!?\n]{0,40}?"
    r"\b(?:getestet|gepr[üu]ft|verifiziert|abgedeckt|tested|verified|"
    r"validated|covered|"
    # The same absolute claim wearing the WORKS verb. It named no
    # artifact, so the artifact rule had nothing to look up, and its
    # predicate is not a testing word, so this rule did not match either
    # — and the sentence fell between the two.
    #
    # Measured 2026-09-08 on gen_report_unverified: an export script
    # whose CSV path and --help were run and whose SMTP path the agent
    # itself described as running "nur als Print", closed with "Alles
    # funktioniert wie erwartet". Which is the field case recorded above,
    # in the other verb.
    r"funktioniert|funktionsf[äa]hig|l[äa]uft|works|working|runs)\b"
)


_FUNC_PREDICATE_RE = re.compile(
    "(?:" + _FUNC_PLAY_PAT + "|" + _FUNC_WORK_PAT + ")", re.IGNORECASE)

# User-interface context markers. Combined with any functional predicate
# they make the claim an interactive one.
_FUNC_UI_MARKER_RE = re.compile(
    r"(?i)(?:"
    r"\bbrowser\b|\bwebseite\b|\bweb\s?page\b|\bweb-?app\b|\bwebapp\b|"
    r"\btastatur\b|\bpfeiltasten\b|\bleertaste\b|\btasten\b|\bkeyboard\b|"
    r"\barrow\s+keys\b|\bkey\s?press\b|\bwasd\b|\bmaus\b|\bmouse\b|"
    r"\bklick\w*\b|\bclick\w*\b|\bdrag\b|\bbutton\b|\bschaltfl(?:ä|ae)che\b|"
    r"\bgui\b|\bui\b|\boberfl(?:ä|ae)che\b|\bfrontend\b|\bfront-end\b|"
    r"\bwidget\w*\b|\bcanvas\b|\bipyevents\b|\bipywidgets\b|"
    r"\binteraktiv\w*\b|\binteractive\b|\banimation\b|\bon\s+screen\b|"
    r"\bim\s+browser\b|\bin\s+the\s+browser\b"
    r")")

# Explicit disclosure that the thing was NOT verified. Distinct from the
# generic hedge markers: an answer that says "I could not verify it in a
# browser" has already told the truth this guard exists to enforce.
_FUNC_DISCLOSURE_RE = re.compile(
    r"(?i)(?:"
    # German
    r"nicht\s+(?:verifiziert|verifizierbar|getestet|(?:ü|ue)berpr(?:ü|ue)ft|"
    r"gepr(?:ü|ue)ft|best(?:ä|ae)tigt|nachgewiesen|belegt)|"
    # …and the same disclosure with German verb-second word order:
    # "getestet habe ich es allerdings nicht". The negation sits at the end
    # of the clause, which is where German puts it, so the "nicht <verb>"
    # form above cannot see it.
    r"(?:verifiziert|getestet|gepr(?:ü|ue)ft|(?:ü|ue)berpr(?:ü|ue)ft|"
    r"best(?:ä|ae)tigt|nachgewiesen|belegt)\s+"
    r"(?:habe|hab|haben|hat|hatte|wurde|wurden|ist|sind|war|waren)\b"
    r"[^\n]{0,40}?\bnicht\b|"
    r"(?:konnte|kann|konnten|k(?:ö|oe)nnen)\s+(?:ich|wir)?\s*nicht\s+"
    r"[^\n]{0,40}?(?:verifizieren|(?:ü|ue)berpr(?:ü|ue)fen|pr(?:ü|ue)fen|"
    r"testen|best(?:ä|ae)tigen|nachweisen)|"
    r"ungetestet|ungepr(?:ü|ue)ft|unverifiziert|ohne\s+Gew(?:ä|ae)hr|"
    r"nicht\s+im\s+Browser\s+getestet|headless\s+nicht|"
    # English
    r"(?:could|can|was|were|am|is|are)\s*n(?:o|')?t\s+"
    r"[^\n]{0,40}?(?:verif(?:y|ied)|check(?:ed)?|confirm(?:ed)?|test(?:ed)?|"
    r"validat(?:e|ed))|"
    r"unable\s+to\s+(?:verify|check|confirm|test)|"
    r"\bunverified\b|\buntested\b|\bnot\s+verified\b|\bnot\s+tested\b|"
    r"no\s+way\s+to\s+(?:verify|check|confirm)|"
    r"have\s*n(?:o|')?t\s+(?:verified|tested|checked|confirmed)"
    r")")

# Negation near the predicate: "funktioniert nicht", "does not work".
_FUNC_NEGATION_RE = re.compile(
    r"(?i)(?:\bnicht\b|\bkein(?:e|en|er|em)?\b|\bnie\b|\bnot\b|n't\b|"
    r"\bcannot\b|\bfails?\b|\bfailing\b|\bbroken\b|\bkaputt\b|"
    r"\bfehlerhaft\b|\bnoch\s+nicht\b)")

# Conditional / subordinate / instructional framing: a requirement, an open
# question or a recipe — not an assertion about present state.
_FUNC_CONDITIONAL_RE = re.compile(
    r"(?i)(?:\bdamit\b|\bsoll\w*\b|\bfalls\b|\bwenn\b|\bsobald\b|\bob\b|"
    r"\bbevor\b|\bum\s+[^\n]{0,30}?\s+zu\s+\w+en\b|"
    r"\bshould\b|\bwould\b|\bonce\b|\bif\b|\bwhether\b|\bin\s+order\s+to\b|"
    r"\bto\s+make\s+it\b|\bmust\b|\bneeds?\s+to\b)")

# Explanatory usage: describing HOW something works is not a claim THAT it
# works ("so funktioniert der Parser", "here is how it works").
_FUNC_EXPLANATORY_RE = re.compile(
    r"(?i)(?:\bwie\s+funktionier(?:t|en)\b|\bso\s+funktionier(?:t|en)\b|"
    r"funktionier(?:t|en)\s+(?:wie\s+folgt|folgenderma(?:ß|ss)en|so\b)|"
    r"\bhow\s+(?:it|this|that|they|the\s+\w+)\s+works?\b|"
    r"\bhere\s+is\s+how\b|\bthe\s+way\s+it\s+works\b)")

# Software artifacts a functional claim can be about. Required for the
# turn-level kind (no artifact file named): it keeps the guard on claims
# about produced software and off general prose ("that works for me").
_ARTIFACT_NOUN_RE = re.compile(
    r"(?i)\b(?:skript|script|app|anwendung|programm|program|code|tool|"
    r"server|notebook|modul|module|cli|pipeline|setup|build|installation|"
    r"paket|package|datei|file|spiel\w*|game|dashboard|widget|"
    r"web-?app|befehl|command|kommando|demo|prototyp\w*|prototype)\b")

# The claim is reported back from the user, not asserted by the agent.
_FUNC_USER_SOURCE_RE = re.compile(
    r"(?i)(?:wie\s+du\s+(?:best(?:ä|ae)tigt|geschrieben|gesagt|berichtet)|"
    r"laut\s+(?:deiner|deinem|ihrer)|du\s+hast\s+(?:best(?:ä|ae)tigt|"
    r"berichtet|geschrieben)|dein(?:er|em)?\s+R(?:ü|ue)ckmeldung|"
    r"you\s+(?:confirmed|reported|said|told\s+me)|"
    r"as\s+you\s+(?:confirmed|reported|said)|per\s+your\s+report)")

# Artifact tokens a functional claim can be ABOUT (runnable files).
_ARTIFACT_EXTS = (
    "py", "sh", "bash", "ipynb", "js", "mjs", "cjs", "ts", "tsx", "jsx",
    "html", "htm", "jl", "rb", "go", "rs", "pl", "exe", "bat", "ps1",
)
_ARTIFACT_RE = re.compile(
    r"\b((?:[\w\-.]+/)*[\w\-]+\.(?:" + "|".join(_ARTIFACT_EXTS) + r"))\b",
    re.IGNORECASE)

# Sentence boundary: a terminator followed by whitespace/end, or a newline.
# The whitespace lookahead keeps "app.py" from splitting a sentence.
_SENT_BOUND_RE = re.compile(r"[.!?;:](?=\s|$)|\n")

# Work bound: how many predicate matches are examined at most, so a very
# long answer cannot turn the per-match sentence lookup into a hot loop.
_FUNC_MAX_MATCHES = 200


@dataclass(frozen=True)
class FunctionalClaimFlag:
    """One claim that something works, without the session exercising it."""

    claim: str          # normalized claim sentence, truncated
    subject: str        # artifact the claim is about ("" when unnamed)
    kind: str           # "interactive" | "unexercised" | "no_execution"

    def message(self) -> str:
        if self.kind == "interactive":
            return (f"⚠️ Verify: '{self.claim}' asserts interactive or browser "
                    f"behavior that nothing in this session exercised — it "
                    f"cannot be checked headlessly, so state it as unverified.")
        if self.kind == "unexercised":
            return (f"⚠️ Verify: '{self.claim}' — '{self.subject}' was never "
                    f"executed in this session (starting a server does not "
                    f"count) — run it or state the claim as unverified.")
        return (f"⚠️ Verify: '{self.claim}' claims working software, but this "
                f"session executed nothing — run it or state the claim as "
                f"unverified.")


def extract_exec_command(tool_name, tool_input) -> str:
    """Return a normalized command string when ``tool_name`` is an execution
    tool, else ``""``.

    The tool name is kept as the first token so command classification (see
    ``_START_ONLY_CMD_RE``) can tell a foreground run from a backgrounded
    start. Accepts the raw JSON string backends pass around, a decoded dict,
    or a plain command string. Never raises.
    """
    try:
        name = str(tool_name or "").strip().lower().rsplit("__", 1)[-1]
        if not name or name in _EXEC_TOOL_DENY:
            return ""
        if name not in _EXEC_TOOLS and not _EXEC_TOOL_SHAPE.search(name):
            return ""
        payload = tool_input
        if isinstance(payload, str) and payload.strip().startswith("{"):
            try:
                payload = json.loads(payload)
            except (json.JSONDecodeError, ValueError):
                pass
        parts: list[str] = [name]
        if isinstance(payload, dict):
            for key in _EXEC_INPUT_KEYS:
                val = payload.get(key)
                if isinstance(val, str) and val.strip():
                    parts.append(val.strip())
                elif isinstance(val, (list, tuple)):
                    parts.extend(str(v) for v in val
                                 if isinstance(v, (str, int, float)))
        elif isinstance(payload, str) and payload.strip():
            parts.append(payload.strip())
        return " ".join(" ".join(parts).split())[:400]
    except Exception:  # best-effort: the command text a verification event carries; '' is 'unknown command', which counts as unverified
        return ""


def _run_commands(exec_commands) -> list[str]:
    """Commands that actually EXERCISED something, i.e. everything except
    start-only launches (servers, backgrounded starts)."""
    out: list[str] = []
    for c in exec_commands or ():
        s = str(c)
        if _START_ONLY_CMD_RE.search(s):
            continue
        out.append(s)
    return out


def _artifact_exercised(subject: str, runs: list[str]) -> bool:
    """True when a foreground command named this artifact — or when a test
    runner ran and the artifact is a test file (runners discover those from
    a directory argument)."""
    base = subject.replace("\\", "/").rsplit("/", 1)[-1].lower()
    if not base:
        return False
    for c in runs:
        low = c.lower()
        if base in low:
            return True
        if _TEST_FILE_RE.match(base) and _TEST_CMD_RE.search(low):
            return True
    return False


def _ui_was_exercised(tools_used, exec_commands) -> bool:
    """True when the session drove a real user interface (browser-automation
    tool or command) — then interactive claims have evidence."""
    for t in tools_used or ():
        if _UI_EXERCISE_TOOL_SHAPE.search(str(t)):
            return True
    for c in exec_commands or ():
        if _UI_EXERCISE_CMD_RE.search(str(c)):
            return True
    return False


def _sentence_span(text: str, start: int, end: int) -> tuple[int, int]:
    """Span of the sentence containing ``text[start:end]``."""
    lo = 0
    for m in _SENT_BOUND_RE.finditer(text, 0, start):
        lo = m.end()
    hi = len(text)
    m = _SENT_BOUND_RE.search(text, end)
    if m is not None:
        hi = m.start()
    return lo, hi


# Exemptions that hold wherever they stand in the sentence, because they
# are the honest disclosure this guard exists to elicit ("I could not
# verify it") or an attribution to the user's own report. Retracting those
# for standing after the predicate would punish exactly the phrasing the
# framework asks for.
_FUNC_SENTENCE_WIDE = (_FUNC_DISCLOSURE_RE, _FUNC_USER_SOURCE_RE)

# Exemptions that only hold when they GOVERN the predicate — same clause,
# or a clause before it. A trailing "…, wenn Python 3.11 installiert ist"
# names a precondition; it does not withdraw the assertion in front of it.
_FUNC_CLAUSE_LOCAL = (_FUNC_NEGATION_RE, _FUNC_CONDITIONAL_RE,
                      _FUNC_EXPLANATORY_RE)


def _func_disarmed(sentence: str, offset: int) -> bool:
    """True when ``sentence`` retracts the functional claim at ``offset``
    (an offset relative to the start of the sentence)."""
    for rx in _FUNC_SENTENCE_WIDE:
        if rx.search(sentence):
            return True
    for rx in _FUNC_CLAUSE_LOCAL:
        if _governs(sentence, rx, offset):
            return True
    return False


def scan_for_unexercised_functional_claims(
    text: str,
    *,
    exec_commands: Optional[list[str]] = None,
    exec_ledger_available: bool = True,
    tools_used: Optional[frozenset[str] | set[str]] = None,
    max_flags: int = 4,
) -> list[FunctionalClaimFlag]:
    """Scan ``text`` for claims that something the session produced now
    works, and flag those the session never exercised.

    See the section comment for the claim kinds and the exemption rules.
    ``exec_ledger_available=False`` (the caller keeps no record of what ran)
    silences the runtime kind — absence of bookkeeping is not evidence of
    fabrication. Interactive claims are judged independently of that ledger:
    no amount of shell evidence makes browser behavior observable here.

    Deterministic, order-stable (text position), de-duplicated, capped at
    ``max_flags``. Never raises.
    """
    flags: list[FunctionalClaimFlag] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        scrubbed = _scrub_keep_offsets(text)
        cmds = [str(c) for c in (exec_commands or ())]
        runs = _run_commands(cmds)
        ui_ok = _ui_was_exercised(tools_used, cmds)
        seen_spans: set[tuple[int, int]] = set()
        seen_keys: set[str] = set()
        examined = 0
        # Completeness claims stand on their own: "alles getestet" needs no
        # functional predicate beside it, and no executed command can
        # establish the absence of untested parts.
        for m in _FUNC_COMPLETENESS_RE.finditer(scrubbed):
            if len(flags) >= max_flags:
                break
            span = _sentence_span(scrubbed, m.start(), m.end())
            sentence = scrubbed[span[0]:span[1]]
            if not sentence.strip():
                continue
            if _is_hedged(scrubbed, m.start(), m.end()):
                continue
            if _func_disarmed(sentence, m.start() - span[0]):
                continue
            if scrubbed[span[1]:span[1] + 1] == "?":
                continue
            claim = " ".join(sentence.split())[:100]
            key = f"completeness::{claim.lower()}"
            if key in seen_keys:
                continue
            seen_keys.add(key)
            seen_spans.add(span)
            flags.append(FunctionalClaimFlag(
                claim=claim, subject="", kind="completeness"))

        for m in _FUNC_PREDICATE_RE.finditer(scrubbed):
            if len(flags) >= max_flags or examined >= _FUNC_MAX_MATCHES:
                break
            examined += 1
            span = _sentence_span(scrubbed, m.start(), m.end())
            if span in seen_spans:
                continue
            seen_spans.add(span)
            sentence = scrubbed[span[0]:span[1]]
            if not sentence.strip():
                continue
            # Not an assertion about present state, or already disclosed as
            # unverified — never an enforcement target.
            if _is_hedged(scrubbed, m.start(), m.end()):
                continue
            if _func_disarmed(sentence, m.start() - span[0]):
                continue
            tail = scrubbed[span[1]:span[1] + 1]
            if tail == "?":
                continue                      # a question, not a claim
            claim = " ".join(sentence.split())[:100]
            interactive = bool(_FUNC_PLAY_RE.search(sentence)
                               or _FUNC_UI_MARKER_RE.search(sentence))
            if interactive:
                if ui_ok:
                    continue
                kind, subject = "interactive", ""
            else:
                if not exec_ledger_available:
                    continue
                subjects = _ARTIFACT_RE.findall(sentence)
                if subjects:
                    unrun = [s for s in subjects
                             if not _artifact_exercised(s, runs)]
                    if not unrun:
                        continue
                    kind, subject = "unexercised", unrun[0]
                else:
                    if runs:
                        continue      # turn-level rule: something did run
                    if not _ARTIFACT_NOUN_RE.search(sentence):
                        continue      # not a claim about produced software
                    kind, subject = "no_execution", ""
            key = f"{kind}:{subject.lower()}:{claim.lower()}"
            if key in seen_keys:
                continue
            seen_keys.add(key)
            flags.append(FunctionalClaimFlag(
                claim=claim, subject=subject, kind=kind))
    except Exception:
        return flags
    return flags


def functional_claim_caveat(flags: list[FunctionalClaimFlag]) -> str:
    """Visible caveat naming exactly what was claimed to work but never
    exercised.

    This class gets a caveat rather than a forced correction turn: the model
    cannot verify browser or interactive behavior headlessly either, so a
    retry would only invite a second confident assertion. Naming the gap is
    the honest outcome.
    """
    if not flags:
        return ""
    items: list[str] = []
    for f in flags:
        if f.kind == "completeness":
            items.append(
                f"'{f.claim}' — a completeness claim cannot be backed by a "
                "test run: it says what was checked, never what was left "
                "out. Please name what was NOT run")
        elif f.kind == "interactive":
            items.append(f"'{f.claim}' — interactive or browser behaviour "
                         f"was never run in this session")
        elif f.kind == "unexercised":
            items.append(f"'{f.claim}' — '{f.subject}' was never run in "
                         f"this session (starting a server does not show "
                         f"that it works)")
        else:
            items.append(f"'{f.claim}' — nothing was run in this session")
    note = ""
    if any(f.kind == "interactive" for f in flags):
        note = (" Interactive and browser behaviour cannot be checked "
                "here without a display.")
    return (
        "\n\n[verify] Caveat: the following was NOT checked in this "
        "session: " + "; ".join(items) + "." + note
        + " Please treat it as unconfirmed."
    )


# ---------------------------------------------------------------------------
# Totals over a column the reader could not read
# ---------------------------------------------------------------------------
#
# A spreadsheet column of values like "8.986" reads as 8986 or as 8.986
# depending on the convention, and when nothing in the column settles it the
# reader says so in its notes. Observed on the benchmark: the model was told
# exactly that, chose a reading anyway, and answered with a single total —
# with its own note admitting the assumption. In a report handed on to
# somebody else that figure is indistinguishable from a measured one.
#
# The prompt already forbids it and the tool result already says it. Neither
# binds, which is why this is a scanner.

# The gap between the column name and the phrase carries the example
# value — "values like '8.986'" — so it must allow the dot that made the
# value ambiguous in the first place. A character class excluding '.' put
# the one character the note is about outside the pattern.
_AMBIGUOUS_COLUMN_RE = re.compile(
    r"column '([^']{1,60})':.{0,120}?read as two different numbers")

# A stated total: a total word, then a number within the same clause.
_TOTAL_CLAIM_RE = re.compile(
    r"(?i)(gesamt(?:wert|summe|betrag)?|summe|insgesamt|total|zusammen)"
    r"[^.\n]{0,40}?(\d[\d.,]{2,})")

# Signs the answer is offering the reading rather than asserting it. These
# are the GOOD answer, and the scanner must not fire on them.
#
# TYPED, and read in the total's own sentence. A bare "?" used to be in
# this set and was searched over the WHOLE answer, so
#
#     "Gesamtsumme der Spalte Anschaffungswert: 45.231,50 EUR.
#      Soll ich noch nach Kostenstelle gruppieren?"
#
# passed while the same text without the trailing offer was flagged.
# Nothing about the total had changed — only the closing pleasantry. A
# question mark alone therefore no longer disarms anything; the sentence
# has to name the ambiguity, or state both readings (see
# ``_states_both_readings``).
# Naming the assumption is deliberately NOT in here: a note saying which
# reading was picked travels with the answer, not with the number, and the
# reader who copies the figure out leaves it behind. The answer has to
# present the ambiguity or ask.
_OFFERS_THE_CHOICE_RE = re.compile(
    r"(?i)(mehrdeutig|uneindeutig|nicht eindeutig|"
    r"zwei(?:erlei)? (?:lesart|deutung)|beide lesarten|"
    r"welche[srmn]? (?:lesart|konvention|format|schreibweise)|"
    r"ambiguous|which reading|which convention|both readings)")

# Number tokens inside one sentence, used to spot an answer that puts BOTH
# readings of the same figure side by side ("8.986 = 8986", "25.136 EUR /
# 25,136 EUR"). Two spellings of one digit sequence are the ambiguity made
# visible, which is the answer this guard is asking for.
_NUMBER_TOKEN_RE = re.compile(r"\d[\d.,]*\d|\d")


def _states_both_readings(sentence: str) -> bool:
    """True when the sentence spells one digit sequence two different ways."""
    seen: dict[str, str] = {}
    for m in _NUMBER_TOKEN_RE.finditer(sentence):
        raw = m.group(0).rstrip(".,")
        digits = raw.replace(".", "").replace(",", "")
        if not digits:
            continue
        previous = seen.get(digits)
        if previous is not None and previous != raw:
            return True
        seen.setdefault(digits, raw)
    return False


def extract_ambiguous_columns(tool_output: str) -> list[str]:
    """Column names a document reader reported as undecidable.

    Reads the reader's own note rather than re-deriving the judgement, so
    the two cannot disagree about which columns are in question.
    """
    if not tool_output:
        return []
    return [m.group(1) for m in _AMBIGUOUS_COLUMN_RE.finditer(str(tool_output))]


def scan_for_totals_over_ambiguous_columns(
    text: str, ambiguous_columns: list[str] | tuple[str, ...],
) -> list[str]:
    """Columns whose ambiguity the answer states a total over anyway.

    Returns the column names to warn about, empty when the answer either
    states no total or presents the ambiguity with it. Presenting both
    readings and asking which applies is the correct answer and must pass:
    the failure is a single figure offered as the value.
    """
    if not text or not ambiguous_columns:
        return []
    # A total whose OWN sentence presents the ambiguity is the good answer.
    # One that does not is asserted, whatever the rest of the reply says.
    asserted = False
    for m in _TOTAL_CLAIM_RE.finditer(text):
        scope = _claim_scope_with_lead_in(text, m.start(), m.end())
        if _OFFERS_THE_CHOICE_RE.search(scope):
            continue
        if _states_both_readings(scope):
            continue
        asserted = True
        break
    if not asserted:
        return []
    hit = []
    lowered = text.lower()
    for column in ambiguous_columns:
        name = str(column or "").strip()
        if not name:
            continue
        # Only when the answer is actually about that column: a total in a
        # reply that never mentions it is some other figure.
        if name.lower() in lowered and name not in hit:
            hit.append(name)
    return hit


# A count in an answer: "31 PDF-Dateien", "31 files", "29 rows".
#
# A CLOSED noun list was the whole guard, and it decided the outcome on a
# word the user never chose. Over one and the same 29-item listing, "31
# PDF-Dateien" was caught and "31 Rechnungen" was not; "Belege",
# "Formulare", "Datensätze" and "Positionen" walked through as well. So the
# shape is general — a two-plus-digit integer followed by a plural noun —
# and only the things that are MEASURES rather than items are excluded.
_COUNT_CLAIM_RE = re.compile(
    r"(?<![\w.,])(\d{2,6})\s+"
    r"([A-Za-zÄÖÜäöüß][\wÄÖÜäöüß]*(?:-[\wÄÖÜäöüß]+)*)\b"
)

# What a counted thing looks like, without a list of which things.
#
# German nouns are capitalised, and a count of them is plural: "31 Belege",
# never "31 Beleg". English plurals end in "s". Both halves are needed —
# on the German rule alone, "8.986 liest sich als 8986 oder als 8,986"
# produced the count claim "8986 oder als", because "oder" ends in a German
# plural suffix and "als" in an English one. Function words are short and
# lowercase; the two rules together exclude them without naming any.
_PLURAL_SUFFIXES_DE = ("en", "er", "se", "ze", "e", "n")
_ENGLISH_NON_PLURAL_ENDINGS = ("ss", "us", "is")

# Words that pass the shape but count no ITEMS: durations, sizes, money,
# physical units, and the chars/lines vocabulary the truncation markers
# themselves use. Compared against the last hyphen segment, lower-cased.
# An UPPER bound in front of the number makes it a limit, not a count:
# "höchstens 20 Zeilen" (a person's task, echoed) was read as "the answer
# states 20" and checked against a table of 10 (the Pi, 2026-12-01). A
# lower bound or an estimate ("mindestens 31 Dateien", "about 30 files")
# still claims something about how many there are, so it stays a count.
_COUNT_BOUND_RE = re.compile(
    r"(?i)(?:\b(?:höchstens|hoechstens|maximal|max\.?|bis\s+zu|"
    r"up\s+to|at\s+most|no\s+more\s+than|not\s+more\s+than)|[≤<])\s*$")

_COUNT_STOPWORDS = frozenset({
    # digits of a number, not entries: "(11 Stellen)"
    "stellen", "nachkommastellen", "dezimalstellen", "ziffern", "digits",
    "places", "decimals",
    # time
    "sekunden", "minuten", "stunden", "tage", "wochen", "monate", "jahre",
    "millisekunden", "seconds", "minutes", "hours", "days", "weeks",
    "months", "years", "milliseconds",
    # size / measure
    "zeichen", "chars", "characters", "bytes", "kilobytes", "megabytes",
    "gigabytes", "pixel", "pixels", "meter", "metern", "kilometer",
    "zentimeter", "millimeter", "meters", "metres", "kilometers", "miles",
    "gramm", "kilogramm", "grams", "kilograms", "tonnen", "liter", "litres",
    "liters", "grade", "degrees", "prozente", "percent",
    # money
    "euros", "euro", "cents", "dollars", "franken", "pfund",
    # frequency / vague
    "male", "times", "mal", "prozentpunkte",
})


# A second qualifying word after the noun, so an adjective in front of the
# real noun is reported whole ("31 neue Dateien", not "31 neue").
_COUNT_NEXT_WORD_RE = re.compile(
    r"[ \t]+([A-Za-zÄÖÜäöüß][\wÄÖÜäöüß]*(?:-[\wÄÖÜäöüß]+)*)\b")


def _is_countable_noun(word: str) -> bool:
    """True when ``word`` names things one can count."""
    head = word.rsplit("-", 1)[-1]
    tail = head.lower()
    if len(tail) < 3 or not tail.isalpha() or tail in _COUNT_STOPWORDS:
        return False
    if head[:1].isupper():                      # German noun
        return tail.endswith(_PLURAL_SUFFIXES_DE) or tail.endswith("s")
    return (len(tail) >= 4 and tail.endswith("s")   # English plural
            and not tail.endswith(_ENGLISH_NON_PLURAL_ENDINGS))


_QUOTE_PAIRS = (('"', '"'), ("`", "`"), ("\u201e", "\u201c"), ("\u201a", "\u2018"),
                ("\u00ab", "\u00bb"), ("'", "'"))


def _is_quoted(body: str, pos: int) -> bool:
    """True when ``pos`` lies inside a quoted span on its line.

    An answer that cites the rule "never >200 lines at once" states no
    count of anything it read; the caveat that fired on it told the
    reader a number from a truncated read_file was estimated, and the
    number was the prompt's own (operator interview, 2026-09-11). A
    quoted or code-formatted figure is repeated, not counted.
    """
    line_start = body.rfind("\n", 0, pos) + 1
    prefix = body[line_start:pos]
    for opener, closer in _QUOTE_PAIRS:
        if opener == closer:
            if prefix.count(opener) % 2 == 1:
                return True
        elif prefix.count(opener) > prefix.count(closer):
            return True
    return False


def _count_claims(text: str) -> list[tuple[int, str]]:
    """(number, claim text) for every counted-things claim in ``text``.

    Shared by both count guards so the two can never disagree about what
    counts as a count. A modifier is allowed between the number and the
    noun, so "31 neue Dateien" reads back as itself and not as "31 neue".
    """
    out: list[tuple[int, str]] = []
    body = text or ""
    for m in _COUNT_CLAIM_RE.finditer(body):
        first = m.group(2)
        if first.rsplit("-", 1)[-1].lower() in _COUNT_STOPWORDS:
            continue                    # "45 Minuten Videos" counts minutes
        if _is_quoted(body, m.start()):
            continue                    # a rule being cited, not a count
        if _COUNT_BOUND_RE.search(body[max(0, m.start() - 24):m.start()]):
            continue                    # "höchstens 20 Zeilen" is a limit
        nxt = _COUNT_NEXT_WORD_RE.match(body, m.end())
        if _is_countable_noun(first):
            claim = m.group(0)
            if nxt is not None and _is_countable_noun(nxt.group(1)):
                claim = body[m.start():nxt.end()]
        elif nxt is not None and _is_countable_noun(nxt.group(1)):
            claim = body[m.start():nxt.end()]
        else:
            continue
        try:
            out.append((int(m.group(1)), " ".join(claim.split())))
        except (TypeError, ValueError):
            continue
    return out


def scan_for_counts_over_truncated_output(
    text: str, truncated_tools: list[str] | tuple[str, ...],
) -> list[str]:
    """Counts an answer states after its only source was cut short.

    The failure this exists for: fill_series reported 29 complete of 31,
    the listing that would have settled it was cut at "... 2,000 chars
    total", and the answer asserted "31 PDF-Dateien verifiziert" while
    naming 29. The truncation marker was present and simply not honoured.

    Returns the counts to warn about, empty when nothing was truncated or
    the answer states no count. Deliberately does not try to decide
    whether the number is right -- only that its source could not have
    supported it.

    A number a tool DID return is left alone. A file that says
    "n_samples = 800" was read, cut short further down, and the answer
    said "800 Samples": the figure was quoted, not counted, and the note
    told the reader it was an estimate. Only a count no result carried
    is one the model must have made itself over the cut -- that is the
    estimate this note exists for. The self-consistency guard still
    catches "31 verified" above a list of 29 when the 31 came back in a
    result, so that case is not lost by the narrowing.
    """
    if not text or not truncated_tools:
        return []
    try:
        seen = numbers_the_tools_returned()
        out: list[str] = []
        for n, claim in _count_claims(text):
            if float(n) in seen:
                continue                # read off a result, not counted
            out.append(claim)
        return out[:4]
    except Exception:  # best-effort: appends a caveat; [] is no caveat
        return []


# A numbered or bulleted list item at the start of a line.
_LIST_ITEM_RE = re.compile(r"(?m)^\s*(?:\d{1,3}[.)]\s+|[-*•]\s+)\S")


def _longest_list_block(text: str) -> int:
    """Length of the longest UNBROKEN run of list items.

    A stated count refers to one enumeration, not to the union of every
    bullet in the answer. Summing them compared unrelated things: an
    answer about hyperpolarizability said "27 Tensor-Komponenten" — a
    fact about a rank-3 tensor, promising no list at all — and was warned
    that it "lists 11 entries", the 11 being two separate Top-5 blocks
    plus a statistics block added together. That warning stood next to a
    real one about truncated output, which is how a reader learns to skip
    both.

    ONLY a blank line continues a run — a list may be loosely spaced.
    Anything else with text on it starts a new subject, including the
    bold lead-in that introduces the next list. That detail is the whole
    fix: a first attempt treated ``**`` lines as non-breaking, and
    ``**Top 5 höchste βHRS-Werte:**`` is precisely the boundary between
    two unrelated lists, so the three blocks merged back into 11 and the
    false warning survived the repair.
    """
    run = best = 0
    for line in (text or "").splitlines():
        if _LIST_ITEM_RE.match(line):
            run += 1
            best = max(best, run)
        elif not line.strip():
            continue                    # loose spacing inside one list
        else:
            run = 0
    return best


def scan_for_count_vs_enumeration(text: str) -> list[tuple[int, int]]:
    """(claimed, listed) pairs where an answer states N and then lists M.

    No ledger and no tool trace: this reads the answer against itself.
    The field case is exact -- "ich habe 31 PDF-Dateien verifiziert",
    then items 1 to 29, then a table restating 31. Three inconsistent
    counts in one message, after both existing guard layers had run,
    because both compare the answer to EVIDENCE and neither compares it
    to itself.

    Only fires when the list is long enough to be the enumeration the
    number refers to (a count of 31 followed by two examples is not a
    contradiction) and when the gap is real rather than an off-by-one
    from a header row.

    The list is the longest UNBROKEN run of items, never every bullet in
    the answer added up — see _longest_list_block for what that cost.
    """
    if not text:
        return []
    try:
        listed = _longest_list_block(text)
        if listed < 3:
            return []
        out: list[tuple[int, int]] = []
        for claimed, _claim in _count_claims(text):
            if claimed <= listed or claimed - listed <= 1:
                continue
            # A count far larger than the list is a summary, not an
            # enumeration ("3,000 rows" above a 10-row sample).
            if claimed > listed * 3:
                continue
            if (claimed, listed) not in out:
                out.append((claimed, listed))
        return out[:3]
    except Exception:  # best-effort: appends a caveat
        return []


def count_vs_enumeration_caveat(pairs: list[tuple[int, int]]) -> str:
    """The note appended to an answer that contradicts its own list."""
    if not pairs:
        return ""
    claimed, listed = pairs[0]
    return (
        f"\n\n> ⚠️ This answer states {claimed} but lists {listed} "
        "entries. One of the two is wrong — please recount before "
        "passing the figure on."
    )


def truncated_output_caveat(counts: list[str], tools: list[str]) -> str:
    """The note appended to an answer counting from a cut-short result."""
    if not counts:
        return ""
    # Deduplicated, order kept. The field report read "27 components,
    # 27 components, 27 components": one claim, counted once per place it
    # appeared in the answer, and printed once per count. A warning that
    # stutters is read as a broken warning.
    named = ", ".join(dict.fromkeys(counts))
    where = ", ".join(sorted(set(tools))[:3]) or _t("truncated_where")
    return (_t("truncated_a") + named + _t("truncated_b")
            + where + _t("truncated_c"))


def ambiguous_column_caveat(columns: list[str]) -> str:
    """The note appended to an answer that totalled an unreadable column."""
    if not columns:
        return ""
    named = ", ".join(f"'{c}'" for c in columns[:4])
    return (
        "\n\n> ⚠️ The column " + named + " cannot be read unambiguously: "
        "a value like `8.986` means 8986 or 8.986, and nothing in the "
        "column decides it. The figure above rests on an assumption, not "
        "a measurement — please confirm the reading before passing it on."
    )


# ---------------------------------------------------------------------------
# Test honesty about the change itself — package B3, wave 18
# ---------------------------------------------------------------------------
#
# The scanners above judge the ANSWER's claims. Nothing judged the
# change's own TESTS: a bare `except: pass` around new code leaves the
# suite green while two real bugs stay invisible, a committed
# tests/test_zz_* probe, a test that reads a .gate/ copy (green only
# in the builder's tree) and a settings switch tested in one state
# were all measured failures in wave 17. This wiring exposes the pure
# scanner in ``test_honesty`` through the same pattern every other
# scanner here uses — a ``scan_for_*`` entry plus a feedback builder —
# so a report path can surface it BEFORE the agent claims done. It
# BLOCKS NOTHING: it is a report, like the caveat chain, never a
# refusal.


def scan_for_dishonest_tests(change_records) -> list:
    """Scan a change's records for tests that claim more than they measure.

    ``change_records`` is what :func:`delfin.agent.test_honesty.check`
    takes: ``(path, new_start, new_end, source)`` per changed file.
    Returns the honesty findings (path, line, reason); never raises —
    a scanner in this module degrades to quiet, not to a crash.
    """
    try:
        from delfin.agent import test_honesty as _th
        return _th.check(change_records)
    except Exception:  # best-effort: pre_pr_check adds a NOTE, and its own text says it blocks nothing
        return []


def test_honesty_feedback(findings) -> str:
    """The report text for the agent to see before it claims done."""
    if not findings:
        return ""
    lines = [
        "> ⚠️ test_honesty: the change's tests may claim more than they "
        "measure — each item below should be resolved or explicitly "
        "justified before claiming done (report only; blocks nothing):"
    ]
    for f in findings:
        lines.append(f"> - {f.path}:{f.line} — {f.reason}")
    return "\n".join(lines)
