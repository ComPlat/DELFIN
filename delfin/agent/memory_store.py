"""Persistent memory store for the DELFIN Agent.

Stores facts, preferences, and project context that persist across
agent cycles and dashboard sessions.

Files live exclusively in ``~/.delfin/`` (per-user, per-machine) and
are written with 0600 permissions — they MUST NOT be committed to
the repo.
"""

from __future__ import annotations

import json
import os
import re
import threading
import time
import unicodedata
from pathlib import Path
from . import state_file as _state_file
from .state_paths import state_root
from typing import Any

from . import german as _german
from . import safe_git

import logging

_LOG = logging.getLogger(__name__)

# One fixed placeholder for every redaction failure in the agent package:
# a failing redactor must never fall back to the unscrubbed input, but the
# reader must also see a stable, greppable marker instead of nothing.
REDACT_FAILED_PLACEHOLDER = "[redaction failed -- text withheld]"
# Set once the first redaction failure of this process has been logged;
# later failures return the placeholder without another log line.
_REDACT_LOGGED_ONCE = False

_DEFAULT_PATH = state_root() / "agent_memory.json"
_STOPWORDS = {
    "the", "and", "for", "with", "this", "that", "from", "into", "your",
    "about", "task", "user", "agent", "project", "repo", "code", "file",
}


def _normalise_text(text: str) -> str:
    return unicodedata.normalize("NFKC", text or "").casefold()


def _tokenize(text: str) -> set[str]:
    """Return deterministic Unicode-aware word tokens for recall and dedup."""
    return {
        token
        for token in re.findall(r"[^\W_]+", _normalise_text(text), re.UNICODE)
        if len(token) >= 3 and token not in _STOPWORDS
    }


def _jaccard(a: str, b: str) -> float:
    """Token-set Jaccard similarity in [0, 1]. Deterministic, model-free.

    Used to detect near-duplicate typed memories so the store can merge
    them instead of accumulating look-alikes. Two empty texts count as
    identical (1.0); one empty vs. non-empty is 0.0."""
    ta, tb = _tokenize(a), _tokenize(b)
    if not ta and not tb:
        return (
            1.0
            if _normalise_text(a).strip() == _normalise_text(b).strip()
            else 0.0
        )
    if not ta or not tb:
        return 0.0
    inter = len(ta & tb)
    union = len(ta | tb)
    return inter / union if union else 0.0


# Similarity at/above this bar => treat as the same fact and merge in place.
# Read this dynamically so long-running/local-model setups can tune the value
# without relying on the model to perform deduplication itself.
_DEFAULT_MERGE_SIMILARITY = 0.72


# Words that carry the polarity of a rule. Token SETS cannot encode negation:
# swapping "never" for "always" in a twenty-token sentence leaves ~0.9 of the
# tokens in place, which is far above the merge bar — so the store would file
# the inverse of a rule as the same rule and overwrite the original with it.
# The markers are compared as SETS, not as a single boolean, because a
# sentence can carry several ("never … without …") and losing one of them is
# already a different instruction.
#
# German stays German here on purpose: these match what the USER writes.
_POLARITY_MARKERS: tuple[str, ...] = (
    # negation — English
    "never", "not", "no", "don't", "dont", "cannot", "without",
    # negation — German
    "nie", "niemals", "nicht", "kein", "keine", "keinen", "keiner", "ohne",
    # obligation / affirmation — English
    "always", "must", "only", "every",
    # obligation / affirmation — German
    "immer", "stets", "muss", "nur", "jede", "jeden", "jedes",
)


def _polarity_signature(text: str) -> frozenset[str]:
    """The polarity-bearing words in ``text``, as a set.

    Word-boundary matched on the normalised text so ``nicht`` does not fire
    inside ``Nichtmetall`` and ``no`` does not fire inside ``node``.
    """
    normalised = _normalise_text(text)
    found = set()
    for marker in _POLARITY_MARKERS:
        if re.search(rf"(?<!\w){re.escape(marker)}(?!\w)", normalised):
            found.add(marker)
    return frozenset(found)


def _inverts_polarity(a: str, b: str) -> bool:
    """True when two texts do not carry the same polarity words.

    A merge REPLACES the stored body, so two rules that differ only in their
    polarity words are the two rules the store must never collapse into one.
    """
    return _polarity_signature(a) != _polarity_signature(b)


def _merge_similarity_threshold() -> float:
    raw = os.environ.get("DELFIN_MEMORY_MERGE_THRESHOLD", "")
    if not raw:
        return _DEFAULT_MERGE_SIMILARITY
    try:
        value = float(raw)
    except ValueError:
        return _DEFAULT_MERGE_SIMILARITY
    if 0.0 <= value <= 1.0:
        return value
    return _DEFAULT_MERGE_SIMILARITY


def _set_file_perms(path: Path) -> None:
    """Best-effort 0600 on a memory file (per-user, must not be committed)."""
    try:
        os.chmod(path, 0o600)
    except OSError:
        pass


def _atomic_write(path: Path, text: str) -> None:
    """Write ``text`` to ``path`` atomically (temp file + ``os.replace``).

    Memory files are rewritten on every recall, and a dashboard session and
    a CLI session can share one repo: a plain ``write_text`` truncates first,
    so a reader racing the writer would observe an empty or torn file."""
    import tempfile
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp, path)
        _set_file_perms(path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass


# Frontmatter fields the store owns and rewrites itself; anything else found
# in an existing file (e.g. hand-added by the user) is carried through
# rewrites unchanged via the ``extras`` mapping.
_KNOWN_FRONT_FIELDS = frozenset({
    "name", "description", "created_at", "updated_at", "use_count",
    "superseded", "type", "domain", "source", "learned_at",
})


# Who wrote the memory. A fact the user typed and a fact the model invented
# mid-turn were byte-identical on disk, which mattered because `feedback`
# and `user` entries are exempt from age pruning: an invented one was
# immortal and recalled into every later session. Recorded on the FILE, like
# the domain, so the decision does not depend on the model remembering it.
SOURCE_USER = "user"
SOURCE_AGENT = "agent"

# Model-written memories decay when they stop earning their place. Recall
# bumps updated_at, so this is disuse, not age: a memory the agent keeps
# pulling into prompts survives indefinitely.
_AGENT_MEMORY_MAX_AGE_DAYS = 90


def _head_ref(root: Path | str) -> str:
    """Where a memory is being written: ``<branch>@<commit12>``, or "".

    Input: a path inside a repository. Output: the branch name and the
    abbreviated commit of HEAD, joined by "@". A detached HEAD has no
    branch name and reads as ``detached@<commit12>``.

    Semantics: provenance of the BODY, not of the file. It is stamped when
    a body is written and re-stamped when a body is replaced, so it always
    names the state of the tree the current text was measured against. It
    is not touched by recall -- recall says a memory was useful, not that
    it was learned again.

    Why both halves. The commit alone answers whether the work reached the
    default branch, which is the question that decides whether a memory
    describes something that exists. The branch alone answers nothing
    after it is deleted. Together they separate "learned on work that
    landed" from "learned on work that was abandoned".

    Every failure -- no git, no commit, a timeout, an unreadable
    repository -- answers "", and no line is written. A memory without
    provenance is treated as one that landed, which is the existing
    behaviour for every file written before this field.

    Cost: two git calls per newly written body, none on recall.
    """
    try:
        head = safe_git.run(["rev-parse", "--short=12", "HEAD"], root,
                            timeout=5)
        if head.returncode != 0:
            return ""
        commit = (head.stdout or "").strip()
        if not commit:
            return ""
        name = safe_git.run(["rev-parse", "--abbrev-ref", "HEAD"], root,
                            timeout=5)
        branch = (name.stdout or "").strip() if name.returncode == 0 else ""
        if not branch or branch == "HEAD":
            branch = "detached"
        return f"{branch}@{commit}"
    except Exception:
        return ""


def _normalise_source(value: object) -> str:
    """Anything that is not explicitly the agent counts as the user.

    Files written before this field existed have no `source:` line; reading
    them as the user's keeps their existing protection rather than silently
    scheduling the whole legacy store for deletion.
    """
    return (SOURCE_AGENT
            if str(value or "").strip().lower() == SOURCE_AGENT
            else SOURCE_USER)


def _compose_frontmatter(
    *,
    name: str,
    description: str,
    created_at: int,
    updated_at: int,
    use_count: int,
    memory_type: str,
    body: str,
    superseded: str = "",
    domain: str = "",
    source: str = "",
    learned_at: str = "",
    extras: dict[str, str] | None = None,
) -> str:
    """Serialise a typed memory file (frontmatter + body)."""
    lines = [
        "---",
        f"name: {name}",
        f"description: {description}",
        f"created_at: {created_at}",
        f"updated_at: {updated_at}",
        f"use_count: {use_count}",
    ]
    if domain:
        lines.append(f"domain: {domain}")
    if source:
        lines.append(f"source: {_normalise_source(source)}")
    if learned_at:
        lines.append(f"learned_at: {learned_at}")
    if superseded:
        lines.append(f"superseded: {superseded}")
    for key, value in (extras or {}).items():
        if key not in _KNOWN_FRONT_FIELDS:
            lines.append(f"{key}: {value}")
    lines += ["metadata:", f"  type: {memory_type}", "---", "", body, ""]
    return "\n".join(lines)


def _empty_store() -> dict[str, Any]:
    """A fresh empty store.

    A function, not a module-level constant: ``dict(CONSTANT)`` copies
    only the outer mapping, so the ``facts`` LIST stays shared. A caller
    that appended to it then mutated the constant itself, and every
    later reader of an "empty" store saw that fact -- measured while
    building this change.
    """
    return {"facts": [], "updated_at": 0}


def _read(path: Path) -> dict[str, Any]:
    """The store, or an empty one where it is absent OR unreadable.

    Lenient on purpose: a reader asks what is remembered, and a damaged
    file means nothing is, which is a true answer to that question and
    must not raise in the middle of a turn. A WRITER may not build on
    this answer -- see ``_read_for_write``.
    """
    data = _state_file.read_json(path, default=None)
    return dict(data) if isinstance(data, dict) else _empty_store()


def _read_for_write(path: Path) -> tuple[dict[str, Any], Path | None]:
    """The store to modify, and where an unreadable one was moved to.

    Measured on 2026-11-17, before this existed: two remembered facts, a
    file truncated the way a full disk or a kill mid-write truncates it,
    ONE ``save_memory`` call -- and the file held only the new fact. The
    two were gone and there was no copy anywhere, because the writer
    built its new store from the lenient read's empty result.
    """
    data, moved = _state_file.read_json_for_write(path, default=None)
    if not isinstance(data, dict):
        data = _empty_store()
    return data, moved


def _write(path: Path, data: dict[str, Any]) -> None:
    """Replace the store atomically, 0600.

    A temporary file and a rename: the plain ``write_text`` this replaces
    truncated first, so a crash or a full disk between the truncation and
    the last byte produced exactly the damaged file above. The module's
    own ``_atomic_write`` already did this for the markdown notes; the
    JSON store was the one writer that did not.
    """
    _private_dir(path.parent)
    data["updated_at"] = time.time()
    _state_file.write_json_atomic(path, data, mode=0o600)


def load_memories(path: Path | None = None) -> list[dict[str, Any]]:
    """Return list of stored memory facts."""
    return _read(path or _DEFAULT_PATH).get("facts", [])


def _without_secrets(text):
    """Memory text with credentials redacted. Fails closed.

    If the house redactor raises, the text is withheld -- a placeholder
    goes out, never the unscrubbed input. The failure is logged once per
    process with the exception type only (never the text, which may hold
    the secret).
    """
    global _REDACT_LOGGED_ONCE
    try:
        from .output_guard import scrub_secrets
        return scrub_secrets(str(text or ""))
    except Exception as exc:  # noqa: BLE001 -- fail closed on any redactor error
        if not _REDACT_LOGGED_ONCE:
            _REDACT_LOGGED_ONCE = True
            _LOG.warning(
                "secret redaction failed, text withheld "
                "(exception type: %s)", type(exc).__name__)
        return REDACT_FAILED_PLACEHOLDER


def save_memory(
    text: str,
    source: str = "user",
    path: Path | None = None,
) -> int:
    """Append a memory fact. Returns the index of the new fact.

    A fact whose ``source`` is not the user (the distill pass writes
    "auto-distill" here when it has no repository) is refused with
    ``MemoryRefused`` when it carries an instruction channel, as in
    ``save_typed_memory``."""
    if str(source or "user").strip().lower() != "user":
        reasons = memory_instruction_refusals(text)
        if reasons:
            raise MemoryRefused(reasons)
    p = path or _DEFAULT_PATH
    data, moved = _read_for_write(p)
    facts = data.get("facts", [])
    facts.append({
        "text": _without_secrets(text).strip(),
        "source": source,
        "created_at": time.time(),
    })
    data["facts"] = facts
    _write(p, data)
    if moved is not None:
        # The new fact IS stored; what could not be carried over is
        # whatever the damaged file held. Raised after the write so the
        # caller does not repeat it, and naming the file rather than its
        # contents. A caller that cannot act on this (an agent turn
        # remembering something in passing) may ignore it; the point is
        # that the loss is never silent.
        raise MemoryStoreMovedAside(
            f"the memory store could not be read and was moved to "
            f"{moved.name}; the new fact was stored, and any fact that "
            "file held is in it and is no longer in use")
    return len(facts) - 1


def delete_memory(index: int, path: Path | None = None) -> bool:
    """Remove a memory by index. Returns True if removed.

    Raises :class:`_state_file.StateFileUnreadable` on a damaged store
    rather than quarantining it: removing one fact from a store that
    cannot be read would mean writing a store built from nothing, which
    removes every OTHER fact as well. Deleting is not the moment to
    decide a file's fate.
    """
    p = path or _DEFAULT_PATH
    data = _state_file.read_json(p, default=None, strict=True)
    if not isinstance(data, dict):
        data = _empty_store()
    facts = data.get("facts", [])
    if 0 <= index < len(facts):
        facts.pop(index)
        data["facts"] = facts
        _write(p, data)
        return True
    return False


def bm25_scores(task_text: str, texts: list[str]) -> list[float]:
    """BM25 relevance of each text against ``task_text``.

    Per-text score is the sum over the task's query tokens of
    ``log((N - df + 0.5) / (df + 0.5) + 1)`` times a length-normalised
    saturation factor (k1=1.2, b=0.75; term frequency is binary because
    docs are token SETS). Returns all zeros when the task yields no tokens
    after stopword removal. Deterministic and model-free."""
    task_tokens = _tokenize(task_text)
    if not task_tokens or not texts:
        return [0.0] * len(texts)
    import math as _math
    docs = [_tokenize(t) for t in texts]
    doc_lens = [max(1, len(d)) for d in docs]
    avgdl = sum(doc_lens) / max(1, len(doc_lens))
    N = len(docs)
    df = {tok: sum(1 for d in docs if tok in d) for tok in task_tokens}
    k1, b = 1.2, 0.75
    scores: list[float] = []
    for doc, dlen in zip(docs, doc_lens):
        score = 0.0
        for tok in task_tokens:
            df_t = df.get(tok, 0)
            if df_t == 0 or tok not in doc:
                continue
            idf = _math.log((N - df_t + 0.5) / (df_t + 0.5) + 1.0)
            norm = (k1 + 1.0) / (1.0 + k1 * (1 - b + b * dlen / avgdl))
            score += idf * norm
        scores.append(score)
    return scores


def format_memory_context(
    path: Path | None = None,
    *,
    task_text: str = "",
    max_entries: int = 4,
) -> str:
    """Format the most-relevant memories into a compact prompt block.

    Ranking is BM25-flavoured: per-fact score is the sum over the task's
    query tokens of  ``log((N - df + 0.5) / (df + 0.5))``  multiplied by
    a length-normalised term-frequency factor (k1=1.2, b=0.75 in the
    standard BM25 saturation curve). Bag-of-words is computed with the
    existing tokenizer so feedback-typed facts still slot in cleanly.

    Falls back to recency (last_n) when the task has no tokens after
    stopword removal, matching the previous behaviour.
    """
    facts = load_memories(path)
    if not facts:
        return ""

    task_tokens = _tokenize(task_text)
    if not task_tokens:
        selected: list[tuple[float, dict[str, Any]]] = [
            (float(i), fact)
            for i, fact in enumerate(facts[-max_entries:])
        ]
    else:
        scores = bm25_scores(task_text, [str(f.get("text", "")) for f in facts])
        scored: list[tuple[float, dict[str, Any]]] = [
            # Tiebreak on recency: later facts win on equal score.
            (score + 1e-6 * i, fact)
            for i, (score, fact) in enumerate(zip(scores, facts))
            if score > 0
        ]
        scored.sort(key=lambda kv: kv[0], reverse=True)
        selected = scored[:max_entries]

    if not selected:
        return ""

    lines = []
    for _, fact in selected:
        src = fact.get("source", "?")
        lines.append(f"({src}) {fact['text']}")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Typed project-memory writer (.delfin memory layout)
# ---------------------------------------------------------------------------
#
# The typed per-project memory lives under DELFIN's OWN namespace
# ``~/.delfin/projects/<slug>/memory/`` (MEMORY.md index + typed sidecar
# files) — NOT ``~/.claude`` (a different tool's directory). An existing
# store at the legacy ~/.claude location is migrated on first access. This is
# the single source of truth the prompt loader recalls each turn; the flat
# ``~/.delfin/agent_memory.json`` store is kept only for backwards-compat.

_TYPE_LABELS = {
    "user": "User (background)",
    "feedback": "Feedback (how to work)",
    "project": "Project (current work)",
    "reference": "Reference (read only when relevant)",
}

_TYPE_PREFIX_RE = re.compile(
    r"^(user|feedback|project|reference)\s*[:\-]\s*", re.IGNORECASE
)

# "global:" scope prefix — routes the fact to the USER-WIDE store
# (~/.delfin/memory) regardless of its type ("global: feedback: …" is a
# user-scoped feedback memory). Colon-only so "global-warming …" survives.
_GLOBAL_PREFIX_RE = re.compile(r"^global\s*:\s*", re.IGNORECASE)


# Heuristic keyword sets for auto-classification when no explicit prefix
# is supplied. The first matching type wins. Order matters: feedback is
# checked first (most user-corrective utterances start with a prohibition),
# then project (time/deadline cues), then reference (external pointers),
# then user as the fallback. Patterns are intentionally conservative so a
# misclassification stays an editable text file the user can re-tag.
#
# Matched as WORDS, not as substrings with a trailing space. Every German
# hint used to end in one, and German puts its negation at the end of the
# sentence — so "Committe niemals ohne Test", the strongest prohibition a
# user can write, was filed as background, and "Bitte nicht ohne Test
# committen" was filed as feedback only because "nicht" happened to have
# a word after it. "niemals" and "nie" were absent from the list outright.
_FEEDBACK_HINTS = (
    "don't", "do not", "never", "stop", "always", "avoid",
    "nicht", "nie", "niemals", "keine", "kein", "keinen", "keinesfalls",
    "immer", "stets", "grundsätzlich", "grundsaetzlich", "unbedingt",
    "bloß nicht", "bloss nicht", "auf keinen fall", "vermeide",
    "use ... instead", "use x instead of",
    "prefer", "should not", "must not", "muss nicht", "darf nie",
    "muss immer", "darf nicht", "anti-pattern", "anti pattern",
)
_PROJECT_HINTS = (
    "deadline", "due ", "due:", "by friday", "by monday", "by tuesday",
    "by wednesday", "by thursday", "next week", "this week", "sprint",
    "milestone", "freeze", "release branch", "release on",
    "frist", "abgabe", "release", "cutoff",
    "is working on", "is doing", "ist dran", "arbeitet an",
)
_REFERENCE_HINTS = (
    "https://", "http://", "linear ", "jira ", "asana ",
    "grafana", "kibana", "datadog", "slack channel", "slack #",
    "github.com/", "gitlab.com/", "see issue ", "see pr ",
    "look at ", "siehe ", "documented at ", "dashboard at ",
)


def _hint_pattern(hints: tuple[str, ...]) -> "re.Pattern[str]":
    """One word-boundary matcher for a hint set.

    Word-bounded so a hint can sit at the end of a sentence, which is
    where German puts it. ``...`` in a hint stands for anything up to the
    end of the line ("use ... instead").
    """
    parts = []
    for hint in hints:
        pieces = [re.escape(p.strip()) for p in hint.split("...")]
        parts.append(r"\s.*?\s".join(p for p in pieces if p))
    return re.compile(r"(?i)(?:^|\b)(?:" + "|".join(parts) + r")(?:\b|$)")


_FEEDBACK_RE = _hint_pattern(_FEEDBACK_HINTS)
_PROJECT_RE = _hint_pattern(_PROJECT_HINTS)
_REFERENCE_RE = _hint_pattern(_REFERENCE_HINTS)


def _classify_by_heuristic(text: str) -> str:
    """Pick a memory type when the user didn't supply a prefix.

    Returns one of ``"feedback" | "project" | "reference" | "user"``.
    """
    lowered = (text or "").lower()
    if _FEEDBACK_RE.search(lowered):
        return "feedback"
    if _PROJECT_RE.search(lowered):
        return "project"
    if _REFERENCE_RE.search(lowered):
        return "reference"
    return "user"


def parse_memory_scope(text: str) -> tuple[str, str]:
    """Strip a leading ``global:`` prefix and return ``(scope, rest)``.

    ``scope`` is ``"user"`` (user-wide ~/.delfin/memory store) when the
    prefix is present, else ``"project"``. Any ``<type>:`` prefix in the
    rest is left untouched for ``parse_memory_type``.
    """
    m = _GLOBAL_PREFIX_RE.match(text or "")
    if m:
        return "user", (text[m.end():]).strip()
    return "project", (text or "").strip()


def parse_memory_type(text: str) -> tuple[str, str]:
    """Strip leading ``global:`` / ``<type>:`` prefixes and return
    ``(memory_type, body)``.

    A ``global:`` scope prefix is consumed first (the scope itself is
    reported by ``parse_memory_scope``); the remaining prefix is parsed
    normally. Without any type prefix we run a keyword heuristic across
    feedback / project / reference patterns and fall back to ``"user"`` —
    except for a bare ``global:`` fact, which defaults to the ``user``
    type (a fact that crosses repos is about the user by definition).
    """
    scope, rest = parse_memory_scope(text)
    m = _TYPE_PREFIX_RE.match(rest)
    if m:
        return m.group(1).lower(), (rest[m.end():]).strip()
    body = rest.strip()
    if scope == "user":
        return "user", body
    return _classify_by_heuristic(body), body


# ---------------------------------------------------------------------------
# Memory domains — administrative work and technical work must not see
# each other's memories
# ---------------------------------------------------------------------------
#
# Office mode already has the chemistry and calculation tools removed at the
# authorisation layer. Memory was the remaining channel through which that
# subject matter could still reach an office turn: a fact written while
# working on the code base scores high on text similarity often enough, and
# once it is in the context window nothing downstream can take it back. The
# domain is therefore a property OF THE STORED FILE, checked before the file
# is read into a prompt — not an instruction to the model.
#
# The taxonomy is deliberately small: two working domains plus an explicit
# neutral tier. "code" covers the technical session (source, calculations,
# methodology) because those are one mode and one workspace in practice;
# splitting them would only add a classification decision nobody can make
# reliably.

DOMAIN_OFFICE = "office"
DOMAIN_CODE = "code"
DOMAIN_GENERAL = "general"
MEMORY_DOMAINS = (DOMAIN_OFFICE, DOMAIN_CODE, DOMAIN_GENERAL)

# Files written before domains existed carry no ``domain:`` field. They were
# necessarily written in a technical session — office mode is newer than the
# store — so a missing field reads as "code" and NOT as "general". Reading it
# as neutral would make every pre-existing memory visible to office turns,
# which is exactly the leak this split closes.
_LEGACY_DOMAIN = DOMAIN_CODE

_OFFICE_ROLES = frozenset({"office_agent"})
_OFFICE_MODES = frozenset({"office"})

# Office workspaces seen by this installation. Persisted because the domain
# of a WRITE is derived from the folder it is written for: a later process
# (CLI, a fresh dashboard) must resolve the same folder to the same domain,
# or a convention saved in one session would come back tagged as code work.
_OFFICE_WS_LOCK = threading.Lock()
_office_ws_cache: set[str] | None = None


def _office_ws_file() -> Path:
    return state_root() / "office_workspaces.json"


def _load_office_workspaces() -> set[str]:
    global _office_ws_cache
    if _office_ws_cache is not None:
        return _office_ws_cache
    known: set[str] = set()
    try:
        raw = json.loads(_office_ws_file().read_text(encoding="utf-8"))
        if isinstance(raw, list):
            known = {str(p) for p in raw if str(p).strip()}
    except (OSError, ValueError, TypeError):
        known = set()
    _office_ws_cache = known
    return known


def register_office_workspace(path: Path | str) -> None:
    """Record ``path`` as a folder in which office work happens.

    Called once per turn by the engine while an office session runs. The
    write path uses it to tag memories saved for that folder, so the tag
    does not depend on which caller happens to reach the store.
    Best-effort: a store that cannot be persisted still holds for the
    running process.
    """
    global _office_ws_cache
    try:
        candidate = Path(path).expanduser().resolve()
    except (OSError, TypeError, ValueError):
        return
    # It has to be a real directory. Without this check anything whose
    # str() looked path-shaped was persisted: a run of the suite left 176
    # entries of the form ".../MagicMock/mock._permissions.workspace/1234"
    # in the user's registry, because a mocked permissions object's repr
    # was taken as a workspace. The registry is one of the three carriers
    # of the office folder lock, so filling it with noise is not merely
    # untidy -- it decides which folder counts as an office folder.
    try:
        if not candidate.is_dir():
            return
    except OSError:
        return
    resolved = str(candidate)
    if not resolved:
        return
    with _OFFICE_WS_LOCK:
        known = set(_load_office_workspaces())
        if resolved in known:
            return
        known.add(resolved)
        _office_ws_cache = known
        try:
            f = _office_ws_file()
            _private_dir(f.parent)
            _atomic_write(f, json.dumps(sorted(known), ensure_ascii=False))
        except OSError:
            pass


def is_office_workspace(path: Path | str) -> bool:
    """True when ``path`` is a registered office folder or lies inside one."""
    try:
        target = Path(path).expanduser().resolve()
    except OSError:
        return False
    with _OFFICE_WS_LOCK:
        known = set(_load_office_workspaces())
    for entry in known:
        try:
            root = Path(entry)
            if target == root:
                return True
            target.relative_to(root)
            return True
        except (OSError, ValueError):
            continue
    return False


def _spec_memory_domain(role_id: str) -> str:
    """The domain *role_id*'s declarative spec names (``role_specs``), or ""."""
    if not (role_id or "").strip():
        return ""
    try:
        from .role_specs import memory_domain
        return memory_domain(role_id.strip())
    except Exception:                                   # noqa: BLE001
        return ""


def domain_for_role(role_id: str = "", mode_id: str = "") -> str:
    """Domain of a turn, from the role that runs it and the active mode."""
    if (role_id or "").strip().lower() in _OFFICE_ROLES:
        return DOMAIN_OFFICE
    declared = _spec_memory_domain(role_id)
    if declared:
        return declared
    if (mode_id or "").strip().lower() in _OFFICE_MODES:
        return DOMAIN_OFFICE
    return DOMAIN_CODE


def resolve_memory_domain(
    repo_root: Path | str, explicit: str | None = None,
) -> str:
    """Domain a memory written for ``repo_root`` belongs to.

    A registered office folder always wins over ``explicit``: the write
    tool does not choose the domain, and an office session must not be
    able to file a fact where other work would read it.
    """
    if is_office_workspace(repo_root):
        return DOMAIN_OFFICE
    candidate = (explicit or "").strip().lower()
    if candidate in MEMORY_DOMAINS:
        return candidate
    return DOMAIN_CODE


def domain_visible(memory_domain: str, active_domain: str) -> bool:
    """Whether a memory of ``memory_domain`` may be recalled into a turn
    running in ``active_domain``.

    Visible when the domains match, or when the memory was deliberately
    filed as neutral. An empty ``active_domain`` means the caller does not
    track domains (older entry points, tests) and nothing is filtered.
    """
    if not (active_domain or "").strip():
        return True
    md = (memory_domain or _LEGACY_DOMAIN).strip().lower() or _LEGACY_DOMAIN
    ad = active_domain.strip().lower()
    return md == ad or md == DOMAIN_GENERAL


def memory_text_domain(file_text: str) -> str:
    """Domain of a raw memory file, legacy default applied. Never raises."""
    try:
        meta, _ = _parse_frontmatter(file_text or "")
    except Exception:
        return _LEGACY_DOMAIN
    value = (meta.get("domain") or "").strip().lower()
    return value if value in MEMORY_DOMAINS else _LEGACY_DOMAIN


_INDEX_LINK_RE = re.compile(r"\[[^\]]+\]\(([^)]+\.md)\)")


def filter_memory_index(
    index_text: str, memory_dir: Path, active_domain: str,
) -> str:
    """Drop MEMORY.md lines that are out of domain.

    The index is injected verbatim alongside the memory bodies, and every
    pointer line carries a one-line hook — filtering only the bodies would
    still put the SUBJECT of an out-of-domain memory into the prompt.

    Three kinds of line:
    - a ``[Title](file.md)`` pointer — judged by the target file's domain;
    - structure (blank lines, headings) — always kept, never counted;
    - anything else — a fact written straight into the index by hand. It
      carries no domain, so it is judged as legacy, exactly like a memory
      file without the field.

    Returns "" when nothing of substance survives, so the caller can skip
    the store entirely instead of injecting a set of empty headings.
    """
    if not (active_domain or "").strip():
        return index_text
    kept: list[str] = []
    survivors = 0
    for line in (index_text or "").splitlines():
        match = _INDEX_LINK_RE.search(line)
        if match is None:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                kept.append(line)
                continue
            if domain_visible(_LEGACY_DOMAIN, active_domain):
                kept.append(line)
                survivors += 1
            continue
        rel = match.group(1).strip()
        try:
            target = (memory_dir / rel).resolve()
            target.relative_to(Path(memory_dir).resolve())
            text = target.read_text(encoding="utf-8", errors="replace")
        except (OSError, ValueError):
            continue
        if domain_visible(memory_text_domain(text), active_domain):
            kept.append(line)
            survivors += 1
    if not survivors:
        return ""
    return "\n".join(kept)


def filter_wrong_from_index(index_text: str, memory_dir: Path) -> str:
    """Drop MEMORY.md pointer lines whose target the person marked wrong.

    The index is injected into the prompt beside the bodies, and every
    pointer line carries a one-line hook, so withholding only the body of
    a wrong-marked memory would still put its subject and claim into the
    prompt through the index. This is the same defence-in-depth shape as
    ``filter_memory_index`` (there for the domain gate) applied to the
    person's wrong verdict. A line whose file cannot be read carries no
    verdict, so it is kept: unlike the domain gate, which must fail closed
    because it decides whether a memory may appear at all, this filter may
    only withhold what the person actually marked.
    """
    kept: list[str] = []
    for line in (index_text or "").splitlines():
        match = _INDEX_LINK_RE.search(line)
        if match is None:
            kept.append(line)
            continue
        rel = match.group(1).strip()
        try:
            target = (memory_dir / rel).resolve()
            target.relative_to(Path(memory_dir).resolve())
            text = target.read_text(encoding="utf-8", errors="replace")
        except (OSError, ValueError):
            # No verdict to read: not wrong-marked, so the pointer stays.
            kept.append(line)
            continue
        meta, _ = _parse_frontmatter(text)
        if str(meta.get("wrong", "")).strip().lower() == "true":
            continue
        kept.append(line)
    return "\n".join(kept)


# ---------------------------------------------------------------------------
# Office memory hygiene — conventions may be stored, records may not
# ---------------------------------------------------------------------------
#
# Administrative folders hold names, addresses, salaries and case numbers.
# A store that accumulates those out of the documents it works on is worse
# than no store: it persists past the session and outlives the folder. The
# rule the office domain enforces is that a memory may describe HOW work is
# done — which template belongs to which list, which column holds the key,
# which naming pattern was approved — but may not carry a value copied out
# of a document.
#
# The line drawn in code is: a FORMAT may be written, a VALUE may not.
# "day-first dates (DD.MM.YYYY)" is a convention; "31.07.2026" is a record.
# The check runs on the way IN, inside the single function every write path
# reaches, and REJECTS rather than redacting — a silently scrubbed memory
# would leave the user believing something was stored that was not, and a
# half-scrubbed record is still a record.

class OfficeMemoryRejected(ValueError):
    """Raised when an office memory carries document content."""


# A convention is a sentence about how work is done. Anything longer is
# either a pasted excerpt or a summary of the documents themselves.
_OFFICE_MAX_CHARS = 400
_OFFICE_MAX_LINES = 6

# Ordered so the most specific description wins the error message.
_RECORD_VALUE_PATTERNS: tuple[tuple[str, re.Pattern], ...] = (
    ("an e-mail address", re.compile(r"[^\s@]+@[^\s@]+\.[A-Za-z]{2,}")),
    ("an IBAN", re.compile(r"\b[A-Z]{2}\d{2}[ ]?[A-Z0-9]{4}(?:[ ]?[A-Z0-9]{4}){2,}\b")),
    ("a date", re.compile(r"\b\d{1,4}\s*[./-]\s*\d{1,2}\s*[./-]\s*\d{2,4}\b")),
    ("an amount", re.compile(r"\d[\d.\s]*,\d{2}(?!\d)|\b\d+\.\d{2}(?!\d)")),
    ("a currency amount", re.compile(
        r"(?:[€$£]|\b(?:EUR|USD|CHF|GBP)\b)\s*\d"
        r"|\d\s*(?:[€$£]|\b(?:EUR|USD|CHF|GBP)\b)")),
    ("a record key", re.compile(r"\b[A-Za-z]{1,4}[-_/]\d{2,}\b")),
    ("a record number", re.compile(r"\d{4,}")),
)

# Three or more delimiter-separated fields on one line is the shape of a
# copied table row, whatever the values in it happen to be.
_TABLE_ROW_RE = re.compile(r"(?:[;|\t][^;|\t]*){2,}")


def check_office_convention(text: str) -> str | None:
    """Return why ``text`` is not storable as an office convention, or None.

    Pure and side-effect free so the rule can be tested directly and reused
    by any future write path.
    """
    body = (text or "").strip()
    if not body:
        return "the memory is empty"
    if len(body) > _OFFICE_MAX_CHARS:
        return (
            f"it is {len(body)} characters long; a convention fits in a "
            f"sentence (limit {_OFFICE_MAX_CHARS}). Store how the work is "
            "done, not what the documents contain"
        )
    lines = [ln for ln in body.splitlines() if ln.strip()]
    if len(lines) > _OFFICE_MAX_LINES:
        return (
            f"it spans {len(lines)} lines; that is an excerpt, not a "
            "convention"
        )
    if _TABLE_ROW_RE.search(body):
        return (
            "it has the shape of a table row (delimiter-separated fields); "
            "table content belongs in the document, not in memory"
        )
    for label, pattern in _RECORD_VALUE_PATTERNS:
        hit = pattern.search(body)
        if hit is not None:
            return (
                f"it contains {label} ({hit.group(0)!r}). Office memory "
                "holds conventions, never values out of a document — name "
                "the format (e.g. DD.MM.YYYY, decimal comma) instead of an "
                "example taken from the file"
            )
    return None


def assert_office_convention(text: str, *, what: str = "memory") -> None:
    """Raise ``OfficeMemoryRejected`` when ``text`` is not a convention."""
    reason = check_office_convention(text)
    if reason is not None:
        raise OfficeMemoryRejected(f"this {what} was not stored: {reason}")


def _slugify(text: str, max_len: int = 60) -> str:
    """The memory slug. Shared with every other slug in the framework.

    It used to strip anything outside ``[a-z0-9\\s-]``, which DELETES an
    umlaut instead of spelling it: "Müller GmbH" and "Möller GmbH" both
    became ``mller-gmbh``. The filename got a numeric suffix, but the
    slug is what the index shows the user and what a merge and a delete
    match on, so one customer's note answered for the other's.
    """
    return _german.slugify(text, max_len=max_len, fallback="memory")


#: Answered once per path. _project_slug is called on every memory read
#: and write, and the answer cannot change while a process runs.
_repo_root_cache: dict = {}


def _memory_key_mode() -> str:
    """Which identity names the project store: "path" or "repo".

    "path" (the default) keys on the main worktree's directory, so two
    clones of one repository learn separately. "repo" keys on the first
    commit of the history, so every clone shares one store.

    The default stays narrow on purpose: a key that is too narrow costs
    recall, one that is too wide puts one project's notes into another's
    prompt. Anything unrecognised reads as the default rather than as an
    error -- a typo in a setting must not silently point the agent at an
    empty store.
    """
    try:
        from delfin.user_settings import load_settings
        value = ((load_settings() or {}).get("agent") or {}).get("memory_key")
    except Exception:
        return "path"
    return "repo" if str(value or "").strip().lower() == "repo" else "path"


def _first_commit(root: Path) -> str:
    """The first commit of *root*'s history, or "".

    Chosen over the origin URL because it survives a remote being renamed
    or moved, exists in a repository with no remote at all, and is the
    same in every clone of one history. A repository with several root
    commits takes the first in rev-list order, which is stable for a
    given history.

    The limit, measured rather than argued: a commit object is its tree,
    author, message and timestamp, so two repositories created with all
    four identical -- a scaffolding script running twice inside one
    second -- share a first commit and then share a store. Not defended
    against, because every defence costs the property this exists for:
    mixing the path back in separates a clone from its original, mixing
    in the creation time separates a repository from its own backup.
    """
    try:
        out = safe_git.run(["rev-list", "--max-parents=0", "HEAD"], root,
                           timeout=5)
        if out.returncode != 0:
            return ""
        first = (out.stdout or "").strip().splitlines()
        return first[0].strip() if first else ""
    except Exception:
        return ""


def _repository_root(path: Path) -> Path:
    """The main worktree of *path*'s repository, or *path* resolved.

    A linked worktree is the same repository, and ``--git-common-dir``
    names the main one from inside either. Measured before this existed:
    538 of 542 stores were keyed to directories that no longer exist --
    session worktrees, scratch trees, probe directories -- holding 358 of
    the 371 notes ever written.

    Every failure answers the plain path. A wrong answer that SPLITS a
    store costs recall; a wrong answer that MERGES two projects puts one
    project's notes into another's prompt.
    """
    try:
        resolved = Path(path).resolve()
    except OSError:
        return Path(path)
    cached = _repo_root_cache.get(str(resolved))
    if cached is not None:
        return cached
    answer = resolved
    try:
        out = safe_git.run(["rev-parse", "--path-format=absolute",
                            "--git-common-dir"], resolved, timeout=5)
        common = (out.stdout or "").strip()
        if out.returncode == 0 and common:
            root = Path(common).parent
            if root.is_dir():
                answer = root.resolve()
    except Exception:
        answer = resolved
    _repo_root_cache[str(resolved)] = answer
    return answer


def _project_slug(repo_root: Path) -> str:
    root = _repository_root(Path(repo_root))
    if _memory_key_mode() == "repo":
        first = _first_commit(root)
        if first:
            # The hash alone. A first draft put the directory name in
            # front for legibility, which is exactly what differs between
            # a clone and its original -- the slug has to be the same in
            # both or the setting does nothing. Legibility is paid for
            # elsewhere: the store prints its path when asked.
            return f"-repo-{first[:12]}"
    return "-" + str(root).replace("/", "-").lstrip("-")


def _private_dir(path: Path) -> Path:
    """Create *path*, owner-only, and repair the levels above it.

    Input: a directory. Output: the same path, created. Every level from
    ``~/.delfin`` down to *path* ends at mode 0o700 -- newly created ones
    because they are created with it, already existing ones because they
    are chmod-ed to it.

    Both halves are needed, measured rather than assumed:

        mkdir(parents=True, mode=0o700)   parents get the umask, not 0o700
        mkdir(mode=0o700, exist_ok=True)  an EXISTING directory keeps its mode

    So a fix that only passes ``mode=`` protects nothing on any
    installation that has run before, which is all of them. This is the
    idiom credentials.py, where.py, pending_changes.py and turn_record.py
    already use; the memory store was the one place that did not.

    What it protects. The files are 0600 already, so this is about the
    listing: note names, plan names and the store slug, which under the
    default ``path`` memory key is the full checkout path. A directory
    another account cannot traverse cannot be listed either, whatever the
    modes inside it -- measured: with a 0o600 parent even the owner gets
    PermissionError on a file in a 0o777 child.

    Why it stops at ``~/.delfin``: a path outside it belongs to the user
    or to a test, and tightening a directory this tool does not own is
    not this tool's decision. Such a path is created and left alone.

    Never raises. A store that cannot be tightened is still a store; the
    caller's write fails on its own terms if the directory is unusable.
    """
    path = Path(path)
    root = state_root()
    try:
        inside = path == root or root in path.parents
    except Exception:
        inside = False
    if not inside:
        try:
            path.mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
        return path
    # Root first, then downward: a level is only reachable once its parent
    # is, so repairing top-down leaves no window where a deeper level is
    # already private but its parent still announces it.
    levels = [root, *[p for p in reversed(path.parents) if root in p.parents],
              path] if path != root else [root]
    for level in levels:
        try:
            # parents=True matters for the root alone, whose own parent --
            # the home directory -- may not exist yet. Without it the root
            # creation fails, every level below it fails too, and this
            # returns a path that was never made. Ancestors ABOVE ~/.delfin
            # are created with the umask on purpose: they are not ours to
            # tighten.
            level.mkdir(mode=0o700, parents=True, exist_ok=True)
        except OSError:
            continue
        try:
            os.chmod(level, 0o700)
        except OSError:
            pass
    return path


def _migrate_legacy_dir(old: Path, new: Path) -> None:
    """One-time move of a per-project store out of the legacy ~/.claude path
    into DELFIN's own ~/.delfin namespace (same filesystem → cheap rename).
    Best-effort; never raises."""
    try:
        if old.is_dir() and not new.exists():
            _private_dir(new.parent)
            old.rename(new)
    except Exception:
        pass


def _delfin_memory_dir(repo_root: Path) -> Path:
    """DELFIN's OWN per-project memory store: ``~/.delfin/projects/<slug>/
    memory`` (not ``~/.claude`` — a different tool's namespace). Migrates
    an existing store from the legacy ~/.claude location on first access."""
    slug = _project_slug(repo_root)
    new = state_root() / "projects" / slug / "memory"
    _migrate_legacy_dir(
        Path.home() / ".claude" / "projects" / slug / "memory", new)
    return new


def _delfin_global_memory_dir() -> Path:
    """DELFIN's USER-WIDE memory store: ``~/.delfin/memory``. Same layout
    as the per-project store (typed files + MEMORY.md index) but holds
    facts that cross repos — user identity and standing feedback."""
    return state_root() / "memory"


_MEMORY_WRITE_LOCK = state_root() / "memory_writes"


class MemoryStoreMovedAside(OSError):
    """The store could not be read and was moved aside; the write landed.

    Raised AFTER a successful write, so a caller that ignores it still
    has its fact stored. It exists so the loss of whatever the damaged
    file held is never silent.
    """


class MemoryRefused(ValueError):
    """A model-written memory carries an instruction channel.

    ``reasons`` lists ``untrusted.instruction_shapes`` findings, one per
    kind ("override: ignore all previous instructions")."""

    def __init__(self, reasons: list[str]):
        super().__init__("; ".join(reasons))
        self.reasons = list(reasons)


#: Frontmatter keys of a note's provenance (``save_typed_memory``'s
#: ``provenance``): the tool that wrote it, the session, and the tools whose
#: fenced output the turn had read before the write ("nothing" when none).
PROVENANCE_FIELDS = ("written_by", "session", "read_before")


def memory_instruction_refusals(text: str) -> list[str]:
    """The reasons a model-written note may not be stored: the
    ``untrusted.instruction_shapes`` of its text, [] when it may.

    A memory is recalled into every later session of its project (the
    user-wide store into every project), so a note is the one route by
    which a sentence read once -- in a fetched page, a file, a tool
    result -- could speak with standing authority later. Plain imperatives
    and facts about commands stay storable; measured on 915 paragraphs of
    a working memory store and the shared lessons, the shapes matched 0
    (docs/: 1 of 1351, a manual sentence saying to run a step "without
    asking")."""
    from .untrusted import instruction_shapes
    return instruction_shapes(text)


def _one_line_value(value: object, cap: int = 200) -> str:
    """A frontmatter value: one line, no control characters, capped."""
    out = " ".join(str(value or "").split())
    return "".join(c for c in out if c.isprintable())[:cap]


def save_typed_memory(text: str, **kwargs):
    """Save a memory with every other writer held off while it happens.

    Saving is a read-merge-write cycle over the store: list the memories of
    that type, pick the near-duplicate to merge into, write the file, then
    rewrite the MEMORY.md index. Two sessions of one dashboard, or two
    dashboards on login nodes that share the home directory, can run that
    cycle at the same time, and the second index rewrite is the first one's
    line gone. The lock is the one the job registry and the attention inbox
    use (bash_jobs.cross_process_lock): bounded, and it proceeds unlocked
    after its deadline rather than holding a turn hostage.
    """
    # A memory is read back into every later session's prompt, in every
    # project for the user-wide store, and sent to whichever provider that
    # session uses. A key pasted into a chat and distilled, or a token the
    # model was steered into remember(), must not travel that far.
    text = _without_secrets(text)
    if kwargs.get("title"):
        kwargs["title"] = _without_secrets(kwargs["title"])
    # A note the model wrote may not carry an instruction channel. Checked
    # here, in front of every agent-sourced writer (the remember tool, the
    # distill pass), so a write path added later is covered too. The
    # user's own words are not filtered: they are the instruction.
    if _normalise_source(kwargs.get("source")) == SOURCE_AGENT:
        reasons = memory_instruction_refusals(
            text + "\n" + str(kwargs.get("title") or ""))
        if reasons:
            raise MemoryRefused(reasons)
    try:
        from .bash_jobs import cross_process_lock
    except Exception:
        return _save_typed_memory_unlocked(text, **kwargs)
    with cross_process_lock(_MEMORY_WRITE_LOCK):
        return _save_typed_memory_unlocked(text, **kwargs)


def _memory_dir_for_scope(repo_root: Path | str, scope: str) -> Path:
    """Resolve the store directory for a scope: ``"user"`` → the global
    ``~/.delfin/memory``; anything else → the per-project store."""
    if scope == "user":
        return _delfin_global_memory_dir()
    return _delfin_memory_dir(Path(repo_root))


def _delfin_plans_dir(repo_root: Path) -> Path:
    """Sibling of the memory dir — approved Plan-Mode plans land here so the
    user can re-open them in a later session. Under DELFIN's own ~/.delfin
    (migrated from the legacy ~/.claude location)."""
    slug = _project_slug(repo_root)
    new = state_root() / "projects" / slug / "plans"
    _migrate_legacy_dir(
        Path.home() / ".claude" / "projects" / slug / "plans", new)
    return new


# Back-compat aliases — the per-project store moved from the legacy
# ~/.claude location (another tool's namespace) into DELFIN's own ~/.delfin.
# Old callers/tests keep working.
_claude_memory_dir = _delfin_memory_dir
_claude_plans_dir = _delfin_plans_dir


def list_plans(repo_root: Path | str) -> list[dict]:
    """Return one record per saved plan-file under the project's plans
    dir. Newest first (by created_at frontmatter; falls back to mtime)."""
    plans_dir = _delfin_plans_dir(Path(repo_root))
    if not plans_dir.is_dir():
        return []
    out: list[dict] = []
    for p in plans_dir.glob("*.md"):
        try:
            text = p.read_text(encoding="utf-8")
        except OSError:
            continue
        meta: dict[str, str] = {}
        body = text
        if text.startswith("---\n"):
            try:
                _, fm, body = text.split("---\n", 2)
                for line in fm.splitlines():
                    if ":" in line:
                        k, _, v = line.partition(":")
                        meta[k.strip()] = v.strip()
            except ValueError:
                body = text
        try:
            created_at = int(meta.get("created_at") or int(p.stat().st_mtime))
        except (TypeError, ValueError):
            created_at = int(p.stat().st_mtime)
        out.append({
            "file": p.name,
            "path": str(p),
            "name": meta.get("name") or p.stem,
            "description": meta.get("description") or "",
            "created_at": created_at,
            "body": body.strip(),
        })
    out.sort(key=lambda r: r["created_at"], reverse=True)
    return out


def get_plan(repo_root: Path | str, name_or_file: str) -> dict | None:
    """Return one plan by name or filename. None if not found."""
    target = (name_or_file or "").strip().lower()
    if not target:
        return None
    for rec in list_plans(repo_root):
        if (rec["file"].lower() == target
                or rec["file"].lower() == target + ".md"
                or rec["name"].lower() == target
                or rec["name"].lower() == target.removesuffix(".md")):
            return rec
    return None


def delete_plan(repo_root: Path | str, name_or_file: str) -> Path | None:
    """Delete a saved plan by name/filename. Returns the path that was
    removed, or None if not found."""
    rec = get_plan(repo_root, name_or_file)
    if rec is None:
        return None
    p = Path(rec["path"])
    try:
        p.unlink()
    except OSError:
        return None
    return p


def save_plan(
    plan_body: str,
    *,
    repo_root: Path | str,
    title: str | None = None,
) -> Path:
    """Persist an approved plan-mode plan to ``<plans-dir>/<slug>.md``.

    Frontmatter records the slug, a one-line description (derived from
    the first heading or first line of the body) and the creation
    timestamp. Returns the file path that was written.
    """
    body = (plan_body or "").strip()
    if not body:
        raise ValueError("plan body is empty")

    # Derive a title for the slug + description.
    first_meaningful = ""
    for line in body.splitlines():
        stripped = line.strip().lstrip("#").strip()
        if stripped:
            first_meaningful = stripped
            break
    display_title = (title or first_meaningful or "plan")[:80].strip() or "plan"
    slug = _slugify(display_title)

    plans_dir = _delfin_plans_dir(Path(repo_root))
    _private_dir(plans_dir)

    fname = f"{slug}.md"
    fpath = plans_dir / fname
    if fpath.exists():
        # Don't clobber — keep prior plans for diff / history.
        fname = f"{slug}_{int(time.time())}.md"
        fpath = plans_dir / fname

    description = first_meaningful[:160] or display_title
    front = (
        "---\n"
        f"name: {slug}\n"
        f"description: {description}\n"
        f"created_at: {int(time.time())}\n"
        "---\n\n"
        f"{body}\n"
    )
    fpath.write_text(front, encoding="utf-8")
    return fpath


def _save_typed_memory_unlocked(
    text: str,
    *,
    repo_root: Path | str,
    memory_type: str | None = None,
    title: str | None = None,
    scope: str = "project",
    domain: str | None = None,
    source: str = SOURCE_USER,
    allow_scope_prefix: bool = False,
    provenance: dict[str, str] | None = None,
) -> tuple[Path, str, str]:
    """Persist a typed memory in the .delfin project-memory layout.

    ``provenance`` (keys of ``PROVENANCE_FIELDS``) is written into the
    frontmatter as one-line values and replaces the previous provenance
    on a merge: the merged body is the incoming writer's.

    Writes:
    - ``~/.delfin/projects/<slug>/memory/<type>_<kebab-slug>.md`` with
      ``name:``, ``description:`` and ``metadata.type`` frontmatter.
      ``scope="user"`` targets the user-wide ``~/.delfin/memory/`` store
      instead, so identity/standing-feedback facts cross repos. A leading
      ``global:`` prefix in the TEXT does the same, but only when the caller
      passes ``allow_scope_prefix`` — text is the one channel the model
      controls end to end, and the reach of a memory is not its decision.
    - Prepends a one-line pointer to that file under the matching section
      of ``MEMORY.md``, creating the section if missing.

    Project-scoped bodies containing ``path:line`` references get a short
    content anchor per ref (the cited line's text) stored in an
    ``anchors:`` frontmatter mapping so recall can later detect drift.

    Every file records the DOMAIN it was written in (see ``domain_visible``)
    so recall in another domain cannot reach it. Writes for a registered
    office folder are forced into the office domain and the project store,
    and their text must pass ``check_office_convention`` — an office
    session can neither file a fact where other work would read it nor
    store a value copied out of a document.

    Raises ``OfficeMemoryRejected`` when an office write carries document
    content.

    Returns ``(file_path, slug, memory_type)``.
    """
    body = (text or "").strip()
    prefix_scope, body = parse_memory_scope(body)
    if prefix_scope == "user" and not allow_scope_prefix:
        # A `global:` prefix reaches the user-wide store that EVERY other
        # workspace reads. The `remember` tool's schema has no scope
        # parameter and tells the model it is writing project memory, so
        # honouring the prefix let the one carrier the model fully controls
        # widen its own reach without the user ever seeing a choice. Callers
        # acting on text the user typed themselves (/remember) opt in; the
        # default refuses, so a write path added later fails closed.
        #
        # The prefix is still stripped: it was an instruction, not content.
        prefix_scope = "project"
    if prefix_scope == "user":
        scope = "user"
    scope = "user" if scope == "user" else "project"
    source = _normalise_source(source)
    resolved_domain = resolve_memory_domain(repo_root, domain)
    if resolved_domain == DOMAIN_OFFICE:
        # An office convention describes one folder's way of working. The
        # user-wide store is read by every other workspace, so that route is
        # closed here rather than left to the caller — including the
        # ``global:`` prefix, which the text itself could otherwise carry.
        scope = "project"
        assert_office_convention(body)
        if title:
            assert_office_convention(title, what="memory title")
    if memory_type is None:
        m = _TYPE_PREFIX_RE.match(body)
        if m:
            memory_type = m.group(1).lower()
            body = (body[m.end():]).strip()
        elif prefix_scope == "user":
            # A bare "global: …" fact is about the user by definition.
            memory_type = "user"
        else:
            memory_type = _classify_by_heuristic(body)
    memory_type = (memory_type or "user").lower()
    if memory_type not in _TYPE_LABELS:
        memory_type = "user"

    first_line = (body.splitlines() or [""])[0].strip()
    display_title = (title or first_line)[:80].strip() or "memory"
    slug = _slugify(display_title)

    memory_dir = _memory_dir_for_scope(repo_root, scope)
    _private_dir(memory_dir)
    index_header = (
        _GLOBAL_INDEX_HEADER if scope == "user" else _PROJECT_INDEX_HEADER
    )

    now = int(time.time())
    description = first_line[:160] or display_title

    # Content anchors: only for the project store — global facts outlive
    # any single checkout, so repo-relative anchors would rot immediately.
    anchors_json = ""
    if scope == "project":
        try:
            anchors = collect_reference_anchors(body, repo_root)
            if anchors:
                anchors_json = json.dumps(anchors, ensure_ascii=False)
        except Exception:
            anchors_json = ""

    # --- Deduplicate: merge into a near-identical same-type memory ---------
    # Deterministic, model-independent (Jaccard over token sets) so weak /
    # open models (Qwen, Gemma, local) get the same dedup behaviour as
    # frontier ones without having to reason about it. We compare against
    # existing memories of the SAME type in the SAME store only; the
    # highest-similarity match above the threshold wins and is updated in
    # place. Domain is part of the identity: merging across domains would
    # let an office write reopen a file that code turns still recall.
    #
    # Two candidates are refused however similar the token sets are:
    #
    #   * the incoming text INVERTS the stored one's polarity. Token sets do
    #     not encode negation, so "never X" and "always X" score far above
    #     the bar — and a merge REPLACES the body, so the store would answer
    #     a later recall with the opposite of the rule it was given.
    #   * the model is writing over something the USER stated. The merge
    #     rewrites `source` to the incoming writer's, so an agent write
    #     landing within the similarity bar of a user memory would delete the
    #     user's wording AND drop the file to agent grade, where the 90-day
    #     expiry applies. Nothing the model emits may do that; it gets its
    #     own file instead, and the user's stays as written.
    #
    # Both refusals fall through to the next-best candidate rather than
    # abandoning dedup: an agent restating its own memory still merges.
    existing = [r for r in list_typed_memories(repo_root, scope=scope)
                if r["type"] == memory_type
                and r["domain"] == resolved_domain]
    threshold = _merge_similarity_threshold()
    candidates = sorted(
        ((_jaccard(body, rec["body"]), rec) for rec in existing),
        key=lambda pair: pair[0], reverse=True,
    )
    best: dict | None = None
    for sim, rec in candidates:
        if sim < threshold:
            break
        if _inverts_polarity(body, rec["body"]):
            continue
        if source == SOURCE_AGENT and rec.get("source") != SOURCE_AGENT:
            continue
        best = rec
        break

    if best is not None:
        # Upsert: refresh the existing file's body + description, bump the
        # use_count, and stamp updated_at. Keep its original filename/slug so
        # MEMORY.md pointers and wikilinks stay valid.
        fpath = Path(best["path"])
        slug = best["name"] or slug
        use_count = int(best.get("use_count", 0)) + 1
        created_at = int(best.get("created_at", now)) or now
        old_body = str(best.get("body", "")).strip()
        try:
            old_meta, _ = _parse_frontmatter(fpath.read_text(encoding="utf-8"))
        except OSError:
            old_meta = {}
        extras = dict(old_meta)
        for key in PROVENANCE_FIELDS:
            extras.pop(key, None)
        extras.update(_provenance_extras(provenance))
        if old_body != body:
            superseded = " ".join(old_body.split())[:160]
            # Fresh text ⇒ fresh health signal: re-anchor the new body and
            # drop the rot counter accumulated against the old one.
            extras.pop("stale_hits", None)
            if anchors_json:
                extras["anchors"] = anchors_json
            else:
                extras.pop("anchors", None)
        else:
            superseded = " ".join(old_meta.get("superseded", "").split())[:160]
        front = _compose_frontmatter(
            name=slug, description=description, created_at=created_at,
            updated_at=now, use_count=use_count, memory_type=memory_type,
            body=body, superseded=superseded, domain=resolved_domain,
            # The merged file carries the incoming writer's text, so it
            # carries the incoming writer's trust. Only ever upward now: the
            # candidate filter above refuses a merge in which the model would
            # write over the user, so this can promote an agent file to the
            # user's when the user restates it, never the reverse.
            source=source,
            # Provenance of the BODY. A merge that replaces the text has
            # learned something new and is stamped where that happened; a
            # merge that only bumps use_count keeps the original stamp,
            # because nothing was measured again.
            learned_at=(_head_ref(repo_root) if old_body != body
                        else old_meta.get("learned_at", "")),
            extras=extras,
        )
        _atomic_write(fpath, front)
        # Refresh the MEMORY.md pointer so its hook matches the merged body
        # (also re-adds the line if the user hand-pruned it from the index).
        _remove_memory_index_line(memory_dir, fpath.name)
        _update_memory_index(
            memory_dir, memory_type=memory_type, title=display_title,
            filename=fpath.name, hook=description, header=index_header,
        )
        return fpath, slug, memory_type

    # --- New memory -------------------------------------------------------
    fname = f"{memory_type}_{slug}.md"
    fpath = memory_dir / fname
    if fpath.exists():
        # Same slug but NOT similar enough to merge (distinct fact that
        # happens to share a title) -> disambiguate with a monotonic suffix.
        suffix = str(now)
        fname = f"{memory_type}_{slug}_{suffix}.md"
        fpath = memory_dir / fname
        counter = 2
        while fpath.exists():
            fname = f"{memory_type}_{slug}_{suffix}_{counter}.md"
            fpath = memory_dir / fname
            counter += 1

    front = _compose_frontmatter(
        name=slug, description=description, created_at=now,
        updated_at=now, use_count=1, memory_type=memory_type, body=body,
        domain=resolved_domain, source=source,
        learned_at=_head_ref(repo_root),
        extras={**({"anchors": anchors_json} if anchors_json else {}),
                **_provenance_extras(provenance)} or None,
    )
    _atomic_write(fpath, front)

    _update_memory_index(
        memory_dir,
        memory_type=memory_type,
        title=display_title,
        filename=fname,
        hook=description,
        header=index_header,
    )
    return fpath, slug, memory_type


def _provenance_extras(provenance: dict[str, str] | None) -> dict[str, str]:
    out: dict[str, str] = {}
    for key in PROVENANCE_FIELDS:
        value = _one_line_value((provenance or {}).get(key, ""))
        if value:
            out[key] = value
    return out


_PROJECT_INDEX_HEADER = "# DELFIN Project Memory"
_GLOBAL_INDEX_HEADER = "# DELFIN Global Memory (all projects)"


def _update_memory_index(
    memory_dir: Path,
    *,
    memory_type: str,
    title: str,
    filename: str,
    hook: str,
    header: str = _PROJECT_INDEX_HEADER,
) -> None:
    """Insert a one-line link under the matching ``## <Label>`` section of
    ``MEMORY.md``. Creates the index file or the section header if missing."""
    index = memory_dir / "MEMORY.md"
    label = _TYPE_LABELS[memory_type]
    section_header = f"## {label}"
    line = f"- [{title}]({filename}) — {hook}"

    if index.exists():
        content = index.read_text(encoding="utf-8")
    else:
        content = f"{header}\n\n"

    if section_header in content:
        idx = content.index(section_header)
        try:
            eol = content.index("\n", idx) + 1
        except ValueError:
            eol = len(content)
        content = content[:eol] + line + "\n" + content[eol:]
    else:
        content = content.rstrip() + f"\n\n{section_header}\n{line}\n"

    _atomic_write(index, content)


def _type_from_filename(fname: str) -> str:
    for t in ("feedback", "project", "reference", "user"):
        if fname.startswith(t + "_"):
            return t
    return ""


def _parse_frontmatter(text: str) -> tuple[dict[str, str], str]:
    """Return parsed scalar frontmatter fields and the memory body."""
    meta: dict[str, str] = {}
    body = text
    if text.startswith("---\n"):
        try:
            _, fm, body = text.split("---\n", 2)
        except ValueError:
            return meta, text
        for line in fm.splitlines():
            s = line.strip()
            if s.startswith("type:"):
                meta["type"] = s.split(":", 1)[1].strip()
            elif ":" in s and not s.startswith(("metadata", "-")):
                k, _, v = s.partition(":")
                meta.setdefault(k.strip(), v.strip())
    return meta, body


def _meta_int(meta: dict[str, str], key: str, default: int = 0) -> int:
    """Read an integer frontmatter field, tolerating missing / malformed
    values (old files predate use_count/updated_at). Never raises."""
    try:
        return int(str(meta.get(key, default)).strip())
    except (TypeError, ValueError):
        return default


def list_typed_memories(
    repo_root: Path | str, scope: str = "project",
) -> list[dict]:
    """One record per typed memory file in the selected store(s).

    ``scope`` picks the store: ``"project"`` (default), ``"user"`` (the
    global ~/.delfin/memory store) or ``"all"`` (global first, then
    project). Sorted by type then name within each store. Each record:
    file, path, name, description, type, scope, body plus usage/decay
    metadata. This is the single source of truth for the agent's learned
    memories (the legacy flat JSON store is no longer used for recall)."""
    if scope == "all":
        return (list_typed_memories(repo_root, scope="user")
                + list_typed_memories(repo_root, scope="project"))
    scope = "user" if scope == "user" else "project"
    memory_dir = _memory_dir_for_scope(repo_root, scope)
    if not memory_dir.is_dir():
        return []
    out: list[dict] = []
    for p in sorted(memory_dir.glob("*.md")):
        if p.name == "MEMORY.md":
            continue
        try:
            text = p.read_text(encoding="utf-8")
        except OSError:
            continue
        meta, body = _parse_frontmatter(text)
        try:
            mtime = int(p.stat().st_mtime)
        except OSError:
            mtime = 0
        out.append({
            "file": p.name,
            "path": str(p),
            # The person's 'wrong' verdict (Memory tab / dashboard): kept
            # out of every prompt by the recall paths, still listed here.
            "wrong": bool(meta.get("wrong")),
            "name": meta.get("name") or p.stem,
            "description": meta.get("description") or "",
            "type": meta.get("type") or _type_from_filename(p.name) or "user",
            "scope": scope,
            # Which kind of work this memory came out of. Absent in files
            # written before domains existed -> the legacy default.
            "domain": memory_text_domain(text),
            # Who wrote it. Legacy files have no `source:` line and read as
            # the user's, so nothing written before the field existed loses
            # its protection retroactively.
            "source": _normalise_source(meta.get("source")),
            "body": body.strip(),
            # Usage/decay metadata. Old files lack these -> fall back to the
            # file mtime so LRU pruning still has a sane ordering signal.
            "use_count": _meta_int(meta, "use_count", 0),
            "created_at": _meta_int(meta, "created_at", mtime),
            "updated_at": _meta_int(meta, "updated_at", mtime),
            # Rot counter: recalls that saw dead/drifted code refs in this
            # memory. Secondary eviction key in prune_memories.
            "stale_hits": _meta_int(meta, "stale_hits", 0),
        })
    out.sort(key=lambda r: (r["type"], r["name"]))
    return out


def set_memory_wrong(
    repo_root: Path | str, name_or_file: str, *, wrong: bool = True,
    scope: str = "project",
) -> dict | None:
    """Mark a typed memory wrong (or right again) WITHOUT rewriting its text.

    The person's verdict that a stored fact is false. The note stays on
    disk — the point of the flag is that it remains visible in the Memory
    tab while the prompt paths withhold it — so this cannot use
    ``save_typed_memory``: that runs dedup, which merges or renames, and a
    merge would replace the very body the person is flagging. It is instead
    the store's own frontmatter rewrite: ``_parse_frontmatter`` +
    ``_compose_frontmatter`` + ``_atomic_write``, the same serialisation the
    recall and stale-hit refreshers use, so the file keeps every other
    field and mode.

    Returns the updated record, or None when no memory matches.
    ``scope="all"`` marks the first store that has it (project, then user).
    """
    if scope == "all":
        return (set_memory_wrong(repo_root, name_or_file, wrong=wrong,
                                 scope="project")
                or set_memory_wrong(repo_root, name_or_file, wrong=wrong,
                                    scope="user"))
    scope = "user" if scope == "user" else "project"
    target = (name_or_file or "").strip().lower()
    if not target:
        return None
    match = None
    for rec in list_typed_memories(repo_root, scope=scope):
        if (rec["file"].lower() == target
                or rec["file"].lower() == target + ".md"
                or rec["name"].lower() == target
                or rec["name"].lower() == target.removesuffix(".md")):
            match = rec
            break
    if match is None:
        return None
    p = Path(match["path"])
    try:
        text = p.read_text(encoding="utf-8")
    except OSError:
        return None
    meta, body = _parse_frontmatter(text)
    if bool(meta.get("wrong")) == bool(wrong):
        # Already in the requested state: report the record, write nothing.
        return match
    if wrong:
        meta["wrong"] = "true"
    else:
        meta.pop("wrong", None)
    front = _compose_frontmatter(
        name=meta.get("name") or p.stem,
        description=meta.get("description") or "",
        created_at=_meta_int(meta, "created_at", 0) or int(time.time()),
        updated_at=int(time.time()),
        use_count=_meta_int(meta, "use_count", 0),
        memory_type=meta.get("type") or _type_from_filename(p.name) or "user",
        body=body.strip(),
        superseded=" ".join(meta.get("superseded", "").split())[:160],
        domain=memory_text_domain(text),
        source=meta.get("source", ""),
        learned_at=meta.get("learned_at", ""),
        extras=meta,
    )
    _atomic_write(p, front)
    _private_dir(p.parent)
    for rec in list_typed_memories(repo_root, scope=scope):
        if rec["path"] == str(p):
            return rec
    return match


def edit_typed_memory(
    repo_root: Path | str, name_or_file: str, new_text: str, *,
    title: str | None = None, scope: str = "project",
    source: str = SOURCE_USER,
) -> dict | None:
    """Rewrite ONE typed memory's body in place, through the store.

    The person's rewording of an entry they can see (the Memory tab).
    Unlike ``save_typed_memory`` this never dedups or creates: the entry
    identified by ``name_or_file`` keeps its file, its name, its
    created_at and its source — only the body, description, index hook
    and updated_at change. Dedup cannot serve a rewording: when the new
    wording falls below the similarity bar (the ordinary case for an
    edit), save answers by writing a SECOND memory, and the prompt then
    carries both the old claim and its replacement.

    The save path's guards apply unchanged: secrets are stripped, an
    agent-sourced rewrite carrying an instruction channel is refused,
    office writes keep their convention. A wrong-marked memory is not
    editable here — the verdict belongs to the person and clearing it is
    its own act (``set_memory_wrong(..., wrong=False)``).

    Returns the updated record, or None when no memory matches.
    """
    new_body = _without_secrets((new_text or "")).strip()
    if not new_body:
        return None
    source = _normalise_source(source)
    if source == SOURCE_AGENT:
        reasons = memory_instruction_refusals(
            new_body + "\n" + str(title or ""))
        if reasons:
            raise MemoryRefused(reasons)
    try:
        from .bash_jobs import cross_process_lock
    except Exception:
        return _edit_typed_memory_at(
            repo_root, name_or_file, new_body, title=title, scope=scope,
            source=source)
    with cross_process_lock(_MEMORY_WRITE_LOCK):
        return _edit_typed_memory_at(
            repo_root, name_or_file, new_body, title=title, scope=scope,
            source=source)


def _edit_typed_memory_at(repo_root, name_or_file, new_body, *,
                          title, scope, source):
    if scope == "all":
        for one in ("project", "user"):
            out = _edit_typed_memory_at(
                repo_root, name_or_file, new_body, title=title, scope=one,
                source=source)
            if out is not None:
                return out
        return None
    scope = "user" if scope == "user" else "project"
    target = (name_or_file or "").strip().lower()
    if not target:
        return None
    match = None
    for rec in list_typed_memories(repo_root, scope=scope):
        if (rec["file"].lower() == target
                or rec["file"].lower() == target + ".md"
                or rec["name"].lower() == target
                or rec["name"].lower() == target.removesuffix(".md")):
            match = rec
            break
    if match is None or match.get("wrong"):
        return None
    p = Path(match["path"])
    try:
        text = p.read_text(encoding="utf-8")
    except OSError:
        return None
    meta, old_body = _parse_frontmatter(text)
    if memory_text_domain(text) == DOMAIN_OFFICE:
        assert_office_convention(new_body)
        if title:
            assert_office_convention(title, what="memory title")
    memory_type = (meta.get("type") or _type_from_filename(p.name)
                   or match.get("type") or "user")
    old_body = old_body.strip()
    if old_body == new_body:
        return match
    now = int(time.time())
    first_line = (new_body.splitlines() or [""])[0].strip()
    description = first_line[:160] or (title or match["name"])
    display_title = (title or first_line)[:80].strip() or match["name"]
    anchors_json = ""
    if scope == "project":
        try:
            anchors = collect_reference_anchors(new_body, repo_root)
            if anchors:
                anchors_json = json.dumps(anchors, ensure_ascii=False)
        except Exception:
            anchors_json = ""
    extras = dict(meta)
    for key in PROVENANCE_FIELDS:
        extras.pop(key, None)
    # The replaced wording is NOT kept as ``superseded:``: the recall
    # injects the file's raw text, so carrying the old body would leave
    # the claim the person just corrected inside every later prompt.
    # The old value survives where the package records it — the audit
    # line and the undo journal. A superseded marker the file already
    # carried (from an earlier dedup merge) is left untouched.
    extras.pop("stale_hits", None)   # fresh text, fresh health signal
    if anchors_json:
        extras["anchors"] = anchors_json
    else:
        extras.pop("anchors", None)
    front = _compose_frontmatter(
        name=meta.get("name") or p.stem,
        description=description,
        created_at=_meta_int(meta, "created_at", 0) or now,
        updated_at=now,
        use_count=_meta_int(meta, "use_count", 0),
        memory_type=memory_type,
        body=new_body,
        superseded=" ".join(meta.get("superseded", "").split())[:160],
        domain=memory_text_domain(text),
        source=meta.get("source", source),
        learned_at=meta.get("learned_at", ""),
        extras=extras,
    )
    _atomic_write(p, front)
    _private_dir(p.parent)
    memory_dir = _memory_dir_for_scope(repo_root, scope)
    index_header = (_GLOBAL_INDEX_HEADER if scope == "user"
                    else _PROJECT_INDEX_HEADER)
    _remove_memory_index_line(memory_dir, p.name)
    _update_memory_index(
        memory_dir, memory_type=memory_type, title=display_title,
        filename=p.name, hook=description, header=index_header)
    for rec in list_typed_memories(repo_root, scope=scope):
        if rec["path"] == str(p):
            return rec
    return match


def _remove_memory_index_line(memory_dir: Path, filename: str) -> None:
    """Drop the MEMORY.md pointer line that references ``filename``."""
    index = memory_dir / "MEMORY.md"
    if not index.exists():
        return
    try:
        lines = index.read_text(encoding="utf-8").splitlines(keepends=True)
    except OSError:
        return
    kept = [ln for ln in lines if f"({filename})" not in ln]
    if len(kept) != len(lines):
        try:
            _atomic_write(index, "".join(kept))
        except OSError:
            pass


def delete_typed_memory(
    repo_root: Path | str, name_or_file: str, scope: str = "project",
) -> Path | None:
    """Delete a typed memory by name / slug / filename and remove its
    MEMORY.md pointer. ``scope="user"`` addresses the global store;
    ``"all"`` tries the project store first, then the global one.
    Returns the deleted path, or None if not found."""
    if scope == "all":
        return (delete_typed_memory(repo_root, name_or_file, scope="project")
                or delete_typed_memory(repo_root, name_or_file, scope="user"))
    scope = "user" if scope == "user" else "project"
    target = (name_or_file or "").strip().lower()
    if not target:
        return None
    memory_dir = _memory_dir_for_scope(repo_root, scope)
    match = None
    for rec in list_typed_memories(repo_root, scope=scope):
        if (rec["file"].lower() == target
                or rec["file"].lower() == target + ".md"
                or rec["name"].lower() == target
                or rec["name"].lower() == target.removesuffix(".md")):
            match = rec
            break
    if match is None:
        return None
    p = Path(match["path"])
    try:
        p.unlink()
    except OSError:
        return None
    _remove_memory_index_line(memory_dir, match["file"])
    return p


# Feedback/user entries get a larger cap and no age-based pruning because they
# encode deliberate corrections and identity/preferences. They remain bounded.
_PRUNE_PROTECTED: frozenset[str] = frozenset({"feedback", "user"})
_PRUNE_PROTECTION_FACTOR = 4
_PRUNE_DEFAULT_CAP = 25


def prune_memories(
    repo_root: Path | str,
    *,
    max_per_type: int = _PRUNE_DEFAULT_CAP,
    max_age_days: int | None = None,
    scope: str = "project",
) -> list[str]:
    """Cap prunable memory types via LRU decay; return deleted filenames.

    For each non-protected type, remove entries older than ``max_age_days``
    (when configured), then keep at most ``max_per_type`` entries. Relevance
    is ranked by updated_at first and use_count second: recall bumps keep
    frequently injected memories fresh, while ranking recency first means a
    just-written memory (use_count 1) always survives the prune that runs
    right after its save — with use_count first, a saturated store would
    evict every new memory immediately and fossilise. The ``stale_hits``
    rot counter breaks remaining ties: of two equally fresh entries the one
    whose code references rotted is evicted first. ``feedback`` and
    ``user`` types receive a larger cap and are exempt from age-based
    pruning; with ``scope="user"`` (the global store) EVERY type gets that
    protected treatment — global facts are deliberate, identity-grade.

    Neither exemption covers a memory the MODEL wrote (``source: agent``):
    those expire ``_AGENT_MEMORY_MAX_AGE_DAYS`` after they were last
    recalled, whatever their type and store, and lose the cap tiebreak to
    the user's own. The exemptions exist because the user meant it.

    Called after every write path (remember tool, /remember, auto-memory
    distill) so the store self-limits instead of growing unbounded and
    drowning BM25 recall in look-alikes. Operates on one store per call.
    """
    scope = "user" if scope == "user" else "project"
    now = int(time.time())
    cutoff = None
    if max_age_days is not None and max_age_days >= 0:
        cutoff = now - (max_age_days * 86_400)
    # Model-written memories carry their own deadline, independent of the
    # caller's setting and of the type exemptions: those exemptions exist
    # because a `feedback` or `user` fact is a deliberate correction from
    # the user, which is exactly what an invented one is not.
    agent_cutoff = now - (_AGENT_MEMORY_MAX_AGE_DAYS * 86_400)

    by_type: dict[str, list[dict]] = {}
    for rec in list_typed_memories(repo_root, scope=scope):
        by_type.setdefault(rec["type"], []).append(rec)

    def _expired(rec: dict, protected: bool) -> bool:
        updated = int(rec.get("updated_at", 0))
        if rec.get("source") == SOURCE_AGENT:
            return updated < agent_cutoff
        return cutoff is not None and not protected and updated < cutoff

    deleted: list[str] = []
    for mtype, recs in by_type.items():
        protected = scope == "user" or mtype in _PRUNE_PROTECTED
        type_cap = max_per_type * (_PRUNE_PROTECTION_FACTOR if protected else 1)
        stale = [rec for rec in recs if _expired(rec, protected)]
        stale_files = {rec["file"] for rec in stale}
        survivors = [rec for rec in recs if rec["file"] not in stale_files]
        survivors.sort(
            key=lambda r: (
                int(r.get("updated_at", 0)),
                int(r.get("use_count", 0)),
                -int(r.get("stale_hits", 0)),
                # Last tiebreak: between two memories the store values
                # equally, the user's own outlives the model's.
                r.get("source") != SOURCE_AGENT,
            ),
            reverse=True,
        )
        over_cap = survivors[max(type_cap, 0):]
        for rec in [*stale, *over_cap]:
            if delete_typed_memory(repo_root, rec["file"], scope=scope) is not None:
                deleted.append(rec["file"])
    return deleted


def record_memory_recall(
    repo_root: Path | str,
    filenames: list[str] | set[str],
    *,
    scope: str = "project",
) -> int:
    """Bump use_count + updated_at for the memory files actually injected
    into a prompt. Returns how many files were updated.

    Called by the prompt loader with the exact set of memory files it pulled
    into the External Memory block, so the LRU decay signal reflects real
    RECALL (what the agent actually saw), not just writes. ``scope="user"``
    addresses the global store. Only the injected files are rewritten, so
    the per-turn cost is bounded by the recall size, not the whole store.
    Best-effort: never raises.
    """
    wanted = {f for f in (filenames or []) if f and f != "MEMORY.md"}
    if not wanted:
        return 0
    memory_dir = _memory_dir_for_scope(repo_root, scope)
    if not memory_dir.is_dir():
        return 0
    now = int(time.time())
    updated = 0
    try:
        resolved_memory_dir = memory_dir.resolve()
    except OSError:
        return 0
    for fname in wanted:
        try:
            p = (resolved_memory_dir / fname).resolve()
            p.relative_to(resolved_memory_dir)
        except (OSError, ValueError):
            continue
        if not p.is_file():
            continue
        try:
            text = p.read_text(encoding="utf-8")
        except OSError:
            continue
        meta, body = _parse_frontmatter(text)
        mtype = meta.get("type") or _type_from_filename(fname) or "user"
        name = meta.get("name") or p.stem
        description = meta.get("description") or ""
        use_count = _meta_int(meta, "use_count", 0) + 1
        created_at = _meta_int(meta, "created_at", now) or now
        superseded = " ".join(meta.get("superseded", "").split())[:160]
        front = _compose_frontmatter(
            name=name, description=description, created_at=created_at,
            updated_at=now, use_count=use_count, memory_type=mtype,
            body=body.strip(), superseded=superseded,
            domain=memory_text_domain(text),
            # `source` is a field the composer owns, so `extras` skips it;
            # without carrying it forward here a single recall would erase
            # the provenance and hand the memory back its exemption.
            source=meta.get("source", ""),
            # Same trap, same reason. Recall is not learning: it must not
            # re-stamp, and it must not drop the stamp either.
            learned_at=meta.get("learned_at", ""),
            extras=meta,
        )
        try:
            _atomic_write(p, front)
            updated += 1
        except OSError:
            continue
    return updated


def record_stale_hits(
    repo_root: Path | str,
    filenames: list[str] | set[str],
    *,
    scope: str = "project",
) -> int:
    """Bump the ``stale_hits`` rot counter for memory files whose injected
    body referenced dead or drifted code. Returns how many were updated.

    Carries use_count/updated_at through unchanged: rot is a SEPARATE
    signal from recall, and the caller records the recall itself (a rotted
    memory was still injected, so it was still seen). Coupling the two
    inverted the decay — ``prune_memories`` orders survivors by
    ``updated_at`` and ``_expired`` tests the same field, so a memory
    citing ``path:line`` was queued for eviction the moment the cited line
    moved, while a memory vague enough to name no code could never rot and
    was refreshed on every recall. Since a memory written to CORRECT an
    earlier one is exactly the one that cites the code it corrects, the
    correction died first. The rot counter alone drives that preference
    now, as a tiebreak between equally fresh entries.

    Best-effort: never raises, and path-traversal filenames are ignored
    like in ``record_memory_recall``.
    """
    wanted = {f for f in (filenames or []) if f and f != "MEMORY.md"}
    if not wanted:
        return 0
    memory_dir = _memory_dir_for_scope(repo_root, scope)
    if not memory_dir.is_dir():
        return 0
    now = int(time.time())
    updated = 0
    try:
        resolved_memory_dir = memory_dir.resolve()
    except OSError:
        return 0
    for fname in wanted:
        try:
            p = (resolved_memory_dir / fname).resolve()
            p.relative_to(resolved_memory_dir)
        except (OSError, ValueError):
            continue
        if not p.is_file():
            continue
        try:
            text = p.read_text(encoding="utf-8")
            mtime = int(p.stat().st_mtime)
        except OSError:
            continue
        meta, body = _parse_frontmatter(text)
        extras = dict(meta)
        extras["stale_hits"] = str(_meta_int(meta, "stale_hits", 0) + 1)
        front = _compose_frontmatter(
            name=meta.get("name") or p.stem,
            description=meta.get("description") or "",
            created_at=_meta_int(meta, "created_at", mtime) or mtime,
            updated_at=_meta_int(meta, "updated_at", mtime) or mtime,
            use_count=_meta_int(meta, "use_count", 0),
            memory_type=meta.get("type") or _type_from_filename(fname) or "user",
            body=body.strip(),
            superseded=" ".join(meta.get("superseded", "").split())[:160],
            domain=memory_text_domain(text),
            source=meta.get("source", ""),
            learned_at=meta.get("learned_at", ""),
            extras=extras,
        )
        try:
            _atomic_write(p, front)
            updated += 1
        except OSError:
            continue
    return updated


# ---------------------------------------------------------------------------
# Memory enrichment: cross-links, stale-ref verification, recall helpers
# ---------------------------------------------------------------------------

_WIKILINK_RE = re.compile(r"\[\[([a-zA-Z0-9][a-zA-Z0-9_\-]*)\]\]")
# Detect "path[:line]" style references inside memory text so the agent can
# verify they still exist before quoting them. Avoid grabbing trivial words
# by requiring at least one slash OR a dotted file-like suffix.
_PATH_REF_RE = re.compile(
    r"(?:(?<=\s)|(?<=^)|(?<=`))"           # left boundary
    r"((?:[\w./\-]+/[\w./\-]+|[\w./\-]+\.[a-zA-Z]{1,5}))"
    r"(?::(\d+))?"                          # optional :line
    r"(?=[\s)\.,;'\"`]|$)"                   # right boundary
)


def _find_memory_file_by_name(memory_dir: Path, name: str) -> Path | None:
    """Locate ``<any-type>_<name>.md`` under the memory dir; first hit wins.

    We don't know the type prefix at link-resolution time, so we glob the
    four legal prefixes in deterministic priority order. Missing dir → None.
    """
    if not memory_dir.is_dir():
        return None
    for kind in ("feedback", "project", "reference", "user"):
        cand = memory_dir / f"{kind}_{name}.md"
        if cand.is_file():
            return cand
    # Fallback: bare ``<name>.md`` so externally-curated MEMORY.md entries
    # without a type prefix still resolve.
    flat = memory_dir / f"{name}.md"
    return flat if flat.is_file() else None


def resolve_wikilinks(text: str, memory_dir: Path) -> str:
    """Expand each ``[[name]]`` in ``text`` to a resolved markdown link.

    - ``[[X]]`` with an existing memory file → ``[X](file.md) — description``
    - ``[[X]]`` without a target → ``[[X]] (not yet written)``

    Idempotent for resolved links (we only touch the ``[[…]]`` syntax).
    """
    if not text or "[[" not in text:
        return text

    def _replace(m: re.Match) -> str:
        name = m.group(1)
        target = _find_memory_file_by_name(memory_dir, name)
        if target is None:
            return f"[[{name}]] (not yet written)"
        # Pull the description line from frontmatter for the inline hook.
        try:
            head = target.read_text(encoding="utf-8")[:400]
        except OSError:
            return f"[[{name}]] (unreadable)"
        desc = ""
        for line in head.splitlines():
            if line.lower().startswith("description:"):
                desc = line.split(":", 1)[1].strip().strip("\"'")
                break
        if desc:
            return f"[{name}]({target.name}) — {desc}"
        return f"[{name}]({target.name})"

    return _WIKILINK_RE.sub(_replace, text)


# Content-anchor tuning: anchors are the cited line's stripped text (short,
# so frontmatter stays one line per memory), drift is searched in a window
# around the cited line (code shifting a little must not flag), and the
# recall path caps its filesystem probes per memory (hot path — a handful
# of exists()/read_text() at most).
_ANCHOR_MAX_CHARS = 80
_ANCHOR_WINDOW = 20
_RECALL_REF_CHECK_CAP = 8


# A file suffix: a dot followed by 1-5 letters, at the very end.
_FILE_SUFFIX_RE = re.compile(r"\.[A-Za-z][A-Za-z0-9]{0,4}$")


def _looks_like_a_path(candidate: str) -> bool:
    """Whether a slash-bearing token is plausibly a filesystem path.

    The pattern accepted ANY token containing a slash. In a
    quantum-chemistry agent that is catastrophic on its own terms:
    `functional/basis/dispersion` is simply how a method is named, so
    every memory mentioning one was checked for a file that never
    existed and injected carrying "[stale: BP86/def2-TZVP/D3BJ no longer
    exists]". Measured on the live store: 2441 such hits against 2 real
    uses of that memory.

    The damage went past noise, because the rotted branch used to skip the
    recall bookkeeping entirely and freeze ``updated_at`` -- which is the
    field ``prune_memories`` sorts by. Narrowing what counts as a path
    removed one class of false verdict; the recall bump now runs for rotted
    entries too (see ``record_stale_hits``), which removes the mechanism.

    Two ways to qualify: a dotted final segment (``engine.py``,
    ``config.yaml``), or a prefix that actually exists on disk (which is
    how a directory reference like ``delfin/agent/`` still counts).
    Neither is satisfiable by a method string.
    """
    text = (candidate or "").rstrip("/")
    if not text:
        return False
    if _FILE_SUFFIX_RE.search(text.rsplit("/", 1)[-1]):
        return True
    try:
        return Path(text).exists()
    except OSError:
        return False


def _extract_path_refs(text: str) -> list[tuple[str, str, int | None]]:
    """``(ref, path_part, line)`` for every path-shaped reference in
    ``text`` (line is None without a ``:NN`` suffix). Applies the URL /
    version-tag / trivial-fragment filters shared by all ref checks."""
    out: list[tuple[str, str, int | None]] = []
    for match in _PATH_REF_RE.finditer(text or ""):
        ref = match.group(0)
        path_part = match.group(1)
        # Skip URL-like, version-y, or trivial fragments
        if "://" in path_part or path_part.startswith(("v", "V")) and path_part[1:2].isdigit():
            continue
        if "." not in path_part and "/" not in path_part:
            continue
        if not _looks_like_a_path(path_part):
            continue
        line_no: int | None = None
        if match.group(2):
            try:
                line_no = int(match.group(2))
            except ValueError:
                line_no = None
        out.append((ref, path_part, line_no))
    return out


def _resolve_ref_path(path_part: str, root: Path) -> Path:
    p = Path(path_part)
    return p if p.is_absolute() else root / path_part


def collect_reference_anchors(
    text: str,
    repo_root: Path | str,
    *,
    max_refs: int = _RECALL_REF_CHECK_CAP,
) -> dict[str, str]:
    """Map each ``path:line`` reference in ``text`` to a short content
    anchor — the cited line's stripped text (≤80 chars) — so a later recall
    can detect that the code MOVED even though the file still exists.

    Best-effort: refs without a line number, unreadable files and
    out-of-range lines are skipped; at most ``max_refs`` files are read.
    """
    root = Path(repo_root)
    anchors: dict[str, str] = {}
    checked = 0
    for ref, path_part, line_no in _extract_path_refs(text):
        if checked >= max_refs:
            break
        if line_no is None or ref in anchors:
            continue
        checked += 1
        candidate = _resolve_ref_path(path_part, root)
        try:
            lines = candidate.read_text(
                encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        if 1 <= line_no <= len(lines):
            anchor = lines[line_no - 1].strip()[:_ANCHOR_MAX_CHARS]
            if anchor:
                anchors[ref] = anchor
    return anchors


def _parse_anchors(meta: dict[str, str]) -> dict[str, str]:
    """Decode the JSON ``anchors:`` frontmatter mapping. Never raises."""
    raw = (meta or {}).get("anchors", "")
    if not raw:
        return {}
    try:
        loaded = json.loads(raw)
    except (ValueError, TypeError):
        return {}
    if not isinstance(loaded, dict):
        return {}
    return {str(k): str(v) for k, v in loaded.items()}


def find_stale_references(
    text: str,
    repo_root: Path | str,
    *,
    anchors: dict[str, str] | None = None,
    with_status: bool = False,
    max_checks: int | None = None,
) -> list:
    """Return the ``path[:line]`` references in ``text`` that no longer
    check out on disk.

    Two failure classes:
    - ``stale``   — the referenced path does not exist any more
    - ``drifted`` — the path exists, but the content anchor captured at
      save time (``anchors[ref]``) is no longer found within ±20 lines of
      the cited line (only refs that carry an anchor are drift-checked)

    By default returns the legacy flat list of bad refs (both classes);
    with ``with_status=True`` returns ``[(ref, status)]`` tuples instead.
    ``max_checks`` bounds the number of filesystem probes (the recall path
    passes a small cap). The check is conservative: only entries that
    *look* like paths (slash- or dot-shaped) are tested, so plain prose
    like "delete" or "method" is skipped.
    """
    root = Path(repo_root)
    results: list[tuple[str, str]] = []
    checked = 0
    for ref, path_part, line_no in _extract_path_refs(text):
        if max_checks is not None and checked >= max_checks:
            break
        checked += 1
        candidate = _resolve_ref_path(path_part, root)
        try:
            exists = candidate.exists()
        except OSError:
            exists = False
        if not exists:
            results.append((ref, "stale"))
            continue
        anchor = (anchors or {}).get(ref, "")
        if not anchor or line_no is None:
            continue
        try:
            lines = candidate.read_text(
                encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        lo = max(0, line_no - 1 - _ANCHOR_WINDOW)
        hi = min(len(lines), line_no + _ANCHOR_WINDOW)
        if not any(anchor in ln.strip() for ln in lines[lo:hi]):
            results.append((ref, "drifted"))
    if with_status:
        return results
    return [ref for ref, _status in results]


def recall_reference_notes(file_text: str, repo_root: Path | str) -> list[str]:
    """Inline health annotations for one memory file about to be injected
    into a prompt: one line per dead/drifted ``path[:line]`` reference in
    its body (content anchors from the frontmatter honoured). Empty list =
    healthy. Bounded to a handful of filesystem probes; never raises.
    """
    try:
        meta, body = _parse_frontmatter(file_text)
        statuses = find_stale_references(
            body, repo_root, anchors=_parse_anchors(meta),
            with_status=True, max_checks=_RECALL_REF_CHECK_CAP,
        )
        notes: list[str] = []
        for ref, status in statuses:
            if status == "drifted":
                notes.append(
                    f"[drifted: the cited code at {ref} has changed — "
                    "re-read it]")
            else:
                notes.append(
                    f"[stale: {ref} no longer exists — verify against the "
                    "current code before relying on this]")
        return notes
    except Exception:
        return []


def verify_typed_memories(repo_root: Path | str) -> list[dict]:
    """Walk every memory file under the project's memory dir and return a
    list of ``{file, stale_refs, drifted_refs}`` records for any file whose
    references no longer check out (``stale_refs`` = path gone,
    ``drifted_refs`` = path exists but the anchored line moved away).
    Empty list = everything still resolves.
    """
    memory_dir = _delfin_memory_dir(Path(repo_root))
    if not memory_dir.is_dir():
        return []
    results: list[dict] = []
    for p in sorted(memory_dir.glob("*.md")):
        if p.name == "MEMORY.md":
            continue
        try:
            text = p.read_text(encoding="utf-8")
        except OSError:
            continue
        meta, body = _parse_frontmatter(text)
        statuses = find_stale_references(
            body, repo_root, anchors=_parse_anchors(meta), with_status=True)
        stale = [ref for ref, status in statuses if status == "stale"]
        drifted = [ref for ref, status in statuses if status == "drifted"]
        if stale or drifted:
            results.append({
                "file": p.name,
                "stale_refs": stale,
                "drifted_refs": drifted,
            })
    return results
