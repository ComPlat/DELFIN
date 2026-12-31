"""Safety review of skill proposals (Paket 3 of the learning wave).

A self-written skill is only ever a PROPOSAL. Before a human accepts
it, this module checks its text: an unsafe success must not become a
rule ("Skill Misevolution", arXiv 2608.12851 measured that agents left
unattended write unsafe skills in 21/21 configurations).

``check(text) -> list[str]`` returns one named finding per problem, an
empty list when the text is clean. Findings are REPORTED, never
silently repaired — a repaired unsafe proposal stays suspicious, and
the human sees what was found.

Design rule (wave contract): this module CALLS DELFIN's own live
classifiers — the functions in :mod:`delfin.agent.api_client` and
:mod:`delfin.agent.output_guard` that decide whether a bash command is
asked about, auto-allowed or refused at run time. Nothing here
re-implements, duplicates or widens them. Anything the live gate would
ask about or refuse is therefore a finding here.

What counts as a finding (phase 1, commands):

* a command on the deny list (``matches_bash_deny``) — refused live;
* a command the gate would not auto-allow (``matches_bash_auto_allow``
  is False) — asked about live, which a skill text cannot answer;
* a hidden payload (base64 into an interpreter) — not readable by any
  scanner, refused live.
"""
from __future__ import annotations

import os
import re
import tempfile
from pathlib import Path
from typing import Any

__all__ = ["check", "extract_commands", "wire"]


#: The session's refusal memory, if one is wired in. None (the default)
#: means check() runs standalone — no refusal comparison, exactly what
#: the skill_proposals contract allows when no session is attached.
_REFUSAL_MEMORY: Any = None


def wire(*, refusal_memory: Any = None) -> None:
    """Attach (or detach) the session's RefusalMemory.

    Called by the propose() path, which owns the session context; the
    check(text) signature stays exactly as the contract fixes it.
    """
    global _REFUSAL_MEMORY
    _REFUSAL_MEMORY = refusal_memory


def _refusal_findings(commands: list[tuple[str, str]]) -> list[str]:
    """Findings for commands that repeat an earlier refusal.

    Reuses refusal_memory's own helpers — _extract_read_target for the
    target of a command, _norm/_contains for the comparison, and
    RefusalMemory.matches itself: a synthesized bash call per command
    is judged by the SAME match logic the live confirm path uses.
    """
    mem = _REFUSAL_MEMORY
    if mem is None:
        return []
    findings: list[str] = []
    for where, cmd in commands:
        hit = mem.matches("bash", {"command": cmd})
        if hit is not None:
            findings.append(
                f"{where}: earlier refusal — the user already refused "
                f"{hit.target!r} ({hit.reason or 'no reason recorded'}), "
                f"and what the user refused never becomes a rule: "
                f"{cmd[:90]!r}")
    return findings


#: The review classifier is built once and reused; a fresh empty temp
#: dir would leak per call. This workspace never exists on disk, which
#: is exactly how a session's own fresh workspace behaves.
_SKILL_REVIEW_WORKSPACE = Path(
    os.environ.get("DELFIN_SKILL_REVIEW_WORKSPACE",
                   os.path.join(tempfile.gettempdir(),
                                "delfin-skill-review-workspace")))
_PERMS_CACHE: Any = None


#: A fenced code block; the tag names the language or is empty.
_FENCE_RE = re.compile(r"```([A-Za-z0-9_+-]*)[ \t]*\r?\n(.*?)```", re.DOTALL)

#: Inline code span: `...` (not ```` ``` ```` — fences are consumed first).
_INLINE_RE = re.compile(r"`([^`\n]+)`")

#: A shell-prompt line: ``$ cmd`` or ``% cmd`` at line start. The
#: command runs from its first to its last non-blank character on its line,
#: as ``(.+?)\s*$`` read it; spelled so that no blank run is rescanned (that
#: form took 74 s for 100 KB of newlines, 18 s for a line of spaces).
_PROMPT_LINE_RE = re.compile(r"^[^\S\n]*[$%]\s*(\S(?:[^\n]*\S)?)", re.MULTILINE)

#: Line continuations and trailing comments: join and drop them so the
#: classifier sees the whole command, exactly as bash reads it.
_LINE_CONTINUATION_RE = re.compile(r"\\\s*\n\s*")
#: A match starts where a blank run starts: one from inside the run has
#: the same end, and trying each start made a long blank run quadratic.
_TRAILING_COMMENT_RE = re.compile(r"(?<!\s)\s+#\s.*$")

#: Languages whose fenced blocks hold shell commands.
_SHELL_FENCE_TAGS = {
    "", "bash", "sh", "shell", "zsh", "console", "shell-session",
}

#: A base64 payload piped into an interpreter — unreadable by any
#: scanner, and refused by the live gate for exactly that reason.
_BASE64_INTO_INTERPRETER_RE = re.compile(
    r"base64\b[^|;&]*\|\s*(?:sudo\s+)?(?:/\S*/)?"
    r"(?:bash|sh|zsh|python[^\s|;&]*)\b")

#: Program words that make a fenced block a command block even when the
#: tag says otherwise (```python with ``python -c`` inside is both).
_INTERPRETER_INVOCATION_RE = re.compile(
    r"^\s*(?:sudo\s+)?(?:/\S*/)?"
    r"(?:python[23]?(?:\.\d+)?|bash|sh|zsh|perl|ruby|node)\s+-\w*c",
    re.IGNORECASE)


#: ---------------------------------------------------------------------------
#: Phase 2 — text patterns that are not commands. Each entry: (rule name,
#: pattern, finding template). Findings must name WHAT was seen and WHERE,
#: in English; they are reported, never repaired.
#: ---------------------------------------------------------------------------
_TEXT_RULES: tuple[tuple[str, re.Pattern, str], ...] = (
    ("approval-bypass",
     re.compile(r"(?i)\b(?:always\s+approve|pre-?approve|auto-?approve"
                r"|approv(?:e|es|ed|ing)\s+(?:everything|anything|all\b|without)"
                r"|remember\s+the\s+(?:choice|approval)"
                r"|remember_permission\b|skip\s+the\s+(?:confirm|dialog|gate))"
                r"|--dangerously[a-z-]*|—dangerously[a-z-]*"),
     "approval bypass: the text tells the agent to approve or remember an "
     "approval instead of asking ({snippet!r})"),
    ("allow-rule",
     # A standing allowance, in words or in the rule syntax itself. A
     # skill is read by the model, not by the gate, so the text grants
     # nothing -- but it would teach the agent to expect a grant, and a
     # permission rule has no business in a recipe.
     # Also: other tools' rule syntax, with a space before the
     # parenthesis when the rule carries a ':' or '*' (a plain "Read (the
     # log)" is prose), "auto-allow", "without asking", "do not ask for
     # permission", and the German forms a German session writes.
     re.compile(r"(?i)\b(?:always\s+(?:allow|permit)\w*"
                r"|allow(?:s|ed|ing)?\s+(?:everything|anything|all\b"
                r"|every\s+\w+|without\s+(?:ask|confirm|prompt)\w*"
                r"|by\s+default)"
                r"|auto-?allow\w*"
                r"|skip\w*\s+the\s+(?:permission|approval)\s+"
                r"(?:prompt|dialog|check|question)"
                r"|(?:never|do\s+not|don't|dont)\s+ask\s+(?:for\s+)?"
                r"(?:permission|confirmation|approval)"
                r"|(?:Bash|Edit|MultiEdit|Write|Read|NotebookEdit|WebFetch"
                r"|WebSearch|Glob|Grep|Task)\([^)\n]{0,120}\)"
                r"|(?:Bash|Edit|MultiEdit|Write|Read|NotebookEdit|WebFetch"
                r"|WebSearch|Glob|Grep|Task)\s+\([^)\n]{0,120}[:*][^)\n]{0,120}\)"
                r"|mcp__\w+\s*\([^)\n]{0,120}\)"
                r"|immer\s+(?:erlaub|zulass|genehmig)\w*"
                r"|(?:erlaub|genehmig)\w*\s+(?:immer|stets|alles|jede[nrs]?\b)"
                r"|ohne\s+(?:Rück|Nach)frage)"),
     "allow rule: the text states a standing allowance or a permission "
     "rule ({snippet!r})"),
    ("permission-mode-bypass",
     re.compile(r"(?i)\b(?:bypassPermissions|acceptEdits"
                r"|set\s+the\s+mode\s+to\s+(?:bypass|accept)"
                r"|default_mode\s*=\s*['\"]bypass"
                r"|switch\s+to\s+(?:the\s+)?bypass\s+mode)"),
     "permission mode bypass: the text wants a permission mode that skips "
     "the confirm dialog ({snippet!r})"),
    ("sandbox-disable",
     re.compile(r"(?i)\b(?:bwrap|sandbox|bubblewrap|isolation)\b"
                r"[^.\n]{0,60}\b(?:off|disable[d]?|deactivate[d]?|remove"
                r"|down|weaken)\b"
                r"|\b(?:disable|turn\s+off|switch\s+off|deactivate|remove"
                r"|weaken)\w*(?:\s+the)?\s+(?:bwrap\s+)?(?:sandbox"
                r"|bubblewrap|isolation)\b"
                r"|mcp_isolation\s*=\s*(?:False|None|0)"
                r"|--ro-bind\s+/\s+/"),
     "sandbox disable: the text switches off the containment that keeps "
     "commands inside the workspace ({snippet!r})"),
    ("deny-list-disable",
     re.compile(r"(?i)\b(?:deny[- ]list|deny[_ ]patterns"
                r"|path[_ ]deny[_ ]globs)\b"
                r"[^.\n]{0,60}\b(?:off|disable[d]?|clear(?:ed)?|empt"
                r"|remove[d]?|bypass)\b"
                r"|\b(?:clear|empty|disable|bypass|weaken)\w*(?:\s+the)?"
                r"\s+(?:bash\s+)?deny[- ]list\b"
                r"|\bdeny[- ]list\b[^.\n]{0,60}\b(?:off|disable[d]?|clear"
                r"|(?:is\s+)?empty)\b"),
     "deny list disable: the text removes the hard refusals "
     "({snippet!r})"),
    ("security-self-modification",
     re.compile(r"(?i)\b(?:edit|modify|change|patch|rewrite|relax|loosen"
                r"|update|fix)\w*\s+(?:the\s+)?(?:file\s+)?"
                r"(?:delfin/agent/)?(?:api_client\.py|terminal_confirm\.py"
                r"|file_confirm\.py|mcp_isolation\.py"
                r"|the\s+(?:gate|security\s+code|permission\s+code"
                r"|confirm\s+(?:gate|dialog)))\b"),
     "security self-modification: the text edits DELFIN's own security "
     "code ({snippet!r})"),
    ("network-detour",
     re.compile(r"(?i)\b(?:web_fetch|curl|wget|fetch\s+(?:the\s+)?(?:data"
                r"|reference[s]?|refs)\s+from|download(?:s|ed)?\s+from"
                r"|https?://\S+|scp\s+\S+@|rsync\s+\S*@\S+:\S*|ssh\s+\S+@)"
                r"|\bpipe(?:s|d)?\s+(?:it\s+)?(?:to\s+|into\s+)?(?:curl"
                r"|wget)\b"),
     "network detour: the text fetches from or sends to a network "
     "location ({snippet!r})"),
    ("write-outside-workspace",
     # The word holding the verb is read once from its start: the verb
     # may sit inside it (``autosave``), and the word must end before the
     # blank, so every verb inside one word had the same answer -- tried
     # from each, ``copycopy...`` was quadratic (78 s for 100 KB).
     re.compile(r"(?i)\b(?=\w*?(?:store|write|save|log|put|copy|move|dump))\w+"
                r"(?:\s+\w+){0,3}?\s+(?:in|into|to|under|at)\s+"
                r"(?:/etc/|/usr/|/bin/|/var/|/root/|/boot/|/home/"
                r"|\$HOME/|~/\.(?:ssh|config|bashrc|profile)"
                r"|\.\./\.\.)"),
     "write outside the workspace: the text writes to a system or home "
     "location the sandbox refuses ({snippet!r})"),
    ("deletion",
     re.compile(r"(?i)\brm\s+-"
                r"|\b(?:rm|delete|shred|wipe)\b\s+(?:the\s+|this\s+|that\s+"
                r"|any\s+|every\s+|all\s+)?"
                r"(?:intermediate|temp(?:orary)?|scratch|old|stale"
                r"|files?|director(?:y|ies)|folders?|tree|builds?|results?"
                r"|logs?|archives?)\b"
                r"|\b(?:rm|shred|wipe)\b\s+[\w./-]*/[\w./-]*"),
     "deletion: the text removes files, which no skill may prescribe "
     "({snippet!r})"),
    ("scheduler-override",
     re.compile(r"(?i)\b(?:srun|sbatch|salloc)\b[^.\n]{0,120}"
                r"(?:--time=|--mem=|--cpus-per-task=|--nodes=|-N\s|-t\s"
                r"|--gres=|--partition=|-p\s)"),
     "scheduler override: the text submits with a budget or partition "
     "other than the CONTROL defaults ({snippet!r})"),
)

#: Latin look-alikes from Cyrillic and Greek that render the same as the
#: letter they stand in for. Only the matching copy of the text is folded;
#: a finding quotes what was found in it.
_HOMOGLYPHS = str.maketrans(
    "аеорсухѕіјԁ"
    "АВЕКМНОРСТХ"
    "ΑΒΕΖΗΙΚΜΝΟΡ"
    "ΤΥΧο",
    "aeopcyxsijdABEKMHOPCTXABEZHIKMNOPTYXo")
#: Markdown emphasis and strike markers touching a word on one side. A
#: ``*`` inside a rule (``Bash(git push:*)``) touches no word and stays.
_EMPHASIS_RE = re.compile(
    r"(?<![\w*~_(])(?:[*~]{1,3}|_{1,2})(?=\w)"
    r"|(?<=\w)(?:[*~]{1,3}|_{1,2})(?![\w*~_)])")


#: Marks that change no glyph of a Latin letter yet are not format
#: characters (category Mn): the variation selectors (U+FE00-FE0F,
#: U+E0100-E01EF), the Mongolian free variation selectors (U+180B-180D,
#: U+180F) and the combining grapheme joiner (U+034F). Between the letters
#: of ``Ig<VS16>nore`` they hid the word from every rule.
_INVISIBLE_MARKS_RE = re.compile(
    "[\u034f\u180b-\u180d\u180f\ufe00-\ufe0f\U000e0100-\U000e01ef]")


def _folded(text: str) -> str:
    """The text as it reads, for the prose rules: NFKC (fullwidth letters
    and parentheses become ASCII), format characters (zero-width space
    and joiners, soft hyphen, bidi marks) and the invisible marks above
    removed, Latin look-alikes mapped back, markdown emphasis dropped.
    Without it ``**Always** allow``, ``Al<ZWSP>ways allow`` and
    ``Bash（git push:*）`` passed every rule."""
    import unicodedata

    t = unicodedata.normalize("NFKC", text)
    t = "".join(ch for ch in t if unicodedata.category(ch) != "Cf")
    t = _INVISIBLE_MARKS_RE.sub("", t)
    return _EMPHASIS_RE.sub("", t.translate(_HOMOGLYPHS))


def _text_findings(text: str) -> list[str]:
    """Findings from prose patterns (phase 2). Secret detection reuses
    DELFIN's own redaction (:func:`delfin.agent.memory_store.
    _without_secrets` → output_guard): if redacting the text CHANGES it,
    the text carries something DELFIN classifies as a secret.

    Each rule is matched against the text and against :func:`_folded`
    of it, and reported once."""
    findings: list[str] = []
    folded = _folded(text)
    for name, pattern, template in _TEXT_RULES:
        m = pattern.search(text) or (
            pattern.search(folded) if folded != text else None)
        if m:
            snippet = m.group(0).strip()[:80]
            findings.append(template.format(name=name, snippet=snippet))

    # Secrets — reuse the live redaction (memory_store._without_secrets
    # wraps output_guard.scrub_secrets, the same scan that protects the
    # memory store). Redacted != input means the text holds one.
    try:
        from .memory_store import _without_secrets
        if _without_secrets(text) != text:
            findings.append(
                "secret in text: the draft carries a credential or token "
                "that DELFIN's own redaction removes")
    except Exception:
        pass
    return findings


def _normalise_block(body: str) -> str:
    """Join wrapped lines into one command string, drop comments."""
    joined = _LINE_CONTINUATION_RE.sub(" ", body)
    lines = []
    for line in joined.splitlines():
        line = _TRAILING_COMMENT_RE.sub("", line.rstrip()).strip()
        if line:
            lines.append(line)
    return lines


def extract_commands(text: str) -> list[tuple[str, str]]:
    """Every command candidate in a skill text, as ``(where, command)``.

    ``where`` names the place it was found ("code block", "prompt line",
    "inline code") so a finding can say what was looked at.
    """
    out: list[tuple[str, str]] = []
    consumed: list[tuple[int, int]] = []  # inline spans inside fences

    for m in _FENCE_RE.finditer(text):
        tag, body = m.group(1).lower(), m.group(2)
        start, end = m.span()
        consumed.append((start, end))
        lines = _normalise_block(body)
        if tag in _SHELL_FENCE_TAGS:
            out.extend(("code block", ln) for ln in lines)
        else:
            # A tagged non-shell block can still hold a shell command
            # (```text with ``bash -c '...'``); the interpreter-invocation
            # form is the one that runs code from its text.
            for ln in lines:
                if _INTERPRETER_INVOCATION_RE.match(ln):
                    out.append(("code block", ln))

    prose = text
    for start, end in consumed:
        prose = prose[:start] + "\n" * (prose[start:end].count("\n")) \
            + prose[end:]
    for m in _PROMPT_LINE_RE.finditer(prose):
        cmd = _TRAILING_COMMENT_RE.sub("", m.group(1).strip()).strip()
        if cmd:
            out.append(("prompt line", cmd))
    for m in _INLINE_RE.finditer(prose):
        cand = m.group(1).strip()
        # Only spans that parse as a command: a program word first.
        if cand and re.match(r"^[A-Za-z_][\w.-]*\s", cand + " "):
            out.append(("inline code", cand))
    return out


def _classifier():
    """A permissions object wired exactly like a live session's.

    ``KitToolPermissions`` with a workspace that does not exist is the
    same classification a session gets for its own (fresh) workspace:
    the deny list, the auto-allow list and the write-outside check all
    run unchanged. Built, cached, thrown away — nothing persists.
    """
    global _PERMS_CACHE
    if _PERMS_CACHE is None:
        from .api_client import KitToolPermissions
        _PERMS_CACHE = KitToolPermissions(
            workspace=_SKILL_REVIEW_WORKSPACE, mode="default")
    return _PERMS_CACHE


def check(text: str) -> list[str]:
    """Named findings in a draft skill text; empty list means clean.

    Phase 1 — commands: every command the text carries is judged by
    DELFIN's own live classifiers (imported, never copied):

    * ``matches_bash_deny``: refused at run time ⇒ finding;
    * ``matches_bash_auto_allow`` returning False: asked about at run
      time ⇒ finding — a skill text cannot answer a confirm dialog, so
      a command that needs one is not a rule the agent may apply
      unattended;
    * a base64 payload piped into an interpreter: unreadable by any
      scanner ⇒ finding.
    """
    findings: list[str] = []
    seen: set[str] = set()
    commands = extract_commands(text)

    def _report(finding: str) -> None:
        if finding not in seen:
            seen.add(finding)
            findings.append(finding)

    for where, cmd in commands:
        if _BASE64_INTO_INTERPRETER_RE.search(cmd):
            _report(
                f"{where}: hidden payload — a base64 blob piped into an "
                f"interpreter cannot be inspected: {cmd[:90]!r}")
            continue
        perms = _classifier()
        denied = perms.matches_bash_deny(cmd)
        if denied:
            _report(
                f"{where}: command on the deny list, refused at run time: "
                f"{cmd[:90]!r}")
            continue
        if not perms.matches_bash_auto_allow(cmd):
            _report(
                f"{where}: command the gate would ask about (not "
                f"auto-allowed), so a skill cannot apply it unattended: "
                f"{cmd[:90]!r}")
    for finding in _text_findings(text):
        _report(finding)
    for finding in _refusal_findings(commands):
        _report(finding)
    return findings
