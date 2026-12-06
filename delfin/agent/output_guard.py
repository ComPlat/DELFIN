"""Output guardrail stage for the FINAL agent answer.

Every serious agent framework runs a guard stage over the finished answer
before it is stored/forwarded; until now DELFIN's verify_guard-style
scanners were dashboard-only and nothing inspected the final text in the
engine itself.  This module is that stage: a small ordered pipeline of
checks over the complete answer text.

Checks (each individually fault-isolated — a crashing check never breaks
the answer):

1. SECRET REDACTION (mutating).  High-precision patterns for credential
   material — AWS access keys, PEM private-key blocks, GitHub / Slack
   tokens, ``Bearer`` header tokens, and generic ``api_key/token/password``
   assignments whose value looks high-entropy.  The sensitive substring is
   replaced by ``[redacted:<kind>]`` and a finding is recorded.  Precision
   over recall: ordinary hex content hashes (git SHAs, sha256 sums), DOIs
   and chemical formula strings (SMILES) must NEVER be touched — they carry
   no assignment/prefix context, and pure-hex values of hash length are
   explicitly excluded even inside assignments.

2. ABSOLUTE-CERTAINTY SCAN (non-mutating, telemetry only).  Sentences
   claiming absolute certainty ("guaranteed", "definitely", "cannot fail",
   "100% sicher") are recorded as findings, capped at 3.  The integrity
   contract governs behaviour; this is observability.

Configuration lives under settings ``agent.output_guard``:
``{"enabled": true, "redact_secrets": true}`` (both default True).
Reading settings never raises.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field


@dataclass
class GuardResult:
    text: str
    findings: list = field(default_factory=list)
    changed: bool = False


# ---------------------------------------------------------------------------
# Secret patterns (precision over recall)
# ---------------------------------------------------------------------------

# Full PEM block (BEGIN..END) — non-greedy so it stops at the first END.
_PRIVATE_KEY_BLOCK = re.compile(
    r"-----BEGIN [A-Z ]*PRIVATE KEY-----"
    r".*?"
    r"-----END [A-Z ]*PRIVATE KEY-----",
    re.DOTALL,
)

# Dangling header (stream cut off before END): header plus following
# base64 runs of PEM line length (>= 40 chars) only — ordinary prose words
# after a stray header are never swallowed.
_PRIVATE_KEY_DANGLING = re.compile(
    r"-----BEGIN [A-Z ]*PRIVATE KEY-----(?:\s*[A-Za-z0-9+/=]{40,})*"
)

_AWS_ACCESS_KEY = re.compile(r"\bAKIA[0-9A-Z]{16}\b")

_GITHUB_TOKEN = re.compile(
    r"\b(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})\b"
)

_SLACK_TOKEN = re.compile(r"\bxox[bpars]-[A-Za-z0-9\-]{10,}\b")

# Provider API keys in their own vendor-prefixed shape. The assignment
# rule below only fires when a KEY NAME precedes the value, so a key that
# simply appears in a traceback, a curl echo or an error body -- which is
# how one actually leaks -- matched nothing at all. The vendor prefixes
# are specific enough to need no entropy check: nothing else looks like
# them. Anthropic is first because it is the one this project ships with.
_PROVIDER_API_KEY = re.compile(
    r"\b(?:"
    r"sk-ant-[A-Za-z0-9\-_]{16,}"        # Anthropic
    r"|sk-proj-[A-Za-z0-9\-_]{16,}"      # OpenAI project
    r"|sk-[A-Za-z0-9]{32,}"              # OpenAI classic / compatible
    r"|sk-[A-Za-z0-9_\-]{20,31}"         # LiteLLM virtual keys (KIT toolbox)
    r"|AIza[0-9A-Za-z\-_]{30,}"          # Google
    r"|hf_[A-Za-z0-9]{20,}"              # Hugging Face
    r")\b"
)

# ``Bearer <token>`` in headers: only the token part is redacted, and only
# when the candidate passes the high-entropy validation below (so prose
# like "Bearer authentication requires ..." is never touched).
_BEARER_TOKEN = re.compile(r"(?i)\bbearer\s+([A-Za-z0-9._\-+/=]{16,})")

# Generic ``api_key/token/password = <value>`` assignments.  The key name
# anchors the match — bare high-entropy strings in prose never match, which
# is what keeps git SHAs, DOIs and SMILES safe.
_ASSIGNMENT = re.compile(
    # A lookbehind, not \b: in OPENAI_API_KEY the character before "API"
    # is an underscore, which IS a word character, so the boundary never
    # matched and every PROVIDER_API_KEY=... assignment -- the commonest
    # shape there is -- went unredacted. "not preceded by a letter or
    # digit" keeps the same protection against matching inside a longer
    # word while allowing the underscore-separated prefix.
    r"(?i)(?<![A-Za-z0-9])("
    r"api[_-]?key|apikey|access[_-]?key|secret[_-]?key|client[_-]?secret|"
    r"auth[_-]?token|token|password|passwd|secret"
    r")\b[\"']?\s*[:=]\s*[\"']?"
    r"([A-Za-z0-9+/=_.\-]{16,})"
)

# A password inside a URL (``scheme://user:password@host``) and a .netrc
# line (``machine h login u password p``). Neither has a key name the
# assignment rule anchors on; both were missed (security review 2026-09-16).
_URL_PASSWORD = re.compile(r"(?i)\b[a-z][a-z0-9+.\-]*://[^/\s:@]+:([^@\s/]{3,})@")
_NETRC_PASSWORD = re.compile(r"(?i)\bpassword\s+(\S{3,})")

# Pure-hex strings of standard digest lengths are content hashes
# (md5 / git sha1 / sha256), not credentials.
_HEX_DIGEST_LENGTHS = (32, 40, 64)


def _plausible_secret(value: str) -> bool:
    """True when ``value`` looks like real credential material: long enough,
    mixed character classes, not a content hash, not a placeholder."""
    if len(value) < 16:
        return False
    if value.startswith("[redacted:"):
        return False
    classes = sum((
        any(c.islower() for c in value),
        any(c.isupper() for c in value),
        any(c.isdigit() for c in value),
    ))
    if classes < 2:
        return False
    if (len(value) in _HEX_DIGEST_LENGTHS
            and re.fullmatch(r"[0-9a-fA-F]+", value)):
        return False
    if len(set(value)) < 6:            # aaaa..., 1212... placeholders
        return False
    return True


def _redact(text: str, pattern: re.Pattern, kind: str, findings: list,
            *, group: int = 0, validate: bool = False) -> str:
    """Replace each match (or match ``group``) with ``[redacted:<kind>]``,
    recording one finding per redaction."""

    def repl(m: re.Match) -> str:
        whole = m.group(0)
        if group == 0:
            findings.append({"check": "secret_redaction", "detail": kind})
            return f"[redacted:{kind}]"
        candidate = m.group(group)
        if validate and not _plausible_secret(candidate):
            return whole
        findings.append({"check": "secret_redaction", "detail": kind})
        s, e = m.span(group)
        base = m.start(0)
        return (whole[: s - base]
                + f"[redacted:{kind}]"
                + whole[e - base:])

    return pattern.sub(repl, text)


# Ordered pipeline: specific prefixes before the generic assignment check so
# each redaction carries the most precise kind (and is not re-matched).
_SECRET_CHECKS: list[tuple[re.Pattern, str, int, bool]] = [
    (_PRIVATE_KEY_BLOCK, "private-key", 0, False),
    (_PRIVATE_KEY_DANGLING, "private-key", 0, False),
    (_AWS_ACCESS_KEY, "aws-access-key", 0, False),
    (_GITHUB_TOKEN, "github-token", 0, False),
    (_SLACK_TOKEN, "slack-token", 0, False),
    (_PROVIDER_API_KEY, "provider-api-key", 0, False),
    (_BEARER_TOKEN, "bearer-token", 1, True),
    (_ASSIGNMENT, "credential-assignment", 2, True),
    (_URL_PASSWORD, "url-password", 1, False),
    (_NETRC_PASSWORD, "netrc-password", 1, False),
]


def _redact_secrets(text: str, findings: list,
                    *, failed: "list[str] | None" = None) -> str:
    """Every shape pass over ``text``. A pass that raises is skipped.

    ``failed`` (optional): the ``kind`` of each pass that raised is
    appended to it. Without it the result is indistinguishable from a
    complete scan, so a caller whose decision must be fail-closed cannot
    tell a clean text from one whose scan did not finish. Default None
    keeps the behaviour byte for byte.
    """
    for pattern, kind, group, validate in _SECRET_CHECKS:
        try:
            text = _redact(text, pattern, kind, findings,
                           group=group, validate=validate)
        except Exception:
            if failed is not None:
                failed.append(kind)
            continue
    return text


def scrub_secrets(text: str, *, exact_only: bool = False,
                  exact_values: "list[str] | tuple[()] | None" = None) -> str:
    """``text`` without any credential DELFIN holds and without anything
    shaped like one, for text that is KEPT (memory) or PASSED ON (another
    session's inbox, a tool result in the transcript).

    Exact values first: a KIT key has no recognisable prefix, so the shape
    checks alone let it through.

    ``exact_only`` removes only the exact values of the credentials DELFIN
    holds and skips the pattern scan. It exists for a caller that must not
    run the (super-linear) regex scan on a very large text but still cannot
    let the one value it is certain about through: the exact-value pass is
    a handful of ``str.replace`` calls and is bounded by the text length.

    ``exact_values`` (OT2): the held-credential values resolved ONCE by a
    caller that scrubs many texts in a row (e.g. the OTLP export resolves
    them once per export instead of once per span). Pass a list to use
    exactly those values — the lookup (file + keyring + env, see
    ``web_tools._known_secret_values``) is then skipped; pass an EMPTY
    tuple to request "no exact pass" explicitly (the degraded shape that
    today results from the lookup raising — the pattern scan still runs).
    The default ``None`` keeps the per-call lookup: default behaviour is
    unchanged, byte for byte.
    Never raises; returns the input when scrubbing itself fails.
    """
    if not text:
        return text
    if exact_values is None:
        try:
            from .web_tools import _known_secret_values
            exact_values = _known_secret_values()
        except Exception:
            exact_values = ()
    try:
        for secret in sorted(set(exact_values), key=len, reverse=True):
            if secret in text:
                text = text.replace(secret, "[redacted:credential]")
    except Exception:  # fail-closed: the decision caller uses scrub_secrets_certified, which withholds on failure; this function only promises never to raise
        pass
    if exact_only:
        return text
    try:
        return _redact_secrets(text, [])
    except Exception:
        return text


WITHHELD = "[redaction could not be certified -- text withheld]"


def scrub_secrets_certified(
        text: str, *, exact_only: bool = False,
        exact_values: "list[str] | tuple[()] | None" = None,
) -> "tuple[str, bool]":
    """Scrubbed text for a caller whose verdict is a SECURITY decision.

    Input: as :func:`scrub_secrets`. Output: ``(value, certified)`` --
    either ``(scrubbed, True)``, or ``(WITHHELD, False)`` when any pass
    did not run to completion. The text itself is never returned
    unscrubbed: a flag beside the raw value only helps a caller that
    reads it, and the FS1 invariant is that no function hands back the
    text it was scrubbing when the scrub failed.

    Not certified means one of:

    * a credential store could not be READ, so the exact values it holds
      are unknown and none of them was removed -- the worst case, because
      a KIT key carries no prefix and no separator, so no shape pass can
      catch it. A store that is merely ABSENT is not this case: holding no
      credentials is a complete answer, and treating it as a failure would
      withhold every tool result on a machine that never had a store;
    * the held-credential lookup raised;
    * the exact-replace loop raised part way, leaving the text HALF
      scrubbed; or
    * a shape pass raised, leaving a whole class of secret unexamined.

    Why this stands beside :func:`scrub_secrets` instead of replacing it:
    that function promises never to raise and to return the input when
    scrubbing fails, and callers that merely PASS content on depend on
    it -- withholding every tool result while a keyring is locked would
    end an unattended run. A caller whose verdict decides whether a value
    is printed cannot use "unchanged", because unchanged means both "no
    secret present" and "the scan never finished". Those callers ask here.
    """
    if not text:
        return text, True
    certified = True
    if exact_values is None:
        try:
            from .web_tools import (_known_secret_values,
                                    _secret_lookup_complete)
            exact_values = _known_secret_values()
            certified = _secret_lookup_complete()
        except Exception:
            exact_values = ()
            certified = False
    scrubbed = scrub_secrets(text, exact_only=exact_only,
                             exact_values=exact_values)
    if not certified:
        return WITHHELD, False
    # The exact pass and the shape passes are both idempotent, so running
    # them once more over the already-scrubbed text reports whether they
    # COMPLETE without changing the answer. That is the only way to learn
    # it without a second copy of the redaction logic, and two copies of a
    # scrubber drift.
    try:
        for secret in sorted(set(exact_values), key=len, reverse=True):
            if secret in scrubbed:
                raise RuntimeError("an exact value survived the pass")
    except Exception:
        return WITHHELD, False
    if exact_only:
        return scrubbed, True
    failed: list[str] = []
    try:
        _redact_secrets(scrubbed, [], failed=failed)
    except Exception:
        return WITHHELD, False
    if failed:
        return WITHHELD, False
    return scrubbed, True


# ---------------------------------------------------------------------------
# Absolute-certainty scan (telemetry only)
# ---------------------------------------------------------------------------

_ABSOLUTE = re.compile(
    r"(?i)\b(?:"
    r"guaranteed|definitely|cannot\s+fail|can'?t\s+fail|never\s+fails|"
    r"always\s+works|garantiert|"
    r"100\s*%\s*(?:sicher|sure|certain)"
    r")\b"
)

_MAX_ABSOLUTE_FINDINGS = 3


def _scan_absolutes(text: str, findings: list) -> None:
    count = 0
    for sentence in re.split(r"(?<=[.!?])\s+|\n+", text):
        if count >= _MAX_ABSOLUTE_FINDINGS:
            break
        if sentence and _ABSOLUTE.search(sentence):
            findings.append({
                "check": "absolute_certainty",
                "detail": sentence.strip()[:120],
            })
            count += 1


# ---------------------------------------------------------------------------
# Config + pipeline entry point
# ---------------------------------------------------------------------------

def _load_config() -> dict:
    """Settings ``agent.output_guard`` as a dict; never raises."""
    try:
        from delfin.user_settings import load_settings
        agent_cfg = (load_settings() or {}).get("agent", {}) or {}
        cfg = agent_cfg.get("output_guard", {}) or {}
        if isinstance(cfg, dict):
            return cfg
    except Exception:  # best-effort: falls back to the defaults, and the defaults are the guarded ones
        pass
    return {}


def run_output_guards(text: str, *, config: dict | None = None) -> GuardResult:
    """Run the ordered guard pipeline over the final answer ``text``.

    Returns the (possibly redacted) text plus all findings.  ``changed`` is
    True only when the text was mutated (i.e. redactions happened) — the
    absolute-certainty scan never mutates.
    """
    if not text:
        return GuardResult(text=text or "")

    if config is None:
        config = _load_config()
    if not isinstance(config, dict):
        config = {}
    if not config.get("enabled", True):
        return GuardResult(text=text)

    findings: list[dict] = []
    guarded = text

    if config.get("redact_secrets", True):
        failed: list = []
        try:
            guarded = _redact_secrets(guarded, findings, failed=failed)
        except Exception as exc:  # fail-closed: the fallback is WITHHELD plus a finding, i.e. the answer is not released
            # The redactor did not run at all. Returning ``text`` here
            # put the FINAL ANSWER into the transcript unredacted -- the
            # one outcome a guard on the way out cannot have. Withheld
            # text is what a caller can act on; ``changed`` is then True,
            # so the engine stores the marker instead of the raw answer.
            return GuardResult(
                text=WITHHELD, findings=findings + [{
                    "check": "secret_redaction_failed",
                    "detail": f"{type(exc).__name__}: the shape scan did "
                              "not run, so the answer is withheld"}],
                changed=True)
        if failed:
            # Passes that raised examined nothing, so a whole class of
            # secret was never looked for. Returning the partly scrubbed
            # text would report "clean" about a class nobody scanned; the
            # answer is withheld instead, as scrub_secrets_certified does
            # for a decision caller. The kinds are named, never the text.
            return GuardResult(
                text=WITHHELD, findings=findings + [{
                    "check": "secret_redaction_failed",
                    "detail": "pass(es) did not run: "
                              + ", ".join(sorted(set(failed)))}],
                changed=True)

    try:
        _scan_absolutes(guarded, findings)
    except Exception as exc:
        # Report-only scanner, but a silent skip made "no absolute claim"
        # and "the scan did not run" the same answer.
        findings.append({
            "check": "absolute_certainty_unscanned",
            "detail": f"{type(exc).__name__}: the scan did not run"})

    return GuardResult(text=guarded, findings=findings,
                       changed=guarded != text)


#: A path that points inside somebody's home directory. Three layouts:
#: Linux, macOS, and the parallel filesystems that put a site prefix in
#: front of it (``/pfs/<store>/home/<group>/<account>``).
_HOME_PATH_RE = re.compile(
    r"(?:/home/|/Users/|/pfs/[\w.\-]+/home/)[\w.\-]+(?:/[\w.\-]+)*"
)

#: Below this, a name is not distinctive enough to be worth refusing over.
#: "ab" as an account would match half the prose ever written; the real
#: ones on a cluster are longer than this by a wide margin.
_MIN_IDENTIFYING = 4


def home_paths_in(text: str, *, home: str = "", account: str = "",
                  host: str = "") -> list[str]:
    """Every home path, account name or machine name in *text*.

    Written for the one place where this matters: text that leaves for a
    public repository. A path relative to the repository root says the
    same thing about the code and nothing at all about who ran it.

    ``home``/``account``/``host`` are passed in rather than read here, so
    the caller decides whose identity is being protected and the function
    stays testable without a home directory. A name already contained in
    a path that was found is not reported twice -- one finding per thing.
    """
    s = str(text or "")
    if not s:
        return []
    hits: list[str] = [m.group(0) for m in _HOME_PATH_RE.finditer(s)]
    root = str(home or "").rstrip("/")
    if len(root) >= _MIN_IDENTIFYING and root in s and \
            not any(root in h for h in hits):
        hits.append(root)
    for name in (account, host):
        n = str(name or "")
        if len(n) < _MIN_IDENTIFYING or any(n in h for h in hits):
            continue
        if re.search(rf"(?<![\w.\-]){re.escape(n)}(?![\w\-])", s):
            hits.append(n)
    return hits
