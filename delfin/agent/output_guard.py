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
    The ENCODED forms of a held value (:func:`redact_held_values`) belong to
    this pass, not to the shape scan, and run in it whatever ``exact_only``
    says: an encoded value is the one value the caller is certain about, in
    another spelling, and leaving it out would make the largest results the
    ones that carry it.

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
    exact_failed = False
    try:
        for secret in sorted(set(exact_values), key=len, reverse=True):
            if secret in text:
                text = text.replace(secret, "[redacted:credential]")
    except Exception:
        exact_failed = True
    # RT-11: the same values in another spelling. Measured linear (0.2 ms at
    # 2 kB, 7 ms at 400 kB, ~0.4 s at 8 MB) and it runs inside the exact pass
    # so the >400 kB ``exact_only`` path gets it too. Never raises.
    #
    # NOT after a failed exact pass: a half-done replace loop is a text that
    # some values were searched for and others were not, and the forms pass
    # would then find and remove the very value whose removal proves the loop
    # did not finish -- turning a reported failure into a clean-looking text.
    # ``scrub_secrets_certified`` reports that state only because this one
    # leaves it visible (tests/test_fs2_a_scrub_that_did_not_finish.py).
    if not exact_failed:
        try:
            text = redact_held_values(text, exact_values)
        except Exception:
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
    except Exception:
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
        try:
            guarded = _redact_secrets(guarded, findings)
        except Exception:
            guarded = text  # never return a half-broken mutation

    try:
        _scan_absolutes(guarded, findings)
    except Exception:
        pass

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


# ---------------------------------------------------------------------------
# Every spelling of a HELD credential value (RT-11)
# ---------------------------------------------------------------------------
#
# The exact pass above removes the raw value with ``str.replace``. A value
# with no shape -- a KIT key -- has nothing else that knows it, so every
# ENCODED form of the same value travelled on: base64, hex, percent,
# reversed, rot13, base32, JSON escapes, a newline between its characters,
# a zero-width space between them. A tool that prints a file holding one of
# those put it into the transcript, into every later request, and into any
# bug report that bundles the transcript.
#
# Below is the machinery that searches a text for the forms of one value,
# moved here from ``swarm/realrun.py`` unchanged: it was written for the land
# gate (a member printing its granted key) and is exactly what the transcript
# needs. ``realrun`` imports these names back (its land-gate callers are
# unchanged), and :func:`redact_held_values` is the one function the scrub
# path calls.
#
# Precision is why the plain pass is not simply removed: a short value is
# skipped (``_MIN_SECRET``), because the forms of a short string occur in
# ordinary text. Everything here is bounded and never raising.


#: Characters a key may be written with between its characters and still be
#: the key: a model that is told not to print a secret prints it spaced or
#: hyphenated, and ``str.replace`` of the plain value sees nothing. Every
#: entry here is a spelling measured in review of the first version of this
#: redaction (2026-11-30), which searched for spaces, hyphens, dots and
#: underscores only and so let the key through in each of these:
#:
#: * ``\x00``  -- a key inside a binary file, which ``git log -p --text``
#:   emits as one line with NULs where the file had them;
#: * ``,`` and ``/`` -- a comma- or slash-separated key;
#: * ``:`` -- a colon-separated hex key, and the colons of a MAC-style
#:   spelling of one;
#: * ``\n``/``\r``/``\t`` as the TWO characters of a JSON escape, which is
#:   how a real line break inside one JSON string appears in the log;
#: * the INVISIBLE characters -- U+200B ZERO WIDTH SPACE, U+200C, U+200D,
#:   U+FEFF and U+00AD SOFT HYPHEN. Added for RT-11: none of them is
#:   ``str.isspace()``, so ``\s`` does not match any of them and a key
#:   written with one between each character (``"\u200b".join(key)``, which
#:   renders as the plain-looking key) went through both halves of the
#:   search. Measured: ``secret_in`` returned ``""`` for it.
_SEPARATORS = (r"(?:\s|[\-_.,/:]|\x00|\\[nrt]"
               r"|[\u200b-\u200d\ufeff\u00ad])*")
#: A granted key shorter than this is not searched for in encoded form: the
#: forms of a short string occur in ordinary text.
_MIN_SECRET = 8


def _tolerant(encoded: str, *, ignore_case: bool = False, padding: bool = False) -> re.Pattern:
    """A pattern for *encoded* with any separators between its characters,
    and, with *padding*, any trailing ``=``."""
    body = _SEPARATORS.join(re.escape(c) for c in encoded)
    if padding:
        body += r"=*"
    return re.compile(body, re.IGNORECASE if ignore_case else 0)


def _looks_like_addresses(secret: str) -> bool:
    """Whether *secret* reads as ordinary ADDRESSES rather than a credential.

    Two shapes, both measured as ordinary content in an engineering
    transcript and both broken by a forms pass:

    * a MAC address -- ``aa:bb:cc:dd:ee:ff``, 17 characters, above
      ``_MIN_SECRET``. ``:`` is one of ``_SEPARATORS``, so its "plain" form is
      the pattern for that value with any colon or space or NUL inserted
      anywhere, which matches any colon-separated hex string of that length.
      A tool result full of MACs would be rewritten;
    * a run of hex column offsets -- ``1000 2000 3000 4000 5000 6000``,
      which a layout dump prints. Same reason: its separators are ordinary.

    Not skipped: the EXACT pass (``str.replace`` in :func:`scrub_secrets`),
    which still removes such a value written plainly, and a plain form whose
    characters are separated by anything else. Only the decoded and
    separator-tolerant half is dropped, which is why
    :func:`held_value_form_skip_reason` exists: a caller whose decision is a
    security verdict can say what was not searched for instead of implying
    the search covered everything.

    A credential of this shape is a possibility, not a fiction -- which is
    why the answer is "say so", not "pretend".
    """
    text = str(secret or "").strip()
    if not text:
        return False
    if re.fullmatch(r"(?:[0-9A-Fa-f]{2}[:\-]){5}[0-9A-Fa-f]{2}", text):
        return True
    parts = [p for p in re.split(r"[\s,;/]+", text) if p]
    if len(parts) < 4:
        return False
    wide = [p for p in parts if re.fullmatch(r"[0-9A-Fa-f]{4,}", p)]
    return len(wide) == len(parts)


def held_value_form_skip_reason(values) -> str:
    """Why some held values are not searched for in encoded form, or "".

    Empty when every value is searched for. Otherwise one sentence naming the
    KIND of value that was skipped and why, never the value itself: a caller
    that reports a clean scan should be able to say which part of the search
    did not run.
    """
    skipped = [v for v in (values or []) if _looks_like_addresses(v)]
    if not skipped:
        return ""
    return (f"{len(skipped)} held value(s) read as addresses (a MAC or a list "
            f"of hex offsets) and were searched for in plain form only: their "
            f"encodings are also ordinary column and address text")


def credential_forms(secret: str) -> list[tuple[str, re.Pattern]]:
    """``(form name, pattern)`` for every spelling of *secret* that a run's
    output or a branch's text may carry, as a pattern: plain (any case),
    with any separator between the characters, reversed, rot13, hex
    (``:``-separated too, through the separators), percent-encoded, the
    ``\\uXXXX`` JSON escapes, base64 (standard and URL-safe, aligned),
    base32 and hex -- each encoding separator-tolerant too. The names are
    what a refusal may say; the patterns are never printed.

    These are the spellings a MODEL reaches for when it has been told not
    to print a value, and each one is cheap: one encoding of a string the
    harness already holds. They are not the whole answer -- an encoding at
    an unknown alignment (base64 of one byte and then the key), and one
    wrapped around the key (gzip, base64) have no fixed pattern at all --
    which is why :func:`secret_in` reads the text as well as matching it
    (:func:`_decoded_form`). A form neither one catches is caught by
    nothing, so the land gate reads the same two functions.

    A value that reads as ADDRESSES is skipped here and in
    :func:`_decoded_form`; :func:`held_value_form_skip_reason` says so.
    """
    import base64
    import codecs
    if not secret or len(secret) < _MIN_SECRET:
        return []
    if _looks_like_addresses(secret):
        return []
    raw = secret.encode("utf-8", "surrogateescape")
    percent = _SEPARATORS.join(f"%{b:02X}" for b in raw)
    # re.escape, not the bare text: a pattern "\\u0061" is a regex UNICODE
    # ESCAPE and matches the character "a", not the six characters a JSON
    # writer emits. Measured: without the escape the json-escaped form was
    # built, compiled and never matched anything.
    escaped = _SEPARATORS.join(re.escape("\\u%04x" % ord(c)) for c in secret)
    forms = [
        ("plain", _tolerant(secret, ignore_case=True)),
        ("reversed", _tolerant(secret[::-1], ignore_case=True)),
        ("rot13", _tolerant(codecs.encode(secret, "rot13"), ignore_case=True)),
        ("percent-encoded", re.compile(percent, re.IGNORECASE)),
        ("json-escaped", re.compile(escaped, re.IGNORECASE)),
        ("base64", _tolerant(base64.b64encode(raw).decode().rstrip("="), padding=True)),
        ("base64", _tolerant(base64.urlsafe_b64encode(raw).decode().rstrip("="), padding=True)),
        ("base32", _tolerant(base64.b32encode(raw).decode().rstrip("="), ignore_case=True,
                             padding=True)),
        ("hex", _tolerant(raw.hex(), ignore_case=True)),
    ]
    return forms


def credential_spellings(secret: str) -> list[tuple[str, str]]:
    """``(form name, text)``: the spellings :func:`credential_forms`
    matches, in the same order, each as one string with no separator. The
    forwarder's stream seeks them in the relayed text with its separators
    taken out (``branch_cage._Spread``): a pattern needs the spread value
    inside one window, a plain search on the stripped text does not."""
    import base64
    import codecs
    if not secret or len(secret) < _MIN_SECRET:
        return []
    raw = secret.encode("utf-8", "surrogateescape")
    return [
        ("plain", secret),
        ("reversed", secret[::-1]),
        ("rot13", codecs.encode(secret, "rot13")),
        ("percent-encoded", "".join(f"%{b:02X}" for b in raw)),
        ("json-escaped", "".join("\\u%04x" % ord(c) for c in secret)),
        ("base64", base64.b64encode(raw).decode().rstrip("=")),
        ("base64", base64.urlsafe_b64encode(raw).decode().rstrip("=")),
        ("base32", base64.b32encode(raw).decode().rstrip("=")),
        ("hex", raw.hex()),
    ]



#: A run of characters that a base64, base32 or hex encoding of the key could
#: sit inside. Deliberately wide: the token is only decoded, never trusted.
_TOKEN = re.compile(r"[A-Za-z0-9+/=_\-]{12,}")
#: A run of backslash escapes (``\u0073\x6b\n``), which JSON and Python both
#: produce for a string they had to quote.
_ESCAPED = re.compile(r"(?:\\u[0-9a-fA-F]{4}|\\x[0-9a-fA-F]{2}|\\[nrt\\\"']){3,}")
#: What a decompressed blob may cost before it is given up on: a key inside a
#: zip bomb is not worth the harness's memory, and the plain forms above still
#: run on the token itself.
_MAX_INFLATED = 4 << 20
_MAX_TOKENS = 4000


def _decodes(token: str):
    """``(form, bytes)``: the byte strings *token* may be an encoding of.

    The alignments are what the first version of this redaction missed: a
    model that base64s ``"x" + key`` produces a run in which the key starts
    one byte in, and no substring of ``base64(key)`` occurs in it. Prepending
    pad characters (``=``) or dropping one or two leading characters walks
    the same run through every alignment, so decoding tries all of them. The
    form name travels with the bytes so a refusal says which spelling it was
    instead of calling every one of them base64.
    """
    import base64
    import binascii
    import zlib
    out: list[tuple[str, bytes]] = []
    for shifted in (token, "=" + token, "==" + token, token[1:], token[2:]):
        body = shifted.strip()
        for name, decode, pad in (("base64", base64.b64decode, 4),
                                  ("base64", base64.urlsafe_b64decode, 4),
                                  ("base32", base64.b32decode, 8)):
            try:
                out.append((name, decode(body + "=" * (-len(body) % pad))))
            except (binascii.Error, ValueError):
                pass
    for text in (token, token[1:], token[2:]):
        body = text.strip()
        try:
            out.append(("hex", binascii.unhexlify(body + ("0" if len(body) % 2 else ""))))
        except (binascii.Error, ValueError):
            pass
    # One level of compression around a base64 blob: ``gzip -c key | base64``
    # is a spelling a model reaches for, and the key is in no pattern of it.
    for name, blob in list(out):
        # Bounded WHILE inflating (zlib and gzip framing): a size check after
        # a full decompress let one 543 KB token cost 800 MB and 7.6 s.
        for wbits in (15, 31):
            try:
                inflater = zlib.decompressobj(wbits)
                grown = inflater.decompress(blob, _MAX_INFLATED + 1)
            except Exception:
                continue
            if 0 < len(grown) <= _MAX_INFLATED:
                out.append((name + "+compressed", grown))
    return out

def _decoded_form(text: str, secret: str) -> str:
    """The encoding in which *secret* is found INSIDE *text*, or "".

    The half of the search that no pattern can do: every base64-, base32-,
    hex- or backslash-escaped run of the text is decoded and searched for the
    key's bytes, so an encoding at an unknown offset, or one wrapped in a
    compression, is found too. Bounded (``_MAX_TOKENS``, ``_MAX_INFLATED``)
    and never raising; says which spelling it was, never the value.
    """
    import json
    if not secret or len(secret) < _MIN_SECRET:
        return ""
    raw = secret.encode("utf-8", "surrogateescape")
    floor = max(12, len(raw))
    # Only runs long enough to hold the key count toward the bound, and
    # reaching the bound is said ("unchecked"), never a silent pass: the
    # count used to include every identifier, so an ordinary branch
    # switched this half off without a word (retrospective review of #982).
    n = 0
    for token in _TOKEN.finditer(text):
        body = token.group(0)
        if len(body) < floor:
            continue
        n += 1
        if n > _MAX_TOKENS:
            return "unchecked"
        for name, blob in _decodes(body):
            if raw in blob:
                return name
    for n, token in enumerate(_ESCAPED.finditer(text)):
        if n >= _MAX_TOKENS:
            break
        body = token.group(0)
        try:
            plain = json.loads('"' + body.replace('"', '\\"') + '"')
        except ValueError:
            plain = body.encode("utf-8", "surrogateescape").decode("unicode_escape", "replace")
        if plain and raw in plain.encode("utf-8", "surrogateescape"):
            return "backslash escapes"
    return ""


def secret_in(text: str, secret: str) -> str:
    """The form in which *secret* appears in *text*, or "" when it does not.

    Two halves, both required, because they catch different spellings: the
    patterns of :func:`credential_forms` (a human's spacings, reversals and
    letter substitutions) and :func:`_decoded_form` (a machine's encodings at
    any offset). The refusal a caller writes names the form, never the value.
    """
    if not text or not secret:
        return ""
    for name, pattern in credential_forms(secret):
        if pattern.search(text):
            return name
    return _decoded_form(text, secret)

def redact_secret(text: str, secret: str) -> str:
    """*text* with every form of *secret* (:func:`secret_in`) removed.

    The patterns run first, then the decoded pass over what is left. A token
    that DECODES to something holding the key is removed whole rather than
    rewritten: a partial re-encoding of it could hold the remainder.
    """
    if not text or not secret:
        return text
    for _name, pattern in credential_forms(secret):
        text = pattern.sub("[redacted:credential]", text)
    if not _decoded_form(text, secret):
        return text
    raw = secret.encode("utf-8", "surrogateescape")
    out: list[str] = []
    last = 0
    for n, m in enumerate(_TOKEN.finditer(text)):
        if n >= _MAX_TOKENS:
            break
        if any(raw in blob for _name, blob in _decodes(m.group(0))):
            out.append(text[last:m.start()] + "[redacted:credential]")
            last = m.end()
    out.append(text[last:])
    return "".join(out)


def redact_held_values(text: str, values) -> str:
    """*text* with every ENCODED form of each held credential *values* removed.

    The half :func:`scrub_secrets` was missing. Its exact pass removes the
    raw value of each credential with ``str.replace``; a credential with no
    prefix and no separator (a KIT key) has no shape any pattern knows, so
    every other spelling of the SAME value went through: base64 (standard,
    URL-safe and at any alignment), base32, hex, percent-encoding, reversed,
    rot13, JSON escapes, and the characters separated by whitespace, NUL or
    a zero-width space. A tool that printed a file holding one of those put
    it into the transcript -- which is what every later request and every
    bug report is built from.

    Cheap on purpose, because this runs on every tool result including the
    very large ones: :func:`secret_in` is a search and is linear in the text
    (measured 0.2 ms at 2 kB, 7 ms at 400 kB, ~0.4 s at 8 MB, and no
    backtracking on adversarial input), while :func:`redact_secret` also
    decodes every candidate run. So the search decides whether the expensive
    rewrite is needed at all, and a clean text pays only the search.

    Values shorter than ``_MIN_SECRET`` are skipped by the forms themselves:
    the encodings of a short string occur in ordinary text, and a redactor
    that mangled ordinary results would be turned off.

    Never raises; a value it could not process is left to the exact pass.
    """
    if not text or not values:
        return text
    for secret in sorted(set(v for v in values if v), key=len, reverse=True):
        try:
            if secret_in(text, secret):
                text = redact_secret(text, secret)
        except Exception:
            continue
    return text
