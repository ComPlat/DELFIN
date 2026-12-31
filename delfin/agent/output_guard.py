"""Output guardrail stage for the FINAL agent answer.

Every serious agent framework runs a guard stage over the finished answer
before it is stored/forwarded; until now DELFIN's verify_guard-style
scanners were dashboard-only and nothing inspected the final text in the
engine itself.  This module is that stage: a small ordered pipeline of
checks over the complete answer text.

Checks (each individually fault-isolated — a crashing check never breaks
the answer):

1. SECRET REDACTION (mutating).  High-precision patterns for credential
   material — AWS access keys, PEM private-key blocks, GitHub / GitLab /
   Slack tokens, ``Bearer`` header tokens, bare JSON Web Tokens, generic
   ``api_key/token/password`` assignments whose value looks high-entropy,
   and short ``password=/passwd:/pwd=`` values a person chose.  The sensitive substring is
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

# The vendor-prefixed shapes below match a token that sits INSIDE a word
# as well: a ``\b`` on either side missed ``tool_ghp_...``, ``abcAKIA...``,
# ``éghp_...`` and ``ghp_..._x`` (a word character on both sides is no word
# boundary), which is how a key glued into an identifier, a file name or a
# log field comes back. So no rule asks for a boundary at the token's start,
# and none at its end: the body is read to where its alphabet stops (the
# scan runs the old spellings first, see ``_AT_A_BOUNDARY``). Each
# stays linear in the text: a start is a literal prefix, and from a start
# the body either runs to the end of its run (the match, after which the
# scan resumes behind it) or fails on a run shorter than its minimum.
#
# AKIA is a long-term access key id, ASIA the temporary one STS issues
# (same 20-character shape). Not followed by another id character: a
# longer upper-case run is not an id of this length.
_AWS_ACCESS_KEY = re.compile(r"(?:AKIA|ASIA)[0-9A-Z]{16}(?![0-9A-Z])")

_GITHUB_TOKEN = re.compile(
    r"gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}"
)

_SLACK_TOKEN = re.compile(r"xox[bpars]-[A-Za-z0-9\-]{10,}")

# GitLab tokens carry a type prefix: personal / project / group access
# (glpat-), deploy (gldt-), runner (glrt-), pipeline trigger (glptt-), SCIM
# (glsoat-), feed (glft-). The prefix is specific enough to need no entropy
# check, like the GitHub one above.
_GITLAB_TOKEN = re.compile(
    r"gl(?:pat|dt|rt|ptt|soat|ft|cbt|imt)-[A-Za-z0-9_\-]{20,}")

# A JSON Web Token: three base64url parts, the first two JSON objects, so
# both start with ``eyJ`` (``{"``). A bare one (a log line, a pasted cookie,
# ``Authorization`` without ``Bearer``) carried no key name or prefix any
# rule above anchors on. The third part may be empty (``alg: none``).
# Both parts are required: a lone ``eyJ...`` header names no token. The
# lookbehind (not ``\b``) starts a match only where a base64url run starts,
# so ``eyJ-eyJ-...`` is one pass, not one rescan per ``-`` (linear time).
# The header may sit inside that run (``x_eyJ...``, ``a-eyJ...``): the
# lookahead asks once per run for an ``eyJ`` with eight characters behind
# it, and the match is then the whole run, its glued front included.
_JWT = re.compile(
    r"(?<![A-Za-z0-9_\-])(?=[A-Za-z0-9_\-]*?eyJ[A-Za-z0-9_\-]{8})"
    r"[A-Za-z0-9_\-]*\.eyJ[A-Za-z0-9_\-]{8,}\.[A-Za-z0-9_\-]*")

# Provider API keys in their own vendor-prefixed shape. The assignment
# rule below only fires when a KEY NAME precedes the value, so a key that
# simply appears in a traceback, a curl echo or an error body -- which is
# how one actually leaks -- matched nothing at all. The vendor prefixes
# are specific enough to need no entropy check: nothing else looks like
# them. Anthropic is first because it is the one this project ships with.
# Glued keys (``tool_sk-...``, ``x_hf_...``, ``..._x``) as for the shapes
# above, with one limit: the bare ``sk-``, ``AIza`` and ``hf_`` may follow
# anything but a letter (of any script). English ends a great many words in
# ``sk`` (``task-``, ``disk-``, ``risk-``, ``desk-``) and kebab-case runs of
# 20 characters behind them are common prose and file names. ``sk-ant-`` and
# ``sk-proj-`` are matched behind a letter too: no file of the repository and
# no member log has either behind a letter, and ``mykeysk-ant-...`` is the
# key this project ships with.
#: The not-after-a-letter anchor, named so the branch gate's DECODED search
#: (``land._decoded_shape_patterns``) can drop it as it drops a leading ``\b``.
_NOT_AFTER_A_LETTER = r"(?<![^\W\d_])"
_PROVIDER_API_KEY = re.compile(
    r"sk-ant-[A-Za-z0-9\-_]{16,}"        # Anthropic
    r"|sk-proj-[A-Za-z0-9\-_]{16,}"      # OpenAI project
    r"|" + _NOT_AFTER_A_LETTER + r"(?:"
    r"sk-[A-Za-z0-9]{32,}"               # OpenAI classic / compatible
    # LiteLLM virtual keys (KIT toolbox), read to the end of the run: an
    # upper bound let a match from an earlier, glued ``sk-`` stop inside
    # the key a later one would have taken whole.
    r"|sk-[A-Za-z0-9_\-]{20,}"
    r"|AIza[0-9A-Za-z\-_]{30,}"          # Google
    r"|hf_[A-Za-z0-9]{20,}"              # Hugging Face
    r")"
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
# The scheme is read once per run of scheme characters, from where the run
# starts: ``\b[a-z][a-z0-9+.\-]*://`` tried every word start inside a run
# like ``a.a.a.`` and rescanned the rest of it (40 s for 100 KB of tool
# output). Every start inside one run reaches the same ``://``, so the
# password is the same; the lookahead only asks that the run holds a start
# the old spelling took (a letter at a word boundary), and being a
# lookahead it is not retried. The scheme has no length bound: a bound
# missed the password behind a long run with no separator in it.
# The scheme may be glued to the word before it (``x_https://``,
# ``éhttps://``) or start with a digit: the lookahead asks only that the run
# hold a letter. A password the old spelling already redacted is not taken
# (and counted) a second time.
_URL_PASSWORD = re.compile(
    r"(?i)(?<![a-z0-9+.\-])(?=[a-z0-9+.\-]*?[a-z])"
    r"[a-z0-9+.\-]*://[^/\s:@]+:(?!\[redacted:)([^@\s/]{3,})@")
_NETRC_PASSWORD = re.compile(r"(?i)\bpassword\s+(\S{3,})")

# A SHORT password in a ``password=`` / ``passwd:`` / ``pwd=`` assignment.
# The assignment rule above wants 16 characters, which a human-chosen
# password rarely has (``password=hunter2x`` passed). Precision comes from
# the value, :func:`_plausible_password`: a path (``PWD=/work``), a shell or
# template expansion (``$X``, ``${X}``, ``<pw>``), a call, an attribute
# (``args.password``) or a placeholder (``****``) is not one.
_SHORT_PASSWORD = re.compile(
    r"(?i)(?<![A-Za-z0-9])(?:password|passwd|passwort|pwd)\b[\"']?\s*[:=]\s*[\"']?"
    r"([^\s\"'`,;|<>(){}\[\]\\]{6,128})")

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


_NOT_A_PASSWORD = re.compile(
    r"[/~.$%\\]|\[redacted:|(.)\1{3}"       # path, expansion, placeholder
    r"|.*\.[A-Za-z_]\w*$"                   # attribute: args.password
    r"|(?i:none|null|true|false|required|optional|example|changeme|"
    r"secret|password\w*|xxx+|\*+|str|string|bytes|getpass\w*)\??$")


def _plausible_password(value: str) -> bool:
    """True when ``value`` reads as a password a person chose: two of the
    four character classes, and none of the shapes that name one instead
    (a path, an expansion, an attribute, a type, a placeholder). The
    underscore is no class of its own: ``requires_password`` and
    ``OTHER_SECRET`` are identifiers in code, not passwords."""
    if _NOT_A_PASSWORD.match(value):
        return False
    # Letters only is a name in code, not a chosen password: an identifier
    # (``newPassword``, ``hashedPw``), a type (``SecretStr``, ``Unicode``)
    # or a lowercase YAML tag (``!vault``). Measured on pydantic,
    # SQLAlchemy, jupyter_server and a notebook bundle (1,084 files): 16 of
    # the rule's 17 hits there (the last, a dotted module path). The cost:
    # a password of letters only (``IAmSensitive``) is no longer caught.
    if value.isalpha() or (value[:1] == "!" and value[1:].isalpha()
                           and value[1:].islower()):
        return False
    classes = sum((any(c.islower() for c in value),
                   any(c.isupper() for c in value),
                   any(c.isdigit() for c in value),
                   any(not c.isalnum() and c != "_" for c in value)))
    return classes >= 2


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
        if validate == "password":
            if not _plausible_password(candidate):
                return whole
        elif validate and not _plausible_secret(candidate):
            return whole
        findings.append({"check": "secret_redaction", "detail": kind})
        s, e = m.span(group)
        base = m.start(0)
        return (whole[: s - base]
                + f"[redacted:{kind}]"
                + whole[e - base:])

    return pattern.sub(repl, text)


# The shapes above as they were spelled before they matched inside a word:
# a word boundary on each side (the JWT, GitLab and URL rules: the start of
# a run). They run first, in their old places, so the scan makes every
# redaction it made before, the same way, and the in-a-word forms run last
# and only take what is left. Run in the old places instead, a glued match
# taken early cut a later, wider one: ``token=abcxoxp-...`` lost ``abc`` to
# the assignment rule (a differential fuzz against the old rules: 115 such
# texts in 20,000). Old starts with the new ends in those places lost too:
# a token read past the old ``\b`` inside a ``pwd:`` value left the rest of
# the value (160 in 100,000). With this order: none in 200,000.
_AT_A_BOUNDARY = {
    "aws-access-key": re.compile(r"\bAKIA[0-9A-Z]{16}\b"),
    "github-token": re.compile(
        r"\b(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})\b"),
    "slack-token": re.compile(r"\bxox[bpars]-[A-Za-z0-9\-]{10,}\b"),
    "provider-api-key": re.compile(
        r"\b(?:sk-ant-[A-Za-z0-9\-_]{16,}|sk-proj-[A-Za-z0-9\-_]{16,}"
        r"|sk-[A-Za-z0-9]{32,}|sk-[A-Za-z0-9_\-]{20,31}"
        r"|AIza[0-9A-Za-z\-_]{30,}|hf_[A-Za-z0-9]{20,})\b"),
    "url-password": re.compile(
        r"(?i)(?<![a-z0-9+.\-])(?=\b[a-z]|[a-z0-9+.\-]*?[+.\-][a-z])"
        r"[a-z0-9+.\-]*://[^/\s:@]+:([^@\s/]{3,})@"),
    "gitlab-token": re.compile(
        r"(?<![A-Za-z0-9_\-])gl(?:pat|dt|rt|ptt|soat|ft|cbt|imt)-[A-Za-z0-9_\-]{20,}"),
    "jwt": re.compile(
        r"(?<![A-Za-z0-9_\-])eyJ[A-Za-z0-9_\-]{8,}\.eyJ[A-Za-z0-9_\-]{8,}\.[A-Za-z0-9_\-]*"),
}

# The rest of a token the old spelling cut short. Its ``\b`` at the end
# backs up to just behind the last inner ``-`` when a word character
# follows the token (``xoxb-...-abc_x``, ``sk-...-abc_dé``), and redacted
# only the front. A redaction of that kind followed at once by more of the
# kind's alphabet takes it too (the marker stays one marker; the finding is
# counted again). The rest holds no ``-``: the cut is behind the last one.
_REST_OF_A_TOKEN = {
    "slack-token": re.compile(r"\[redacted:slack-token\][A-Za-z0-9]+"),
    "provider-api-key": re.compile(r"\[redacted:provider-api-key\][A-Za-z0-9_]+"),
}

# ---------------------------------------------------------------------------
# The shapes on a FOLDED view of the text
# ---------------------------------------------------------------------------
#
# A token with an invisible character inside it (U+200B, U+2060, U+FEFF and
# every other format character, category Cf, and the other default-ignorable
# characters: variation selectors, U+034F, the Hangul fillers), a soft
# hyphen (U+00AD, also Cf), written in fullwidth or other compatibility letters (``ｇｈｐ＿...``,
# which NFKC folds to ASCII) or with its ``_``/``-`` URL-encoded
# (``ghp%5F...``, ``sk%2Dant%2D...``) is read by a person, a terminal or a
# URL decoder as the key, and matched none of the shapes above: each of them
# stops at the first character outside its alphabet. These passes match the
# same shapes on a folded view -- format and other ignorable characters dropped, every other
# non-ASCII character in its NFKC form, ``%5F``/``%2D`` decoded where a
# token character sits next to them -- and redact the ORIGINAL span the
# match came from, so the rest of the text stays byte for byte as it was.
#
# Precision: a match is taken only when its span holds a folded character.
# A match the fold did not change is one the passes above already saw with
# the same rule, and declined, so the folded passes add no new kind of hit
# to text they leave unfolded. They run last and only replace characters
# outside every earlier marker (the shape alphabets hold no ``[``), so no
# earlier redaction is lost; a marker followed by a folded character and
# more of its kind's alphabet (the key went on behind an invisible
# character) takes that rest too, as ``_REST_OF_A_TOKEN`` does.
#
# Linear: one pass to fold (``str.translate`` over a memo of folded
# characters), one ``finditer`` per shape over the folded text, and a
# bisect per match to map it back.

#: What the fold touches: a run of non-ASCII characters, or one of the two
#: percent escapes of a token's separators.
_FOLD_UNIT = re.compile(r"[^\x00-\x7f]+|%(?:5[Ff]|2[Dd])")
_PERCENT_FOLD = {"5f": "_", "2d": "-"}
_FOLD_TOKEN_CHARS = frozenset(
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")


#: The rest of Unicode's Default_Ignorable_Code_Point outside category Cf,
#: as (first, last) code points: the combining grapheme joiner, the Hangul
#: fillers, the Khmer inherent vowels, the Mongolian free variation
#: selectors, the variation selectors and their supplement. Drawn by no
#: terminal, so dropped by the fold like a format character.
_IGNORABLE_NOT_CF = ((0x034F, 0x034F), (0x115F, 0x1160), (0x17B4, 0x17B5),
                     (0x180B, 0x180D), (0x180F, 0x180F), (0x3164, 0x3164),
                     (0xFE00, 0xFE0F), (0xFFA0, 0xFFA0), (0xE0100, 0xE01EF))


def _ignorable(cp: int) -> bool:
    return any(a <= cp <= b for a, b in _IGNORABLE_NOT_CF)


class _FoldedChar(dict):
    """character -> its fold ('' for a format character), memoised. Used as
    the table of ``str.translate``; bounded by what it is asked."""

    def __missing__(self, ch):
        import unicodedata
        c = ch if isinstance(ch, str) else chr(ch)
        folded = ("" if unicodedata.category(c) == "Cf" or _ignorable(ord(c))
                  else unicodedata.normalize("NFKC", c))
        if len(self) > 1 << 16:
            self.clear()
        self[ch] = folded
        return folded


_FOLDED_CHAR = _FoldedChar()


class _FoldWidth(dict):
    """character -> how many characters its fold has, as one digit (``"9"``
    for nine or more), memoised; the ``translate`` table that finds the runs
    folded at one width (fullwidth text: one for one; ligatures: two)."""

    def __missing__(self, ch):
        width = "0123456789"[min(len(_FOLDED_CHAR[ch]), 9)]
        if len(self) > 1 << 16:
            self.clear()
        self[ch] = width
        return width


_FOLD_WIDTH = _FoldWidth()
_FOLD_PIECE = re.compile(r"([1-8])\1*|9")


class _FoldView:
    """*text* folded, with a map from each folded character back to the
    original span it came from. Built by :func:`_fold_view`.

    A piece is ``[orig start, orig length, folded text or None, width]``:
    None keeps the original characters (width 1); a width ``w`` maps folded
    character ``k`` of the piece to original character ``k // w``; width 0
    maps every folded character of the piece to its whole original span (a
    percent escape, a character folded to nine or more)."""

    __slots__ = ("text", "folded", "_f", "_pieces")

    def __init__(self, text, pieces):
        self.text = text
        self._pieces = pieces
        self._f, parts, f = [], [], 0
        for o, olen, out, _width in pieces:
            piece = text[o:o + olen] if out is None else out
            self._f.append(f)
            parts.append(piece)
            f += len(piece)
        self.folded = "".join(parts)

    def _orig(self, i):
        """The original span of folded character *i*."""
        import bisect
        k = bisect.bisect_right(self._f, i) - 1
        o, olen, _out, width = self._pieces[k]
        if width:
            o += (i - self._f[k]) // width
            return o, o + 1
        return o, o + olen

    def span(self, a, b):
        """The original span of folded ``[a, b)`` and whether the fold
        changed anything in it (a dropped character inside it included)."""
        start, end = self._orig(a)[0], self._orig(b - 1)[1]
        return start, end, self.text[start:end] != self.folded[a:b]


_PERCENT_UNIT = re.compile(r"%(?:5[Ff]|2[Dd])")
_NON_ASCII_RUN = re.compile(r"[^\x00-\x7f]+")


def _folds_to_itself(text):
    """Whether every non-ASCII run of *text* is its own fold. The ASCII
    characters are their own fold by definition, so only the runs are looked
    up: one ``translate`` over the whole text cost a lookup per character."""
    table = _FOLDED_CHAR
    for run in _NON_ASCII_RUN.findall(text):
        if run.translate(table) != run:
            return False
    return True


def _fold_view(text):
    """The :class:`_FoldView` of *text*, or None when folding changes nothing
    -- the case for almost every text, decided by a ``translate`` of its
    non-ASCII runs and one search."""
    if not text:
        return None
    if text.isascii() or _folds_to_itself(text):
        if not _PERCENT_UNIT.search(text):
            return None
    pieces: list = []
    pos, last, changed = 0, "", False

    def keep(o, n):
        if n:
            p = pieces[-1] if pieces else None
            if p is not None and p[2] is None and p[0] + p[1] == o:
                p[1] += n
            else:
                pieces.append([o, n, None, 1])

    for m in _FOLD_UNIT.finditer(text):
        s, e = m.span()
        if pos < s:
            keep(pos, s - pos)
            last = text[s - 1]
        unit = m.group(0)
        pos = e
        if unit[0] == "%":
            if last in _FOLD_TOKEN_CHARS or text[e:e + 1] in _FOLD_TOKEN_CHARS:
                last = _PERCENT_FOLD[unit[1:].lower()]
                pieces.append([s, 3, last, 0])
                changed = True
            else:
                keep(s, 3)
                last = "%"
            continue
        out = unit.translate(_FOLDED_CHAR)
        if out == unit:
            keep(s, e - s)
            last = unit[-1]
            continue
        changed = True
        # A run folded at one width is one piece (fullwidth text: one for
        # one, the common case); a character folded to nine or more is a
        # piece of its own, and a dropped one is no piece at all: ``span``
        # still covers it.
        for run in _FOLD_PIECE.finditer(unit.translate(_FOLD_WIDTH)):
            a, b = run.span()
            width = int(run.group(0)[0]) % 9
            pieces.append([s + a, b - a, unit[a:b].translate(_FOLDED_CHAR), width])
        if out:
            last = out[-1]
    keep(pos, len(text) - pos)
    return _FoldView(text, pieces) if changed else None


#: The last text folded and its view: the folded passes run one after the
#: other over the same text object, and a pass that takes nothing returns
#: that object, so the next one need not fold it again. One entry, replaced
#: whole (a tuple), so a reader never sees a view of another text.
_LAST_FOLD: tuple = (None, None)


def _cached_fold_view(text):
    global _LAST_FOLD
    last_text, view = _LAST_FOLD
    if last_text is text:
        return view
    view = _fold_view(text)
    _LAST_FOLD = (text, view)
    return view


class _SpanMatch:
    """What :func:`_redact`'s replacement reads of a match, for a span of
    the ORIGINAL text that a folded match came from."""

    __slots__ = ("_text", "_s", "_e")

    def __init__(self, text, s, e):
        self._text, self._s, self._e = text, s, e

    def group(self, n=0):
        return self._text[self._s:self._e]

    def span(self, n=0):
        return self._s, self._e

    def start(self, n=0):
        return self._s


class _FoldedShape:
    """One shape matched on the folded view; its ``sub`` replaces ORIGINAL
    spans, so it stands in ``_SECRET_CHECKS`` where a pattern stands."""

    def __init__(self, shape: re.Pattern, kind: str, rest: str = ""):
        self.shape = shape
        self.kind = kind
        self.pattern = shape.pattern
        # The rest of a key an earlier pass cut at a folded character.
        self.rest = (re.compile(re.escape(f"[redacted:{kind}]") + rest + "+")
                     if rest else None)

    def spans(self, text: str) -> list:
        """The original spans this shape takes from *text*, merged, in order."""
        view = _cached_fold_view(text)
        if view is None:
            return []
        found = []
        for rx in (self.rest, self.shape):
            if rx is None:
                continue
            for m in rx.finditer(view.folded):
                s, e, folded = view.span(*m.span())
                if folded:
                    found.append([s, e])
        found.sort()
        merged: list = []
        for s, e in found:
            if merged and s < merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        return merged

    def sub(self, repl, text: str) -> str:
        spans = self.spans(text)
        if not spans:
            return text
        out, pos = [], 0
        for s, e in spans:
            out.append(text[pos:s])
            out.append(repl(_SpanMatch(text, s, e)))
            pos = e
        out.append(text[pos:])
        return "".join(out)


def folded_shape_hit(text: str, patterns) -> int:
    """The index of the first of *patterns* that matches *text* only once it
    is folded (a match whose span holds a folded character), or -1.

    For a caller that REFUSES on a shape (``swarm.land._shape_kind``): the
    same fold as the redaction's folded passes, so the two cannot disagree
    about what an invisible character, a fullwidth letter or an encoded
    separator inside a key is.
    """
    view = _cached_fold_view(text)
    if view is None:
        return -1
    for i, pattern in enumerate(patterns):
        for m in pattern.finditer(view.folded):
            if view.span(*m.span())[2]:
                return i
    return -1


#: The folded passes, in the order of the in-a-word shapes above, each with
#: the alphabet of the rest a cut key may have behind its marker.
_FOLDED_SHAPES = (
    _FoldedShape(_AWS_ACCESS_KEY, "aws-access-key"),
    _FoldedShape(_GITHUB_TOKEN, "github-token", "[A-Za-z0-9_]"),
    _FoldedShape(_SLACK_TOKEN, "slack-token", r"[A-Za-z0-9\-]"),
    _FoldedShape(_PROVIDER_API_KEY, "provider-api-key", r"[A-Za-z0-9_\-]"),
    _FoldedShape(_GITLAB_TOKEN, "gitlab-token", r"[A-Za-z0-9_\-]"),
    _FoldedShape(_JWT, "jwt", r"[A-Za-z0-9_.\-]"),
)


# Ordered pipeline: specific prefixes before the generic assignment check so
# each redaction carries the most precise kind (and is not re-matched).
_SECRET_CHECKS: list[tuple[re.Pattern, str, int, bool]] = [
    (_PRIVATE_KEY_BLOCK, "private-key", 0, False),
    (_PRIVATE_KEY_DANGLING, "private-key", 0, False),
    (_AT_A_BOUNDARY["aws-access-key"], "aws-access-key", 0, False),
    (_AT_A_BOUNDARY["github-token"], "github-token", 0, False),
    (_AT_A_BOUNDARY["slack-token"], "slack-token", 0, False),
    (_AT_A_BOUNDARY["provider-api-key"], "provider-api-key", 0, False),
    (_BEARER_TOKEN, "bearer-token", 1, True),
    (_ASSIGNMENT, "credential-assignment", 2, True),
    (_AT_A_BOUNDARY["url-password"], "url-password", 1, False),
    (_NETRC_PASSWORD, "netrc-password", 1, False),
    # After the rules whose kinds the tests and the findings already name
    # (a ``Bearer eyJ...`` stays a bearer-token, ``token=eyJ...`` an
    # assignment): these catch what none of them anchors on.
    (_AT_A_BOUNDARY["gitlab-token"], "gitlab-token", 0, False),
    (_AT_A_BOUNDARY["jwt"], "jwt", 0, False),
    (_SHORT_PASSWORD, "password", 1, "password"),
    # The rest of a token the old spelling cut short, then the same shapes
    # inside a word (``tool_ghp_...``, ``abcAKIA...``) and ASIA, last: see
    # ``_AT_A_BOUNDARY``.
    (_REST_OF_A_TOKEN["slack-token"], "slack-token", 0, False),
    (_REST_OF_A_TOKEN["provider-api-key"], "provider-api-key", 0, False),
    (_AWS_ACCESS_KEY, "aws-access-key", 0, False),
    (_GITHUB_TOKEN, "github-token", 0, False),
    (_SLACK_TOKEN, "slack-token", 0, False),
    (_PROVIDER_API_KEY, "provider-api-key", 0, False),
    (_URL_PASSWORD, "url-password", 1, False),
    (_GITLAB_TOKEN, "gitlab-token", 0, False),
    (_JWT, "jwt", 0, False),
    # The same shapes on the folded view, last: see ``_FOLD_UNIT``.
    *((shape, shape.kind, 0, False) for shape in _FOLDED_SHAPES),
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


WITHHELD = "[redaction could not be certified -- text withheld]"

#: One turn's scrubs, keyed by a digest of the content AND of the values it
#: was scrubbed against. ``tool_digest`` scubs the SAME content up to six
#: times per elision (once per branch of ``digest``), and the transcript scrub
#: and the journal see each result again; on a 400 kB result that is the
#: whole cost, six times over.
#:
#: The values are IN the key, so an entry can only ever answer the question it
#: was computed for: a value that stops being held lands on a different key
#: and cannot be served a previous turn's answer (measured: the same text
#: scrubbed against the held value, then against a different one, is redacted
#: in the first call and untouched in the second). That is why
#: :func:`begin_turn` is an economy and not a correctness fix, and why this
#: memo is bounded even when nothing calls it: the bound is what keeps one
#: process's holdings finite.
_SCRUB_CACHE: "dict[bytes, str]" = {}
_SCRUB_CACHE_MAX = 64
#: …and by SIZE, because the entry count alone does not bound what a turn
#: holds. 64 entries of an 8 MB tool result is 512 MB of memo in one process,
#: and the scrub runs on whatever the tool returned. Over this many characters
#: of ANSWER the whole memo is dropped: one big result then costs its scrub
#: once more, which is the cheaper of the two mistakes.
_SCRUB_CACHE_MAX_CHARS = 4 << 20
_SCRUB_CACHE_CHARS = 0


def begin_turn() -> None:
    """Forget the memo of scrubbed texts and of compiled credential forms.

    An ECONOMY, not a safeguard, and said so because it was not: its docstring
    once claimed a caller "at a turn's start" and no such caller existed in
    ``delfin/``. Nothing was wrong with the answers -- :func:`_scrub_cache_key`
    carries the values, so an entry cannot answer a question about a different
    set of them -- the memo simply outlived the turn it was meant to describe.

    Wiring it needs a line in the engine's turn-start, which the
    self-modification guard refuses to an agent: that is a change only a person
    makes, and ``tests/test_rtx2s_..._known_limitation`` records that the
    docstring does not claim otherwise."""
    global _SCRUB_CACHE_CHARS
    _SCRUB_CACHE.clear()
    _SCRUB_CACHE_CHARS = 0
    _FORMS_CACHE.clear()


def _scrub_cache_key(text: str, exact_values, exact_only: bool) -> bytes:
    import hashlib
    h = hashlib.sha256()
    h.update(b"1" if exact_only else b"0")
    for value in sorted({str(v) for v in (exact_values or ())}):
        h.update(b"\x00" + value.encode("utf-8", "surrogateescape"))
    h.update(b"\x01")
    h.update(text.encode("utf-8", "surrogateescape"))
    return h.digest()


def _scrub_cache_get(text: str, exact_values, exact_only: bool):
    if exact_values is None:
        return None                      # the per-call lookup: not this memo's
    try:
        return _SCRUB_CACHE.get(_scrub_cache_key(text, exact_values, exact_only))
    except Exception:  # best-effort: a memo miss; the caller scrubs the text itself
        return None


def _scrub_cache_put(text: str, exact_values, exact_only: bool, value: str) -> None:
    if exact_values is None or not exact_values:
        return
    # A WITHHELD answer is never memoised. It says the scan did not finish,
    # which on this host is usually the host and not the text (a text whose
    # tokens exhaust the decode budget is measured to do so again, so the
    # saving is nil), and a caller that later resolves the values differently
    # would be served a refusal it did not earn. The 4,100-token tests do
    # exactly that in one process.
    if value == WITHHELD or value == INCOMPLETE:
        return
    global _SCRUB_CACHE_CHARS
    try:
        if len(_SCRUB_CACHE) >= _SCRUB_CACHE_MAX:
            _SCRUB_CACHE.clear()
            _SCRUB_CACHE_CHARS = 0
        elif _SCRUB_CACHE_CHARS + len(value) > _SCRUB_CACHE_MAX_CHARS:
            _SCRUB_CACHE.clear()
            _SCRUB_CACHE_CHARS = 0
        _SCRUB_CACHE[_scrub_cache_key(text, exact_values, exact_only)] = value
        _SCRUB_CACHE_CHARS += len(value)
    except Exception:  # best-effort: the scrubbed text is returned either way; it is only not memoised
        pass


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
    cached = _scrub_cache_get(text, exact_values, exact_only)
    if cached is not None:
        return cached
    # The memo is keyed on the text this call was ASKED about, not on the
    # rewritten text below: the lookup above uses the input, so an entry
    # stored under the scrubbed output could never answer that lookup.
    input_text = text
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
    if exact_failed:
        # A half-done replace loop is not a scrub of this text: whatever is
        # memoised under it would be served to the next caller as a finished
        # answer. (Measured: a text whose exact pass raised once was withheld
        # for the rest of the process, and a later call that COULD scrub it
        # got the memoised refusal.)
        return text
    try:
        held_out = redact_held_values(text, exact_values)
    except Exception:
        held_out = text
    # The decoded pass reached its token cap: the text was NOT searched
    # from end to end, and returning it would be the base's defect (a
    # key past the cap came back untouched). Withhold -- the same value
    # ``scrub_secrets_certified`` returns for a scrub that did not
    # finish -- rather than pass on a half-scanned text.
    if held_out == INCOMPLETE:
        return WITHHELD
    text = held_out
    if exact_only:
        _scrub_cache_put(input_text, exact_values, exact_only, text)
        return text
    try:
        result = _redact_secrets(text, [])
    except Exception:
        result = text
    _scrub_cache_put(input_text, exact_values, exact_only, result)
    return result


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
        # ONE read of the stores: the values and the reason they may be
        # incomplete come back together (``held_secret_values_complete``).
        # Asked separately -- the values here, the completeness by a second
        # lookup -- a store that changed in between handed this caller the
        # values of one store and the completeness of another. Measured on
        # the base with a store unreadable during the first lookup and readable
        # for the second: an empty value list (so nothing to remove) with
        # ``certified`` True, i.e. the held key returned in clear and reported
        # clean (tests/test_hsr_one_read_of_the_held_secrets.py).
        try:
            from .web_tools import _known_secret_values
            exact_values = _known_secret_values()
            certified = not getattr(exact_values, "problem", "")
        except Exception:
            exact_values = ()
            certified = False
    scrubbed = scrub_secrets(text, exact_only=exact_only,
                             exact_values=exact_values)
    if scrubbed == INCOMPLETE or scrubbed == WITHHELD:
        # The decoded pass stopped at its token cap (or the plain scrub
        # withheld for the same reason): the text was not searched from end
        # to end. ``INCOMPLETE`` is answered before ``certified`` is looked
        # at, because a complete credential STORE says nothing about a scan
        # that ran out of budget.
        return WITHHELD, False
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


#: Home directory names that name nobody: the placeholders a document
#: uses on purpose (``user``, ``you``, ``username``, ``me``), the CI runner's
#: account (``runner``) and the Pi's service account (``delfin``). The one
#: list: ``.github/ci/pr_hygiene.py`` reads it from this file, and the
#: ``~<name>/`` rule below skips it.
HOME_PLACEHOLDERS = ("user", "you", "runner", "username", "me", "delfin")

#: A path that points inside somebody's home directory. Three layouts:
#: Linux, macOS, and the parallel filesystems that put a site prefix in
#: front of it (``/pfs/<store>/home/<group>/<account>``).
_HOME_PATH_RE = re.compile(
    r"(?:/home/|/Users/|/pfs/[\w.\-]+/home/)[\w.\-]+(?:/[\w.\-]+)*"
    # Windows (``C:\Users\<name>``, also JSON-escaped ``\\``), the shell's
    # ``~<name>/`` home of a named account (a bare ``~/`` names nobody),
    # and the same home paths percent-encoded in a URL (``%2Fhome%2F``).
    # The name starts with a word character (``C:\Users\...`` is a
    # placeholder), and ``~chars/4`` -- prose for "about" -- is not a home.
    r"|\b[A-Za-z]:(?:\\{1,2}|/)Users(?:\\{1,2}|/)\w[\w.\-]*(?:(?:\\{1,2}|/)[\w.\-]+)*"
    r"|(?<![\w~/.\-])~(?!(?:" + "|".join(HOME_PLACEHOLDERS) + r")/)"
    r"[A-Za-z_][\w.\-]*(?=/(?!\d+\b))(?:/[\w.\-]+)*"
    r"|(?i:%2F(?:home|Users)%2F)\w[\w.\-]*(?:(?i:%2F)[\w.\-]+)*"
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
#:
#: The single characters are one set, :data:`SEPARATOR_CHARS`, which the
#: forwarder's stream strip (``branch_cage._Spread``) uses as it is: the two
#: were hand-kept copies until 2026-12-06, and the RT-11 widening had to be
#: made in both by hand.
SEPARATOR_CHARS = frozenset("-_.,/:\x00\u200b\u200c\u200d\ufeff\u00ad")
_SEPARATORS = (r"(?:\s|\\[nrt]|["
               + "".join(re.escape(c) for c in sorted(SEPARATOR_CHARS))
               + r"])*")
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
    which still removes such a value written plainly, and it is not skipped
    by the DECODED half either -- :func:`_decoded_form` decodes the text's
    tokens and searches them for the value's bytes, so an encoding of an
    address-shaped value is found there. Only the separator-tolerant pattern
    half is dropped, which is why :func:`held_value_form_skip_reason` exists:
    a caller whose decision is a security verdict can say what was not
    searched for by the patterns instead of implying the search covered
    everything.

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


#: The compiled forms per value, one turn's worth. The forms are pure
#: functions of the value, but building them compiles 9 separator-tolerant
#: regexes, and a scrub that runs over six values pays 54 compilations per
#: call (measured: 0.16 s of a 0.24 s scrub of a 400 kB text). Cleared with
#: the scrub memo (:func:`begin_turn`); the values are the cache key, so a
#: different value never reads another's entry.
_FORMS_CACHE: "dict[str, list[tuple[str, re.Pattern]]]" = {}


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

    A value that reads as ADDRESSES is skipped by the PATTERN half
    (:func:`credential_forms`) -- its separator-tolerant plain form would
    match any colon-separated hex string of that length. It is NOT skipped by
    :func:`_decoded_form`, which decodes the text's tokens and searches them
    for the value's bytes: an encoding of an address-shaped value is found
    there exactly like any other. :func:`held_value_form_skip_reason` says
    which values went unsearched by the pattern half, and nothing more.
    """
    import base64
    import codecs
    if not secret or len(secret) < _MIN_SECRET:
        return []
    cached = _FORMS_CACHE.get(secret)
    if cached is not None:
        return cached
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
    if len(_FORMS_CACHE) < 512:
        _FORMS_CACHE[secret] = forms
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
#: Octal escapes (``\153``, what C, Python and ``printf`` write) are part of
#: it since 2026-12-06: ``_unescape_run`` always read them, but no run that
#: held one was ever matched, so ``secret_in`` answered "" for a key written
#: that way and ``land.credential_refusal`` cleared it.
_ESCAPED = re.compile(r"(?:\\u[0-9a-fA-F]{4}|\\x[0-9a-fA-F]{2}|\\[0-7]{1,3}"
                      r"|\\[nrt\\\"']){3,}")
#: What a decompressed blob may cost: its first ``_MAX_INFLATED`` bytes are
#: searched, and a blob that inflates further is marked
#: (:data:`_OVERFLOW`) so a caller that found nothing in the part it read
#: answers with its own "not finished" word -- never "clean". A key inside a
#: zip bomb is not worth the harness's memory; a key in front of one is found.
_MAX_INFLATED = 4 << 20
_MAX_TOKENS = 4000
#: The suffix :func:`_decodes` puts on the form name of an inflated blob that
#: was cut at ``_MAX_INFLATED``. Until 2026-12-06 such a blob was dropped
#: whole: ``base64(gzip(KEY + 5 MiB))`` gave ``secret_in`` "" and left the
#: scrub's text unchanged, with the key in the first bytes of the blob.
_OVERFLOW = " (cut at the inflate cap)"


def _overflowed(form: str) -> bool:
    """Whether a ``(form, blob)`` of :func:`_decodes` is a blob cut at
    ``_MAX_INFLATED``: the rest of it was not searched."""
    return form.endswith(_OVERFLOW)


def _decodes(token: str, *, decode_hex: bool = True, skip_b64: bool = False):
    """``(form, bytes)``: the byte strings *token* may be an encoding of.

    The alignments are what the first version of this redaction missed: a
    model that base64s ``"x" + key`` produces a run in which the key starts
    one byte in, and no substring of ``base64(key)`` occurs in it. Prepending
    pad characters (``=``) or dropping one or two leading characters walks
    the same run through every alignment, so decoding tries all of them. The
    form name travels with the bytes so a refusal says which spelling it was
    instead of calling every one of them base64.

    ``skip_b64`` leaves the base64 and base32 decodes out (the hex one still
    runs). It is for a token that is pure hex of digest length
    (:func:`_hex_digest_or_long_hex`): the base64 decode of 12,000 SHA-1
    lines is what made an ordinary 400 kB ``git log`` take 2.7 s, and a
    base64 or base32 spelling of a key is not a pure-hex token. ``decode_hex``
    turns the hex decode off for a caller that has no use for it.
    """
    import base64
    import binascii
    import zlib
    out: list[tuple[str, bytes]] = []
    for shifted in (token, "=" + token, "==" + token, token[1:], token[2:]):
        body = shifted.strip()
        if not skip_b64:
            for name, decode, pad in (("base64", base64.b64decode, 4),
                                      ("base64", base64.urlsafe_b64decode, 4),
                                      ("base32", base64.b32decode, 8)):
                try:
                    out.append((name, decode(body + "=" * (-len(body) % pad))))
                except (binascii.Error, ValueError):
                    pass
    if decode_hex:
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
            if len(grown) > _MAX_INFLATED:
                out.append((name + "+compressed" + _OVERFLOW, grown[:_MAX_INFLATED]))
            elif grown:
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
    cut = False
    for token in _TOKEN.finditer(text):
        body = token.group(0)
        if len(body) < floor:
            continue
        n += 1
        if n > _MAX_TOKENS:
            return "unchecked"
        for name, blob in _decodes(body):
            if raw in blob:
                return name.replace(_OVERFLOW, "")
            if _overflowed(name):
                cut = True
    # The escaped-run half has its OWN budget, spent in the same currency
    # (decode work) and REPORTED the same way. It used to ``break`` here:
    # 4,100 escaped runs in front of the key made this answer "" -- "the
    # value is not in the text" -- for a text it had not read to the end, and
    # a caller reading "" as "clean" passed the key on. Measured on the base:
    # ``secret_in(fill2 + " " + xesc, KEY)`` answered "" while the same text
    # without the filler answered "backslash escapes".
    for n, token in enumerate(_ESCAPED.finditer(text)):
        if n >= _MAX_TOKENS:
            return "unchecked"
        body = token.group(0)
        plain = _unescape_run(body, json)
        if plain and raw in plain.encode("utf-8", "surrogateescape"):
            return "backslash escapes"
    # A blob cut at the inflate cap, with nothing found in the part read, is
    # a text this search did not finish: the same answer as the token cap.
    return "unchecked" if cut else ""


def _unescape_run(body: str, json_module=None) -> str:
    """The text a run of backslash escapes (``\\x6b\\u0074\\n``) stands for.

    JSON first (``\\uXXXX`` is its own syntax), then Python's
    ``unicode_escape`` for the ``\\xNN`` and octal forms JSON does not have.
    Never raises: a run it cannot read stands for itself.
    """
    import json as _json
    json_mod = json_module or _json
    try:
        return json_mod.loads('"' + body.replace('"', '\\"') + '"')
    except ValueError:
        pass
    try:
        return body.encode("utf-8", "surrogateescape").decode(
            "unicode_escape", "replace")
    except Exception:
        return body


def _redact_escaped_runs(text: str, raws, need: int) -> str:
    """*text* with every backslash-escaped run that holds one of *raws*
    removed whole, or :data:`INCOMPLETE` when the runs outrun the budget.

    The spelling nothing else reaches: ``json.dumps``/``repr`` of a string
    write the key as ``\\x6b\\x69\\x74\\x4b...``, which is neither a pattern
    :func:`credential_forms` builds nor a token :func:`_decodes` can decode.
    Measured on this base: it leaked through ``scrub_secrets``,
    ``redact_held_values`` and ``redact_secret`` alike.

    Whole runs, not a partial rewrite: a re-escape of the remainder could
    hold the value again. A run shorter than the shortest value cannot hold
    one and is not counted against ``_MAX_TOKENS`` -- the cap bounds decode
    work, and an ordinary text writes no such run at all (4,100 SHA-1 lines:
    zero runs, measured).
    """
    import json
    if not raws or not text:
        return text
    # A text with no backslash in it has no escaped run in it, and that is
    # most texts: the scan is skipped before the regex rather than after it.
    # Measured on a 400 kB git log (zero escaped runs): 7.0 ms per call,
    # against 0.01 ms for the membership test -- and the caller's budget is
    # 0.15 s for the whole scrub.
    if "\\" not in text:
        return text
    floor = max(3, need * 3)             # the shortest run that could hold it
    out: list[str] = []
    last = 0
    n = 0
    for m in _ESCAPED.finditer(text):
        body = m.group(0)
        if len(body) < floor:
            continue
        n += 1
        if n > _MAX_TOKENS:
            return INCOMPLETE
        plain = _unescape_run(body, json)
        if not plain:
            continue
        blob = plain.encode("utf-8", "surrogateescape")
        if any(raw in blob for raw in raws):
            out.append(text[last:m.start()] + "[redacted:credential]")
            last = m.end()
    if not out:
        return text
    out.append(text[last:])
    return "".join(out)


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

#: What :func:`redact_secret` returns when the decoded pass reached
#: ``_MAX_TOKENS`` before the end of the text. A sentinel and not the text:
#: the caller that must fail closed (:func:`scrub_secrets`) can then withhold
#: it instead of passing on a text whose scan stopped half way, and the
#: caller that merely wants the text (``realrun._redact``) can say so once.
#: Measured on the base: 4,100 ordinary SHA-1 lines in front of a held key
#: wrote as offset-base64 or gzip+base64 came back untouched, unknowably.
INCOMPLETE = "[redaction stopped at its scan limit -- see redact_secret]"


#: ``[0-9A-Fa-f]+`` as a compiled pattern. Compiled once at import: a
#: ``re.fullmatch`` with a string pattern recompiles through the cache on
#: every call, and the scrub calls it once per token (5,278 times on a
#: 400 kB git log, measured).
_PURE_HEX = re.compile(r"[0-9A-Fa-f]+\Z")

#: Everything ``_SEPARATORS`` matches, as a class, for ``_spelled_somewhere``'s
#: strip: whitespace, the punctuation a spelling is broken with, NUL, and the
#: invisible characters RT-11 added.
_SEPARATOR_RUN = re.compile(_SEPARATORS)


def _strip_separators(text: str) -> str:
    """*text* with everything ``_SEPARATORS`` matches removed, once.

    The same transform ``branch_cage._Spread`` applies to the text it relays:
    a spelling the separator-tolerant patterns can match becomes a
    contiguous substring once the separators are gone.
    """
    return _SEPARATOR_RUN.sub("", text)


def _folded_text(text: str) -> str:
    """*text* with its separators removed and its case folded: what
    :func:`_spelled_in` is asked a question about.

    One function, not a ``.lower()`` sprinkled at the call site, because the
    gate and its question have to be folded the SAME way: the two halves were
    written in two places once (a case-folding caller over a case-sensitive
    comparison) and the gate then skipped six real spellings.
    """
    return _strip_separators(text).lower()


def _spelled_in(stripped: str, secret: str) -> bool:
    """Whether any spelling of *secret* is in the FOLDED *stripped*.

    The cheap, conservative GATE in front of the eight separator-tolerant
    pattern scans of :func:`credential_forms`: it answers True whenever a
    pattern might match, and False only when none can -- so gating on it can
    skip work but never skip a finding. ``stripped`` comes from
    :func:`_folded_text`, computed once for the whole text.

    **Case is folded on both sides, and that is not a convenience.** Every
    pattern of :func:`credential_forms` is built with ``re.IGNORECASE`` (a
    key written in another case is the same key), so a gate that compared
    case-SENSITIVELY answered False for a spelling the patterns below it
    would have matched, and the scan it guards was skipped: measured on this
    base, ``scrub_secrets`` kept six spellings of a held value -- lowercase
    percent-encoding, ``:``-separated uppercase hex, space-separated
    uppercase hex, uppercase reversed, uppercase rot13 and lowercase base32
    -- while ``secret_in`` reported every one of them. The gate may only
    ever be MORE permissive than what it guards.

    **The spelling is folded exactly as the text was** (:func:`_folded_text`
    on both sides), separators included. A held value that carries
    separators of its own -- ``sk-proj-...``, ``hf_...`` -- has them in every
    spelling of it, and the folded text no longer has them: comparing the
    raw spelling against it answered False for the reversed, rot13, Kelvin-
    sign and zero-width spellings of such a value while ``secret_in``
    reported each one (measured on the w179 head with a synthetic
    ``sk-proj-`` value holding ``_``; six spellings kept by the scrub).

    ``secret_in``'s decoded half (:func:`_decoded_form`) is what finds the
    spellings this cannot see, because they are encodings rather than
    separations.
    """
    return any(spelling and _folded_text(spelling) in stripped
               for _name, spelling in credential_spellings(secret))


def _hex_digest_or_long_hex(body: str) -> bool:
    """Whether *body* is pure hex and long enough to be an ordinary hash.

    Such a token is skipped for the BASE64 and BASE32 decodes only: a git
    SHA-1, a sha256 sum, a lock-file integrity hash and a hex column dump are
    all of this shape, and decoding each one as base64/base32 is what filled
    the token budget on an ordinary ``git log`` (measured: 12,000 such
    tokens in 400 kB). The hex decode still runs on it, so a key written as
    hex is found exactly as before, and a base64 or base32 spelling of a key
    is never pure hex -- the alphabets do not overlap enough for a whole
    token to be both.
    """
    return len(body) >= 16 and _PURE_HEX.match(body) is not None


def _value_in_token(body: str, raws) -> bool | None:
    """Whether any of *raws* is inside a decoding of *body*; ``None`` when
    none was found in what was read and a blob was cut at the inflate cap
    (the rest of it was never searched)."""
    cut = False
    for name, blob in _decodes(body,
                               skip_b64=_hex_digest_or_long_hex(body)):
        if any(raw in blob for raw in raws):
            return True
        cut = cut or _overflowed(name)
    return None if cut else False


def _cannot_hold(body: str, need: int) -> bool:
    """Whether NO decoding of *body* could contain a value of *need* bytes.

    Exact for the two plain families, decided from the length alone: base64
    is the widest (4 characters to 3 bytes), base32 is 8 to 5, hex is 2 to 1.
    A pure-hex token is not decoded as base64/base32
    (:func:`_hex_digest_or_long_hex`), so for it only the hex ratio applies.

    A token that STARTS with a compression magic (zlib ``0x78``, gzip
    ``1f 8b``) is never excluded: the blob it decodes to can inflate back to
    far more than its own length -- 52 base64 characters of gzip carried a
    48-byte key, which the floor said was impossible -- and that spelling is
    one of the ones this module exists to catch.

    A token that cannot hold the value is not decoded and does not count
    against ``_MAX_TOKENS``: the cap bounds decode WORK, and an ordinary
    SHA-1 line costs none. That is what stopped a plain ``git log`` from
    reaching the cap at all -- on the base every one of its 5,700 commit
    hashes was counted.
    """
    if body[:1] == "H" and body[:2] == "H4":
        return False                     # base64 of gzip framing: may inflate
    if _hex_digest_or_long_hex(body):
        return len(body) // 2 < need
    return len(body) * 3 // 4 < need


def redact_secrets(text: str, secrets) -> str:
    """*text* with the encoded forms of EVERY value in *secrets* removed.

    The single pass :func:`redact_secret` cannot make: it decodes each token
    of ``text`` ONCE and looks for all the values in the result, where
    calling :func:`redact_secret` per value decodes every token once per
    value. The values are the ones a caller resolves once and hands to a
    whole sequence of texts (``scrub_secrets``), so they are not resolved
    here.

    Returns :data:`INCOMPLETE` when the decoded pass reached ``_MAX_TOKENS``,
    or when a token inflated past ``_MAX_INFLATED`` with no value in the part
    that was read.
    """
    raws = [s.encode("utf-8", "surrogateescape") for s in secrets if s]
    if not text or not raws:
        return text
    need = min(len(r) for r in raws)
    # The backslash-escaped spelling first, and whole runs at a time: it is
    # the one form the token loop below cannot reach (``\x6b`` is not a
    # base64, base32 or hex token), and it leaked through every caller of
    # this pass on the base.
    text = _redact_escaped_runs(text, raws, need)
    if text == INCOMPLETE:
        return INCOMPLETE
    out: list[str] = []
    last = 0
    n = 0
    for m in _TOKEN.finditer(text):
        body = m.group(0)
        if len(body) < 12 or _cannot_hold(body, need):
            continue
        n += 1
        if n > _MAX_TOKENS:
            return INCOMPLETE
        found = _value_in_token(body, raws)
        if found is None:
            return INCOMPLETE            # a blob cut at the inflate cap
        if found:
            out.append(text[last:m.start()] + "[redacted:credential]")
            last = m.end()
    out.append(text[last:])
    return "".join(out)


def redact_secret(text: str, secret: str) -> str:
    """*text* with every form of *secret* (:func:`secret_in`) removed.

    The patterns run first, then the decoded pass over what is left. A token
    that DECODES to something holding the key is removed whole rather than
    rewritten: a partial re-encoding of it could hold the remainder.

    Returns :data:`INCOMPLETE` when the decoded pass reached
    ``_MAX_TOKENS``: the base returned the text as if it had been searched
    from end to end, and a text whose key sat past the cap kept it.
    """
    if not text or not secret:
        return text
    for _name, pattern in credential_forms(secret):
        text = pattern.sub("[redacted:credential]", text)
    if not _decoded_form(text, secret):
        return text
    return redact_secrets(text, [secret])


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

    Returns :data:`INCOMPLETE` when any value's decoded pass reached
    ``_MAX_TOKENS``: the base looked for each value in turn, decoded every
    token per value, and broke at the cap without saying so.

    One pass, not one per value. The per-value call decoded each token of
    the text once per held value (six values: six full decodes of a 400 kB
    ``git log``, measured 2.70 s); :func:`redact_secrets` decodes each token
    once and looks for all of them in the result. A token that is pure hex
    of digest length is not decoded as base64/base32 for that pass, which is
    what makes the cost linear on an ordinary hash-heavy text.
    """
    if not text or not values:
        return text
    ordered = sorted({v for v in values if v}, key=len, reverse=True)
    try:
        # The separator-tolerant PLAIN form of each value runs first: it
        # catches a spaced or zero-width spelling by matching, not by
        # decoding, and it is the one spelling the decoder cannot reach.
        for secret in ordered:
            text = _tolerant(secret, ignore_case=True).sub(
                "[redacted:credential]", text)
        # The other eight spellings (reversed, rot13, percent-encoded, JSON
        # escaped, base64, base32, hex) are patterns -- the decoder cannot
        # reach a BACKSLASH-escaped or rot13 spelling, which is why they
        # exist -- and they are what the base ran unconditionally: 8 full
        # scans of the text per value, measured at 0.072 s of a 0.088 s
        # scrub of a 400 kB text with six values.
        #
        # They are gated on ONE cheap test instead of eight expensive ones.
        # Every one of them is a spelling of the value, so a spelling of the
        # value with its separators removed (``branch_cage._Spread`` uses the
        # same trick on the same forms) is a substring of the text with its
        # separators removed. When it is not, no pattern can match and the
        # scans are skipped; when it is, they run and decide exactly as
        # before.
        #
        # ONE fold for all the values, not one per value: the strip is a
        # regex pass over the whole text (measured 21 ms at 400 kB) and six
        # values made it six passes -- 0.32 s of a 0.41 s scrub, more than
        # everything it gated. The folded text is the same question for
        # every value.
        stripped = _folded_text(text)
        for secret in sorted(ordered, key=len):
            if _spelled_in(stripped, secret):
                for _name, pattern in credential_forms(secret):
                    text = pattern.sub("[redacted:credential]", text)
        # The BACKSLASH-escaped spelling (``\x6b\x69\x74...``, what
        # ``json.dumps`` and ``repr`` emit for a string that had to be
        # quoted) is the one spelling NO pattern above reaches and the token
        # decoder cannot see either: ``\x6b`` is not a base64 or hex run. It
        # belongs to the single decode pass, so it is done in
        # :func:`redact_secrets` -- there it also serves
        # :func:`redact_secret`, and its ``INCOMPLETE`` reaches this
        # function's caller unchanged.
        return redact_secrets(text, ordered)
    except Exception:
        # FAIL CLOSED (LOW, reviewer of rtx): this used to ``return text``.
        # A value whose forms pass raised -- a pattern that would not
        # compile, a value that is not the string it claims to be -- left
        # the text UNREDACTED in the one place the caller trusts to have
        # removed the held value, and the exact pass above cannot make up
        # for it (an ENCODED value is not removed by ``str.replace``). An
        # answer that says the scan did not finish is what
        # :func:`scrub_secrets` withholds on.
        return INCOMPLETE
