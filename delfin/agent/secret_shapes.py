"""The credential SHAPES the output guard redacts, as compiled patterns.

Moved out of :mod:`delfin.agent.output_guard` unchanged (the module had
grown past the agent framework's module budget); the guard imports every
name from here and keeps the ordered pipeline (``_SECRET_CHECKS``), the
plausibility checks and the redaction itself. A caller that reads a shape
(``swarm.land`` and its decoded search) keeps reading it through the guard.
"""

from __future__ import annotations

import re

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
#
# This later pass (the first-pass spelling is ``_AT_A_BOUNDARY``) also takes
# what that one leaves: JSON's ``:\/\/`` spelling of ``://``, a password of
# one or two characters (the first pass asks for three; measured over 2000
# member logs, every 1-2 character URL password was a fixture like
# ``http://a:b@h``, a credential shape, and nothing else matched), and a raw
# ``@`` in the password. The userinfo runs to the LAST ``@`` of the
# authority, where urllib and curl split it, so ``u:pa55@word@h`` loses
# ``pa55@word``, not only ``pa55``. An inner ``@`` is taken only when another
# ``@`` follows before whitespace, a ``/``, a quote or ``< >``: each
# lookahead reads up to the next ``@``, which the match then consumes, so
# the pass stays linear.
# The user may be empty (``redis://:PW@host``, Redis's own spelling of a
# password with no user name). The password holds no ``[`` or ``]``: RFC 3986
# keeps both out of the userinfo, and without them a regex in source code
# (``ssh://(?:[^@/]+@)?``) is not read as a two-character password.
_URL_SCHEME_SEP = r"(?:://|:\\/\\/)"
_URL_PASSWORD = re.compile(
    r"(?i)(?<![a-z0-9+.\-])(?=[a-z0-9+.\-]*?[a-z])"
    r"[a-z0-9+.\-]*" + _URL_SCHEME_SEP + r"[^/\s:@]*:(?!\[redacted:)"
    r"((?:[^@\s/\[\]]|@(?=[^@\s/\"'<>]*@))+)@")

# A URL whose userinfo is ONE field, no ``:``: ``https://TOKEN@host``. That
# field is a user name (``ssh://git@host``) or a token used as one (GitHub,
# GitLab and Azure DevOps all accept ``https://<token>@host`` for git over
# HTTPS). Taken only when it reads as a token: 16 characters or more of the
# token alphabet, then the credential plausibility check
# (``output_guard._plausible_user_token``: two character classes, six
# distinct characters, or 32/40/64 hex, the shape of a classic token). A user
# name (``git``, ``alice``, ``no-password-here``) is left.
_URL_USER_TOKEN = re.compile(
    r"(?i)(?<![a-z0-9+.\-])(?=[a-z0-9+.\-]*?[a-z])"
    r"[a-z0-9+.\-]*" + _URL_SCHEME_SEP + r"([a-z0-9_.~%+\-]{16,})@")

# A ``user:password@host`` with no scheme, as a proxy variable spells it
# (``HTTPS_PROXY=u:p@proxy:3128``, ``u:p@h1:3128;v:p@h2:3128``). No scheme
# anchors it, so the shape around it does: it starts a token (the start of
# the text, or after whitespace, a quote, ``=``, ``(``, ``,`` or ``;``); the
# user is of the URL's unreserved alphabet, holds a letter (``10:30@home`` is
# a time) and is not ``mailto``/``sip``/``xmpp``/``acct`` (``mailto:a@b.c``
# names an address) or a mail header ``To:``/``Cc:``/``Bcc:``/``From:``; and
# a proxy's HOST follows: a bracketed IPv6 (a zone id allowed), a dotted IPv4,
# a name with a port, or a dotted name whose last label is letters (a
# top-level domain); a name holds a lower-case letter (a matrix product
# ``x:x@W`` has none) and is not ``sha<digits>``. Then a numeric port at most
# and the end of the token (a ``/`` or a full stop may close it). So an
# address (``a@b.c``), scp's ``git@host:path``, an image digest
# (``img:1.2@sha256:...``), ``--opt=X:ABC@123`` and ``ref:abc123@main/x``
# are left, and so is a host of one label with no port:
# ``ecosystem:name@version`` (the MCP preflight's allow-list entries,
# ``npm:x@1.0.0-beta.1``), a watch id ``ci:x@y``, a level of theory
# ``method:B3LYP@def2-TZVP`` and ``lambda v:v@h`` have that shape. The cost:
# a proxy value with neither a port nor a dot (``u:p@proxy``) is not taken.
# The password runs to the last ``@`` as in the URL rule. Linear: the user
# alphabet holds none of the start characters, so every ``:`` is reached from
# at most one start, and the password holds no ``:``, so the password runs of
# two starts never overlap.
_SCHEMELESS_PASSWORD = re.compile(
    r"(?:^|(?<=[\s\"'`=(,;]))(?!(?i:mailto|sips?|xmpp|acct|to|cc|bcc|from):)"
    r"(?=[A-Za-z0-9._~%+\-]*[A-Za-z])[A-Za-z0-9._~%+\-]+:(?!\[redacted:)"
    r"((?:[^\s@/:\"'`<>\[\]{}()\\]|@(?=[^\s@/:\"'`<>\[\]{}()\\]*@))+)@"
    r"(?:\[[0-9A-Za-z:.%]+\]|\d{1,3}(?:\.\d{1,3}){3}"
    r"|(?!sha\d)(?=[A-Za-z0-9.\-]*[a-z])"
    r"(?:(?:[A-Za-z0-9\-]+\.)+[A-Za-z]{2,63}|[A-Za-z0-9.\-]+(?=:\d)))"
    r"(?::\d{1,5})?(?=\.?(?:[\s\"'`,;)\]\\/]|\Z))")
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
    # The first-pass URL rule stops a password at its first ``@``
    # (``u:pa55@word@h`` kept ``word``): the rest of the userinfo, to the
    # last ``@`` before the host, goes into the same marker.
    "url-password": re.compile(
        r"\[redacted:url-password\](?:@[^@\s/\"'<>]*)+(?=@)"),
}
