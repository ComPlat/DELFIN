"""``scrub_secrets`` redacts the credential of every URL shape, not only
``scheme://user:password@host`` with a password of three characters.

Measured on the base of this branch (84231e0b6): the URL rule of the output
guard let five shapes through unchanged --

* JSON's ``:\\/\\/`` spelling of ``://`` (``http:\\/\\/u:p@h``);
* a ``user:password@host`` with no scheme (``HTTPS_PROXY=u:p@proxy:3128``);
* a token as the whole userinfo (``https://<token>@host``);
* a raw ``@`` inside the password (``u:pa55@word@h`` kept ``word``);
* a password of one or two characters (``http://a:b@h``).

Each case below leaks there and is redacted here; the controls (addresses,
scp targets, image digests, ``mailto:``, decorators and ``@`` in code, a user
name alone) come back byte for byte. Every password is spelt with ``PW``
(the one-character one is ``Q``) and every token with ``TK`` so that a
leak is a substring check; tokens are
assembled from pieces so this file holds no literal credential shape.
"""
from __future__ import annotations

import pytest

from delfin.agent import output_guard as og

import _deny_cost as C

_TOKEN = "TK" + "9aB3dE5fG7hJ9kL1mN2pQ4r"            # 24 chars, mixed
_HEX40 = "0123456789abcdef" * 2 + "e9f0a1b2"           # 40 hex

#: gap -> (text, kind the redaction must carry).
LEAKED = {
    "json escaped slashes": ('{"u":"http:\\/\\/alice:PWs3cret@h1\\/x"}', "url-password"),
    "json escaped, short": ('{"u":"https:\\/\\/a:PW@h\\/x"}', "url-password"),
    "scheme-less proxy value": ("HTTPS_PROXY=u:PW1@proxy:3128", "url-password"),
    "scheme-less list": ("u:PW1@h1:3128;v:PW2@h2.example", "url-password"),
    "scheme-less, trailing slash": ("HTTPS_PROXY=u:PW1@proxy:3128/", "url-password"),
    "scheme-less, sentence end": ("set u:PW1@proxy.example.", "url-password"),
    "scheme-less ipv6 zone": ("u:PW1@[fe80::1%eth0]:8080", "url-password"),
    "empty user": ("redis://:PWs3cret@cache:6379/0", "url-password"),
    "empty user, short": ("rediss://:PW@cache.example", "url-password"),
    "scheme-less in quotes": ('proxy = "svc:PWs3cret@10.0.0.7:8080"', "url-password"),
    "scheme-less ipv6": ("u:PW1@[::1]:3128", "url-password"),
    "scheme-less, raw at": ("u:pa55@PW@proxy:3128", "url-password"),
    "token as userinfo": (f"clone https://{_TOKEN}@github.com/o/r.git", "url-token"),
    "token as userinfo, json": (f'"https:\\/\\/{_TOKEN}@host\\/x"', "url-token"),
    "raw at in password": ("http://u:pa55PW@PWword@h/x", "url-password"),
    "raw at, short first part": ("http://u:PW@PW@h/x", "url-password"),
    "raw at, glued scheme": ("x_https://u:PW@PW@w@h/x", "url-password"),
    "two characters": ("http://a:PW@h", "url-password"),
    "one character": ("git clone https://bob:Q@example.org/r", "url-password"),
}


def _leaks(text: str) -> bool:
    # ``:Q@`` is the one-character password of the last case.
    return "PW" in text or "TK" in text or ":Q@" in text


@pytest.mark.parametrize("label", sorted(LEAKED))
def test_the_first_pass_alone_leaves_the_shape(label):
    """A CONTROL, green on the base as well: the rule the scan ran first,
    kept character for character (``_AT_A_BOUNDARY``), does not take the
    shape, so the test below is evidence of the new rows."""
    text, _kind = LEAKED[label]
    out = og._redact(text, og._AT_A_BOUNDARY["url-password"], "url-password", [],
                     group=1)
    assert _leaks(out), out


@pytest.mark.parametrize("label", sorted(LEAKED))
def test_the_credential_of_the_shape_is_redacted(label):
    text, kind = LEAKED[label]
    out = og.scrub_secrets(text, exact_values=())
    assert not _leaks(out), out
    assert f"[redacted:{kind}]" in out, out


def test_a_raw_at_goes_into_one_marker():
    """The userinfo runs to the LAST ``@`` (where urllib and curl split),
    so the host is kept and the password is one redaction."""
    out = og.scrub_secrets("see http://u:pa55@word@host.example/x ok",
                           exact_values=())
    assert out == "see http://u:[redacted:url-password]@host.example/x ok"


def test_a_scheme_less_proxy_keeps_its_name_and_host():
    out = og.scrub_secrets("HTTPS_PROXY=u:PW1@proxy:3128 NO_PROXY=x",
                           exact_values=())
    assert out == "HTTPS_PROXY=u:[redacted:url-password]@proxy:3128 NO_PROXY=x"


def test_a_classic_hex_token_in_the_user_field_is_redacted():
    """40 hex is a content hash elsewhere (``_plausible_secret`` keeps it),
    and a classic GitHub token in a URL's user field."""
    out = og.scrub_secrets(f"https://{_HEX40}@github.com/o/r", exact_values=())
    assert _HEX40 not in out and "[redacted:url-token]" in out, out


#: Byte for byte. None of them carries a password or a token.
CONTROLS = [
    "a@b.c", "mail a@b.c now", "write to first.last+tag@example.org",
    "git@github.com:org/repo.git", "user@host:path/to", "scp f user@host:/tmp",
    "ssh://git@host:22/repo", "https://alice@example.org/", "c://no-password-here@host",
    "https://firstname.lastname@example.org/",          # a user name, one class
    "img:1.2-slim@sha256:" + "ab" * 32, "ghcr.io/o/img:v1@sha256:" + "cd" * 32,
    "docker pull ubuntu@sha256:" + "ef" * 32,
    "run 'tool:7.2-intel@sha256' --rm",                 # a digest cut short
    "mailto:a@b.c", "[mail](mailto:a@b.c)", "sip:alice@atlanta.example.com",
    "@decorator\ndef f():\n    pass", "@functools.lru_cache(maxsize=1)",
    "y = obj@matrix", "y = a @ b", "z = x@W.T", "f = lambda x:x@W",
    "[CH3:1][C@H:2]([OH:3])", "C[C@@H](O)C(=O)O", "time 10:30@home",
    "--opt=X:ABCDEFG@123", '"ref:9ab12c345@main/x-y"', "10://u:pa55word9@h",
    "http://h1,http://h2", "https://h/x?a=b#c", "ERROR:x happened at a@b",
    "npm i @scope/pkg@1.2.3", "pip install pkg@git+https://example.org/r",
    # ``name:x@y`` with a host of one label and no port: DELFIN's own
    # ``ecosystem:name@version`` allow-list entries, a watch id, a level of
    # theory, code. A proxy host has a port, a dot or an IP.
    '"npm:left-pad@1.0.0-beta.1"', "pypi:torch@latest", "pypi:pkg@1.0.dev3", '"ci:x@y"',
    "method:B3LYP@def2-TZVP", "energy:-76.4@b3lyp", "f = lambda v:v@h",
    "job:42@node01", "tag:v1@repo", "python:3.11@main", "chown user:group@host",
    "To:bob@example.com", "Cc:x@y.org",
    "ssh://(?:[^@/]+@)?host",
]


@pytest.mark.parametrize("text", CONTROLS)
def test_a_text_without_a_url_credential_comes_back_byte_for_byte(text):
    assert og.scrub_secrets(text, exact_values=()) == text


# -- linear in the text -------------------------------------------------------

#: Hostile shapes for the new rows: long runs of what they start on, stop at
#: or look ahead over. Each built at two lengths (50k and 100k characters).
_HOSTILE = {
    "open json authority": lambda n: "a:\\/\\/" + "u" * n,
    "json schemes": lambda n: "a:\\/\\/u:" * (n // 8),
    "ats after a password": lambda n: "http://u:p" + "@" * n,
    "at-runs after a password": lambda n: "http://u:p" + "@a" * (n // 2),
    "at-runs, no host end": lambda n: "http://u:p" + "@a\"" * (n // 3),
    "user token run": lambda n: "https://" + "a1" * (n // 2),
    "user token runs": lambda n: "https://aB3dE5fG7hJ9kL1m" * (n // 24),
    "bare colons": lambda n: "a:" * (n // 2),
    "bare tokens": lambda n: " a:b@" * (n // 5),
    "bare ats": lambda n: "u:p" + "@" * n,
    "bare at-runs": lambda n: "u:p" + "@x" * (n // 2),
    "bare assignments": lambda n: "a=" * (n // 2) + "u:p@h",
    "bare equals in a password": lambda n: "x:" + "=a" * (n // 2),
    "bare host run": lambda n: "u:p@" + "a." * (n // 2) + "@",
    "bare ipv6": lambda n: "u:p@[" + ":" * n,
    "bare list": lambda n: "u:p@h;" * (n // 6),
    "bare dotted host": lambda n: "u:p@" + "a-." * (n // 3) + "1",
    "bare host, no port": lambda n: "u:p@" + "a" * n + ":",
    "bare hosts in a row": lambda n: " u:p@a.b" * (n // 8) + ".1",
    "rest markers": lambda n: "[redacted:url-password]" + "@a" * (n // 2),
}


def _scrub(text: str) -> str:
    return og.scrub_secrets(text, exact_values=())


@pytest.mark.parametrize("label", sorted(_HOSTILE))
def test_a_hostile_text_is_scrubbed_in_linear_time(label):
    """Through the whole scan, which runs every row: a new row that is
    quadratic on the shape shows here as growth."""
    make = _HOSTILE[label]
    try:
        ratio, t_small, t_large = C.growth_ratio(_scrub, make(50_000), make(100_000))
        spent = C.cpu_seconds(_scrub, make(100_000))
    except C.PatternHangs as exc:
        pytest.fail(f"{label}: {exc}")
    assert ratio < C.LINEAR_RATIO_MAX, (
        f"{label}: cost grew x{ratio:.1f} when the text doubled "
        f"({t_small:.6f}s -> {t_large:.6f}s)")
    assert spent < C.CPU_CEILING_S, f"{label}: {spent:.4f}s on 100k chars"
