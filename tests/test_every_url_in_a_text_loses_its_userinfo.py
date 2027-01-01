"""``scrub.without_userinfo`` removes the userinfo of EVERY URL in a text.

The pattern it replaced anchored each match at the start of the text or
after whitespace, so only the first URL of a comma list lost its
credentials: ``http://a:b@h1,http://c:d@h2`` came back as
``http://h1,http://c:d@h2``. The same held for a URL after ``;``, a quote,
``(`` or ``=`` (``http_proxy=http://u:p@h``), and for JSON's ``:\\/\\/``;
a raw ``@`` in a password left the rest of the password in place. It also
cut the user name off every address and scp target (``a@b.c`` -> ``b.c``).

Each shape below leaks under the old pattern (kept here as the reference)
and is clean now; the controls come back byte for byte. ``user@host:path``
(scp) is no credential: it carries no password, so it stays.
"""
from __future__ import annotations

import json
import re

import pytest

from delfin.agent import scrub as S

import _deny_cost as C

#: The pattern as it shipped, the reference for "leaks on main".
_OLD = re.compile(r"((?:^|\s)(?:[A-Za-z][\w+.-]*://)?)[^\s/@]+@")


def _old(value: str) -> str:
    return _OLD.sub(r"\1", value)


#: shape -> (input, expected output). Every password and token is spelt
#: with ``PW``/``TK`` so a leak is a substring check.
SHAPES = {
    "comma list": ("http://a:PW1@h1,http://c:PW2@h2", "http://h1,http://h2"),
    "semicolon list": ("http://a:PW1@h1;http://c:PW2@h2",
                       "http://h1;http://h2"),
    "double quote": ('url="http://a:PW1@h1/x"', 'url="http://h1/x"'),
    "single quote": ("url='http://a:PW1@h1/x'", "url='http://h1/x'"),
    "json": (json.dumps({"u": "http://a:PW1@h1/x"}), '{"u": "http://h1/x"}'),
    "json escaped slashes": ('{"u":"http:\\/\\/a:PW1@h1\\/x"}',
                             '{"u":"http:\\/\\/h1\\/x"}'),
    "markdown link": ("[link](https://a:PW1@h1/x)", "[link](https://h1/x)"),
    "proxy env line": ("http_proxy=http://u:PW1@h:3128", "http_proxy=http://h:3128"),
    "at in password": ("http://u:PW@PW@h/x", "http://h/x"),
    "url after paren": ("(http://u:PW1@h)", "(http://h)"),
    "list of bare proxies": ("u:PW1@h1;v:PW2@h2", "h1;h2"),
}

#: Shapes the old pattern already handled: they must stay clean.
HELD = {
    "space list": ("http://a:PW1@h1 http://c:PW2@h2", "http://h1 http://h2"),
    "newline list": ("http://a:PW1@h1\nhttp://c:PW2@h2", "http://h1\nhttp://h2"),
    "git remote -v": (
        "origin\thttps://bob:PW1@github.com/o/r.git (fetch)\n"
        "origin\thttps://bob:PW1@github.com/o/r.git (push)",
        "origin\thttps://github.com/o/r.git (fetch)\n"
        "origin\thttps://github.com/o/r.git (push)"),
    "ssh": ("ssh://user:PW1@host:22/repo", "ssh://host:22/repo"),
    "ftp": ("ftp://user:PW1@ftp.example.org/f", "ftp://ftp.example.org/f"),
    "postgres": ("postgres://user:PW1@db:5432/x", "postgres://db:5432/x"),
    "scheme with plus": ("mongodb+srv://user:PW1@c.example.net/db",
                         "mongodb+srv://c.example.net/db"),
    "token without colon": ("https://TK1@github.com/o/r", "https://github.com/o/r"),
    "ipv6 host": ("http://u:PW1@[2001:db8::1]:8080/x", "http://[2001:db8::1]:8080/x"),
    "percent-encoded": ("http://u%40x:PW%3APW%40@h/x", "http://h/x"),
    "bare proxy value": ("u:PW1@proxy:3128", "proxy:3128"),
    "bare ipv6": ("u:PW1@[::1]:3128", "[::1]:3128"),
}

#: Byte for byte: no userinfo, or no password in a bare token.
CONTROLS = [
    "", "plain text", "http://h1,http://h2", "http://proxy.lab:3128/",
    "https://h/x?a=b#c", "mail a@b.c now", "a@b.c", "mailto:a@b.c",
    "git@github.com:org/repo.git", "user@host:path/to", "scp f user@host:/tmp",
    "[x](https://h/x) a@b", "img:1.2-slim@sha256:" + "ab" * 32,
    "img:1.2@sha256:...", "x@", "@", "://", "a:b@ c", "ERROR:x happened",
    '{"k": "v@w"}', "time 10:30 at home", "\\/\\/u@h",
]


def _leaks(text: str) -> bool:
    return "PW" in text or "TK" in text


@pytest.mark.parametrize("label", sorted(SHAPES))
def test_the_shape_leaked_under_the_old_pattern(label):
    """A CONTROL, green on main as well: the reference really leaks, so
    the test below is evidence."""
    assert _leaks(_old(SHAPES[label][0]))


@pytest.mark.parametrize("label", sorted(SHAPES))
def test_every_url_in_the_text_loses_its_userinfo(label):
    given, expected = SHAPES[label]
    assert S.without_userinfo(given) == expected


@pytest.mark.parametrize("label", sorted(HELD))
def test_what_was_clean_stays_clean(label):
    given, expected = HELD[label]
    assert S.without_userinfo(given) == expected


@pytest.mark.parametrize("text", CONTROLS)
def test_a_text_without_userinfo_comes_back_byte_for_byte(text):
    assert S.without_userinfo(text) == text


def test_a_host_list_after_one_userinfo_keeps_its_hosts():
    assert S.without_userinfo("http://u:PW@h1,h2") == "http://h1,h2"
    assert S.without_userinfo("http://u:P;W@h") == "http://h"


def test_an_env_line_keeps_its_name():
    """The old pattern took ``NAME=`` away with the userinfo."""
    assert _old("HTTPS_PROXY=u:PW1@h:3128") == "h:3128"
    assert S.without_userinfo("HTTPS_PROXY=u:PW1@h:3128") == "HTTPS_PROXY=h:3128"


def test_the_child_env_proxy_list_loses_every_password(monkeypatch):
    monkeypatch.setenv("NO_PROXY", "localhost")
    monkeypatch.setenv("HTTPS_PROXY", "http://a:PW1@h1,http://c:PW2@h2")
    env = S.scrubbed_child_env(lambda: "/nonexistent-scratch")
    assert env["HTTPS_PROXY"] == "http://h1,http://h2"


#: Hostile shapes: long runs of what the patterns stop at, start on or
#: backtrack over. Each built at two lengths; the larger is 100 000 chars.
_HOSTILE = {
    "open authority": lambda n: "://" + "a" * n,
    "authority of ats": lambda n: "://" + "@" * n,
    "half schemes": lambda n: ":/" * (n // 2),
    "chained schemes": lambda n: "://:" * (n // 4),
    "colons after scheme": lambda n: "://a" + ":" * n,
    "list after userinfo": lambda n: "http://u:p@" + ",x" * (n // 2),
    "list of userinfo": lambda n: "http://" + "a:b@h;" * (n // 6),
    "bare colons": lambda n: "a:" * (n // 2),
    "bare tokens": lambda n: " a:b@" * (n // 5),
    "bare list": lambda n: "u:p@" + ";x@y" * (n // 4),
    "bare ats": lambda n: "u:" + "@" * n,
    "assignments": lambda n: "a=" * (n // 2) + "u:p@h",
    "brackets": lambda n: "u:p@[" + ":" * n,
    "quotes": lambda n: "\"x:" * (n // 3),
}


@pytest.mark.parametrize("label", sorted(_HOSTILE))
def test_a_hostile_text_is_scrubbed_in_linear_time(label):
    make = _HOSTILE[label]
    try:
        ratio, t_small, t_large = C.growth_ratio(
            S.without_userinfo, make(50_000), make(100_000))
        spent = C.cpu_seconds(S.without_userinfo, make(100_000))
    except C.PatternHangs as exc:
        pytest.fail(f"{label}: {exc}")
    assert ratio < C.LINEAR_RATIO_MAX, (
        f"{label}: cost grew x{ratio:.1f} when the text doubled "
        f"({t_small:.6f}s -> {t_large:.6f}s)")
    assert spent < C.CPU_CEILING_S, f"{label}: {spent:.4f}s on 100k chars"


#: A URL-valued variable holds one URL, or a list of them, and nothing
#: else: there every ``@`` before a host ends a userinfo, with or without
#: a password and whatever follows it. curl and pip take a scheme-less
#: ``TOKEN@proxy:3128`` as the user name ``TOKEN``; main stripped it.
URL_VALUES = {
    "token proxy": ("TK@proxy:3128", "proxy:3128"),
    "token proxy, no port": ("TK@proxy", "proxy"),
    "bare, odd port": ("u:PW@h:abc", "h:abc"),
    "bare mailto spelling": ("mailto:u:PW@h:3128", "h:3128"),
    "upper mailto spelling": ("MAILTO:x:PW@h", "h"),
    "at and semicolon in password": ("http://u:P@WX;Y@h", "http://h"),
    "bare at and semicolon": ("u:P@WX;Y@h:3128", "h:3128"),
    "trailing at": ("u:PW@h@", ""),
    "two urls still both": ("http://a:PW1@h1,http://c:PW2@h2",
                            "http://h1,http://h2"),
}


@pytest.mark.parametrize("label", sorted(URL_VALUES))
def test_a_url_valued_variable_loses_every_userinfo(label, monkeypatch):
    given, expected = URL_VALUES[label]
    monkeypatch.setenv("HTTPS_PROXY", given)
    env = S.scrubbed_child_env(lambda: "/nonexistent-scratch")
    assert env["HTTPS_PROXY"] == expected
    assert not _leaks(env["HTTPS_PROXY"])


def test_a_url_valued_variable_without_userinfo_is_unchanged(monkeypatch):
    for value in ("http://proxy:3128", "proxy.lab:3128",
                  "https://pypi.org/simple https://h/x?a=b#c"):
        monkeypatch.setenv("PIP_EXTRA_INDEX_URL", value)
        env = S.scrubbed_child_env(lambda: "/nonexistent-scratch")
        assert env["PIP_EXTRA_INDEX_URL"] == value
