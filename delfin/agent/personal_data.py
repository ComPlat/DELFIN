"""The personal-data rules of the repository, as a callable product check.

The same rules ``tests/test_no_personal_data_is_committed.py`` enforces
over the tracked tree live here, so the PRODUCT can run them at the
border where a person's automation leaves their machine for the shared
skills pack (``skill_share.publish_package``). Until now the rules only
existed in a CI test: a skill naming a site node or a colleague
exported happily and failed days later, in review.

Rules, each over one text (``findings``):

- ``node``: the site's node names (``uc3n`` and digits).
  Stand-ins: ``login01``, ``node024``.
- ``site_ip``: an address in the institution's /16 block.
  Stand-in: RFC 5737 documentation addresses (192.0.2.x).
- ``institution_mail``: an institutional mail of the account shape.
- ``session_scratch``: a session scratch path encoding a home directory.
- ``home``: a top-level ``/home/<name>`` whose name is not a stand-in.
- ``name``: a word whose salted hash is in ``NAME_HASHES``. The names
  themselves are not written here; the hashes keep them out of the text,
  they do not keep them secret from someone who guesses a first name.

Rejected (as in the test): a plain deny-list of names (it would publish
what it guards); an allow-list of files per rule; a generic IPv4 rule.
"""

from __future__ import annotations

import hashlib
import re

__all__ = [
    "PATTERNS", "HOME_STAND_INS", "ATTRIBUTION_FILES",
    "findings", "salted_hash",
]

_BINARY = {".png", ".jpg", ".jpeg", ".gif", ".pdf", ".gbw", ".ico", ".woff",
           ".woff2", ".zip", ".gz", ".xlsx", ".docx", ".so"}

#: rule -> (literal every match contains, pattern). The literal is a
#: substring test that skips the regex on most files.
PATTERNS: dict[str, tuple[str, re.Pattern]] = {
    "node": ("uc3n", re.compile(r"\buc3n\d+\b")),
    "site_ip": ("141.52.", re.compile(r"\b141\.52\.\d{1,3}\.\d{1,3}\b")),
    "institution_mail": ("kit.edu", re.compile(
        r"\b[a-z]{2}\d{4}@(?:[\w-]+\.)*kit\.edu\b")),
    "session_scratch": ("-home-", re.compile(r"/tmp/[A-Za-z]+-\d+/-home-")),
}

_HOME_RE = re.compile(r"(?<![\w.~-])/home/([A-Za-z_][A-Za-z0-9_.-]*)")

#: The stand-ins tests already use for a home directory. A new one is
#: added here with the test that needs it, never a real account.
HOME_STAND_INS = frozenset({
    "a", "ab", "alice", "dev", "exampleuser", "fixtureacct", "foo", "grp",
    "jdoe42", "ka", "localuser", "me", "other", "other_user", "someone",
    "someone-else", "u", "u12345", "user", "x", "xy_fake",
})

_SALT = "delfin-personal-data-guard-v1:"

#: sha256(_SALT + lowercase word)[:24]. Matched against every word.
NAME_HASHES = frozenset({
    "752c064907be1ba4af099fb0",
    "3566d595b83c569789798b5a",
    "47d34e0840ad03bef016336b",
    "35663ac3f1833477a6ea6a75",
    "8502466158414eef14dffcbc",
    "bd0cf1ee584bdcd6aa6ea7a9",
    "7bb2ff9daa151d6b87959d5a",
})

#: Matched only in the possessive (``<name>'s``): the word is also an
#: ordinary token elsewhere.
POSSESSIVE_HASHES = frozenset({
    "9bf62ba94cbebda278dd5d17",
})

ATTRIBUTION_FILES = frozenset({"CITATION.cff", "README.md"})

_WORD_RE = re.compile(r"[A-Za-z]+")
_POSSESSIVE_RE = re.compile(r"\b([A-Za-z]+)'s\b")


def salted_hash(word: str) -> str:
    """The guard's hash of a word (the form ``findings`` compares)."""
    return hashlib.sha256((_SALT + word.lower()).encode()).hexdigest()[:24]


def findings(text: str, *, names: bool = True,
             name_hashes: frozenset = NAME_HASHES,
             possessive_hashes: frozenset = POSSESSIVE_HASHES,
             _cache: dict = {}) -> list[tuple[str, str]]:
    """``(rule, matched text)`` for every rule that fires on ``text``. A
    name is reported by its hash, so a failure message does not repeat
    it."""
    out: list[tuple[str, str]] = []
    for rule, (literal, rx) in PATTERNS.items():
        if literal in text:
            out += [(rule, m.group(0)) for m in rx.finditer(text)]
    for m in (_HOME_RE.finditer(text) if "/home/" in text else ()):
        name = m.group(1).rstrip(".-")
        if name not in HOME_STAND_INS:
            out.append(("home", m.group(0)))
    if names:
        for key in {w.lower() for w in _WORD_RE.findall(text)}:
            # The word, and the word less a trailing "s" (a plural or a
            # possessive written without the apostrophe).
            for form in (key, key[:-1]) if key.endswith("s") else (key,):
                h = _cache.get(form)
                if h is None:
                    h = _cache[form] = salted_hash(form)
                if h in name_hashes:
                    out.append(("name", h))
        for word in (set(_POSSESSIVE_RE.findall(text))
                     if "'s" in text else ()):
            h = salted_hash(word)
            if h in possessive_hashes:
                out.append(("name", h))
    return out
