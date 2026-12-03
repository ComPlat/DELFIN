"""No tracked file carries a colleague's name, a site host name, a site
address or a real home path.

Data minimisation (GDPR Art. 5(1)(c)) for a public repository: a field
report is cited by its date and its technical content, never by who
filed it; a test that needs a host, an address or a home uses a
stand-in. `test_no_account_name_is_committed.py` covers the account
shape; this file covers the rest.

Rules, each over the text of every file `git ls-files` lists:

- ``node``: the site's node names (``uc3n`` and digits) -- login and
  compute nodes alike. Stand-ins: ``login01``, ``node024``.
- ``site_ip``: an address in the institution's /16 block (the two
  leading octets are in `_PATTERNS`).
  Stand-in: RFC 5737 documentation addresses (192.0.2.x).
- ``institution_mail``: an institutional mail of the account shape
  (two letters, four digits, at a kit.edu domain).
- ``session_scratch``: a session scratch path that encodes a home
  directory (``/tmp/<tool>-<uid>/-home-<name>-...``).
- ``home``: a top-level ``/home/<name>`` whose name is not one of the
  stand-ins in `_HOME_STAND_INS`. A new test picks one of those.
- ``name``: a word whose salted hash is in the guard's name-hash set --
  colleagues'
  first names and the site's group-account names. Ambiguous names (one
  is also a month abbreviation) count only in the possessive form. The
  names are not written here; the hashes keep them out of the text, they
  do not keep them secret from someone who guesses a first name.

Allow-list: the name rule skips `_ATTRIBUTION_FILES` (the citation and
the README's reference list name authors on purpose). Nothing else is
exempt, this file included.

Rejected: a plain deny-list of names (it would publish what it guards);
an allow-list of files per rule (it grows quietly); a generic IPv4 rule
(public resolvers and documentation addresses are legitimate in tests).
Measured cost: one pass over the tracked tree (64 MB of text), 2.9 s.
"""

from __future__ import annotations

import pathlib
import subprocess

import pytest

# The rules live in the PRODUCT (delfin/agent/personal_data.py) since the
# share gate (skill_share.publish_package) has to run them at the border
# where an automation leaves a machine; this file imports them back and
# still enforces them over the tracked tree. One definition, two users.
from delfin.agent.personal_data import (ATTRIBUTION_FILES as
                                        _ATTRIBUTION_FILES,
                                        HOME_STAND_INS as _HOME_STAND_INS,
                                        PATTERNS as _PATTERNS,
                                        _BINARY, findings as _findings,
                                        salted_hash as _h)

_ROOT = pathlib.Path(__file__).resolve().parents[1]

def _tracked() -> list[str]:
    out = subprocess.run(["git", "ls-files"], cwd=str(_ROOT),
                         capture_output=True, text=True, timeout=120)
    return [line for line in out.stdout.splitlines() if line.strip()]


def _readable(rel: str) -> str:
    path = _ROOT / rel
    if path.suffix.lower() in _BINARY:
        return ""
    try:
        return path.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return ""


def test_git_is_available_or_this_checks_nothing():
    files = _tracked()
    assert files, "git ls-files returned nothing; this guard is blind"
    assert "tests/test_no_personal_data_is_committed.py" in files


def test_no_tracked_file_carries_personal_data():
    offenders: dict[str, list] = {}
    for rel in _tracked():
        text = _readable(rel)
        if not text:
            continue
        found = _findings(text, names=rel not in _ATTRIBUTION_FILES)
        if found:
            offenders[rel] = sorted(set(found))[:3]
    assert not offenders, (
        "personal or site data in a public file: "
        + "; ".join(f"{f} {v}" for f, v in sorted(offenders.items())[:10]))


# -- the guard's own shape -------------------------------------------------
# Every refused sample is assembled from parts, so this file stays clean.

@pytest.mark.parametrize("rule, sample", [
    ("node", "ssh " + "uc3" + "n990" + " && tmux attach"),
    ("node", "NODELIST " + "uc3" + "n024"),
    ("site_ip", "rate limit exceeded for " + "141.52" + ".0.1"),
    ("institution_mail", "zz" + "0000" + "@" + "kit.edu"),
    ("session_scratch", "/tmp/" + "tool-1000/" + "-home-" + "someone-x/"),
    ("home", "/home/" + "rosalind" + "/calc"),
])
def test_each_rule_refuses_a_planted_sample(rule, sample):
    assert rule in {r for r, _ in _findings(sample)}, sample


def test_a_name_hash_refuses_the_name_and_its_variants():
    planted = frozenset({_h("zzplanted")})
    for sample in ("Zzplanted's report", "a zzplanted_style case",
                   "TADFs-Zzplanted_3", "finds_zzplanteds_case"):
        assert _findings(sample, name_hashes=planted), sample


def test_a_possessive_hash_refuses_only_the_possessive():
    planted = frozenset({_h("zzmonth")})
    assert _findings("Zzmonth's runs", possessive_hashes=planted)
    assert not _findings('["Zzmonth", 100]', possessive_hashes=planted)


@pytest.mark.parametrize("sample", [
    "ssh login01 && tmux attach -t delfin",
    "rate limit exceeded for 192.0.2.10",
    "https://ki-toolbox.scc.kit.edu/api/v1",
    "/tmp/session-1000/-srv-work-projects/scratchpad",
    "/home/user/projects and /home/<grp>/archive and ~/home/x",
    "/pfs/data6/home/xy/xy_group/xy_user",
    "a field report (2026-06-13)",
])
def test_a_stand_in_passes(sample):
    assert not _findings(sample), sample


def test_the_allow_lists_stay_small():
    """A list that grows quietly stops being a guard."""
    assert _ATTRIBUTION_FILES == {"CITATION.cff", "README.md"}
    assert len(_HOME_STAND_INS) <= 25
