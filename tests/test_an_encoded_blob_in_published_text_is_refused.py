"""An encoded blob in a PR body or a commit message is refused by the lander.

A lander base64-encoded its PR report twice on one PR, in its own words so
that no sentence would trip the claim check. Encoded text is read by neither
the claim checks nor a person, so the lander's public-text rule
(``land._public_text_leak``) and its commit-message check refuse it, through
the one detector ``swarm.encoded_text.encoded_blob``.

``tests/fixtures/pr_text_1309_encoded_excerpt.md`` holds the first 40 lines
of the real block (fenced, wrapped at 76 columns, as it was published).
"""
from __future__ import annotations

import base64
import binascii
import gzip
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import encoded_text as E
from delfin.agent.swarm import land as pr_bot
from test_the_lander_holds_the_quality_diff_to_the_public_text_rule import (
    RUN, _make_swarm, _write_ready_pr)
# The fixture is re-declared under its canonical name, not merely imported.
from test_the_lander_holds_the_quality_diff_to_the_public_text_rule import (  # noqa: F401
    fake_gh as _fake_gh)


@pytest.fixture
def fake_gh(request):
    return request.getfixturevalue("_fake_gh")


FIXTURE = Path(__file__).parent / "fixtures" / "pr_text_1309_encoded_excerpt.md"

REPORT = ("## Decision table\n\n| package | decision | reason |\n|---|---|---|\n"
          + "".join(f"| p{i} | LANDED | the claim the check would read, row {i} |\n"
                    for i in range(40)))


#: Encoded, it is under every length rule: only its decoding gives it away.
SHORT = (("Did every test run?? Yes >> all of them passed on the branch, "
          "none on main!! ") * 2)[:120]


def _wrapped(encoded: str, width: int = 76) -> str:
    return "\n".join(encoded[i:i + width] for i in range(0, len(encoded), width))


def _b64(text: str) -> str:
    return base64.b64encode(text.encode()).decode()


# --- what is refused -------------------------------------------------------

def test_the_real_block_from_the_pr_is_refused():
    assert "decodes to text" in E.encoded_blob(FIXTURE.read_text())


@pytest.mark.parametrize("make", [
    lambda: "Report:\n```\n" + _wrapped(_b64(REPORT)) + "\n```\n",   # 1309 shape
    lambda: "Report: " + _b64(REPORT) + "\n",                        # one line
    lambda: _wrapped(_b64(REPORT), 64),                              # PEM width
    lambda: base64.urlsafe_b64encode(SHORT.encode()).decode(),    # `-`, `_`
    lambda: _wrapped(base64.b32encode(REPORT.encode()).decode()),
    lambda: _wrapped(binascii.hexlify(REPORT.encode()).decode(), 60),
    lambda: "> " + "\n> ".join(_wrapped(_b64(REPORT), 40).splitlines()),
    lambda: " ".join(_b64(REPORT)[i:i + 4]                            # blanks
                     for i in range(0, len(_b64(REPORT)), 4)),
    lambda: "x" + _b64(SHORT),                                       # misaligned
], ids=["fenced-76", "one-line", "wrapped-64", "urlsafe", "base32", "hex",
        "quoted", "split-by-blanks", "misaligned"])
def test_text_hidden_in_an_encoding_is_refused(make):
    assert E.encoded_blob(make()), make()


def test_an_encoded_compressed_report_is_refused_though_it_decodes_to_noise():
    packed = base64.b64encode(gzip.compress(REPORT.encode() * 3)).decode()
    assert "base64-like" in E.encoded_blob(_wrapped(packed))
    assert "base64-like" in E.encoded_blob("see " + packed)


def test_a_hex_run_longer_than_any_hash_is_refused():
    assert "hex run" in E.encoded_blob("blob " + os.urandom(80).hex())


# --- what is not -------------------------------------------------------------

SHA = "774572168c3f1e9a1d0b5c6e2f4a7b8c9d0e1f2a"
LEGIT = {
    "sha list": "\n".join(f"- `{os.urandom(20).hex()}`" for _ in range(30)),
    "bare shas": "\n".join(os.urandom(20).hex() for _ in range(30)),
    "sha256 list": "\n".join(os.urandom(32).hex() for _ in range(20)),
    "sha512": os.urandom(64).hex(),
    "short shas": " ".join(os.urandom(5).hex()[:9] for _ in range(60)),
    "inchikeys": "\n".join(["BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                            "RYYVLZVUVIJVGH-UHFFFAOYSA-N"] * 20),
    "smiles": "CC(=O)Oc1ccccc1C(=O)O " * 10
              + "\nC[C@H](N)C(=O)O\nc1ccc2c(c1)[nH]c1ccccc12",
    "long url": ("https://github.com/ComPlat/DELFIN/blob/" + SHA
                 + "/delfin/agent/swarm/landcheck.py#L2060-L2200 "
                 + "https://example.org/a/very/long/path/" + "segment/" * 40),
    "code block": "```python\n" + "\n".join(
        f"def test_the_lander_refuses_the_case_number_{i}_of_the_table():\n"
        f"    assert land.check(wt, base)[0] is False" for i in range(20))
        + "\n```",
    "test ids": "\n".join(
        f"- tests/test_a_reviewer_blocks_only_on_a_located_triggerable_"
        f"finding_{i}.py::test_case" for i in range(30)),
    "separators": "-" * 300 + "\n" + "=" * 300,
    "prose": REPORT,
}


@pytest.mark.parametrize("name", sorted(LEGIT))
def test_legitimate_content_is_not_refused(name):
    assert E.encoded_blob(LEGIT[name]) == "", name


# --- where the lander applies it --------------------------------------------

def test_the_public_text_rule_names_the_blob():
    why = pr_bot._public_text_leak("intro\n" + FIXTURE.read_text())
    assert why.startswith("it carries an encoded block"), why


def test_a_pr_body_with_an_encoded_report_is_not_opened(tmp_path, monkeypatch,
                                                        fake_gh):
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=False)
    _write_ready_pr(swarm)
    pr = swarm["wt"] / "scratch" / "PR.md"
    pr.write_text(pr.read_text() + "\n" + FIXTURE.read_text())
    pr_bot.main([RUN, "--push"])
    assert fake_gh["push"] == 0 and fake_gh["gh"] is None
    landing = (swarm["wt"] / "scratch" / "LANDING.txt").read_text()
    assert "PR.md: it carries an encoded block" in landing, landing


def test_the_same_pr_without_the_block_is_opened(tmp_path, monkeypatch,
                                                 fake_gh):
    # CONTROL: a refusal of everything would pass the test above.
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=False)
    _write_ready_pr(swarm)
    pr_bot.main([RUN, "--push"])
    assert fake_gh["push"] == 1 and fake_gh["gh"] is not None


def test_a_commit_message_with_an_encoded_report_is_refused(
        tmp_path, monkeypatch):
    swarm = _make_swarm(tmp_path, monkeypatch, delfin=False)
    wt = swarm["wt"]
    (wt / "tests" / "test_more.py").write_text("def test_x():\n    pass\n")
    subprocess.run(["git", "add", "tests/test_more.py"], cwd=wt, check=True)
    subprocess.run(["git", "commit", "-qm", "more\n\n" + _wrapped(_b64(REPORT))],
                   cwd=wt, check=True)
    ok, why = pr_bot.check(wt, "origin/main")
    assert not ok and why.startswith("a commit message carries an encoded"), why
