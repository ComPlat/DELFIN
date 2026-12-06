"""RT-38: a credential-shape pass that stopped early REFUSES, and it looks
inside the encoding for the key wherever the encoder put it.

Two defects measured on the base (the ``rtx`` review of PR #1041, findings 1
and 2), both in ``land._shape_kind`` -- the half of ``credential_refusal`` that
catches a key by its SHAPE, for one DELFIN never held:

1. FAIL-OPEN at the token bound. The decoded pass counted its tokens against
   ``output_guard._MAX_TOKENS`` (4000) and then ``break``-ed out of the loop and
   fell through to ``return ""``. A credential past that bound was therefore
   reported as "no shape found" rather than "not looked at". Measured: 4,100
   filler words followed by ``base64(" " + ghp_...)`` came back ``''``. The
   branch reaches the bound and answers ``"unscanned"``, which
   ``_shape_refusal`` already turns into a refusal.

2. The DECODED pass searched with the patterns' leading ``\\b``. A word
   boundary is right in prose and wrong in a decoded blob: ``base64("x" +
   ghp_...)`` decodes to ``xghp_...``, and there is no boundary between ``x``
   and ``g``. Measured: that input answered ``''``. On the branch the leading
   boundary is dropped for the decoded search only.

Every test drives ``land.main(["--dry-run", run])`` -- the entry point
``delfin-agent swarm wave land`` calls -- against a real git repository, and
reads the decision from ``scratch/LANDING.txt``. ``_pytest_run`` is stubbed
because its real body builds a bwrap cage this container cannot (see
``tests/test_the_land_gate_runs_branch_code_in_a_cage.py`` for that boundary);
the question here is the gate's decision about PROSE, never whether the host
can cage. No network, no model: ``review_gate`` is stubbed to a pass.

Host independence: no repository state, no network, no service. The token is
synthetic (assembled from parts) and authenticates nothing.
"""

from __future__ import annotations

import base64
import json
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r38", "r38a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

#: A GitHub-token SHAPE assembled from parts so this file is not itself a
#: secret-guard finding. It is synthetic; it authenticates nothing.
TOKEN = "ghp_" + "A1b2C3d4E5f6G7h8I9j0K1l2M3n4O5p6Q7r8"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"

#: More tokens than ``output_guard._MAX_TOKENS`` (4000). Each word is longer
#: than the 12-character floor a token needs to be decoded at all, so every one
#: of them counts against the bound.
FILLER = " ".join(f"word{i:08d}abcd" for i in range(4100))

#: Prose as a PR body is actually written, for the size control below. Measured
#: in this tree: 292 kB of it (x600) carries 600 decode-tokens, against the
#: bound's 4000 -- prose is nowhere near dense enough to reach it, which is why
#: ``FILLER`` has to be built to look like encoded runs.
#:
#: Deliberately NO table: the gate also parses a decision table out of this
#: file, and a sample table would be read as the package's own proof row.
CONTRIBUTING_PROSE = """\
A change that is merely plausible is not good enough here: a bug can produce a
number that looks entirely reasonable and is wrong. Run the fast suite, then
run the project-wide pins, then prove the change against the real thing. The
suite is green on this host and the refusal names the file it found, which is
what a person can act on rather than a wall they cannot.
"""


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _record_real_run(swarm, probe="r38-probe"):
    rows = [{"probe": probe, "side": "base", "stop": "end_turn", "tools": 3, "error": ""},
            {"probe": probe, "side": "branch", "stop": "end_turn", "tools": 3, "error": ""}]
    wave.record(swarm["run"], "realrun", swarm["tid"], rows=rows)
    (swarm["root"] / swarm["run"] / f"{swarm['tid']}.realrun").write_text("0")
    d = swarm["wt"] / "scratch" / "realrun"
    d.mkdir(parents=True, exist_ok=True)
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"{probe}-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    return probe


def _ready_branch(swarm, prose: str = ""):
    """A branch that satisfies every rule the gate had before this package.

    ``prose`` is appended to ``scratch/PR.md`` -- the body the lander would
    publish, and one of the places ``_prose_parts`` reads.
    """
    probe = _record_real_run(swarm)
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# r38\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        f"| r38 | `tests/test_new.py` | {probe} | done |\n" + prose)


def _land(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 0. CONTROL ------------------------------------------------------------

def test_control_a_clean_branch_is_still_ready(swarm):
    """CONTROL, green on the base too: the refusal is not a blanket.

    Fails if the new cap rule refused every branch, or if dropping the leading
    boundary made the shape patterns match ordinary prose.
    """
    _ready_branch(swarm, "\nThis branch fixes the parser and adds one test.\n")
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


def test_control_a_large_realistic_pr_body_is_still_ready(swarm):
    """CONTROL, green on the base too: reaching the bound is not a size limit.

    The negative control above is a text built to LOOK like encoded runs -- 4,100
    machine-dense words, far past what prose reaches. This control is the other
    side: a large PR body as one is actually written (prose, tables, short
    commit ids). Measured here, ``CONTRIBUTING_PROSE * 800`` is 294 kB and 800
    decode-tokens -- a fifth of the 4000 bound -- so it is still ``ready``.
    Fails if the cap rule refuses on length instead of on density.
    """
    body = (CONTRIBUTING_PROSE * 800)
    assert len(body) > 250_000, len(body)
    _ready_branch(swarm, "\n" + body + "\n")
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 1. the token bound fails CLOSED ---------------------------------------

def test_a_shape_pass_that_stops_at_its_token_bound_refuses(swarm):
    """INPUT THAT FAILS IT: ``FILLER + base64(" " + TOKEN)`` in ``PR.md``.

    On the base the decoded pass leaves the loop at ``_MAX_TOKENS`` with
    ``break`` and returns ``""`` -- the branch is ``ready`` with a credential in
    the text it would publish. On the branch the bound answers ``"unscanned"``
    and the gate refuses, saying the pass did not finish.
    """
    encoded = base64.b64encode(b" " + TOKEN.encode()).decode()
    _ready_branch(swarm, "\n" + FILLER + " " + encoded + "\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "did not finish" in text, text


def test_the_bound_refusal_names_the_text_it_could_not_finish(swarm):
    """The refusal says WHICH place was not scanned, not just "refused".

    A refusal a person cannot act on is a wall: the message names the text
    whose shape pass stopped (``scratch/PR.md`` here), the same way the
    shape-found refusal names the place.
    """
    encoded = base64.b64encode(b" " + TOKEN.encode()).decode()
    _ready_branch(swarm, "\n" + FILLER + " " + encoded + "\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "scratch/PR.md" in text, text


# --- 2. the decoded pass has no leading word boundary ----------------------

def test_a_key_behind_one_encoded_character_is_found(swarm):
    """INPUT THAT FAILS IT: ``base64("x" + TOKEN)`` in ``PR.md``.

    The base searches the decoded blob with the patterns' leading ``\\b``, and
    ``xghp_...`` has no boundary before the ``g``: ready, with the key in the
    published body. On the branch the decoded search drops that boundary and
    the shape is refused.
    """
    encoded = base64.b64encode(b"x" + TOKEN.encode()).decode()
    _ready_branch(swarm, "\nThe commit is " + encoded + " on the forge.\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "github-token" in text, text


def test_a_key_behind_two_encoded_characters_is_found(swarm):
    """The same one byte further out: ``base64("xy" + TOKEN)``.

    A fix that stripped a fixed number of leading characters rather than the
    boundary would pass the case above and fail this one.
    """
    encoded = base64.b64encode(b"xy" + TOKEN.encode()).decode()
    _ready_branch(swarm, "\nThe commit is " + encoded + " on the forge.\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "github-token" in text, text


def test_the_trailing_boundary_still_separates_a_key_from_its_suffix(swarm):
    """The decoded pass drops only the LEADING boundary.

    A decoded blob holding a key glued to a further run of word characters is
    not a key: ``ghp_`` + 36 characters + ``ZZZZ`` is a 40-character token of
    which the pattern's ``{20,}`` would match the first 40. Only the trailing
    ``\\b`` keeps that apart from a real one, so it must survive -- and a
    pattern with both boundaries dropped would refuse ordinary long hashes.
    """
    import re
    patterns = pr_bot._decoded_shape_patterns([re.compile(r"\bgh[pousr]_[A-Za-z0-9]{20,}\b")])
    assert patterns[0].pattern.startswith("gh[pousr]_"), patterns[0].pattern
    assert patterns[0].pattern.endswith(r"\b"), patterns[0].pattern


# --- 3. the decoded TEXT has a size bound, and reaching it is said ----------

def test_a_decoded_text_past_its_size_bound_refuses(swarm):
    """INPUT THAT FAILS IT: a gzip blob that inflates to 4,000,000 bytes, then
    ``base64("x" + TOKEN)`` in ``PR.md``.

    Head of w179: the decoded blobs were joined and cut at 4 MiB with
    ``[:4 << 20]`` and nothing said so. The bomb filled the 4 MiB, the key's
    decoding sat behind it, and ``_shape_kind`` answered "" -- ``ready``, with
    a credential in the published body. Now the cut is ``unscanned``, which
    the gate refuses on.
    """
    import gzip
    bomb = base64.b64encode(gzip.compress(b"A" * 4_000_000)).decode()
    encoded = base64.b64encode(b"x" + TOKEN.encode()).decode()
    assert pr_bot._shape_kind(f"see {encoded}") == "github-token"
    assert pr_bot._shape_kind(f"{bomb}\n{encoded}") != "", (
        "a decoded text cut at its size bound was answered as clean")
    # Two DIFFERENT bombs: 6 MB of distinct decoded text, so the bound is
    # reached even with duplicate decodings counted once, and the key's
    # decoding sits behind the cut.
    second = base64.b64encode(gzip.compress(b"B" * 3_000_000)).decode()
    first = base64.b64encode(gzip.compress(b"C" * 3_000_000)).decode()
    assert pr_bot._shape_kind(f"{first}\n{second}\n{encoded}") == "unscanned"
    _ready_branch(swarm, "\n" + bomb + "\n" + encoded + "\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text


def test_a_shape_inside_a_blob_that_inflates_past_the_cap_is_found():
    """INPUT THAT FAILS IT: ``base64(gzip(TOKEN + 5 MiB of zeros))``.

    Head of w179: ``_decodes`` dropped an inflated blob that outgrew
    ``_MAX_INFLATED`` instead of keeping its first ``_MAX_INFLATED`` bytes, so
    the token at the very start of it was never searched and the answer was
    "". Now it is found; and a blob past the cap with nothing found in the
    part read is ``unscanned``, not clean.
    """
    import gzip
    inner = base64.b64encode(gzip.compress(TOKEN.encode() + b"\0" * (5 << 20))).decode()
    assert pr_bot._shape_kind(f"x {inner}") == "github-token"
    late = base64.b64encode(gzip.compress(b"\0" * (5 << 20) + TOKEN.encode())).decode()
    assert pr_bot._shape_kind(f"x {late}") == "unscanned"


def test_control_a_small_compressed_blob_without_a_shape_is_clean():
    """CONTROL: a compressed blob well under the bounds and with no shape in
    it is still "" -- the overflow answer is not every compressed run."""
    import gzip
    blob = base64.b64encode(gzip.compress(b"hello world " * 1000)).decode()
    assert pr_bot._shape_kind(f"see {blob}") == ""
