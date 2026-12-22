"""ONE trailer policy: every producer and every checker agree (package cpl).

The rule, in one sentence: a published commit message carries exactly one
``Co-Authored-By: DELFIN-Agent (<models>) <address>`` line and no ``Agent:``
line. Before this module the rule was spelled four times and the bash commit
path contradicted it: ``api_client._commit_trailer_value`` appended an extra
``Agent: <label>`` line beside the co-author line, which CI's
``.github/ci/pr_hygiene.py`` refuses -- so a member whose commits passed
through the commit path could not pass the PR step, and three waves' members
built their commits with ``git commit-tree`` / ``git update-ref`` instead,
sidestepping the commit path AND every check that reads the message
(night-recall zz-fix, SQC engine-spike, night-sec-refs).

RED on ``origin/main`` for the reason each test names:
``delfin/agent/commit_policy.py`` and ``scratch/api_client.patch`` are not
there yet, so every test that reads the shared definition or the producer
patch fails at the import/assert. The control tests (a plain commit stays
clean; pr_hygiene still refuses what it always refused) pass on both trees.

What each test drives is the REAL component, not a copy of its logic:
* the patched producer runs in a child process whose PYTHONPATH is a tree
  assembled from ``git archive HEAD delfin`` plus the branch's
  ``scratch/api_client.patch`` applied with ``git apply`` -- the same patch a
  person applies, checked against the real file, then imported and called;
* ``pr_hygiene`` is loaded the way its CI job runs it (a file-path import of
  the script) and its regex is compared with the policy's, expression to
  expression;
* the prompt block is asked through ``PromptLoader`` itself;
* the land stage is asked through ``land.squash_message`` on a real throwaway
  repository, the way the lander asks it.
"""
from __future__ import annotations

import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

try:
    from delfin.agent import commit_policy as policy
except ImportError:  # base: the module this package adds does not exist there
    policy = None

REPO = Path(__file__).resolve().parents[1]
PATCH = REPO / "tests" / "fixtures" / "api_client_producer.patch"
HYGIENE = REPO / ".github" / "ci" / "pr_hygiene.py"

AGENT_ADDR = "330454853+delfin-agent@users.noreply.github.com"


def _load_hygiene():
    spec = importlib.util.spec_from_file_location("pr_hygiene", HYGIENE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


H = _load_hygiene()


# ---------------------------------------------------------------------------
# The producer: what the commit path appends
# ---------------------------------------------------------------------------

def test_the_commit_path_appends_nothing_the_pr_step_refuses(tmp_path):
    """A member-style commit through the REAL commit path passes pr_hygiene.

    On ``origin/main`` this is RED at the first assert: the producer patch
    the package promises a person is not in that tree. On the branch it
    assembles the branch's own patch onto the real ``api_client.py`` (``git
    apply``, no repo needed), imports the patched module in a child process,
    and asks it what the commit path appends when a swarm label is set --
    the situation that made members reach for commit-tree. The failing
    input is exactly that situation: ``DELFIN_AGENT_LABEL`` set; the answer
    must be ONE co-author line and no ``Agent:`` line.
    """
    assert PATCH.exists(), (
        f"{PATCH} is missing: the producer of the Agent: line lives in the "
        "protected api_client.py, and the package ships its change as this "
        "patch for a person to apply")

    tree = tmp_path / "tree"
    tree.mkdir()
    # The delfin/ tree copied from REPO: this test must run in a plain
    # `git archive` copy too, where no git repository exists to archive
    # from (git archive HEAD delfin exits 128 there). The tree the proof
    # needs is the package source itself; copying it works in both shapes.
    # A few sources carry permission bits the sandbox refuses (the cage's
    # secret deny-list: a credentials module, wedell config envs) -- the
    # copy skips those per file instead of failing, and says so, so the
    # proof stays fail-closed about what it could not read.
    skipped = []
    def _copy2(src, dst):
        try:
            return shutil.copy2(src, dst)
        except PermissionError:
            skipped.append(str(src))
            return dst
    shutil.copytree(REPO / "delfin", tree / "delfin", copy_function=_copy2)
    assert not skipped or all(
        "credentials" in s or s.endswith(".env") for s in skipped), (
        f"copy skipped unreadable files outside the cage's deny-list: {skipped}")
    # The patch a person applies, checked against the real file: if the
    # producer moves under it, this refuses loudly instead of rotting.
    subprocess.run(["git", "apply", "-p1", str(PATCH)], cwd=tree, check=True)

    # conftest.child_env: the child's ~/.delfin sinks follow a private HOME,
    # no credential crosses the process boundary (the suite's in-memory
    # redirects stop at it). PYTHONPATH and the label are this test's own.
    env = {**child_env(tmp_path),
           "PYTHONPATH": str(tree),
           "DELFIN_AGENT_LABEL": "wave-cpl/member-1 via provider-x"}
    code = (
        "import delfin.agent.api_client as A;"
        "A.set_commit_trailer_model('model-alpha');"
        "print(A._commit_trailer_value())"
    )
    out = subprocess.run([sys.executable, "-c", code], cwd=tmp_path,
                         env=env, capture_output=True, text=True, timeout=180)
    assert out.returncode == 0, out.stderr[-2000:]
    value = out.stdout.strip()
    assert "\n" not in value, (
        f"the commit path still appends more than one line: {value!r}")
    assert value == policy.coauthor_line(("model-alpha",), AGENT_ADDR), value
    # And the message it produces passes CI's PR step.
    msg = "Fix the thing\n\n" + value + "\n"
    assert H.problems([("a" * 40, msg)], "") == []


def test_the_producer_patch_names_only_the_trailer_change():
    """The shipped hunk touches exactly the trailer producer, nothing else.

    A person applies this file unseen; its scope must be checkable without
    reading 19k lines. RED on the base with the same reason as the test
    above: the patch file is not there."""
    assert PATCH.exists(), f"{PATCH} is missing"
    text = PATCH.read_text(encoding="utf-8")
    hunks = [ln for ln in text.splitlines() if ln.startswith("@@ ")]
    assert len(hunks) == 1, f"the patch must be exactly one hunk: {hunks}"
    assert "_commit_trailer_value" in text
    assert "commit_policy.coauthor_line" in text
    # The hunk REMOVES the Agent: line and adds no new one.
    removed = [ln[1:] for ln in text.splitlines() if ln.startswith("-")]
    added = [ln[1:] for ln in text.splitlines() if ln.startswith("+")]
    assert any("Agent: {label}" in ln for ln in removed), removed
    assert not any(ln.strip().startswith("Agent:") for ln in added), added


# ---------------------------------------------------------------------------
# The checkers: pr_hygiene, land, the prompt block -- one definition each
# ---------------------------------------------------------------------------

def test_pr_hygiene_and_the_policy_share_the_same_agent_trailer_expression():
    """CI's refusal and the shared definition are the SAME regex, not two
    that happen to agree today. pr_hygiene keeps its own compiled copy
    because the CI job sparse-checks-out ``.github/ci`` alone and cannot
    import delfin; this test is what stops the two drifting apart. RED on
    the base: commit_policy is absent there."""
    assert H.AGENT_TRAILER.pattern == policy.AGENT_TRAILER_RE.pattern

    # Behavioural parity on the inputs the rule was written for.
    for msg, want in [
        ("x\n\nAgent: zz-land\n", True),          # the swarm label line
        ("x\n\nAgent:\ttabbed\n", True),          # tab after the colon
        ("x\n\nAgents: not it\n", False),         # a different key
        ("Co-Authored-By: DELFIN-Agent (m) <a>\n", False),
        ("An Agent: inside prose mid-\nline\n", False),  # not a trailer
    ]:
        hygiene = [p for p in H.problems([("b" * 40, msg)], "")
                   if "Agent: trailer" in p]
        assert bool(hygiene) is want is policy.has_agent_trailer(msg), msg


def test_the_land_stage_checks_and_publishes_through_the_policy(monkeypatch,
                                                                tmp_path):
    """``land.squash_message`` on a real branch publishes exactly one agent
    line, keeps the writing model in its parentheses, and carries no
    ``Agent:`` line. Driven through the function the lander calls.

    RED on the base for the shared-definition reason: on main land carried
    its own copies of the two regexes and no module to point at; here the
    assertion is that what land returns is what ``publish_message`` returns.
    """
    from delfin.agent.swarm import land

    wt = tmp_path / "wt"
    wt.mkdir()

    def _git(*a, inp=None):
        return subprocess.run(["git", *a], cwd=wt, capture_output=True,
                              text=True, check=True, input=inp)

    monkeypatch.setattr(land, "coauthor_email", lambda: AGENT_ADDR)
    _git("init", "-q", "-b", "main")
    _git("config", "user.email", "person@example.com")
    _git("config", "user.name", "The Person")
    (wt / "base.txt").write_text("base\n")
    _git("add", "base.txt")
    _git("commit", "-q", "-m", "Base commit")
    base = _git("rev-parse", "HEAD").stdout.strip()
    (wt / "a.txt").write_text("one\n")
    _git("add", "a.txt")
    _git("commit", "-q", "-m",
         "Add a thing\n\n"
         f"Co-Authored-By: DELFIN-Agent (model-alpha) <{AGENT_ADDR}>\n"
         "Agent: wave-cpl/member-1 via provider-x\n")
    monkeypatch.chdir(wt)
    published, refusal = land.squash_message(wt, base, "Add a thing")
    assert refusal == "", refusal
    lines = [ln for ln in published.splitlines()
             if ln.strip().lower().startswith("co-authored-by")]
    assert len(lines) == 1, published
    assert lines[0] == policy.coauthor_line(("model-alpha",), AGENT_ADDR)
    assert "Agent:" not in published
    # The message land composes IS what the shared policy publishes.
    assert published == policy.publish_message(
        published.split("\n\nCo-Authored-By")[0], ("model-alpha",),
        AGENT_ADDR)


def test_the_prompt_block_writes_the_line_the_policy_formats(monkeypatch):
    """A member writing the trailer BY HAND copies the prompt block, so the
    block's line must be the policy's line byte for byte. RED on the base:
    on main the block composed its own f-string and the module to compare
    against did not exist."""
    from delfin.agent import prompt_loader

    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda: {"agent": {"commit_coauthor_email":
                                           "7@bot.example"}})
    loader = prompt_loader.PromptLoader()
    block = loader._commit_attribution_block(model="model-beta")
    want = policy.coauthor_line(("model-beta",), "7@bot.example")
    assert want in block, block


# ---------------------------------------------------------------------------
# Controls that pass on BOTH trees (the rule itself, not its new home)
# ---------------------------------------------------------------------------

def test_pr_hygiene_still_refuses_a_double_coauthor_free_but_agent_labeled_branch():
    """Control: the old defect (an Agent: line in a member's commit) is
    refused on the base AND the branch -- proof the new module did not
    weaken the CI step while unifying it."""
    found = H.problems([("c" * 40, "Fix y\n\nAgent: zz-fix\n")], "")
    assert any("Agent: trailer" in p for p in found), found


def test_coauthor_line_shape_and_account_number_parity():
    """The line the policy formats is the line land's signers check accepts,
    and a line carrying ANOTHER account's number is refused by both readings.
    The number, not the spelling, is what the forge credits."""
    line = policy.coauthor_line(("m1",), AGENT_ADDR)
    assert policy.line_refusal(line, AGENT_ADDR) == ""
    other = line.replace(AGENT_ADDR, "999+someone-else@users.noreply.github.com")
    why = policy.line_refusal(other, AGENT_ADDR)
    assert "999" in why and "330454853" in why, why
    # A person's own co-author line is refused too -- not the agent account.
    assert policy.line_refusal("Co-Authored-By: The Person <p@x>",
                               AGENT_ADDR) != ""


def test_strip_and_publish_keep_exactly_one_line():
    """Two co-author lines in, one (the agent's) out -- the compose rule."""
    text = ("Title\n\nbody\n"
            "Co-Authored-By: DELFIN-Agent (m) <a1>\n"
            "Co-Authored-By: Someone Else <a2>")
    out = policy.publish_message(text, ("m",), "a1")
    assert out.lower().count("co-authored-by") == 1
    assert out.endswith(policy.coauthor_line(("m",), "a1"))
    assert "Someone Else" not in out


def test_land_refuses_a_commit_that_carries_two_coauthor_lines(tmp_path,
                                                               monkeypatch):
    """A branch whose commit carries TWO Co-Authored-By lines is refused.

    RED on the base for the reason it names: ``land.signers_refusal`` read the
    co-author lines one at a time there, and a doubled line passed line by
    line -- crediting one commit to two contributors, exactly what the bash
    commit path produces when it appends its trailer to a message that
    already ended with one. The check is the MESSAGE-level rule the policy
    module owns (``first_refusal``); this mutant-gap test drives it through
    the real land stage over a real throwaway repository, the way the lander
    asks it. The input that makes it fail: a second ``Co-Authored-By`` line
    naming another account -- with the check removed, ``signers_refusal``
    answers ``""`` and this test fails on ``refusal != ""``.
    """
    import subprocess

    from delfin.agent.swarm import land as land_mod
    person = "person@example.invalid"
    monkeypatch.setattr(land_mod, "identity_email", lambda: person)
    monkeypatch.setattr(land_mod, "coauthor_email", lambda: AGENT_ADDR)

    repo = tmp_path / "wt"
    repo.mkdir()

    def _git(*args: str) -> None:
        subprocess.run(["git", "-C", str(repo), *args], check=True,
                       capture_output=True)

    _git("init", "-q", str(repo))
    _git("config", "user.name", "person")
    _git("config", "user.email", person)
    (repo / "f.txt").write_text("x\n")
    _git("add", "-A")
    _git("commit", "-qm", "base")
    _git("commit", "--allow-empty", "-qm",
         "work\n\nCo-Authored-By: DELFIN-Agent (m) <" + AGENT_ADDR + ">\n"
         "Co-Authored-By: Someone Else <9+other@users.noreply.github.com>")
    refusal = land_mod.signers_refusal(repo, "HEAD~1")
    assert refusal != "", (
        "signers_refusal accepted a doubled Co-Authored-By line; the "
        "message-level check the policy module owns was skipped")
    assert "2 Co-Authored-By lines" in refusal, refusal
    # the control: the same commit with ONE correct line passes cleanly
    _git("commit", "--amend", "--allow-empty", "-qm",
         "work\n\nCo-Authored-By: DELFIN-Agent (m) <" + AGENT_ADDR + ">")
    assert land_mod.signers_refusal(repo, "HEAD~1") == "", "one-line commit refused"


def test_coauthor_email_returns_the_configured_account(monkeypatch):
    """``coauthor_email()`` answers the CONFIGURED account, not the packaged
    default, when a setting exists -- and the packaged default when none does.

    Mutation gap this closes: ``negate_condition`` on ``if not email:`` (the
    fallback branch in ``coauthor_email``) flips the branch so a configured
    address is overwritten by the packaged default; every caller then checks
    the account the person never set. The input that makes it fail: a
    configured ``commit_coauthor_email`` different from the packaged default
    -- with the branch flipped, this test fails on ``email != CONFIGURED``.
    """
    if policy is None:  # base: the module this package adds does not exist
        pytest.fail("commit_policy missing on base; coauthor_email unresolved")

    from delfin.agent import prompt_loader  # noqa: F401  (import path check)
    configured = "configured-account@example.invalid"
    default = "default-account@example.invalid"

    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda: {"agent": {"commit_coauthor_email":
                                           configured}})
    monkeypatch.setattr("delfin.user_settings.DEFAULT_SETTINGS",
                        {"agent": {"commit_coauthor_email": default}})
    assert policy.coauthor_email() == configured, (
        "coauthor_email answered the packaged default for a configured "
        "account -- the fallback branch fired when it must not")

    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda: {"agent": {}})
    assert policy.coauthor_email() == default, (
        "coauthor_email answered nothing for an unset account -- the "
        "fallback to the packaged default did not fire")


def test_message_refusal_runs_line_checks_over_each_coauthor_line():
    """``message_refusal()`` runs ``line_refusal`` over every co-author line,
    so a single line with a WRONG account is refused by the message-level
    check as well.

    Mutation gap this closes: ``negate_condition`` on ``if why:`` turns the
    per-line loop into a no-op -- a message with one co-author line naming
    ANOTHER account passes ``message_refusal`` although ``line_refusal``
    refuses it. The input that makes it fail: one co-author line with a
    foreign account -- with the branch flipped, ``message_refusal``
    answers ``""`` and this test fails on ``refusal != ""``.
    """
    if policy is None:  # base: the module this package adds does not exist
        pytest.fail("commit_policy missing on base; message_refusal unresolved")

    foreign = "Co-Authored-By: Someone Else <999+other@users.noreply.github.com>"
    refusal = policy.message_refusal("Title\n\n" + foreign, AGENT_ADDR)
    assert refusal != "", (
        "message_refusal accepted a co-author line naming another account; "
        "the per-line check inside the message-level loop was skipped")
    assert "999" in refusal and "330454853" in refusal, refusal

    # control: a line naming the agent's own account passes cleanly
    own = "Co-Authored-By: DELFIN-Agent (m) <" + AGENT_ADDR + ">"
    assert policy.message_refusal("Title\n\n" + own, AGENT_ADDR) == "", (
        "message_refusal refused the agent's own correctly shaped line")
