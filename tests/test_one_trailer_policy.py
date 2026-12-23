"""ONE trailer policy: the land stage checks and composes through one module.

The rule, in one sentence: a published commit message carries exactly one
``Co-Authored-By: DELFIN-Agent (<models>) <address>`` line and no ``Agent:``
line. Before ``delfin/agent/commit_policy.py`` the land stage carried its own
copies of the co-author and model expressions and composed the line with its
own f-string, CI's ``.github/ci/pr_hygiene.py`` its own ``Agent:`` expression,
and nothing pinned the two against each other.

A member's commits are squashed before they are published, so the stage asks
of them only whom they credit (``coauthor_refusal``); the message it composes
must pass the whole rule (``message_refusal``). The bash commit path's own
``Agent: <run>/<member>`` label is therefore not refused on a member branch --
every member commit carries it -- and is dropped by the squash.

RED on ``origin/main`` for the reason each test names: the module is absent
there, so every test that reads the shared definition fails at its first use
of it. The controls (pr_hygiene still refuses what it always refused) pass on
both trees.

What each test drives is the REAL component, not a copy of its logic:
* ``pr_hygiene`` is loaded the way its CI job runs it (a file-path import of
  the script) and its regex is compared with the policy's, expression to
  expression;
* the prompt block is asked through ``PromptLoader`` itself;
* the land stage is asked through ``land.squash_message`` and
  ``land.signers_refusal`` on a real throwaway repository, the way the lander
  asks it.
"""
from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import pytest

try:
    from delfin.agent import commit_policy as policy
except ImportError:  # base: the module this package adds does not exist there
    policy = None

REPO = Path(__file__).resolve().parents[1]
HYGIENE = REPO / ".github" / "ci" / "pr_hygiene.py"

AGENT_ADDR = "330454853+delfin-agent@users.noreply.github.com"


def _load_hygiene():
    spec = importlib.util.spec_from_file_location("pr_hygiene", HYGIENE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


H = _load_hygiene()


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


def _member_repo(tmp_path, monkeypatch, message: str):
    """A throwaway branch with one member commit carrying ``message``."""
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
    _git("add", "f.txt")
    _git("commit", "-qm", "base")
    _git("commit", "--allow-empty", "-qm", message)
    return land_mod, repo


def test_land_refuses_a_member_commit_crediting_another_account(tmp_path,
                                                                monkeypatch):
    """A second co-author line naming ANOTHER account is refused by number.

    The input that makes it fail: the foreign line; with the per-line check
    removed ``signers_refusal`` answers ``""``. Control: the same commit with
    the agent's line alone passes.
    """
    agent = "Co-Authored-By: DELFIN-Agent (m) <" + AGENT_ADDR + ">"
    land_mod, repo = _member_repo(
        tmp_path, monkeypatch,
        "work\n\n" + agent + "\n"
        "Co-Authored-By: Someone Else <9+other@users.noreply.github.com>")
    refusal = land_mod.signers_refusal(repo, "HEAD~1")
    assert "account number 9," in refusal, refusal
    subprocess.run(["git", "-C", str(repo), "commit", "--amend",
                    "--allow-empty", "-qm", "work\n\n" + agent],
                   check=True, capture_output=True)
    assert land_mod.signers_refusal(repo, "HEAD~1") == ""


def test_a_member_commit_from_the_bash_path_lands_with_one_clean_line(
        tmp_path, monkeypatch):
    """The shape every member commit has -- the bash path's co-author line,
    appended to a message that already carried one, plus its ``Agent:``
    label -- is not refused on the member branch, and the message the stage
    publishes from it carries exactly one line and no label.

    Refusing it at ``signers_refusal`` would refuse every swarm branch: the
    commit path writes the label whenever ``DELFIN_AGENT_LABEL`` is set,
    which ``wave._launch`` sets for every member.
    """
    agent = "Co-Authored-By: DELFIN-Agent (model-alpha) <" + AGENT_ADDR + ">"
    land_mod, repo = _member_repo(
        tmp_path, monkeypatch,
        "work\n\n" + agent + "\n" + agent + "\n"
        "Agent: wave-cpl/member-1 via provider-x\n")
    assert land_mod.signers_refusal(repo, "HEAD~1") == ""
    monkeypatch.chdir(repo)
    published, why = land_mod.squash_message(repo, "HEAD~1", "Add a thing")
    assert why == "", why
    assert policy.message_refusal(published, AGENT_ADDR) == ""
    assert published.lower().count("co-authored-by") == 1, published
    assert "Agent:" not in published


def test_message_refusal_refuses_a_doubled_agent_line():
    """Two agent lines pass line by line and credit one commit twice: the
    published-message rule refuses them as a whole."""
    agent = policy.coauthor_line(("m",), AGENT_ADDR)
    why = policy.message_refusal("t\n\n" + agent + "\n" + agent, AGENT_ADDR)
    assert "2 Co-Authored-By lines" in why, why
    assert policy.message_refusal("t\n\n" + agent, AGENT_ADDR) == ""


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
