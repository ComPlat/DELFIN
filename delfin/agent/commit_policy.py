"""One trailer policy for every commit an agent writes (package cpl).

The wave measured what a split policy costs. The bash commit path
(``api_client._commit_trailer_value``) appends ``Co-Authored-By: DELFIN-Agent
(<model>) <addr>`` plus an ``Agent: <label>`` line; CI's PR step
(``.github/ci/pr_hygiene.py``) refuses any ``Agent:`` trailer; the land stage
drops the co-author lines and composes one; the swarm delivery rule forbids
the ``Agent:`` line the producer itself writes. A member caught between a
commit path that writes what the checkers refuse built its commits with
``git commit-tree`` / ``git update-ref`` -- plumbing that sidesteps the
commit path and, with it, the trailer, the signers check and every stage
that reads the message (night-recall zz-fix, SQC engine-spike,
night-sec-refs). The fix is one definition the producers and checkers agree
on, which is this module.

The policy, in one sentence: a published commit message carries exactly one
``Co-Authored-By: DELFIN-Agent (<models>) <address>`` line -- the models in
its parentheses are how the writing model stays in the record -- and no
``Agent:`` line.

What lives here:

* :func:`coauthor_line` -- the one line, formatted;
* :func:`coauthor_email` -- the agent account's address, read through
  DELFIN's settings loader with the packaged default, ``""`` only when even
  that cannot be read (callers then fail closed, as each already did);
* :func:`line_refusal` -- why one co-author line is not the agent account's;
  the NUMBER in the address decides the forge credit, not the spelling;
* :func:`model_names` -- the models the branch's commits name, so the land
  line can name them all;
* :data:`AGENT_TRAILER_RE` / :func:`has_agent_trailer` -- no ``Agent:``
  trailer is part of the same rule;
* :func:`strip_coauthor` / :func:`publish_message` -- the message a squash
  merge publishes: the text with every co-author line dropped, and exactly
  one appended.

``.github/ci/pr_hygiene.py`` keeps its own copy of the two expressions
because CI's job checks out ``.github/ci`` alone (ci.yml sparse-checkout) and
cannot import this module; ``tests/
test_one_trailer_policy_across_every_commit_path.py`` pins that copy against
these definitions, so a drift fails the suite rather than the PR step.

Producers that read this module: the land stage (``swarm/land.py``) and the
prompt's attribution block (``prompt_loader``). The bash commit path is
protected against agent edits (``api_client`` is in
``_DEFAULT_PATH_PROTECTED_GLOBS``); its change -- dropping the ``Agent:``
line -- ships as ``scratch/api_client.patch`` with this branch, and the
``scratch`` file is pinned by the same test so the hunk cannot rot silently.
"""
from __future__ import annotations

import re

#: The agent's name, in the one form the trailer carries it. The model id --
#: or the comma-joined set, the land step's line -- stands in the parentheses.
AGENT_NAME = "DELFIN-Agent"

#: ``Co-Authored-By: Name <addr>`` in a commit message.
COAUTHOR_RE = re.compile(
    r"^\s*Co-Authored-By:\s*(?P<name>[^<]*?)\s*<(?P<addr>[^>]+)>\s*$",
    re.M | re.I)
#: The number a GitHub noreply address carries: ``<id>+<login>@users.noreply``.
ACCOUNT_NUMBER_RE = re.compile(r"^\s*(\d+)\+")
#: An ``Agent: <label>`` trailer -- the second line the commit path once
#: appended. The pattern is the expression CI's ``pr_hygiene.py`` uses
#: verbatim (head-anchored, trailer-block position, a space or tab after the
#: colon); the parity test fails if the two ever disagree.
AGENT_TRAILER_RE = re.compile(r"^Agent:[ \t]", re.M)
#: ``Co-Authored-By: DELFIN-Agent (<model>) <addr>``, the shape that names a
#: model: what the bash executor writes and what the land line must re-take.
MODEL_TRAILER_RE = re.compile(
    r"^\s*Co-Authored-By:\s*DELFIN-Agent\s*\(([^)\n]{1,80})\)\s*<", re.M | re.I)
#: The characters a model name may carry into the published line.
_MODEL_CHARS = re.compile(r"[^A-Za-z0-9._/:+-]")


def coauthor_email() -> str:
    """The address the agent's one line must carry, or ``""`` when unreadable.

    ``agent.commit_coauthor_email`` through DELFIN's own loader, falling back
    to the packaged default: the same resolution the bash executor used, so
    the gate and the commits it checks cannot disagree about which account is
    meant. Fail-closed: a settings store that cannot be read answers ``""``,
    and the land callers refuse rather than credit nobody.
    """
    try:
        from delfin.user_settings import DEFAULT_SETTINGS, load_settings
        agent = (load_settings() or {}).get("agent") or {}
        email = str(agent.get("commit_coauthor_email", "") or "").strip()
        if not email:
            email = str((DEFAULT_SETTINGS.get("agent") or {})
                        .get("commit_coauthor_email", "") or "").strip()
        return email
    except Exception:  # fail-closed: '' makes the callers say 'no account configured'
        return ""


def coauthor_line(models: "tuple[str, ...] | list[str]" = (),
                  email: str = "") -> str:
    """The one co-author line: ``Co-Authored-By: DELFIN-Agent (<models>) <addr>``.

    ``models`` empty leaves the parentheses off (a commit whose writer named
    no model); ``email`` empty calls :func:`coauthor_email` -- a caller that
    checked the account already passes it explicitly.
    """
    email = (email or coauthor_email()).strip()
    who = AGENT_NAME + (f" ({', '.join(models)})" if models else "")
    return f"Co-Authored-By: {who} <{email}>"


def line_refusal(line: str, account: str) -> str:
    """Why one message line is a co-author of someone other than ``account``.

    ``""`` for any line that is not a co-author line, and for one naming the
    agent account. The account number decides: a line spelled for the agent
    with another account's number renders in the forge's history as that
    other account's contribution, so it is refused as such, named by its
    number.
    """
    m = COAUTHOR_RE.match(line)
    if not m:
        return ""
    got = m.group("addr").strip()
    if got.lower() == str(account).strip().lower():
        return ""
    want = ACCOUNT_NUMBER_RE.match(str(account).strip())
    had = ACCOUNT_NUMBER_RE.match(got)
    if want and had and had.group(1) != want.group(1):
        return (f"a Co-Authored-By line carries account number {had.group(1)}, "
                f"not the agent account's {want.group(1)}: {line.strip()[:120]}")
    return ("a Co-Authored-By line is not the DELFIN agent account: "
            f"{line.strip()[:120]}")


def has_agent_trailer(message: str) -> bool:
    """True when ``message`` carries an ``Agent:`` trailer in its trailer block."""
    return bool(AGENT_TRAILER_RE.search(message or ""))


def message_refusal(message: str, account: str) -> str:
    """Why a whole commit ``message`` breaks the one-attribution rule, or ``""``.

    The rule is about the MESSAGE, not about each line on its own, and that is
    the difference a per-line check cannot make: an ``Agent:`` line is not a
    co-author line at all, so :func:`line_refusal` answers ``""`` for it, and
    two co-author lines that both name the agent account pass line by line
    although they credit one commit to two contributors. Both shapes are what
    the bash commit path produces on its own -- it appends its trailer to
    whatever message it is handed, so a message that already ended with one
    comes out doubled -- which is why the lander and CI's hygiene step have to
    answer them the same way.

    Absence of a co-author line is NOT refused here: a branch may carry
    commits the person wrote, and the lander's job over them is only to refuse
    attribution naming somebody else.
    """
    text = message or ""
    trailer = AGENT_TRAILER_RE.search(text)
    if trailer:
        line = text[trailer.start():].splitlines()[0].strip()
        return (f"carries an Agent: trailer ({line[:80]}); it is not part of "
                "a public commit")
    found = list(COAUTHOR_RE.finditer(text))
    if len(found) > 1:
        return (f"carries {len(found)} Co-Authored-By lines; exactly one names "
                "the agent")
    for match in found:
        why = line_refusal(match.group(0), account)
        if why:
            return why
    return ""


def first_refusal(body: str, account: str) -> str:
    """The first refusal over a ``git log --format=%B%x00`` body, or ``""``.

    Reading a log's message list is part of the rule, not of the caller: the
    ``%x00`` separator is what keeps two commits' messages apart (a blank line
    between them would let one commit's trailer block run into the next), and
    a caller that split lines instead would never see a whole message -- which
    is the shape the rule is about.
    """
    for message in (body or "").split("\x00"):
        why = message_refusal(message, account)
        if why:
            return why
    return ""


def model_names(body: str) -> list[str]:
    """The models the commits in ``body`` name in their agent trailer, in order.

    Each name is cut to the characters a model id uses, so a commit message
    cannot write a second trailer, a newline or an address through it.
    """
    out: list[str] = []
    for m in MODEL_TRAILER_RE.finditer(body or ""):
        for name in m.group(1).split(","):
            name = _MODEL_CHARS.sub("", name.strip())[:60]
            if name and name not in out:
                out.append(name)
    return out[:6]


def strip_coauthor(text: str) -> str:
    """``text`` with every co-author line dropped, trimmed.

    Every trailer of the kind is DROPPED, not carried: one line is the whole
    of the attribution, and it is the one :func:`publish_message` appends.
    """
    return re.sub(r"^\s*Co-Authored-By:.*$\n?", "", text or "",
                  flags=re.M | re.I).strip()


def strip_agent_trailer(text: str) -> str:
    """``text`` with every ``Agent:`` line dropped.

    The line is not a co-author line, so :func:`strip_coauthor` does not touch
    it, and a composer that stripped only the co-author lines would publish a
    message its OWN :func:`message_refusal` refuses. Any text the caller did
    not write itself -- a body, a subject list, a branch's commit messages --
    can carry one, so the composer drops it rather than trusting its input.
    """
    return re.sub(r"^[ \t]*Agent:.*$\n?", "", text or "", flags=re.M)


def publish_message(text: str, models: "tuple[str, ...] | list[str]" = (),
                    email: str = "") -> str:
    """The message a squash merge publishes: ``text`` without its co-author
    lines or any ``Agent:`` line, and exactly one co-author line appended --
    the definition the land stage calls.

    The result is a message :func:`message_refusal` accepts: composing the
    published message and checking it are the same rule, so a composer that
    emitted something the checker refuses would put every land through a
    publish-then-refuse cycle.
    """
    body = strip_agent_trailer(strip_coauthor(text))
    return f"{body}\n\n{coauthor_line(models, email)}"
