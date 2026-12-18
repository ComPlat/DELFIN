"""The decision inbox: where a swarm member asks a person instead of guessing.

Two rules, one module, on mechanisms that already exist.

**(1) A narrow repair runs by itself.** A round that repairs a package's OWN
task -- concrete findings, each naming a ``file:line``, touching only files the
package already changed or their tests -- starts automatically, at most
:data:`MAX_AUTOMATIC_ROUNDS` times per package. Everything else is a PROPOSAL
and does **not** run until a person answers ``swarm wave decide <id> yes``: a
third round, the same findings twice, a round that would touch a new file, and
any containment code. :func:`offer_repair` is the one entry point that decides
which of the two it is, so a caller cannot run a round the predicate refused.

**(2) A member that cannot go on asks.** Missing capability, a credential or a
machine it does not have, a scope it does not own, two valid designs, a
conflict with another branch: it writes :data:`REQUEST_REL` and calls
:func:`request`. The tick ingests it once, raises one notice through
``guard._attention`` and holds the member -- not ended, not final -- until the
answer arrives. :func:`decide` records who answered and when, and resumes the
member with the answer as its note, or closes it on ``no``.

What is reused rather than copied:

* the containment predicate is :func:`rework.security_finding` (per path
  segment, so ``branch_cage.py`` matches and ``author.py`` does not), one rule
  for "this is security code";
* the changed files of a package are :func:`landcheck.changed_paths`, one
  definition of "the files the package already changed";
* resuming a member is :func:`wave.resume`, appending a task is
  :func:`wave.add_tasks`, a person's notice is ``guard._attention`` (already
  used by ``capacity`` and the stall checks);
* a member's file is read through :func:`member_files.read_text`, the reader
  that refuses a symlink left in a worktree;
* the store's line is ``wave.record``'s shape -- one JSON object per line,
  appended, never rewritten -- moved to the waves root because a decision
  spans runs and ``~/.delfin`` is not the swarm's to read.

The store is read STRICTLY: a damaged line raises :class:`StoreDamaged` and
never reads as "no requests". A guard that cannot read its own inbox refuses
and says why; answering "clean" is how a held member goes missing.
"""

from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path
from typing import Any

from . import wave

#: The one append-only store, under ``wave.root()``. One file for the swarm: a
#: question about a capability outlives the run that asked it.
STORE_NAME = "decisions.jsonl"

#: Where a member's request is read from -- the ``scratch/`` channel the stage
#: already reads (``scratch/realrun.json``, ``scratch/landtest.json``) and the
#: only place in the worktree the member's instructions name for it.
REQUEST_REL = "scratch/decision.json"

#: The marker that holds a member on its own request. ``stages.advance`` skips
#: a member carrying it, the way it skips ``endpoint_failed`` and ``dirty``.
HOLD_MARK = "proposal_hold"

#: How many repair rounds a package may start by itself. The third is a
#: person's: a package needing three is a package whose task or review is
#: wrong, and more rounds spend the wave's budget proving it.
MAX_AUTOMATIC_ROUNDS = 2

#: What a request may be about, and nothing else -- a free-form kind would make
#: the inbox unsortable for the person reading it.
KINDS = ("capability", "scope", "design", "conflict", "access")

#: The kinds that are wider than the member's own task by their own meaning: a
#: member asking to widen its scope, or reporting that two branches disagree, is
#: asking a question only a person can answer. ``capability`` and ``access`` can
#: be cured inside the task and are judged on their paths.
_WIDENING_KINDS = ("scope", "conflict")

#: A finding is CONCRETE when it names where it is. A repair starts from a
#: location; "the tests feel thin" is a review, and a round driven by it is a
#: member inventing work -- the widening this module exists to refuse.
_FILE_LINE = re.compile(r"[A-Za-z0-9._/+-]+\.(?:py|md|toml|cfg|ini|txt|ya?ml|json|sh):\d+")
_IN_FILE = re.compile(r"[A-Za-z0-9._/+-]+\.(?:py|md|toml|cfg|ini|txt|ya?ml|json|sh)")

#: The commit subject an automatic round starts with. THE ROUND IS READ BACK
#: from the member's own commits: the branch is the ledger, so a lost state file
#: cannot forget a round and hand out a third one.
ROUND_SUBJECT = "Repair round {n}/{max} of {task}: {reason}"
_ROUNDS = re.compile(r"^Repair round (\d+)/(\d+) of ([A-Za-z0-9._-]+):", re.M)

#: Fields a request must carry, checked before anything is written: a store of
#: half-written rows is one a person cannot act on.
_REQUIRED = ("kind", "question")


class StoreDamaged(wave.WaveError):
    """``decisions.jsonl`` exists and cannot be read as the store it is.

    Raised, never swallowed: the two silent alternatives (answer "no requests",
    rewrite the file) lose a person's question, and a lost question is a member
    waiting for an answer nobody knows was asked.
    """


class RequestRefused(wave.WaveError):
    """A request or an answer that cannot be taken as given."""


def requests_path() -> Path:
    """The one append-only store, under the waves root."""
    return wave.root() / STORE_NAME


def _now(ts: float | None = None) -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ",
                         time.gmtime(ts if ts is not None else time.time()))


# -- the store ---------------------------------------------------------------------

def _records() -> list[dict]:
    """Every row, read strictly. ``FileNotFoundError`` is the honest empty
    answer (no request was ever made); every other failure raises."""
    path = requests_path()
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        return []
    except OSError as exc:
        raise StoreDamaged(f"{path} could not be read: {exc}") from exc
    out: list[dict] = []
    for n, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
        except ValueError as exc:
            raise StoreDamaged(
                f"{path} line {n} is damaged ({exc}). The store is append-only "
                "and a reader never rewrites it: a person repairs the line, so "
                "no question already asked is lost") from exc
        if not isinstance(rec, dict) or not rec.get("id"):
            raise StoreDamaged(f"{path} line {n} is not a request record")
        out.append(rec)
    return out


def _append(rec: dict) -> None:
    """Append one row, 0600, never rewriting what is there.

    One ``write`` under ``O_APPEND``: two writers' rows cannot interleave.
    Owner-only, because a row carries a member's question and the paths it
    cites; an older world-readable file was a person's to fix, not mine.
    """
    path = requests_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(rec, ensure_ascii=True, sort_keys=True) + "\n").encode()
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
    try:
        os.write(fd, data)
    finally:
        os.close(fd)


def _latest() -> dict[str, dict]:
    """``{id: newest row for that id}``. An answer is a second row about the
    same id: the newest wins, so "answered" is recorded without editing the
    question that was asked."""
    out: dict[str, dict] = {}
    for rec in _records():
        out[str(rec["id"])] = rec
    return out


def requests() -> list[dict]:
    """Every request, newest state per id, oldest first."""
    return list(_latest().values())


def open_requests() -> list[dict]:
    """The requests nobody has answered yet."""
    return [r for r in requests() if str(r.get("state") or "open") == "open"]


# -- the one predicate that decides what needs a person ----------------------------

def touches_security(paths) -> list[str]:
    """The paths among ``paths`` that are containment code.

    Delegates to :func:`rework.security_finding`, which reads a path per
    SEGMENT: ``delfin/agent/swarm/branch_cage.py`` is containment,
    ``delfin/agent/author.py`` is not. One predicate for the question, so a
    repair round and a review cannot disagree about what security code is.
    """
    from . import rework

    return [str(p) for p in paths or () if rework.security_finding({"file": str(p)})]


def concrete(findings) -> bool:
    """Whether EVERY finding names where it is -- a ``file:line``, or a file
    with a line of its own. An empty list is not concrete: there is nothing to
    repair."""
    items = findings if isinstance(findings, (list, tuple)) else [findings]
    if not items:
        return False
    for one in items:
        if isinstance(one, dict):
            if one.get("file") and one.get("line"):
                continue
            # A finding may name its place inside its own prose.
            text = " ".join(str(one.get(k) or "") for k in ("file", "failure", "fix"))
            if _FILE_LINE.search(text):
                continue
            return False
        if not _FILE_LINE.search(str(one)):
            return False
    return True


def named_in(findings) -> list[str]:
    """The files a findings list names -- what a repair round would touch.

    A finding is a dict (``{"file": ..., "line": ...}``) or a sentence that
    carries ``path:line`` in its prose; both forms are read, because a reviewer
    writes both and neither may become a path a round is judged on by accident.
    """
    items = findings if isinstance(findings, (list, tuple)) else [findings]
    out: list[str] = []
    for one in items:
        text = json.dumps(one, ensure_ascii=True) if isinstance(one, dict) else str(one)
        found = _FILE_LINE.findall(text) or _IN_FILE.findall(text)
        out += [f.split(":", 1)[0] for f in found]
    return sorted(set(out))


def beyond_own_task(item: dict, changed) -> str | None:
    """Why ``item`` may not run without a person's yes; ``None`` when it may.

    ONE predicate for every widening the brief names, so a caller cannot
    implement half of it. ``changed`` is what the package already changed: a
    repair may touch those and their tests and nothing else.

    The answer is a sentence FOR THE PERSON reading the inbox, because that is
    where it is shown.
    """
    changed = {str(p) for p in changed or ()}

    try:
        round_no = int(item.get("round") or 1)
    except (TypeError, ValueError):
        return "the repair round is not a number"
    if round_no > MAX_AUTOMATIC_ROUNDS:
        return (f"repair round {round_no} is past the {MAX_AUTOMATIC_ROUNDS} a "
                "package may run by itself")

    if item.get("repeated"):
        return ("these findings were repaired once already: repairing them "
                "again is a task or a review that is wrong, not a defect a "
                "round fixes")

    kind = str(item.get("kind") or "").strip()
    if kind in _WIDENING_KINDS:
        return f"a {kind} question is wider than the package's own task"

    if "findings" in item and not concrete(item.get("findings")):
        return ("a finding names no file:line, so a repair round would not "
                "know where to start")

    paths = [str(p) for p in item.get("paths") or ()]
    # Containment FIRST: a security file that is also outside the package must
    # be refused for what it is, because that is the reason a person needs.
    security = touches_security(paths)
    if security:
        return "it would touch containment code: " + ", ".join(security[:5])
    outside = sorted(p for p in paths if p not in changed)
    if outside:
        return ("it would touch files this package has not changed: "
                + ", ".join(outside[:5]))
    return None


# -- what a member calls ----------------------------------------------------------

def _read_request(wt: Path) -> dict:
    """The member's request from its worktree, through ``member_files``: that
    reader refuses a symlink left in a worktree, which once handed a file of
    the harness's to a reader (reproduced 2026-11-29). A missing or malformed
    file is not a request."""
    from . import member_files

    try:
        raw = member_files.read_text(wt, REQUEST_REL, limit=64 << 10)
    except OSError:
        return {}
    try:
        got = json.loads(raw)
    except ValueError:
        return {}
    return got if isinstance(got, dict) else {}


def _open_for(run: str, task: str) -> dict | None:
    """The open request this member already has.

    A resumed member re-reads its own ``scratch/`` and writes its request
    again, so one question must not become one row per tick. Keyed on
    ``(run, task)`` for exactly this.
    """
    for rec in open_requests():
        if rec.get("run") == run and rec.get("task") == task:
            return rec
    return None


def _describe(rec: dict) -> str:
    tail = f" -- recommended: {rec['recommendation']}" if rec.get("recommendation") else ""
    return f"{rec.get('id')}: {rec.get('question')}{tail}"


def _notice(rec: dict) -> None:
    """One notice per request, through the swarm's existing emitter."""
    from . import guard

    guard._attention(
        "session_state",
        f"Swarm {rec.get('run')}/{rec.get('task')}: a person's decision is needed",
        _describe(rec))


def _hold(run: str, task: str, rid: str) -> None:
    """Hold the member. Raises ``OSError`` when the mark cannot be written: a
    request recorded with no hold leaves its member free to be asked for more
    work, which is the guess this module exists to stop."""
    (wave.run_dir(run) / f"{task}.{HOLD_MARK}").write_text(rid + "\n")


def held(run: str, task: str) -> str:
    """The request id ``run/task`` is held on, or ``""`` when it is not held."""
    try:
        return (wave.run_dir(run) / f"{task}.{HOLD_MARK}").read_text().strip()
    except OSError:
        return ""


def request(run: str, task: str, wt: str | Path, *, evidence=None) -> dict:
    """Take a member's request: record it once, tell a person once, hold it.

    The ONE helper a member's instructions name and the ONE place a request
    enters the store. Idempotent per ``(run, task)``: the tick that sees the
    same file again appends nothing and raises no second notice.

    Returns the stored (or already stored) record, or ``{"error": ...}`` when
    the file does not hold a usable request.
    """
    got = _read_request(Path(wt))
    if not got:
        return {"error": f"no usable request at {REQUEST_REL}"}
    missing = [k for k in _REQUIRED if not str(got.get(k) or "").strip()]
    if missing:
        return {"error": f"the request names no {', '.join(missing)}"}
    kind = str(got.get("kind")).strip()
    if kind not in KINDS:
        return {"error": f"kind {kind!r} is not one of {', '.join(KINDS)}"}
    already = _open_for(run, task)
    if already is not None:
        _hold(run, task, str(already["id"]))     # heals a hold that was lost
        return already

    rec = {
        "id": f"{run}/{task}/{int(time.time())}",
        "state": "open",
        "run": run,
        "task": task,
        "kind": kind,
        "question": str(got.get("question"))[:2000],
        "options": [str(o)[:200] for o in (got.get("options") or [])][:8],
        "recommendation": str(got.get("recommendation") or "")[:1000],
        "evidence": [str(e)[:300] for e in (got.get("evidence") or evidence or [])][:20],
        "at": _now(),
    }
    _append(rec)
    _hold(run, task, rec["id"])
    try:
        wave.record(run, "proposal_refused", task, id=rec["id"],
                    request_kind=kind)
    except OSError:
        pass
    _notice(rec)
    return rec


def proposal(run: str, task: str, *, kind: str, question: str, options=None,
             recommendation: str = "", evidence=None, action: str = "",
             carry: dict | None = None, wait_for_a_person: bool = True) -> dict:
    """Record a PROPOSAL the swarm raises, rather than one a member wrote.

    A repair round that is wider than the package's own task arrives here: the
    tick files it instead of running it, and it stays un-run until a person
    answers. ``action`` is what a ``yes`` performs (``"repair"`` starts the
    round the row carries in ``carry``).
    """
    if kind not in KINDS:
        raise RequestRefused(f"kind {kind!r} is not one of {', '.join(KINDS)}")
    already = _open_for(run, task)
    if already is not None and already.get("question") == question:
        return already
    rec = {
        "id": f"{run}/{task}/p{int(time.time() * 1000)}",
        "state": "open",
        "run": run,
        "task": task,
        "kind": kind,
        "question": str(question)[:2000],
        "options": [str(o)[:200] for o in (options or [])][:8],
        "recommendation": str(recommendation)[:1000],
        "evidence": [str(e)[:300] for e in (evidence or [])][:20],
        "at": _now(),
    }
    if action:
        rec["action"] = action
    if carry:
        # Stored WITH the row: a ``yes`` is read back from the store, so what
        # the round must repair has to be in it, not on the returned copy.
        rec["carry"] = carry
    _append(rec)
    if wait_for_a_person:
        _hold(run, task, rec["id"])
    _notice(rec)
    return rec


# -- (1) the narrow automatic repair ----------------------------------------------

def rounds_used(run: str, task: str) -> int | None:
    """How many automatic rounds ``run/task`` has started, or ``None`` when
    that cannot be known.

    Read from the member's own commit subjects (:data:`ROUND_SUBJECT`), so the
    branch is the ledger and a lost state file cannot hand out a third round.

    ``None`` means UNKNOWN and the caller must treat it as "past the limit":
    a git that cannot say how many rounds ran is not a package that ran none,
    and answering 0 here would be the fail-open this rule exists to prevent.

    The read goes through ``safe_git``: a member's worktree is a repository
    this code did not create, and its config could name a program git runs.
    """
    from delfin.agent import safe_git

    try:
        a = wave.load_state(run)["agents"].get(task) or {}
        wt = Path(a.get("worktree") or wave.run_dir(run) / task)
    except (wave.WaveError, OSError, ValueError, KeyError):
        return None
    got = safe_git.run(["log", "--format=%s"], str(wt), timeout=120)
    if got.returncode != 0:
        return None
    return len({int(n) for n, _max, who in _ROUNDS.findall(got.stdout or "")
                if who == task})


def offer_repair(run: str, task: str, *, findings, reason: str,
                 repeated: bool = False, changed=None,
                 round_no: int | None = None, action: str = "repair",
                 carry: dict | None = None) -> dict:
    """The ONE door a repair round comes through.

    Returns ``{"ran": True, "task": {...}}`` -- the task dict to hand to
    :func:`wave.add_tasks`, the path a rework wave is started through -- when
    the round stays inside the package's own task, and ``{"ran": False,
    "proposal": {...}, "why": ...}`` when it does not. The two are one decision
    read in one place, so no caller can run a round the predicate refused.

    ``reason`` is the trigger in a person's words (\"the land test failed with
    this cause\"); it is the round's subject, and therefore the ledger.

    ``changed`` and ``round_no`` are the two facts the decision needs, for a
    caller that has no member to read them from. A member that already exists
    supplies neither: both are read from its worktree and its own commits. A
    caller starting a rework WAVE supplies both, because that wave's members do
    not exist yet -- the package's own task there is what the PR branch
    changed. Supplying them adds no second rule: the test below is the same
    :func:`beyond_own_task` either way.
    """
    from . import landcheck

    if round_no is None:
        used = rounds_used(run, task)
        want = None if used is None else used + 1
    else:
        used, want = round_no - 1, round_no
    why: str | None = None
    if used is None:
        changed = [] if changed is None else list(changed)
        why = ("it could not be established how many repair rounds this "
               "package has already run")
    elif changed is None:
        try:
            a = wave.load_state(run)["agents"].get(task) or {}
            wt = Path(a.get("worktree") or wave.run_dir(run) / task)
            base = str((a.get("task") or {}).get("base") or "origin/main")
            changed = landcheck.changed_paths(wt, base)
        except (wave.WaveError, OSError, ValueError, KeyError, RuntimeError) as exc:
            # Fail closed: a package whose changed files cannot be read is one
            # whose round cannot be shown to stay inside them.
            changed = []
            why = f"the files this package changed could not be read ({exc})"
        else:
            why = None
    else:
        changed = list(changed)

    if why is None:
        # The round would touch the files its findings name -- that is the
        # question, and ``changed`` is the set it must stay inside.
        why = beyond_own_task(
            {"round": want, "repeated": repeated,
             "findings": findings, "paths": named_in(findings)},
            changed)

    if why:
        options = ["yes"]
        rec = proposal(
            run, task, kind="scope",
            question=(f"Start a repair round for {run}/{task}? It is wider than "
                      f"the package's own task: {why}. Trigger: {reason}"),
            options=options, recommendation="no",
            evidence=[f"rounds already run: {used}", f"changed files: {len(changed)}"],
            action=action,
            # A member's round holds the member; a WAVE start has no member
            # yet to hold, and the run dir does not even exist. Holding one
            # there raised OSError out of the tick and started nothing at all.
            wait_for_a_person=(round_no is None),
            carry=dict(carry or {}, findings=findings, reason=reason))
        return {"ran": False, "proposal": rec, "why": why}

    n = want
    body = (
        f"{ROUND_SUBJECT.format(n=n, max=MAX_AUTOMATIC_ROUNDS, task=task, reason=reason)}\n\n"
        "Repair the findings below, inside the files this package already "
        f"changed.\n\nThe trigger: {reason}\n\nThe findings:\n"
        + "\n".join(f"- {json.dumps(f, ensure_ascii=True)}" if isinstance(f, dict) else f"- {f}"
                    for f in (findings or ()))
        + "\n\nTouch only these and their tests:\n"
        + "\n".join(f"- {p}" for p in changed[:20])
        + "\n\nAnything wider -- a new file, containment code, a third round -- "
          "is a request for a person, not a repair.\n")
    return {"ran": True, "task": {"id": f"{task}-r{n}", "brief": body,
                                  "collect": [f"{run}/{task}"]}}


# -- (2) the person's answer ------------------------------------------------------

def decide(request_id: str, answer: str, *, by: str, note: str = "",
           resume=None, add_tasks=None, start_wave=None) -> dict:
    """Record a person's answer to ``request_id``, and act on it.

    ``answer`` is ``yes``, ``no``, or one of the request's own options. The
    recorded row carries WHO answered and WHEN: an answer with no author is not
    a decision, and this row is the only durable trace that a person took
    responsibility for one.

    ``yes`` (or an option) resumes the member with the answer as its note, or
    -- for a proposal the swarm raised -- performs its ``action`` exactly once.
    ``no`` closes it and the member stays held: what to do instead is the
    person's next word, which is what the note is for.
    """
    answer = str(answer or "").strip()
    if not answer:
        raise RequestRefused("an answer is required: yes, no, or one of the options")
    author = str(by or "").strip()
    if not author:
        raise RequestRefused(
            "an answer names the person who gave it (--by): a decision with no "
            "author is not one")

    rec = _latest().get(str(request_id))
    if rec is None:
        raise RequestRefused(
            f"no request {request_id!r} in {requests_path()} "
            f"({len(open_requests())} open)")
    state = str(rec.get("state") or "open")
    if state != "open":
        raise RequestRefused(
            f"request {request_id!r} was already answered ({state}"
            + (f" by {rec.get('answered_by')}" if rec.get("answered_by") else "") + ")")

    options = [str(o) for o in rec.get("options") or []]
    if answer not in ("yes", "no") and answer not in options:
        raise RequestRefused(
            f"{answer!r} is neither yes, no, nor one of the options "
            f"({', '.join(options) or 'none'})")

    row = dict(rec, state=answer, answered_by=author[:200], answered_at=_now(),
               answer_note=str(note or "")[:2000])
    _append(row)

    run, task = str(rec.get("run") or ""), str(rec.get("task") or "")
    out: dict[str, Any] = {"id": request_id, "answer": answer, "state": answer,
                           "run": run, "task": task, "resumed": False,
                           "started": False}
    if answer == "no":
        out["why"] = "closed; the member stays held until a person resumes it"
        _record(run, task, request_id, answer, author)
        return out

    action = str(rec.get("action") or "")
    if action == "rework":
        # A person's yes on a rework the tick was not allowed to start. It
        # starts the wave the same way the tick would have, once: the caller's
        # seam is `start_wave`, and the record's own state file makes a second
        # yes start nothing.
        from . import rework as _rework

        carry = rec.get("carry") or {}
        try:
            got = (start_wave or _rework.start_from_record)(
                run, carry.get("record") or {},
                repo=str(carry.get("repo") or "."))
        except (wave.WaveError, OSError, ValueError, KeyError) as exc:
            out["why"] = f"answered, but the wave was not started: {exc}"
            _record(run, task, request_id, answer, author)
            return out
        out["started"] = bool(got.get("started"))
        out["why"] = got.get("why") or ""
        _append(dict(row, state="started", started_task=got.get("run")))
        _release(run, task)
        _record(run, task, request_id, answer, author)
        return out
    if action == "repair":
        carry = rec.get("carry") or {}
        findings = carry.get("findings") or []
        # Refuse on an UNKNOWN count rather than reading it as zero: this path
        # is reached by a person's yes, and a yes is not a way round the limit
        # that sent the round here. A person who wants it anyway says so in a
        # note, which arrives as the member's own brief on a resume.
        used = rounds_used(run, task)
        if used is None:
            _hold(run, task, request_id)
            out["why"] = ("answered, but it is not established how many rounds "
                          "have run, so no round was added: resume the member to "
                          "say what to do")
            _record(run, task, request_id, answer, author)
            return out
        n = used + 1
        body = (f"{ROUND_SUBJECT.format(n=n, max=MAX_AUTOMATIC_ROUNDS, task=task, reason=carry.get('reason') or 'proposed')}\n\n"
                "A person answered yes to a repair round wider than the package's "
                f"own task.\n\nFindings:\n"
                + "\n".join(f"- {json.dumps(f, ensure_ascii=True)}" if isinstance(f, dict) else f"- {f}"
                            for f in findings))
        new = {"id": f"{task}-r{n}", "brief": body, "collect": [f"{run}/{task}"]}
        try:
            (add_tasks or wave.add_tasks)(run, [new])
        except wave.WaveError as exc:
            out["why"] = f"answered, but the round was not added: {exc}"
            _hold(run, task, request_id)
            return out
        # Consumed: appending the next state is what makes a second tick, or a
        # second `decide yes`, start nothing more. Exactly one round per yes.
        _append(dict(row, state="started", started_task=new["id"]))
        _release(run, task)
        out["started"], out["task_added"] = True, new["id"]
        _record(run, task, request_id, answer, author)
        return out

    _release(run, task)
    text = f"The person answered {answer}." + (f" {note}" if note else "")
    try:
        got = (resume or wave.resume)(run, task, text)
    except wave.WaveError as exc:
        _hold(run, task, request_id)
        out["why"] = f"answered, but the member could not be resumed: {exc}"
        return out
    out["resumed"] = bool(isinstance(got, dict) and got.get("resumed"))
    if not out["resumed"]:
        out["why"] = str((got or {}).get("why") or "the resume did not start")
    _record(run, task, request_id, answer, author)
    return out


def _release(run: str, task: str) -> None:
    """Drop the hold, so the stage takes the member up again."""
    try:
        (wave.run_dir(run) / f"{task}.{HOLD_MARK}").unlink(missing_ok=True)
    except OSError:
        pass


def _record(run: str, task: str, rid: str, answer: str, author: str) -> None:
    try:
        wave.record(run, "proposal_answered", task, id=rid, answer=answer, by=author)
    except OSError:
        pass


def take_requests() -> list[dict]:
    """Take every member's pending request into the inbox, once each.

    Runs every tick, for each run, over the members whose session has ended:
    a request is a file in the member's own worktree (:data:`REQUEST_REL`)
    and the member cannot write the harness's store itself. Idempotent -- the
    inbox answers "this member already has an open request" -- so the tick that
    sees the same file again adds no row and raises no second notice.

    A member held on its request is skipped: the question is open and only a
    person's answer moves it, so re-reading the file every minute would cost a
    read per held member per tick for an answer that cannot have changed.
    """
    took: list[dict] = []
    for run in wave.runs():
        try:
            state = wave.load_state(run)
        except (wave.WaveError, OSError, ValueError) as exc:
            took.append({"run": run, "error": f"state unreadable: {str(exc)[:160]}"})
            continue
        for tid, a in (state.get("agents") or {}).items():
            try:
                if held(run, tid):
                    continue           # open, and only a person moves it
                wt = Path(a.get("worktree") or wave.run_dir(run) / tid)
                if not wave._member_file(wt, REQUEST_REL):
                    continue
                got = request(run, tid, wt)
            except Exception as exc:   # noqa: BLE001 -- one member never stops the tick
                took.append({"run": run, "id": tid,
                             "error": f"{type(exc).__name__}: {str(exc)[:160]}"})
                continue
            if "error" in got:
                took.append({"run": run, "id": tid, "error": got["error"]})
            else:
                took.append({"run": run, "id": tid, "request": got.get("id")})
    return took


def tick_report() -> dict:
    """What one tick's decision intake did, for ``guard._tick`` to record.

    The intake itself is :func:`take_requests`; the count is the open inbox.
    A damaged store is SAID, not answered "nothing is waiting": the members
    held on those requests would look like members nobody asked about.
    """
    from . import guard

    out: dict = {"proposals": take_requests()}
    try:
        out["decisions"] = len(open_requests())
    except StoreDamaged as exc:
        out["decisions"] = None
        out["decisions_error"] = str(exc)[:300]
        guard._attention("session_state", "Swarm decision inbox damaged: requests "
                         "unreadable", str(exc)[:400])
    return out


def held_row(d: Path, tid: str) -> dict | None:
    """The tick's row for a member held on its own request, or ``None``.

    ``stages.advance`` reads this before any restart or final mark: a member
    whose question is open is neither ended nor final, and nothing asks it for
    more work until a person answers (``decide`` clears the mark).
    """
    if not (d / f"{tid}.{HOLD_MARK}").exists():
        return None
    return {"id": tid, "did": "held on a request",
            "why": "a person's decision is owed: `delfin-agent swarm "
                   "wave decisions` lists it, `wave decide <id> yes` "
                   "answers it"}
