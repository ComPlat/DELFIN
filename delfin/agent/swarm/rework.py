"""A review verdict starts its own rework wave.

The operator's hand recipe (w150, w151, w152, w161, all built by hand on
2026-11-30 and before): take the review's findings, write at most 4 items
per package, base = the PR's branch, 2 arms + one integrator + the lander +
four reviewers + a fixer, priority 12 -- and 14 when a "blocks" finding sits
on a containment file. This module is that recipe, as code: a reviewer's
findings live in a record the harness owns
(``<waves_root>/reviews/<pr>.json``), ``delfin-agent swarm wave review-record``
writes it, and ``delfin-agent swarm wave rework <pr>`` composes and STAGES the
wave from it -- starting it is a person's act (``swarm/approval.py``).

Two limits in that recipe are a person's, not this module's:

* **The models.** A rework wave runs on ``agent.swarm.rework_roster`` -- arms,
  integrator, lander, reviewer and fixer, as ``{provider, model}``. No model
  id is hard-wired here. A wave composed on ids this file chose runs on
  whatever reservoir happened to answer, and one provider's daily quota is
  shared with people; the roster is the operator's measured choice, and an
  unset one refuses the wave with the key named.
* **The PR.** A PR that fails its SECOND review is one a person should close,
  and this module says so: an event in the run's log, a row ``wave.status``
  prints, naming the PR and its verdicts. It never closes one. Closing a PR is
  outward and hard to undo, so the tick -- which is not a person -- recommends
  and stops, and ``delfin-agent swarm wave rework <pr> --close`` is the
  command that does it.

Why a file and not a PR comment: the forge text is public input to a mechanism
that recommends closing a PR, and tests must run with no network. The record
is written next to the waves the harness already owns, so reading it needs no
member worktree and no forge call.

Why a new record shape instead of ``structured_output.parse_verdict``: that shape is one
model's refusal object (file/line claims checked against a diff). The rework
record is per-finding severity + fix asked, a different contract; carrying
both meanings in one file would put two readers on one schema.
"""
from __future__ import annotations

import json
import re
import secrets
from pathlib import Path

from .. import safe_git
from . import compose as compose_mod
from . import wave
from . import land
from ..state_file import write_json_atomic

#: The operator's recipe, as the package states it: priority 12 for every
#: rework wave, at most 4 findings per package.
REWORK_PRIORITY = 12
#: A "blocks" finding on a containment file runs ahead of the rest: the fix a
#: rework must not trail is the one that decides what a member, a tool or a
#: process may reach (measured practice: security findings first).
REWORK_PRIORITY_SECURITY = 14
#: The highest run priority a record may ask for; above it is a person's call.
REWORK_PRIORITY_MAX = 20
MAX_FINDINGS_PER_PACKAGE = 4
#: How many arms a rework runs when the roster names none: the measured
#: practice is two, so two independent attempts exist to compare and keep the
#: better measured one of.
REWORK_ARMS = 2

#: The setting the whole roster comes from. Named here because a refusal must
#: tell a person which key to write, and because no model id may stand in
#: for it.
ROSTER_KEY = "agent.swarm.rework_roster"

#: The first paragraph of every package brief: the hand recipe's own wording,
#: so a member reads the same instruction whether a person wrote the brief or
#: this module did.
BRIEF_PREAMBLE = (
    "REWORK of draft PR #{pr} (branch {branch} = your base). Fix every item, "
    "each with a test RED on the base for the stated reason and GREEN after; "
    "tests machine-independent; keep the PR's scope.")

#: The verdicts a review can give. REWORK is the one that starts a wave;
#: a second REWORK for the same PR is a PR a person should close (the
#: recipe's second-failure rule).
VERDICTS = ("MERGE", "MERGE AFTER SMALL FIXES", "REWORK")

#: The record's per-finding keys. ``severity`` is the reviewer's own
#: grading (blocks / should fix / note, the reviewer brief's scale); ``verdict``
#: is the review's overall decision.
_FINDING_KEYS = ("id", "severity", "file", "line", "failure", "fix", "verdict")

#: The roster's roles, in the order a default arm list is drawn from them.
_ROSTER_ROLES = ("integrator", "lander", "reviewer", "fixer")

#: What makes a finding's file a containment surface: the words this
#: repository names the code by that decides what a member, a tool or a
#: process may reach. Matched per path SEGMENT, not as substrings: "auth"
#: inside "author" and "gate" inside "aggregate" or "delegate" named nothing,
#: and a rule that escalates every finding in a file about authorship is a
#: rule a person stops reading. A reviewer can say so itself with
#: ``"security": true`` on the finding -- it read the code.
_SECURITY_WORDS = ("credential", "secret", "sandbox", "cage", "boundary",
                   "permission", "approval", "auth", "containment", "policy",
                   "guard", "gate", "denyrules")


class RecordError(wave.WaveError):
    """The record is not one a rework wave can be composed from."""


def record_path(pr: int | str) -> Path:
    """Where the harness owns the record: ``<waves_root>/reviews/<pr>.json``."""
    return wave.root() / "reviews" / f"{_pr_number(pr)}.json"


def _pr_number(pr: int | str) -> int:
    """A PR number as an integer; anything else is refused by name."""
    text = str(pr if pr is not None else "").strip()
    if not re.fullmatch(r"[0-9]+", text):
        raise RecordError(f"a PR number is an integer (got {pr!r})")
    return int(text)


def load_record(pr: int | str, *, path: str | Path | None = None) -> dict:
    """The review-findings record for one PR, read from the harness's own
    directory. ``path`` overrides where it is read from (the verb's
    ``--record``: a record held somewhere else than
    ``<waves_root>/reviews/``). A missing file is a RecordError, not an
    empty record: a wave composed from nothing would be the operator's
    recipe with no review in it."""
    p = Path(path) if path else record_path(pr)
    if not p.exists():
        raise RecordError(f"no review record for PR {pr} at {p}")
    try:
        rec = json.loads(p.read_text())
    except (OSError, ValueError) as exc:
        raise RecordError(f"the record at {p} is not JSON: {exc}")
    if not isinstance(rec, dict):
        raise RecordError(f"the record for PR {pr} is not a JSON object")
    return rec


def validate_record(rec: dict) -> dict:
    """The record's shape, refused rather than silently repaired.

    ``pr`` (an integer) and ``branch`` (the PR's own branch) name the wave's
    base; ``verdicts`` is what each review said, in order -- the attempt
    count is its length. ``findings`` carries the recipe's items: id,
    severity, file, line, failure, fix. ``probes`` (the reviewer's probe code)
    and ``priority`` are optional and carried through untouched.

    One alias is accepted, not repaired: a reviewer that wrote a finding as
    ``{title, how}`` means the recipe's ``{failure, fix}``, and the mapping
    is one-to-one -- the canonical key wins when both are present, and a
    finding still missing either half is refused below. The returned record
    carries the mapped findings as copies; the caller's dicts are not
    changed, so use the return value.
    """
    if not isinstance(rec, dict):
        raise RecordError("a review record is a JSON object")
    pr = rec.get("pr")
    if not isinstance(pr, int) or isinstance(pr, bool) or pr <= 0:
        raise RecordError(f"a record's pr is an integer (got {pr!r})")
    branch = str(rec.get("branch") or "").strip()
    if not branch:
        raise RecordError(f"the record for PR {pr} names no branch")
    verdicts = rec.get("verdicts") or []
    if not verdicts or not isinstance(verdicts, list):
        raise RecordError(f"the record for PR {pr} holds no verdicts")
    for v in verdicts:
        if v not in VERDICTS:
            raise RecordError(f"verdict {v!r} is not one of {VERDICTS}")
    findings = rec.get("findings") or []
    if not isinstance(findings, list):
        raise RecordError(f"the findings of the record for PR {pr} are a list")
    mapped: list[dict] = []
    for f in findings:
        if not isinstance(f, dict):
            raise RecordError(f"a finding in the record for PR {pr} is not an object")
        f = dict(f)
        # Reviewers write two spellings of the same two halves: the
        # recipe's {failure, fix}, and {title, how}. Map the alias onto
        # the canonical key BEFORE checking, so a finding said in either
        # shape composes (the package brief reads f['failure'] and
        # f['fix']). The canonical key wins when both are present, and
        # then the alias stays as the reviewer wrote it (a title next to
        # a failure is information, not a second spelling); an alias is
        # moved only when it fills the canonical half. A mapped non-text
        # value fails the type check below, so an unparseable half is
        # refused, never carried.
        for alias, canonical_key in (("title", "failure"), ("how", "fix")):
            if alias in f and not str(f.get(canonical_key) or "").strip():
                f[canonical_key] = f.pop(alias)
        wrong = [k for k in _FINDING_KEYS
                 if f.get(k) is not None and not isinstance(f.get(k), (str, int))]
        if wrong:
            raise RecordError(
                f"a finding in the record for PR {pr} has a non-text {', '.join(wrong)}")
        missing = [k for k in _FINDING_KEYS if not str(f.get(k) or "").strip()]
        missing = [k for k in missing if k not in ("line",)]
        if missing:
            raise RecordError(
                f"finding {f.get('id')!r} is missing {', '.join(missing)}")
        mapped.append(f)
    return {**rec, "findings": mapped}


def write_record(pr: int | str, verdict: str, findings, *, branch: str = "",
                 path: str | Path | None = None) -> Path:
    """Write the harness's review record for one PR: the product's own pen.

    Input: the PR number, this review's verdict, and what the review found --
    a list of findings, or an object carrying ``findings`` and optionally
    ``probes`` (the reviewer's probe code, written into every package brief),
    ``branch`` and ``priority``. Output: the record's path.

    The verdict is APPENDED to the record already there: a record's verdicts
    are the PR's reviews in order and the attempt count is their length, which
    is what tells the recipe "a first REWORK" from "a second".

    The file is written through a temporary in its own directory and renamed,
    0600: a half-written record would be composed as a review with its
    findings missing, and a reviewer's findings are the reviewer's until the
    wave that fixes them runs. ``validate_record`` runs BEFORE the rename, so
    a record the recipe cannot use is refused and nothing is written.

    Rejected: repairing a bad record into a usable one. A finding with no fix
    asked is a finding a member cannot work, and inventing the missing half
    would put this module's words in a reviewer's report.
    """
    n = _pr_number(pr)
    if verdict not in VERDICTS:
        raise RecordError(f"verdict {verdict!r} is not one of {VERDICTS}")
    body = findings if isinstance(findings, dict) else {"findings": findings}
    got = body.get("findings")
    if not isinstance(got, list) or not got:
        raise RecordError(
            f"the review of PR {n} carries no findings: a rework wave from an "
            "empty review would work on nothing")
    target = Path(path) if path else record_path(n)
    prior: dict = {}
    if target.exists():
        try:
            prior = json.loads(target.read_text())
        except (OSError, ValueError) as exc:
            raise RecordError(f"the record at {target} is not JSON: {exc}")
        if not isinstance(prior, dict):
            prior = {}
    named = str(branch or body.get("branch") or prior.get("branch") or "").strip()
    if not named:
        raise RecordError(
            f"the record for PR {n} needs the PR's branch, which is the wave's "
            "base: pass --branch")
    rec: dict = {"pr": n, "branch": named,
                 "verdicts": list(prior.get("verdicts") or []) + [verdict],
                 "findings": got}
    for key in ("probes", "priority"):
        if body.get(key) is not None:
            rec[key] = body[key]
        elif prior.get(key) is not None:
            rec[key] = prior[key]
    rec = validate_record(rec)
    target.parent.mkdir(parents=True, exist_ok=True)
    _write_private(target, rec)
    return target


def _write_private(target: Path, rec: dict) -> None:
    """``rec`` to ``target`` atomically, 0600, never linked through."""
    write_json_atomic(target, rec, ensure_ascii=True, indent=1, newline=True)


def plan(rec: dict) -> list[dict]:
    """The recipe's packages: at most 4 findings each, grouped by file.

    Grouping purely by file can produce more packages than 4 findings each
    allows (a PR with a finding in 9 files would make 9 packages); the rule
    is file-then-fit -- fill a package with at most 4 findings, preferring
    findings of the same file, so a package's brief names one neighbourhood.
    """
    findings = list(rec.get("findings") or [])
    by_file: dict[str, list[dict]] = {}
    for f in findings:
        by_file.setdefault(str(f.get("file") or ""), []).append(f)
    files = sorted(by_file, key=lambda d: (-len(by_file[d]), d))
    packages: list[dict] = []
    while any(by_file[f] for f in files):
        for f in files:
            batch = by_file[f][:MAX_FINDINGS_PER_PACKAGE]
            if not batch:
                continue
            for one in batch:
                by_file[f].remove(one)
            packages.append({
                "id": f"rw-{len(packages) + 1}",
                "title": f"rework {rec.get('pr')}: {batch[0]['file']}",
                "body": _brief(rec, batch),
            })
    return packages


def _brief(rec: dict, batch: list[dict]) -> str:
    """One package's brief: the recipe's preamble, the findings in full, the
    reviewer's probes verbatim.

    The preamble is fixed text (``BRIEF_PREAMBLE``): it is what a hand-written
    rework package starts with, and a member should not have to infer the
    contract of its package from a bullet list. Each finding carries its
    failure scenario and the fix asked -- what happened, and what to do about
    it -- because a bullet with only the second half makes the member
    re-derive the first. The probes are the reviewer's own code, unaltered and
    unsummarised: they are what shows the change.
    """
    items = []
    for f in batch:
        at = str(f.get("file") or "")
        if f.get("line"):
            at = f"{at}:{f['line']}"
        items.append(f"## {f['id']} [{f['severity']}] {at}\n"
                     f"Failure: {f['failure']}\n"
                     f"Fix asked: {f['fix']}")
    parts = [BRIEF_PREAMBLE.format(pr=rec.get("pr"), branch=rec.get("branch")),
             "\n\n".join(items)]
    probes = _probes_text(rec.get("probes"))
    if probes:
        parts.append("The reviewer's probes, verbatim:\n\n" + probes)
    return "\n\n".join(parts)


def _probes_text(probes) -> str:
    """The record's ``probes`` as text, kept as the reviewer wrote it.

    A string is itself; a list is its entries joined in order, each entry
    taken as written (a dict is serialised rather than reformatted), so code
    that arrived as structured data still reads as the reviewer wrote it.
    """
    if not probes:
        return ""
    if isinstance(probes, str):
        return probes.strip()
    if isinstance(probes, (list, tuple)):
        out = []
        for one in probes:
            out.append(one if isinstance(one, str) else json.dumps(one, indent=1))
        return "\n\n".join(x.strip() for x in out if str(x).strip())
    return json.dumps(probes, indent=1)


def attempts(rec: dict) -> int:
    """The attempt count: how many reviews the PR has had. The recipe's
    second-failure rule reads it: a second REWORK verdict is a PR a person
    should close."""
    return len(rec.get("verdicts") or [])


def rework_verdicts(rec: dict) -> int:
    """How many REWORK verdicts the PR has collected."""
    return sum(1 for v in rec.get("verdicts") or [] if v == "REWORK")


def _spec(value, role: str) -> dict:
    """One roster entry as ``{"provider", "model"}``, refused rather than
    half-filled: an entry with a model and no provider names nothing a wave
    can start."""
    if not isinstance(value, dict):
        raise RecordError(f"{ROSTER_KEY}.{role} must be {{provider, model}} "
                          f"(got {value!r})")
    out: dict = {}
    for key in ("provider", "model"):
        text = str(value.get(key) or "").strip()
        if not text:
            raise RecordError(f"{ROSTER_KEY}.{role} names no {key}")
        out[key] = text
    return out


def default_arms(roster: dict) -> list[dict]:
    """The arms a rework runs when the roster names none: two, drawn from the
    roles it does name, in role order, one per distinct model.

    Why the roles are the pool: the lander and the reviewer are the two the
    roster guarantees to be of different families (``compose.compose`` refuses
    a same-family review), so any roster naming both yields two arms that
    differ -- and two attempts by one model are one attempt run twice, which
    is not what a rework compares.
    """
    seen: set = set()
    out: list[dict] = []
    for role in _ROSTER_ROLES:
        if role not in roster:
            continue
        spec = _spec(roster[role], role)
        key = (spec["provider"], spec["model"])
        if key in seen:
            continue
        seen.add(key)
        out.append(spec)
        if len(out) == REWORK_ARMS:
            return out
    raise RecordError(
        f"{ROSTER_KEY} names {len(out)} distinct model(s) and a rework runs "
        f"{REWORK_ARMS} arms: name an 'arms' list, or enough roles to draw "
        "them from")


def roster_or_refuse(roster: dict | None = None) -> dict:
    """The roster a rework wave runs on, from the operator's setting.

    Input: the setting's value, or None to read ``agent.swarm.rework_roster``
    from the wave settings. Output: ``{"arms": [...], "integrator", "lander",
    "reviewer", "fixer"}``, each a ``{"provider", "model"}``.

    An unset or unusable roster raises ``RecordError`` naming the key. This
    is the fail-closed direction and the reason it is fail-closed: this
    module has no model id of its own, so without the setting there is
    nothing to run on, and a wave composed on guessed ids is a wave whose
    reviewer is not the operator's independent one.

    The reviewer's independence IS checked here, over every author role:
    ``compose.compose`` compares only the lander with the reviewer and lets an
    unknown family through, so a GLM integrator reviewed by GLM, or an unknown
    reviewer, composed. Every model must have a known family
    (``land.model_family``) and the reviewer's must differ from each author's.
    """
    value = wave.settings().get("rework_roster") if roster is None else roster
    if not isinstance(value, dict) or not value:
        raise RecordError(
            f"a rework wave runs on the operator's roster and {ROSTER_KEY} is "
            "not set: name arms, integrator, lander, reviewer and fixer as "
            "{provider, model} there (this recipe builds no model id in)")
    out: dict = {}
    for role in _ROSTER_ROLES:
        if role in value:
            out[role] = _spec(value[role], role)
    missing = [r for r in _ROSTER_ROLES if r not in out]
    if missing:
        raise RecordError(f"{ROSTER_KEY} names no {', '.join(missing)}")
    arms = value.get("arms")
    if arms:
        if not isinstance(arms, list):
            raise RecordError(
                f"{ROSTER_KEY}.arms is a list of {{provider, model}} (got {arms!r})")
        out["arms"] = [_spec(a, "arms") for a in arms]
    else:
        out["arms"] = default_arms(value)
    _check_independence(out)
    shadow = _check_yield_floor(out)
    if shadow:
        out["yield_floor_shadow"] = shadow
    return out


def _check_yield_floor(roster: dict) -> list[str]:
    """The role models the measured table puts below the yield floor: named
    (shadow, the default) or refused (``agent.swarm.role_yield_floor_enforce``).

    The one compose-time read of ``swarm/measurement.py``: a wave the tick
    stages, and a weakness wave alike, pass this on every path (both callers
    come through here). A model measured below the floor for a role is
    REMOVED from the role by the refusal -- the fix is the roster, not new
    rules for the model -- and the refusal text is what ``wave status`` shows.

    The check is best-effort only in the reading: a waves root that cannot be
    read yields no rows and composes on (an unmeasured model is not a proven
    bad one -- that is the floor's own semantics, not an escape hatch). A row
    that IS read and IS below the floor raises.

    The refusal arrives as a RecordError, the type every caller of this
    function already answers (the CLI verb, the tick's staging, weakness):
    measurement's own contract is WaveError, and re-raising keeps this
    function's one documented exception type instead of leaking a broader one.
    """
    from . import measurement
    try:
        return measurement.check_roster(roster)
    except wave.WaveError as exc:
        raise RecordError(str(exc)) from exc


def _check_independence(roster: dict) -> None:
    """Refuse a roster whose reviewer shares a family with any author, or
    names a model whose family is unknown (unknown is not independent)."""
    authors = [("arms", a) for a in roster["arms"]] + [
        (r, roster[r]) for r in ("integrator", "lander", "fixer")]
    rev = roster["reviewer"]["model"]
    rev_family = land.model_family(rev)
    if not rev_family:
        raise RecordError(
            f"{ROSTER_KEY}.reviewer {rev!r} has no known model family; "
            "independence cannot be shown for it")
    for role, spec in authors:
        fam = land.model_family(spec["model"])
        if not fam:
            raise RecordError(
                f"{ROSTER_KEY}.{role} {spec['model']!r} has no known model family")
        if fam == rev_family:
            raise RecordError(
                f"{ROSTER_KEY}: the reviewer {rev!r} and the {role} "
                f"{spec['model']!r} are both {fam}; a review must come from "
                "another family")


def security_finding(f: dict) -> bool:
    """Is this finding about containment? Its own flag first, then its file's
    name: a reviewer that wrote ``"security": true`` read the code, and the
    naming rule is only the fallback for a record that did not say.

    The name is read per path segment, split on ``_`` and ``-`` as well as
    ``/`` and ``.``: ``delfin/agent/swarm/branch_cage.py`` holds ``cage`` and
    ``delfin/agent/auto_guard.py`` holds ``guard``, while ``author.py`` and
    ``aggregate.py`` hold no containment word at all.
    """
    if f.get("security") is True:
        return True
    parts = set()
    for chunk in re.split(r"[/\\.]", str(f.get("file") or "")):
        parts.update(x for x in re.split(r"[_-]", chunk) if x)
    return bool(parts & set(_SECURITY_WORDS))


def priority_for(rec: dict) -> int:
    """The wave's priority: the record's own when it names one, else 12 -- and
    never below 14 when a "blocks" finding sits on a containment file.

    The record's number wins over the default because the reviewer of this PR
    measured what its findings cost, and 12 is the recipe's. The containment
    escalation is a FLOOR, not a default: a record that states 12 and carries
    a blocking containment finding runs at 14, and a record that states 20
    stays at 20. A higher number a person wrote is never lowered here.
    """
    floor = REWORK_PRIORITY
    for f in rec.get("findings") or []:
        if (str(f.get("severity") or "").strip().lower() == "blocks"
                and security_finding(f)):
            floor = REWORK_PRIORITY_SECURITY
            break
    given = rec.get("priority")
    if given is None:
        return floor
    try:
        value = max(floor, int(given))
    except (TypeError, ValueError):
        raise RecordError(
            f"the record for PR {rec.get('pr')} names priority {given!r}, "
            "and a priority is an integer")
    if value > REWORK_PRIORITY_MAX:
        raise RecordError(
            f"the record for PR {rec.get('pr')} names priority {value}; a rework "
            f"runs at most at {REWORK_PRIORITY_MAX} (a higher run priority is a "
            "person's command, not a record's)")
    return value


def compose_from_record(run: str, rec: dict, *, repo: str | Path = ".",
                        roster: dict | None = None) -> dict:
    """Compose the rework wave the recipe describes, through compose.compose.

    The rework wave is composed by calling compose with the operator's
    parameters -- the roster's arms (two unless the roster names its own), the
    PR's branch as base, and the stages a rework needs. compose's own checks
    (package ids, the base revision, the reviewer family) stay in force: a
    rework wave and a hand wave differ only in their arguments.
    """
    rec = validate_record(rec)
    packages = plan(rec)
    if not packages:
        raise RecordError(f"the record for PR {rec['pr']} holds no findings to rework")
    base = f"origin/{rec['branch']}"
    role = roster_or_refuse(roster)
    tasks = compose_mod.compose(
        run, packages, arms=role["arms"], integrator=role["integrator"],
        lander=role["lander"], reviewer=role["reviewer"], fixer=role["fixer"],
        base=base, stages=("arms", "integrate", "land", "review", "fix"))
    return {"run": run, "pr": rec["pr"], "base": base, "tasks": tasks,
            "yield_floor_shadow": role.get("yield_floor_shadow", []),
            "priority": priority_for(rec), "attempts": attempts(rec),
            "models": {k: role[k] for k in
                       ("arms", "integrator", "lander", "reviewer", "fixer")}}


def close_recommendation(rec: dict) -> dict:
    """The line a person reads when a PR has failed its second review.

    The recipe's second-failure rule RECOMMENDS closing; carrying it out is
    not this module's. The line names the PR, how many REWORK verdicts it
    collected, and the command that closes it -- so the person reading a
    status or a tick's answer knows both what happened and what to type.
    """
    pr = rec["pr"]
    n = rework_verdicts(rec)
    return {"pr": pr, "verdicts": list(rec.get("verdicts") or []), "rework": n,
            "command": f"delfin-agent swarm wave rework {pr} --close",
            "line": (f"PR {pr} failed its second review ({n} REWORK verdicts). "
                     "Closing it is a person's decision: "
                     f"`delfin-agent swarm wave rework {pr} --close`.")}


def stage_from_record(run: str, rec: dict, *, repo: str | Path = ".",
                       attempts_path: Path | None = None) -> dict:
    """Compose the rework wave and STAGE it; start nothing, ever.

    ``<run dir>/rework/<pr>.json`` holds ``{"attempts", "verdicts", "wave",
    "pr", "closed", "close_recommended"}``. A second call for the same record
    stages nothing more: the state file is the record that it was acted on,
    and the staged wave, if one was composed, already exists.

    Staging writes the composed ``tasks.json`` and the ``staged.json`` marker
    beside it -- inert files: the tick that composed them starts nothing,
    because a staged run has no state and no driver of its own. The wave
    starts only when a person approves it at a terminal
    (``swarm/approval.py``, ``delfin-agent swarm wave approve <pr>``), the
    approval bound to the staged task file by sha256. A self-rework that
    starts itself on the minute tick is what the operator rule forbids; this
    is the same line ``close_pr`` already draws for closing a PR.

    A SECOND REWORK verdict stages nothing and CLOSES NOTHING. It records
    ``close_recommendation(rec)`` -- in that state file, in the run's event
    log, and through ``wave.status`` -- and answers with it. Closing a PR is
    an outward act that cannot be undone quietly, and the tick is not a
    person; ``delfin-agent swarm wave rework <pr> --close`` is the command a
    person gives.
    """
    rec = validate_record(rec)
    state = _attempts_path(run, rec["pr"], attempts_path)
    prior: dict = {}
    if state.exists():
        try:
            prior = json.loads(state.read_text())
        except (OSError, ValueError):
            prior = {}
    if (rework_verdicts(rec) >= 2 and prior.get("attempts")
            and not prior.get("close_recommended")):
        # The usual order: the first REWORK started a wave, the second is
        # recorded afterwards. The recommendation is announced once here too.
        line = close_recommendation(rec)
        _save_attempts(run, rec["pr"], prior.get("attempts", 1), closed=False,
                       attempts_path=attempts_path,
                       verdicts=rec.get("verdicts"), recommendation=line)
        announce_close(run, line)
        return {"run": run, "pr": rec["pr"], "attempts": prior.get("attempts", 1),
                "started": False, "closed": False, "close_recommended": line}
    if prior.get("attempts") or prior.get("close_recommended"):
        return {"run": run, "pr": rec["pr"], "attempts": prior.get("attempts", 0),
                "started": False, "closed": False,
                "close_recommended": prior.get("close_recommended")}
    if rework_verdicts(rec) >= 2:
        line = close_recommendation(rec)
        _save_attempts(run, rec["pr"], attempts(rec), closed=False,
                       attempts_path=attempts_path,
                       verdicts=rec.get("verdicts"), recommendation=line)
        announce_close(run, line)
        return {"run": run, "pr": rec["pr"], "attempts": attempts(rec),
                "started": False, "closed": False, "close_recommended": line}
    out = compose_from_record(run, rec, repo=repo)
    d = wave.run_dir(run)
    d.mkdir(parents=True, exist_ok=True)
    # An approval left from an earlier run of this name is not this wave's:
    # removed before anything is staged (a record that cannot be removed
    # stages nothing), and the fresh staged_id below keeps any copy of it
    # from digesting this marker.
    from . import approval
    try:
        stale = approval.discard_stale(run)
    except approval.ApprovalError as exc:
        raise RecordError(str(exc)) from exc
    wave._write_task_list(d, out["tasks"])
    # The measured table's below-floor pairs (shadow mode) travel with the
    # staging: in staged.json, the run's event and the tick's answer -- the
    # person approving the wave reads them there.
    shadow = list(out.get("yield_floor_shadow") or [])
    write_json_atomic(d / "staged.json",
                      {"pr": rec["pr"], "repo": str(repo),
                       "priority": out["priority"], "tasks": len(out["tasks"]),
                       "yield_floor_shadow": shadow,
                       "staged_id": secrets.token_hex(8)},
                      mode=0o644, ensure_ascii=True)
    try:
        if stale:
            wave.record(run, "rework_stale_approval_removed", "", pr=rec["pr"])
        wave.record(run, "rework_staged", "", pr=rec["pr"], tasks=len(out["tasks"]),
                    yield_floor_shadow=shadow,
                    next_step=f"`delfin-agent swarm wave approve {rec['pr']}`")
    except OSError:
        pass
    _save_attempts(run, rec["pr"], 1, closed=False, attempts_path=attempts_path,
                   verdicts=rec.get("verdicts"))
    return {"run": run, "pr": rec["pr"], "attempts": 1,
            "started": False, "staged": True, "tasks": len(out["tasks"]),
            "priority": out["priority"], "closed": False,
            "close_recommended": None, "yield_floor_shadow": shadow,
            "awaiting": f"a person's approval: delfin-agent swarm wave approve {rec['pr']}"}


def _start_driven(run: str, tasks: list, repo: str | Path, priority: int) -> None:
    """Start the wave the way ``swarm wave start`` does (``mcp_server.h_start``):
    refused while the swarm is stopped, and DRIVEN with its stages on, so the
    tick starts the integrator, lander, reviewers and fixer as their arms end.
    ``wave.start`` alone does neither: a run it starts is not driven, and the
    tick only advances driven runs, so the arms were all that ever ran.

    Reached ONLY from ``start_approved`` -- the one place a staged rework wave
    is started, and it is reached there because a person's approval record
    outside the member trees said so (``swarm/approval.py``). Even so the
    gate inside ``wave._launch`` re-checks the approval at every member
    launch: this function releases the hold only by naming the wave, never
    by bypassing the check.
    """
    from . import guard
    if guard._flag().exists():
        raise wave.WaveError(
            "the swarm is stopped (EMERGENCY_STOPPED): clear the stop first")
    wave.start(run, tasks, str(repo), wait=False)
    with wave._state_lock(run):
        st = wave.load_state(run)
        st["stages"] = True
        st["driven"] = True
        st["priority"] = int(priority)
        wave._save_state(run, st)


def start_approved(run: str, *, repo: str | Path | None = None) -> dict:
    """Start the STAGED wave of one PR: the person's own command, reached
    only after ``swarm/approval.py`` wrote the approval at a terminal.

    Input: the run name (``rework-<pr>``), or the PR number. The staged
    ``tasks.json`` is read from disk -- the bytes the approval digests, so
    what starts is what was approved, not what the recipe would compose
    now. Refused (and nothing starts): nothing staged; no approval, or a
    stale one -- the reason comes from ``approval.hold_reason``, the same
    check ``wave._launch`` runs at every member launch.
    """
    from . import approval
    run = staged_run_name(run)
    held = approval.hold_reason(run)
    if held:
        raise RecordError(f"run {run} is held: {held}")
    try:
        tasks, marker = approval.approved_wave(run)
    except approval.ApprovalError as exc:
        raise RecordError(f"the staged wave of {run} cannot be started: {exc}") from exc
    base = str(repo or marker.get("repo") or ".")
    _start_driven(run, tasks, base, marker.get("priority") or REWORK_PRIORITY)
    return {"run": run, "pr": marker.get("pr"), "started": True,
            "tasks": len(tasks), "approved": True}


def tick_repo() -> Path:
    """The repository the TICK stages a rework wave in: the operator's
    ``agent.swarm.rework_repo``. The tick's own working directory is wherever
    the service manager started it, so it is never the answer; an unset or
    missing path refuses by name."""
    value = str(wave.settings().get("rework_repo") or "").strip()
    if not value:
        raise RecordError(
            "the tick starts a rework wave only in the operator's repository "
            "and agent.swarm.rework_repo is not set")
    p = Path(value).expanduser()
    # An empty ``.git`` directory passes ``exists()``; git cannot work there.
    if not safe_git.is_checkout(p):
        raise RecordError(f"agent.swarm.rework_repo is not a git repository: {p}")
    return p


def announce_close(run: str, line: dict) -> dict | None:
    """Record the close recommendation in the run's log. A log that cannot be
    written is not a reason to fail a tick: the recommendation is also in the
    state file ``wave.status`` reads."""
    try:
        return wave.record(run, "close_recommended", "", **line)
    except OSError:
        return None


def _attempts_path(run: str, pr: int, attempts_path: Path | None) -> Path:
    if attempts_path is not None:
        return attempts_path
    return wave.run_dir(run) / "rework" / f"{pr}.json"


def _save_attempts(run: str, pr: int, attempts: int, *, closed: bool,
                   attempts_path: Path | None, verdicts=None,
                   recommendation: dict | None = None) -> None:
    p = _attempts_path(run, pr, attempts_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    body = {"attempts": attempts, "wave": run, "pr": pr, "closed": closed,
            "verdicts": list(verdicts or [])}
    if recommendation is not None:
        body["close_recommended"] = recommendation
    p.write_text(json.dumps(body, indent=1))


def close_pr(rec: dict, *, repo: str | Path = ".") -> bool:
    """Close the PR with a comment: a PERSON'S command, never the tick's.

    Reached only from ``delfin-agent swarm wave rework <pr> --close``; the
    tick records a recommendation and stops (``stage_from_record``). Through
    ``gh pr close --comment <text>`` on the forge repository land's own
    reader names; an unreadable forge refuses rather than guessing one. The
    branch is kept: no ``-d``, no force-push, no delete.
    """
    rec = validate_record(rec)
    pr = rec["pr"]
    body = (f"PR {pr} is closed: it failed its second review "
            f"({rework_verdicts(rec)} REWORK verdicts, "
            f"{attempts(rec)} reviews in all). The branch is kept, and the "
            "review record with its findings stays in the harness's directory. "
            "A person closed this pull request.")
    # ``--comment`` takes the TEXT (gh has no file form for it): a path here
    # was posted verbatim as the public closing comment.
    cmd = ["gh", "pr", "close", str(pr), "--comment", body, "-R", _forge(repo)]
    r = land.sh(cmd, repo)
    return r.returncode == 0


def record_close(run: str, rec: dict, closed: bool) -> dict:
    """Mark the PR's rework state closed, after a person's ``--close``."""
    _save_attempts(run, rec["pr"], attempts(rec), closed=bool(closed),
                   attempts_path=None, verdicts=rec.get("verdicts"))
    try:
        wave.record(run, "closed", "", pr=rec["pr"], verdicts=list(rec.get("verdicts") or []),
                    closed=bool(closed))
    except OSError:
        pass
    return {"run": run, "pr": rec["pr"], "closed": bool(closed)}


def _forge(repo: str | Path) -> str:
    """The forge repo, from land's own reader (never a host name of ours).
    Unreadable or empty refuses: closing a PR on a guessed repository is the
    one outward act this module performs."""
    try:
        name = str(land._forge_repo(Path(repo)) or "").strip()
    except Exception as exc:
        raise RecordError(f"the forge repository could not be read: {exc}") from exc
    if not name:
        raise RecordError("the forge repository could not be read")
    return name


def _rework_run(pr: int | str) -> str:
    """The rework wave's run name for one PR: ``rework-<pr>``."""
    return f"rework-{pr}"


def staged_run_name(target: int | str) -> str:
    """The run a person names to ``swarm wave approve``: a PR number is its
    rework wave (``rework-<pr>``); any other name is the staged run itself (a
    from-findings wave has no PR). Validated by ``wave.run_dir`` downstream."""
    text = str(target if target is not None else "").strip()
    return _rework_run(text) if re.fullmatch(r"[0-9]+", text) else text


def recorded_state(pr: int | str, *, strict: bool = False) -> dict:
    """What the recipe already recorded for one PR, or ``{}``.

    ``strict=True`` is the read the approval gate uses: a missing,
    unreadable, half-written or non-object state record RAISES
    ``RecordError`` instead of answering ``{}`` -- to a guard deciding
    whether a person approved something, "I could not read it" must never
    look like "nothing was recorded, so nothing was acted on, so it is
    fine". The default stays the reader's old question (``pending_verdicts``
    and ``close_recommendations`` ask "was anything acted on", where ``{}``
    is the honest answer).
    """
    try:
        p = wave.run_dir(_rework_run(pr)) / "rework" / f"{_pr_number(pr)}.json"
    except wave.WaveError as exc:
        if strict:
            raise RecordError(str(exc)) from exc
        return {}
    try:
        body = json.loads(p.read_text())
    except (OSError, ValueError) as exc:
        if strict:
            raise RecordError(f"the rework state record at {p} cannot be "
                              f"read ({type(exc).__name__})") from exc
        return {}
    if not isinstance(body, dict):
        if strict:
            raise RecordError(f"the rework state record at {p} is not an object")
        return {}
    return body


def close_recommendations(root: Path | None = None) -> list[dict]:
    """Every PR whose record says it failed its second review.

    What ``wave.status`` prints as ``rework_close_recommended``: the rows a
    person acts on with ``delfin-agent swarm wave rework <pr> --close``. It
    reads the records, not the waves -- a record can be written before any
    wave of its PR was started, and the recommendation is about the review,
    not the run.
    """
    d = (root or wave.root()) / "reviews"
    if not d.is_dir():
        return []
    out: list[dict] = []
    for p in sorted(d.glob("*.json")):
        if p.name.startswith("."):
            continue
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            continue
        if not isinstance(rec, dict) or not isinstance(rec.get("pr"), int):
            continue
        if rework_verdicts(rec) >= 2 and not recorded_state(rec["pr"]).get("closed"):
            out.append(close_recommendation(rec))
    return out


def pending_verdicts(root: Path | None = None) -> list[dict]:
    """Every record in the harness's reviews directory the tick would act on.

    The tick's consumer: a record whose verdicts hold a REWORK and that
    nothing was done about yet. A record already acted on is skipped BEFORE
    anything is composed -- before this, every record was re-read on every
    tick and handed to ``start_from_record``, which answered "started:
    false" for the ones whose wave existed but composed nothing to answer it
    (2026-12-05). A second-REWORK record is skipped the same way: its close
    recommendation is already recorded, and announcing it again on every tick
    is the noise that teaches a person to ignore the line.
    """
    d = (root or wave.root()) / "reviews"
    if not d.is_dir():
        return []
    out: list[dict] = []
    for p in sorted(d.glob("*.json")):
        if p.name.startswith("."):
            continue
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            continue
        # A malformed record is skipped, never raised: one bad file must not
        # stop the tick (it used to crash it before the tick saved its state,
        # so every stall alert was sent again each minute).
        try:
            rec = validate_record(rec)
        except (RecordError, TypeError, AttributeError, ValueError):
            continue
        if "REWORK" not in rec["verdicts"]:
            continue
        state = recorded_state(rec["pr"])
        if state and not (rework_verdicts(rec) >= 2
                          and not state.get("close_recommended")):
            continue
        out.append(rec)
    return out
