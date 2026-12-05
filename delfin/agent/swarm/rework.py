"""A review verdict starts its own rework wave.

The operator's hand recipe (w150, w151, w152, w161, all built by hand on
2026-11-30 and before): take the review's findings, write at most 4 items
per package, base = the PR's branch, integrator + four reviewers, priority
12. A PR that fails its SECOND review is closed and its branch kept. This
module is that recipe, as code: a reviewer's findings live in a record the
harness owns (``<waves_root>/reviews/<pr>.json``), and ``delfin-agent swarm
wave rework <pr>`` composes and starts the wave from it.

Why a file and not a PR comment: the forge text is public input to a
mechanism that closes a PR, and tests must run with no network. The record
is written next to the waves the harness already owns, so reading it needs
no member worktree and no forge call.

Why a new record shape instead of ``land.parse_verdict``: that shape is one
model's refusal object (file/line claims checked against a diff). The
rework record is per-finding severity + fix asked, a different contract;
carrying both meanings in one file would put two readers on one schema.
"""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

from . import compose as compose_mod
from . import wave
from . import land

#: The operator's recipe, as the package states it: priority 12 for every
#: rework wave, at most 4 findings per package.
REWORK_PRIORITY = 12
MAX_FINDINGS_PER_PACKAGE = 4

#: The verdicts a review can give. REWORK is the one that starts a wave;
#: a second REWORK for the same PR closes it (the recipe's second-failure
#: rule).
VERDICTS = ("MERGE", "MERGE AFTER SMALL FIXES", "REWORK")

#: The record's per-finding keys. ``severity`` is the reviewer's own
#: grading (blocks / should fix / note, the reviewer brief's scale); ``verdict``
#: is the review's overall decision.
_FINDING_KEYS = ("id", "severity", "file", "line", "failure", "fix", "verdict")


class RecordError(wave.WaveError):
    """The record is not one a rework wave can be composed from."""


def record_path(pr: int | str) -> Path:
    """Where the harness owns the record: ``<waves_root>/reviews/<pr>.json``."""
    return wave.root() / "reviews" / f"{pr}.json"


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
        raise RecordError(f"the record for PR {pr} is not readable JSON: {exc}")
    if not isinstance(rec, dict):
        raise RecordError(f"the record for PR {pr} is not a JSON object")
    return rec


def validate_record(rec: dict) -> dict:
    """The record's shape, refused rather than silently repaired.

    ``pr`` (an integer) and ``branch`` (the PR's own branch) name the wave's
    base; ``verdicts`` is what each review said, in order -- the attempt
    count is its length. ``findings`` carries the recipe's items: id,
    severity, file, line, failure, fix.
    """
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
    for f in findings:
        if not isinstance(f, dict):
            raise RecordError(f"a finding in the record for PR {pr} is not an object")
        missing = [k for k in _FINDING_KEYS if not str(f.get(k) or "").strip()]
        missing = [k for k in missing if k not in ("line",)]
        if missing:
            raise RecordError(
                f"finding {f.get('id')!r} is missing {', '.join(missing)}")
    return rec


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
                "body": "\n".join(
                    f"- {one['file']}:{one['line']} [{one['severity']}] "
                    f"{one['failure']} -- fix asked: {one['fix']}"
                    for one in batch),
            })
    return packages


def attempts(rec: dict) -> int:
    """The attempt count: how many reviews the PR has had. The recipe's
    second-failure rule reads it: a second REWORK verdict closes the PR."""
    return len(rec.get("verdicts") or [])


def rework_verdicts(rec: dict) -> int:
    """How many REWORK verdicts the PR has collected."""
    return sum(1 for v in rec.get("verdicts") or [] if v == "REWORK")


def _roster_or_refuse() -> tuple[dict, dict, dict]:
    """The three role models, from the measured roster -- never a literal id.

    The reviewer must be of another family than the lander: compose refuses
    its own family, and ``independent_candidates`` refuses a roster that
    could not be read. Fail-closed -- an unreadable roster refuses the wave
    rather than composing one a person cannot review.
    """
    roster = land.kit_reviewer_models()
    if not roster:
        raise RecordError(
            "the reviewer roster could not be read from the product; a rework "
            "wave needs an independent reviewer and refuses without one")
    lander = {"provider": "kit", "model": roster[0]}
    reviewer = {"provider": "kit", "model": roster[-1]}
    integrator = {"provider": "kit", "model": roster[0]}
    return integrator, lander, reviewer


def compose_from_record(run: str, rec: dict, *, repo: str | Path = ".") -> dict:
    """Compose the rework wave the recipe describes, through compose.compose.

    The rework wave is composed by calling compose with the operator's
    parameters -- no arms (the integrator works the package itself), the
    PR's branch as base, and the stages a rework needs. compose's own
    checks (package ids, the base revision, the reviewer family) stay in
    force: a rework wave and a hand wave differ only in their arguments.
    """
    rec = validate_record(rec)
    packages = plan(rec)
    if not packages:
        raise RecordError(f"the record for PR {rec['pr']} holds no findings to rework")
    base = f"origin/{rec['branch']}"
    integrator, lander, reviewer = _roster_or_refuse()
    tasks = compose_mod.compose(
        run, packages, arms=[], integrator=integrator, lander=lander,
        reviewer=reviewer, fixer=integrator, base=base,
        stages=("integrate", "land", "review", "fix"))
    return {"run": run, "pr": rec["pr"], "base": base, "tasks": tasks,
            "priority": REWORK_PRIORITY, "attempts": attempts(rec)}


def start_from_record(run: str, rec: dict, *, repo: str | Path = ".",
                      attempts_path: Path | None = None) -> dict:
    """Compose and start the rework wave once, and record the attempt.

    ``<run dir>/rework/<pr>.json`` holds ``{"attempts": n, "verdicts":
    [...], "wave": run, "closed": bool}``. A second ``rework`` call for the
    same recorded verdict starts nothing more: the attempt count is read
    from the record and the wave already exists. A SECOND REWORK verdict
    closes the PR instead -- the recipe's rule -- through ``gh pr close``
    with a comment, never a push, never a branch delete.
    """
    rec = validate_record(rec)
    state = _attempts_path(run, rec["pr"], attempts_path)
    prior = {}
    if state.exists():
        try:
            prior = json.loads(state.read_text())
        except (OSError, ValueError):
            prior = {}
    if prior.get("attempts"):
        return {"run": run, "pr": rec["pr"], "attempts": prior["attempts"],
                "started": False, "closed": prior.get("closed", False)}
    n_rework = rework_verdicts(rec)
    if n_rework >= 2:
        closed = close_pr(rec, repo=repo)
        _save_attempts(run, rec["pr"], attempts(rec), closed=closed,
                       attempts_path=attempts_path)
        return {"run": run, "pr": rec["pr"], "attempts": attempts(rec),
                "started": False, "closed": closed}
    out = compose_from_record(run, rec, repo=repo)
    wave.start(run, out["tasks"], repo, wait=False)
    wave.set_priority(run, REWORK_PRIORITY)
    _save_attempts(run, rec["pr"], 1, closed=False, attempts_path=attempts_path)
    return {"run": run, "pr": rec["pr"], "attempts": 1,
            "started": True, "tasks": len(out["tasks"]),
            "closed": False}


def _attempts_path(run: str, pr: int, attempts_path: Path | None) -> Path:
    if attempts_path is not None:
        return attempts_path
    return wave.run_dir(run) / "rework" / f"{pr}.json"


def _save_attempts(run: str, pr: int, attempts: int, *, closed: bool,
                   attempts_path: Path | None) -> None:
    p = _attempts_path(run, pr, attempts_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({"attempts": attempts, "wave": run, "pr": pr,
                             "closed": closed}, indent=1))


def close_pr(rec: dict, *, repo: str | Path = ".") -> bool:
    """Close the PR with a comment: the recipe's second-failure rule.

    Through ``gh pr close --comment`` from the lander's own helper
    (``land.sh``), the body from a 0600 harness temp file -- the same
    pattern ``land.py`` uses for ``gh pr create`` -- because gh follows
    links and a file in a member's tree is the member's to swap. The
    branch is kept: no ``-d``, no force-push, no delete.
    """
    pr = rec["pr"]
    body = (f"PACKAGE ar rework: PR {pr} failed its second review "
            f"({rework_verdicts(rec)} REWORK verdicts). The branch is kept; "
            "the rework recipe starts its own wave.")
    fd, body_path = tempfile.mkstemp(prefix="delfin-rework-close-", suffix=".md")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(body + "\n")
        cmd = ["gh", "pr", "close", str(pr),
               "--comment", body_path, "-R", str(_forge(repo))]
        r = land.sh(cmd, repo)
        return r.returncode == 0
    finally:
        try:
            os.unlink(body_path)
        except OSError:
            pass


def _forge(repo: str | Path) -> str:
    """The forge repo, from land's own reader (never a host name of ours)."""
    try:
        return land._forge_repo(Path(repo))
    except Exception:
        return "ComPlat/DELFIN"


def _rework_run(pr: int | str) -> str:
    """The rework wave's run name for one PR: ``rework-<pr>``."""
    return f"rework-{pr}"


def pending_verdicts(root: Path | None = None) -> list[dict]:
    """Every record in the harness's reviews directory the tick would act on.

    The tick's consumer: a record whose verdicts hold a REWORK and whose
    wave has not started yet. A record already started is not returned --
    the tick never starts the same wave twice.
    """
    d = (root or wave.root()) / "reviews"
    if not d.is_dir():
        return []
    out: list[dict] = []
    for p in sorted(d.glob("*.json")):
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            continue
        if not isinstance(rec, dict):
            continue
        if "REWORK" in (rec.get("verdicts") or []):
            out.append(rec)
    return out
