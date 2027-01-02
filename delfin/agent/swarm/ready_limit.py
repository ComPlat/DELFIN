"""The limit on open, non-draft ("ready") pull requests, kept in one place.

Measured 2027-01-02 over 21 days of one repository: 56 of 540 member pull
requests were closed unmerged after 3,108 PR-hours and 103 CI runs, 35 of them
opened by the lander before its own land check had passed; the CI queue formed
on every day with more than about 120 runs. A ready pull request takes a full
CI run per push, a draft takes none, so the number that has to stay bounded is
the number of READY pull requests.

The rules this module keeps:

* A pull request is opened as a DRAFT unless the land check of its member has
  passed; a lander stage with no passed land check opens nothing.
* Opening a ready pull request, or marking one ready, is refused while
  ``READY_MAX`` or more are ready. Drafts are not counted, and neither are the
  merge train's own ``batch/`` pull requests (they carry pull requests that are
  counted already). A refused ready opening is opened as a draft instead.
* A security fix (head ``sec/...``, or a ``security`` label) is exempt; every
  use of the exemption is written to ``ready_limit.log``.
* A builder wave is refused while MORE than ``READY_MAX`` are ready.
* An unreadable count refuses (fail closed); it never reads as zero.

The count is ONE ``gh pr list`` call with an explicit ``--limit``: gh's
default page of 30 reported "30 open" for 57 on the day of the measurement.
The answer is kept for ``MAX_AGE`` seconds in a file of the caller's own
directory and dropped after every opening or ready mark made through here.

The file has no import from the package at module level, so an operator script
can run it by path: ``python ready_limit.py count|list|admit|forget``.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

#: At most this many open, non-draft pull requests (decision 2027-01-02).
READY_MAX = 25
#: Seconds a count is reused before gh is asked again.
MAX_AGE = 60
#: Explicit page size; a full page means the count is a lower bound.
PAGE = 500
SECURITY_PREFIX = "sec/"
SECURITY_LABELS = ("security",)
#: Heads of the merge train's own pull requests: carriers, not members.
VEHICLE_PREFIX = "batch/"
_FIELDS = "number,isDraft,headRefName,labels"


def _run(argv):
    return subprocess.run(list(argv), capture_output=True, text=True, timeout=120)


def _cache_file(cache_dir, repo: str) -> Path | None:
    if not cache_dir:
        return None
    return Path(cache_dir) / (".ready_prs." + "".join(c if c.isalnum() else "_" for c in repo) + ".json")


def forget(repo: str, cache_dir) -> None:
    """Drop the kept count: the next question asks gh again."""
    path = _cache_file(cache_dir, repo)
    try:
        if path is not None:
            path.unlink()
    except OSError:
        pass


def open_prs(repo: str, *, cache_dir=None, run=_run, max_age: float = MAX_AGE,
             now=time.time) -> list[dict] | None:
    """Every open pull request of ``repo`` (number, isDraft, headRefName,
    labels), or None when gh gave no usable answer."""
    path = _cache_file(cache_dir, repo)
    if path is not None:
        try:
            kept = json.loads(path.read_text())
            if kept["repo"] == repo and 0 <= now() - float(kept["t"]) <= max_age \
                    and isinstance(kept["prs"], list):
                return kept["prs"]
        except (OSError, ValueError, KeyError, TypeError):
            pass
    try:
        r = run(["gh", "pr", "list", "--repo", repo, "--state", "open",
                 "--limit", str(PAGE), "--json", _FIELDS])
        prs = json.loads(r.stdout) if r.returncode == 0 else None
    except (OSError, ValueError, subprocess.SubprocessError):
        prs = None
    if not isinstance(prs, list) or not all(isinstance(p, dict) for p in prs):
        return None
    if path is not None:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp = tempfile.mkstemp(prefix=path.name + ".", dir=path.parent)
            with os.fdopen(fd, "w") as fh:
                json.dump({"t": now(), "repo": repo, "prs": prs}, fh)
            os.replace(tmp, path)
        except OSError:
            pass
    return prs


def _labels(pr: dict) -> list[str]:
    return [str(lb.get("name") if isinstance(lb, dict) else lb) for lb in pr.get("labels") or []]


def is_security(branch: str = "", labels=()) -> bool:
    return str(branch).startswith(SECURITY_PREFIX) or any(
        str(lb).lower() in SECURITY_LABELS for lb in labels)


def counts(prs: list[dict]) -> dict:
    """``open``, ``ready``, ``draft`` and ``vehicles`` of a pull request list;
    ``ready`` is what the limit is held against."""
    draft = sum(1 for p in prs if p.get("isDraft"))
    vehicles = sum(1 for p in prs if not p.get("isDraft")
                   and str(p.get("headRefName") or "").startswith(VEHICLE_PREFIX))
    return {"open": len(prs), "draft": draft, "vehicles": vehicles,
            "ready": len(prs) - draft - vehicles, "lower_bound": len(prs) >= PAGE}


def _note(cache_dir, **row) -> None:
    if not cache_dir:
        return
    try:
        with open(Path(cache_dir) / "ready_limit.log", "a") as fh:
            fh.write(json.dumps({"t": round(time.time(), 1), **row}) + "\n")
    except OSError:
        pass


def admit(action: str, repo: str, *, branch: str = "", pr: int | None = None,
          limit: int = READY_MAX, cache_dir=None, run=_run) -> tuple[bool, str]:
    """May ``action`` happen now? ``(allowed, why)``.

    ``draft`` (open a draft) is always allowed. ``open`` (open a ready pull
    request) and ``ready`` (mark ``pr`` ready) are refused at ``limit`` ready
    pull requests or more, ``wave`` (start a builder wave) above ``limit``.
    """
    if action == "draft":
        return True, "a draft is not counted"
    if action not in ("open", "ready", "wave"):
        return False, f"unknown action {action!r}"
    prs = open_prs(repo, cache_dir=cache_dir, run=run)
    labels: list[str] = []
    if prs is not None and pr is not None:
        row = next((p for p in prs if p.get("number") == pr), None)
        if row is None:
            return False, f"#{pr} is not an open pull request of {repo}"
        if not row.get("isDraft"):
            return True, f"#{pr} is ready already"
        branch, labels = branch or str(row.get("headRefName") or ""), _labels(row)
    c = counts(prs) if prs is not None else None
    seen = "unknown" if c is None else str(c["ready"]) + ("+" if c["lower_bound"] else "")
    if action != "wave" and is_security(branch, labels):
        _note(cache_dir, kind="security_exempt", action=action, repo=repo,
              branch=branch, pr=pr, ready=seen, limit=limit)
        return True, (f"security exemption for {branch or '#' + str(pr)} "
                      f"({seen} ready, limit {limit}); logged")
    if c is None:
        return False, f"the ready count of {repo} could not be read (gh); refused"
    over = c["ready"] > limit if action == "wave" else c["ready"] >= limit
    if over:
        return False, (f"{seen} ready pull requests open in {repo} (limit {limit}, "
                       f"{c['draft']} drafts not counted); land or close first")
    return True, f"{seen} ready pull requests (limit {limit})"


def landtest_passed(run: str, tid: str) -> bool:
    """Whether the harness's own land-check record of ``tid`` says ``ok``."""
    from . import landcheck
    try:
        rec = landcheck.read_record(run, tid)
    except Exception:  # an unreadable record is not a passed check
        return False
    return bool(rec) and rec.get("ok") is True


def create(cmd, cwd, *, run: str, tid: str, branch: str, draft: bool, sh,
           root=None, log=print):
    """Run the lander's ``gh pr create`` argv under the rules above.

    Returns what ``sh`` returned, or a failed ``CompletedProcess`` that ran
    nothing when ``tid`` is a lander stage whose land check has not passed.
    """
    from . import landline
    cmd = list(cmd)
    repo = cmd[cmd.index("--repo") + 1]
    passed = landtest_passed(run, tid)
    if tid in landline.STAGES and not passed:
        return subprocess.CompletedProcess(
            cmd, 1, "", "no pull request opened: the land check of this stage has not passed")
    why = "the run lands as drafts" if draft else "" if passed else "no passed land check"
    if not why:
        ok, said = admit("open", repo, branch=branch, cache_dir=root,
                         run=lambda argv: sh(list(argv), cwd))
        why = "" if ok else said
        if ok and is_security(branch):
            log(f"{run}/{tid}: {said}")
    if why:
        cmd.append("--draft")
        log(f"{run}/{tid}: opened as a draft -- {why}")
    r = sh(cmd, cwd)
    if r.returncode == 0:
        forget(repo, root)
    return r


def main(argv=None) -> int:
    """``count|list|forget --repo R`` and ``admit open|ready|wave|draft --repo R
    [--head B] [--pr N] [--max N]``; exit 0 allowed, 3 refused, 2 usage."""
    args = list(sys.argv[1:] if argv is None else argv)
    opt = {"--repo": "", "--head": "", "--pr": "", "--max": str(READY_MAX), "--cache-dir": ""}
    words = []
    while args:
        a = args.pop(0)
        if a in opt and args:
            opt[a] = args.pop(0)
        else:
            words.append(a)
    repo, cache = opt["--repo"], opt["--cache-dir"] or None
    if not words or not repo or not opt["--max"].isdigit() or (opt["--pr"] and not opt["--pr"].isdigit()):
        print(main.__doc__)
        return 2
    if words[0] == "forget":
        forget(repo, cache)
        return 0
    if words[0] in ("count", "list"):
        prs = open_prs(repo, cache_dir=cache)
        if prs is None:
            print("ready=unknown (gh gave no usable answer)")
            return 3
        c = counts(prs)
        print(f"ready={c['ready']} draft={c['draft']} vehicles={c['vehicles']} "
              f"open={c['open']} limit={opt['--max']}")
        if words[0] == "list":
            for p in sorted(prs, key=lambda p: p.get("number") or 0):
                if not p.get("isDraft"):
                    print(f"#{p.get('number')} {p.get('headRefName')}")
        return 0
    if words[0] == "admit" and len(words) == 2:
        ok, why = admit(words[1], repo, branch=opt["--head"], limit=int(opt["--max"]),
                        pr=int(opt["--pr"]) if opt["--pr"] else None, cache_dir=cache)
        print(("allowed: " if ok else "refused: ") + why)
        return 0 if ok else 3
    print(main.__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
