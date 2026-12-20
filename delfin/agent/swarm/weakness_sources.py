"""The five scans that fill the weakness ledger (``swarm/weakness.py``).

Each source is one small reader over a record that ALREADY EXISTS: this
module interprets, it does not fetch, and it does not re-measure what
another instrument measured. Nothing here calls the network, git, or gh --
the same line ``ci_watch`` holds ("it consumes data the agent has already
fetched"). Where a source needs a fetched record, the record is an argument
(a parsed CI report, a directory of review records, a tree to scan), so the
fixture drives the real classifier and a test cannot pass on a guess.

  flaky CI failures   from fetched CI reports: a failing test whose file the
                      run did not change is a flaky CANDIDATE, not a defect;
                      it enters the ledger and repeats raise the count.
  escape classes      from the harness's review records (swarm/rework.py):
                      a finding that the FINAL verdict merged anyway.
  land-check infra    from the harness's land-check result records: a
                      finding that is a git/tool error, not about the bundle.
  jammed runs         runs whose newest file is older than the jam limit and
                      whose members never reached final.
  dead code           from commit_metrics.reachability -- the ratchet's own
                      numbers, only its NEWLY unmounted names.

Every observation carries an evidence key that names its record, so
re-scanning the same records cannot inflate a count (weakness.
record_sighting); a count grows only when a NEW record shows the weakness
again. A source that cannot judge answers with a named gap in its summary
("unclassifiable"), never with silence -- an empty list that hides an
unreadable input is the fail-open this loop exists to avoid.
"""
from __future__ import annotations

import json
import time
from datetime import date
from pathlib import Path
from typing import Iterable

from . import wave
from . import weakness


# -- (a) flaky CI failures ----------------------------------------------------------

def _test_file(token: str) -> str:
    """The file part of a FAILED/ERROR token: ``tests/x.py::t`` -> ``tests/x.py``."""
    return token.split("::", 1)[0].strip()


def _clean_token(line: str) -> str:
    """``FAILED tests/x.py::t - AssertionError`` -> ``tests/x.py::t``.

    ``ci_watch.failing_tests`` returns the whole line; the node id is what
    between the leading marker and the ``" - "`` reason separator.
    """
    body = line[7:] if line.startswith("FAILED ") else \
        (line[6:] if line.startswith("ERROR ") else line)
    return body.split(" - ", 1)[0].strip()


def flaky_observations(reports: Iterable[dict]) -> tuple[list[dict], list[dict]]:
    """Flaky candidates from fetched CI reports: ``(observations, gaps)``.

    Each report is one run's fetched record::

        {"run": <id>, "date": "YYYY-MM-DD", "log": <text>,
         "changed_files": ["delfin/agent/x.py", ...]}

    The log text is parsed with ``ci_watch.failing_tests`` -- the CI
    reader the product already uses, so the FAILED/ERROR grammar lives in
    one place. A failing test is a FLAKY CANDIDATE when the run did not
    change the test's file: the same red a PR cannot have caused. It is not
    called a defect here; the ledger counts repeats, and weakness.propose
    drafts a wave at the operator's threshold.

    A report without ``changed_files`` cannot be judged -- claiming "the
    test's file was not touched" about a run whose changes were never read
    is exactly the unfounded claim this class of record invites -- so it is
    returned in ``gaps`` with the reason, and NO observation comes from it.
    """
    from ..ci_watch import failing_tests
    obs: list[dict] = []
    gaps: list[dict] = []
    for rep in reports:
        run = str(rep.get("run") or "").strip()
        if not run:
            gaps.append({"report": str(rep)[:80], "why": "no run id"})
            continue
        changed = rep.get("changed_files")
        if not isinstance(changed, list):
            gaps.append({"run": run,
                         "why": "no changed_files: flakiness cannot be judged"})
            continue
        changed_files = {_test_file(str(p)) for p in changed}
        day = str(rep.get("date") or "").strip()
        try:
            day = date.fromisoformat(day).isoformat()
        except (TypeError, ValueError):
            gaps.append({"run": run, "why": f"date {rep.get('date')!r} is not "
                        "an ISO date: the sighting would land on the wrong day"})
            continue
        touched: set[str] = set()
        for raw in failing_tests(str(rep.get("log") or "")):
            token = _clean_token(raw)
            if not token or token in touched:
                continue
            touched.add(token)
            if _test_file(token) in changed_files:
                continue   # the run changed that file: its red is its own
            obs.append({"class": "flaky-test", "location": token, "seen": day,
                        "evidence": {"key": f"ci:{run}:{token}",
                                     "ref": f"CI run {run}", "detail": raw}})
    return obs, gaps


def read_ci_reports(directory: Path) -> tuple[list[dict], list[str]]:
    """The operator's fetched CI reports: ``(reports, unreadable_names)``.

    One JSON file per run under ``directory`` (what an ``gh run view
    --log-failed`` pass plus the PR's file list produces, saved by whoever
    runs it). A file that cannot be read or parsed is listed, never skipped
    in silence.
    """
    reports: list[dict] = []
    bad: list[str] = []
    try:
        files = sorted(Path(directory).glob("*.json"))
    except OSError:
        return [], [f"{directory}: unreadable"]
    for p in files:
        try:
            got = json.loads(p.read_text())
        except (OSError, ValueError):
            bad.append(p.name)
            continue
        if isinstance(got, dict):
            reports.append(got)
        elif isinstance(got, list):
            reports.extend(r for r in got if isinstance(r, dict))
        else:
            bad.append(p.name)
    return reports, bad


# -- (b) final-tier review verdicts -> escape classes --------------------------------

#: The verdicts that let a PR through. A finding recorded under one of these
#: escaped the final tier: the review saw it and the PR landed anyway -- the
#: "escape class" the operator used to keep in her head. A REWORK verdict is
#: not an escape: that review already routed the PR into a rework wave
#: (``swarm/rework.py`` owns that path).
_MERGED_VERDICTS = ("MERGE", "MERGE AFTER SMALL FIXES")


def escape_observations(rec: dict) -> list[dict]:
    """Escape-class observations from one review record (swarm/rework.py).

    The record's LAST verdict is the final tier's decision; findings under a
    merged verdict are the escapes. ``location`` is the finding's own class
    when it names one (the operator's record may write ``"class":
    "claim-drift"``) and its ``file:line`` otherwise, so the same KIND of
    escape at the same place counts up, and a wave is drafted at the
    threshold like any other class. Security findings carry the flag through
    ``rework.security_finding`` -- one containment escape proposes at once.
    """
    from . import rework
    verdicts = [str(v) for v in (rec.get("verdicts") or [])]
    if not verdicts or verdicts[-1] not in _MERGED_VERDICTS:
        return []
    pr = rec.get("pr", "?")
    day = str(rec.get("reviewed_at") or "")
    try:
        day = date.fromisoformat(day).isoformat()
    except ValueError:
        day = ""            # no stated date: the sighting lands on today
    out: list[dict] = []
    for i, f in enumerate(rec.get("findings") or []):
        if not isinstance(f, dict):
            continue
        loc = str(f.get("class") or "").strip() or \
            (str(f.get("file") or "") +
             (f":{f.get('line')}" if f.get("line") is not None else ""))
        if not loc.strip():
            continue   # nothing to point at: no location, no row
        out.append({"class": "escape-class", "location": loc,
                    "security": rework.security_finding(f),
                    "seen": day or None,
                    "evidence": {"key": f"review:{pr}:{f.get('id') or i}",
                                 "ref": f"review record of PR {pr}",
                                 "detail": str(f.get("failure") or "")[:300]}})
    return out


def review_records(root: Path | None = None) -> tuple[list[dict], list[str]]:
    """The harness's review records: ``(records, unreadable_names)``."""
    d = (root or wave.root()) / "reviews"
    recs: list[dict] = []
    bad: list[str] = []
    try:
        files = sorted(d.glob("*.json"))
    except OSError:
        return [], [f"{d}: unreadable"]
    for p in files:
        if p.name.startswith("."):
            continue
        try:
            got = json.loads(p.read_text())
        except (OSError, ValueError):
            bad.append(p.name)
            continue
        if isinstance(got, dict) and isinstance(got.get("pr"), int):
            recs.append(got)
        else:
            bad.append(p.name)
    return recs, bad


# -- (c) land-check infrastructure errors ---------------------------------------------

#: A blocking finding that is about the DUTY, not the bundle: git, the
#: budget, a base nobody could refresh, a run that gave no verdict. Matched
#: against the exact sentence families ``landcheck.blocking_findings``
#: writes -- a NEW sentence there is a miss here, so the two are pinned
#: together by
#: tests/test_the_swarm_finds_its_own_weaknesses_and_drafts_a_wave_for_each.py
#: (every infra class in a duty result must be classified).
_INFRA_MARKS = (
    ("base not usable", ("the base is not usable",)),
    ("base could not be refreshed", ("could not be refreshed", "stale base")),
    ("duty ran out of budget", ("ran out of budget", "skipped a step")),
    ("no verdict from the test run", ("gave no verdict",)),
    ("prior-art scan failed", ("prior-art search could not run",)),
    ("review-class checks did not run", ("did not run",)),
)


def infra_reason(line: str) -> str:
    """Which infrastructure failure this finding names, or "" for a bundle finding."""
    low = str(line or "").lower()
    for reason, marks in _INFRA_MARKS:
        if any(m in low for m in marks):
            return reason
    return ""


def landcheck_observations(entry: dict) -> tuple[list[dict], str]:
    """Infra observations from one land-check record: ``(observations, gap)``.

    ``entry`` is ``{"run", "tid", "result"}`` with the HARNESS's result (the
    one ``landcheck.read_record`` answers with -- never the member's copy,
    same rule P1/P2). The findings are produced by
    ``landcheck.blocking_findings`` over the result, so the sentences are
    the product's own; each that reads as a tool/git/budget failure becomes
    one observation, located at the NAMED failure reason so the same
    infrastructure bug seen in three runs counts to three.
    """
    from . import landcheck
    run, tid = str(entry.get("run") or ""), str(entry.get("tid") or "")
    result = entry.get("result")
    if not run or not tid or not isinstance(result, dict):
        return [], f"{run}/{tid}: no harness result"
    gap = ""
    if result.get("not_measured") or result.get("base_unresolved"):
        pass  # those ARE the infra findings; blocking_findings names them
    try:
        findings = landcheck.blocking_findings(result)
    except Exception as exc:      # a result this old shape cannot feed
        return [], f"{run}/{tid}: blocking_findings failed: {exc}"
    out: list[dict] = []
    for line in findings:
        reason = infra_reason(line)
        if not reason:
            continue
        out.append({"class": "landcheck-infra", "location": reason,
                    "evidence": {"key": f"landcheck:{run}/{tid}:{reason}",
                                 "ref": f"land-check of {run}/{tid}",
                                 "detail": line[:300]}})
    if not out and not findings:
        gap = f"{run}/{tid}: the record shows no blocking findings"
    return out, gap


def landcheck_entries(root: Path | None = None) -> list[dict]:
    """Every run's harness land-check records, as ``{run, tid, result}`` rows."""
    from . import landcheck
    root = Path(root) if root else wave.root()
    out: list[dict] = []
    try:
        dirs = [p for p in root.iterdir() if p.is_dir()]
    except OSError:
        return []
    suffix = landcheck.RECORD_REL_TMPL.split("{tid}")[1]   # ".landtest_result.json"
    for d in sorted(dirs):
        for p in sorted(d.glob(f"*{suffix}")):
            tid = p.name[: -len(suffix)]
            try:
                result = json.loads(p.read_text())
            except (OSError, ValueError):
                continue
            if isinstance(result, dict):
                out.append({"run": d.name, "tid": tid, "result": result})
    return out


# -- (d) jammed runs -----------------------------------------------------------------

def jam_observations(now: float | None = None, root: Path | None = None,
                     limit_d: float | None = None) -> list[dict]:
    """Runs past the jam limit whose members never reached final.

    A run's age is the newest write among the run's own top-level records
    (member logs, state, events; not the observer's dot-files, which every
    tick rewrites, and not the member worktrees): the operator's rule was "if nothing has touched it in three weeks it is
    jammed, not resting". The limit is ``agent.swarm.run_jam_max_d``
    (``weakness.run_age_limit_d``). The evidence key carries the age in
    whole days, so a rescan on the same day is a dup and a run still jammed
    a day later counts again -- which is exactly what it is.
    """
    limit = weakness.run_age_limit_d() if limit_d is None else float(limit_d)
    now = time.time() if now is None else float(now)
    root = Path(root) if root else wave.root()
    out: list[dict] = []
    try:
        dirs = sorted(p for p in root.iterdir() if (p / "state.json").is_file())
    except OSError:
        return []
    for d in dirs:
        try:
            st = wave.load_state(d.name)
        except wave.WaveError:
            continue   # a directory whose name is not a run id is not a run
        agents = st.get("agents") or {}
        if not agents:
            continue          # never started: nothing can be jammed
        # The run's own top-level records only (member logs, state, events):
        # the dot-files are the observer's cursor and locks, rewritten on
        # every tick for every run, and the member worktrees below are full
        # checkouts -- walking them stats tens of thousands of files per run.
        newest = 0.0
        for p in d.iterdir():
            try:
                if p.is_file() and not p.name.startswith("."):
                    newest = max(newest, p.stat().st_mtime)
            except OSError:
                continue
        if newest <= 0.0:
            continue
        age_d = (now - newest) / 86400.0
        if age_d < limit:
            continue
        pending = [tid for tid in agents
                   if not (d / f"{tid}.final").exists()]
        if not pending:
            continue          # every member reached final: done, not jammed
        out.append({"class": "stale-run", "location": d.name,
                    "seen": date.fromtimestamp(now).isoformat(),
                    "evidence": {"key": f"jam:{d.name}:{int(age_d)}",
                                 "ref": f"{d} ({len(pending)} member(s) never "
                                        f"final, idle {int(age_d)} d)",
                                 "detail": ", ".join(sorted(pending)[:8])}})
    return out


# -- (e) reachability / dead-code ratchet output ----------------------------------------

def reachability_observations(row: dict, *, commit: str = "") -> list[dict]:
    """Dead-code observations from one ``commit_metrics.reachability`` row.

    Only the ratchet's NEWLY unmounted names become observations -- the
    baseline file holds the names a person has already seen, and the loop's
    job is the ones nobody has. A row that says NOT MEASURED (its
    ``error`` key) raises: an unreadable scan would otherwise read as "the
    tree is clean", the fail-open this repository keeps paying for. The
    evidence key carries the commit, so a rescan of the same tree is a dup,
    and a name STILL unmounted after a fix wave is a genuine second
    sighting -- which is what earns it a proposal.
    """
    if row.get("error"):
        raise weakness.WeaknessError(
            f"the reachability scan did not measure this tree: {row['error']}")
    tree = str(commit or row.get("commit") or "uncommitted")
    out: list[dict] = []
    for name in row.get("newly_unreachable") or []:
        out.append({"class": "dead-code", "location": str(name),
                    "evidence": {"key": f"ratchet:{tree}:{name}",
                                 "ref": f"reachability scan at {tree}",
                                 "detail": "unmounted in the product"}})
    return out


def scan_reachability(tree_root: Path | None = None) -> dict:
    """The ratchet's numbers for a tree, through commit_metrics itself."""
    from .. import commit_metrics
    root = Path(tree_root) if tree_root else wave.root()
    commit = commit_metrics.git_commit(root)
    row = commit_metrics.reachability(root)
    row["commit"] = commit
    return row


# -- the sweep ------------------------------------------------------------------------

def scan_all(*, root: Path | None = None, tree_root: Path | None = None,
             ci_dir: Path | None = None, now: float | None = None,
             reach_row: dict | None = None) -> dict:
    """Run every source over the records that exist and fold them in.

    ``root`` is the waves root (reviews/, run dirs, the CI inbox under
    ``weakness/ci/``); ``tree_root`` the checkout to reachability-scan
    (default: skip -- scanning is expensive and only meaningful on a real
    DELFIN checkout, so ``--tree`` turns it on); ``reach_row`` injects a
    scan row (for tests; the same shape ``commit_metrics.reachability``
    returns). Returns the ledger fold counts plus every named gap: a sweep
    that found nothing AND judged nothing says so in ``gaps``.
    """
    root = Path(root) if root else wave.root()
    obs: list[dict] = []
    gaps: list[dict] = []
    ci_reports, ci_bad = read_ci_reports(ci_dir or (root / "weakness" / "ci"))
    gaps.extend({"source": "ci-report", "why": f"unreadable {n}"} for n in ci_bad)
    obs.extend(gaps_sink(flaky_observations(ci_reports), gaps, "ci"))
    recs, rec_bad = review_records(root)
    gaps.extend({"source": "review", "why": f"unreadable {n}"} for n in rec_bad)
    for rec in recs:
        obs.extend(escape_observations(rec))
    for entry in landcheck_entries(root):
        found, gap = landcheck_observations(entry)
        obs.extend(found)
        if gap:
            gaps.append({"source": "landcheck", "why": gap})
    obs.extend(jam_observations(now=now, root=root))
    row = reach_row if reach_row is not None else (
        scan_reachability(tree_root) if tree_root else None)
    if row is not None:
        obs.extend(reachability_observations(row))
    counts = weakness.record(obs, now=now)
    # Draft a wave for every row the fold pushed over the threshold -- the
    # loop's own half. propose() writes a PROPOSALS file and moves the row
    # to "proposed"; it never starts anything (wave.start stays the only
    # start path, and a refused row is refused by propose itself).
    proposed = []
    for r in weakness.read_ledger():
        if weakness.should_propose(r):
            try:
                proposed.append(weakness.propose(r["id"], now=now)["file"])
            except weakness.WeaknessError as exc:
                gaps.append({"source": "propose", "why": str(exc)})
        elif (r.get("status") == "refused"
              and int(r.get("count") or 0) >= weakness.PROPOSE_AFTER):
            # A refused weakness that KEEPS coming back: the loop does not
            # re-propose it (that is a person's decision), but silence about
            # a recurring refusal is how a refusal turns into an incident.
            gaps.append({"source": "propose",
                         "why": f"weakness {r['id']} ({r['class']} "
                                f"{r['location']}) was refused but has been "
                                f"seen {r['count']} times -- a person may "
                                "revisit the refusal"})
    return {"recorded": counts, "observations": len(obs),
            "proposed": proposed, "gaps": gaps}


def gaps_sink(pair: tuple[list[dict], list[dict]], gaps: list, source: str) -> list[dict]:
    """Append a source's ``(observations, gaps)`` to ``gaps``; return observations."""
    found, missing = pair
    gaps.extend({"source": source, **m} if isinstance(m, dict)
                else {"source": source, "why": str(m)} for m in missing)
    return found
