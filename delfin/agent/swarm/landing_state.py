"""A wave's landing state, read from the wave's own files.

Measured 2026-12-14: 20 finished waves sat up to 30 hours with a refused
land-test (``<tid>.landtest_failed`` / ``landtest_result.json`` with
``ok=false``) and no live member. ``wave status`` and ``wave runs`` showed
them like any other finished wave, and the tick walked past them; the
operator found the jam by reading 20 result files by hand.

This module is the ONE reader of that state. It does not re-parse the
harness's result file (:func:`delfin.agent.swarm.landcheck.read_record` is
the only parser) and it does not re-derive the verdict
(:func:`delfin.agent.swarm.landcheck.blocking_findings` is the only
classifier); it names the classes a refusal falls into, how old it is, and
whether anyone is working on it. Reads only; raises nothing past the
per-run ``errors`` list.
"""

from __future__ import annotations

import hashlib
import json
import re
import time
from pathlib import Path

from . import landcheck, wave

#: One refusal class per finding line, first matching rule wins. The labels
#: are the operator's vocabulary: they name what has to be fixed, not the
#: internal check that produced the line. Rules are matched against the
#: finding's own text because that text is the stage's stable, tested output
#: (``blocking_findings``); matching an internal key would break silently
#: the first time the gate added a check that reported only in prose.
#: ``other`` catches everything else and is never dropped: an unnamed
#: refusal is a refusal.
_CLASSES: tuple[tuple[str, str], ...] = (
    ("base-unresolved", r"the base is not usable"),
    ("stale-base", r"^stale base:"),
    ("base-run-timeout", r"timed? ?out|timeout"),
    ("truncated", r"ran out of budget|skipped a step"),
    ("no-verdict", r"gave no verdict"),
    ("measured-nothing", r"measured nothing"),
    ("merge-conflict", r"merge conflict|could not be merged with current main"),
    ("fails-on-merged-main", r"^fails only once merged with current main"),
    ("not-red-on-base", r"^not red on the base"),
    ("surviving-mutant", r"mutant survived"),
    ("pins-lines", r"^pins lines"),
    ("test-config", r"ships test-run configuration"),
    ("shipped-evidence", r"ships its own evidence"),
    ("untouched-change", r"calls into none of the changed product modules"),
    ("unsupported-claim", r"claims .* --|claims a UI behaviour"),
    ("text-only-decision", r"decides by text alone"),
    ("possible-duplicate", r"^possible duplicate"),
    ("prior-art-error", r"prior-art search could not run"),
    ("removed-invariant", r"removes a repo-wide invariant suite"),
    ("review-classes-not-measured", r"review-class checks did NOT run"),
)

_COMPILED = tuple((name, re.compile(pat, re.IGNORECASE)) for name, pat in _CLASSES)

#: The refusal states a member row can carry. A membership test, not a text
#: prefix on the state name: the state strings are this module's own vocabulary,
#: not an allow/deny decision matched against command text.
REFUSED_STATES = ("refused", "refused-stale-head")


def classify_findings(findings) -> list[str]:
    """The refusal classes of a result's finding lines, in first-seen order.

    One class per line, then de-duplicated: five "not red on the base" lines
    are one class, not five. A line no rule names still yields ``other`` --
    the reader never answers "no class" for a refusal it did see.
    """
    out: list[str] = []
    for line in findings or []:
        name = "other"
        for cand, rx in _COMPILED:
            if rx.search(str(line)):
                name = cand
                break
        if name not in out:
            out.append(name)
    return out


def _findings_of(record: dict) -> list[str]:
    """The blocking findings of a harness record.

    The record carries them (``write_record`` persists ``blocking_findings``'s
    output). An older or hand-trimmed record that does not is re-classified
    by the gate's own function rather than by a second, weaker copy here.
    """
    got = record.get("findings")
    if isinstance(got, list) and got:
        return [str(x) for x in got]
    return [str(x) for x in landcheck.blocking_findings(record) or []]


def _age_min(path: Path | None, now: float) -> float | None:
    if path is None:
        return None
    try:
        return max(0.0, round((now - path.stat().st_mtime) / 60, 1))
    except OSError:
        return None


def _member_order(run: str, report: dict | None) -> list[str]:
    """The run's task ids, in the order ``wave.status`` reports them."""
    if report:
        return [str(m.get("id")) for m in report.get("members") or []]
    import json
    d = wave.run_dir(run)
    try:
        tasks = json.loads((d / "tasks.json").read_text())
    except (OSError, ValueError):
        tasks = []
    ids = [str(t.get("id")) for t in tasks if isinstance(t, dict) and t.get("id")]
    if ids:
        return ids
    return [str(t) for t in (wave.load_state(run).get("agents") or {})]


def landing_state(run: str, *, now: float | None = None,
                  report: dict | None = None) -> dict:
    """One row per task of ``run``: its landing state, classes and age.

    States: ``final`` (the stage marked it done), ``measuring`` (a land-test
    duty is in flight), ``refused`` (the harness's own record for the
    branch's CURRENT head carries blocking findings), ``refused-stale-head``
    (findings, but the branch has moved since they were measured -- the
    stage's job to re-measure, shown but not alerted on), ``unmeasured``
    (no record at all), or the member row's own ``running`` / ``waiting`` /
    hold states when none of the above apply.

    ``report`` is an optional ``wave.status(run)`` dict, so a caller that
    already built the status does not pay for it twice.
    """
    now = time.time() if now is None else now
    d = wave.run_dir(run)
    state = wave.load_state(run)
    if report is None:
        by_id = {}
    else:
        by_id = {str(m.get("id")): m for m in report.get("members") or []}
    rows = []
    for tid in _member_order(run, report):
        a = state.get("agents", {}).get(tid) or {}
        rec_path = landcheck.record_path(run, tid)
        record = landcheck.read_record(run, tid) or None
        findings = _findings_of(record) if record else []
        classes = classify_findings(findings)
        head = str((record or {}).get("head") or "")
        alive = bool(a) and wave.member_alive(a)
        # The head the branch stands at is the only authority on whether a
        # refusal is about the work as it stands. Unknown (no worktree, git
        # refusal) is treated as a match: silence about a refusal we could
        # not confirm is the failure mode this module exists to end.
        wt = str(a.get("worktree") or "")
        cur = _head_of(wt)
        head_matches = bool(not cur or not head or cur == head)
        if record is None:
            landing = "unmeasured"
        elif (d / f"{tid}.landtest_running").exists() and _pid_alive(d / f"{tid}.landtest_running"):
            landing = "measuring"
        elif (d / f"{tid}.final").exists():
            landing = "final"
        elif findings and head_matches:
            landing = "refused"
        elif findings:
            landing = "refused-stale-head"
        else:
            landing = "measured-clean"
        row = {
            "id": tid,
            "state": landing,
            "classes": classes if landing in REFUSED_STATES else [],
            "n_findings": len(findings) if landing in REFUSED_STATES else 0,
            "head": head[:12],
            "result_file": str(rec_path) if rec_path is not None else "",
            "age_min": _age_min(rec_path, now),
            "alive": alive,
        }
        if landing in REFUSED_STATES:
            row["findings"] = findings[:12]
            row["decision"] = ("a person decides: rework the findings, waive them "
                               "with a reason line in scratch/PR.md, or close the branch")
        member = by_id.get(tid)
        if member:
            row["member_state"] = member.get("state")
            row["marks"] = member.get("marks")
        rows.append(row)
    # The summary answers the operator's question -- does this wave carry a
    # refused landing, of which classes, and how old is the result file? --
    # so it counts BOTH refused states: a stale-head refusal is still a
    # refusal, only one the stage owes a re-measure on (``state`` per member
    # says which). Alerting does not read this count; ``refused_landings``
    # filters members on ``state == "refused"`` itself.
    refused = [r for r in rows if r["state"] in REFUSED_STATES]
    ages = [r["age_min"] for r in refused if r["age_min"] is not None]
    classes: list[str] = []
    for r in refused:
        for c in r["classes"]:
            if c not in classes:
                classes.append(c)
    return {
        "run": run,
        "members": rows,
        "refused": len(refused),
        "classes": classes,
        "oldest_refusal_age_min": max(ages) if ages else None,
    }


def _head_of(worktree: str) -> str:
    """The commit a member's worktree stands at, or "" when unknowable."""
    if not worktree:
        return ""
    try:
        from delfin.agent import safe_git
        from .worktree_config import git_env
        return safe_git.check_output(["rev-parse", "HEAD"], worktree,
                                     env=git_env(worktree)).strip()
    except Exception:
        return ""


def _pid_alive(marker: Path) -> bool:
    try:
        return wave.alive(int(marker.read_text().strip()))
    except (OSError, ValueError):
        return False


def refused_landings(now: float | None = None,
                     runs=None) -> list[dict]:
    """Every member of every wave whose landing is REFUSED for its current
    head and that nobody is working on (no live session, no final mark).

    One row per member, ready for the tick's attention path; each row carries
    the dedup key the tick uses (``key``) so the wave-and-head rule lives in
    exactly one place.
    """
    now = time.time() if now is None else now
    out: list[dict] = []
    for run in (runs if runs is not None else wave.runs()):
        try:
            land = landing_state(run, now=now)
        except Exception as exc:      # a run the reader cannot read is said,
            msg = f"{type(exc).__name__}: {exc}"   # never silently dropped,
            out.append({"run": run, "error": msg,  # never fatal to the tick
                        "key": f"{run}/reader-error:"
                               f"{hashlib.sha256(msg.encode()).hexdigest()[:12]}"})
            continue
        for r in land["members"]:
            if r["state"] != "refused" or r["alive"]:
                continue
            digest = hashlib.sha256(
                "\n".join(r.get("findings") or []).encode("utf-8",
                                                          "replace")).hexdigest()[:12]
            out.append({**r, "run": run,
                        "key": f"{run}/{r['id']}@{r['head'] or 'nohead'}:{digest}"})
    return out


def raise_refusals(found: list[dict], seen: dict, emit) -> int:
    """Send each newly found refusal through the attention path once.

    Same contract as ``guard.raise_stalls``: ``seen`` is the tick's persistent
    ``landings`` map; a key is remembered while the refusal stands and
    forgotten the moment it does not, so a refusal that recurs -- because new
    commits moved the head, or because the findings changed on the same head
    -- raises again instead of being deduplicated forever. Returns how many
    were sent this pass.

    FAIL CLOSED: a run the reader could not read raises too. Skipping it
    would be the silent-failure default this package exists to remove; a
    wave we cannot read is, from the operator's chair, indistinguishable
    from a wave that jammed.
    """
    raised = 0
    for r in found:
        key = r["key"]
        if key in seen:
            continue
        seen[key] = r.get("age_min")
        raised += 1
        if r.get("error"):
            emit("run_failed",
                 f"Swarm {r['run']}: landing state unreadable",
                 json.dumps({"error": r["error"],
                             "who_decides": "a person",
                             "what_is_needed": ("the wave's landing files could "
                                                "not be read; inspect the run "
                                                "directory")}))
            continue
        age = r.get("age_min")
        age_s = f"{int(age)}m" if age is not None else "unknown age"
        emit("run_failed",
             f"Swarm {r['run']}/{r['id']}: landing refused ({age_s})",
             json.dumps({
                 "classes": r["classes"],
                 "findings": r.get("findings") or [],
                 "result_file": r["result_file"],
                 "head": r["head"],
                 "age_min": age,
                 "what_is_needed": ("rework the findings (or waive them with a "
                                    "reason line in scratch/PR.md, or close the branch);"
                                    " the tick does not rework anything"),
                 "who_decides": "a person",
             }))
    live = {r["key"] for r in found}
    for key in [k for k in seen if k not in live]:
        seen.pop(key, None)
    return raised
