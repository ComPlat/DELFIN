"""The swarm's own weaknesses, kept in a ledger, each with a wave drafted for it.

Today an operator finds weaknesses by hand (flaky CI tests, final-tier review
findings, stale runs, land-check bugs, orphaned code), remembers which ones
recurred, and writes a wave brief for each. This module keeps the list
instead: the swarm records what its own instruments show, counts how often
each was seen, and -- once a weakness has proven itself real -- drafts a wave
spec for it into a PROPOSALS directory. **Nothing here ever starts a wave**:
starting stays the operator's queue, a person approves, and a refused
weakness is never re-proposed without a person.

The ledger
----------
One JSONL file at ``<waves_root>/weakness/ledger.jsonl``, one row per
weakness, rewritten atomically as a whole (the list is small; a per-line
append could not answer "what is open NOW" without a compaction pass, and a
status change is a change to a row, not a new sighting).

A row::

    {"id": "a1b2c3d4e5", "class": "flaky-test", "location": "tests/x.py::t",
     "security": false, "count": 2, "first_seen": "2026-12-01",
     "last_seen": "2026-12-15", "status": "open",
     "evidence": [{"key": "ci-run:r7:tests/x.py::t", "ref": "...", "detail": ""}]}

``id`` is a hash of class + location, so the same weakness found twice by two
different scans lands on the same row. ``evidence`` carries one entry per
SIGHTING, keyed by a stable per-source id: re-scanning the same CI logs twice
must not grow the count, only a genuinely new failure record may. The
statuses move ``open -> proposed -> in-wave -> fixed`` (or ``refused``), and
only through the named verbs, so the ledger can never mark its own work done.

The proposal
------------
``propose`` drafts the wave the operator would have written: one package with
the standard brief (evidence, and the acceptance lines -- red on main, a
mutation proof, a real caller), composed through ``compose.compose`` on the
operator's roster when one is configured. The drafted spec and the package
list are written under ``<waves_root>/weakness/PROPOSALS/`` and the row goes
to ``proposed``. ``delfin-agent swarm wave start`` remains the only start.

Measurement (for the paper, not for a grade)
--------------------------------------------
``daily_report`` answers, per day: found (first_seen that day), proposed,
fixed, and the median first-seen-to-fixed span over the rows fixed in the
window. ``landed_pr_findings`` answers final-tier findings per PR over time.
Both state their population -- the ledger and the reviews directory -- and a
population that is empty is reported as EMPTY, never as a zero rate.

This module starts nothing and judges nobody: it is the notebook, the draft
folder, and the tally sheet, each with the operator's pen on it.
"""
from __future__ import annotations

import hashlib
import json
import statistics
import time
from datetime import date
from pathlib import Path
from typing import Any, Iterable

from . import wave

#: The weakness classes the sources produce. A new source adds its class
#: here; a ledger row names exactly one.
CLASSES = ("flaky-test", "escape-class", "landcheck-infra", "stale-run",
           "dead-code")

#: The lifecycle of a ledger row, in order. ``refused`` is terminal: a
#: refused weakness is not re-proposed by the loop (rule: no self-requeue
#: without a person).
STATUSES = ("open", "proposed", "in-wave", "fixed", "refused")

#: How often a weakness must be seen before a wave is drafted for it. A
#: single sighting is often the universe being noisy; the operator's rule was
#: "only write the wave when it came back".
PROPOSE_AFTER = 2

#: A security-classified weakness skips the wait: one containment escape is
#: the whole signal (the same reasoning as ``rework.priority_for``'s floor).
PROPOSE_AFTER_SECURITY = 1

#: A run whose newest file is older than this is a jam: it is neither done
#: nor moving, and it holds its branch, worktrees and slot in the operator's
#: view. Overridable with ``agent.swarm.run_jam_max_d`` in the settings;
#: read raw (not via ``wave.settings``) because that merge keeps only its
#: own keys, and this key belongs to this module, not to a wave default.
RUN_JAM_MAX_D = 21


class WeaknessError(wave.WaveError):
    """A weakness request cannot be served, with the reason in prose."""


def _now_day(now: float | None = None) -> str:
    """Today as an ISO date string (``now`` seconds since epoch, for tests)."""
    return date.fromtimestamp(now if now is not None else time.time()).isoformat()


def _valid_day(text: Any, what: str) -> str:
    try:
        return date.fromisoformat(str(text)).isoformat()
    except (TypeError, ValueError):
        raise WeaknessError(f"{what} is an ISO date like 2026-12-01 (got {text!r})")


# -- places ----------------------------------------------------------------------

def ledger_path() -> Path:
    """The ledger: ``<waves_root>/weakness/ledger.jsonl``.

    In the waves root, not ``~/.delfin``: the members' cage hides the latter
    (the same reason ``wave.root`` refuses it), and an operator reads this
    beside the reviews directory.
    """
    return wave.root() / "weakness" / "ledger.jsonl"


def proposals_dir() -> Path:
    """Where drafted wave specs wait for the operator's queue."""
    return wave.root() / "weakness" / "PROPOSALS"


# -- the ledger ------------------------------------------------------------------

def row_id(cls: str, location: str) -> str:
    """A weakness's id: a stable hash of class + location.

    Two scans that reach the same weakness through different evidence agree
    on the row because the id is the identity, not a line number in a file.
    """
    return hashlib.sha1(f"{cls}\0{location}".encode()).hexdigest()[:10]


def read_ledger(path: Path | None = None) -> list[dict]:
    """Every ledger row, oldest first; a missing ledger is an empty list.

    A line that cannot be parsed is refused by name -- a half-written row
    must not read as "one weakness fewer". The writer is atomic, so a bad
    line means real damage, and the answer is an error, not silence.
    """
    p = Path(path) if path else ledger_path()
    try:
        text = p.read_text()
    except FileNotFoundError:
        return []
    except OSError as exc:
        raise WeaknessError(f"the ledger at {p} cannot be read: {exc}")
    rows: list[dict] = []
    for n, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except ValueError as exc:
            raise WeaknessError(f"ledger line {n} of {p} is not JSON: {exc}")
        if not isinstance(row, dict) or row.get("id") is None \
                or row.get("class") not in CLASSES:
            raise WeaknessError(f"ledger line {n} of {p} is not a weakness row")
        rows.append(row)
    return rows


def write_ledger(rows: list[dict], path: Path | None = None) -> Path:
    """Rewrite the whole ledger atomically through the one atomic writer.

    The JSONL body is one JSON document per line, so it goes through
    ``state_file.write_bytes_atomic`` (the code base's ONE temp-then-rename;
    ``write_json_atomic`` serialises a single object). A crash leaves the
    previous ledger intact, the same promise every other store makes.
    """
    from ..state_file import write_bytes_atomic
    p = Path(path) if path else ledger_path()
    body = "".join(json.dumps(r, sort_keys=True) + "\n" for r in rows)
    write_bytes_atomic(p, body.encode("utf-8"))
    return p


def record_sighting(obs: dict, rows: list[dict], *, now: float | None = None) -> str:
    """Fold one observation into the in-memory ``rows``; return "new"/"seen"/"dup".

    ``obs`` is ``{"class", "location", "evidence": {"key", ...}}`` plus what
    the source knows (``security``, ``detail``, ``ref``, ``seen``). The
    evidence ``key`` is what makes re-scans idempotent: a row counts the
    DISTINCT evidence it carries, so scanning the same logs again changes
    nothing.
    """
    cls = obs.get("class")
    if cls not in CLASSES:
        raise WeaknessError(f"weakness class {cls!r} is not one of {CLASSES}")
    location = str(obs.get("location") or "").strip()
    if not location:
        raise WeaknessError(f"a {cls} observation needs a location")
    ev = dict(obs.get("evidence") or {})
    key = str(ev.get("key") or "").strip()
    if not key:
        raise WeaknessError(f"a {cls} observation needs an evidence key")
    rid = row_id(cls, location)
    day = _valid_day(obs.get("seen"), "an observation's seen date") if obs.get("seen") \
        else _now_day(now)
    for row in rows:
        if row.get("id") != rid:
            continue
        if any(str(e.get("key")) == key for e in row.get("evidence") or []):
            return "dup"
        row["count"] = int(row.get("count") or 0) + 1
        row["last_seen"] = max(str(row.get("last_seen") or day), day)
        row.setdefault("evidence", []).append(ev)
        if obs.get("security"):
            row["security"] = True
        return "seen"
    rows.append({"id": rid, "class": cls, "location": location,
                 "security": bool(obs.get("security")), "count": 1,
                 "first_seen": day, "last_seen": day, "status": "open",
                 "evidence": [ev]})
    return "new"


def record(observations: Iterable[dict], *, now: float | None = None,
           path: Path | None = None) -> dict:
    """Fold observations into the ledger on disk; ``{"new", "seen", "dup"}``.

    The whole ledger is rewritten once (see the module docstring for why).
    Observations that are individually invalid are NOT dropped: one bad
    observation fails the call, because a source that produced a location-
    less row is broken and a silent skip would hide it forever.
    """
    rows = read_ledger(path)
    counts = {"new": 0, "seen": 0, "dup": 0}
    for obs in observations:
        counts[record_sighting(dict(obs), rows, now=now)] += 1
    write_ledger(rows, path)
    return counts


def get(row_id_: str, *, path: Path | None = None) -> dict:
    """The one row with this id, or a refusal naming it."""
    for row in read_ledger(path):
        if row.get("id") == row_id_:
            return row
    raise WeaknessError(f"no weakness {row_id_!r} in the ledger "
                        "(`delfin-agent swarm weakness list` shows the ids)")


def _set_status(row_id_: str, status: str, *, path: Path | None = None,
                now: float | None = None, **fields: Any) -> dict:
    """Move one row to ``status`` with extra fields; the one status writer."""
    if status not in STATUSES:
        raise WeaknessError(f"{status!r} is not one of {STATUSES}")
    rows = read_ledger(path)
    for row in rows:
        if row.get("id") != row_id_:
            continue
        row["status"] = status
        row.update({k: v for k, v in fields.items() if v is not None})
        if status == "proposed":
            row["proposed_at"] = row.get("proposed_at") or _now_day(now)
        if status == "fixed":
            row["fixed_at"] = row.get("fixed_at") or _now_day(now)
        write_ledger(rows, path)
        return row
    raise WeaknessError(f"no weakness {row_id_!r} in the ledger")


def open_count(path: Path | None = None) -> int:
    """How many weaknesses are ``open``: the number ``wave status`` shows.

    A missing ledger answers 0 -- nothing has been found yet is a real
    answer; an unreadable one RAISES (``wave.status`` shows ``None`` then,
    which is "not measured", never a clean 0).
    """
    return sum(1 for r in read_ledger(path) if r.get("status") == "open")


def open_count_for_status(path: Path | None = None) -> int | None:
    """``open_count`` for ``wave.status``: None (not 0) when it cannot read.

    The count is shown where the operator already looks; an unreadable
    ledger answers None so the line says "not measured" instead of a clean
    zero (the fail-open shape this repository keeps paying for).
    """
    try:
        return open_count(path)
    except (wave.WaveError, OSError):
        return None


# -- proposals --------------------------------------------------------------------

#: The acceptance lines every drafted package carries. These are the same
#: three rules the operator writes into every hand-made brief; naming them
#: here is what keeps a drafted brief no weaker than a hand-written one.
ACCEPTANCE = (
    "RED ON MAIN: every new test is red on the base for the reason it names,\n"
    "shown in a `git archive <base>` copy, with a control that passes on both.\n"
    "MUTATION PROOF: at least 3 mutants on the changed lines, all killed by\n"
    "the new tests; a survivor needs a new test, not an excuse.\n"
    "REAL CALLER: every new function, flag or value has a caller on the\n"
    "product path in this same change, named in scratch/PR.md.")


def should_propose(row: dict) -> bool:
    """Is this weakness proven enough to draft a wave for?

    ``count >= PROPOSE_AFTER``, or any count for a security-classified row.
    A row that already left ``open`` is not proposed from: its status is the
    ledger's answer, not the count (a refused row especially -- no
    self-requeue without a person).
    """
    if row.get("status") != "open":
        return False
    need = PROPOSE_AFTER_SECURITY if row.get("security") else PROPOSE_AFTER
    return int(row.get("count") or 0) >= need


def brief_for(row: dict) -> str:
    """The package brief: what the weakness is, its evidence, the acceptance.

    The evidence lines are the links back to the records -- the CI log, the
    review record, the run directory -- so the member can read the primary
    source instead of this summary.
    """
    from .compose import ARM_NOTE, DELIVERY_RULES
    ev = "\n".join(f"  - {e.get('ref') or e.get('key')}"
                   for e in (row.get("evidence") or [])[:12])
    head = (
        f"WEAKNESS {row['id']} [{row['class']}]: {row['location']}\n"
        f"Seen {row.get('count')} time(s), first {row.get('first_seen')}, "
        f"last {row.get('last_seen')}"
        + (", CLASSIFIED SECURITY -- containment" if row.get("security") else "")
        + f".\nEvidence:\n{ev or '  (none recorded)'}\n\n"
        "Find the cause in the evidence above, fix it at the layer that runs, "
        "and land the smallest change that keeps it from coming back.\n\n")
    return head + ACCEPTANCE + "\n\n" + DELIVERY_RULES + "\n" + ARM_NOTE


def propose(row_id_: str, *, base: str = "origin/main", roster: dict | None = None,
            now: float | None = None, path: Path | None = None) -> dict:
    """Draft the wave for one weakness into PROPOSALS; the row goes proposed.

    Composes the task list through ``compose.compose`` on the operator's
    roster when one is set -- but WRITES ONLY. ``wave.start`` is never
    called from this module by any path; starting stays with the operator's
    queue. Without a roster the package and its brief are still written (the
    draft is the deliverable) and the answer says the roster is missing, so
    the operator composes when the roster is known.

    Refused for a row that is refused, fixed, or not yet proven: the first
    because re-proposing a refusal is a person's decision, the second because
    a fixed weakness needs a NEW weakness row (new evidence, new location if
    it came back), and the third because the count has not earned a wave.
    """
    rows = read_ledger(path)
    row = next((r for r in rows if r.get("id") == row_id_), None)
    if row is None:
        raise WeaknessError(f"no weakness {row_id_!r} in the ledger")
    if row.get("status") == "refused":
        raise WeaknessError(
            f"weakness {row_id_} was refused"
            + (f" ({row['reason']})" if row.get("reason") else "")
            + " -- re-proposing a refusal is a person's decision, not the "
              "loop's")
    if row.get("status") == "fixed":
        raise WeaknessError(f"weakness {row_id_} is fixed; a returning symptom "
                            "deserves a fresh row with new evidence")
    if not should_propose(row):
        raise WeaknessError(
            f"weakness {row_id_} was seen {row.get('count')} time(s); a wave "
            f"is drafted at {PROPOSE_AFTER} "
            f"({PROPOSE_AFTER_SECURITY} when classified security)")
    d = proposals_dir()
    d.mkdir(parents=True, exist_ok=True)
    pkg_id = f"weak-{row['id']}"
    title = f"{row['class']}: {row['location']}"
    packages = [{"id": pkg_id, "title": title[:120], "body": brief_for(row)}]
    run = f"weak-{row['id']}"
    out: dict[str, Any] = {"weakness": row["id"], "run": run, "base": base,
                           "packages": packages}
    try:
        from . import rework
        role = rework.roster_or_refuse(roster)
        from . import compose as compose_mod
        out["tasks"] = compose_mod.compose(
            run, packages, arms=role["arms"], integrator=role["integrator"],
            lander=role["lander"], reviewer=role["reviewer"],
            fixer=role["fixer"], base=base)
        out["priority"] = 12 if not row.get("security") else 14
        out["yield_floor_shadow"] = role.get("yield_floor_shadow", [])
    except (wave.WaveError, ValueError) as exc:
        # rework.RecordError subclasses WaveError: an unset or unusable
        # roster is answered by the draft standing without tasks, with the
        # refusal text beside it -- the operator composes when the roster is
        # known, and the weakness is still proposed and counted.
        out["needs_operator"] = str(exc)
    target = d / f"{row['id']}.json"
    from ..state_file import write_json_atomic
    write_json_atomic(target, out, ensure_ascii=True, indent=1, sort_keys=True,
                      newline=True)
    moved = _set_status(row["id"], "proposed", path=path, now=now,
                        proposal=str(target))
    return {"proposed": row["id"], "file": str(target),
            "composed": "tasks" in out,
            **({"needs_operator": out["needs_operator"]} if "needs_operator" in out
               else {}),
            "row": moved}


def refuse(row_id_: str, reason: str, *, path: Path | None = None) -> dict:
    """Refuse a weakness with the person's reason -- terminal by design."""
    reason = str(reason or "").strip()
    if not reason:
        raise WeaknessError("refusing a weakness needs the reason: it is the "
                            "row a later reader (or this loop) will ask about")
    row = get(row_id_, path=path)
    if row.get("status") == "refused":
        raise WeaknessError(f"weakness {row_id_} is already refused")
    return _set_status(row_id_, "refused", path=path, reason=reason)


def adopt(row_id_: str, run: str, *, path: Path | None = None,
          now: float | None = None) -> dict:
    """Record that the operator put this weakness into wave ``run``.

    Bookkeeping only: this does not start anything. The run name is checked
    against the same rule ``wave.run_dir`` uses, so the row cannot name a run
    that could never exist.
    """
    wave.run_dir(run)  # the run-name rule, applied before the row is touched
    row = get(row_id_, path=path)
    if row.get("status") not in ("open", "proposed"):
        raise WeaknessError(f"weakness {row_id_} is {row.get('status')}; only "
                            "an open or proposed weakness can enter a wave")
    return _set_status(row_id_, "in-wave", path=path, now=now, wave_run=run)


def mark_fixed(row_id_: str, note: str, *, path: Path | None = None,
               now: float | None = None) -> dict:
    """Mark a weakness fixed, with where the fix landed -- a person's verb.

    Only a row that was proposed or adopted can be fixed: a weakness nobody
    worked on has no fix to record, and marking it so would move the loop's
    headline number without anything having happened.
    """
    row = get(row_id_, path=path)
    if row.get("status") not in ("proposed", "in-wave"):
        raise WeaknessError(f"weakness {row_id_} is {row.get('status')}; a "
                            "weakness is marked fixed after its proposed wave "
                            "landed, not before")
    note = str(note or "").strip()
    if not note:
        raise WeaknessError("marking a weakness fixed needs the reference "
                            "(PR or commit) that fixed it")
    return _set_status(row_id_, "fixed", path=path, now=now, fixed_by=note)


# -- the daily measurement ----------------------------------------------------------

def daily_report(rows: list[dict] | None = None, *, days: int = 30,
                 now: float | None = None, path: Path | None = None) -> dict:
    """Per day: found, proposed, fixed, median first-seen-to-fixed (days).

    The population is the ledger as it stands, which under-counts one thing
    and says so: a row first seen long ago but only written down yesterday
    reports its finding on its stated first-seen day, so the oldest day in
    the report can fill up on the day the ledger was started -- the first
    report after adoption is a backfill, not a spike. The median spans are
    over the rows FIXED in the window (rows fixed in earlier windows are
    outside ``days`` and not re-tallied). ``days`` bounds the trailing
    window; a non-positive ``days`` means the whole ledger.
    """
    rows = read_ledger(path) if rows is None else rows
    days = int(days)
    today = date.fromtimestamp(now if now is not None else time.time())
    window: list[date] = []
    out: list[dict] = []
    per_day: dict[str, dict] = {}
    for row in rows:
        for field, key in (("first_seen", "found"), ("proposed_at", "proposed"),
                           ("fixed_at", "fixed")):
            stamp = str(row.get(field) or "")
            if not stamp:
                continue
            try:
                d = date.fromisoformat(stamp)
            except ValueError:
                continue
            if days > 0 and (today - d).days >= days:
                continue
            rec = per_day.setdefault(d.isoformat(),
                                     {"day": d.isoformat(), "found": 0,
                                      "proposed": 0, "fixed": 0, "_spans": []})
            rec[key] += 1
            if key == "fixed":
                try:
                    rec["_spans"].append(
                        (d - date.fromisoformat(str(row["first_seen"]))).days)
                except (KeyError, ValueError):
                    pass
    for day in sorted(per_day):
        rec = per_day[day]
        spans = rec.pop("_spans")
        if spans:
            rec["median_first_to_fixed_d"] = float(statistics.median(spans))
            window.extend(spans)
        else:
            rec["median_first_to_fixed_d"] = None
        out.append(rec)
    return {"population": f"the weakness ledger ({len(rows)} rows)",
            "window_days": days, "days": out,
            "totals": {"found": sum(r["found"] for r in out),
                       "proposed": sum(r["proposed"] for r in out),
                       "fixed": sum(r["fixed"] for r in out),
                       "median_first_to_fixed_d":
                           float(statistics.median(window)) if window else None}}


def landed_pr_findings(root: Path | None = None) -> list[dict]:
    """Final-tier review findings per PR, one row per review record.

    Reads the harness's own review records (``<waves_root>/reviews/``,
    written by ``swarm wave review-record`` -- the operator's verdicts, never
    a member's copy), so the series "findings per landed PR over time" comes
    from the instrument that grades the swarm, not from the swarm's word.
    A record whose JSON is unreadable is listed with ``"unreadable"`` rather
    than skipped: a missing point in a series has to be visible.
    """
    d = (Path(root) if root else wave.root()) / "reviews"
    try:
        files = sorted(d.glob("*.json"))
    except OSError as exc:
        raise WeaknessError(f"the reviews directory {d} cannot be read: {exc}")
    out: list[dict] = []
    for p in files:
        if p.name.startswith("."):
            continue
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            out.append({"pr": p.stem, "unreadable": str(p)})
            continue
        if not isinstance(rec, dict):
            out.append({"pr": p.stem, "unreadable": str(p)})
            continue
        findings = rec.get("findings") or []
        from . import rework
        out.append({"pr": rec.get("pr", p.stem),
                    "verdicts": list(rec.get("verdicts") or []),
                    "n_findings": len(findings) if isinstance(findings, list)
                    else None,
                    # The same classifier the rest of the loop uses, so a
                    # security finding is counted the same here and in the
                    # ledger: the flag when the record wrote one, the file's
                    # name when it did not.
                    "security": any(rework.security_finding(f)
                                    for f in findings if isinstance(f, dict))})
    return out


def run_age_limit_d() -> float:
    """The jam limit: ``agent.swarm.run_jam_max_d`` over the shipped default."""
    try:
        from delfin.user_settings import load_settings
        own = ((load_settings() or {}).get("agent") or {}).get("swarm") or {}
        value = own.get("run_jam_max_d", RUN_JAM_MAX_D)
        age = float(value)
    except Exception:
        return float(RUN_JAM_MAX_D)
    return age if age > 0 else float(RUN_JAM_MAX_D)
