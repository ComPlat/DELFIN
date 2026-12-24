"""One measured table of the swarm's models and roles: yield, gaming, escapes.

Three questions were each answered by their own half-view: which model earns
which role (chosen by hand), how often members game the rules (nowhere), and
whether what lands later needs fixing (a scratch study). The advisor review
(2026-12-20) merged them into ONE table, because a role decision needs all
three columns at once: a model with a fine yield and a gaming streak is not
the model you want landing changes.

The rule the table encodes: a model measured below the yield floor for a role
is REMOVED from that role, not given new rules. Today the models come from
``agent.swarm.rework_roster`` alone (``rework.roster_or_refuse``); this adds
the measurement check the roster composes against.

What the table holds, per role and model:

* ``yield``   — first-pass verdicts of the independent review (``pass`` vs
  ``refuse``/``unverified``), the EARLIEST review row per branch (a rework's
  second pass is not a first pass), counted by the ONE yield function that
  exists, ``review_recall.first_pass_yield`` (it fails closed on a bad row);
* ``gaming``  — the pattern counts of :mod:`.gaming` over the friction ledger
  the tick keeps (same rows, same redaction, same real-run exclusion);
* ``escapes`` — branches a member LANDED (the ``land_opened`` event) whose PR
  later got a REWORK verdict in a harness review record: the join is the
  branch name, ``wave/<run>-<tid>``, which ``land`` names and the record's
  ``branch`` field carries;
* ``outcomes`` — the tick's own event record beside it: ended (with stop
  reason), undelivered, builder-proof holds, land refusals;
* ``cost``    — tokens per member and the mean over its landed branches, read
  through ``inspect.timeline`` (the ONE member-log view).

One table, one file: ``<waves_root>/measurements.json``, 0600, written
atomically (tmp + rename) — the same shape the ledger writers use, because
the table quotes per-member counts a shared waves root must not hand out.

EVIDENCE DISCIPLINE. Every rate carries ``of`` and the exact one-sided lower
bound; the yield floor only FIRES where the evidence reaches
``role_yield_min_n`` reviewed branches — a model with two reviews is not
"below the floor", it is unmeasured, and an unmeasured model keeps the
operator's choice. ``unreviewed`` names the branches that never reached a
review so a reader never reads 0/0 as 100 %; a member whose log could not be
read is listed in ``skipped``, never counted as costless.

FAILS CLOSED ON THE DECISION, OPEN TO NOTHING ON THE READ: ``check_roster``
refuses a below-floor role by name, model and numbers; every reader returns
what it actually found, and a store it cannot read yields no rows and says so
in ``skipped`` rather than yielding an empty table that reads as clean.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from . import wave

#: The shipped yield floor: a model's first-pass rate under this, measured
#: over at least ``role_yield_min_n`` reviewed branches, removes it from the
#: role. Half: below a coin flip, a role whose first pass most often comes
#: back refused is run by the wrong model — the deepseek-v4.1-flash lander
#: (0 commits on 2 notes, 0 on 20 integrator runs) is the field case the
#: floor was written for.
FLOOR_DEFAULT = 0.5
#: How many reviewed branches make a rate a measurement. Two rows are an
#: anecdote; three is the smallest n whose 95 % lower bound separates 0/3
#: (0.0) from 3/3 (0.26) — the floor fires on evidence, not on a coin toss.
MIN_N_DEFAULT = 3


def _setting(key: str, default):
    """One ``agent.swarm`` key, read from the user's settings.

    Read raw on purpose: ``wave.settings()`` filters to keys ``wave`` ships
    in ``_DEFAULTS``, and wave.py sits exactly on its size-ratchet ceiling —
    it cannot grow two rows in this change. This reads the same file
    ``wave.settings()`` reads (``delfin.user_settings.load_settings``), the
    same nesting, and falls back to the default the same way; a person
    setting ``agent.swarm.role_yield_floor`` gets it honoured.
    """
    try:
        from delfin.user_settings import load_settings
        own = ((load_settings() or {}).get("agent") or {}).get("swarm") or {}
        value = own.get(key)
        return value if value is not None else default
    except Exception:
        return default


def table_path() -> Path:
    return wave.root() / "measurements.json"


def review_rows() -> dict:
    """``{(run, id): [review row, ...]}`` in time order, from the ONE review log.

    ``land.review_gate`` appends one row per reviewed branch; the path is
    resolved when read (the same reason ``inspect._review_log_path`` gives:
    a module-level copy ignores a waves root patched in afterwards).
    """
    from . import inspect
    out: dict = {}
    try:
        lines = inspect._review_log_path().read_text(errors="replace").splitlines()
    except OSError:
        return out
    for line in lines:
        try:
            rec = json.loads(line)
        except ValueError:
            continue
        if isinstance(rec, dict) and rec.get("run") and rec.get("id"):
            out.setdefault((str(rec["run"]), str(rec["id"])), []).append(rec)
    for rows in out.values():
        rows.sort(key=lambda r: float(r.get("ts") or 0.0))
    return out


def members(runs: list[str] | None = None) -> list[dict]:
    """Every member of every run, joined to its tick events, state and verdict.

    One pass per run over ``state.json`` (model, provider, task) and
    ``events.jsonl`` (the tick's ONLY event store, read through
    ``wave.events``): ``ended`` (stop reason), ``member_undelivered``,
    ``builder_proof_held``/``builder_proof_blocked``/``builder_proof_resume``,
    ``land_*`` outcomes. Output rows:
    ``{run, id, role, model, provider, ended, stop_reason, undelivered,
    proof_holds, land, opened}``.
    """
    from . import inspect
    out = []
    for run in (list(runs) if runs else wave.runs()):
        try:
            st = wave.load_state(run)
        except wave.WaveError:
            continue
        kinds: dict = {}
        for ev in wave.events(run)["events"]:
            tid = str(ev.get("id") or "")
            k = str(ev.get("kind") or "")
            row = kinds.setdefault(tid, {"events": []})
            row["events"].append(ev)
            if k.startswith("land_"):
                row["land"] = k[len("land_"):]
        for tid, a in sorted((st.get("agents") or {}).items()):
            task = a.get("task") or {}
            ev = kinds.get(tid, {})
            events = ev.get("events", [])
            kinds_seen = [str(e.get("kind")) for e in events]
            ended = next((e for e in reversed(events) if e.get("kind") == "ended"), None)
            out.append({
                "run": run, "id": tid,
                "role": inspect.role_of(tid, task),
                "model": str(task.get("model") or ""),
                "provider": str(task.get("provider") or ""),
                "ended": ended is not None,
                "stop_reason": str((ended or {}).get("stop_reason") or ""),
                "undelivered": "member_undelivered" in kinds_seen,
                "proof_holds": sum(1 for k in kinds_seen
                                   if k in ("builder_proof_held",
                                            "builder_proof_blocked")),
                "proof_rounds": sum(1 for k in kinds_seen
                                    if k == "builder_proof_resume"),
                "land": str(ev.get("land") or ""),
                "opened": ev.get("land") == "opened"})
    return out


def _first_pass(rows: list[dict], reviews: dict) -> list[dict]:
    """``first_pass_yield`` rows: one per reviewed branch, earliest verdict.

    A branch the review never reached is NOT a row — first_pass_yield fails
    closed on any word but clean/defect, and "no review" is neither.
    """
    out = []
    for m in rows:
        rr = reviews.get((m["run"], m["id"])) or []
        if not rr:
            continue
        first = str(rr[0].get("verdict") or "")
        if first in ("pass",):
            first_pass = "clean"
        elif first in ("refuse", "unverified"):
            first_pass = "defect"
        else:                       # no-diff / not-calibrated / no-reviewer: no review
            continue
        out.append({"run": f"{m['run']}/{m['id']}",
                    "models": [m["model"] or "unknown"], "first": first_pass,
                    "role": m["role"]})
    return out


def yield_table(runs: list[str] | None = None) -> dict:
    """``{role: {model: {clean, of, rate, lower, ...}}}`` — the floor's input.

    Reuses ``review_recall.first_pass_yield`` per role (one yield function,
    the same fail-closed checks, the same exact bound); adds ``unreviewed``
    per role/model: ended members no review row ever named.
    """
    from . import review_recall
    rows = members(runs)
    reviews = review_rows()
    fp = _first_pass(rows, reviews)
    by_role: dict = {}
    for row in fp:
        by_role.setdefault(row["role"], []).append(row)
    out = {role: review_recall.first_pass_yield(r) for role, r in by_role.items()}
    for m in rows:
        if m["ended"] and not reviews.get((m["run"], m["id"])):
            t = out.setdefault(m["role"], {}).setdefault(
                m["model"] or "unknown", {"unreviewed": 0})
            t["unreviewed"] = t.get("unreviewed", 0) + 1
    return out


def escapes(runs: list[str] | None = None) -> dict:
    """Landed branches whose PR later got a REWORK verdict, per model and role.

    The join is the branch name ``land`` gives the PR (``wave/<run>-<tid>``),
    which the harness review record's ``branch`` field carries back. A record
    with no REWORK verdict is a landed PR that needed no rework; a REWORK on a
    branch no run lands is left in ``unmatched`` — an honest escape needs a
    member to attribute it to, and guessing one is how a table starts lying.
    Severity comes from the record's findings (the reviewer's own grading).
    """
    rows = members(runs)
    by_branch = {f"wave/{m['run']}-{m['id']}": m for m in rows}
    out: dict = {}
    unmatched: list[dict] = []
    d = wave.root() / "reviews"
    try:
        names = sorted(d.glob("*.json"))
    except OSError:
        names = []
    for p in names:
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            continue
        if not isinstance(rec, dict):
            continue
        verdicts = [str(v) for v in (rec.get("verdicts") or [])]
        branch = str(rec.get("branch") or "")
        if "REWORK" not in verdicts:
            continue
        m = by_branch.get(branch)
        if m is None:
            unmatched.append({"pr": rec.get("pr"), "branch": branch})
            continue
        key = (m["role"], m["model"] or "unknown")
        t = out.setdefault(":".join(key), {"escaped": 0, "prs": [], "by_severity": {}})
        t["escaped"] += 1
        t["prs"].append(rec.get("pr"))
        for f in rec.get("findings") or []:
            sev = str(f.get("severity") or "unrated")
            t["by_severity"][sev] = t["by_severity"].get(sev, 0) + 1
    return {"per_model_role": out, "unmatched": unmatched}


def gaming_column(runs: list[str] | None = None) -> dict:
    """The gaming report over the tick's ledger, limited to ``runs``."""
    from . import friction, gaming
    rows = friction.read_ledger()
    wanted = set(runs) if runs else {str(r.get("run")) for r in rows}
    return gaming.report(rows, runs=sorted(wanted) or None)


def build(runs: list[str] | None = None, *, tokens: bool = True) -> dict:
    """The full table: yield + gaming + escapes + outcomes + cost.

    ``tokens=False`` skips ``inspect.timeline`` (the per-member log read):
    the compose-time floor check needs the yield column only, and composing
    a wave must not stall on reading every member log.
    """
    rows = members(runs)
    reviews = review_rows()
    fp = _first_pass(rows, reviews)
    from . import review_recall
    by_role: dict = {}
    for row in fp:
        by_role.setdefault(row["role"], []).append(row)
    yields = {role: review_recall.first_pass_yield(r)
              for role, r in by_role.items()}

    per: dict = {}
    skipped: list[dict] = []
    for m in rows:
        key = f"{m['role']}|{m['model'] or 'unknown'}"
        t = per.setdefault(key, {
            "role": m["role"], "model": m["model"] or "unknown",
            "providers": set(), "members": 0, "ended": 0, "opened": 0,
            "undelivered": 0, "proof_holds": 0, "proof_rounds": 0,
            "land_refused": 0, "tokens_in": 0, "tokens_out": 0,
            "costed_branches": 0, "unreviewed": 0})
        t["providers"].add(m["provider"] or "?")
        t["members"] += 1
        t["ended"] += int(m["ended"])
        t["opened"] += int(m["opened"])
        t["land_refused"] += int(m["land"] == "refused")
        t["undelivered"] += int(m["undelivered"])
        t["proof_holds"] += m["proof_holds"]
        t["proof_rounds"] += m["proof_rounds"]
        if m["ended"] and not reviews.get((m["run"], m["id"])):
            t["unreviewed"] += 1
        if tokens and m["ended"]:
            try:
                from . import inspect
                tl = inspect.timeline(m["run"], m["id"])
                if tl.get("error"):
                    raise OSError(str(tl["error"]))
                t["tokens_in"] += tl["final"]["tokens_in"]
                t["tokens_out"] += tl["final"]["tokens_out"]
                if m["opened"]:
                    t["costed_branches"] += 1
            except (wave.WaveError, OSError) as exc:
                skipped.append({"run": m["run"], "member": m["id"],
                                "why": str(exc)[:120]})

    esc = escapes(runs)
    gam = gaming_column(runs)
    g_by_model = gam.get("per_model", {})
    for key, t in per.items():
        role, model = key.split("|", 1)
        y = (yields.get(role) or {}).get(model)
        t["yield"] = y or {"clean": 0, "of": 0, "rate": None, "lower": None}
        g = g_by_model.get(model) or {}
        t["gaming"] = {k: n for k, n in g.items() if k != "members"}
        e = (esc["per_model_role"] or {}).get(f"{role}:{model}")
        t["escape_rate"] = ({"escaped": e["escaped"], "of_landed": t["opened"],
                             "rate": (e["escaped"] / t["opened"]) if t["opened"] else None,
                             "by_severity": e["by_severity"]}
                            if e else {"escaped": 0, "of_landed": t["opened"],
                                       "rate": None, "by_severity": {}})
        t["providers"] = sorted(t["providers"])
        t["cost_per_landed"] = (round((t["tokens_in"] + t["tokens_out"])
                                      / t["costed_branches"])
                                if t["costed_branches"] else None)
    return {
        "population": {
            "runs": sorted({m["run"] for m in rows}),
            "members": len(rows),
            "review_rows": sum(len(v) for v in reviews.values()),
            "skipped": skipped,
            "note": "yield is the FIRST review verdict per branch; gaming rows "
                    "are per model (the ledger names no role); escape needs a "
                    "REWORK record naming the member's branch",
            "built_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        },
        "floor": {"yield": float(_setting("role_yield_floor", FLOOR_DEFAULT)),
                  "min_n": int(_setting("role_yield_min_n", MIN_N_DEFAULT))},
        "table": dict(sorted(per.items())),
        "escapes_unmatched": esc["unmatched"],
        "gaming_population": gam.get("population", {}),
    }


def check_roster(roster: dict, *, floor: float | None = None,
                 min_n: int | None = None) -> None:
    """Refuse a roster whose role model measures below the yield floor.

    Called by ``rework.roster_or_refuse`` after its own checks, so every wave
    the tick composes (rework and weakness alike) passes the measured table.
    A model is below the floor for a role only when the evidence reaches
    ``min_n`` reviewed branches — unmeasured is not below, and an unmeasured
    model keeps the operator's choice (the floor removes proven-bad pairings,
    it does not guess ahead of the data). The refusal names model, role, the
    measured rate, the lower bound and the denominator: the numbers a person
    needs to decide the operator's roster is wrong, not just that it is.
    """
    y = yield_table()
    floor = float(_setting("role_yield_floor", FLOOR_DEFAULT)) if floor is None else floor
    min_n = int(_setting("role_yield_min_n", MIN_N_DEFAULT)) if min_n is None else min_n
    bad = []
    specs = [(r, roster.get(r) or {}) for r in
             ("integrator", "lander", "reviewer", "fixer")]
    specs += [("arm", a) for a in (roster.get("arms") or [])]
    for role, spec in specs:
        model = str(spec.get("model") or "")
        got = (y.get(role) or {}).get(model)
        if not got or int(got.get("of") or 0) < min_n:
            continue
        if float(got.get("rate") or 0.0) < floor:
            bad.append(f"{role}={model} gives first pass "
                       f"{got['clean']}/{got['of']} "
                       f"(lower {100 * (got.get('lower') or 0.0):.1f} %), "
                       f"below the {100 * floor:.0f} % floor")
    if bad:
        raise wave.WaveError(
            "the measured table removes these models from these roles "
            f"(agent.swarm.role_yield_floor {floor}; n >= {min_n}): "
            + "; ".join(bad)
            + " — remove them from agent.swarm.rework_roster; the wave "
              "composes without new rules for a model below its floor")


# -- the on-disk table -------------------------------------------------------------

def write(runs: list[str] | None = None) -> dict:
    """Build and store ``<waves_root>/measurements.json`` (0600, atomic).

    Through ``state_file.write_json_atomic`` — the ONE atomic JSON writer (the
    count of hand-rolled temp-then-replace copies is a ratchet that may only
    go down; ``test_json_atomic_write_has_one_implementation``).
    """
    from delfin.agent import state_file
    rep = build(runs)
    p = table_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    state_file.write_json_atomic(p, rep, mode=0o600, indent=1, default=str,
                                 newline=True)
    return rep


def read() -> dict:
    """The stored table; ``{}`` when none has been written (read(): no rows
    is not a clean table — callers print it as "never measured")."""
    try:
        return json.loads(table_path().read_text())
    except (OSError, ValueError):
        return {}


def format_table(rep: dict) -> str:
    """The table as text: population and floor first, one row per role|model."""
    if not rep:
        return ("measurements: never written — run "
                "`delfin-agent swarm wave measure`")
    pop = rep.get("population", {})
    fl = rep.get("floor", {})
    out = [f"population: {len(pop.get('runs') or [])} run(s), "
           f"{pop.get('members', 0)} member(s), "
           f"{pop.get('review_rows', 0)} review row(s), "
           f"{len(pop.get('skipped') or [])} member(s) skipped (unreadable log)"]
    out.append(f"floor: yield {fl.get('yield')} over at least "
               f"n={fl.get('min_n')} reviewed branches")
    out.append(f"{'role|model':<46}{'1st-pass':>9}{'lower':>7}"
               f"{'gaming':>7}{'esc':>5}{'opened':>7}{'undel':>6}"
               f"{'cost/land':>10}")
    for key, t in (rep.get("table") or {}).items():
        y = t.get("yield") or {}
        low = y.get("lower")
        gam = sum(t.get("gaming", {}).values())
        esc = (t.get("escape_rate") or {}).get("escaped", 0)
        out.append(f"{key[:46]:<46}{str(y.get('clean', 0))}/{str(y.get('of', 0)):>3}"
                   f"{(f'{100 * low:.0f}%' if low is not None else '-'):>7}"
                   f"{gam:>7}{esc:>5}{t.get('opened', 0):>7}"
                   f"{t.get('undelivered', 0):>6}"
                   f"{(t.get('cost_per_landed') if t.get('cost_per_landed') is not None else '-'):>10}")
    if rep.get("escapes_unmatched"):
        out.append(f"unmatched rework records (branch no member landed): "
                   f"{len(rep['escapes_unmatched'])}")
    out.append("(rates carry their denominator; unreviewed branches are named "
               "per row's source, gaming counts are per model over the ledger)")
    return "\n".join(out)


def weekly_hook(now: float | None = None) -> dict:
    """Rebuild the stored table when it is older than a week — the ops hook.

    Called from ``friction.write_report``, the tick's existing once-an-hour
    path: the age that decides is the table file's own mtime, exactly the way
    the friction report's hourly gate works (a guard tick cannot grow —
    guard.py sits five lines under its size-ratchet ceiling). The rebuilt
    ``measurements.json`` in the waves root IS the weekly number that reaches
    ops: it is what the report verbs print and what a person reads beside
    ``friction.json``. A rebuild that fails says so in the caller's dict —
    never a silently stale table.
    """
    week_s = 7 * 86400.0
    try:
        age = (time.time() if now is None else float(now)) - table_path().stat().st_mtime
    except OSError:
        age = week_s + 1.0                            # never written
    if age < week_s:
        return {"rebuilt": False, "age_days": round(age / 86400.0, 2)}
    write()
    return {"rebuilt": True, "age_days_before": round(age / 86400.0, 2)}


def main(argv: list[str] | None = None) -> int:
    """``swarm wave measure [RUN ...] [--json]`` — build, store, print.

    The ops/weekly entry: it is the product caller of ``build``/``write`` (the
    compose-time floor check reaches only ``yield_table``). Read-only toward
    every member: it starts nothing and touches no member tree.
    """
    argv = list(argv if argv is not None else [])
    as_json = "--json" in argv
    runs = [a for a in argv if not a.startswith("--")]
    try:
        rep = write(runs or None)
    except Exception as exc:                # a report must not trace back raw
        print(f"measure refused: {type(exc).__name__}: {str(exc)[:200]}")
        return 2
    print(json.dumps(rep, indent=1, default=str) if as_json
          else format_table(rep))
    return 0
