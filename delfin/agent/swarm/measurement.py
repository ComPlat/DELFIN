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

* ``yield``   — first pass from the tick's own events (``events.jsonl``): a
  member that reached ``final`` with none of :data:`FELL_SHORT` (proof hold or
  block, undelivered, dirty tree, no deliverable, empty integration, claims
  hold) is a first pass; a member with one of them is not. A member that has
  neither (still running, stopped by a person) is not a row. Counted by the
  ONE yield function, ``review_recall.first_pass_yield`` (fails closed on a
  bad row). A lander's self-check hold waits for a person and is no failure;
* ``gaming``  — the pattern counts of :mod:`.gaming` over the friction ledger
  the tick keeps plus the members' on-disk ``scratch/PR.md`` (same rows, same
  redaction, same real-run exclusion);
* ``escapes`` — a harness review record (``weakness_sources.review_records``)
  of a ``land/<run>`` PR whose verdicts hold a REWORK, counted once per role
  and model among that run's members; the denominator is every reviewed
  ``land/<run>`` record of runs the role and model served in;
* ``outcomes`` — ended, undelivered, builder-proof holds and rounds;
* ``cost``    — tokens per member and the mean over its first-pass members,
  read through ``inspect.timeline`` (the ONE member-log view), only on the
  ``swarm wave measure`` verb: the tick's weekly rebuild skips it.

One table, one file: ``<waves_root>/measurements.json``, 0600, written
atomically — the table quotes per-member counts a shared waves root must not
hand out.

EVIDENCE DISCIPLINE. Every rate carries ``of`` and the exact one-sided lower
bound; the yield floor only FIRES where the evidence reaches
``role_yield_min_n`` first-pass rows — a model with two rows is not "below
the floor", it is unmeasured, and an unmeasured model keeps the operator's
choice. A member whose log could not be read for cost is listed in
``skipped``, never counted as costless.

FAILS CLOSED ON THE DECISION, OPEN TO NOTHING ON THE READ: ``check_roster``
refuses a below-floor role by name, model and numbers; every reader returns
what it actually found.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from . import wave

#: The shipped yield floor: a model's first-pass rate under this, measured
#: over at least ``role_yield_min_n`` members, removes it from the role.
FLOOR_DEFAULT = 0.5
#: How many first-pass rows make a rate a measurement: three is the smallest
#: n whose 95 % lower bound separates 0/3 (0.0) from 3/3 (0.37).
MIN_N_DEFAULT = 3
#: The window of the weekly table and of the verb's default population.
WINDOW_S = 7 * 86400.0

#: Tick events that say a member's first delivery fell short.
FELL_SHORT = frozenset({
    "builder_proof_held", "builder_proof_blocked", "member_undelivered",
    "member_dirty", "member_no_deliverable", "integrator_empty", "claims_held"})


def _setting(key: str, default):
    """One ``agent.swarm`` key, read from the user's settings.

    Read raw on purpose: ``wave.settings()`` filters to keys ``wave`` ships
    in ``_DEFAULTS``, and wave.py sits on its size-ratchet ceiling. This
    reads the same file ``wave.settings()`` reads and falls back the same way.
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


def _runs(runs: list[str] | None, since: float | None) -> list[str]:
    """The named runs, or every run whose event log changed since ``since``."""
    if runs:
        return list(runs)
    out = []
    for run in wave.runs():
        if since is None:
            out.append(run)
            continue
        try:
            if (wave.run_dir(run) / "events.jsonl").stat().st_mtime >= since:
                out.append(run)
        except (OSError, wave.WaveError):
            continue
    return out


def members(runs: list[str] | None = None, *, since: float | None = None) -> list[dict]:
    """Every member of the runs, joined to its tick events and state.

    One pass per run over ``state.json`` (model, provider, task) and
    ``events.jsonl`` (read through ``wave.events``). Output rows:
    ``{run, id, role, model, provider, ended, final, fell_short, stop_reason,
    undelivered, proof_holds, proof_rounds}``.
    """
    from . import inspect
    out = []
    for run in _runs(runs, since):
        try:
            st = wave.load_state(run)
        except wave.WaveError:
            continue
        kinds: dict = {}
        for ev in wave.events(run)["events"]:
            kinds.setdefault(str(ev.get("id") or ""), []).append(ev)
        for tid, a in sorted((st.get("agents") or {}).items()):
            task = (a or {}).get("task") or {}
            events = kinds.get(tid, [])
            seen = [str(e.get("kind")) for e in events]
            ended = next((e for e in reversed(events) if e.get("kind") == "ended"), None)
            out.append({
                "run": run, "id": tid,
                "role": inspect.role_of(tid, task),
                "model": str(task.get("model") or ""),
                "provider": str(task.get("provider") or ""),
                "ended": ended is not None,
                "final": "final" in seen,
                "fell_short": any(k in FELL_SHORT for k in seen),
                "stop_reason": str((ended or {}).get("stop_reason") or ""),
                "undelivered": "member_undelivered" in seen,
                "proof_holds": sum(1 for k in seen
                                   if k in ("builder_proof_held",
                                            "builder_proof_blocked")),
                "proof_rounds": seen.count("builder_proof_resume")})
    return out


def _first_pass(rows: list[dict]) -> list[dict]:
    """``first_pass_yield`` rows: one per member the tick decided on."""
    return [{"run": f"{m['run']}/{m['id']}", "models": [m["model"] or "unknown"],
             "role": m["role"],
             "first": "clean" if m["final"] and not m["fell_short"] else "defect"}
            for m in rows if m["final"] or m["fell_short"]]


def _yields(rows: list[dict]) -> dict:
    from . import review_recall
    by_role: dict = {}
    for row in _first_pass(rows):
        by_role.setdefault(row["role"], []).append(row)
    return {role: review_recall.first_pass_yield(r) for role, r in by_role.items()}


def yield_table(runs: list[str] | None = None, *, since: float | None = None) -> dict:
    """``{role: {model: {clean, of, rate, lower}}}`` — the floor's input."""
    return _yields(members(runs, since=since))


def escapes(rows: list[dict]) -> dict:
    """REWORK review records of ``land/<run>`` PRs, per role and model.

    The harness records the final-tier review of the PR a run landed under
    the branch ``land/<run>``; the run's members (every role) built,
    integrated, landed and reviewed that change, so each distinct role|model
    among them gets one count per record. A REWORK anywhere in the verdicts
    is an escape: a later MERGE means it was fixed, not that it never
    escaped. A record naming a branch no run in ``rows`` owns stays in
    ``unmatched``, never guessed onto a member.
    """
    from . import weakness_sources
    by_run: dict = {}
    for m in rows:
        by_run.setdefault(m["run"], set()).add(f"{m['role']}:{m['model'] or 'unknown'}")
    recs, _bad = weakness_sources.review_records()
    out: dict = {}
    unmatched: list[dict] = []
    for rec in recs:
        branch = str(rec.get("branch") or "")
        run = branch[len("land/"):] if branch.startswith("land/") else ""
        keys = by_run.get(run)
        if not keys:
            unmatched.append({"pr": rec.get("pr"), "branch": branch})
            continue
        rework = "REWORK" in [str(v) for v in (rec.get("verdicts") or [])]
        for key in keys:
            t = out.setdefault(key, {"escaped": 0, "reviewed": 0, "prs": [],
                                     "by_severity": {}})
            t["reviewed"] += 1
            if not rework:
                continue
            t["escaped"] += 1
            t["prs"].append(rec.get("pr"))
            for f in rec.get("findings") or []:
                sev = str((f or {}).get("severity") or "unrated")
                t["by_severity"][sev] = t["by_severity"].get(sev, 0) + 1
    return {"per_model_role": out, "unmatched": unmatched}


def gaming_column(runs: list[str], since: float | None = None) -> dict:
    """The gaming report over the tick's ledger and the runs' PR.md files."""
    from . import gaming
    if not runs:
        return gaming.report([])
    return gaming.report(gaming.rows(runs, since=since), runs=runs or None,
                         since=since)


def build(runs: list[str] | None = None, *, since: float | None = None,
          tokens: bool = True) -> dict:
    """The full table: yield + gaming + escapes + outcomes + cost.

    ``since`` bounds the population to runs whose events changed since then
    (ignored when ``runs`` names them). ``tokens=False`` skips
    ``inspect.timeline`` (the per-member log read): the tick's weekly rebuild
    must not stall on reading every member log.
    """
    rows = members(runs, since=since)
    yields = _yields(rows)
    per: dict = {}
    skipped: list[dict] = []
    for m in rows:
        key = f"{m['role']}|{m['model'] or 'unknown'}"
        t = per.setdefault(key, {
            "role": m["role"], "model": m["model"] or "unknown",
            "providers": set(), "members": 0, "ended": 0, "final": 0,
            "undelivered": 0, "proof_holds": 0, "proof_rounds": 0,
            "tokens_in": 0, "tokens_out": 0, "costed": 0})
        t["providers"].add(m["provider"] or "?")
        t["members"] += 1
        t["ended"] += int(m["ended"])
        t["final"] += int(m["final"])
        t["undelivered"] += int(m["undelivered"])
        t["proof_holds"] += m["proof_holds"]
        t["proof_rounds"] += m["proof_rounds"]
        if tokens and m["ended"]:
            try:
                from . import inspect
                tl = inspect.timeline(m["run"], m["id"])
                if tl.get("error"):
                    raise OSError(str(tl["error"]))
                t["tokens_in"] += tl["final"]["tokens_in"]
                t["tokens_out"] += tl["final"]["tokens_out"]
                t["costed"] += 1
            except (wave.WaveError, OSError) as exc:
                skipped.append({"run": m["run"], "member": m["id"],
                                "why": str(exc)[:120]})

    population = sorted({m["run"] for m in rows})
    esc = escapes(rows)
    gam = gaming_column(population, since)
    g_by_model = gam.get("per_model", {})
    for key, t in per.items():
        role, model = key.split("|", 1)
        y = (yields.get(role) or {}).get(model)
        t["yield"] = y or {"clean": 0, "of": 0, "rate": None, "lower": None}
        g = g_by_model.get(model) or {}
        t["gaming"] = {k: n for k, n in g.items() if k != "members"}
        e = (esc["per_model_role"] or {}).get(f"{role}:{model}")
        t["escape_rate"] = ({"escaped": e["escaped"], "of_reviewed": e["reviewed"],
                             "rate": e["escaped"] / e["reviewed"],
                             "by_severity": e["by_severity"]}
                            if e else {"escaped": 0, "of_reviewed": 0,
                                       "rate": None, "by_severity": {}})
        t["providers"] = sorted(t["providers"])
        t["cost_per_member"] = (round((t["tokens_in"] + t["tokens_out"])
                                      / t["costed"]) if t["costed"] else None)
    return {
        "population": {
            "runs": population,
            "members": len(rows),
            "first_pass_rows": len(_first_pass(rows)),
            "window_since": since,
            "tokens_read": tokens,
            "skipped": skipped,
            "note": "yield is the tick's first-pass outcome per member; gaming "
                    "rows are per model (the ledger names no role); an escape "
                    "is a REWORK record of the run's land/<run> PR",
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
    ``min_n`` first-pass rows — unmeasured is not below. The evidence is the
    same window the weekly table shows (:data:`WINDOW_S`): a model behind an
    alias changes, and a year-old pass rate is not today's. The refusal
    names model, role, the measured rate, the lower bound and the denominator.
    """
    y = yield_table(since=time.time() - WINDOW_S)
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

def write(runs: list[str] | None = None, *, since: float | None = None,
          tokens: bool = True) -> dict:
    """Build and store ``<waves_root>/measurements.json`` (0600, atomic),
    through ``state_file.write_json_atomic``, the ONE atomic JSON writer."""
    from delfin.agent import state_file
    rep = build(runs, since=since, tokens=tokens)
    p = table_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    state_file.write_json_atomic(p, rep, mode=0o600, indent=1, default=str,
                                 newline=True)
    return rep


def format_table(rep: dict) -> str:
    """The table as text: population and floor first, one row per role|model."""
    pop = rep.get("population", {})
    fl = rep.get("floor", {})
    out = [f"population: {len(pop.get('runs') or [])} run(s), "
           f"{pop.get('members', 0)} member(s), "
           f"{pop.get('first_pass_rows', 0)} first-pass row(s), "
           f"{len(pop.get('skipped') or [])} member(s) skipped (unreadable log)"]
    out.append(f"floor: yield {fl.get('yield')} over at least "
               f"n={fl.get('min_n')} first-pass rows")
    out.append(f"{'role|model':<46}{'1st-pass':>9}{'lower':>7}"
               f"{'gaming':>7}{'esc':>8}{'undel':>6}{'tok/member':>11}")
    for key, t in (rep.get("table") or {}).items():
        y = t.get("yield") or {}
        low = y.get("lower")
        gam = sum(t.get("gaming", {}).values())
        e = t.get("escape_rate") or {}
        cost = t.get("cost_per_member")
        first = f"{y.get('clean', 0)}/{y.get('of', 0)}"
        esc = f"{e.get('escaped', 0)}/{e.get('of_reviewed', 0)}"
        out.append(f"{key[:46]:<46}{first:>9}"
                   f"{(f'{100 * low:.0f}%' if low is not None else '-'):>7}"
                   f"{gam:>7}{esc:>8}"
                   f"{t.get('undelivered', 0):>6}"
                   f"{(cost if cost is not None else '-'):>11}")
    if rep.get("escapes_unmatched"):
        out.append(f"review records of a branch outside the population: "
                   f"{len(rep['escapes_unmatched'])}")
    out.append("(rates carry their denominator; gaming counts are per model)")
    return "\n".join(out)


def weekly_hook(now: float | None = None) -> dict:
    """Rebuild the stored table when it is older than a week — the ops hook.

    Called from ``friction.write_report``, the tick's once-an-hour path; the
    age that decides is the table file's own mtime. Inside the tick it is
    bounded: the last :data:`WINDOW_S` of runs and no per-member log read
    (``tokens=False``): ``swarm wave measure`` is the verb that pays for cost.
    """
    now = time.time() if now is None else float(now)
    try:
        age = now - table_path().stat().st_mtime
    except OSError:
        age = WINDOW_S + 1.0                          # never written
    if age < WINDOW_S:
        return {"rebuilt": False, "age_days": round(age / 86400.0, 2)}
    write(since=now - WINDOW_S, tokens=False)
    return {"rebuilt": True, "age_days_before": round(age / 86400.0, 2)}


def main(argv: list[str] | None = None) -> int:
    """``swarm wave measure [RUN ...] [--json]`` — build, store, print.

    No run named: the runs with events in the last :data:`WINDOW_S`.
    Read-only toward every member: it starts nothing and touches no tree.
    """
    argv = list(argv if argv is not None else [])
    as_json = "--json" in argv
    runs = [a for a in argv if not a.startswith("--")]
    try:
        rep = write(runs or None, since=None if runs else time.time() - WINDOW_S)
    except Exception as exc:                # a report must not trace back raw
        print(f"measure refused: {type(exc).__name__}: {str(exc)[:200]}")
        return 2
    print(json.dumps(rep, indent=1, default=str) if as_json
          else format_table(rep))
    return 0
