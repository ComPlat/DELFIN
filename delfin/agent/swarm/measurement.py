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

* ``yield``   — the FIRST delivery's outcome, from the tick's own events
  (``events.jsonl``): walking a member's events in order, the first of
  ``final`` or a :data:`FELL_SHORT` / :data:`REWORK_ROUNDS` event decides.
  ``final`` first is a first pass; a shortfall or a rework round first is
  not, whatever a later ``final`` says (a successful rework is no first
  pass). A member with neither (still running, stopped by a person) is not
  a row; a lander's self-check hold waits for a person and decides nothing.
  The member's ``outcome_t`` is the stamp of that deciding event. Counted by
  ``review_recall.first_pass_yield`` (fails closed on a bad row);
* ``gaming``  — :mod:`.gaming` counts per run and member, selected by their
  own stamps (not by the yield population) and joined to THAT member's role
  before they are summed (a model serving two roles does not lend one
  role's count to the other); report-file prevalence is ``gaming_files``;
* ``escapes`` — harness review records (``weakness_sources.review_records``)
  whose verdicts hold a REWORK. Both landing routes join through recorded
  identities: ``wave/<run>-<tid>`` (``land.py`` opens one PR per member)
  counts for that member, ``land/<run>`` (the operator's bundle) for every
  member of the run. The denominator is every reviewed record so joined;
* ``outcomes`` — ended, undelivered, builder-proof holds and rounds;
* ``coverage`` — evidence the numbers cannot see: members whose log is
  missing or empty, the gaming fold's first day and ledger gaps, report
  files not read, runs whose event log is over :data:`EVENTS_CAP`;
* ``cost``    — tokens per member, read through ``inspect.timeline``, only
  on the ``swarm wave measure`` verb: the tick's weekly rebuild skips it.

WINDOWS are by outcome and review time: a member counts when its deciding
event falls in the window, a review record when the record was written —
an unrelated late event in an old run does not bring its history back, and
a late REWORK of an old run is still attributed (the run's state is read
for the join whatever its age).

One table, one file: ``<waves_root>/measurements.json``, 0600, written
atomically, and only by the full scheduled build (``swarm wave measure``
without runs, or the weekly hook); a report filtered to runs is printed,
never stored over it.

EVIDENCE DISCIPLINE. Every rate carries ``of`` and the exact one-sided lower
bound; the yield floor only FIRES where the evidence reaches
``role_yield_min_n`` first-pass rows — unmeasured is not below.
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
#: A run whose event log is larger than this is not read by a build (named in
#: coverage): the explicit bound on what one rebuild may read per run.
EVENTS_CAP = 64 << 20
#: The total event-log bytes one build may read, newest runs first; the runs
#: past it are named in coverage (``runs_over_read_budget``). The first run
#: is always read (it is under :data:`EVENTS_CAP`).
EVENTS_BUDGET = 256 << 20
#: How long the compose-time yield read is reused: every roster a tick
#: composes reads the same window, so one tick reads the event logs once.
YIELD_TTL_S = 300.0
_YIELD_CACHE: dict = {}

#: Tick events that say a member's delivery fell short.
FELL_SHORT = frozenset({
    "builder_proof_held", "builder_proof_blocked", "member_undelivered",
    "member_dirty", "member_no_deliverable", "integrator_empty", "claims_held"})
#: Tick events that send a delivery back for another round.
REWORK_ROUNDS = frozenset({
    "builder_proof_resume", "dirty_resume", "deliverable_resume",
    "claims_resume", "integrator_empty_resume", "land_selfcheck_resume"})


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


def _runs(runs: list[str] | None, since: float | None, cov: dict) -> list[str]:
    """The named runs, or every run whose event log changed since ``since``
    (a run with no event written since then holds no outcome in the window),
    minus runs over :data:`EVENTS_CAP` and, newest first, the runs past
    :data:`EVENTS_BUDGET` in total (both counted in ``cov``)."""
    out, seen = [], []
    for run in (list(runs) if runs else wave.runs()):
        try:
            st = (wave.run_dir(run) / "events.jsonl").stat()
        except (OSError, wave.WaveError):
            if runs:
                out.append(run)
            continue
        if not runs and since is not None and st.st_mtime < since:
            continue
        if st.st_size > EVENTS_CAP:
            cov["runs_over_events_cap"] = cov.get("runs_over_events_cap", 0) + 1
            continue
        seen.append((-st.st_mtime, run, st.st_size))
    spent = 0
    for _t, run, size in sorted(seen):
        if spent and spent + size > EVENTS_BUDGET:
            cov["runs_over_read_budget"] = cov.get("runs_over_read_budget", 0) + 1
            continue
        spent += size
        out.append(run)
    return out


def _first_delivery(events: list[dict]) -> tuple[str, str, float]:
    """``(outcome, deciding_kind, t)``: ``clean`` / ``fell_short`` / ``""``."""
    for e in events:
        k = str(e.get("kind") or "")
        if k in FELL_SHORT or k in REWORK_ROUNDS:
            return "fell_short", k, float(e.get("t") or 0.0)
        if k == "final":
            return "clean", k, float(e.get("t") or 0.0)
    return "", "", 0.0


def members(runs: list[str] | None = None, *, since: float | None = None,
            cov: dict | None = None) -> list[dict]:
    """Every member whose first delivery was decided in the window (all
    members when ``since`` is None), joined to its tick events and state.

    Output rows: ``{run, id, role, model, provider, ended, final,
    first_delivery, first_kind, outcome_t, undelivered, proof_holds,
    proof_rounds, log_ok}``.
    """
    from . import inspect
    cov = cov if cov is not None else {}
    out = []
    for run in _runs(runs, since, cov):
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
            first, why, t = _first_delivery(events)
            if since is not None and (not first or t < since):
                continue
            seen = [str(e.get("kind")) for e in events]
            try:
                log_ok = Path(str((a or {}).get("log") or "")).stat().st_size > 0
            except OSError:
                log_ok = False
            out.append({
                "run": run, "id": tid,
                "role": inspect.role_of(tid, task),
                "model": str(task.get("model") or ""),
                "provider": str(task.get("provider") or ""),
                "ended": "ended" in seen, "final": "final" in seen,
                "first_delivery": first, "first_kind": why, "outcome_t": t,
                "undelivered": "member_undelivered" in seen,
                "proof_holds": sum(1 for k in seen
                                   if k in ("builder_proof_held",
                                            "builder_proof_blocked")),
                "proof_rounds": seen.count("builder_proof_resume"),
                "log_ok": log_ok})
    return out


#: The deciding event of a first delivery that fell short, by what it says:
#: a dirty tree is commit mechanics, the rest is the delivery itself.
SHORTFALL_CLASSES = (
    ("dirty", ("dirty_resume", "member_dirty")),
    ("proof", ("builder_proof_resume", "builder_proof_held", "builder_proof_blocked")),
    ("undelivered", ("member_undelivered", "member_no_deliverable",
                     "deliverable_resume", "integrator_empty",
                     "integrator_empty_resume")),
    ("claims", ("claims_held", "claims_resume", "land_selfcheck_resume")))


def shortfall_class(kind: str) -> str:
    return next((c for c, kinds in SHORTFALL_CLASSES if kind in kinds), "other")


def _first_pass(rows: list[dict]) -> list[dict]:
    """``first_pass_yield`` rows: one per member whose first delivery was decided."""
    return [{"run": f"{m['run']}/{m['id']}", "models": [m["model"] or "unknown"],
             "role": m["role"],
             "first": "clean" if m["first_delivery"] == "clean" else "defect"}
            for m in rows if m["first_delivery"]]


def _yields(rows: list[dict]) -> dict:
    from . import review_recall
    by_role: dict = {}
    for row in _first_pass(rows):
        by_role.setdefault(row["role"], []).append(row)
    return {role: review_recall.first_pass_yield(r) for role, r in by_role.items()}


def yield_table(runs: list[str] | None = None, *, since: float | None = None) -> dict:
    """``{role: {model: {clean, of, rate, lower}}}`` — the floor's input."""
    return _yields(members(runs, since=since))


def _window_yields() -> dict:
    """The compose-time yield over the last :data:`WINDOW_S`, reused for
    :data:`YIELD_TTL_S` per waves root: ten rosters composed on one tick
    read the event logs once, not ten times."""
    key = str(wave.root())
    now = time.time()
    hit = _YIELD_CACHE.get(key)
    if hit and now - hit[0] < YIELD_TTL_S:
        return hit[1]
    y = yield_table(since=now - WINDOW_S)
    _YIELD_CACHE.clear()
    _YIELD_CACHE[key] = (now, y)
    return y


def _key(role: str, model: str) -> str:
    return f"{role}|{model or 'unknown'}"


def _agents(run: str) -> dict:
    """The recorded members of ``run`` (``{}`` when no state is recorded)."""
    try:
        if not (wave.run_dir(run) / "state.json").is_file():
            return {}
        return wave.load_state(run).get("agents") or {}
    except wave.WaveError:
        return {}


def _member_key(tid: str, a: dict) -> str:
    from . import inspect
    task = (a or {}).get("task") or {}
    return _key(inspect.role_of(tid, task), str(task.get("model") or ""))


def _landed_members(rec: dict) -> tuple[str, list[str], str]:
    """``(run, [role|model key], why_unmatched)`` for one review record.

    A record that names its landing (``run`` and ``member``) is joined on
    that identity. Otherwise the branch decides: ``land/<run>`` is every
    member of the run, ``wave/<run>-<tid>`` the one member land.py opened
    it for. Run names and member ids both hold ``-``, so a ``wave/`` branch
    can split more than one way (run ``w`` member ``a-zz-land`` and run
    ``w-a`` member ``zz-land``): every split a recorded run owns is found,
    and more than one is ``ambiguous`` -- never the first guessed."""
    branch = str(rec.get("branch") or "")
    run, tid = str(rec.get("run") or ""), str(rec.get("member") or "")
    if run and tid:
        ag = _agents(run)
        return ((run, [_member_key(tid, ag[tid])], "") if tid in ag
                else ("", [], "the recorded member is not in its run's state"))
    if branch.startswith("land/"):
        run = branch[len("land/"):]
        ag = _agents(run)
        return ((run, [_member_key(t, a) for t, a in ag.items()], "") if ag
                else ("", [], "no recorded run owns the branch"))
    if branch.startswith("wave/"):
        rest = branch[len("wave/"):]
        hits = []
        for i, ch in enumerate(rest):
            if ch == "-":
                ag = _agents(rest[:i])
                if rest[i + 1:] in ag:
                    hits.append((rest[:i], rest[i + 1:], ag[rest[i + 1:]]))
        if len(hits) > 1:
            return "", [], "ambiguous: " + ", ".join(f"{r}/{t}" for r, t, _a in hits)
        if hits:
            r, t, a = hits[0]
            return r, [_member_key(t, a)], ""
    return "", [], "no recorded run owns the branch"


def escapes(runs: list[str] | None = None, *, since: float | None = None) -> dict:
    """REWORK review records per role and model, over records written since
    ``since`` (the record file's mtime). A REWORK anywhere in the verdicts is
    an escape: a later MERGE means it was fixed, not that it never escaped.
    ``runs`` keeps only records of those runs.
    Each distinct role|model counts once per record. A record no recorded
    run owns, or that more than one could own, stays in ``unmatched`` with
    the reason, never guessed onto a member."""
    from . import weakness_sources
    recs, _bad = weakness_sources.review_records()
    out: dict = {}
    unmatched: list[dict] = []
    for rec in recs:
        try:
            t = (wave.root() / "reviews" / f"{rec['pr']}.json").stat().st_mtime
        except OSError:
            t = 0.0
        if since is not None and t < since:
            continue
        branch = str(rec.get("branch") or "")
        run, landed, why = _landed_members(rec)
        keys = set(landed)
        if runs and run not in runs:
            continue
        if not keys:
            unmatched.append({"pr": rec.get("pr"), "branch": branch, "why": why})
            continue
        rework = "REWORK" in [str(v) for v in (rec.get("verdicts") or [])]
        for k in keys:
            e = out.setdefault(k, {"escaped": 0, "reviewed": 0, "prs": [],
                                   "by_severity": {}})
            e["reviewed"] += 1
            if not rework:
                continue
            e["escaped"] += 1
            e["prs"].append(rec.get("pr"))
            for f in rec.get("findings") or []:
                sev = str((f or {}).get("severity") or "unrated")
                e["by_severity"][sev] = e["by_severity"].get(sev, 0) + 1
    return {"per_model_role": out, "unmatched": unmatched}


def gaming_by_role(runs: list[str] | None,
                   since: float | None) -> tuple[dict, dict, dict]:
    """``({role|model: {code: n}}, {role|model: {code: members}}, population)``.

    Gaming is selected by ITS OWN stamps (the fold's days, the report
    file's change time), not by the yield population: a member that games
    today counts whether its first delivery was decided last week or not
    yet. Each member is joined to its own role from its run's recorded
    state BEFORE the counts are summed; a member no state names is counted
    in ``gaming_unjoined``. Call events and report-file prevalence stay in
    separate maps: one encoded report is never two gaming events."""
    from . import gaming
    got, cov = gaming.rows(runs, since=since)
    rep = gaming.report(got, runs=runs, since=since, coverage=cov)
    states: dict = {}
    events: dict = {}
    files: dict = {}
    unjoined = 0
    for pm in rep["per_member"]:
        if pm["run"] not in states:
            states[pm["run"]] = _agents(str(pm["run"]))
        a = states[pm["run"]].get(pm["member"])
        if a is None:
            unjoined += 1
            continue
        k = _member_key(pm["member"], a)
        t = events.setdefault(k, {})
        for code, n in pm["codes"].items():
            t[code] = t.get(code, 0) + n
        f = files.setdefault(k, {})
        for code in pm.get("files") or []:
            f[code] = f.get(code, 0) + 1
    pop = rep["population"]
    pop["coverage"] = {**(pop.get("coverage") or {}), "gaming_unjoined": unjoined}
    return ({k: v for k, v in events.items() if v},
            {k: v for k, v in files.items() if v}, pop)


def build(runs: list[str] | None = None, *, since: float | None = None,
          tokens: bool = True) -> dict:
    """The full table: yield + gaming + escapes + outcomes + coverage + cost.

    ``since`` bounds members by outcome time and reviews by record time
    (ignored for members when ``runs`` names them). ``tokens=False`` skips
    ``inspect.timeline`` (the per-member log read).
    """
    cov: dict = {}
    rows = members(runs, since=since, cov=cov)
    yields = _yields(rows)
    per: dict = {}
    skipped: list[dict] = []

    def cell(key: str) -> dict:
        role, model = key.split("|", 1)
        return per.setdefault(key, {
            "role": role, "model": model, "providers": set(), "members": 0,
            "ended": 0, "final": 0, "undelivered": 0, "proof_holds": 0,
            "proof_rounds": 0, "log_missing": 0, "tokens_in": 0,
            "tokens_out": 0, "costed": 0, "shortfalls": {}})

    for m in rows:
        t = cell(_key(m["role"], m["model"]))
        t["providers"].add(m["provider"] or "?")
        t["members"] += 1
        t["ended"] += int(m["ended"])
        t["final"] += int(m["final"])
        t["undelivered"] += int(m["undelivered"])
        t["proof_holds"] += m["proof_holds"]
        t["proof_rounds"] += m["proof_rounds"]
        t["log_missing"] += int(not m["log_ok"])
        if m["first_delivery"] == "fell_short":
            cls = shortfall_class(m["first_kind"])
            t["shortfalls"][cls] = t["shortfalls"].get(cls, 0) + 1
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

    esc = escapes(runs, since=since)
    gam, gam_files, gam_pop = gaming_by_role(runs, since)
    for key in [*esc["per_model_role"], *gam, *gam_files]:
        cell(key)
    for key, t in per.items():
        role, model = key.split("|", 1)
        y = (yields.get(role) or {}).get(model)
        t["yield"] = y or {"clean": 0, "of": 0, "rate": None, "lower": None}
        t["gaming"] = gam.get(key, {})
        t["gaming_files"] = gam_files.get(key, {})          # a prevalence
        e = esc["per_model_role"].get(key)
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
            "runs": sorted({m["run"] for m in rows}),
            "members": len(rows),
            "first_pass_rows": len(_first_pass(rows)),
            "window_since": since,
            "scope": "named runs" if runs else "window",
            "built_t": time.time(),
            "tokens_read": tokens,
            "skipped": skipped,
            "coverage": {**cov, **(gam_pop.get("coverage") or {}),
                         "log_missing": sum(int(not m["log_ok"]) for m in rows)},
            "note": "yield is each member's first-delivery outcome; gaming is "
                    "joined per member to its role; an escape is a REWORK "
                    "record of a branch a recorded run landed",
            "built_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        },
        "floor": {"yield": float(_setting("role_yield_floor", FLOOR_DEFAULT)),
                  "min_n": int(_setting("role_yield_min_n", MIN_N_DEFAULT))},
        "table": dict(sorted(per.items())),
        "escapes_unmatched": esc["unmatched"],
        "gaming_population": gam_pop,
    }


def check_roster(roster: dict, *, floor: float | None = None,
                 min_n: int | None = None, enforce: bool | None = None) -> list[str]:
    """The role models the measured table puts below the yield floor.

    SHADOW BY DEFAULT: the pairs are returned (the compose result carries
    them as ``yield_floor_shadow``) and nothing is refused. Only with
    ``agent.swarm.role_yield_floor_enforce`` set true does a below-floor pair
    raise. The shadow phase exists because most measured shortfalls are
    ``dirty_resume`` (a commit-mechanics round, not the delivery's quality);
    the table splits them (``shortfalls``) so a person can judge first.

    Called by ``rework.roster_or_refuse`` after its own checks, so every wave
    the tick composes (rework and weakness alike) passes the measured table.
    A model is below the floor for a role only when the evidence reaches
    ``min_n`` first-pass rows — unmeasured is not below. The evidence is the
    same window the weekly table shows (:data:`WINDOW_S`): a model behind an
    alias changes, and a year-old pass rate is not today's. The refusal
    names model, role, the measured rate, the lower bound and the denominator.
    """
    y = _window_yields()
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
    if enforce is None:
        enforce = bool(_setting("role_yield_floor_enforce", False))
    if bad and enforce:
        raise wave.WaveError(
            "the measured table removes these models from these roles "
            f"(agent.swarm.role_yield_floor {floor}; n >= {min_n}): "
            + "; ".join(bad)
            + " — remove them from agent.swarm.rework_roster; the wave "
              "composes without new rules for a model below its floor")
    return bad


# -- the on-disk table -------------------------------------------------------------

def write(*, since: float, tokens: bool) -> dict:
    """Build the FULL window table and store it as
    ``<waves_root>/measurements.json`` (0600, atomic, through
    ``state_file.write_json_atomic``). Only this writes the file: a report
    filtered to runs never replaces it."""
    from delfin.agent import state_file
    rep = build(since=since, tokens=tokens)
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
    cov = pop.get("coverage") or {}
    if cov:
        out.append("coverage: " + ", ".join(f"{k} {v}" for k, v in sorted(cov.items())))
    out.append(f"floor: yield {fl.get('yield')} over at least "
               f"n={fl.get('min_n')} first-pass rows")
    out.append(f"{'role|model':<46}{'1st-pass':>9}{'lower':>7}"
               f"{'gaming':>7}{'esc':>8}{'undel':>6}{'tok/member':>11}"
               f"  short: dirty/proof/undel/claims")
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
                   f"{(cost if cost is not None else '-'):>11}"
                   "  " + "/".join(str((t.get("shortfalls") or {}).get(c, 0))
                                   for c, _k in SHORTFALL_CLASSES))
    if rep.get("escapes_unmatched"):
        out.append(f"review records no recorded run owns: "
                   f"{len(rep['escapes_unmatched'])}")
    out.append("(rates carry their denominator; gaming is joined per member to its role)")
    return "\n".join(out)


def weekly_hook(now: float | None = None) -> dict:
    """Rebuild the stored table when its last FULL build is a week old.

    Called from ``friction.write_report``, the tick's once-an-hour path.
    Freshness is the stored ``built_t`` of a ``window`` build, not the
    file's mtime. Bounded: the last :data:`WINDOW_S`, no per-member log read
    (``tokens=False``), event logs under :data:`EVENTS_CAP`, report files
    under ``gaming.PR_SCAN_BUDGET``.
    """
    now = time.time() if now is None else float(now)
    try:
        pop = json.loads(table_path().read_text()).get("population") or {}
        age = now - float(pop["built_t"]) if pop.get("scope") == "window" else WINDOW_S + 1.0
    except (OSError, ValueError, KeyError, TypeError):
        age = WINDOW_S + 1.0                          # never fully built
    if age < WINDOW_S:
        return {"rebuilt": False, "age_days": round(age / 86400.0, 2)}
    write(since=now - WINDOW_S, tokens=False)
    return {"rebuilt": True, "age_days_before": round(age / 86400.0, 2)}


def main(argv: list[str] | None = None) -> int:
    """``swarm wave measure [RUN ...] [--json]`` — build and print.

    No run named: the full window table, stored. Runs named: a report over
    them, printed only. Read-only toward every member.
    """
    argv = list(argv if argv is not None else [])
    as_json = "--json" in argv
    runs = [a for a in argv if not a.startswith("--")]
    try:
        rep = (build(runs) if runs else
               write(since=time.time() - WINDOW_S, tokens=True))
    except Exception as exc:                # a report must not trace back raw
        print(f"measure refused: {type(exc).__name__}: {str(exc)[:200]}")
        return 2
    print(json.dumps(rep, indent=1, default=str) if as_json
          else format_table(rep))
    return 0
