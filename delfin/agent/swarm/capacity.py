"""How many members each MODEL may run, decided from what its members measured.

An endpoint limit is per key *and* per model: on 2026-12-04 one model's
deployment refused 20-24 % of its calls and 27 members gave up after seven
retries while two other models on the same key sat at 0 %, and the swarm's
size was one number for all of them. A swarm-wide allowance cannot say that.
Neither can a stall count: the refusals were ``RateLimitError``s, the streams
kept their bytes moving, and nothing stalled.

So this module decides per model, from what the members themselves leave on
disk:

  * ``stall`` and ``slow`` -- from the members' turn records
    (``turn_metrics``), the same evidence ``autoscale`` reads, through the
    same two functions (``autoscale.member_records`` / ``kind_of``): a second
    copy of that rule would drift from the first;
  * ``rate_limit`` -- a refusal, in the two places it can be seen: a turn
    whose ``error`` says 429 / rate limit (the turn died), AND an
    ``api_retry`` row in the friction ledger whose exception is a
    ``RateLimitError`` (the member retried through it). The second is the one
    production is made of -- a refused request is retried and the turn
    survives, so it never reaches a turn record;
  * ``requests``, ``retries``, ``calls`` -- the denominator and the work. The
    refused SHARE is refusals over ``requests + retries``; ``calls`` is the
    tool calls a turn record reports, counted once, and it is what a raise is
    judged on;
  * ``give-up`` -- a member log's ``retrying N/N``: the last retry was
    issued, so the next refusal ends the turn (``friction`` classifies it);
  * ``finals`` -- members that ended ``done``, so a raise can be judged by
    whether it PAID (``calls + 20 * finals``, the score the operator's own
    script used) rather than by whether it felt healthy.

The four measured rules, each from a defect on 2026-12-04:

1. **A saturated model's cap falls, a binding one does not fall again.** A
   refused share above ``rl_bad``, a stall of a third of the live members, or
   ``giveup_bad`` give-ups lower the model's cap to live minus one step -- but
   only while the cap is ABOVE the live count. The first attempt lowered every
   round while the cap was already binding and took the allowance from 100 to
   4 under 40 running members. A model with NO live member keeps its cap:
   there is nothing to lower it for, and lowering it there took a cap of 40 to
   1 on a model that had merely emptied.
2. **A raise is kept only when it pays.** Below ``rl_good`` refusals and
   otherwise clean, with the cap actually BINDING (``live >= cap``), the cap
   rises one step, on trial: ``trial_intervals`` later its score is compared
   with the intervals before it, and a gain below ``pay`` restores the old cap
   and holds that model's raises for ``hold_s``. A trial and a hold belong to
   one model -- they were swarm-wide, so only the last model's raise was
   judged and one failure held every model off.
3. **Starts move to an idle sibling.** One model saturated while siblings
   answered cleanly. ``wave.start`` reads :func:`cap_of` and, at the cap,
   starts the queued task on a sibling named in ``agent.swarm.model_siblings``
   -- never a model id hard-coded here.
4. **Nothing is judged while the swarm is stopped, and nothing is judged on
   the stop either.** While the ``EMERGENCY_STOPPED`` flag exists,
   :func:`decide` answers ``held`` and writes no cap: a stop ends the members,
   so an interval measured across one reads as stalls and give-ups that no
   deployment caused. The FIRST pass after the flag is lifted does not judge
   either -- it sweeps the evidence at its own clock, records that clock in
   the stop's mark as the earliest start of any later window and answers
   ``held``, so the window the next pass opens cannot contain anything the
   stop produced (2026-12-07 review of #1101). The settle is one pass whatever
   fails, and a gap is told to a person (2026-12-08).

The person's ``agent.swarm.model_caps`` is the hard bound; a decided cap is
kept in the root's state file, keyed by the (provider, model) PAIR, and can
only lower it, never raise past it. A state file that does not parse is moved
aside and rebuilt from the last row of the audit file; while the caps are
unknown, a model's cap is its provider's, never "no limit".
Off by default (``agent.swarm.capacity`` unset): no decision is taken, the
settings decide exactly as before, and the caps a decision left behind stop
binding. Each decision is one row in
``<root>/capacity.jsonl`` and ``delfin-agent swarm wave capacity`` prints the
current picture per model.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

from ..state_file import write_json_atomic
from ..state_paths import write_text_atomic
from . import autoscale, wave

#: What a bare ``agent.swarm.capacity: {}`` means. The thresholds are the
#: numbers the operator's script used after the 2026-12-04 measurements:
#: above 12.5 % refused calls the model is the limit, below 8 % it is healthy,
#: and a raise must pay 1.1x to stay.
_DEFAULTS = {
    "min": 1,
    "max": 100,
    "interval_s": 300.0,
    "slow_s": 120.0,
    # A rate-limit share counts only once there are calls to divide by: one
    # 429 in five calls is not 20 % of a workload.
    "min_calls": 50,
    "rl_bad": 0.125,
    "rl_good": 0.08,
    # Give-ups with the last retry issued, in one interval, on one model.
    "giveup_bad": 3,
    # A raise must improve the work done by this factor to stay.
    "pay": 1.1,
    # How many intervals a raise is judged over, and how long a raise that did
    # not pay is held off.
    "trial_intervals": 2,
    "hold_s": 7200.0,
}

#: A step up or down: smaller below 24 live, as ``autoscale`` steps.
_SMALL_STEP = 4
_BIG_STEP = 8
_BIG_FROM = 24

#: How many per-model rows the verb displays. The count printed beside them is
#: over every model with capacity state, so a report cannot quietly stop at the
#: display cap.
SHOWN = 8


def _now() -> float:
    """This decision's idea of now. One seam, as ``guard._now`` is."""
    return time.time()


def config(cfg: dict | None = None) -> dict | None:
    """The capacity settings, or ``None`` when the decision is off.

    Off is the shipped state: ``agent.swarm.capacity`` is ``None`` (the key is
    declared in ``wave.settings()`` so a person can see it), no caps are
    decided from evidence, and ``agent.swarm.model_caps`` alone decides -- the
    same shape ``autoscale`` has, and for the same reason.
    """
    own = (cfg if cfg is not None else wave.settings()).get("capacity")
    if not isinstance(own, dict):
        return None
    return autoscale.settings_block(cfg, "capacity", _DEFAULTS,
                                {"min_calls": lambda v: max(1, int(v)),
                                 "trial_intervals": lambda v: max(1, int(v))})


# -- the person's caps, and the siblings a full model may hand a start to --------

def person_caps(cfg: dict | None = None) -> dict:
    """``agent.swarm.model_caps``: the hard bound per model, read as written.

    A value that is not a whole number is dropped rather than read as 0: a
    typo must not stop every start of that model.
    """
    cfg = cfg if cfg is not None else wave.settings()
    out = {}
    for name, value in (cfg.get("model_caps") or {}).items():
        try:
            n = int(value)
        except (TypeError, ValueError):
            continue
        if n >= 0:
            out[str(name)] = n
    return out


def siblings(model: str, cfg: dict | None = None) -> list[str]:
    """The other deployments of ``model``'s family, named in settings.

    ``agent.swarm.model_siblings`` maps a model to the model ids that serve
    the same thing on another deployment, e.g. two deployments of one model
    behind different ids. The relation is read both ways -- a model named as
    another's sibling may hand a start back -- and never includes the model
    itself. Nothing is inferred from a name: which ids are interchangeable is
    a person's statement, because a guess would move work to a model nobody
    chose.
    """
    cfg = cfg if cfg is not None else wave.settings()
    table = cfg.get("model_siblings") or {}
    if not isinstance(table, dict):
        return []
    out: list[str] = []
    for name, others in table.items():
        if not isinstance(others, (list, tuple)):
            continue
        own = str(name)
        pool = {str(o) for o in others if str(o)}
        if own == model:
            out += sorted(pool)
        elif model in pool:
            out.append(own)
    return [m for m in dict.fromkeys(out) if m and m != model]


# -- where the decided caps live ----------------------------------------------------

def _state_file() -> Path:
    return wave.root() / ".capacity.json"


def audit_path() -> Path:
    """One row per decision, append-only."""
    return wave.root() / "capacity.jsonl"


def _stop_mark() -> Path:
    """The stop's own record: one JSON object, ``{"seen": t}`` or ``{"seen": t, "settled": t}``.

    ``seen`` is the clock a stop was last OBSERVED at -- by the brake itself
    (:func:`record_stop` from ``guard.emergency_stop``) or by a held pass --
    and a mark without ``settled`` is the signal that a stop has to be settled
    before anything is judged. ``settled`` is the clock of the pass that
    settled it, and it is the LOWER BOUND of every later window's start
    (:func:`decide`): the window cannot open before the settle, whatever the
    state's ``at`` says. Kept here rather than in the state because a torn
    state cannot take a clock, and a settle that depended on that write froze
    the cap for good (review of #1101, 2026-12-08). The mark stays after the
    settle as the record of the last stop; the next stop rewrites it.

    A file of its own rather than a field in the state, because the state and
    the audit row are what a stop leaves ABSOLUTELY untouched -- an existing
    test pins both, and a stop that wrote the state would be a stop that
    changed the caps' provenance.
    """
    return wave.root() / ".capacity.stopped"


def record_stop(now: float) -> None:
    """Record that a stop was seen at ``now``, so the next pass settles first.

    Called by every held pass and by ``guard.emergency_stop``: the brake is
    the one place that knows of a stop no tick saw, and a stop set and cleared
    between two ticks otherwise left nothing to settle, so the next tick judged
    the stop's own stalled turns (review of #1101, 2026-12-08). It writes
    ``seen`` and drops any earlier ``settled``: this is a new stop.

    The mark is MOVED, not written once: a stop that runs for hours has held
    passes at several clocks, and the useful statement is the latest one. It
    never writes the state or the audit row, which an existing test pins, and
    a failure is not raised over -- the brake and the held pass go on either
    way.
    """
    try:
        _write_mark({"seen": float(now)})
    except OSError:
        pass


def _write_mark(mark: dict) -> None:
    write_text_atomic(_stop_mark(), json.dumps(mark) + "\n")


def _read_mark() -> dict | None:
    """The stop mark, or ``None`` when there is none.

    FAIL CLOSED: only "no such file" means no stop. A mark that exists and
    cannot be read or parsed is a stop whose clocks are unknown --
    ``{"unreadable": why}`` -- and is settled like any other, with a person
    told (:func:`_settle_stop`).
    """
    try:
        text = _stop_mark().read_text()
    except FileNotFoundError:
        return None
    except OSError as exc:
        return {"unreadable": f"{type(exc).__name__}: {str(exc)[:120]}"}
    try:
        got = json.loads(text)
    except ValueError:
        got = None
    if not isinstance(got, dict):
        return {"unreadable": "not a JSON object"}
    return got


def _settle_stop(now: float, mark: dict) -> str:
    """The first pass after a stop: date its evidence, open the window, judge nothing.

    A stop hides evidence in two shapes, and neither can be excluded by a
    window start that is older than the evidence:

    * friction rows are stamped with the clock of the pass that SWEEPS them, so
      a line written after the last held pass carries the settling pass's own
      clock -- it lands inside any window that pass opens;
    * turn records carry the member's own ``ts``, which is inside the stop.

    So this pass sweeps at ``now`` (which writes every byte the stop produced
    into the ledger with this clock), records ``settled = now`` in the mark and
    judges nothing. The window the NEXT pass opens starts at ``now`` at the
    earliest, and a row stamped ``now`` is excluded by ``since < t``: the
    stop's evidence is behind the cursor and behind the boundary at once.

    ONE PASS, whatever fails. The settle used to hold and keep the mark when its
    sweep raised or a torn state refused the clock, so every later pass
    settled again and the cap froze with nobody told (review of #1101,
    2026-12-08). Now a failed sweep is passed over as :func:`decide` passes
    over it, and a mark that cannot take the clock is removed, so the next pass
    judges. Either gap may let the stop's evidence into that window, so each is
    said in the answer AND raised as an attention item. The only pass that
    settles again is one whose mark can be neither written nor removed -- and
    each such pass tells a person.
    """
    said = "the stop is over; this pass sweeps its evidence and starts the window here"
    gaps = []
    if mark.get("unreadable"):
        gaps.append(f"the stop mark could not be read ({mark['unreadable']})")
    try:
        from . import friction
        friction.sweep(now=now)
    except Exception as exc:      # noqa: BLE001 -- passed over, as decide does
        gaps.append(f"the sweep failed ({type(exc).__name__}: {str(exc)[:120]}), "
                    "so bytes written during the stop may be read into the next window")
    try:
        seen = {"seen": float(mark["seen"])} if "seen" in mark else {}
    except (TypeError, ValueError):
        seen = {}
    try:
        _write_mark({**seen, "settled": float(now)})
    except OSError as exc:
        gaps.append(f"the window start could not be recorded ({type(exc).__name__}: "
                    f"{str(exc)[:120]}), so the next window may reach into the stop")
        try:
            _stop_mark().unlink()
        except FileNotFoundError:
            pass
        except OSError:
            gaps.append("the stop mark could not be removed either, so the next "
                        "pass settles again")
    if not gaps:
        return said
    detail = "; ".join(gaps)
    from . import guard
    guard._attention("session_state", "Swarm capacity: a stop was settled with gaps",
                     detail)
    return f"{said}, but {detail}"


def _load() -> dict:
    """The state last written, or ``{}`` -- and a TORN file is not ``{}``.

    Missing and corrupt are two different statements, and the review's P4 is
    what reading them as one cost: a torn file read as empty, every cap became
    "none", and the next decision overwrote the file with a fresh blank --
    silently lifting every limit on a saturated model. So a file that exists
    and does not parse is:

    * moved aside to ``.capacity.json.corrupt`` (the bytes are kept, so
      whoever reads the report can see what was there; one such file, since
      the most recent tear is the one that matters), and
    * rebuilt from the last row of ``capacity.jsonl``, the append-only audit,
      which is written before the state and survives a torn state write.

    A rebuild that finds nothing leaves the state UNKNOWN (``"corrupt": True``
    with no models), and :func:`decided` then answers with the provider cap --
    never "no limit" -- until a decision has rebuilt it. Returns ``{}`` only
    when there is genuinely no state file yet.
    """
    p = _state_file()
    try:
        text = p.read_text()
    except FileNotFoundError:
        return {}
    except OSError:
        return {"corrupt": True, "models": {}}
    try:
        got = json.loads(text)
    except ValueError:
        got = None
    if isinstance(got, dict) and not got.get("corrupt"):
        return got
    # Torn, unparseable, or still marked unknown from an earlier tear.
    if got is None:
        _set_aside(p)
    rebuilt = _rebuild()
    if rebuilt:
        # Written straight back, so the repair is on disk and the next reader
        # -- another process, ``wave capacity`` -- sees the same caps. Written
        # through the atomic path, without the corrupt guard: these ARE caps.
        _write_state(p, rebuilt)
        return rebuilt
    _mark_unknown(p)
    return {"corrupt": True, "models": {}}


def _mark_unknown(p: Path) -> None:
    """Leave a marker that says the caps are unknown, not that there are none.

    Without it the torn file's removal would make the next pass see "no state
    yet" and decide from nothing -- which is how a tear became a silent reset.
    The marker carries no caps, so :func:`_save` will not overwrite it from a
    decision; only a rebuild (from the audit file) or a fresh start clears it.
    """
    try:
        write_json_atomic(p, {"corrupt": True, "models": {}}, indent=None,
                          ensure_ascii=True)
    except OSError:
        pass


def _set_aside(p: Path) -> None:
    """Keep the bytes of a state file that does not parse, beside it.

    One file, overwritten: a state is small and the interesting one is the
    most recent tear. A failure here is not worth raising over -- the rebuild
    below is what protects the caps.
    """
    try:
        os.replace(p, p.with_name(p.name + ".corrupt"))
    except OSError:
        pass


def _rebuild() -> dict:
    """The state rebuilt from the last readable row of the audit file.

    ``capacity.jsonl`` is appended to before the state is written, so the last
    row names the cap each model had at the last decision -- which is the
    newest statement about them that survived a torn state. The row's
    per-model ``cap`` is what was decided; anything it does not name is simply
    absent, and then the provider cap answers.
    """
    try:
        lines = audit_path().read_text(errors="replace").splitlines()
    except OSError:
        return {}
    for line in reversed(lines):
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if not isinstance(row, dict) or row.get("decision") != "decide":
            continue
        models: dict = {}
        for d in row.get("models") or []:
            if not isinstance(d, dict):
                continue
            name = str(d.get("model") or "")
            cap = d.get("cap")
            try:
                cap = int(cap)
            except (TypeError, ValueError):
                continue
            if name and cap >= 0:
                models[_key("", name)] = {"cap": cap, "clean": 0,
                                          "hist": [], "last": str(d.get("what") or "")}
        if not models:
            continue
        try:
            at = float(row.get("t") or 0)
        except (TypeError, ValueError):
            at = 0.0
        trials = row.get("trial_by_model")
        holds = row.get("hold_by_model")
        return {"at": at, "models": models, "rebuilt": True,
                "trial_by_model": dict(trials) if isinstance(trials, dict) else {},
                "hold_by_model": dict(holds) if isinstance(holds, dict) else {}}
    return {}


def _save(st: dict) -> None:
    """Write the state atomically -- and never over a file that did not parse.

    ``st`` may carry ``"corrupt": True`` from :func:`_load`; a decision that
    has not rebuilt the caps must not replace what is on disk with a blank,
    or the repair is worse than the tear. So a corrupt state is only written
    once it carries caps again.
    """
    if st.get("corrupt") and not (st.get("models") or {}):
        return
    _write_state(_state_file(), st)


def _write_state(p: Path, st: dict) -> None:
    """The state write, through the one atomic-write implementation."""
    write_json_atomic(p, st, ensure_ascii=True, indent=None)


def _append(row: dict) -> None:
    p = audit_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a") as fh:
        fh.write(json.dumps(row, default=str) + "\n")


#: The separator between a provider and a model in the state's own keys. A
#: cap belongs to a (provider, model) pair, not to a model name: two keys that
#: serve the same model id draw on two separate allowances, and an alias and
#: the direct id it resolves to are two ids for one deployment only when a
#: person says so in ``model_siblings`` (2026-12-05 review). ``\x1f`` is not a
#: character a model id or a provider name carries, so a key splits back
#: without a parsing rule to get wrong.
_SEP = "\x1f"


def _key(provider: str, model: str) -> str:
    """The state key for one (provider, model) pair."""
    return f"{str(provider or '').strip()}{_SEP}{str(model or '').strip()}"


def _split(key: str) -> tuple[str, str]:
    """``(provider, model)`` for a state key. A key written before the pair was
    the unit has no separator and is read as a model with no provider."""
    text = str(key)
    if _SEP in text:
        provider, _, model = text.partition(_SEP)
        return provider, model
    return "", text


def _slot(models: dict, model: str, provider: str = "") -> dict:
    """The state slot for ``model``, written by the decision, or ``{}``.

    A slot is found by its (provider, model) pair. A caller that does not know
    the provider -- the report, or a start whose task names none -- matches a
    slot stored without one, and then any single slot for that model; with
    several providers' slots for one model and no provider to choose with, the
    SMALLEST cap is returned, so an unknown provider can only make the bound
    tighter and never let a start over a cap it would have met.
    """
    if not isinstance(models, dict):
        return {}
    name = str(model or "").strip()
    prov = str(provider or "").strip()
    got = models.get(_key(prov, name))
    if isinstance(got, dict):
        return got
    # A slot written with no provider: the legacy bare model name, or one
    # rebuilt from the audit file (which records the model, not the pair).
    # Neither is another provider's slot, so this cannot lend one provider's
    # cap to another -- only repair a slot whose provider was never recorded.
    got = models.get(name)
    if isinstance(got, dict):
        return got
    got = models.get(_key("", name))
    if isinstance(got, dict):
        return got
    if prov:
        return {}
    caps = [s for k, s in models.items()
            if _split(k)[1] == name and isinstance(s, dict)
            and s.get("cap") is not None]
    if not caps:
        return {}
    try:
        return min(caps, key=lambda s: int(s.get("cap")))
    except (TypeError, ValueError):
        return caps[0]


def _put(models: dict, model: str, provider: str, slot: dict) -> None:
    """Store ``slot`` under its (provider, model) key.

    A slot written under the bare model name by an earlier version is moved to
    the pair's key rather than left beside it, so one model does not keep two
    rows.
    """
    models.pop(str(model or "").strip(), None)
    models[_key(provider, model)] = slot


def decided(model: str, cfg: dict | None = None, provider: str = "") -> int | None:
    """The cap the last decision set for ``model``, clamped to the settings.

    ``None`` means no decision covers this model -- the person's cap, or no
    cap at all, decides. A stored value is clamped to ``[min, max]`` every
    time it is read, so a person who lowers ``max`` sees it applied at once
    and a corrupt value never reads as "no limit".

    A decision is only a size while ``agent.swarm.capacity`` is ON: switched
    off, every cap the last decision left behind stops binding, which is what
    "off is the settings as before" means (2026-12-05 review: a stale cap of
    1 still refused starts after the person switched the decision off).

    A state that could not be read and could not be rebuilt answers with the
    PROVIDER cap, never ``None``: "I do not know this model's cap" and "this
    model has no cap" are different statements, and the review's P4 is what
    confusing them cost -- a torn file lifted every limit at once.
    """
    auto = config(cfg)
    if auto is None:
        return None
    st = _load()
    models = st.get("models")
    if st.get("corrupt") and not models:
        return _provider_cap(provider, cfg, auto)
    if models is None:
        return None
    if not isinstance(models, dict):
        # A state that parsed but whose models are not a table is as unknown
        # as one that did not parse (second review of #1059, F3).
        return _provider_cap(provider, cfg, auto)
    slot = _slot(models, model, provider)
    if not isinstance(slot, dict) or "cap" not in slot or slot.get("cap") is None:
        return None
    try:
        got = int(slot["cap"])
    except (TypeError, ValueError):
        return _provider_cap(provider, cfg, auto)
    if got < 0:
        return _provider_cap(provider, cfg, auto)
    return max(int(auto["min"]), min(got, int(auto["max"])))


def _provider_cap(provider: str, cfg: dict, auto: dict) -> int | None:
    """What to bind while a model's own cap is unknown: its provider's.

    The provider's configured cap is the closest true statement about how much
    of that deployment there is when the per-model state is unreadable. With no
    provider -- or a provider the person did not cap -- the settings' ``max``
    is the honest bound: it is the largest cap a decision could have set, so
    binding it never lets a start past a cap the model may have had.
    """
    prov = str(provider or "")
    got = (cfg.get("provider_caps") or {}).get(prov) if prov else None
    try:
        n = int(got) if got is not None else None
    except (TypeError, ValueError):
        n = None
    return n if n is not None else int(auto["max"])


def cap_of(model: str, cfg: dict | None = None, provider: str = "") -> int | None:
    """The cap that binds ``model`` at a member start, or ``None`` for none.

    The smaller of the person's ``model_caps`` entry and the decided cap: a
    decision may lower the person's bound and never raise past it.
    """
    cfg = cfg if cfg is not None else wave.settings()
    person = person_caps(cfg).get(str(model))
    dec = decided(model, cfg, provider)
    if person is None:
        return dec
    if dec is None:
        return person
    return min(person, dec)


def room(model: str, live: list[dict], cfg: dict | None = None,
         provider: str = "") -> str:
    """The model a task asking for ``model`` should actually start on: itself
    when it has room, a sibling that has room, or "" when neither does.

    This is the rule the 2026-12-04 measurement asked for. One model's
    deployment saturated while its siblings answered cleanly, and every task
    queued for the saturated model waited although another deployment of the
    same model had room. The sibling is the one with the most free places, so
    two full models do not both pile onto one idle deployment.

    A model with no cap has room by definition, and so does a SIBLING with no
    cap: an unlimited deployment is unlimited room, and it outranks a capped
    one that has a place or two (2026-12-05 review). A sibling the tick holds
    for a mass failure is skipped -- a reroute onto a model already answering
    every member with the same failure is the reroute that costs the most and
    buys nothing.

    A model at its cap whose siblings all have none keeps queueing -- a start
    that cannot go anywhere is not moved to a model nobody chose.
    """
    cfg = cfg if cfg is not None else wave.settings()
    model = str(model or "")
    if not model:
        return ""
    live = list(live or [])
    prov = str(provider or "").strip()
    if not prov:
        # The task named no provider: the live members' own is the one that
        # says which (provider, model) pair the cap belongs to.
        prov = next((str(m.get("provider") or "") for m in live
                     if m.get("model") == model and m.get("provider")), "")

    def free(name: str) -> int | None:
        cap = cap_of(name, cfg, prov)
        if cap is None:
            return None                    # unbounded: room for anything
        return cap - sum(1 for m in live if m.get("model") == name
                         and (not prov or str(m.get("provider") or "") == prov))

    here = free(model)
    if here is None or here > 0:
        return model
    best, best_free = "", 0
    unlimited: list[str] = []
    for other in siblings(model, cfg):
        if other == model or _held(other):
            continue
        got = free(other)
        if got is None:
            unlimited.append(other)
        elif got > best_free:
            best, best_free = other, got
    if unlimited:
        # An uncapped sibling is unlimited room; among several, the first in
        # the person's own order, so the choice is theirs and repeatable.
        return unlimited[0]
    return best


def _held(model: str) -> bool:
    """Whether the tick holds ``model`` for a mass failure.

    Read through ``wave.held_by_mass_failure`` -- the same rule ``start`` uses
    for a fresh task, so a reroute cannot reach a model that rule already
    refuses. Called here rather than at module load because ``wave`` imports
    this module.
    """
    if not model:
        return False
    try:
        return bool(wave.held_by_mass_failure(str(model)))
    except Exception:
        return False



# -- what the members measured, per model -------------------------------------------

def _index() -> dict:
    """``{(run, member): {"provider", "model"}}`` over every run's state.

    The turn records name the run and the member they served and carry the
    model they asked for; the state is what says which model that member was
    STARTED with, so a record with no model of its own still resolves.

    Delegates to :func:`autoscale.member_index` -- the one reader of this join.
    This module used to walk ``wave.runs()`` / ``wave.load_state`` on its own,
    so a tick with both settings on resolved the join four times (measured
    2026-12-06) instead of once; see ``autoscale.member_index``.
    """
    return autoscale.member_index()


def _finals(since: float, until: float, index: dict) -> dict:
    """Members that ENDED ``done`` in the window, per model.

    An ending is what ``wave.observe`` records: an ``ended`` event with its
    ``stop_reason``. A stop by a person, an endpoint failure or a run out of
    time is not work done, so only ``done`` counts -- the score a raise is
    judged by must not be inflated by members that ended because nothing
    answered.
    """
    out: dict = {}
    for run in wave.runs():
        try:
            lines = (wave.run_dir(run) / "events.jsonl").read_text(
                errors="replace").splitlines()
        except OSError:
            continue
        for line in lines:
            line = line.strip()
            if not line:
                continue
            try:
                e = json.loads(line)
            except ValueError:
                continue
            if not isinstance(e, dict) or e.get("kind") != "ended":
                continue
            if str(e.get("stop_reason") or "") != "done":
                continue
            try:
                t = float(e.get("t") or 0)
            except (TypeError, ValueError):
                continue
            if not (since < t <= until):
                continue
            who = index.get((run, str(e.get("id") or "")), {})
            model = str(who.get("model") or "")
            if model:
                out[model] = out.get(model, 0) + 1
    return out


def _ledger_count(since: float, until: float, kind: str,
                  code: str | None = None, rows=None) -> dict:
    """Ledger rows of ``kind`` in ``(since, until]``, per model, counted ROW BY ROW.

    A row's ``t`` is the clock its sweep was given, so a row belongs to the
    interval that swept it. A row with no ``t`` was written before the ledger
    carried one and is not counted -- a count over an unknown window is not a
    measurement. Nothing outside the window is counted either: an earlier
    version read the whole ledger whenever the window was empty, so one bad
    interval was counted again in every quiet one after it and pinned the
    model's cap, and a ledger older than the decision lowered every model with
    three old give-ups the first time the swarm went quiet (second review of
    #1059, F1).

    Rows, not members, because ``retries`` is the DENOMINATOR of a refused
    SHARE -- ``rate_limits / (requests + retries)`` -- and a member that
    retried twice was asked twice, so the arithmetic needs each line. Stalls
    (how many MEMBERS stalled) are :func:`stall_witnesses`' question.

    Returns ``{model: n}``. ``rows`` is :func:`ledger_window`'s answer when
    the caller already walked the ledger for this window.
    """
    rows = ledger_window(since, until) if rows is None else rows
    out: dict = {}
    for r in rows:
        if r["kind"] == kind and r["model"] and (code is None or r["code"] == code):
            out[r["model"]] = out.get(r["model"], 0) + 1
    return out


def ledger_window(since: float, until: float) -> list[dict]:
    """The friction ledger's rows in ``(since, until]``, ONE walk for every
    reader of one decision: ``{"kind", "code", "model", "pair", "t"}`` each,
    one entry PER ROW (repeats kept, so a caller can count rows).

    A real-run probe's rows (``realrun:*``) count only as the provider's
    statements (:data:`_PROBE_COUNTS`), and only when they are about the
    model they are filed under (:func:`_probe_model`). Its other rows -- a
    stall or a slot wait above all -- are the probe's own: it runs the
    member's change, not a member, so they say nothing about how many members
    the model can carry. Never raises: an unreadable ledger is no rows.
    """
    from . import friction
    try:
        rows = friction.read_ledger()
    except Exception:
        return []
    out: list = []
    probes: dict = {}
    for r in rows:
        try:
            t = float(r.get("t"))
        except (TypeError, ValueError):
            continue
        if not (since < t <= until):
            continue
        kind, model = str(r.get("kind") or ""), str(r.get("model") or "")
        pair = (str(r.get("run") or ""), str(r.get("id") or ""))
        if str(r.get("src") or "").startswith(friction._SRC_REALRUN):
            if kind not in _PROBE_COUNTS or not model:
                continue
            if pair not in probes:
                probes[pair] = _probe_model(*pair)
            if probes[pair] not in ("", model):
                continue
        out.append({"kind": kind, "code": str(r.get("code") or ""),
                    "model": model, "pair": pair, "t": t})
    return out


#: The ledger kinds a probe's row counts for: a refusal it retried through
#: and a retry ladder it ran to the end. A probe reaches the provider's own
#: endpoint (``realrun``: the cage forwards to it), so these are the provider
#: saying it is saturated -- on the deployment the members share -- whoever
#: sent the request. Dropping them read a saturated provider as clean and
#: leaned toward MORE load on a shared host (review of #1101, 2026-12-08).
_PROBE_COUNTS = frozenset({"api_retry", "giveup"})


def _probe_model(run: str, tid: str) -> str:
    """The model member ``tid``'s real-run probes ran, or "" when unknown.

    ``realrun.run``'s own choice: the model ``scratch/realrun.json`` names,
    else the member's task model. ``friction`` files a probe's lines under the
    TASK model, so a probe that named another model wrote rows about that
    model, which the caller leaves out. Unknown is not "another model": the
    row is then kept, as a provider statement.
    """
    from . import realrun
    try:
        a = wave.load_state(run)["agents"][tid]
    except Exception:
        return ""
    task = a.get("task") if isinstance(a.get("task"), dict) else {}
    try:
        req = realrun.read_request(Path(a["worktree"]))
    except Exception:
        req = {}
    return str(req.get("model") or task.get("model") or "")


def stall_witnesses(since: float, until: float, rows=None) -> dict:
    """``{(run, member): model}`` -- the members a row the ledger files as
    ``no_first_byte`` makes STALLED, and the model each was filed under. **The
    one definition of a stall from the friction ledger**, read by both the
    swarm's size (``autoscale._tally``) and the per-model cap (:func:`measure`).

    Both consumers classify a RECORD through ``autoscale.kind_of``; neither
    may classify a LEDGER ROW on its own, because a second copy of this rule is
    the defect this function replaces: ``autoscale`` counted turn-record stalls
    only and ``capacity`` added these rows, so the size and the report read two
    different numbers for the same members and printed them side by side.

    **A ``no_first_byte`` row is a stall.** ``api_client`` prints ``No byte
    from the endpoint in N s (...): it cut the request before the model
    started``, the client retries, and the TURN SURVIVES -- so ``turn_metrics``
    writes an ordinary record with a first token in it and ``kind_of`` sees
    nothing. The endpoint gave no byte for the whole budget; that is the stall,
    and reading 0 for it is the defect #1101 fixed (``cb89e987b``). The rule
    that can act on it -- ``stalls >= max(2, live // 3)`` (:func:`_bad`) -- was
    written for exactly this shape. This is not a widening of what a stall is:
    it is the one shape the size was blind to.

    The keys are the definition; the values are the attribution, and the ledger
    row's own ``model`` is the only statement of it (a pair the ledger files
    under no model is still a stalled member, and is reported under ``""``).

    Two readings are deliberately NOT witnesses:

    * a **probe's** row (``src`` under ``friction._SRC_REALRUN``). A real-run
      probe is a request the harness sent, not a member's work, so it says
      nothing about how many members the model can carry -- the same rule
      :data:`_PROBE_COUNTS` applies to the retries and give-ups that ARE kept
      as the provider's own statement about itself;
    * anything outside ``(since, until]``, or a pair the ledger cannot name.
      A row with no ``t`` was written before the ledger carried one, and a
      count over an unknown window is not a measurement (:func:`ledger_window`).

    Per MEMBER, not per row: one request cut on attempt 1/7 and again on 2/7
    writes two rows and is ONE stalled member (2026-12-07 review of #1101, F1;
    pinned by ``tests/test_the_cap_counts_the_stalls_a_member_retried_through.py``).
    A member already counted for a turn-record stall is the same member here:
    both consumers count the UNION, one stall per member.
    """
    out: dict = {}
    for r in ledger_window(since, until) if rows is None else rows:
        if r["kind"] == "no_first_byte":
            # One member, however many retry lines named it; the first row's
            # model is kept (the ledger writes the same one on every line).
            out.setdefault(r["pair"], r["model"])
    return out


def gate_witnesses(since: float, until: float, rows=None) -> dict:
    """What the ledger says about the LOCAL endpoint gate in ``(since, until]``,
    beside :func:`stall_witnesses` and from the same walk: ``{"slot_wait":
    {(run, member): [t, ...]}, "slot_timeout": {...}, "rate_limit_retry":
    {...}}``. ``slot_wait`` and ``slot_timeout`` are a member's ``waiting for a
    slot`` and ``Waited N s for a local slot`` notices -- the request queued
    here and the endpoint never saw it (a probe's are its own and dropped).
    ``rate_limit_retry`` is a 429 a member SURVIVED; a probe's is kept as the
    provider's statement, as :data:`_PROBE_COUNTS` keeps it for the cap.
    """
    out: dict = {"slot_wait": {}, "slot_timeout": {}, "rate_limit_retry": {}}
    for r in ledger_window(since, until) if rows is None else rows:
        kind = ("rate_limit_retry" if (r["kind"], r["code"]) == ("api_retry", "RateLimitError")
                else r["kind"])
        if kind in out:
            out[kind].setdefault(r["pair"], []).append(r["t"])
    return out



def score(r: dict) -> float:
    """The work done in one interval: ``calls + 20 * finals``.

    Not bytes: the log size swings with what a tool printed and measured
    noise. Not calls alone either -- a member that finishes a piece of work
    and ends is worth more to the wave than one that is still turning.
    """
    try:
        return float(r.get("calls") or 0) + 20.0 * float(r.get("finals") or 0)
    except (TypeError, ValueError):
        return 0.0


def measure(since: float, until: float, live: list[dict] | None = None,
            cfg: dict | None = None, index=None) -> dict:
    """``{model: {...}}``: what every model's members measured in the window.

    TWO kinds of record are written per member, and they answer different
    questions (2026-12-05 review, measured on real logs):

    * a TURN record (``<session>.jsonl``) at the end of a turn, carrying the
      whole turn's ``tool_calls``. That is the work, so ``calls`` counts these
      and only these: a request record also carries a ``tool_calls`` count, and
      summing both counted every call twice;
    * a REQUEST record (``<session>.requests.jsonl``) per request. That is the
      requests the endpoint was ASKED FOR, which is the only denominator a
      refusal share can have -- so ``requests`` counts these, and the share is
      ``(requests refused) / (requests + retries)``.

    A retry is not a request record: the client re-issues the request, and a
    request that is refused and retried leaves no record of its own. What it
    leaves is a log notice -- ``Transient API error (RateLimitError); retrying
    N/7`` -- which the friction ledger classifies as ``api_retry`` with the
    exception's name. Those rows are where a 429 the member SURVIVED is
    visible, and the review's P3 is the reason it matters: 40 members, 80 of
    280 requests refused and retried, no turn died, ``rl_share`` was 0.0 and
    the cap was RAISED 48 -> 56 on a saturated model.

    ``rate_limits`` therefore counts both: a turn record whose ``error`` is a
    429 (the turn died on it) and a ledger ``api_retry`` row whose code is
    ``RateLimitError`` (it survived). One is not a substitute for the other.

    A model with no evidence in the window is absent; a model live with no
    evidence is present with zeros -- the two are different statements, and
    the second is what a stalled member looks like.
    """
    from . import autoscale
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg) or dict(_DEFAULTS)
    live = wave.live_members() if live is None else list(live)
    index = _index() if index is None else autoscale.resolve_index(index)
    rows: dict = {}

    def row(model: str) -> dict:
        return rows.setdefault(model, {"live": 0, "calls": 0, "requests": 0,
                                       "retries": 0, "stalls": 0, "slow": 0,
                                       "zero_byte": 0,
                                       "rate_limits": 0, "giveups": 0,
                                       "finals": 0})

    for m in live:
        model = str(m.get("model") or "")
        if model:
            row(model)["live"] += 1
    # A model with a cap and no member running gets a row of zeros as well:
    # an idle model's cap is still its cap, and a decision that dropped it
    # would silently forget the bound a person set the moment its last member
    # ended (2026-12-04: the siblings sat idle while their sibling saturated).
    for name in set(person_caps(cfg)) | {_split(k)[1] for k in
                                         (_load().get("models") or {})}:
        if str(name):
            row(str(name))
    slow_ms = float(auto["slow_s"]) * 1000.0
    #: model -> the ``(run, member)`` pairs that stalled, from the turn records
    #: here and the ledger's zero-byte rows below; ``stalls`` is the union's size,
    #: one per member however many turns (or delegates' turns) stalled or cut.
    stalled: dict = {}
    ledger = ledger_window(since, until)          # one walk for every column
    waited = autoscale.slot_waiters(gate_witnesses(since, until, ledger))
    for e in autoscale.member_records(since, until, index):
        member = autoscale.member_key(e)
        who = index.get(member, {})
        model = str(e.get("model") or who.get("model") or "")
        if not model:
            continue
        r = row(model)
        # A request record is the request count. It is written with a
        # ``purpose`` or into ``.requests.jsonl``; ``member_records`` reads
        # both files, so the two kinds are told apart by their shape, not by
        # which file they came from.
        if _is_request(e):
            r["requests"] += 1
            continue
        try:
            r["calls"] += int(e.get("tool_calls") or 0)
        except (TypeError, ValueError):
            pass
        kind = autoscale.kind_of(e, slow_ms, waited)   # a slot wait is no stall
        if kind == "stall":
            stalled.setdefault(model, set()).add(member)
        elif kind == "slow":
            r["slow"] += 1
        elif kind == "rate_limit":
            r["rate_limits"] += 1
    for model, n in _ledger_count(since, until, "api_retry", "RateLimitError", ledger).items():
        row(model)["retries"] += n
        row(model)["rate_limits"] += n
    for model, n in _ledger_count(since, until, "giveup", rows=ledger).items():
        row(model)["giveups"] += n
    # A zero-byte stall is the endpoint cutting the request before the model
    # started. It is NOT a turn-record stall: the client retried and the turn
    # survived, so ``kind_of`` -- which reads turn records -- sees a normal
    # turn with a first token in it. ``friction`` files the line as
    # ``no_first_byte``, and WHICH of those rows is a stall is decided in ONE
    # place, :func:`stall_witnesses`, which the swarm's own size reads as well:
    # a second copy here is how the cap and the size came to report two
    # different numbers for the same members. Counted as stalls AND named
    # separately, so a reader can see which signal moved the cap.
    #
    # Counted per MEMBER, unioned with the turn-record stalls above: the
    # ledger writes one row per retry line, so a member whose request was cut
    # twice is one stalled member, and a member that both stalled a turn and
    # had a request cut is one member too. Counting rows made one request meet
    # ``max(2, live // 3)`` on its own at ``live <= 8`` (2026-12-07 review of
    # #1101, F1). ``zero_byte`` keeps the ledger's own count, so a reader can
    # still see which signal moved the cap.
    zero_byte: dict = {}
    for _pair, filed_under in stall_witnesses(since, until, ledger).items():
        if not filed_under:
            continue    # no model to report it under; the size still counts it
        zero_byte.setdefault(filed_under, set()).add(_pair)
    for model, who in zero_byte.items():
        row(model)["zero_byte"] += len(who)
        stalled.setdefault(model, set()).update(who)
    for model, who in stalled.items():
        row(model)["stalls"] = len(who)
    for model, n in _finals(since, until, index).items():
        row(model)["finals"] += n
    for model, r in rows.items():
        r["score"] = score(r)
        asked = _asked(r)
        r["share_of"] = "calls" if (not r.get("requests") and not r.get("retries")
                                    and r.get("calls")) else "requests"
        r["rl_share"] = round(r["rate_limits"] / asked, 4) if asked else 0.0
        r["cap"] = cap_of(model, cfg)
        r["siblings"] = siblings(model, cfg)
    return rows


#: The keys a TURN record carries and a REQUEST record does not. Kept as a
#: second signal only: ``member_records`` names the kind by the FILE the row
#: came from, which is exact, and a shape rule alone let a request row that
#: omitted ``finish_reason`` pass for a turn row (2026-12-05 review, P3).
_TURN_ONLY = ("error", "stopped", "first_event_ms", "output_chars")


def _is_request(entry: dict) -> bool:
    """Whether one member record is a per-REQUEST row, not a turn row.

    The file it was read from decides it (``member_records`` sets ``_record``);
    a request row and a turn row both carry ``tool_calls`` and a request
    recorder need not write ``finish_reason``, so the SHAPE can only be a
    fallback for a record read from a path that says nothing. Only a row with
    no turn-only key AND the request recorder's own marker counts as a request
    then; anything else is a TURN row, because ``calls`` is the work the score
    and the stop rules depend on and dropping a whole turn's work is the worse
    of the two mistakes.
    """
    if not isinstance(entry, dict):
        return False
    kind = entry.get("_record")
    if kind:
        return str(kind) == "request"
    if any(k in entry for k in _TURN_ONLY):
        return False
    return "finish_reason" in entry or "purpose" in entry



# -- the decision -------------------------------------------------------------------

def _step(n: int) -> int:
    return _BIG_STEP if n >= _BIG_FROM else _SMALL_STEP


def held() -> str:
    """Why no model may be judged right now, or "" when one may be.

    ``<root>/EMERGENCY_STOPPED`` is the swarm's brake, and the numbers a
    stopped swarm produced are exactly the numbers a decision must not size
    anything from: the stop itself ended the members, so every model would be
    read as emptied or stalled by the stop rather than by its endpoint.

    This lives here, beside the decision, and not only at the guard's call
    site. The guard's early return is what kept a stopped swarm from being
    judged, and it keeps every OTHER caller from the same protection -- a
    repair, a person's command, the next consumer of :func:`decide`. One
    reader, so a caller cannot skip the rule by not knowing about it.

    FAIL CLOSED: a flag that cannot be LOOKED FOR is not the same statement
    as a flag that is not there. If the check raises, the answer refuses and
    says so, rather than letting a decision run on a swarm that may be
    stopped.
    """
    from . import guard
    try:
        flag = guard._flag()
        if flag.exists():
            try:
                said = flag.read_text(errors="replace").strip()
            except OSError:
                said = ""
            return (f"{flag.name} exists{': ' + said if said else ''}"
                    " -- no model is judged from a stopped swarm's numbers")
    except Exception as exc:      # noqa: BLE001 -- a check that cannot run refuses
        return (f"the stop flag could not be read ({type(exc).__name__}: "
                f"{str(exc)[:120]}) -- refusing rather than judging a swarm "
                "that may be stopped")
    return ""


def _asked(r: dict) -> int:
    """The requests a refusal share is a fraction OF.

    Request records are the count the endpoint was ASKED for, and a request
    that was refused and retried leaves none -- so the denominator is
    ``requests + retries``: every request that succeeded, plus every one that
    had to be asked again. That is what makes P3's shape read as 80 of 280
    rather than 80 of 200.

    Request records are not in every log -- a session's log written before the
    recorder existed, or a run whose members only got turn records. There, and
    only there, ``calls`` stands in: it is the nearest count of "what was asked
    of this model" the log holds. Which one was used is reported as
    ``r["share_of"]`` so a reader is never left to guess.

    ``calls`` is the WORK, and it is the wrong denominator when request records
    exist: P3's 22 % of 280 requests would have been read as 80/400 against
    twice-counted calls.
    """
    try:
        retries = int(r.get("retries") or 0)
    except (TypeError, ValueError):
        retries = 0
    try:
        base = int(r.get("requests") or 0)
    except (TypeError, ValueError):
        base = 0
    if not base:
        try:
            base = int(r.get("calls") or 0)
        except (TypeError, ValueError):
            base = 0
    return base + retries


def _bad(r: dict, auto: dict) -> str:
    """Why this model's interval was bad, or "" when it was not.

    ``stalls`` of a third of the live members, a refused share above
    ``rl_bad`` (once the model was asked for ``min_calls`` requests), or
    ``giveup_bad`` give-ups. A model with no requests and no live members is
    not judged: silence about a model nobody ran is not evidence about it.
    """
    live = int(r.get("live") or 0)
    asked = _asked(r)
    if not live and not asked and not int(r.get("calls") or 0):
        return ""
    if autoscale.stalls_are_bad(r["stalls"], live):
        return f"{r['stalls']} stall(s) over {live} live"
    if asked >= int(auto["min_calls"]) and r["rl_share"] > float(auto["rl_bad"]):
        return f"{r['rl_share']:.1%} of {asked} request(s) refused"
    if r["giveups"] >= int(auto["giveup_bad"]):
        return f"{r['giveups']} member(s) gave up after the last retry"
    return ""


def _healthy(r: dict, auto: dict) -> bool:
    """Whether an interval is clean enough that a raise may be tried."""
    live = int(r.get("live") or 0)
    if not live or not _asked(r):
        return False
    if r["stalls"] or r["giveups"]:
        return False
    return r["rl_share"] < float(auto["rl_good"])


def _binding(r: dict, cap: int) -> bool:
    """Whether ``cap`` is what is actually limiting this model right now.

    A raise of a cap that is not binding changes nothing about the load -- 2
    live under a cap of 40 raised to 48 is the same 2 members -- so it cannot
    have been measured to pay, and it drifts every cap to ``max`` on noise
    (2026-12-05 review, P10). Only a cap the live count is pressing against is
    raised: ``live >= cap``.
    """
    return int(r.get("live") or 0) >= int(cap)


def decide(*, live: list[dict] | None = None, now: float | None = None,
           cfg: dict | None = None, index=None) -> dict:
    """One pass: measure every model, then lower, raise or hold each.

    Called once per tick by the guard, next to the swarm-wide decision and
    from the same evidence. Returns the row it appended, so the tick's answer
    carries the numbers that produced it.

    A TRIAL and a HOLD are per model. They were one each for the whole swarm,
    which is two defects the review measured at once (P2): only the last
    model's raise could be judged, so the earlier model's raise stayed in place
    unpaid, and one model's failed raise held every OTHER model's raises off
    for ``hold_s``.
    """
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg)
    if auto is None:
        return {"decision": "off"}
    stopped = held()
    if stopped:
        # Said even when nothing is judged on purpose: the same rule ``decide``
        # refuses on is the one the guard's tick holds, so the tick's answer and
        # the decision's cannot disagree about whether this swarm is stopped.
        # The clock is remembered (in its own marker, never in the state) so a
        # later pass knows a stop has to be settled before a window is opened.
        record_stop(_now() if now is None else float(now))
        return {"decision": "held", "why": stopped}
    now = _now() if now is None else float(now)
    # The windows a stop covers are not measured, in any order evidence can
    # arrive in. A member writes while a held pass runs, and a turn record
    # carries the member's own timestamp -- so the first pass after the clear
    # would measure rows written during the stop whatever start it took. It
    # therefore settles instead: sweep at its own clock, record that clock as
    # the earliest window start, judge nothing. Everything the stop produced is
    # then before both the cursor and the boundary.
    mark = _read_mark()
    if mark is not None and "settled" not in mark:
        return {"decision": "held", "why": _settle_stop(now, mark)}
    every = float(auto["interval_s"])
    st = _load()
    last = float(st.get("at") or 0)
    try:
        settled = float((mark or {}).get("settled") or 0)
    except (TypeError, ValueError):
        settled = 0.0
    # The settle's clock bounds the start from below, independently of the
    # state's ``at``: a torn state that cannot take a clock must not reopen the
    # stop's interval.
    last = max(last, settled)
    if last and now - last < every:
        return {"decision": "waiting", "next_in_s": round(every - (now - last), 1)}
    since = last if last else now - every
    # The give-up and retry counts come from the friction ledger, and the sweep
    # is what fills it. Run it here, stamped with THIS decision's clock, so the
    # bytes a member wrote since the last decision are in the ledger THIS
    # interval reads and land inside this interval's window by construction
    # rather than by a rounding.
    try:
        from . import friction
        friction.sweep(now=now)
    except Exception:
        pass
    live = wave.live_members() if live is None else list(live)
    rows = measure(since, now, live, cfg, index)
    lo, top = int(auto["min"]), int(auto["max"])
    models = st.get("models") if isinstance(st.get("models"), dict) else {}
    # A state that was unreadable and could not be rebuilt is UNKNOWN: every
    # cap written below was decided against the provider cap standing in for
    # the model's own, and the marker has to survive so the next reader knows
    # that too. Cleared only by a rebuild or by a start with nothing on disk.
    unknown = bool(st.get("corrupt"))
    # The trials and holds a previous decision left, per model. ``trial`` and
    # ``hold_until`` at the top level are read once, to carry a state written
    # before they were per model over to the model it names, and are not
    # written back.
    trials = st.get("trial_by_model")
    holds = st.get("hold_by_model")
    trials = dict(trials) if isinstance(trials, dict) else {}
    holds = dict(holds) if isinstance(holds, dict) else {}
    legacy_trial = st.get("trial") if isinstance(st.get("trial"), dict) else None
    legacy_hold = float(st.get("hold_until") or 0)
    if legacy_trial and str(legacy_trial.get("model") or ""):
        name = str(legacy_trial["model"])
        trials.setdefault(name, legacy_trial)
        if legacy_hold:
            # A hold a state written before holds were per model carried
            # applies to the model it was written for, and to no other.
            holds.setdefault(name, legacy_hold)
    # Which model each row belongs to, so a row's cap is stored under the same
    # (provider, model) key the slot is read by.
    provider_of: dict = {}
    served_by: dict = {}
    for m in live:
        name = str(m.get("model") or "")
        prov = str(m.get("provider") or "")
        if name and prov:
            provider_of.setdefault(name, prov)
            served_by.setdefault(name, set()).add(prov)
    # A model live on two providers is measured as ONE row (the records name
    # the model, not the deployment), so which provider refused is not known:
    # filing the decision under the first live member's provider capped the
    # clean deployment and left the refusing one unlimited (second review of
    # #1059, F2). Such a model is not decided; the provider caps bind it.
    shared = {n for n, ps in served_by.items() if len(ps) > 1}

    def prov_for(model: str) -> str:
        if model in provider_of:
            return provider_of[model]
        for key in models:
            p, n = _split(key)
            if n == model and p:
                return p
        return ""

    def slot_for(model: str) -> dict:
        return _slot(models, model, prov_for(model))

    # The trials are judged BEFORE this interval's decision, on this interval's
    # score: an increase is measured by what it produced, never by the
    # intention behind it.
    trial_notes: dict = {}
    for name in sorted(trials):
        trial = trials.get(name)
        if not isinstance(trial, dict):
            trials.pop(name, None)
            continue
        r = rows.get(name)
        judged = not trial.get("bad")
        if r is not None and _bad(r, auto):
            judged = False
            trial["bad"] = _bad(r, auto)
        if judged:
            trial.setdefault("after", []).append(score(r or {}))
        if len(trial.get("after") or []) >= int(auto["trial_intervals"]) or trial.get("bad"):
            base = float(trial.get("base") or 0)
            got = trial.get("after") or [0.0]
            gain = (sum(got) / len(got)) / base if base else 0.0
            slot = slot_for(name)
            prov = prov_for(name)
            _put(models, name, prov, slot)
            # A judged raise leaves a fresh streak behind: the next raise has
            # to earn its own two clean intervals, as the operator's rule did
            # (``good = 0`` beside every ``trial = None``). Without it the
            # continuation of the same streak raised again on the next
            # interval, so one pay judged 8 -> 12 -> 16 with nothing measured
            # for the second step.
            slot["clean"] = 0
            if gain < float(auto["pay"]):
                slot["cap"] = trial.get("from")
                holds[name] = now + float(auto["hold_s"])
                trial_notes[name] = (f"raise {trial.get('from')}->{trial.get('to')} gained "
                                     f"x{gain:.2f} (<{auto['pay']}), back to {trial.get('from')}")
            else:
                trial_notes[name] = (f"raise {trial.get('from')}->{trial.get('to')} "
                                     f"paid: x{gain:.2f}")
            trials.pop(name, None)
    # The notes the trial loop just wrote are the decision's own summary; the
    # per-model row carries its copy from ``per_model``. Two dicts, because one
    # ``pop`` during the row loop would drain the summary before it is read.
    per_model_notes = dict(trial_notes)
    decided_rows: list[dict] = []
    for model in sorted(rows):
        r = rows[model]
        prov = prov_for(model)
        slot = slot_for(model)
        hist = [float(x) for x in (slot.get("hist") or [])][-6:]
        cap = slot.get("cap")
        if cap is None:
            cap = cap_of(model, cfg, prov)
        if cap is None:
            cap = top
        cap = max(lo, min(int(cap), top))
        why = _bad(r, auto)
        live_n = int(r.get("live") or 0)
        action = "hold"
        held_until = float(holds.get(model) or 0)
        trial = trials.get(model)
        if model in shared:
            why = (f"live on {len(served_by[model])} providers "
                   f"({', '.join(sorted(served_by[model]))}): one row cannot say "
                   f"which refused, cap not decided")
            trials.pop(model, None)
            decided_rows.append(_decided_row(model, action, slot, cap, live_n, r,
                                             why, per_model_notes.pop(model, "")))
            continue
        if why:
            if live_n <= 0:
                # No member running: a cap is a bound on starts, and with none
                # of them there is nothing to lower it FOR. Reading it as
                # "lower to live minus a step" took a cap of 40 to 1 on a model
                # that had merely emptied (2026-12-05 review, P5).
                why = f"{why}; no member of {model} is live, cap {cap} held"
            elif cap > live_n:
                new = max(lo, live_n - _step(live_n))
                if new < cap:
                    slot["cap"] = new
                    action = "down"
                    why = f"{why}; cap {cap} -> {new} (live {live_n})"
                else:
                    why = f"{why}; cap {cap} already binds (live {live_n}); waiting"
            else:
                # A cap at or under the live count is binding: lowering it
                # again while nothing has ended is the 100 -> 4 defect.
                why = f"{why}; cap {cap} already binds (live {live_n}); waiting"
            slot["clean"] = 0
            trials.pop(model, None)
        elif _healthy(r, auto):
            # While a raise on this model is on trial the streak does not
            # run: the trial is the pending decision, and counting clean
            # intervals under it would queue a second raise nobody measured.
            on_trial = bool(trial)
            clean = 0 if on_trial else int(slot.get("clean") or 0) + 1
            slot["clean"] = clean
            if clean >= 2 and cap < top and not held_until > now and not on_trial:
                if not _binding(r, cap):
                    # Raising a cap nothing is pressing against is not a
                    # measured increase: it cannot pay and it drifts to max.
                    why = (f"healthy ({clean}); cap {cap} is not binding "
                           f"(live {live_n}), not raised")
                else:
                    to = min(top, cap + _step(cap))
                    # The baseline is the block of intervals ending with THIS
                    # one, the last that was measured under the old cap: the
                    # raise takes effect after this decision, so this
                    # interval's score is a "before" measurement and belongs in
                    # the baseline. Taking ``hist[-2:]`` alone left it out and
                    # reached one interval further back than the two the trial
                    # is judged over (2026-12-05 review).
                    back = max(0, int(auto["trial_intervals"]) - 1)
                    # ``hist[-0:]`` is the whole list: with one trial interval
                    # the baseline is this interval alone (review F5).
                    base_hist = (hist[-back:] if back else []) + [score(r)]
                    trials[model] = {"model": model, "from": cap, "to": to,
                                     "base": sum(base_hist) / len(base_hist),
                                     "after": []}
                    slot["cap"] = to
                    action = "up"
                    why = f"two clean intervals: +{to - cap} to {to} (ceiling {top})"
                    slot["clean"] = 0
            else:
                why = f"healthy ({clean}); cap {cap}"
        else:
            slot["clean"] = 0
            why = f"not bad, not clean; cap {cap}"
        slot["hist"] = (hist + [score(r)])[-6:]
        slot["last"] = why
        _put(models, model, prov, slot)
        decided_rows.append(_decided_row(model, action, slot, cap, live_n, r,
                                         why, per_model_notes.pop(model, "")))
    row = {"t": round(now, 1), "decision": "decide", "interval_s": every,
           "live": len(live), "models": decided_rows,
           "rate_limits": sum(r["rate_limits"] for r in rows.values()),
           "giveups": sum(r["giveups"] for r in rows.values())}
    if trial_notes:
        row["trial"] = "; ".join(f"{m}: {n}" for m, n in sorted(trial_notes.items()))
    # The pending trials and holds go into the audit row too: it is what a
    # torn state is rebuilt from, and a rebuild without them kept a raise
    # nobody judged and dropped a hold (second review of #1059, F4).
    row["trial_by_model"] = trials
    row["hold_by_model"] = holds
    _append(row)
    out = {"at": now, "models": models, "trial_by_model": trials,
           "hold_by_model": holds, "last": row}
    if unknown:
        out["corrupt"] = True
    _save(out)
    return dict(row)


def _decided_row(model: str, action: str, slot: dict, cap: int, live_n: int,
                 r: dict, why: str, trial_note: str = "") -> dict:
    """One model's line in the decision's row, carrying what produced it."""
    out = {"model": model, "action": action, "cap": slot.get("cap", cap),
           "cap_before": cap, "live": live_n,
           "rl_share": r["rl_share"], "calls": r["calls"],
           "requests": r.get("requests", 0), "retries": r.get("retries", 0),
           "stalls": r["stalls"], "zero_byte": r.get("zero_byte", 0),
           "giveups": r["giveups"],
           "finals": r["finals"], "what": why}
    if trial_note:
        out["trial"] = trial_note
    return out


# -- what a person can see ----------------------------------------------------------

def view(cfg: dict | None = None) -> dict:
    """The per-model picture: live, cap, refused share, give-ups, last decision.

    ``models`` is EVERY model with capacity state (a cap someone set, a cap a
    decision set, or a member running now), not the few ``SHOWN`` prints: the
    count beside the table is the population, so a reader can see that the
    display stopped short of it. ``decisions`` counts every row in the audit
    file for the same reason.
    """
    cfg = cfg if cfg is not None else wave.settings()
    auto = config(cfg)
    st = _load()
    state = st.get("models") if isinstance(st.get("models"), dict) else {}
    trials = st.get("trial_by_model") if isinstance(st.get("trial_by_model"), dict) else {}
    holds = st.get("hold_by_model") if isinstance(st.get("hold_by_model"), dict) else {}
    if isinstance(st.get("trial"), dict) and str(st["trial"].get("model") or ""):
        trials = dict(trials)
        trials.setdefault(str(st["trial"]["model"]), st["trial"])
    live: dict = {}
    provider_of: dict = {}
    for m in wave.live_members():
        model = str(m.get("model") or "")
        prov = str(m.get("provider") or "")
        if model:
            live[model] = live.get(model, 0) + 1
            if prov:
                provider_of.setdefault(model, prov)
    names = ({_split(k)[1] for k in state} | set(live) | set(person_caps(cfg)))
    rows = []
    for model in sorted(names):
        prov = provider_of.get(model, "")
        slot = _slot(state, model, prov)
        rows.append({"model": model, "provider": prov,
                     "live": live.get(model, 0),
                     "cap": cap_of(model, cfg, prov),
                     "person_cap": person_caps(cfg).get(model),
                     "siblings": siblings(model, cfg),
                     "trial": (trials.get(model) or {}).get("to"),
                     "hold_until": holds.get(model),
                     "last": slot.get("last") or ""})
    try:
        lines = audit_path().read_text(errors="replace").splitlines()
    except OSError:
        lines = []
    decisions = 0
    last: dict = {}
    for line in lines:
        line = line.strip()
        if not line:
            continue
        try:
            got = json.loads(line)
        except ValueError:
            continue
        if isinstance(got, dict):
            decisions += 1
            last = got
    # The last decision's per-model numbers are what a reader actually wants:
    # the cap on its own says nothing about why it is that number. ``stalls``
    # is one of them: it is the first of the three bad conditions the decision
    # tests, so a report that dropped it showed every column except the one
    # that moved the cap, and a reader could not check the reason against the
    # numbers that produced it.
    for r in rows:
        for d in last.get("models") or []:
            if isinstance(d, dict) and d.get("model") == r["model"]:
                r["rl_share"] = d.get("rl_share")
                r["stalls"] = d.get("stalls")
                r["giveups"] = d.get("giveups")
                r["calls"] = d.get("calls")
                r["zero_byte"] = d.get("zero_byte")
                r["last"] = d.get("what") or r["last"]
    return {"enabled": auto is not None, "min": (auto or {}).get("min"),
            "max": (auto or {}).get("max"),
            "interval_s": (auto or {}).get("interval_s"),
            "decisions": decisions, "models_total": len(rows),
            "models": rows, "shown": SHOWN,
            "last": st.get("last") or last}
