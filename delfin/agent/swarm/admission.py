"""Which model a swarm ROLE runs on, decided by measurement, not by a spec.

Measured 2026-12-03 over 168 packages: arms picked from a one-shot answer
benchmark committed in 10 % of their seats (``qwen3.8``) and 4 %
(``muse-spark``), while ``deepseek-v4.1-flash-at-hzdr`` arms committed in
84 %. The roster was a guess and every wave paid for it. Two things made it
invisible: ``compose.compose()`` copies each role's ``{provider, model}``
verbatim from whoever wrote the spec, so nothing ever compared an arm's
model with an arm's result; and two role specs could name ``"auto"`` and be
launched as a request for a model whose name is "auto".

This module is that comparison, and the admission that follows from it.

THE TABLE
    A JSON file -- ``agent.swarm.admission_table``, default
    ``<waves_root>/admission.json``, never a path inside the repository --
    with one row per (role, provider, model)::

        {
          "version": 1, "window_days": 14, "measured_at": "…",
          "arm":   [{"provider", "model", "resolved_id", "score", "n",
                     "empty_timeout_share", "measured_at"}, …],
          "integrator": [...], "lander": [...], "reviewer": [...], "fixer": [...],
          "admitted": {"arm": [...]}, "explore": {"arm": [...]}
        }

    ``admitted`` and ``explore`` are written by ``measure()`` as the record
    of what the rule decided AT MEASUREMENT TIME. They are not read back for
    the decision: ``admitted_rows()`` re-derives it from the rows, so a
    person who lowers ``n_min`` does not have to re-measure first.

WHY RESOLVED_ID
    ``alias-large`` became an alias serving ``qwen3.8`` on 2026-12-03,
    silently. A score belongs to the MODEL that produced it, so the table
    stores ``resolved_id`` -- the ``model`` field the provider answers with
    for a one-token probe at measurement time -- and a launch whose alias
    now resolves elsewhere is held (``alias-drift``), not run.

WHAT A SCORE IS
    Per role, per SEAT-HOUR -- never a commit count. A commit count rewards
    the arm that committed three times and whose work was dropped. The
    measures, and why each is the one that decides:

      arm         added stripped lines (>= 10 chars) of the arm's diff that
                  the package's integrator KEPT, per arm seat-hour. Credit
                  is capped per file so one generated blob cannot buy a
                  seat.
      integrator  its kept lines that reached the LANDED branch, minus the
                  lines the fixer had to change, per integrator seat-hour.
      lander      landed lines per lander seat-hour.
      reviewer    findings later confirmed by the fixer's changes, per
                  finding it raised. A ratio, not a rate: the question is
                  whether its findings were real, and seat-hours do not
                  make a false finding true.
      fixer       confirmed findings it closed, per fixer seat-hour.

    Rows of ``arm`` that ended EMPTY ON TIMEOUT count 0 in the average, not
    as a missing sample: an arm that produced nothing is the measurement.

ADMISSION
    ``n >= n_min`` (default 8) and ``score`` within 15 % of the role's best
    -> admitted. ``n < n_min`` -> ``unproven``, which is NOT ``bad``: too
    few seats is a reason to give the row a chance (see EXPLORATION), not a
    verdict against it. Below 50 % of the role's best, or 30 % or more of
    its arms empty by timeout in the window, -> ``demoted``.

NO TABLE
    Every model is admitted and the caller records a one-line notice. An
    installation that has measured nothing must behave exactly as it did
    before this module existed; that is a tested guarantee, not an
    aspiration (``test_no_table_composes_and_starts_as_the_base_did``).
"""
from __future__ import annotations

import json
import os
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

#: The roles a wave has, in the order a wave runs them.
ROLES = ("arm", "integrator", "lander", "reviewer", "fixer")

#: Rows: the share of a role's own passes that may be empty for the row to
#: stay admitted, and how far below the role's best a row may sit.
DEMOTE_SHARE = 0.5
ADMIT_WITHIN = 0.15
EMPTY_TIMEOUT_SHARE = 0.30
DEFAULT_N_MIN = 8

#: One seat in ten goes to the best row that is measured but still unproven,
#: so an unproven model earns its ``n`` instead of waiting for somebody to
#: hand it a wave. Never a lander or a fixer: those are one seat per wave
#: and a bad one costs the whole bundle.
EXPLORE_EVERY = 10
EXPLORE_ROLES = ("arm",)

#: What one arm may be credited for one file. A generated blob is 100,000
#: lines and none of them is the work that was kept.
CAP_PER_FILE = 300
#: A line shorter than this is a brace, a blank or an import: counting it
#: made a reformatting arm outrank an arm that wrote a feature.
MIN_LINE = 10

#: Directories whose lines say nothing about kept work: a member's own
#: report and evidence, and the throwaway experiments beside them.
SKIP_DIRS = ("scratch/", "test-evidence/", "experiments/")

#: How long a resolved alias is trusted before it is probed again, and how
#: many probes one pass may spend. The provider allows roughly 60 requests a
#: minute per model; a pass that probed every row would spend a wave's whole
#: allowance on bookkeeping.
PROBE_TTL_S = 3600.0
PROBES_PER_PASS = 1

_ROLES = set(ROLES)
_ARM = re.compile(r"-a\d+$")


class AdmissionError(ValueError):
    """An admission row, table or override cannot be used; the reason is prose."""


# -- roles ---------------------------------------------------------------------------

def role_of(tid: str) -> str:
    """The role a task id belongs to, from the id shapes ``compose`` produces.

    ``<pkg>-aN`` arm, ``<pkg>-int`` integrator, ``zz-land`` lander,
    ``zz-rev-*`` reviewer, ``zz-fix`` fixer, and ``""`` for anything else --
    a task list written by hand may hold ids this module has no opinion
    about, and an unknown role is never refused (it is simply not measured).

    The arm pattern is tried first: it is the only suffix that cannot be
    produced by another role's id, and a package may be named anything that
    does not start with ``zz-`` (``compose._validate_packages``).
    """
    t = str(tid or "").strip()
    if _ARM.search(t):
        return "arm"
    if t == "zz-land":
        return "lander"
    if t.startswith("zz-rev-"):
        return "reviewer"
    if t == "zz-fix":
        return "fixer"
    if t.endswith("-int"):
        return "integrator"
    return ""


# -- the table -----------------------------------------------------------------------

def table_path(cfg: dict | None = None) -> Path:
    """Where the table lives: ``agent.swarm.admission_table``, else
    ``<waves_root>/admission.json`` -- inside the swarm root, beside the run
    directories it is measured from, and never a path in a repository (a
    measurement of this host's models is not part of the code)."""
    from . import wave
    cfg = cfg or wave.settings()
    own = str(cfg.get("admission_table") or "").strip()
    if own:
        return Path(own).expanduser()
    return wave.root() / "admission.json"


def n_min(cfg: dict | None = None) -> int:
    from . import wave
    cfg = cfg or wave.settings()
    try:
        return int(cfg.get("admission_n_min") or DEFAULT_N_MIN)
    except (TypeError, ValueError):
        return DEFAULT_N_MIN


def load(path: Path | str | None = None, *, cfg: dict | None = None) -> dict | None:
    """The table, or ``None`` when there is none.

    ``None`` is a first-class answer and every caller treats it as "this
    installation has measured nothing": no admission, no exploration, no
    drift claim. A table that exists but cannot be READ raises -- a broken
    measurement silently read as "no measurement" would admit every model
    while a person believed the opposite.
    """
    p = Path(path) if path else table_path(cfg)
    try:
        raw = p.read_text()
    except FileNotFoundError:
        return None
    except OSError as exc:
        raise AdmissionError(f"the admission table {p} cannot be read ({exc})")
    try:
        table = json.loads(raw)
    except ValueError as exc:
        raise AdmissionError(f"the admission table {p} is not JSON ({exc})")
    if not isinstance(table, dict):
        raise AdmissionError(f"the admission table {p} must be a JSON object")
    return table


def rows(table: dict | None, role: str) -> list[dict]:
    """Every measured row of ``role``, best score first.

    Accepted spellings: the role's own key at the top level (what
    ``measure()`` writes), or ``table["roles"][role]``, because both were
    written by hand in the waves this replaced.
    """
    if not table:
        return []
    got = table.get(role)
    if got is None:
        got = (table.get("roles") or {}).get(role)
    if not isinstance(got, list):
        return []
    good = [r for r in got if isinstance(r, dict) and str(r.get("model") or "").strip()]
    return sorted(good, key=lambda r: float(r.get("score") or 0.0), reverse=True)


def _best_score(table: dict, role: str) -> float:
    return max((float(r.get("score") or 0.0) for r in rows(table, role)), default=0.0)


def _verdict(row: dict, role: str, table: dict, n_minimum: int) -> tuple[bool, str]:
    """One row against the rule: ``(ok, why)``."""
    model = str(row.get("model") or "")
    n = int(row.get("n") or 0)
    score = float(row.get("score") or 0.0)
    best = _best_score(table, role)
    share = float(row.get("empty_timeout_share") or 0.0)
    if n < n_minimum:
        return False, (f"unproven: {n} seat(s) measured, n_min is {n_minimum}"
                       + ("" if best <= 0 else
                          f" (the role's best is {best:.3g} per seat-hour)"))
    if share >= EMPTY_TIMEOUT_SHARE:
        return False, (f"demoted: {share:.0%} of its {n} arm(s) ended empty by "
                       f"timeout (the line is {EMPTY_TIMEOUT_SHARE:.0%})")
    if best > 0 and score < DEMOTE_SHARE * best:
        return False, (f"demoted: {score:.3g} per seat-hour is under "
                       f"{DEMOTE_SHARE:.0%} of the role's best ({best:.3g})")
    if best > 0 and score < (1.0 - ADMIT_WITHIN) * best:
        return False, (f"below the role's best: {score:.3g} is more than "
                       f"{ADMIT_WITHIN:.0%} under {best:.3g} per seat-hour")
    return True, (f"admitted: {score:.3g} per seat-hour over {n} seat(s)"
                  + ("" if best <= 0 else f", the role's best is {best:.3g}"))


def admitted_rows(table: dict | None, role: str, *,
                  n_minimum: int | None = None) -> list[dict]:
    """The rows of ``role`` this rule admits, best first."""
    if not table:
        return []
    minimum = n_min() if n_minimum is None else int(n_minimum)
    out = []
    for row in rows(table, role):
        ok, why = _verdict(row, role, table, minimum)
        if ok:
            out.append(dict(row, why=why))
    return out


def unproven_rows(table: dict | None, role: str, *,
                  n_minimum: int | None = None) -> list[dict]:
    """Measured rows that are not bad, only too few: the exploration pool."""
    if not table:
        return []
    minimum = n_min() if n_minimum is None else int(n_minimum)
    out = []
    for row in rows(table, role):
        if int(row.get("n") or 0) >= minimum:
            continue                       # measured enough: it is in or it is out
        if float(row.get("empty_timeout_share") or 0.0) >= EMPTY_TIMEOUT_SHARE:
            continue                       # empty by timeout is a verdict, not youth
        out.append(dict(row, why=f"unproven: only {int(row.get('n') or 0)} seat(s)"))
    return out


def admitted(role: str, provider: str, model: str, *,
             table: dict | None = None, table_loaded: bool = False,
             n_minimum: int | None = None) -> tuple[bool, str]:
    """Whether ``model`` of ``provider`` may fill ``role``: ``(ok, why)``.

    ``table_loaded`` says the caller already read the table, so a ``None``
    here means "there is none" instead of "go and look" -- without it a
    caller that found no table would re-read the file once per task.
    """
    if not table_loaded:
        table = load()
    if table is None:
        return True, ("no admission table yet: every model is admitted "
                      "(measure one with `delfin-agent swarm wave table --measure`)")
    if not role:
        return True, "no role for this task id: nothing to admit it for"
    if role not in _ROLES:
        return True, f"{role!r} is not a measured role: nothing to admit it for"
    mine = [r for r in rows(table, role)
            if str(r.get("model") or "") == str(model or "")
            and (not provider or not r.get("provider") or str(r.get("provider")) == str(provider))]
    if not mine:
        best = admitted_rows(table, role, n_minimum=n_minimum)
        named = (f"; the measured best is {best[0]['model']} "
                 f"({best[0].get('provider') or 'any provider'}, "
                 f"{float(best[0].get('score') or 0):.3g} per seat-hour)"
                 if best else "; no row of this role is admitted yet")
        return False, (f"{model} is not admitted: it has no measurement for the "
                       f"{role} role{named}")
    ok, why = _verdict(mine[0], role, table,
                       n_min() if n_minimum is None else int(n_minimum))
    return ok, f"{model}: {why}"


def best(role: str, *, table: dict | None = None, table_loaded: bool = False,
         caps: dict | None = None, family: str = "", exclude_family: str = "",
         n_minimum: int | None = None) -> dict | None:
    """The best admitted row of ``role`` that may actually be started.

    ``caps`` is ``agent.swarm.provider_caps``: a provider with a cap of zero
    has no room for a new role, so the next admitted row is taken instead --
    and the fallback is a MEASURED row, never "any model that fits". Both
    the family of the row and the family to avoid are honoured: a reviewer
    of the lander's family is not independent, and an auto-filled reviewer
    must not become one.
    """
    from .land import model_family
    for row in admitted_rows(table, role, n_minimum=n_minimum):
        prov = str(row.get("provider") or "")
        if caps and int((caps or {}).get(prov, 10 ** 6)) <= 0:
            continue
        fam = model_family(str(row.get("model") or ""))
        if family and fam and fam != family:
            continue
        if exclude_family and fam and fam == exclude_family:
            continue
        return row
    return None


def explorer(table: dict | None, role: str, seat: int, *,
             caps: dict | None = None, exclude_family: str = "",
             n_minimum: int | None = None) -> dict | None:
    """The row for arm ``seat`` when ``seat % 10 == 0``: the best unproven
    row, so a model earns its ``n`` instead of waiting to be handed a wave.

    ``None`` for every other seat, for a role exploration does not touch
    (a lander or a fixer is one seat a wave; a wrong one costs the bundle),
    and when nothing is unproven -- then the seat is a normal one.
    """
    if role not in EXPLORE_ROLES or seat % EXPLORE_EVERY or not table:
        return None
    from .land import model_family
    for row in unproven_rows(table, role, n_minimum=n_minimum):
        prov = str(row.get("provider") or "")
        if caps and int((caps or {}).get(prov, 10 ** 6)) <= 0:
            continue
        fam = model_family(str(row.get("model") or ""))
        if exclude_family and fam and fam == exclude_family:
            continue
        return row
    return None


# -- overrides -----------------------------------------------------------------------

_OVERRIDE_FIELDS = ("why", "evidence", "until")


def check_override(spec: dict, *, now: float | None = None) -> tuple[bool, str]:
    """Read a role spec's ``model_override``: ``(usable, why)``.

    An override is a person saying "run this unmeasured model, here is what
    I know, and here is when my word runs out". All three parts are
    required, and ``until`` in the past is an override that HAS run out: a
    standing permission nobody re-confirmed is how an unmeasured model
    becomes permanent.
    """
    raw = (spec or {}).get("model_override")
    if not raw:
        return False, "no model_override"
    if not isinstance(raw, dict):
        return False, "model_override must be an object {why, evidence, until}"
    missing = [k for k in _OVERRIDE_FIELDS if not str(raw.get(k) or "").strip()]
    if missing:
        return False, (f"model_override needs {', '.join(_OVERRIDE_FIELDS)} "
                       f"(missing {', '.join(missing)})")
    until = _until(raw["until"])
    if until is None:
        return False, (f"model_override's until must be a date or date-time "
                       f"a person can read (got {raw['until']!r})")
    if until <= (time.time() if now is None else float(now)):
        return False, (f"model_override has run out (until {raw['until']}); "
                       "confirm it again with a new date, or run an admitted model")
    return True, ""


def _until(value) -> float | None:
    """A date (``2026-12-31``) or a date-time, as epoch seconds; None if unreadable."""
    text = str(value or "").strip()
    if not text:
        return None
    for fmt in ("%Y-%m-%d", "%Y-%m-%dT%H:%M", "%Y-%m-%d %H:%M", "%Y-%m-%dT%H:%M:%S"):
        try:
            return time.mktime(time.strptime(text, fmt))
        except ValueError:
            continue
    return None


def override_of(spec: dict) -> dict:
    """The override as it goes onto a task: the three fields, nothing else."""
    raw = (spec or {}).get("model_override") or {}
    if not isinstance(raw, dict):
        return {}
    return {k: str(raw.get(k) or "") for k in _OVERRIDE_FIELDS if raw.get(k)}


# -- one role spec -----------------------------------------------------------------

AUTO = "auto"


def fill(role: str, spec: dict, *, table: dict | None = None,
         table_loaded: bool = False, caps: dict | None = None,
         seat: int = 0, exclude_family: str = "", run: str = "") -> dict:
    """One role spec, resolved: ``{provider, model}`` (+ ``model_override``).

    ``{"model": "auto"}`` and ``{}`` are the same request -- "whichever
    model is measured best for this role" -- and they are FILLED from the
    table. Without a table ``{}`` stays empty (the member takes the user's
    agent settings, exactly as before) and ``"auto"`` is refused by name,
    because the base would have launched a member asking a provider for a
    model called "auto".

    A NAMED model that is not admitted raises ``WaveError`` naming the
    measured best, unless the spec carries a usable ``model_override`` --
    which is then copied onto the task and recorded in the run's events.
    """
    from . import wave
    spec = dict(spec or {})
    if not table_loaded:
        table = load()
    model = str(spec.get("model") or "").strip()
    provider = str(spec.get("provider") or "").strip()
    if model and model != AUTO:
        ok, why = admitted(role, provider, model, table=table, table_loaded=True)
        if ok:
            return spec
        good, over = check_override(spec)
        if not good:
            raise wave.WaveError(
                f"refused: the {role} role names {model}, which is not admitted "
                f"for it -- {why}. {over + '.' if over != 'no model_override' else ''} "
                f"Run the model the table measures, or give the role a "
                f"model_override {{why, evidence, until}} saying why this one "
                f"should and for how long.")
        spec["model_override"] = override_of(spec)
        return spec
    # -- auto or empty ------------------------------------------------------------
    if table is None:
        if model == AUTO:
            raise wave.WaveError(
                f"refused: the {role} role asks for 'auto' but there is no "
                f"admission table ({table_path()}) to choose from. Measure one "
                f"with `delfin-agent swarm wave table --measure`, or name a model.")
        return spec
    row = (explorer(table, role, seat, caps=caps, exclude_family=exclude_family)
           or best(role, table=table, table_loaded=True, caps=caps,
                   exclude_family=exclude_family))
    if row is None:
        raise wave.WaveError(
            f"refused: the {role} role asks for 'auto' and no row of "
            f"{table_path()} is admitted for it"
            + (" under the provider caps" if caps else "")
            + ". Measure more seats, raise agent.swarm.admission_n_min, or "
              "name a model with a model_override {why, evidence, until}.")
    spec["provider"] = str(row.get("provider") or provider)
    spec["model"] = str(row["model"])
    return spec


# -- the launch gate ----------------------------------------------------------------

def gate(task: dict, *, table: dict | None = None, table_loaded: bool = False,
         prober: "Prober | None" = None) -> tuple[str, str]:
    """Why this task may not start, as ``(kind, reason)``; ``("", "")`` to go.

    The one question ``wave.start`` and ``wave.resume`` both ask, so a
    resume cannot go round a hold a start would honour. The kinds are the
    guard's own ``model_holds`` spelling plus two:

      ``not-admitted``  the task's model is not admitted for its role
      ``alias-drift``   the alias resolves to a different model than the one
                        the table measured
    """
    role = role_of(str(task.get("id") or ""))
    model = str(task.get("model") or "")
    if not role or not model:
        return "", ""
    if not table_loaded:
        table = load()
    if table is None:
        return "", ""
    ok, why = admitted(role, str(task.get("provider") or ""), model,
                       table=table, table_loaded=True)
    if not ok:
        good, _over = check_override(task)
        if not good:
            return "not-admitted", why
    drifted, detail = drift(task, table=table, table_loaded=True, prober=prober)
    if drifted:
        return "alias-drift", detail
    return "", ""


def drift(task: dict, *, table: dict | None = None, table_loaded: bool = False,
          prober: "Prober | None" = None) -> tuple[bool, str]:
    """Whether the task's alias now resolves to a model other than the one
    the table scored: ``(drifted, why)``.

    Only a KNOWN mismatch is drift. A probe that could not run (no key, no
    network, the pass's one probe spent) leaves the question open and the
    launch goes ahead: refusing every launch because a probe could not be
    made would stop every installation without a credential.
    """
    role = role_of(str(task.get("id") or ""))
    model = str(task.get("model") or "")
    provider = str(task.get("provider") or "")
    if not role or not model:
        return False, ""
    if not table_loaded:
        table = load()
    if table is None:
        return False, ""
    mine = [r for r in rows(table, role)
            if str(r.get("model") or "") == model
            and (not provider or not r.get("provider") or str(r.get("provider")) == provider)]
    expect = str((mine[0].get("resolved_id") if mine else "") or "")
    if not expect:
        return False, ""          # never measured with a resolved id: nothing to compare
    seen = (prober or Prober()).seen(provider, model)
    if not seen or seen == expect:
        return False, ""
    return True, (f"{model} on {provider or 'its provider'} resolves to {seen}, "
                  f"but the table scored {expect}: the alias changed model, so "
                  f"the row's {float(mine[0].get('score') or 0):.3g} per seat-hour "
                  f"belongs to {expect} and not to what would start here")


class Prober:
    """The resolved model behind an alias, cached, and one probe per pass.

    Blablador allows roughly 60 requests a minute per model. A wave with
    forty tasks that probed each task would spend the wave's allowance on
    bookkeeping, so a pass gets ``PROBES_PER_PASS`` probes and everything
    else reads the cache; a cache entry younger than ``PROBE_TTL_S`` is not
    probed again at all.
    """

    def __init__(self, *, budget: int | None = None, path: Path | None = None,
                 resolver=None, now: float | None = None):
        self.budget = PROBES_PER_PASS if budget is None else int(budget)
        self._path = path
        self._resolver = resolver
        self._now = now
        self._cache: dict | None = None

    # -- storage ---------------------------------------------------------------
    def _file(self) -> Path:
        return Path(self._path) if self._path else table_path().with_name(".alias_probe.json")

    def _read(self) -> dict:
        if self._cache is not None:
            return self._cache
        try:
            got = json.loads(self._file().read_text())
            self._cache = got if isinstance(got, dict) else {}
        except (OSError, ValueError):
            self._cache = {}
        return self._cache

    def _write(self) -> None:
        try:
            p = self._file()
            p.parent.mkdir(parents=True, exist_ok=True)
            tmp = p.with_name(f"{p.name}.{os.getpid()}.tmp")
            tmp.write_text(json.dumps(self._cache or {}))
            os.replace(tmp, p)
        except OSError:
            pass

    def _clock(self) -> float:
        return time.time() if self._now is None else float(self._now)

    # -- the question ----------------------------------------------------------
    def seen(self, provider: str, model: str) -> str:
        """The model the provider answers with for ``model``, or "" when unknown.

        An empty answer is "I could not tell", never "it is this one": the
        caller keeps its launch in that case.
        """
        if not model:
            return ""
        key = f"{provider}\x00{model}"
        cache = self._read()
        row = cache.get(key) or {}
        age = self._clock() - float(row.get("at") or 0.0)
        if row.get("resolved_id") and 0 <= age < PROBE_TTL_S:
            return str(row["resolved_id"])
        if self.budget <= 0:
            # Out of probes this pass: the stale answer is better than none,
            # and it is never presented as fresh.
            return str(row.get("resolved_id") or "")
        self.budget -= 1
        got = self.probe(provider, model)
        if not got:
            return str(row.get("resolved_id") or "")
        cache[key] = {"resolved_id": got, "at": self._clock()}
        self._write()
        return got

    def probe(self, provider: str, model: str) -> str:
        """One token to ``model``; the ``model`` field the answer carries.

        The seam: ``resolver`` replaces the network entirely, which is what
        a test uses and what keeps this module out of the credential store
        except in the one function below.
        """
        if self._resolver is not None:
            try:
                return str(self._resolver(provider, model) or "")
            except Exception:
                return ""
        return _probe_model(provider, model)


def _probe_model(provider: str, model: str, *, timeout_s: float = 30.0) -> str:
    """Ask the endpoint one token and read back which model answered.

    This is the measurement the alias drift check is made of, and it is the
    only place here that touches the network. Anything that goes wrong is
    "" -- an unanswered probe must never be read as a changed alias.
    """
    from .realrun import provider_endpoint
    base = provider_endpoint(provider)
    if not base:
        return ""
    try:
        from delfin.agent.credentials import load_credential
        from .realrun import PROVIDER_KEYS
        key = str(load_credential(PROVIDER_KEYS.get(str(provider), "")) or "")
    except Exception:
        key = ""
    if not key:
        return ""
    body = json.dumps({"model": model,
                       "messages": [{"role": "user", "content": "hi"}],
                       "max_tokens": 1, "stream": False}).encode()
    request = urllib.request.Request(
        base.rstrip("/") + "/chat/completions", data=body,
        headers={"Authorization": f"Bearer {key}",
                 "Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(request, timeout=timeout_s) as answer:
            data = json.loads(answer.read() or b"{}")
    except (urllib.error.URLError, OSError, ValueError):
        return ""
    got = data.get("model") if isinstance(data, dict) else ""
    return str(got or "")


# -- measurement -------------------------------------------------------------------

def _safe(repo, *args: str) -> str:
    from delfin.agent import safe_git
    return safe_git.out(str(repo), *args)


def branch_base(repo, branch: str, main: str = "main") -> str:
    """The commit a branch's work starts at, on the FIRST-PARENT line.

    A merge commit's other parent would make an already-merged wave look
    like it changed nothing (or everything), so only first parents are
    walked. Returns "" when the branch and ``main`` share no first-parent
    commit -- a branch from somewhere else is not measurable here.
    """
    if not branch:
        return ""
    trunk = set(_safe(repo, "rev-list", "--first-parent", main).split())
    if not trunk:
        return ""
    for sha in _safe(repo, "rev-list", "--first-parent", branch).split():
        if sha in trunk:
            return sha
    return ""


def added_lines(repo, base: str, tip: str) -> dict[str, set[str]]:
    """The added, stripped, long-enough lines of ``base..tip``, per file.

    Parsed from ``git diff -U0``: with no context there is no ``+`` line
    that is not an addition, which is what makes the count a count. Files
    under ``SKIP_DIRS`` (a member's own report and evidence) contribute
    nothing to a score about kept WORK.
    """
    if not base or not tip:
        return {}
    text = _safe(repo, "diff", "-U0", "--no-color", "--no-textconv",
                 "--diff-merges=first-parent", f"{base}...{tip}")
    out: dict[str, set[str]] = {}
    current = ""
    for line in text.splitlines():
        if line.startswith("+++ b/"):
            current = line[6:].strip()
            continue
        if not line.startswith("+") or line.startswith("+++"):
            continue
        if not current or current.startswith(SKIP_DIRS):
            continue
        body = line[1:].strip()
        if len(body) < MIN_LINE:
            continue
        out.setdefault(current, set()).add(body)
    return out


def removed_lines(repo, base: str, tip: str) -> dict[str, set[str]]:
    """The removed lines of ``base..tip``, per file -- what the fixer changed."""
    if not base or not tip:
        return {}
    text = _safe(repo, "diff", "-U0", "--no-color", "--no-textconv",
                 "--diff-merges=first-parent", f"{base}...{tip}")
    out: dict[str, set[str]] = {}
    current = ""
    for line in text.splitlines():
        if line.startswith("--- a/"):
            current = line[6:].strip()
            continue
        if not line.startswith("-") or line.startswith("---"):
            continue
        if not current or current.startswith(SKIP_DIRS):
            continue
        body = line[1:].strip()
        if len(body) < MIN_LINE:
            continue
        out.setdefault(current, set()).add(body)
    return out


def credit(own: dict[str, set[str]], kept: dict[str, set[str]]) -> int:
    """How many of ``own``'s lines appear in ``kept``, per file capped.

    The cap is per FILE and it is the whole reason an arm cannot farm this
    measure: one 100,000-line generated file that the integrator kept is one
    file's worth of credit, not a wave's.
    """
    total = 0
    for path, lines in own.items():
        overlap = len(lines & (kept.get(path) or set()))
        total += min(overlap, CAP_PER_FILE)
    return total


def _seat_hours(state_entry: dict, run_dir: Path, tid: str) -> float:
    """How long a member held its seat, in hours (at least one minute).

    ``started`` to the later of its log's last write and its ``.final``
    mark: a member's seat ends when it stops writing, which is what the run
    recorded. A minimum of a minute keeps a member that died at once from
    dividing by zero and taking a whole role's average with it.
    """
    try:
        began = float(state_entry.get("started") or 0.0)
    except (TypeError, ValueError):
        return 0.0
    if not began:
        return 0.0
    ends = []
    for p in (Path(str(state_entry.get("log") or run_dir / f"{tid}.log")),
              run_dir / f"{tid}.final"):
        try:
            ends.append(p.stat().st_mtime)
        except OSError:
            continue
    end = max(ends) if ends else began
    return max(end - began, 60.0) / 3600.0


def _review_counts(worktree: Path) -> tuple[int, int]:
    """``(confirmed, raised)`` findings in a reviewer's REVIEW.md.

    Read through ``member_files``: a reviewer's worktree is a member's, and
    nothing here may reach into one by a plain path. A findings table row
    counts as raised; a row whose status names a fix, a change or a patch
    counts as confirmed -- the fixer's own record is the confirmation.
    """
    from . import member_files
    try:
        text = member_files.read_text(worktree, "scratch/REVIEW.md", limit=1 << 20)
    except (OSError, ValueError):
        return 0, 0
    raised = confirmed = 0
    for line in text.splitlines():
        if not line.lstrip().startswith("|"):
            continue
        cells = [c.strip().lower() for c in line.strip().strip("|").split("|")]
        if len(cells) < 3 or set("".join(cells)) <= set("-: "):
            continue
        raised += 1
        if any(w in " ".join(cells) for w in ("fixed", "changed", "patch", "done")):
            confirmed += 1
    return confirmed, raised


def measure(root: Path | str | None = None, *, days: int = 14,
            now: float | None = None) -> dict:
    """Build the table from the run directories: one row per role and model.

    Read-only, and bounded to the last ``days`` days. Every number is a
    per-seat-hour figure; see the module docstring for what each role's
    numerator is and why it is not a commit count.
    """
    from . import wave
    base_root = Path(root) if root else wave.root()
    clock = time.time() if now is None else float(now)
    since = clock - days * 86400.0
    # role -> (provider, model) -> {"kept": int, "hours": float, "n": int, "empty": int}
    acc: dict[str, dict[tuple[str, str], dict]] = {r: {} for r in ROLES}
    resolved: dict[tuple[str, str], str] = {}

    for run in _runs_under(base_root):
        d = base_root / run
        try:
            tasks = json.loads((d / "tasks.json").read_text())
            st = json.loads((d / "state.json").read_text())
        except (OSError, ValueError):
            continue
        agents = st.get("agents") or {}
        repo = str(st.get("repo") or "")
        by_id = {str(t.get("id") or ""): t for t in tasks if isinstance(t, dict)}
        # The run's own branches, once per run: the diff of each is walked a
        # few times and a git call per task would be a git call per task.
        base_of: dict[str, str] = {}
        landed_branch = f"wave/{run}/zz-land"
        landed_base = branch_base(repo, landed_branch) if repo else ""
        landed = added_lines(repo, landed_base, landed_branch) if landed_base else {}
        fixer_branch = f"wave/{run}/zz-fix"
        fixer_base = branch_base(repo, fixer_branch) if repo else ""
        fixer_cut = removed_lines(repo, fixer_base, fixer_branch) if fixer_base else {}

        for tid, a in agents.items():
            task = by_id.get(tid) or (a.get("task") or {})
            role = role_of(tid)
            model = str(task.get("model") or "")
            provider = str(task.get("provider") or "")
            if not role or not model:
                continue
            hours = _seat_hours(a, d, tid)
            if hours <= 0:
                continue
            try:
                ended_at = max(float(a.get("started") or 0.0),
                               Path(str(a.get("log") or d / f"{tid}.log")).stat().st_mtime)
            except OSError:
                ended_at = float(a.get("started") or 0.0)
            if ended_at and ended_at < since:
                continue                     # outside the window
            row = acc[role].setdefault((provider, model),
                                       {"kept": 0, "hours": 0.0, "n": 0, "empty": 0})
            row["n"] += 1
            row["hours"] += hours
            row["resolved_id"] = row.get("resolved_id") or ""

            if role == "arm":
                kept, lines = _arm_credit(repo, run, tid, landed, base_of)
                row["kept"] += kept
                if kept == 0 and _empty_by_timeout(d, tid, a):
                    row["empty"] += 1
            elif role == "integrator":
                kept = _integrator_credit(repo, run, tid, landed, fixer_cut, base_of)
                row["kept"] += kept
            elif role == "lander":
                row["kept"] += sum(len(v) for v in landed.values())
            elif role == "reviewer":
                confirmed, raised = _review_counts(Path(str(a.get("worktree") or "")))
                row["kept"] += confirmed
                row["raised"] = int(row.get("raised") or 0) + raised
            elif role == "fixer":
                row["kept"] += _fixer_credit(repo, run, tid, fixer_cut, base_of)

    table: dict = {"version": 1, "window_days": int(days),
                   "measured_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
                   "root": str(base_root), "n_min": n_min()}
    probed = Prober()
    for role in ROLES:
        out = []
        for (provider, model), row in sorted(acc[role].items()):
            n = int(row["n"])
            hours = float(row["hours"]) or 1e-9
            score = float(row["kept"]) / hours
            if role == "reviewer":
                raised = int(row.get("raised") or 0)
                # A ratio, and only when it has a denominator: a reviewer that
                # raised nothing has no confirmed share, and inventing one
                # (0/0 = 1) would admit a reviewer that found nothing.
                score = (float(row["kept"]) / raised) if raised else 0.0
            resolved_id = probed.seen(provider, model)
            resolved[(provider, model)] = resolved_id
            entry = {"provider": provider, "model": model,
                     "resolved_id": resolved_id,
                     "score": round(score, 4), "n": n,
                     "seat_hours": round(hours, 3),
                     "kept": int(row["kept"]),
                     "measured_at": time.strftime("%Y-%m-%dT%H:%M:%S")}
            if role == "arm":
                entry["empty_timeout_share"] = round(int(row["empty"]) / n, 4) if n else 0.0
            out.append(entry)
        table[role] = sorted(out, key=lambda r: r["score"], reverse=True)
    table["admitted"] = {r: [dict(row) for row in admitted_rows(table, r)]
                         for r in ROLES if table.get(r)}
    table["explore"] = {r: [dict(row) for row in unproven_rows(table, r)]
                        for r in EXPLORE_ROLES if table.get(r)}
    return table


def _runs_under(base_root: Path) -> list[str]:
    try:
        return sorted((p.name for p in base_root.iterdir()
                       if (p / "state.json").exists() and p.is_dir()))
    except OSError:
        return []


def _empty_by_timeout(run_dir: Path, tid: str, entry: dict) -> bool:
    """Whether this member ended with nothing, by its time running out.

    Both halves are needed. An arm that ended empty because it was stopped
    by a person, or because its endpoint died, is a different fact and does
    not count against the model here.
    """
    if (run_dir / f"{tid}.final").exists():
        return False
    res = {}
    try:
        from .wave import _last_result
        res = _last_result(Path(str(entry.get("log") or run_dir / f"{tid}.log")))
    except Exception:
        res = {}
    reason = str(res.get("stop_reason") or "")
    return reason in ("timeout", "max_turns", "ceiling", "") or "turn" in reason


def _base_of(repo: str, branch: str, cache: dict) -> str:
    if branch not in cache:
        cache[branch] = branch_base(repo, branch) if repo else ""
    return cache[branch]


def _arm_credit(repo: str, run: str, tid: str, landed: dict,
                cache: dict) -> tuple[int, dict]:
    """An arm's kept lines, and its own added lines (for the caller's count).

    The integrator is the judge: a line the arm added that the package's
    integrator branch also adds is work that was KEPT. A rule that read the
    arm's own diff would score an arm for writing and never for being taken.
    """
    branch = f"wave/{run}/{tid}"
    base = _base_of(repo, branch, cache)
    own = added_lines(repo, base, branch) if base else {}
    if not own:
        return 0, own
    pkg = tid.rsplit("-a", 1)[0]
    int_branch = f"wave/{run}/{pkg}-int"
    int_base = _base_of(repo, int_branch, cache)
    kept = added_lines(repo, int_base, int_branch) if int_base else {}
    return credit(own, kept), own


def _integrator_credit(repo: str, run: str, tid: str, landed: dict,
                       fixer_cut: dict, cache: dict) -> int:
    """The integrator's lines that reached the landed branch, minus what the
    fixer had to change: work that needed a second pass is worth less, and
    a fixer's edit is the measurement of how much."""
    branch = f"wave/{run}/{tid}"
    base = _base_of(repo, branch, cache)
    own = added_lines(repo, base, branch) if base else {}
    if not own:
        return 0
    reached = landed or {}
    total = credit(own, reached)
    if fixer_cut:
        total -= credit(own, fixer_cut)
    return max(total, 0)


def _fixer_credit(repo: str, run: str, tid: str, fixer_cut: dict,
                  cache: dict) -> int:
    branch = f"wave/{run}/{tid}"
    base = _base_of(repo, branch, cache)
    own = added_lines(repo, base, branch) if base else {}
    return sum(len(v) for v in own.values()) if own else 0


# -- printing ----------------------------------------------------------------------

def render(table: dict | None, *, limit: int = 20) -> str:
    """The table as a person reads it: one block per role, best first.

    ``limit`` bounds each role's block, and the last line of a block says
    how many rows it left out -- a truncated table that does not say so
    reads as a complete one.
    """
    if table is None:
        return (f"no admission table at {table_path()}: every model is admitted. "
                "Build one with `delfin-agent swarm wave table --measure`.")
    lines = [f"admission table {table_path()}",
             f"measured {table.get('measured_at') or '?'} over "
             f"{table.get('window_days') or '?'} days; n_min {table.get('n_min') or n_min()}"]
    for role in ROLES:
        got = rows(table, role)
        if not got:
            continue
        lines.append("")
        lines.append(f"{role}:")
        dropped = max(0, len(got) - limit)
        for row in got[:limit]:
            ok, why = _verdict(row, role, table, n_min())
            flag = "admit" if ok else ("unproven" if str(why).startswith("unproven")
                                       else "demoted")
            resolved = row.get("resolved_id") or "?"
            lines.append(f"  {flag:<9} {row.get('provider') or '?':<12} "
                         f"{row['model']:<34} {float(row.get('score') or 0):>9.3g}"
                         f" /seat-h  n={int(row.get('n') or 0):<3} resolves {resolved}")
        if dropped:
            lines.append(f"  ... and {dropped} more row(s) not shown (--limit raises it)")
    return "\n".join(lines)


def save(table: dict, path: Path | str | None = None) -> Path:
    """Write the table atomically and return where it went."""
    p = Path(path) if path else table_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{p.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(table, indent=1))
    os.replace(tmp, p)
    return p
