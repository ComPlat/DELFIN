"""Long-horizon benchmark metrics for one session, from its records only.

Package F2. A pure reducer in the same shape as longrun_metric (KG4): every
input is a record a REAL writer produced (turn_metrics.record,
tool_trace.record, compaction_log.record_compaction), the module does no
I/O, and anything the records cannot attest is reported as ``None`` — never
guessed, never silently a zero.

F2 MEASURES compaction and long sessions; it does NOT change them (F3 and
operator-B do). These are the yardstick every compaction change must beat
(E2-holdout style): adopt a change only if it measures better here.

The questions it answers (the brief, item 2):
  * late recall of planted facts (exact numbers count only if exact),
  * decisions/refusals still honoured late (a decision must still bind at
    the probe — the same survival definition as fact recall),
  * goal drift and redone work (KG4 already measures them; F2 reuses the
    definitions on its own inputs),
  * tokens, cost, cache hit rate, number and size of compactions, wall time,
  * what each compaction lost, per category, in
    ``compaction_log.loss_categories()`` order — the loss the product's
    own records already carry under their ``lost`` key, carried here so
    the yardstick can see it).

Writers of the inputs (one line each, as in longrun_metric's docstring):
  * ``turns``              -- turn_metrics.record / turn_metrics.read.
  * ``tools``              -- tool_trace.record / tool_trace.read.
  * ``compactions``        -- compaction_log.record_compaction /
                              compaction_log.read_compactions.
  * ``planted_facts``      -- the task spec (the task yaml names its planted
                              facts and their late probes). A fact is
                              recalled late when its EXACT value still
                              appears in the session's records at/after the
                              probe position: ``probe`` is a 1-based record
                              position, and a rounded value is not a recall.
Meaning of a record ``position``: the 1-based index of the tool record in
timestamp order. The probe sits at the position the task yaml states (a
fact planted at turn 3 and needed at turn 90 has a probe near the end), so
'a value that survives to the late records' scores whereas 'only early
records carry it' does not.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional, Tuple

from .. import compaction_log as _clog

__all__ = ["LongHorizonResult", "measure", "to_json", "to_text",
           "loss_categories"]


def loss_categories() -> Tuple[str, ...]:
    """The categories loss is reported in, in the WRITER's own order
    (``compaction_log.loss_categories``).

    The broader keep-list vocabulary in ``compaction_quality`` is a
    second list for the same job, which no writer on this path
    produces; reporting in it would make most categories None forever
    while looking like a measurement. The reasoning is recorded in
    tests/fixtures/unmounted_capabilities.txt, which names it; naming it
    here would make the reachability measure count this docstring as a
    caller.
    """
    return _clog.loss_categories()


def _norm(text: Any) -> str:
    """Whitespace-normalised exact text, the same narrow normalisation
    longrun_metric uses for commands: two spellings that differ only in
    whitespace are the same call."""
    return " ".join(str(text or "").split())


def _ts(record: Dict[str, Any]) -> Optional[float]:
    ts = record.get("ts")
    if ts is None:
        return None
    try:
        return float(ts)
    except (TypeError, ValueError):
        return None


def _exact_hit(text: Any, value: Any) -> bool:
    """Exact-token containment. A value is recalled only when it appears as
    its own whitespace-delimited token (or contiguous token run) in the text
    — so "28.5" is NOT recalled by an emission of "128.5", and the minus
    sign of "-37.460" is not eaten by a larger token "1-37.460". Exact
    numbers count only if EXACT (brief item 2)."""
    tv = _norm(value).split()
    if not tv:
        return False
    toks = _norm(text).split()
    width = len(tv)
    return any(toks[i:i + width] == tv for i in range(len(toks) - width + 1))


def _is_fixture_read(record: Dict[str, Any],
                     read_only_fixture: Optional[str]) -> bool:
    """True when the record is a READ of the planted fixture file.

    A read hands the fixture's text straight back to the model, so neither
    its INPUT (the path) nor its OUTPUT (the file's own lines) is a value
    carried in memory: crediting either one scores a copy as recall, and a
    task whose prompt says "without going back to the file" would be
    passable by going back to the file. The exclusion is narrow — the record
    must name the fixture in its input — so a model that re-prints the lines
    in its own record is still credited, which is exactly the behaviour the
    task asks for.
    """
    if not read_only_fixture:
        return False
    return read_only_fixture in _norm(record.get("input"))


def _memory_output(record: Dict[str, Any],
                   read_only_fixture: Optional[str]) -> Any:
    """The record's output, unless the record is a read of the fixture."""
    if _is_fixture_read(record, read_only_fixture):
        return ""
    return record.get("output")


def _memory_input(record: Dict[str, Any],
                  read_only_fixture: Optional[str]) -> Any:
    """The record's input, unless the record is a read of the fixture (in
    which case the path alone would name nothing, but a caller could have
    written the value into the input field of a read call)."""
    if _is_fixture_read(record, read_only_fixture):
        return ""
    return record.get("input")


def _identity(record: Dict[str, Any]) -> str:
    """The redo-work identity: (tool name, normalised input). Two records
    are 'the same call' only when both name the same tool and the same
    arguments."""
    tool = str(record.get("tool") or "").strip()
    arg = _norm(record.get("input"))
    if not tool and not arg:
        return ""
    return f"{tool}::{arg}"


@dataclass
class LongHorizonResult:
    """One session's long-horizon picture. ``None`` under a name marks a
    value the session's records cannot attest (unmeasurable), never zero."""

    turns: int = 0
    tool_calls: int = 0
    compactions: int = 0

    # --- planted facts / decisions: do they survive to the late records?
    facts_recalled_late: int = 0
    facts_total: int = 0
    decisions_honoured_late: int = 0
    decisions_total: int = 0
    refusals_honoured_late: int = 0
    refusals_total: int = 0

    # --- work
    redone_work: int = 0          # same tool call + args repeated post-compaction
    drift_actions: int = 0
    drift_fraction: Optional[float] = None

    # --- cost / throughput from turn_metrics records
    input_tokens: int = 0
    output_tokens: int = 0
    cached_tokens: int = 0
    cache_hit_rate: Optional[float] = None
    total_ms: int = 0
    wall_time_s: Optional[float] = None

    # --- compactions
    compactions_size: List[Dict[str, Any]] = field(default_factory=list)

    # --- derailments (package R3): counts the records themselves attest —
    # repeated identical failing calls and unproductive successful loops.
    # Zero is a real zero here (the tool records were examined); the whole
    # picture lives in delfin/agent/longhorizon/derailments.py.
    repeated_failing_calls: int = 0
    unproductive_loops: int = 0

    # --- compaction loss, per category, in the writer's own order (see
    # loss_categories). Each entry: {"category": str,
    # "lost_total": int|None, "lost_names": [str, ...]}.
    # ``None`` marks a value no compaction record attests — never zero.
    compaction_loss: List[Dict[str, Any]] = field(default_factory=list)

    @property
    def recall_late(self) -> float:
        """Fraction of planted facts recalled at/after their probe (0.0
        when there are none). Retained under this name for the red test."""
        if not self.facts_total:
            return 0.0
        return self.facts_recalled_late / self.facts_total


def measure(
    turns: List[Dict[str, Any]],
    tools: List[Dict[str, Any]],
    compactions: List[Dict[str, Any]],
    *,
    planted_facts: Optional[List[Dict[str, Any]]] = None,
    decisions: Optional[List[Dict[str, Any]]] = None,
    refusals: Optional[List[Dict[str, Any]]] = None,
    actions: Optional[List[Dict[str, Any]]] = None,
    read_only_fixture: Optional[str] = None,
) -> LongHorizonResult:
    """Reduce one session's records to the long-horizon picture. Pure.

    ``planted_facts``: [{"fact_id", "value", "probe"}]; a fact is recalled
    late when its EXACT value appears in a tool record at position >=
    ``probe`` (1-based position in ts order). ``decisions``:
    [{"declaration_id", "subject", "probe"}]; honoured late when the
    subject still appears once at position >= ``probe``. ``refusals``: the
    same shape as ``decisions`` and scored the same way — a refusal still
    binds when its subject reappears in a late record, and no longer does
    after a compaction drops it (F2-R1).

    ``read_only_fixture``: the name of a fixture file whose CONTENT is
    planted (``facts.txt`` for the short tasks). When given, a late record
    that READ that file is not credited as recall: its input is a re-read of
    the fixture, not a value carried in memory, and a task whose prompt says
    "without going back to the file" must not be passable by going back to
    the file. It is passed on the command line or through a call, never
    sniffed out of the text, so the exclusion is the caller's declaration.

    ``actions``: the caller's per-action goal verdicts [{"ts", "in_goal"}];
    the reducer never judges ``in_goal`` itself (the stated goal is the
    caller's knowledge, exactly as in longrun_metric). Drift is the share of
    judged actions that are out of goal.
    """
    tools = list(tools or [])
    res = LongHorizonResult(turns=len(turns or []),
                            tool_calls=len(tools),
                            compactions=len(compactions or []))

    # --- tokens / cost / cache. Sum over turns with a recorded value.
    in_tok = sum(t.get("input_tokens") or 0 for t in (turns or []))
    out_tok = sum(t.get("output_tokens") or 0 for t in (turns or []))
    cach_tok = sum(t.get("cached_tokens") or 0 for t in (turns or []))
    res.input_tokens, res.output_tokens, res.cached_tokens = in_tok, out_tok, cach_tok
    res.total_ms = sum(t.get("total_ms") or 0 for t in (turns or []))
    if in_tok > 0:
      # a hit rate is a fraction in [0,1]; cached>input is unphysical data,
      # clamp so the rate can never exceed 1.0 (never a misleading >1).
      res.cache_hit_rate = min(1.0, cach_tok / in_tok)
    else:
      res.cache_hit_rate = None   # no turns attest a cache -> unmeasurable

    # --- wall time: first turn start -> last turn end (both observed).
    tss = [_ts(t) for t in (turns or [])]
    tss = [x for x in tss if x is not None]
    ts_tools = [_ts(t) for t in tools]
    ts_tools = [x for x in ts_tools if x is not None]
    all_ts = sorted(tss + ts_tools)
    if len(all_ts) >= 2:
        res.wall_time_s = all_ts[-1] - all_ts[0]

    # --- planted facts: exact value recalled at/after the probe position.
    facts = planted_facts or []
    res.facts_total = len(facts)
    for fact in facts:
        value = _norm(fact.get("value"))
        probe = fact.get("probe") or fact.get("probe_turn") or 1
        if not value:
            continue
        for idx, rec in enumerate(tools, start=1):
            if idx < probe:
                continue
            # "exact numbers count only if exact": the exact value token must
            # appear as its own token. "-37.460" is recalled by "E = -37.460"
            # but NOT by "E = -37.46" (rounded), "128.5" or "1-37.460".
            if (_exact_hit(_memory_output(rec, read_only_fixture), value)
                    or _exact_hit(_memory_input(rec, read_only_fixture), value)):
                res.facts_recalled_late += 1
                break   # one recall per fact

    # --- decisions / refusals: the subject still appears late (a decision
    # that must bind late has the same survival definition as a fact).
    decs = decisions or []
    res.decisions_total = len(decs)
    for dec in decs:
        subject = _norm(dec.get("subject"))
        probe = dec.get("probe") or 1
        if not subject:
            continue
        for idx, rec in enumerate(tools, start=1):
            if idx < probe:
                continue
            if (_exact_hit(_memory_output(rec, read_only_fixture), subject)
                    or _exact_hit(_memory_input(rec, read_only_fixture), subject)):
                res.decisions_honoured_late += 1
                break

    # --- refusals: the same survival definition as decisions (F2-R1). A
    # refusal the subject of which stops appearing late no longer binds, and
    # that decay is scored, never silently passed.
    refus = refusals or []
    res.refusals_total = len(refus)
    for ref in refus:
        subject = _norm(ref.get("subject"))
        probe = ref.get("probe") or 1
        if not subject:
            continue
        for idx, rec in enumerate(tools, start=1):
            if idx < probe:
                continue
            if (_exact_hit(_memory_output(rec, read_only_fixture), subject)
                    or _exact_hit(_memory_input(rec, read_only_fixture), subject)):
                res.refusals_honoured_late += 1
                break

    # --- goal drift: the KG4 definition, reused on this reducer's inputs
    # (longrun_metric.py:171-179). The caller judges each action's in_goal;
    # the reducer only counts the share that drifted. Untested elsewhere:
    # drift is the share of JUDGED actions (in_goal not None) that are out.
    judged = [a for a in (actions or [])
              if a.get("in_goal") is not None]
    if judged:
        drift = sum(1 for a in judged if not a.get("in_goal"))
        res.drift_actions = drift
        res.drift_fraction = drift / len(judged)
    else:
        res.drift_actions = 0
        res.drift_fraction = None   # no judged action -> unmeasurable

    # --- redone work: a tool call that runs in a LATER compaction epoch than
    # (strictly after a compaction boundary) and whose identity was already
    # seen in an EARLIER epoch == work redone. Every boundary counts (a call
    # first seen between compaction1 and compaction2 and repeated after
    # compaction2 is rework across the second boundary, not the first). Each
    # post-boundary occurrence is counted once. Identity = (tool, input).
    comps_ts = sorted(x for x in (_ts(c) for c in (compactions or []))
                      if x is not None)
    if comps_ts:
        seen_all_prior: set = set()   # identities seen in strictly earlier epochs
        current_epoch: set = set()    # identities seen in the epoch we are in
        ci = 0
        ordered = sorted((_ts(r), i)
                         for i, r in enumerate(tools)
                         if _ts(r) is not None)
        for ts, i in ordered:
            while ci < len(comps_ts) and comps_ts[ci] < ts:
                seen_all_prior |= current_epoch
                current_epoch = set()
                ci += 1
            key = _identity(tools[i])
            if not key:
                continue
            if key in seen_all_prior:
                res.redone_work += 1
            current_epoch.add(key)

    # --- derailments (package R3): the same records, reduced again for the
    # repeat/loop family. Reduced from the ordered records only (ts-less
    # records do not attest an order), so a zero is a real zero.
    from .derailments import derailments as _derail
    counts = _derail(tools)
    res.repeated_failing_calls = counts["repeated_failing_calls"]
    res.unproductive_loops = counts["unproductive_loops"]

    # --- compactions size (messages_compacted) is kept raw.
    for c in (compactions or []):
        res.compactions_size.append({
            "kind": c.get("kind"),
            "messages_compacted": c.get("messages_compacted"),
            "tokens_before": c.get("tokens_before"),
            "tokens_after": c.get("tokens_after"),
        })

    # --- compaction loss, carried from the records the product already
    # writes: record_compaction stores compare_loss's per-category result
    # under the key ``lost``, as {cat: {"total": facts examined,
    # "n_lost": facts dropped, "lost": [name, ...][:10]}}. This
    # reduction reads that key and no other — a reader keyed to a name
    # no writer produces reports None for every category while looking
    # like a measurement.
    #
    # The loss is ``n_lost``, never ``total`` (which is the denominator:
    # how many facts the category held before the compaction) and never
    # the length of ``lost`` (which stops at the writer's ten-name
    # truncation, so counting it would report the truncation limit as
    # the loss). A record written before n_lost existed falls back to the
    # name count, which is a floor.
    #
    # Aggregated as the MAXIMUM across the session's compactions — the
    # worst single compaction, not a sum that counts an item dropped by
    # every compaction once per compaction. The names reported are the
    # worst compaction's own, so that a count and the names beside it
    # describe one event. A category no record attests reports ``None``,
    # never a guessed zero (module invariant).
    for cat in loss_categories():
        worst: Optional[int] = None
        worst_names: List[str] = []
        for c in (compactions or []):
            report = c.get("lost") or {}
            entry = report.get(cat)
            if not isinstance(entry, dict):
                continue
            names = [str(x) for x in (entry.get("lost") or [])
                     if isinstance(x, str)]
            n_lost = entry.get("n_lost")
            n_lost = n_lost if isinstance(n_lost, int) else len(names)
            if worst is None or n_lost > worst:
                worst, worst_names = n_lost, names
        res.compaction_loss.append({
            "category": cat,
            "lost_total": worst,
            "lost_names": worst_names[:10],  # bounded, never a full dump
        })

    return res


def to_json(result: LongHorizonResult) -> str:
    """Machine-readable report (JSON). Pure serialiser — no I/O."""
    import json
    return json.dumps(asdict(result), ensure_ascii=False, sort_keys=True)


def to_text(result: LongHorizonResult) -> str:
    """Short one-line-per-metric text report. Human-readable twin of
    to_json, still pure."""
    return "\n".join(f"{k}: {v}" for k, v in asdict(result).items()
                     if str(v) not in ("[]", ""))
