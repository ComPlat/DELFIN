"""Fixtures for the state-handoff replay: 12 long transcripts, each with an
EXPECTATION CONTRACT — a stated belief, written down before measuring, about
which planted items survive each handoff and which are lost by design.

Each fixture builder returns ``(seed, history, items, spec)``:

* ``seed``   — callable (or None): writes the session's task state through
  the product's own writers (``agent_tasks.TaskStore``, ``task_state``,
  ``change_journal``) exactly as a live session writes them — plan steps as
  open tasks, goal / criterion / decisions / done steps / findings in the
  persistent store, changed files in the journal;
* ``history``— the message list: a real long-session shape (goal, machine
  turns, test verdicts, prose decisions, bulk exchanges) with the probes
  planted at STATED positions;
* ``items``  — the ground truth: ``[{"probe": str, "class": str, "expect":
  {handoff: "keep"|"lose"}}]``. The contract is data, not a measurement:
  ``handoff_replay`` measures the real chain and the tests compare
  measurement against contract; when the product changes, a mismatch fails
  and a human decides which side was right.
* ``spec``   — how to build the engine: backend ("cli"/"api"), client
  ("null" never called / "summarizer" answers the summary call / "failing"
  transport raises), and ``llm_compaction`` (None = default; False drives
  the documented ``agent.llm_compaction: false`` opt-out through its real
  reader).

Plant depth matters and each fixture says which case it plants: the
extractive summary keeps the first 400 chars of each compacted user turn and
the structural head of each assistant turn (``engine._compact_history``), so
the same item class survives or not depending on where it sits — a short
turn survives whole on its head, a deep probe inside a long early turn does
not. That placement effect is itself part of what the measurement reports.
"""
from __future__ import annotations

from typing import Callable, Dict, List, Optional

from delfin.agent import agent_tasks, change_journal, task_state

#: handoff order; index i is AFTER handoffs[:i+1]
HANDOFFS = ("after_c1", "after_resume", "after_c2")

_KEEP = {"after_c1": "keep", "after_resume": "keep", "after_c2": "keep"}


def _lose_c1(why: str = "") -> Dict[str, str]:
    """Lost at the first compaction, and STICKY: the item is gone from the
    context, no later save carries what was never there, and no later block
    rebuild emits it (that is the point — a reader that never emitted it at
    c1 never emits it later either)."""
    return {"after_c1": "lose", "after_resume": "lose", "after_c2": "lose"}


def _write_state(root, sid: str, *, goal: str, criterion: str,
                 open_tasks: List[str],
                 decisions: List[str], findings: List[str],
                 done_items: List[str], files: List[str]) -> None:
    """Seed the three stores through their product writers."""
    store = agent_tasks.TaskStore(root)
    for i, subject in enumerate(open_tasks):
        t = store.create(subject, session_id=sid)
        if i == 0:
            store.update(t["id"], status="in_progress")
    st = task_state.open(task_state.task_state_path(root))
    st.begin()
    st.commit(task=goal)
    st.set_success_criterion(criterion)
    for d in decisions:
        st.add_decision(decision=d)
    for f in findings:
        st.add_finding(finding=f)
    for d in done_items:
        st.add_done(what=d)
    st.save()
    for i, rel in enumerate(files):
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("before-%d\n" % i, "utf-8")
        change_journal.record_change(sid, tool="edit_file", path=str(p),
                                     old_text=None, new_text="after-%d\n" % i)
        p.write_text("after-%d\n" % i, "utf-8")


def _pair(i: int) -> List[Dict[str, str]]:
    """One bulk exchange: short by design (a short turn is not a trim
    candidate, so a probe inside it reaches the compactor verbatim)."""
    return [
        {"role": "user",
         "content": f"[Command results] step {i}: ran the batch "
                    f"of twelve jobs and watched the logs " + "x" * 60},
        {"role": "assistant",
         "content": f"done {i}: results reviewed, moving on " + "y" * 50},
    ]


def _history(seed: int, head: List[Dict[str, str]], n_pairs: int,
             tail_extra: Optional[List[Dict[str, str]]] = None
             ) -> List[Dict[str, str]]:
    msgs = list(head)
    for i in range(n_pairs):
        msgs.extend(_pair(seed + i))
    msgs.extend(tail_extra or [])
    return msgs


# --------------------------------------------------------------------------
# the twelve transcripts


def _fx_engine_baseline(root, sid):
    """A plain long session: goal, machine prose, prose decision; no stores.

    Everything rests on the extractive summary and nothing else — the shape a
    session without the task-state writers has.
    """
    head = [
        {"role": "user", "content": "TASK-BL411 audit the replay gate end to end"},
        {"role": "user", "content": "[Command results] gate probe_mod.py shows "
                                    "GAP-BL411 mV on the reference run"},
        {"role": "assistant", "content": "PROSE-BL411: I will work on a topic "
                                         "branch, never the default branch"},
    ]
    hist = _history(0, head, 14, [])
    items = [
        {"probe": "TASK-BL411", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "GAP-BL411", "class": "key_number",
         # by design: plain machine prose has no extractor and is not a goal
         # line — the extractive summary drops non-error machine turns
         "expect": _lose_c1()},
        {"probe": "PROSE-BL411", "class": "decision",
         # a short assistant turn survives whole on its head
         "expect": dict(_KEEP)},
    ]
    return None, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_stores(root, sid):
    """Stores + history: goal, plan steps, decision, done, criterion, file,
    open finding (class open_item), deep machine number."""
    def seed():
        _write_state(
            root, sid,
            goal="TASK-ST412 bring the handoff gate up",
            criterion="CRIT-ST412 gate tests green on main",
            open_tasks=["STEP-ST412 build the replay",
                        "STEP-ST412b write the ratchet"],
            decisions=["DECI-ST412 measure before fixing"],
            findings=["OPEN-ST412 findings have no carrier"],
            done_items=["DONE-ST412 baseline committed"],
            files=["delfin/st412_mod.py"])
    head = [
        {"role": "user", "content": "TASK-ST412 bring the handoff gate up, "
                                    "CRIT-ST412 is the bar"},
        {"role": "user",
         "content": "[Command results] deep GAP-ST412 sits here, written "
                    "early and never repeated " + "z" * 260},
        {"role": "assistant", "content": "noted the gap"},
        {"role": "user", "content": "[Command results] ran suite st412_mod.py: "
                                    "7 passed, 0 failed (verdict)"},
        {"role": "assistant", "content": "DECI-ST412: measure before fixing. "
                                         "Worked on delfin/st412_mod.py"},
        {"role": "assistant", "content": "DONE-ST412 committed the baseline"},
    ]
    hist = _history(100, head, 14, [])
    items = [
        {"probe": "TASK-ST412", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "CRIT-ST412", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "STEP-ST412 ", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "STEP-ST412b", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "DECI-ST412", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "DONE-ST412", "class": "done_step", "expect": dict(_KEEP)},
        {"probe": "OPEN-ST412", "class": "open_item",
         # by design: working_state._task_state_lines never reads st.findings
         "expect": _lose_c1()},
        {"probe": "st412_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
        {"probe": "GAP-ST412", "class": "key_number",
         # by design: deep in a compacted machine turn, no extractor matches
         "expect": _lose_c1()},
    ]
    return seed, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_capblock(root, sid):
    """A session whose state overflows the block: the working-state block
    has a hard 2200-char ceiling and LOW-PRIORITY sections are skipped when
    it fills (order: tasks, task-state, instructions, denials, refusals,
    tests, steps, names, files). High sections are planted full; a standing
    instruction and denials sit where the ceiling must skip them; a test
    verdict and a file mention sit right after and must still fit.

    Section sizes are bounded by working_state's own clip caps, so the
    arithmetic is deterministic: tasks ~700 + task-state ~1100 leaves ~390
    under the ceiling; the instruction chunk (~900) and the denial chunk
    (~840) cannot fit; the test (~80) and names (~45) chunks can.
    """
    def seed():
        _write_state(
            root, sid,
            goal=("TASK-CB413 hold the block ceiling with a full plan and a "
                  "long goal line that keeps going so the state section "
                  "fills its share of the block completely " * 1)[:170],
            criterion=("CRIT-CB413 every section named or honestly cut; the "
                       "criterion line is padded to fill the same share of "
                       "the ceiling the goal line does exactly " * 1)[:170],
            open_tasks=[f"STEP-CB413 open task number {i} with a subject "
                        f"long enough to consume its share of the block"
                        for i in range(6)],
            decisions=[f"DECI-CB413 decision number {i} recorded with a "
                       f"reason long enough to consume its share of the "
                       f"block ceiling test fully {i}"[:170]
                       for i in range(3)],
            findings=["OPEN-CB413 the capped session's finding"],
            done_items=["DONE-CB413 done and evidenced with a padded tail "
                        "to fill the last share of the state section out"],
            files=[])
    instr = [f"[System] INSTR-CB413 standing instruction number {i}: keep "
             f"the padding long enough that the instruction section cannot "
             f"fit under the working-state ceiling after the stores filled "
             f"it up {i}"[:222] for i in range(4)]
    denials = [f"[Command results] DENIED-CB413 denial number {i}: reading "
               f"that path was denied by the gate, padded so the whole "
               f"denial section cannot fit where the ceiling left no room {i}"
               [:202] for i in range(4)]
    head = ([{"role": "user", "content": t} for t in instr]
            + [{"role": "user", "content": t} for t in denials]
            + [{"role": "user",
                "content": "[Command results] gate cb413_mod.py run: "
                           "TESTCB-KEPT 3 passed, 0 failed"},
               {"role": "assistant",
                "content": "noted; the names extractor sees cb413_mod.py "
                           "in that run line"}])
    hist = _history(200, head, 13, [])
    items = [
        {"probe": "TASK-CB413", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "STEP-CB413 open task number 0", "class": "plan_step",
         "expect": dict(_KEEP)},
        {"probe": "DECI-CB413 decision number 0", "class": "decision",
         "expect": dict(_KEEP)},
        {"probe": "OPEN-CB413", "class": "open_item",
         # by design: findings carrier gap
         "expect": _lose_c1()},
        {"probe": "INSTR-CB413 standing instruction number 0",
         "class": "standing_note",
         # by design: the 2200-char block ceiling skips the instruction
         # section once the store sections filled the block
         "expect": _lose_c1()},
        {"probe": "DENIED-CB413 denial number 0", "class": "standing_note",
         # by design: same ceiling, denials section skipped
         "expect": _lose_c1()},
        {"probe": "TESTCB-KEPT", "class": "test_result",
         "expect": dict(_KEEP)},
        {"probe": "cb413_mod.py", "class": "file_touched",
         "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_widegoal(root, sid):
    """A goal line stated under a wide first turn: the extractive summary
    keeps only the first 400 chars of a compacted user turn, so a probe
    past that clip is lost while the short goal turn that follows survives
    whole. This fixture measures where the clip falls."""
    wide = ("please first re-read the whole brief one more time and list "
            "every constraint you can find in it before touching a file. "
            * 4)   # 4 x ~120 chars = ~480 > the 400-char user clip
    wide_msg = wide + (
        "because last time the constraints were skipped and it cost a "
        "full cycle, and constraints were the thing nobody wrote down")
    head = [
        {"role": "user", "content": wide_msg},
        {"role": "assistant", "content": "read it, listing constraints now"},
        {"role": "user", "content": "GOAL-WG414 build the replay measurement "
                                    "over twelve transcripts"},
    ]
    hist = _history(300, head, 12, [])
    assert wide_msg.index("constraints were") > 400, (
        "fixture defect: the probe must sit past the 400-char user clip")
    items = [
        {"probe": "GOAL-WG414", "class": "goal",
         # planted in its OWN short turn -> survives whole
         "expect": dict(_KEEP)},
        {"probe": "constraints were", "class": "standing_note",
         # by design: past the 400-char clip of a wide goal-like user turn
         "expect": _lose_c1()},
    ]
    return None, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_assistant_buried(root, sid):
    """A number only the agent's own prose ever stated, buried in a long
    assistant turn whose structural head does not hold it."""
    head = [
        {"role": "user", "content": "AB415 measure the replay cost table"},
        {"role": "assistant",
         "content": "- stage one timed and sized and repeated three times "
                    "with its queue behaviour observed on both nodes\n" * 6
                    + "and the key result: GAP-AB415 is the measured number. "
                      "Nothing else carries it."},
    ]
    hist = _history(400, head, 13, [])
    items = [
        {"probe": "AB415", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "GAP-AB415", "class": "key_number",
         # by design: only in a long assistant turn, past its 300-char
         # structural head
         "expect": _lose_c1()},
    ]
    return None, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_nothinglost(root, sid):
    """Zero-loss control: every probe on a carrier — stores, short goal lines,
    short assistant prose; NO finding (a finding would be lost by design)."""
    def seed():
        _write_state(
            root, sid,
            goal="TASK-NL416 keep every item of the plan",
            criterion="CRIT-NL416 nothing may be lost here",
            open_tasks=["STEP-NL416 the one open step"],
            decisions=["DECI-NL416 carried by the store"],
            findings=[],
            done_items=["DONE-NL416 already done"],
            files=["delfin/nl416_mod.py"])
    head = [
        {"role": "user", "content": "TASK-NL416 keep every item, CRIT-NL416"},
        {"role": "user", "content": "[Command results] ran nl416_mod.py: "
                                    "9 passed, 0 failed"},
        {"role": "assistant", "content": "DECI-NL416 carried. See "
                                         "delfin/nl416_mod.py"},
        {"role": "assistant", "content": "DONE-NL416 done"},
    ]
    hist = _history(500, head, 13, [])
    items = [
        {"probe": "TASK-NL416", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "CRIT-NL416", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "STEP-NL416", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "DECI-NL416", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "DONE-NL416", "class": "done_step", "expect": dict(_KEEP)},
        {"probe": "nl416_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_llm_off(root, sid):
    """API backend with the documented ``agent.llm_compaction: false``
    opt-out: no summary call, the extractive branch runs."""
    def seed():
        _write_state(
            root, sid,
            goal="TASK-LO417 measure with llm off",
            criterion="CRIT-LO417 same carriers, other backend",
            open_tasks=["STEP-LO417 open on llm-off"],
            decisions=["DECI-LO417 decided on llm-off"], findings=[],
            done_items=[], files=["delfin/lo417_mod.py"])
    head = [
        {"role": "user", "content": "TASK-LO417 measure with llm off"},
        {"role": "user", "content": "[Command results] probe: llm-off backend "
                                    "reports GAP-LO417 on the first pass"},
        {"role": "assistant", "content": "DECI-LO417 stands. Worked on "
                                         "delfin/lo417_mod.py"},
    ]
    hist = _history(600, head, 13, [])
    items = [
        {"probe": "TASK-LO417", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "STEP-LO417", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "DECI-LO417", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "CRIT-LO417", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "GAP-LO417", "class": "key_number", "expect": _lose_c1()},
        {"probe": "lo417_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "api", "client": "null",
                               "llm_compaction": False}


def _fx_engine_llm(root, sid):
    """API backend WITH a working stub summariser (client.stream_message
    answers the summary call) — the LLM path, exercised against a stub
    summariser, not the deterministic one. The stub's recap names the goal
    and its own token."""
    def seed():
        _write_state(
            root, sid,
            goal="TASK-LM418 the llm path keeps the stores",
            criterion="CRIT-LM418 stores survive the llm summary",
            open_tasks=["STEP-LM418 open under llm"],
            decisions=["DECI-LM418 decided under llm"],
            findings=["OPEN-LM418 the llm finding"],
            done_items=[], files=["delfin/lm418_mod.py"])
    head = [
        {"role": "user", "content": "TASK-LM418 the llm path keeps the stores"},
        {"role": "assistant", "content": "DECI-LM418 decided under llm"},
        {"role": "user", "content": "[Command results] lm418_mod.py: "
                                    "11 passed, 0 failed"},
    ]
    hist = _history(700, head, 13, [])
    items = [
        {"probe": "TASK-LM418", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "STEP-LM418", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "DECI-LM418", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "CRIT-LM418", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "OPEN-LM418", "class": "open_item", "expect": _lose_c1()},
        {"probe": "lm418_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
        # the stub summariser's own text — proves the LLM branch actually ran
        {"probe": "LM418-RECAP", "class": "recap_note", "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "api", "client": "summarizer"}


def _fx_engine_llm_declines(root, sid):
    """API backend whose summariser CALLS the transport and the transport
    fails: the failure path lands on the extractive fallback."""
    def seed():
        _write_state(
            root, sid,
            goal="TASK-LD419 the failing summariser falls back",
            criterion="CRIT-LD419 fallback keeps the stores",
            open_tasks=["STEP-LD419 open under fallback"],
            decisions=["DECI-LD419 decided under fallback"], findings=[],
            done_items=[], files=["delfin/ld419_mod.py"])
    head = [
        {"role": "user", "content": "TASK-LD419 the failing summariser falls back"},
        {"role": "assistant", "content": "DECI-LD419 decided under fallback"},
        {"role": "user", "content": "[Command results] ld419_mod.py: "
                                    "5 passed, 1 failed"},
    ]
    hist = _history(800, head, 13, [])
    items = [
        {"probe": "TASK-LD419", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "STEP-LD419", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "DECI-LD419", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "CRIT-LD419", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "ld419_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "api", "client": "failing"}


def _fx_engine_long(root, sid):
    """A long session: 40 exchanges — two compactions with bulk between, the
    recap crossing a save boundary."""
    def seed():
        _write_state(
            root, sid,
            goal="TASK-LG420 the long session keeps its stores",
            criterion="CRIT-LG420 stores across two cuts",
            open_tasks=["STEP-LG420 open across cuts"],
            decisions=["DECI-LG420 decided across cuts"],
            findings=["OPEN-LG420 the long finding"],
            done_items=[], files=["delfin/lg420_mod.py"])
    head = [
        {"role": "user", "content": "TASK-LG420 the long session keeps its stores"},
        {"role": "assistant", "content": "DECI-LG420 decided across cuts, see "
                                         "delfin/lg420_mod.py"},
    ]
    hist = _history(900, head, 40, [])
    items = [
        {"probe": "TASK-LG420", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "STEP-LG420", "class": "plan_step", "expect": dict(_KEEP)},
        {"probe": "DECI-LG420", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "CRIT-LG420", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "OPEN-LG420", "class": "open_item", "expect": _lose_c1()},
        {"probe": "lg420_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_emptystores(root, sid):
    """Empty stores + prose-only history: the block has only the message
    extractors to work with."""
    head = [
        {"role": "user", "content": "TASK-ES421 nothing in the stores here"},
        {"role": "user", "content": "[Command results] es421_mod.py run: "
                                    "2 passed, 4 failed"},
        {"role": "assistant", "content": "the failures name es421_mod.py, so "
                                         "the names extractor has something"},
    ]
    hist = _history(1000, head, 13, [])
    items = [
        {"probe": "TASK-ES421", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "es421_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
    ]
    return None, hist, items, {"backend": "cli", "client": "null"}


def _fx_engine_nojournal(root, sid):
    """Stores written, journal empty: files exist only as mentions in
    machine turns (the names extractor, not the journal)."""
    def seed():
        st = task_state.open(task_state.task_state_path(root))
        st.begin()
        st.commit(task="TASK-NJ422 files only as mentions")
        st.set_success_criterion("CRIT-NJ422 names extractor over journal")
        st.add_decision(decision="DECI-NJ422 decided, no journal")
        st.save()
    head = [
        {"role": "user", "content": "TASK-NJ422 files only as mentions"},
        {"role": "user", "content": "[Command results] edited nj422_mod.py "
                                    "then ran nj422_test.py: 6 passed, 0 failed"},
        {"role": "assistant", "content": "DECI-NJ422 decided, no journal"},
    ]
    hist = _history(1100, head, 13, [])
    items = [
        {"probe": "TASK-NJ422", "class": "goal", "expect": dict(_KEEP)},
        {"probe": "DECI-NJ422", "class": "decision", "expect": dict(_KEEP)},
        {"probe": "CRIT-NJ422", "class": "success_criterion", "expect": dict(_KEEP)},
        {"probe": "nj422_mod.py", "class": "file_touched", "expect": dict(_KEEP)},
    ]
    return seed, hist, items, {"backend": "cli", "client": "null"}


#: name -> builder; the population this measure is taken on (rule 9).
FIXTURES: Dict[str, Callable] = {
    "engine_baseline": _fx_engine_baseline,
    "engine_stores": _fx_engine_stores,
    "engine_capblock": _fx_engine_capblock,
    "engine_widegoal": _fx_engine_widegoal,
    "engine_assistant_buried": _fx_engine_assistant_buried,
    "engine_nothinglost": _fx_engine_nothinglost,
    "engine_llm_off": _fx_engine_llm_off,
    "engine_llm": _fx_engine_llm,
    "engine_llm_declines": _fx_engine_llm_declines,
    "engine_long": _fx_engine_long,
    "engine_emptystores": _fx_engine_emptystores,
    "engine_nojournal": _fx_engine_nojournal,
}

#: Which fixtures a product-path change must keep measuring zero lost:
ZERO_LOSS = ("engine_nothinglost",)


def build(name: str, root, sid: str):
    """Return (seed, history, items, spec) for fixture ``name``."""
    return FIXTURES[name](root, sid)
