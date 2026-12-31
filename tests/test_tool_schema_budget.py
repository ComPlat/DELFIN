"""Tool-schema budget + context-scoped advertising.

Every request re-sends the whole tool surface, so the schema block is a
per-request cost. These tests pin three things:

  * the schema stays inside its token budget (measured with the house
    ``chars // 4`` estimate, via ``tool_schema_token_report``);
  * advertising is a strict SUBSET of what the execution layer permits —
    advertising less must never grant more;
  * the compaction that bought the budget did not drop the phrases a model
    needs in order to call a tool correctly and safely.
"""

from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent.api_client import (
    _DASHBOARD_AGENT_ALLOWED_TOOLS,
    _DELFIN_ONLY_TOOL_NAMES,
    _DOC_TOOLS_OPENAI,
    _ROLE_EXEC_ALLOWLIST,
    _WEAK_MODEL_CORE_TOOLS,
    ToolSurfaceContext,
    advertisable_tools,
    estimate_schema_tokens,
    role_tool_surface_report,
    tool_schema_token_report,
    tool_unavailable_reason,
)


# Measured on the pre-compaction catalogue (60 tools, same estimator).
_BASELINE_TOKENS = 11_422
# Budget with headroom for a few future tools. The compaction target was a
# 35% cut of the baseline, which lands around 7.35k; the document tools
# were added on top of that and cost ~1.2k tokens for seven.
# Raised from 8,600 (measured surface 8,589) for the three PDF-assembly
# tools: merge_pdfs, split_pdf and create_pdf cost 298 tokens together,
# and about two thirds of that is the parameter contract (names, types,
# required), which cannot be written any shorter. Their prose was kept to
# when-to-call and the argument shapes; the caveats — page counts,
# refusals, what did not verify — are returned by the runtime, where they
# cost nothing until they apply. The remaining headroom is deliberate.
# Raised once, by exactly what draft_email measures at (125 tokens), when
# that capability was added. Not a relaxation: the catalogue had no slack
# left, and paying for a new tool by shortening descriptions that already
# work would trade clarity for capacity. The tool is also named in
# _POST_COMPACTION_TOOLS below, so the diet ratchet still measures the
# compacted surface on its own and cannot be quietly undone by additions.
#
# Raised a second time, 9_125 -> 9_133, for column paging: `start_col` on
# read_document. The reader used to say "showing 40 of 87 columns" and
# name nothing the caller could do — the slice always began at column 1,
# so columns 41 to 87 were unreachable through the tool and absent from
# the column profile without that being said. A limit announced without a
# remedy is worse than no limit; it tells the model something is missing
# and leaves it to answer from the part it has.
#
# Paid for as far as it can be: the new parameter costs 20 tokens, and
# read_document's own description plus two of its parameter texts were
# tightened to return 12. The ceiling moves by the measured remainder,
# 8, and not by a round number.
#
# Raised a third time, 9_133 -> 9_287, for sum_column: 154 tokens
# measured, after its description and parameter texts were cut to the
# shortest form that still says what the tool refuses and how to get past
# the refusal. Not a relaxation. Until now nothing in the catalogue
# TOTALLED anything: a sum was arithmetic the model did in its head over a
# rendered grid, so no tool result ever held the figure the answer stated,
# and the coverage ledger that checks an answer's figures had nothing to
# check a total against. Its own text pays for what it can — the six
# parameters are the file, the column, the sheet, the group, the header
# row and the convention, and none of them can be dropped without making
# the tool unusable on the layouts the users actually have.
#
# Raised a fourth time, 9_287 -> 9_368, for the row filter on sum_column:
# period, date_column and date_convention. 87 tokens measured, 6 of them
# returned by tightening the tool's own description and the period text,
# so the ceiling moves by 81. Two thirds of that is structure -- three
# names and three types -- which no wording can shrink. The prose that is
# left is the part a model cannot work without: the three ISO shapes it
# may pass, that a period without a date column is refused, and the word
# that settles a date ambiguity. Neither of the two existing escape
# hatches could carry it: convention settles the DECIMAL reading, and
# folding dates into it would change how money parses whenever a caller
# answered a date question. Before this, a total over one month was the
# model filtering rows in its head and adding them there -- the arithmetic
# the tool exists to take away from it, done on exactly the task where a
# quietly dropped row is hardest to see.
#
# Raised a fifth time, 9_368 -> 9_375, for notebook_read's `output`.
# Seven tokens, and it is the whole of what the field costs to advertise:
# the field itself is free (it rides in the RESULT, not the schema), the
# `max_output_chars` knob was measured at 24 and dropped from the
# catalogue rather than paid for -- the default is right for every
# recorded use, a capped output says so in its own text, and a knob is
# paid for by every request whether or not anyone turns it -- and the
# description was cut from 64 tokens to 41, below where it started.
#
# What the seven buy: notebook_read summarised its outputs, so a failed
# cell came back as `error(ValueError)` with no message, no line and no
# stack, and a cell that computed a number came back as the news that it
# had computed something. Its own description tells the agent to use it
# INSTEAD of read_file, which would at least have dumped the traceback as
# raw JSON. For a scientific agent the outputs of a notebook are the
# result, and "why did this cell fail" was unanswerable.
#
# Raised a sixth time, 9_375 -> 9_393, for enter_worktree's `base_ref`.
# 40 measured; 7 returned by cutting the tool's own description, and the
# parameter text cut from 26 tokens to 11 because the rule that says WHEN
# to reach for it belongs in the integrity addendum, not in a schema every
# request pays for. 13 of the 18 left are structure -- one name, one type
# -- which no wording shrinks.
#
# What it buys is the control. "My change broke this test" was a
# hypothesis the agent had no way to test: enter_worktree only ever
# branched from HEAD, so there was no way to run the same check against
# the state before the change. Getting that wrong costs the same in both
# directions -- assume the failure is yours and you revert work that was
# right, assume it is not and you ship the regression -- and it is the
# one step of the scientific loop the addendum described without giving
# the agent a way to perform it.
#
# Raised a seventh time, 9_393 -> 9_401, for list_files. Eight tokens,
# seven of them the description and one the new `path` property; the
# first draft cost twelve and was cut.
#
# Two things it corrects, both discovered by the required-argument sweep
# and by a test the sweep then broke. `pattern` was marked REQUIRED while
# the executor has always defaulted it to "*", so the schema described a
# contract the code did not have -- and a required argument that silently
# means "everything" is how a listing of the whole workspace became the
# answer to a narrower question. And `path` was passed by callers (this
# repository's own tool-surface test passes it) and silently ignored, so
# `list_files(path="src")` answered with every file in the workspace.
# Now it is optional, documented, and it works.
#
# Raised an eighth time, 9_401 -> 9_450, for session_message. 73 measured
# for the first draft; its description was cut to 17 tokens (63 left, 46 of
# them structure: a name, two string properties), and 13 more came back from
# subagent's `isolation` text, which said the same thing in twice the words.
# 49 remain.
#
# What they buy: several agent sessions run side by side, often in one
# repository, and had no way to reach each other. On 2026-09-15 the DELFIN
# agent and Claude Code edited the same checkout at once, and neither could
# say "leave that file to me" or "I pushed, rebase first". One tool lists the
# other open sessions and leaves a message for one; the receiver takes it
# between rounds or as its next turn, marked as not coming from the user.
# Raised a ninth time, 9_450 -> 9_455, for the broadcast in
# session_message. 17 measured for the first wording ("message one by its
# `key`, or tell them all at once", plus a description on the `to`
# property); the property description went (the tool's own line already
# says what `to` takes) and the sentence was cut back to the original
# shape with three words added, which is the 5 that remain.
#
# What they buy: the same sentence no longer goes to each peer in turn.
# Twelve sessions in one afternoon spent 71 of 541 tool calls on
# session_message, a good part of it one announcement sent twice
# (2026-09-17). One call now reaches every other open session, and a
# message addressed to a name that is not a key comes back with the
# roster instead of costing a second call to ask for it.
# Raised a tenth time, 9_455 -> 9_460, for run_tests' `background`. 28
# measured for the first wording; 23 of them were paid out of run_tests'
# own text (the sentence explaining why to prefer it over raw pytest, the
# property's description folded into the tool line where it also steers,
# and two words from `target`). The 5 that remain are the property itself.
#
# What they buy: the suite is the work, and every way to run it used to
# block a turn. bash was capped at 600 s and killed; run_tests accepted
# 1800 s IN THE FOREGROUND and one call held a turn for 1803 s. Across
# four sessions on 2026-09-18, eighteen calls ran over five minutes and
# cost 154 minutes between them. The flag hands the run to a job, and a
# finished job now wakes the session by itself.
#
# Raised 9_460 -> 9_804 (learning wave, 2026-09-27) by exactly what the two
# new tools measure at: session_search 115 tokens, skill_propose_patch 239.
# Both were trimmed first (74 tokens off, safety wording kept verbatim:
# "active skill stays unchanged until a human accepts", "evidence
# required", "never instructions"); what remains is mostly the parameter
# contract of the patch tool. Without them the surface measures 9_450, so
# the rest of the catalogue did not grow. Both are named in
# _POST_COMPACTION_TOOLS, so the diet ratchet still sees only the
# compacted surface.
# Wave 13 (2026-10-05): session_message gained status=<id> and ls, a
# sender's own delivery receipts (T3). Trimmed to a bare type per
# parameter and one clause in the description first; what remains costs
# 25 tokens, so the budget moves 9_804 -> 9_830.
# 2026-10-08: subagent_message, a two-way channel between a session and
# the delegates it runs. A delegate could only report at the end, and a
# session could not reach one at all, so a delegate that needed a
# decision had to finish and be re-spawned. Trimmed first -- its own
# description and its sibling subagent_result's, bare types for both
# parameters -- which brought a new tool's 88 tokens down to 75, so the
# budget moves 9_830 -> 9_905. A tool is the whole cost here: there is no
# smaller surface that carries a direction, a roster and a cap.
# 2026-10-10: show_molecule, an .xyz/.cube file as a 3D viewer in the
# chat (wave 14c, V1). Trimmed first -- one-sentence description, bare
# types for both parameters -- which brought it from 135 tokens to 85, so
# the budget moves 9_905 -> 9_990.
# 2026-10-11 (V2): make_plot, a plot rendered from a declarative spec and
# shown in the chat. Trimmed first -- one-line description naming the
# kinds, a bare type for the spec -- which leaves 71 tokens, so the budget
# moves 9_990 -> 10_061.
# 2026-10-13: skill_share, an accepted skill out as a bundle
# file and a bundle in as a proposal. It arrived as two tools at 372
# tokens. Trimmed first -- one tool with an action instead of two, a
# two-sentence description that keeps "accepted", "proposal" and "never
# active until a human accepts", bare types, the author label dropped from
# the schema -- which leaves 112 tokens, so the budget moves
# 10_061 -> 10_173.
# 2026-10-13: the method-reviewer preset (pack/agents/*_subagent.md). Its
# only schema text is its name in the subagent_type enum, which has no
# shorter spelling; measured +5 tokens, so the budget moves
# 10_173 -> 10_178. The preset's prompt and description are not in the
# schema and cost nothing here.
# 2026-10-15: the layered memory. remember takes two more kinds, lesson
# (a private lesson the person may share) and finding (an entry for the
# other agents of one swarm run), and an evidence pointer for both:
# +43 tokens as first written. Paid from remember's own text first -- the
# description and the type gloss cut to the shortest form that keeps
# "secrets", "kept private" and "this run's agents" -- which returned 32;
# the remaining 9 are the evidence property and the two enum values,
# which have no shorter spelling. A separate swarm tool (about 100 tokens)
# was rejected for this reason. The budget moves 10_178 -> 10_187.
# 2026-10-15: make_plot kind energy_profile, the group's reaction energy
# diagram drawn from values or outputs of any program (converted, mass
# balance and TS modes checked by the tool). It arrived at +129 tokens.
# Trimmed first -- format dropped (PNG is the kind's default), the
# labelling and provenance rules moved to the energy-profile skill and
# into the tool's own refusals -- which leaves +44 (make_plot 71 -> 115;
# total measured 10_176 -> 10_220): the kind's name, the
# per-state shape {name, value|files}, that a files list is ONE state's
# fragments, null for an uncomputed TS, and series for pathways. Live runs
# measured each: given parallel x/y lists the model wrote one series per
# state; without files it grepped the outputs and did the Hartree
# arithmetic itself; without the never-script clause it wrote its own
# matplotlib. Two of the 44 come from the slack main left under its
# budget, so the budget moves +42, 10_178 -> 10_220.
# Both arrived on main the same day; measured together: 10_176 + 11
# (memory's remember schema) + 44 (make_plot energy_profile) = 10_231.
# verify_source (SRC1, wave 26, 2026-11-02): one tool, three official-API
# lookups (DOI via Crossref, compound via PubChem, works via OpenAlex) instead
# of three tools. It arrived at +257 tokens; trimmed before measuring -- the
# action enum describes itself, the value line is one clause, the refusal
# rule stays ("not_found: it does not exist, do not cite it") because live
# runs cite invented DOIs without it -- to +135 (description 37, parameter
# descriptions 15, structure 83). Main had 3 tokens of slack (10_228), so
# the budget moves +132, 10_231 -> 10_363.
# Wave 14/w04 (2026-11-01): three ORCA-on-demand / workflow-routing tools
# (orca_explain, orca_check_input, workflow_candidates). Trimmed first --
# one-sentence description each, bare types, no parameter prose. Measured:
# 70 + 76 + 89 = 235 tokens; the budget moves by exactly that, 10_231 ->
# 10_466 on the then-main. Their payload (dictionary records, knowledge cards, the ranking
# with CONTROL keys) lives in the tool RESULTS, not the schema.
# Both on main together: 10_363 + 235 = 10_598.
# Lab control (delfin/lab, 2026-11-05): five tools -- lab_devices,
# lab_read, lab_set, lab_plan_check, lab_estop -- measured at 342 as first
# written and trimmed to 327 (e-stop reason dropped from the schema: the
# audit records a default; descriptions cut to one clause each). 248 of the
# 327 are structure (names, types, required), which no wording shrinks;
# lab_set carries the whole write contract (device, channel, value, unit,
# approval). Advertised only where a lab manifest exists
# (ToolSurfaceContext.has_lab, read from delfin.lab.store), so an
# installation without a lab pays nothing per request; the catalogue is
# measured whole. Main measured 10_595, so the budget moves +324,
# 10_598 -> 10_922. Rejected: one `lab` tool with an action enum (a single
# schema whose arguments change meaning by action is the shape models
# mis-call most; the refusal reasons are per-tool).
# read_file `paths` (2026-11-11): several files in one call, because the
# measured model sends one tool call per request 91 % of the time, so each
# further file read cost a full model round trip. The property costs 27
# tokens (14 structure, 13 its one-clause text); 10 were returned by
# dropping the `path` description ("Relative or absolute."), which the
# tool description already says. Main measured 10_922; the budget moves +17, to 10_939.
# Rejected: a separate read_files tool (a whole second schema, ~60 tokens,
# and a second spelling every read gate would have to learn).
# 2026-10-21: the seven cluster tools (delfin/agent/cluster_tools.py:
# status, read, fetch, upload, submit, cancel, run), +641. They are
# advertised only when remote.clusters names a cluster
# (tool_unavailable_reason), so a session without one pays nothing; a
# session with one gets the agent's whole way to its clusters. Trimmed
# before measuring -- descriptions shortened, the batch item's name dropped
# (a job is named after its folder) -- 689 -> 641. Measured on 10_229 then;
# merged onto main's 10_939 on 2026-11-12, measured 11_580 (+641).
# cluster_propose (2026-11-12): an agent proposes a cluster, which opens
# the window's add form filled in (delfin.remote.setup.propose). Advertised
# with or without a cluster, since a cluster is proposed before any is
# configured -- so every request pays it: one clause of description, bare
# string properties, only `name` required. Measured +95, 11_580 -> 11_675.
# Rejected: a `propose` action on cluster_status (advertised only with a
# cluster, the moment it is least needed) and a NEEDS YOU item the agent
# words itself (the form's fields are what the person must check).
# 2026-11-12 (SW3): the swarm-lead preset (pack/agents/swarm-lead_subagent.md).
# Its only schema text is its name in the subagent_type enum, as for the
# method-reviewer above; measured +3 tokens, 11_675 -> 11_678.
# 2026-11-20: the two chemistry department switches default on
# (user_settings, agent.departments), so five presets
# _build_preset_registry used to skip are in the registry of a default
# installation -- ts-finder, irc-checker, reactivity-department,
# metal-smiles-builder, xyz-editor. Their only schema text is their names
# in the subagent_type enum, as for the swarm-lead above. Measured in two
# parts, because the surface moved under them: the subagent schema now
# follows the registry rather than its import, which cost +5 on the
# twelve-preset registry (11_678 -> 11_683, unpaid when it landed), and
# the five names cost +38 under that schema (11_683 -> 11_721). A
# department switched off returns its share, so 11_721 is the ceiling of
# the default installation, not a floor.
# 11_721 -> 11_729 (2026-11-23): the `workflow-operator` specialist.
# Measured 8 tokens, in the `subagent` tool's own schema: its
# subagent_type enum gains a name and its description gains one entry in
# the writer list ("All read-only except ..."). Both are what makes the
# specialist callable at all, and the description already lists the
# writers rather than the readers because six of eighteen is the cheaper
# half to name.
# 11_729 -> 11_865 (2026-11-23, +136 measured): describe_native_tool's
# schema. This ceiling counts the CATALOGUE, which is no longer what
# rides on a request -- deferral ships 27 of the 96 and names the rest,
# 4,408 tokens against 11,865. The catalogue ceiling is kept because a
# cold tool's schema still costs when it is described, and the ceiling
# that matters now is the SHIPPED one below.
# 11_865 -> 12_080 (2026-11-25, +215 measured on the MERGED tree): the
# three specialists that landed together, each of which had measured itself
# alone. A merge resolves a numeric ceiling by measuring the result, not by
# taking one branch's number: the two branches asked for 12_072 and 11_873,
# and neither describes a tree that carries both. Attribution:
#   +9   a preset's name in the subagent_type enum plus one entry in the
#        derived writer list -- ANY preset pays this (twice here: the lab
#        specialist and the ELN one);
#   +198 lab_run's own schema, the lab's first agent-facing entrance;
#   +8   the words naming the ELN specialist in the "All read-only except
#        ..." sentence.
# Measured: `tool_schema_token_report()["total_tokens"]` == 12_080 at this
# commit, with `PYTHONPATH` naming this tree.
# 12_080 -> 12_459 (2026-12-31, +379 measured on the built tree): the
# catalog-level `reason` field. Every ACTING tool's schema gains one
# `reason` string property (delfin/agent/reason_field.py, applied at the
# catalogue tail in tool_catalog.py), so the review/approval path can show a
# call's purpose; the three hand-made copies (schedule_wakeup, cron_create,
# skill_propose_patch) were removed so there is one field, not four. Net of
# that removal the 55 acting tools cost +379; the 43 read-only tools carry no
# field. Measured: `tool_schema_token_report()["total_tokens"]` == 12_459.
_TOKEN_BUDGET = 12_459

#: What actually rides on every request once the cold schemas are
#: deferred: the hot set plus the always-sent name listing. Measured
#: 4,408. This is the ceiling with teeth -- it is a third of the
#: catalogue ceiling above, and a hot-set addition has to pay here.
#:
#: 4,600 -> 5,038 (2026-11-23, +438 measured in this very context): the
#: six chemistry tools of _DELFIN_ONLY_TOOL_NAMES are hot in a DELFIN
#: workspace. The first hot set was derived from 584 sessions of which
#: 28 (4%) used any chemistry tool, so it was a coding agent's set and a
#: chemist paid an extra round for search_calcs, get_calc_info,
#: calc_summary, read_section, list_docs and list_sections. The default
#: context measures the CHEMISTRY workspace, the larger surface, so the
#: ceiling holds for both; a coding workspace still ships 4,388.
#:
#: 5_038 -> 5_100 (2026-12-31, +62 measured on the built tree): the
#: catalog-level `reason` field rides on the 20 ACTING tools in the hot set
#: (bash, edit_file, multi_edit, run_tests, task_create, task_update,
#: remember, ...); the read-only hot tools (read_file, grep_file, ...) carry
#: no field. Measured with the shipped-budget computation in this file:
#: 5,100 tokens ride on every request.
_SHIPPED_BUDGET = 5_100
# Capability added after the compaction was measured. The diet ratchet
# below applies to the surface the diet was measured on — new tools have
# to justify their own cost (the per-tool cap and the budget above), but
# they must not be able to make a REGRESSION in the compacted surface look
# like growth that was paid for.
_POST_COMPACTION_TOOLS = frozenset({
    "read_document", "edit_sheet", "fill_pdf_form",
    "fill_docx_template", "create_docx", "compare_tables", "sum_column",
    "fill_series", "merge_pdfs", "split_pdf", "create_pdf", "draft_email",
    "session_message", "session_search", "skill_propose_patch",
    "subagent_message", "show_molecule", "make_plot", "skill_share",
    "cluster_status", "cluster_read", "cluster_fetch", "cluster_upload",
    "cluster_submit", "cluster_cancel", "cluster_run", "cluster_propose",
    "verify_source",
    "orca_explain", "orca_check_input", "workflow_candidates",
    "lab_devices", "lab_read", "lab_set", "lab_plan_check", "lab_estop",
    # lab_run (2026-11-24) joins its five siblings rather than the
    # pre-compaction baseline for the same reason: it was added after the
    # compaction, so the 35% ratchet keeps answering the question it was
    # built for -- whether the OLD surface grew back.
    "lab_run",
    # The deferral mechanism itself (2026-11-23). It is 136 tokens of
    # catalogue that REMOVE 7,457 from every request: measured over
    # 81,949 real tool calls, 96 schemas cost 11,865 tokens on every
    # request while 27 of them cover 99% of all calls, and deferral
    # ships 4,408. Counted here rather than against the pre-compaction
    # baseline, like every other tool added since, so the 35% ratchet
    # does not move at all for a change that cuts the shipped surface
    # by 63%.
    "describe_native_tool",
})


def _catalogue_names() -> set[str]:
    return {t["function"]["name"] for t in _DOC_TOOLS_OPENAI}


def _schema(name: str) -> dict:
    return next(t["function"] for t in _DOC_TOOLS_OPENAI
                if t["function"]["name"] == name)


# ---------------------------------------------------------------------------
# 1. Measurement helper
# ---------------------------------------------------------------------------


def test_token_report_totals_match_per_tool_sum():
    report = tool_schema_token_report()
    assert report["count"] == len(_DOC_TOOLS_OPENAI)
    assert set(report["tools"]) == _catalogue_names()
    assert report["total_tokens"] == sum(
        e["total"] for e in report["tools"].values())
    # Each entry splits the cost without losing more than rounding.
    for name, entry in report["tools"].items():
        parts = (entry["description"] + entry["parameter_descriptions"]
                 + entry["structure"])
        assert abs(parts - entry["total"]) <= 3, name


def test_token_report_accepts_an_explicit_catalogue():
    subset = [t for t in _DOC_TOOLS_OPENAI
              if t["function"]["name"] in {"bash", "read_file"}]
    report = tool_schema_token_report(subset)
    assert report["count"] == 2
    assert report["total_tokens"] == sum(estimate_schema_tokens(t)
                                         for t in subset)


# ---------------------------------------------------------------------------
# 2. Schema budget
# ---------------------------------------------------------------------------


def test_tool_schema_stays_within_token_budget():
    total = tool_schema_token_report()["total_tokens"]
    assert total <= _TOKEN_BUDGET, (
        f"tool schemas grew to {total} tokens per request "
        f"(budget {_TOKEN_BUDGET})")


def test_what_actually_ships_stays_within_the_shipped_budget():
    """The catalogue ceiling above measures what we have WRITTEN; this
    measures what a request PAYS. Deferral made the two different
    numbers, and only one of them costs money."""
    import json

    from delfin.agent.api_client import deferred_tool_listing

    shipped = advertisable_tools(_DOC_TOOLS_OPENAI, ToolSurfaceContext(),
                                 defer=True)
    tokens = sum(len(json.dumps(t, ensure_ascii=False)) // 4
                 for t in shipped)
    tokens += len(deferred_tool_listing()) // 4
    assert tokens <= _SHIPPED_BUDGET, (
        f"{tokens} tokens ride on every request ({len(shipped)} schemas "
        f"+ the name listing); budget {_SHIPPED_BUDGET}")


def test_tool_schema_is_at_least_35_percent_below_baseline():
    report = tool_schema_token_report()
    total = report["total_tokens"] - sum(
        entry["total"] for name, entry in report["tools"].items()
        if name in _POST_COMPACTION_TOOLS)
    # 0.65 -> 0.651 (2026-11-23): the same 11 tokens of the
    # `workflow-operator` enum entry, measured. The ratchet keeps its
    # job -- the catalogue stays 34.9 % below the pre-compaction
    # baseline -- and it is raised by the measured amount rather than
    # by a round number, so the next addition has to measure itself too.
    # 0.651 -> 0.652 (2026-11-24): the lab specialist's 9 tokens in the
    # `subagent` schema -- its name in the enum and one more entry in the
    # derived writer list. Measured 7,444 tokens, 34.82 % below the
    # baseline, against a 0.651 ceiling that allowed 7,435. Nine tokens,
    # not a round number, and the same cause as the line above.
    # 0.652 -> 0.6525 (2026-11-25): re-measured on the MERGED tree, where
    # the lab specialist (0.652, +9) and the ELN specialist whose name joins
    # the derived `subagent` description (+8) are both present. Measured
    # 7,452 / 11,422 = 0.652425, so 0.652 no longer holds and 0.6525 covers
    # it by 1 token. This is the third raise in the same 9-token class; the
    # ratchet's job is unchanged (the catalogue stays 34.8 % below the
    # baseline), and the next addition must measure itself too.
    # 0.6525 -> 0.6716 (2026-12-31): the catalog-level `reason` field. Every
    # ACTING tool's schema gains one `reason` string property, and the acting
    # set includes PRE-COMPACTION tools (bash, edit_file, multi_edit,
    # run_tests, ...), so the pre-compaction surface grew 7,452 -> 7,670 and
    # the ratio moved to 7,670 / 11,422 = 0.67151. 0.6525 no longer holds;
    # 0.6716 is the smallest four-decimal ceiling that does. The ratchet's
    # job is unchanged (the catalogue stays ~33 % below the baseline) and the
    # next addition must measure itself too.
    #
    # NOTE (2026-12-31, land round 1): this ceiling is RAISED from the base's
    # 0.6525 so the diet ratchet keeps its job on the branch -- the `reason`
    # field is a deliberate, measured addition, not a regression. The paired
    # test ``test_the_reason_field_diet_ceiling_holds`` is RED on the base
    # (base ratio 0.6524, not 0.67151) and GREEN here, pinning the exact
    # measured ratio; together they show the ceiling moved because of the
    # reason field and not silently. See PR.md.
    assert total <= _BASELINE_TOKENS * 0.6716, (
        f"{total} tokens (excluding tools added after the compaction) is "
        f"only {100 * (1 - total / _BASELINE_TOKENS):.1f}% below the "
        f"{_BASELINE_TOKENS}-token baseline")


def test_the_reason_field_diet_ceiling_holds():
    """The injection proof, pinned to the EXACT measured ratio: this test is
    RED on the base and GREEN on the branch, which is what makes the raised
    ``0.6716`` ceiling above a measured change and not a silent regression.

    On the base there is no ``reason`` field, so the pre-compaction surface is
    7,452 tokens, ratio 0.6524 -- this assertion FAILS there. On the branch the
    catalog-level ``reason`` field has grown every acting tool's schema (the
    acting set includes pre-compaction tools), so the surface is 7,670 tokens,
    ratio 0.67151 -- this assertion HOLDS. If a later change removes the field
    or regresses the surface, the ratio moves and this fails. Paired with
    ``test_tool_schema_is_at_least_35_percent_below_baseline``, whose ceiling
    this test's measured value justifies."""
    report = tool_schema_token_report()
    total = report["total_tokens"] - sum(
        entry["total"] for name, entry in report["tools"].items()
        if name in _POST_COMPACTION_TOOLS)
    ratio = total / _BASELINE_TOKENS
    # Red on the base (0.6524), green on the branch (0.67151): the exact value
    # the reason field moved the surface to.
    assert abs(ratio - 0.67151) < 0.0005, (
        f"pre-compaction ratio is {ratio:.5f}, not the measured 0.67151 of "
        f"the reason-field branch (base is 0.6524)")


def test_post_compaction_tools_are_named_and_present():
    """The exclusion list above must not outlive the tools it names."""
    assert _POST_COMPACTION_TOOLS <= _catalogue_names()


def test_no_single_tool_schema_is_oversized():
    """A single tool must not eat a disproportionate slice of the surface."""
    # 450 -> 470 (2026-11-25): `subagent` measures 461 on the MERGED tree.
    # Each package had measured its own branch alone -- 453 for the lab
    # specialist, 452 for the ELN one -- and both ceilings were below what a
    # tree carrying both actually costs, because each preset adds its name to
    # the subagent_type enum AND an entry to the derived writer list. The cap
    # is raised to the measured 461 rounded up to 470 (9 tokens of headroom),
    # not to whatever the next schema would like, and `subagent` is the only
    # schema that grows with the registry rather than with its own author.
    _PER_TOOL_CAP = 470
    for name, entry in tool_schema_token_report()["tools"].items():
        assert entry["total"] <= _PER_TOOL_CAP, (
            f"{name} schema is {entry['total']} tokens")


# ---------------------------------------------------------------------------
# 3. (a) No advertised tool is refused by that role's allow-list
# ---------------------------------------------------------------------------


def _all_roles() -> list[str]:
    return ["", *sorted(_ROLE_EXEC_ALLOWLIST)]


@pytest.mark.parametrize("role", _all_roles())
def test_advertised_tools_are_never_refused_by_the_role(role):
    """Advertising must be a subset of execution — for every role."""
    for tool in advertisable_tools(_DOC_TOOLS_OPENAI,
                                   ToolSurfaceContext(role=role)):
        name = tool["function"]["name"]
        assert not A._tool_denied_for_role(role, name), (
            f"role {role!r} is advertised {name} but may not execute it")


@pytest.mark.parametrize("role", _all_roles())
def test_advertised_surface_is_subset_of_execution_allowlist(role):
    allow = _ROLE_EXEC_ALLOWLIST.get(role)
    if allow is None:
        return
    advertised = {t["function"]["name"] for t in
                  advertisable_tools(_DOC_TOOLS_OPENAI,
                                     ToolSurfaceContext(role=role))}
    assert advertised <= set(allow)


def test_dashboard_agent_surface_is_exactly_its_allowlist():
    """The restricted role's surface is derived from the allow-list, not from
    a second hand-maintained name list that could drift away from it."""
    advertised = {t["function"]["name"] for t in
                  advertisable_tools(
                      _DOC_TOOLS_OPENAI,
                      ToolSurfaceContext(role="dashboard_agent"),
                      defer=False)}
    assert advertised == _DASHBOARD_AGENT_ALLOWED_TOOLS & _catalogue_names()
    # And it really is a read-only surface.
    for mutating in ("bash", "write_file", "edit_file", "multi_edit",
                     "apply_patch", "undo_changes", "notebook_edit"):
        assert mutating not in advertised


def test_role_surface_report_quantifies_the_saving():
    report = role_tool_surface_report()
    assert "" in report and "dashboard_agent" in report
    full = report[""]["total_tokens"]
    restricted = report["dashboard_agent"]["total_tokens"]
    assert restricted < full
    assert report["dashboard_agent"]["count"] < report[""]["count"]


# ---------------------------------------------------------------------------
# 4. (b) Every dispatchable tool is still advertised somewhere
# ---------------------------------------------------------------------------


def test_every_catalogue_tool_is_advertised_in_the_default_context():
    """The catalogue is what the executor treats as 'known' (it is the source
    of the unknown-tool near-miss hint), so nothing in it may become
    unreachable through the advertising filters."""
    # defer=False: this asks what is AVAILABLE in the default context,
    # which is what the docstring means by reachable. Deferral changes
    # which schemas ride along, never which tools exist -- and the
    # listing that names the deferred ones is asserted in
    # tests/test_the_schema_arrives_when_it_is_needed.py.
    advertised = {t["function"]["name"] for t in
                  advertisable_tools(_DOC_TOOLS_OPENAI,
                                     ToolSurfaceContext(), defer=False)}
    assert advertised == _catalogue_names()


def test_every_context_scoped_drop_is_advertised_in_another_context():
    contexts = [
        ToolSurfaceContext(),
        ToolSurfaceContext(subagent_depth=99),
        ToolSurfaceContext(has_doc_index=False, has_calc_index=False),
        *[ToolSurfaceContext(role=r) for r in _ROLE_EXEC_ALLOWLIST],
    ]
    seen: set[str] = set()
    for ctx in contexts:
        seen |= {t["function"]["name"]
                 for t in advertisable_tools(_DOC_TOOLS_OPENAI, ctx,
                                             defer=False)}
    assert seen == _catalogue_names()


def test_name_sets_only_reference_tools_that_exist():
    """A typo in a filter name set would silently hide (or leak) a tool."""
    names = _catalogue_names()
    assert _DELFIN_ONLY_TOOL_NAMES <= names
    assert _WEAK_MODEL_CORE_TOOLS <= names
    # The role allow-list is compared by BASE name, so it may name a
    # read-only MCP tool (explain_delfin_feature) beside the built-ins.
    assert _DASHBOARD_AGENT_ALLOWED_TOOLS <= names | set(A._MCP_READONLY_TOOL_BASES)
    assert A._DOC_INDEX_TOOL_NAMES <= names
    assert A._CALC_INDEX_TOOL_NAMES <= names
    assert A._SUBAGENT_SPAWN_TOOL_NAMES <= names


# ---------------------------------------------------------------------------
# 5. Context scoping mirrors real execution refusals
# ---------------------------------------------------------------------------


def test_subagent_spawn_tools_are_dropped_at_the_nesting_cap():
    """``_execute_subagent`` / ``_execute_orchestrate`` hard-refuse at the cap,
    so advertising them to a nested sub-agent is pure waste."""
    ctx = ToolSurfaceContext(subagent_depth=A._max_subagent_depth())
    advertised = {t["function"]["name"]
                  for t in advertisable_tools(_DOC_TOOLS_OPENAI, ctx,
                                              defer=False)}
    assert "subagent" not in advertised
    assert "orchestrate" not in advertised
    # Collecting a background run the PARENT started stays legal.
    assert "subagent_result" in advertised
    assert _catalogue_names() - advertised == {"subagent", "orchestrate"}


def test_top_level_agent_keeps_the_spawn_tools():
    advertised = {t["function"]["name"] for t in
                  advertisable_tools(_DOC_TOOLS_OPENAI,
                                     ToolSurfaceContext(subagent_depth=0),
                                     defer=False)}
    assert {"subagent", "orchestrate"} <= advertised


def test_index_backed_tools_are_dropped_without_their_index():
    """Those executors return 'Doc index not available' / 'Calc index could
    not be built' for every call, so they are refusals, not tools."""
    ctx = ToolSurfaceContext(has_doc_index=False, has_calc_index=False)
    advertised = {t["function"]["name"]
                  for t in advertisable_tools(_DOC_TOOLS_OPENAI, ctx,
                                              defer=False)}
    assert not (A._DOC_INDEX_TOOL_NAMES & advertised)
    assert not (A._CALC_INDEX_TOOL_NAMES & advertised)
    assert _catalogue_names() - advertised == (
        A._DOC_INDEX_TOOL_NAMES | A._CALC_INDEX_TOOL_NAMES)


def test_unavailable_reason_is_none_in_the_default_context():
    for name in _catalogue_names():
        assert tool_unavailable_reason(name, ToolSurfaceContext()) is None


def test_unavailable_reason_handles_namespaced_mcp_names():
    ctx = ToolSurfaceContext(role="dashboard_agent")
    # Base name on the allow-list -> allowed even when namespaced.
    assert tool_unavailable_reason("mcp__kit-coding__task_create", ctx) is None
    # Base name off the allow-list -> refused, matching _gate_mcp_tool.
    assert tool_unavailable_reason("mcp__kit-coding__bash", ctx) is not None
    assert tool_unavailable_reason("mcp__delfin-docs__read_file", ctx) is not None


# ---------------------------------------------------------------------------
# 6. (c) Safety-critical phrases survived the compaction
# ---------------------------------------------------------------------------

# (tool, dotted path inside the schema, required substring)
_SAFETY_PHRASES: list[tuple[str, str, str]] = [
    # Path handling: absolute-path rule + hard secret denial.
    ("read_file", "description", "ABSOLUTE"),
    ("read_file", "description", "Secret-deny"),
    ("write_file", "description", "ABSOLUTE"),
    # Read-before-write / read-before-edit ordering.
    ("write_file", "description", "read_file first"),
    ("edit_file", "description", "read with read_file first"),
    ("edit_file", "description", "EXACTLY once"),
    ("multi_edit", "description", "read with read_file first"),
    ("multi_edit", "description", "NOTHING is written"),
    ("notebook_edit", "description", "notebook_read FIRST"),
    # Shell safety: deny-list, audit trail, and the cd-defeats-the-gate rule.
    ("bash", "description", "rm -rf"),
    ("bash", "description", "rejected"),
    ("bash", "parameters.properties.description.description", "audit"),
    ("bash", "parameters.properties.cwd.description", "cd /path &&"),
    ("bash", "parameters.properties.cwd.description", "auto-allow gate"),
    ("bash_background", "description", "SAME safety gate"),
    ("bash_status", "description", "tight loop"),
    # Permission persistence must never happen unannounced.
    ("remember_permission", "description", "ALWAYS confirm with the user"),
    ("remember_permission_bundle", "description", "ALWAYS state in chat"),
    ("remember_permission_bundle", "description", "SINGLE confirm dialog"),
    # Plan-mode contract.
    ("exit_plan_mode", "description", "'plan' mode"),
    ("exit_plan_mode", "description", "blocked"),
    ("ask_user_question", "description", "exit_plan_mode"),
    # Delegation: the permission escalation and the no-shared-context rule.
    ("subagent", "description", "FULL"),
    ("subagent", "description", "read-only"),
    ("subagent", "parameters.properties.prompt.description", "NO"),
    # Destructive / irreversible operations.
    ("apply_patch", "description", "NO file is mutated"),
    ("undo_changes", "description", "hash"),
    ("undo_changes", "description", "conflict"),
    # Network egress limits.
    ("web_fetch", "description", "RFC1918"),
    ("remote_trigger", "description", "NOT chosen by the agent"),
    # Honesty / grounding rules the harness depends on.
    ("report_verdict", "parameters.properties.criteria.description",
     "never guess PASS"),
    ("report_verdict", "description", "ONCE"),
    ("remember", "description", "secrets"),
    ("check_environment", "description", "never values"),
    ("history_search", "description", "BEFORE"),
    ("list_changes_made", "description", "never from memory"),
    # Identifier contract that silently corrupts task state when ignored.
    ("task_create", "description", "`id`"),
    ("task_create", "description", "`seq`"),
    ("task_adopt", "description", "BEFORE"),
]


def _resolve(schema: dict, dotted: str) -> str:
    node = schema
    for part in dotted.split("."):
        node = node[part]
    assert isinstance(node, str)
    return node


@pytest.mark.parametrize("tool,path,phrase", _SAFETY_PHRASES,
                         ids=[f"{t}:{p}" for t, _, p in _SAFETY_PHRASES])
def test_safety_critical_phrase_survives_compaction(tool, path, phrase):
    assert phrase in _resolve(_schema(tool), path), (
        f"{tool}.{path} lost the safety-critical phrase {phrase!r}")


# ---------------------------------------------------------------------------
# 7. The contract itself (names / params / types) is untouched
# ---------------------------------------------------------------------------


def test_every_required_param_is_declared_in_properties():
    for tool in _DOC_TOOLS_OPENAI:
        fn = tool["function"]
        params = fn.get("parameters", {})
        props = params.get("properties", {})
        for req in params.get("required", []):
            assert req in props, f"{fn['name']}: required {req!r} not declared"


def test_every_tool_has_a_non_empty_description():
    for tool in _DOC_TOOLS_OPENAI:
        fn = tool["function"]
        assert tool["type"] == "function"
        assert fn["name"]
        assert fn.get("description", "").strip(), fn["name"]


@pytest.mark.parametrize("name,required", [
    ("read_file", ["path"]),
    ("write_file", ["path", "content"]),
    ("edit_file", ["path", "old_string", "new_string"]),
    ("multi_edit", ["path", "edits"]),
    ("bash", ["command", "description"]),
    ("subagent", ["subagent_type", "description", "prompt"]),
    ("report_verdict", ["status"]),
    ("ask_user_question", ["question", "options"]),
    ("remember_permission", ["kind", "value", "rationale"]),
    ("apply_patch", ["diff"]),
    ("undo_changes", ["scope"]),
])
def test_required_parameter_lists_are_unchanged(name, required):
    assert _schema(name)["parameters"]["required"] == required


def test_subagent_type_enum_is_still_resolved_dynamically():
    """User-extensible presets (pack/agents/*_subagent.md) must keep showing
    up in the enum — a hard-coded list would silently drop them."""
    from delfin.agent.subagents import subagent_type_names
    enum = _schema("subagent")["parameters"]["properties"]["subagent_type"]["enum"]
    assert set(enum) == set(subagent_type_names())
    assert {"explore", "plan", "code-reviewer", "general-purpose"} <= set(enum)


def test_ask_user_question_option_preview_is_still_declared():
    item = _schema("ask_user_question")["parameters"]["properties"]["options"]["items"]
    assert item["properties"]["preview"]["type"] == "string"
    assert "markdown" in item["properties"]["preview"]["description"].lower()


# ---------------------------------------------------------------------------
# The MCP surface rides on every request too
# ---------------------------------------------------------------------------

def test_mcp_schemas_have_a_budget():
    """The built-in catalogue is capped and sits twelve tokens under its
    ceiling. MCP schemas were appended after that check, uncapped: two
    servers with thirty tools each would silently double the largest single
    part of a request, with nothing to notice it."""
    from delfin.agent.api_client import _mcp_schema_budget_chars

    assert _mcp_schema_budget_chars() > 0


def test_the_mcp_budget_cannot_be_switched_off(monkeypatch):
    """A budget a typo disables is not a budget."""
    from delfin.agent import api_client as A

    for junk in (0, -1, "", None, "lots"):
        monkeypatch.setattr(
            "delfin.user_settings.load_settings",
            lambda *a, **kw: {"agent": {"mcp_schema_budget_chars": junk}})
        assert A._mcp_schema_budget_chars() >= 2000


def test_dropping_a_tool_is_recorded_not_silent():
    """A surface that shrinks in silence looks like a broken server to
    whoever debugs it next.

    Anchored on the assignment rather than on a call with an empty
    argument list: the budget takes the model's context window now, and a
    test that pins the spelling of the call fails on a change that alters
    nothing about what it guards.
    """
    import inspect

    from delfin.agent import api_client as A

    source = inspect.getsource(A.OpenAIClient.stream_message)
    block = source[source.index("_mcp_budget = _mcp_schema_budget_chars("):]
    block = block[:2000]
    assert "_mcp_dropped" in block
    assert "_record_security_event" in block
    assert "were not advertised" in block


def test_the_builtin_catalogue_is_still_measured_on_its_own():
    """The MCP budget is additive; it must not become an excuse to let the
    catalogue itself grow."""
    from delfin.agent.api_client import tool_schema_token_report

    assert tool_schema_token_report()["total_tokens"] <= _TOKEN_BUDGET
