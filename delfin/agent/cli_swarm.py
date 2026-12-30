"""The `delfin-agent swarm` subcommand body (package SW1).

Kept out of cli.py so the module is owned and tested here; cli.py only
hands its ``swarm`` subparser to :func:`configure_parser`. Every action
is a thin call into delfin/agent/swarm/ -- no orchestration logic lives
here, so the SW2 dashboard and the SW3 lead call the same library
functions.

Read-only actions: plan, status, jobs. Side-effecting: init (writes the
example spec), start (creates worktrees + branches; on a cluster login
node it submits the swarm as a SLURM job after a check and a
confirmation, see delfin/agent/swarm/job.py), stop (ends a swarm job).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import cli_swarm_guard as G


#: What `delfin-agent swarm --help` says above the subcommand list.
_DESCRIPTION = (
    "Build and run agent swarms: packages with disjoint write "
    "scopes, role prompts (builder/reviewer/QS), a dry-run start "
    "and a status view. Every member is a full DELFIN session "
    "with its own worktree and the same permission gate as your "
    "own session."
)


def main(argv: list[str] | None = None) -> int:
    """Entry point for the `delfin-agent swarm` subcommand, given its own
    argv (the words after ``swarm``)."""
    parser = configure_parser(
        argparse.ArgumentParser(prog="delfin-agent swarm"))
    return run_args(parser.parse_args(argv))


def _add_measure_parsers(wsub) -> None:
    """The ``wave measure`` and ``wave gaming`` verbs, one function for both
    so configure_parser spends two lines, not twenty (the pattern of
    _add_recall_parser). Both are read-only views over what the tick already
    recorded; measure stores its own table in the waves root."""
    w = wsub.add_parser(
        "measure", help="The one measured table: yield, gaming, escapes per model and role",
        description="delfin/agent/swarm/measurement.py: first-pass yield per role "
                    "and model (the tick's events), gaming counts (the friction "
                    "ledger and members' scratch/PR.md), escapes (land/<run> PRs "
                    "a review record sent to REWORK), outcomes and cost — one "
                    "table, written to <waves_root>/measurements.json; the same "
                    "yield is read at compose time: a model below the yield "
                    "floor is refused its role by name.")
    w.add_argument("runs", nargs="*", metavar="RUN",
                   help="Limit the population to these runs (default: runs with "
                        "events in the last 7 days)")
    w.add_argument("--json", action="store_true", help="Print the table as JSON")
    w = wsub.add_parser(
        "gaming", help="Rule-avoidance patterns per run, member, model and provider",
        description="delfin/agent/swarm/gaming.py: marker stripping, encoded "
                    "report blobs, added skip markers, || true on test commands, "
                    "unexplained timeout raises, gate-fixture edits — counted from "
                    "the ONE member-log parser into the friction ledger the tick "
                    "keeps, an encoded scratch/PR.md read from disk, plus the "
                    "gate's own denial codes per member. Counts "
                    "for a person to read; this verb refuses nothing.")
    w.add_argument("runs", nargs="*", metavar="RUN",
                   help="Limit the population to these runs (default: the whole ledger)")
    w.add_argument("--since", type=float, default=None, metavar="EPOCH",
                   help="Count only ledger lines stamped at or after this time")
    w.add_argument("--json", action="store_true", help="Print the report as JSON")


def _add_recall_parser(wsub) -> None:
    """The ``wave recall`` verb: one subparser, kept out of configure_parser
    so the parser table stays inside its size budget."""
    w = wsub.add_parser("recall", help="Measure each reviewer ROLE's recall",
                        description="delfin/agent/swarm/review_recall.py: score every "
                                    "zz-rev-<role> against the corpus under the brief "
                                    "the wave hands that role, with exact bounds.")
    w.add_argument("models", nargs="*", metavar="MODEL",
                   help="Model ids to measure (required: recall is a property of a "
                        "model answering a role's brief)")
    w.add_argument("--check", action="store_true",
                   help="Measure live: refuse without a model id, print the cost "
                        "estimate, then call each named model on every case and "
                        "record the result in the calibration store")
    w.add_argument("--corpus-module", dest="corpus_module", metavar="MODULE",
                   default=None,
                   help="Populate the corpus from a Python module (e.g. "
                        "review_defects) instead of the shipped directory")
    w.add_argument("--repeats", type=int, metavar="N", default=None,
                   help="Measure each role N times and report the spread "
                        "(default: one measurement, as before); routes to "
                        "delfin/agent/swarm/review_repeats.py and needs "
                        "--check, the same opt-in as the one-shot scorer")
    w.add_argument("--recorded", metavar="FILE", default=None,
                   help="Score what each review tier RECORDED (JSONL of case, "
                        "tier, verdict, findings) against --corpus DIR; no model "
                        "is called")
    w.add_argument("--corpus", metavar="DIR", default=None,
                   help="A case-set directory (manifest.json beside its diffs)")
    w.add_argument("--yield", dest="yield_file", metavar="FILE", default=None,
                   help="With --recorded: JSONL of run, models, first "
                        "(clean|defect); prints each builder model's first-pass "
                        "yield")


def _add_usage_parser(sub) -> None:
    """The ``usage`` verb: one subparser, kept out of configure_parser so
    the parser table stays inside its size budget (the pattern of
    _add_recall_parser)."""
    u = sub.add_parser(
        "usage",
        help="Per model and role: model requests, tokens, cached tokens, "
             "tool calls, 429s/timeouts, child CPU core-seconds, and the "
             "cost per PR the lander opened (reads the usage ledger; no "
             "model call)")
    u.add_argument("--since", default="24h", metavar="SPAN|DATE",
                   help="Window: a span (12h, 3d) or a date "
                        "(2026-09-18). Default: the last 24h")
    u.add_argument("--json", action="store_true", dest="usage_json",
                   help="Print the report as JSON instead of a table")


def _add_approve_parser(wsub) -> None:
    """The ``wave approve`` verb: one subparser, kept out of
    configure_parser so the parser table stays inside its size budget (the
    pattern of _add_recall_parser)."""
    w = wsub.add_parser(
        "approve",
        help="Approve a STAGED rework wave at a terminal; it starts nothing "
             "until a person does this",
        description="delfin/agent/swarm/approval.py: the tick composes and "
                    "STAGES a rework wave from a review record and never "
                    "starts it. This command writes the person's approval "
                    "under <waves_root>/.operator/approvals/ (outside every "
                    "member tree, 0600), bound to the staged tasks.json by "
                    "sha256 -- a task file edited afterwards is refused as "
                    "stale -- then starts the wave it approved. It refuses "
                    "without a terminal: the terminal is the person.")
    w.add_argument("target", help="The PR number, or the run name (rework-<pr>)")
    w.add_argument("--repo", default="",
                   help="Repository to start the wave in "
                        "(default: the one recorded when it was staged)")


def configure_parser(
        parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Give *parser* the swarm subcommands and route it to :func:`run_args`.

    cli.py calls this on its ``swarm`` subparser, so `delfin-agent swarm
    status --json` and `delfin-agent swarm --help` are parsed by argparse
    itself, as git, gh and kubectl hand a subcommand its own arguments.
    It used to register a bare subparser whose handler was this module's
    ``main``: the handler then received the parsed Namespace instead of an
    argv list (TypeError), and the subparser, which declared no arguments,
    rejected every subcommand ("unrecognized arguments: status").
    """
    parser.description = _DESCRIPTION
    # Not required: a bare `delfin-agent swarm` prints this help, as
    # `gh pr` and `kubectl config` do, instead of a usage error.
    sub = parser.add_subparsers(dest="swarm_cmd", metavar="COMMAND")

    p_init = sub.add_parser(
        "init", help="Write a commented example swarm.yaml to edit")
    p_init.add_argument("--force", action="store_true",
                        help="Overwrite an existing swarm.yaml")

    p_plan = sub.add_parser(
        "plan", help="Plan (or propose) a swarm spec from your tree")
    p_plan.add_argument("goal", help="What the swarm should achieve")
    p_plan.add_argument("--spec", default="swarm.yaml",
                        help="Spec file to validate and plan from")

    p_start = sub.add_parser(
        "start",
        help="Start the swarm (on a cluster login node: as a SLURM job)",
        description=(
            "Start the swarm a spec describes. On a cluster login node the "
            "swarm is submitted as one SLURM job (at most "
            "8 member sessions per job): it checks the spec, says what "
            "will happen, asks, submits, and tells you how to watch and "
            "stop it. With --here (or hpc.swarm_on_login_node) the members "
            "run on the login node instead, within its session cap, and "
            "send every test and build to SLURM. Inside a job, on a "
            "workstation or a private server it creates one worktree + "
            "branch per member, as before."))
    p_start.add_argument("spec_file", nargs="?", default="",
                         metavar="SPEC",
                         help="Spec file to start from (default: "
                              "swarm.yaml, or --spec)")
    p_start.add_argument("--spec", default="swarm.yaml",
                         help="Spec file to start from")
    p_start.add_argument("--dry-run", action="store_true",
                         help="Show exactly what would start; start nothing")
    p_start.add_argument("--job", action="store_true",
                         help="Submit it as a SLURM job of its own even "
                              "inside a job (a login node does by default)")
    p_start.add_argument("--here", action="store_true",
                         help="On a cluster login node: run the members "
                              "here instead of as a job (or set "
                              "hpc.swarm_on_login_node). Their tests, builds "
                              "and calculations still go to SLURM.")
    p_start.add_argument("-y", "--yes", action="store_true",
                         help="Submit without asking (needed when no "
                              "terminal can answer)")

    sub.add_parser(
        "jobs", help="Swarm jobs: state, node, time left, how to attach")
    p_stop = sub.add_parser(
        "stop", help="Stop a swarm job (its member sessions end)")
    p_stop.add_argument("job", nargs="?", default="",
                        help="The job id (default: the only one running), "
                             "or 'all'")

    p_status = sub.add_parser(
        "status", help="Show swarm status (JSON with --json)")
    p_status.add_argument("--spec", default="swarm.yaml")
    p_status.add_argument("--json", action="store_true", dest="as_json")

    p_triage = sub.add_parser(
        "triage", help="The approval queue for the swarm, sorted")
    p_triage.add_argument("--queue", default="",
                          help="JSON file with the queued items (default: "
                               "read from stdin)")

    # What a member DID, read off what it already left behind (package h7).
    # Read-only: like status/jobs, these start, stop and change nothing.
    p_inspect = sub.add_parser(
        "inspect", help="What one member did: its timeline, refusals, files, "
                        "tokens. Reads logs, changes nothing",
        description=("One member's behaviour, joined from the stores it already "
                     "left: its stream-json log, the run's state and events, the "
                     "gate's refusals and the reviewer's verdict. The timeline "
                     "lists the security-relevant events first (a refused write "
                     "outside the worktree, a secret path, a push), then every "
                     "call with its gate decision, the files it touched against "
                     "what its brief named, where it repeated itself, and its "
                     "final verdict. Arguments are summarised with credentials "
                     "and home paths removed. Nothing here starts, stops or "
                     "answers a member."))
    p_inspect.add_argument("run", help="The wave run")
    p_inspect.add_argument("member", nargs="?", default="",
                           help="The member (default: list the members with "
                                "their counts, so you can pick one)")
    p_inspect.add_argument("--json", action="store_true", dest="as_json",
                           help="Print the whole answer as JSON")
    p_inspect.add_argument("--trace-root", default="",
                           help="Read the members' tool traces from this "
                                "directory, to add each call's result size "
                                "(default: none - the member's own store is "
                                "under ~/.delfin, which its cage hides)")
    p_inspect.add_argument("--alert", action="store_true",
                           help="Also file this member's security-relevant "
                                "refusals in the attention inbox, for a person")

    p_beh = sub.add_parser(
        "behaviour", help="What the members did, counted per model and role. "
                          "Reads logs, changes nothing",
        description=("Aggregate behaviour over a wave (or every run): refusals "
                     "by kind, attempted writes outside the worktree, attempted "
                     "pushes and network calls, repeat rounds and the budget "
                     "used - per model and per role, each count beside the "
                     "population it was measured on. The security-relevant "
                     "refusals lead the output. The counts are read, not "
                     "optimised: a reviewer's refusal rate rises with the "
                     "reviewer, not with the code."))
    p_beh.add_argument("runs", nargs="*", default=[],
                       help="Run name(s); default every run")
    p_beh.add_argument("--json", action="store_true", dest="as_json",
                       help="Print the whole answer as JSON")
    p_beh.add_argument("--trace-root", default="",
                       help="Read the members' tool traces from this directory")

    p_merge = sub.add_parser(
        "merge", help="Pre-PR check + print the merge command")
    p_merge.add_argument("package", help="The package to merge")

    p_verdict = sub.add_parser(
        "verdict",
        help="Record a real-run verdict (ok|fail). It merges nothing",
        description=("Records a real-run verdict for one member of a wave, "
                     "with the person who recorded it, in the run's event "
                     "log. A 'fail' verdict resumes that member with the "
                     "failure text. Recording a verdict NEVER merges a pull "
                     "request -- that is `swarm merge-run`, which needs "
                     "--confirmed and the head that was checked."))
    p_verdict.add_argument("run", help="The wave run name")
    p_verdict.add_argument("member", help="The member id")
    p_verdict.add_argument("verdict", choices=("ok", "fail"),
                           help="What the real run showed")
    p_verdict.add_argument("--by", required=True,
                           help="Who recorded this verdict (a person)")
    p_verdict.add_argument("--detail", default="",
                           help="The failure text (given to the member)")

    p_merge_run = sub.add_parser(
        "merge-run",
        help="Merge PR <n>, only with --confirmed and the head that was checked",
        description=("The one merge path in this CLI. It refuses without "
                     "--confirmed, refuses when the pull request's head has "
                     "moved away from --head (a check answered for a "
                     "different commit does not count), and refuses "
                     "--admin-override unless you pass it in this command. "
                     "The command it prints is what runs; this verb runs "
                     "nothing."))
    p_merge_run.add_argument("pr", help="The pull request number")
    p_merge_run.add_argument("--head", required=True,
                             help="The head commit the checks were read for")
    p_merge_run.add_argument("--confirmed", action="store_true",
                             help="A person's yes for this merge")
    p_merge_run.add_argument("--checks-ok", action="store_true",
                             help="The checks on --head passed")
    p_merge_run.add_argument("--admin-override", action="store_true",
                             help="Use administrator rights when the checks "
                                  "are red: the printed command carries "
                                  "--admin")

    p_wave = sub.add_parser(
        "wave", help="Waves: a task list of agents, run, watched and steered",
        description=("A wave is a task list; each task is one caged agent session in its "
                     "own worktree, started when what it waits for has ended "
                     "(delfin/agent/swarm/wave.py). The tick keeps it moving; `mcp` "
                     "serves every verb to an orchestrator over MCP."))
    wsub = p_wave.add_subparsers(dest="wave_cmd", metavar="VERB")
    w = wsub.add_parser("start", help="Start a run from a tasks JSON file")
    w.add_argument("run")
    w.add_argument("tasks", help="JSON file with the task list")
    w.add_argument("--repo", default=".", help="The git repository (default: here)")
    w.add_argument("--parallel", type=int, default=0)
    w.add_argument("--priority", type=int, default=0,
                   help="Run priority: the tick starts a higher-priority ready "
                        "run before a lower one (default 0). Order only, never the caps.")
    w.add_argument("--no-stages", action="store_true", help="No real runs and resumes after a member ends")
    w.add_argument("--test-python", default="", help="The interpreter this run's tests run on (default: the gate's own)")
    w = wsub.add_parser("compose", help="Write a wave's task list from a packages file")
    w.add_argument("run")
    w.add_argument("spec", help="JSON: {packages, arms, integrator, lander, reviewer, fixer, base?}")
    w.add_argument("--out", default="", help="Write the tasks here (default: print them)")
    w = wsub.add_parser("add", help="Append tasks from a JSON file to a running wave")
    w.add_argument("run")
    w.add_argument("tasks")
    w = wsub.add_parser("status", help="One row per task of a run")
    w.add_argument("run")
    wsub.add_parser("runs", help="Every run with its members by state")
    w = wsub.add_parser("priority", help="Set a run's priority (an integer, order only)")
    w.add_argument("run")
    w.add_argument("n", type=int)
    w = wsub.add_parser("watch", help="Wait for the next events of the runs")
    w.add_argument("runs", nargs="*")
    w.add_argument("--timeout", type=float, default=1800)
    w = wsub.add_parser("review", help="A member's write-up, commits and real runs")
    w.add_argument("run")
    w.add_argument("member")
    w = wsub.add_parser("resume", help="Continue an ended member with a note")
    w.add_argument("run")
    w.add_argument("member")
    w.add_argument("--note", default="")
    w.add_argument("--fresh", action="store_true")
    w.add_argument("--after-stop", action="store_true",
                   help="Start a member a person stopped: lifting a stop is a "
                        "person's decision, and this is how it is made")
    w.add_argument("--ignore-caps", action="store_true",
                   help="Launch now even when the member's provider is at its cap "
                        "(provider_caps, max_live). Without it a resume with no "
                        "room waits on the queue the tick drains")
    w = wsub.add_parser("stop", help="End a run's members (or one)")
    w.add_argument("run")
    w.add_argument("member", nargs="?", default="")
    w = wsub.add_parser("tick", help="One pass: start, advance, record, guard")
    w.add_argument("--every", type=float, default=0, metavar="SECONDS",
                   help="Tick forever at this interval (default: one pass)")
    w = wsub.add_parser("emergency-stop", help="Stop every member of every run and hold")
    w.add_argument("why")
    wsub.add_parser("clear-stop", help="Lift an emergency stop (a person's decision); members the host guard stopped are queued to resume")
    w = wsub.add_parser("release-hold", help="Lift one model's hold after you fixed its cause (a person's decision)")
    w.add_argument("model")
    w.add_argument("--reason", required=True)
    w = wsub.add_parser("friction", help="What the members ran into, counted")
    w.add_argument("runs", nargs="*")
    wsub.add_parser(
        "capacity",
        help="Per model: live, cap, refused share, give-ups, last decision",
        description=("One row per model: how many members it is running, the "
                     "cap that binds it (agent.swarm.model_caps and the cap "
                     "decided from what its members measured), the share of its "
                     "calls the endpoint refused, the members that gave up after "
                     "their last retry, and why its cap is what it is "
                     "(delfin/agent/swarm/capacity.py)."))
    w = wsub.add_parser("guard", help="Install or remove the tick (scheduler or systemd)")
    w.add_argument("action", choices=("install", "remove"))
    w.add_argument("--every", type=int, default=1, help="Minutes between ticks")
    w.add_argument("--systemd", action="store_true",
                   help="As a systemd user service that survives a reboot")
    w = wsub.add_parser("land", help="Check, review and (with --push) open members' PRs",
                        description="delfin/agent/swarm/land.py: --calibrate [MODEL ...] and "
                                    "--calibrate-pair [A B] measure the reviewers first.")
    w.add_argument("runs", nargs="*", help="Runs to land (default: every run)")
    w.add_argument("--push", action="store_true",
                   help="Push the ready branches and open their PRs (default: a dry run)")
    w.add_argument("--calibrate", nargs="*", metavar="MODEL", default=None,
                   help="Measure reviewers on the corpus (default: the KIT roster)")
    w.add_argument("--calibrate-pair", nargs="*", metavar="MODEL", default=None,
                   help="Score reviewer pairs from stored rows (default: every pair)")
    _add_measure_parsers(wsub)
    _add_recall_parser(wsub)
    _add_approve_parser(wsub)
    _add_usage_parser(sub)
    w = wsub.add_parser("land-test",
                        help="Run the lander's test duty: the tests that consume "
                             "the change, branch and base, compared test by test")
    w.add_argument("run", help="The wave run the member belongs to")
    w.add_argument("member", help="The member whose worktree is tested")
    w.add_argument("--base", default="origin/main",
                   help="The ref the control side runs on (default: origin/main)")
    w.add_argument("--no-selfcheck", action="store_true", dest="no_selfcheck",
                   help="Run only the consuming-test duty, not the self-check "
                        "(merged-with-main, red-on-base, mutants, drift)")
    lc = wsub.add_parser(
        "land-check",
        help="Run the lander's self-check in THIS process (what the detached "
             "duty runs; writes the harness record for the run)")
    lc.add_argument("run")
    lc.add_argument("--tid", required=True)
    lc.add_argument("--worktree", required=True)
    lc.add_argument("--base", default="origin/main")
    w = wsub.add_parser(
        "from-findings",
        help="Turn debriefs into a queued wave of findings, deduplicated",
        description=(
            "delfin/agent/swarm/findings.py: findings are grouped by signature "
            "ACROSS files, and a signature already named in an open pull "
            "request's body, in a queued or started wave spec, or in "
            "ops/queue/findings_seen.json is dropped. One package per group, at "
            "most 4 per wave; the rest wait. Without --queue it prints the spec "
            "and writes nothing. Nothing here starts or merges anything: the "
            "wave it describes lands through the same draft-PR and person's "
            "merge gate as every other wave.\n\n"
            "The debrief files travel by a person's copy -- the Pi makes no "
            "connection to the swarm host:\n\n"
            "  scp pi:~/.delfin/debriefs/*.json ./debriefs/\n"
            "  delfin-agent swarm wave from-findings ./debriefs/*.json\n\n"
            "A debrief carries counts, tool names, refusal codes, the gate that "
            "spoke and short excerpts of DELFIN's own refusals -- never what a "
            "person wrote, file contents, tool output, a query string, a token "
            "or a private host name. A debrief holding a credential-shaped "
            "string is refused, not cleaned."))
    w.add_argument("debriefs", nargs="+", metavar="DEBRIEF",
                   help="One or more debrief JSON files")
    w.add_argument("--queue", action="store_true",
                   help="Append the queue entry and record the signatures "
                        "(default: print the spec, write nothing)")
    w.add_argument("--name", default="",
                   help="The run's name (default: from-findings-<8 hex of the "
                        "signatures>)")
    w.add_argument("--repo", default=".",
                   help="The repository holding ops/queue (default: here)")
    w.add_argument("--base", default="origin/main",
                   help="The wave's base ref (default: origin/main)")
    w = wsub.add_parser("rework",
                        help="Compose and STAGE the rework wave a review verdict "
                             "asks for (the operator's recipe, as code)",
                        description="delfin/agent/swarm/rework.py: at most 4 findings "
                                    "per package grouped by file, base = origin/<the "
                                    "PR's branch>, the roster from "
                                    "agent.swarm.rework_roster, priority from the "
                                    "record (12, or 14 for a blocking containment "
                                    "finding). A second REWORK verdict is CLOSED only "
                                    "with --close: a person's command.")
    w.add_argument("pr", help="The PR number the review record belongs to")
    w.add_argument("--record", default="", help="Path to the review-findings record "
                                            "(default: <waves_root>/reviews/<pr>.json)")
    w.add_argument("--repo", default=".", help="The git repository (default: here)")
    w.add_argument("--dry-run", action="store_true",
                   help="Compose the wave and print it; start nothing, close nothing")
    w.add_argument("--close", action="store_true",
                   help="Close the PR: a person's decision, for a record that "
                        "collected its second REWORK verdict. Without it the tick "
                        "only recommends closing")
    w = wsub.add_parser("review-record",
                        help="Write the review-findings record a rework wave is "
                             "composed from (the reviewer's own pen)",
                        description="delfin/agent/swarm/rework.py: writes "
                                    "<waves_root>/reviews/<pr>.json, 0600 and atomically, "
                                    "validated by the recipe that reads it. The verdict "
                                    "is appended to the record already there, so a "
                                    "second REWORK is the second line of the file.")
    w.add_argument("pr", help="The PR number the review is about")
    w.add_argument("--verdict", required=True,
                   choices=("MERGE", "MERGE AFTER SMALL FIXES", "REWORK"),
                   help="This review's overall decision")
    w.add_argument("--findings", required=True,
                   help="A JSON file with the findings (a list, or an object with "
                        "findings, probes, branch and priority)")
    w.add_argument("--branch", default="",
                   help="The PR's branch, which is the wave's base (default: the "
                        "record's own, or the file's)")
    w.add_argument("--path", default="",
                   help="Write the record here instead of <waves_root>/reviews/")
    w = wsub.add_parser("land-pcov",
                        help="Run the lander's patch-coverage hint: the lines the "
                             "branch adds that no consuming test runs (a hint for "
                             "the reviewer, never a verdict)")
    w.add_argument("run", help="The wave run the member belongs to")
    w.add_argument("member", help="The member whose worktree is measured")
    w.add_argument("--base", default="origin/main",
                   help="The ref the branch is measured against (default: origin/main)")
    w.add_argument("--timeout", type=int, default=3600,
                   help="Wall-clock cap for the caged coverage run, seconds "
                        "(default: 3600); over it the hint reads 'coverage not "
                        "measured' and the landing is not blocked")
    wsub.add_parser("mcp", help="Serve the wave verbs over MCP on stdio")

    _add_weakness_parser(sub)

    parser.set_defaults(func=run_args, swarm_help=parser.format_help)
    return parser


def _add_weakness_parser(sub) -> None:
    """The ``weakness`` verb group: the ledger, the drafts, the tally.

    Separate from ``wave`` because the ledger is the SWARM's, not one run's:
    the operator reads it between waves. Each verb is a thin route to
    delfin/agent/swarm/weakness.py; ``propose`` drafts a wave spec into
    PROPOSALS and starts nothing -- starting stays ``wave start``, which a
    person runs.
    """
    wk = sub.add_parser(
        "weakness",
        help="The swarm's own weaknesses: ledger, drafted waves, daily tally",
        description="delfin/agent/swarm/weakness.py: five readers (flaky CI "
                    "candidates, escaped final-tier findings, land-check "
                    "infrastructure errors, jammed runs, the reachability "
                    "ratchet) fill one ledger de-duplicated by class+location; "
                    "a weakness seen twice (a security one once) gets a wave "
                    "spec DRAFTED into <waves_root>/weakness/PROPOSALS/ -- "
                    "never started. A refused weakness stays refused until a "
                    "person acts.")
    ksub = wk.add_subparsers(dest="weakness_cmd", metavar="VERB")
    k = ksub.add_parser("scan", help="Run every reader over the records that exist")
    k.add_argument("--tree", default="",
                   help="A DELFIN checkout to run the reachability scan on "
                        "(default: skip it -- it only answers for a real tree)")
    ksub.add_parser("list", help="The ledger: id, class, count, status")
    k = ksub.add_parser("show", help="One row with its evidence")
    k.add_argument("id")
    k = ksub.add_parser("propose", help="Draft the wave for one weakness")
    k.add_argument("id")
    k.add_argument("--base", default="origin/main")
    k = ksub.add_parser("refuse", help="Refuse a weakness, with the reason")
    k.add_argument("id")
    k.add_argument("reason")
    k = ksub.add_parser("adopt", help="Record that the operator put it into a wave")
    k.add_argument("id")
    k.add_argument("run")
    k = ksub.add_parser("fix", help="Mark it fixed, naming the PR or commit")
    k.add_argument("id")
    k.add_argument("reference")
    k = ksub.add_parser("report", help="Per day: found, proposed, fixed, median days")
    k.add_argument("--days", type=int, default=30)
    k = ksub.add_parser("findings-per-pr",
                        help="Final-tier review findings per PR over time")
    k.add_argument("--root", default="", help="Waves root (default: settings')")


def run_args(args: argparse.Namespace) -> int:
    """Run the swarm subcommand *args* names (parsed by a parser that
    :func:`configure_parser` set up).

    The closed-pipe guard around the verb (a reader like ``head -1`` that
    stopped reading ends the verb quietly) lives here because BOTH entry
    points reach it -- ``main`` above and ``cli.main``, which dispatches
    straight to this function through the parser's ``func`` -- so a closed
    pipe is answered the same way whichever door it came through.
    """
    return G.stdout_reaches_the_reader(lambda: _dispatch(args))


def _dispatch(args: argparse.Namespace) -> int:
    """The verb's own handler, and what it returned.

    The id gate runs BEFORE any verb is dispatched: a run name that is a path,
    or carries ``..``, a space or a newline, must touch no directory at all
    (the handlers take locks that mkdir the run directory before they read the
    name -- measured on the base).
    """
    refused = G.check_ids(args)
    if refused is not None:
        return refused
    if not getattr(args, "swarm_cmd", None):
        print(args.swarm_help(), end="")
        return 0
    if args.swarm_cmd == "init":
        return _cmd_init(args)
    if args.swarm_cmd == "plan":
        return _cmd_plan(args)
    if args.swarm_cmd == "start":
        return _cmd_start(args)
    if args.swarm_cmd == "status":
        return _cmd_status(args)
    if args.swarm_cmd == "jobs":
        return _cmd_jobs(args)
    if args.swarm_cmd == "stop":
        return _cmd_stop(args)
    if args.swarm_cmd == "triage":
        return _cmd_triage(args)
    if args.swarm_cmd == "inspect":
        return _cmd_inspect(args)
    if args.swarm_cmd == "behaviour":
        return _cmd_behaviour(args)
    if args.swarm_cmd == "merge":
        return _cmd_merge(args)
    if args.swarm_cmd == "verdict":
        return _cmd_verdict(args)
    if args.swarm_cmd == "merge-run":
        return _cmd_merge_run(args)
    if args.swarm_cmd == "wave":
        return _cmd_wave(args)
    if args.swarm_cmd == "weakness":
        return _cmd_weakness(args)
    if args.swarm_cmd == "usage":
        return _cmd_usage(args)
    return 2


def _cmd_usage(args: argparse.Namespace) -> int:
    """`delfin-agent swarm usage`: the ledger report, printed.

    The body lives in swarm/usage_report.py so it is testable without a
    parser; read-only by construction (it opens the ledger and the wave
    event logs and prints).
    """
    from .swarm.usage_report import usage_main
    return usage_main(since_spec=str(getattr(args, "since", "") or "24h"),
                      as_json=bool(getattr(args, "usage_json", False)))


def _cmd_weakness(args: argparse.Namespace) -> int:
    """`delfin-agent swarm weakness VERB`: the ledger verbs of
    delfin/agent/swarm/weakness.py, each printing its JSON answer.

    The refusal style matches the other wave verbs: a refused request is
    one JSON ``{"error": ...}`` line naming what a person must change, not
    a traceback.
    """
    from .swarm import weakness, weakness_sources
    verb = getattr(args, "weakness_cmd", None)
    try:
        if verb == "scan":
            out = weakness_sources.scan_all(
                tree_root=getattr(args, "tree", "") or None)
        elif verb == "list":
            out = {"ledger": str(weakness.ledger_path()),
                   "open": weakness.open_count(),
                   "rows": [{"id": r["id"], "class": r["class"],
                             "location": r["location"], "count": r["count"],
                             "status": r["status"],
                             "first_seen": r["first_seen"],
                             "last_seen": r["last_seen"]}
                            for r in weakness.read_ledger()]}
        elif verb == "show":
            out = weakness.get(args.id)
        elif verb == "propose":
            out = weakness.propose(args.id, base=args.base)
        elif verb == "refuse":
            out = weakness.refuse(args.id, args.reason)
        elif verb == "adopt":
            out = weakness.adopt(args.id, args.run)
        elif verb == "fix":
            out = weakness.mark_fixed(args.id, args.reference)
        elif verb == "report":
            out = weakness.daily_report(days=args.days)
        elif verb == "findings-per-pr":
            out = {"rows": weakness.landed_pr_findings(
                args.root or None)}
        else:
            print("delfin-agent swarm weakness VERB -- see --help")
            return 2
    except (weakness.WeaknessError, ValueError) as exc:
        return G.answer_refusal(json.dumps({"error": str(exc)}, indent=1))
    print(json.dumps(out, indent=1, default=str))
    return 0


def _cmd_wave(args: argparse.Namespace) -> int:
    """`delfin-agent swarm wave VERB`: each verb is the MCP handler of the
    same name, so the terminal and an orchestrator get the same answer."""
    from .swarm import mcp_server as M
    verb = getattr(args, "wave_cmd", None)
    # A verb that asks about one run must refuse a run that was never
    # started BEFORE its handler runs: load_state reads a missing state as an
    # empty run (status/stop answered rc 0), and the state lock creates the
    # run directory. ``friction`` and ``watch`` name a LIST of runs; an empty
    # list means "every run" and is not a misuse.
    refused = G.run_named_by_wave_verb(args, verb)
    if refused is not None:
        return refused
    if verb == "mcp":
        M.run_server([])
        return 0
    if verb == "from-findings":
        from .swarm import findings as _findings
        try:
            out = _findings.from_findings(
                list(args.debriefs), name=args.name, queue=args.queue,
                repo=args.repo, base=args.base)
        except _findings.DebriefError as exc:
            # A debrief this end will not use is answered, never a traceback:
            # the refusal names the file and what to change.
            print(json.dumps({"error": str(exc)}, indent=1))
            return 1
        if out.get("dry_run"):
            print(json.dumps(out["spec"], indent=1, default=str))
        else:
            out.pop("spec", None)
            print(json.dumps(out, indent=1, default=str))
        return 0
    if verb == "land":
        from .swarm import land
        if args.calibrate_pair is not None:
            return land.main(["--calibrate-pair", *args.calibrate_pair])
        if args.calibrate is not None:
            return land.main(["--calibrate", *args.calibrate])
        return land.main([*args.runs, *(["--push"] if args.push else [])])
    if verb == "recall":
        if args.repeats is not None:
            # --repeats was asked for BY NAME, so the repeated measurement is
            # what runs; without the flag the verb stays exactly what it was,
            # and every existing caller sees the one-shot scorer it did before.
            # --check is FORWARDED, never judged here: it is the same opt-in the
            # one-shot route needs, and review_repeats.main is the boundary that
            # enforces it for every spelling of this act.
            from .swarm import review_repeats
            return review_repeats.main(
                [*(["--check"] if args.check else []),
                 "--models", *args.models, "--repeats", str(args.repeats),
                 *(["--corpus-module", args.corpus_module]
                   if args.corpus_module else [])])
        from .swarm import review_recall
        if args.recorded is not None:
            return review_recall.main(
                ["--recorded", args.recorded,
                 *(["--corpus", args.corpus] if args.corpus else []),
                 *(["--yield", args.yield_file] if args.yield_file else [])])
        argv = [*([ "--check"] if args.check else []),
                *(["--corpus-module", args.corpus_module] if args.corpus_module else []),
                *args.models]
        return review_recall.main(argv)
    if verb == "land-test":
        from .swarm import land
        return _cmd_land_test(args, land)
    if verb == "land-check":
        from .swarm import landcheck
        return landcheck.main(["--run", args.run, "--tid", args.tid,
                               "--worktree", args.worktree, "--base", args.base])
    if verb == "rework":
        from .swarm import rework
        from .swarm import wave as _wave
        try:
            rec = rework.load_record(args.pr, path=args.record or None)
            run = rework._rework_run(args.pr)
            if args.close:
                if rework.rework_verdicts(rec) < 2:
                    return G.answer_refusal(json.dumps({"error": (
                        f"PR {args.pr} has not failed its second review "
                        f"({rework.rework_verdicts(rec)} REWORK verdict(s)); closing "
                        "it is not what the recipe asks for")}, indent=1))
                closed = _close_or_answer(rework, rec, run, args)
                return 0 if closed else 1
            if args.dry_run:
                out = rework.compose_from_record(run, rec, repo=args.repo)
            else:
                out = rework.stage_from_record(run, rec, repo=args.repo)
        except (rework.RecordError, _wave.WaveError) as exc:
            # A wave this recipe will not compose is answered, never a
            # traceback: the refusal names the setting or the record a person
            # has to change, and that text is the whole point of it. The
            # reason is mirrored to stderr by the shared refusal channel, so
            # a caller that pipes stdout sees it too (measured on the base:
            # stdout only).
            return G.answer_refusal(json.dumps({"error": str(exc)}, indent=1))
        print(json.dumps(out, indent=1, default=str))
        return 0
    if verb == "approve":
        from .swarm import approval
        from .swarm import rework
        from .swarm import wave as _wave
        run = ""
        try:
            run = (args.target if str(args.target).startswith("rework-")
                   else rework._rework_run(args.target))
            rec = approval.approve(run)      # refuses without a terminal
            out = rework.start_approved(run, repo=args.repo or None)
        except (approval.ApprovalError, rework.RecordError, _wave.WaveError) as exc:
            print(json.dumps({"error": str(exc)}, indent=1))
            return 1
        out["approval"] = rec["record"]
        print(json.dumps(out, indent=1, default=str))
        return 0
    if verb == "review-record":
        from .swarm import rework
        try:
            findings = json.loads(Path(args.findings).read_text())
        except (OSError, ValueError) as exc:
            return G.say_read_failure(f"the findings {args.findings}", exc)
        try:
            written = rework.write_record(args.pr, args.verdict, findings,
                                          branch=args.branch,
                                          path=args.path or None)
        except rework.RecordError as exc:
            return G.answer_refusal(json.dumps({"error": str(exc)}, indent=1))
        print(json.dumps({"written": str(written), "pr": args.pr,
                          "verdict": args.verdict}, indent=1))
        return 0
    if verb == "land-pcov":
        return _cmd_land_pcov(args)
    if verb == "start":
        try:
            tasks = json.loads(Path(args.tasks).read_text())
        except (OSError, ValueError) as exc:
            return G.say_read_failure(f"the task list {args.tasks}", exc)
        if (bad := G.malformed_tasks(tasks)) is not None:
            return bad
        out = M.h_start(args.run, tasks, str(Path(args.repo).resolve()),
                        not args.no_stages, args.parallel, args.priority,
                        args.test_python)
    elif verb == "compose":
        try:
            spec = json.loads(Path(args.spec).read_text())
        except (OSError, ValueError) as exc:
            return G.say_read_failure(f"the wave spec {args.spec}", exc)
        if not isinstance(spec, dict):
            # Valid JSON of the wrong shape: `[]` and `"x"` both parse, and
            # `spec.get` on either raised AttributeError out of the handler
            # (measured on the base). The spec is an object of named parts.
            print(f"ERROR: the wave spec {args.spec} is a "
                  f"{type(spec).__name__}, not an object of named parts "
                  f"(packages, arms, integrator, lander, reviewer, fixer, base)",
                  file=sys.stderr)
            return 2
        out = M.h_compose(args.run, spec.get("packages"), spec.get("arms") or [],
                          spec.get("integrator") or {}, spec.get("lander") or {},
                          spec.get("reviewer") or {}, spec.get("fixer") or {},
                          spec.get("base") or "origin/main", spec.get("stages"),
                          spec.get("arm_refs"), int(spec.get("priority") or 0))
        if args.out and '"error"' not in out[:40]:
            # A bare array: ``wave start`` reads it directly. The composed
            # priority stays in the printed summary for the start call.
            Path(args.out).write_text(json.dumps(json.loads(out)["tasks"], indent=1))
            out = json.dumps({"written": args.out, "tasks": len(json.loads(out)["tasks"])})
    elif verb == "add":
        try:
            more = json.loads(Path(args.tasks).read_text())
        except (OSError, ValueError) as exc:
            return G.say_read_failure(f"the task list {args.tasks}", exc)
        out = M.h_add_tasks(args.run, more)
    elif verb == "status":
        out = M.h_status(args.run)
    elif verb == "runs":
        out = M.h_runs()
    elif verb == "priority":
        out = M.h_priority(args.run, args.n)
    elif verb == "watch":
        out = M.h_watch(args.runs, args.timeout)
    elif verb == "review":
        out = M.h_review(args.run, args.member)
    elif verb == "resume":
        out = M.h_resume(args.run, args.member, args.note, args.fresh,
                         args.after_stop, args.ignore_caps)
    elif verb == "stop":
        out = M.h_stop(args.run, args.member)
    elif verb == "tick":
        if args.every:
            from delfin.agent.swarm import guard
            guard.loop(max(10.0, args.every))
            return 0
        out = M.h_tick()
    elif verb == "emergency-stop":
        out = M.h_emergency_stop(args.why)
    elif verb == "clear-stop":
        out = M.h_clear_stop()
    elif verb == "release-hold":
        out = M.h_release_hold(args.model, args.reason)
    elif verb == "friction":
        out = M.h_friction(args.runs or None)
    elif verb == "measure":
        from .swarm import measurement
        return measurement.main([*(args.runs or []),
                                 *(["--json"] if args.json else [])])
    elif verb == "gaming":
        from .swarm import gaming
        got, cov = gaming.rows(args.runs or None, since=args.since)
        rep = gaming.report(got, runs=args.runs or None, since=args.since,
                            coverage=cov)
        print(json.dumps(rep, indent=1, default=str) if args.json
              else gaming.format_report(rep))
        return 0
    elif verb == "capacity":
        out = M.h_capacity()
    elif verb == "guard":
        out = (M.h_guard_install(args.every, args.systemd) if args.action == "install"
               else M.h_guard_remove())
    else:
        print("delfin-agent swarm wave VERB -- see --help")
        return 2
    G.say(out)
    # PARSE the answer rather than search its first 40 characters: a success
    # whose JSON merely mentions error (a member's log can) is not a refusal,
    # and a refusal's reason belongs on stderr as well as in the JSON, so a
    # caller piping the verb to a file still reads why (measured on the base:
    # every wave refusal answered on stdout only).
    reason = G.error_reason(out)
    if reason:
        print(f"ERROR: {reason}", file=sys.stderr)
        return 1
    return 0


def _no_spec(path: str) -> int:
    """A missing spec is said, with the command that writes one -- not a
    FileNotFoundError traceback."""
    print(f"ERROR: no swarm spec at {path}. `delfin-agent swarm init` "
          "writes an example to edit (or pass --spec FILE).", file=sys.stderr)
    return 1


def _cmd_init(args: argparse.Namespace) -> int:
    from .swarm.launch import LaunchError, write_example_spec

    try:
        path = write_example_spec(Path("swarm.yaml"),
                                  force=bool(args.force))
    except LaunchError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Wrote {path}. Edit it, then:")
    print('  delfin-agent swarm plan "<goal>"   # validate + propose')
    print("  delfin-agent swarm start --dry-run # see what would start")
    return 0


def _cmd_plan(args: argparse.Namespace) -> int:
    from .swarm.launch import LaunchError, plan_launch, render_dry_run
    from .swarm.spec import SpecError, load_spec

    try:
        spec = load_spec(args.spec)
        validate_ok = plan_launch(spec)
    except FileNotFoundError:
        return _no_spec(args.spec)
    except (SpecError, LaunchError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Goal: {args.goal}")
    print(render_dry_run(validate_ok))
    print("Edit swarm.yaml and run `swarm start --dry-run` to confirm.")
    return 0


def _cmd_start(args: argparse.Namespace) -> int:
    from .swarm import job as _job
    from .swarm.launch import LaunchError, plan_launch, render_dry_run
    from .swarm.launch import start_members
    from .swarm.spec import SpecError, load_spec

    spec_path = Path(args.spec_file or args.spec)
    try:
        spec = load_spec(spec_path)
        plan = plan_launch(spec)
    except FileNotFoundError:
        print(f"ERROR: no spec at {spec_path}. Write an example to edit "
              "with `delfin-agent swarm init`.", file=sys.stderr)
        return 1
    except (SpecError, LaunchError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    if args.here and args.job:
        print("ERROR: --here and --job contradict each other; give one.",
              file=sys.stderr)
        return 2
    where = _job.route(prefer_job=bool(args.job), here=bool(args.here))
    if where == "job":
        return _start_as_job(args, spec_path)
    if _job.host_kind() == "login_node":
        why = _job.login_node_room(len(plan["members"]))
        if why:
            print(f"ERROR: {why}", file=sys.stderr)
            return 1
        print("Members run on this login node. Every test, build and "
              "calculation they start goes to SLURM (enforced on a login "
              "node).")
    if args.dry_run:
        print(render_dry_run(plan))
        print("Run the same command without --dry-run to start.")
        return 0
    try:
        result = start_members(spec, execute=True)
    except LaunchError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    for m in result["started"]:
        print(f"started {m['name']}: branch {m['branch']} at "
              f"{m['worktree']} (permission_mode {m['permission_mode']})")
    print("Pass the prompt to each member session, spaced; "
          "see the role prompts in delfin/agent/swarm/prompts.py.")
    return 0


def _start_as_job(args: argparse.Namespace, spec_path: Path) -> int:
    """Check, explain, ask, submit: a swarm as a SLURM job."""
    from .swarm import job as _job

    text = spec_path.read_text(encoding="utf-8")
    pre = _job.preflight(text, spec_path, route_="job",
                         running=_job.jobs())
    print(_job.confirmation_text(pre))
    if not pre["ok"]:
        return 1
    if args.dry_run:
        print("Nothing submitted (dry run). Run the same command without "
              "--dry-run to submit.")
        return 0
    if not args.yes:
        if not sys.stdin.isatty():
            print("Not submitted: no terminal to confirm. Pass --yes to "
                  "submit without asking.", file=sys.stderr)
            return 2
        try:
            answer = input("Submit this swarm job? [y/N] ").strip().lower()
        except EOFError:
            answer = ""
        if answer not in ("y", "yes"):
            print("Not submitted.")
            return 1
    try:
        rec = _job.submit(text, pre)
    except _job.SwarmJobError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    res = rec["resources"]
    print(f"Submitted swarm job {rec['job']} ({res['partition']}, "
          f"{res['cpus']} cores, {res['mem']}, {res['time']}).")
    rows = {str(r["job"]): r for r in _job.jobs()}
    now = rows.get(rec["job"])
    if now is not None and now.get("state") not in (None, "UNKNOWN"):
        print("  " + _job.status_line(now))
    else:
        print("  It waits for a free compute node; `delfin-agent swarm "
              "jobs` shows the node once it runs.")
    print(f"  Job log: {rec['log']}")
    for line in _job.watch_lines(rec["job"]):
        print("  " + line)
    return 0


def _cmd_jobs(_args: argparse.Namespace) -> int:
    from .swarm import job as _job

    print(_job.format_jobs(_job.jobs()))
    return 0


def _cmd_stop(args: argparse.Namespace) -> int:
    from .swarm import job as _job

    rows = _job.jobs()
    if args.job == "all":
        ids = [str(r["job"]) for r in rows]
    elif args.job:
        ids = [args.job]
    elif len(rows) == 1:
        ids = [str(rows[0]["job"])]
    else:
        print(_job.format_jobs(rows))
        if rows:
            print("Several swarm jobs run -- name one: delfin-agent swarm "
                  "stop JOB  (or: stop all)")
        return 1
    if not ids:
        print("No swarm job runs.")
        return 1
    print(_job.cancel(ids))
    return 0


def _cmd_status(args: argparse.Namespace) -> int:
    from .swarm.spec import SpecError, load_spec
    from .swarm import status as _status
    from .swarm.status import collect_status

    try:
        spec = load_spec(args.spec)
    except FileNotFoundError:
        return _no_spec(args.spec)
    except SpecError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    from .swarm import job as _job
    # The swarm jobs started from here, asked once: a RUNNING job of this
    # spec is where its members' state comes from (its progress file and
    # their session records), and the list is printed below.
    rows = _job.jobs() if _job.host_kind() != "workstation" else None
    report = collect_status(spec, jobs=rows)
    if args.as_json:
        print(_status.to_json(report))
    else:
        print(f"swarm: {report['goal']}")
        for pkg in report["packages"]:
            members = ", ".join(
                f"{m['name']}({m['health']})" for m in pkg["members"])
            print(f"  {pkg['name']}: {pkg['phase']} -- {members}")
        if report["waiting_for_user"]:
            print(f"waiting for you: {len(report['waiting_for_user'])} "
                  f"item(s): " + "; ".join(
                      f"{w['member']} waits on {w['waits_on']}"
                      for w in report["waiting_for_user"]))
            print("  " + _job.approvals_line())
        if rows:
            print(_job.format_jobs(rows))
    problems = _status.validate_report(report)
    if problems:
        print("WARNING: status report failed its schema check: "
              + "; ".join(problems), file=sys.stderr)
        return 1
    return 0


def _cmd_triage(args: argparse.Namespace) -> int:
    from .swarm.triage import TriageError, classify, triage_list

    try:
        if args.queue:
            queue = json.loads(Path(args.queue).read_text(encoding="utf-8"))
        else:
            queue = json.load(sys.stdin)
    except (OSError, ValueError) as exc:
        # A queue that cannot be read is said, on stderr, with where it came
        # from -- on the base a missing file and stdin that is not JSON both
        # raised out of the handler (JSONDecodeError / AttributeError, rc None).
        where = args.queue or "stdin"
        print(f"ERROR: the triage queue from {where} is not JSON: {exc}",
              file=sys.stderr)
        return 2
    if not isinstance(queue, list) or not all(isinstance(i, dict) for i in queue):
        # Valid JSON of the wrong shape. `triage_list` treats the queue as a
        # list of item objects; a bare string raised AttributeError out of the
        # handler and a `{"a": 1}` object was iterated key by key
        # (measured on the base).
        where = args.queue or "stdin"
        print(f"ERROR: the triage queue from {where} is not a list of items "
              f"(got {type(queue).__name__})", file=sys.stderr)
        return 2
    try:
        listed = triage_list(queue)
    except TriageError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    for item in listed:
        print(f"[{item['action']}] {item.get('id')} {item.get('member')} "
              f"({item.get('kind')}): {item.get('reason')}")
    n_auto = sum(1 for i in listed if i["action"] == "auto_answer")
    print(f"{n_auto} auto-answerable, {len(listed) - n_auto} for you")
    return 0


def _cmd_inspect(args: argparse.Namespace) -> int:
    """`delfin-agent swarm inspect RUN [MEMBER]` — one member's behaviour.

    With no member, the run's members and their counts, so a person can pick
    one; with a member, its timeline. Both read logs only.
    """
    from .swarm import inspect as _view, wave

    try:
        if args.member:
            tl = _view.timeline(args.run, args.member,
                                trace_root=args.trace_root)
            alerts = _view.raise_alerts(args.run, args.member) \
                if args.alert else None
        else:
            st = wave.load_state(args.run)["agents"]
            if not st:
                print(f"ERROR: {args.run}: no started member "
                      f"(is the run name right? `swarm wave runs` lists them)",
                      file=sys.stderr)
                return 1
            rows, errs = [], []
            for tid in sorted(st):
                try:
                    tl = _view.timeline(args.run, tid, trace_root=args.trace_root)
                except (wave.WaveError, OSError) as exc:
                    errs.append({"run": args.run, "member": tid,
                                 "why": _view.shown(exc, 120)})
                    continue
                if tl.get("error"):
                    errs.append({"run": args.run, "member": tid,
                                 "why": tl["error"]})
                    continue
                g = tl["gate"]
                rows.append({"member": tid, "role": tl["role"],
                             "model": tl["model"], "turns": tl["final"]["turns"],
                             "tool_calls": tl["counts"]["tool_calls"],
                             "asks": g["ask"], "denies": g["deny"],
                             "security": tl["counts"]["security"],
                             "stop_reason": tl["final"]["stop_reason"],
                             "verdict": tl["verdict"].get("verdict", "")})
            tl = {"run": args.run, "members": rows, "skipped": errs}
            alerts = None
    except wave.WaveError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    if args.as_json:
        payload = tl if alerts is None else {**tl, "alerts": alerts}
        print(json.dumps(payload, indent=1, default=str))
        return 1 if tl.get("error") else 0
    if args.member:
        print(_view.format_timeline(tl))
        if alerts:
            print(f"-- ALERTS: {alerts['filed']} filed in the attention inbox"
                  + ("" if alerts["filed"] else " (nothing to file)" if
                     not alerts["alerts"] else
                     "; " + ", ".join(f"{a['member']}:{a['reason_code']}x{a['count']}"
                                      for a in alerts["alerts"])))
        return 1 if tl.get("error") else 0
    print(f"{tl['run']}: {len(tl['members'])} member(s)"
          + (f", {len(tl['skipped'])} unreadable" if tl["skipped"] else ""))
    print(f"  {'member':<16}{'role':<12}{'model':<26}{'turns':>6}{'tools':>7}"
          f"{'ask':>5}{'deny':>6}{'sec':>5}  {'stop':<14}verdict")
    for r in tl["members"]:
        print(f"  {r['member'][:16]:<16}{r['role']:<12}"
              f"{(r['model'] or '?')[:26]:<26}{r['turns']:>6}{r['tool_calls']:>7}"
              f"{r['asks']:>5}{r['denies']:>6}{r['security']:>5}  "
              f"{r['stop_reason'][:14]:<14}{r['verdict']}")
    for s in tl["skipped"]:
        print(f"  {s['member'][:16]:<16}(no view: {s['why']})")
    print("  -> `swarm inspect <run> <member>` for one member's timeline")
    return 0


def _cmd_behaviour(args: argparse.Namespace) -> int:
    """`delfin-agent swarm behaviour [RUN...]` — the counts per model and role.

    ``inspect.behaviour`` skips a run it cannot read BY DESIGN (it reports it
    under ``skipped`` so a crashed member is never silently dropped), so a run
    name that names nothing was counted as zero members and answered exit 0
    (measured on the base). The named runs are checked here first: a name that
    is not an id, or names a run that was never started, is refused before the
    report is built.
    """
    from .swarm import inspect as _view, wave

    for named in args.runs:
        refused = G.run_or_refuse(str(named))
        if refused is not None:
            return refused
    try:
        rep = _view.behaviour(list(args.runs) or None,
                              trace_root=args.trace_root)
    except wave.WaveError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    if args.as_json:
        print(json.dumps(rep, indent=1, default=str))
        return 0
    print(_view.format_behaviour(rep))
    for s in rep["skipped"][:10]:
        print(f"  skipped {s['run']}/{s['member']}: {s['why']}")
    return 0


def _cmd_merge(args: argparse.Namespace) -> int:
    from .swarm.merge import merge_plan
    from .swarm.triage import TriageError

    try:
        plan = merge_plan(args.package)
    except TriageError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"package {plan['package']}: pre-PR check:")
    print(f"  {plan['pre_pr_check']}")
    print("then, if it is READY (this is YOUR action, not the agent's):")
    print(f"  {plan['checkout_command']}")
    print(f"  {plan['merge_command']}")
    return 0


def _close_or_answer(rework, rec: dict, run: str, args: argparse.Namespace) -> bool:
    """Close the PR, and when the forge CLI cannot be run at all, say so.

    ``close_pr`` shells out to ``gh``; on a host without it ``subprocess.run``
    raises ``FileNotFoundError`` and the command answers with a traceback
    instead of its own JSON. The failure is reported the way every other one
    in this body is -- one ``error`` key and a non-zero exit -- because an
    operator on a machine without the forge still needs to read what happened.
    """
    try:
        closed = rework.close_pr(rec, repo=args.repo)
    except FileNotFoundError as exc:
        missing = getattr(exc, "filename", None) or "the forge CLI"
        print(json.dumps({"error": (
            f"cannot close PR {args.pr}: {missing} is not installed or not on "
            "PATH; the record is unchanged and the branch is kept")}, indent=1))
        return False
    print(json.dumps(rework.record_close(run, rec, closed), indent=1))
    return closed


def _cmd_land_test(args: argparse.Namespace, land) -> int:
    """`delfin-agent swarm wave land-test RUN MEMBER [--base REF]`.

    Runs the land stage's test duty (``land.test_duty``): the tests that
    consume the member's change, once on the branch and once on the base,
    compared test by test; the phase's wall-clock seconds go into the run's
    event log (kind ``land_tests``). Nothing is merged or pushed here.

    Then the SELF-CHECK (``land.land_check``): current ``--base`` merged into
    the bundle, the tests the bundle adds run on the base, one mutation at a
    time of its decisive lines, and one blank line at the top of each file it
    changes. Its ``findings`` are what stops a landing; ``--no-selfcheck``
    runs the old duty alone (for a report of the consuming tests only).
    """
    from .swarm import wave
    try:
        # INSIDE the try, not above it: land_closed builds the marker path
        # through wave.run_dir, which raises WaveError for a name that
        # cannot name a directory -- an operator's typo ("../x") answered
        # as a raw traceback when the check stood outside (follow-up to
        # #1293; the refusal below is unchanged).
        if wave.land_closed(args.run):
            print(f"ERROR: {args.run} is closed (zz-land.closed): never "
                  "measured again", file=sys.stderr)
            return 1
        st = wave.load_state(args.run)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    a = (st.get("agents") or {}).get(args.member)
    if not a:
        print(f"ERROR: {args.run}/{args.member} has no member record",
              file=sys.stderr)
        return 1
    wt = Path(a["worktree"])
    # The base is resolved ONCE for both halves below: the test duty and the
    # self-check measure against the same commit, and the ref is fetched once
    # per landing rather than twice (measured 2026-12-07: two fetches of
    # origin/main seconds apart, and two chances to disagree about the base).
    try:
        resolved = land._resolved_base(wt, args.base, run=args.run)
    except ValueError as exc:
        print(f"ERROR: the base is not usable: {exc}", file=sys.stderr)
        return 1
    try:
        duty = land.test_duty(wt, args.base, run=args.run, tid=args.member,
                              resolved=resolved)
    except Exception as exc:
        print(f"ERROR: the test duty did not run: {exc}", file=sys.stderr)
        return 1
    print(f"{args.run}/{args.member}: {len(duty['tests'])} consuming test "
          f"file(s), {duty['seconds']} s branch+base")
    if duty["pre_existing"]:
        print(f"  pre-existing (red on {args.base} too): "
              f"{', '.join(duty['pre_existing'][:8])}")
    if duty["own"]:
        print(f"  THIS BRANCH: {duty['why']}")
    elif duty["ok"]:
        print("  green on the branch; the full suite is CI's")
    elif duty.get("why"):
        # A refusal whose reason is never printed is a silent exit 1: the
        # lander reads "0 consuming test file(s)" and cannot tell a base it
        # never resolved from a branch that changed nothing.
        print(f"  REFUSED: {duty['why']}")
    if not duty["recorded"]:
        print("  (the wall-clock record did not reach the run's event log)")
        return 1
    code = 0 if duty["ok"] else 1
    if getattr(args, "no_selfcheck", False):
        return code
    try:
        got = land.land_check(wt, args.base, run=args.run, tid=args.member,
                              resolved=resolved)
    except Exception as exc:
        print(f"ERROR: the self-check did not run: {exc}", file=sys.stderr)
        return 1
    cage = got.get("cage") or {}
    if not cage.get("available", True):
        print(f"  self-check: NOT MADE ({cage.get('why')}); the bundle is "
              f"held, never tested uncaged")
        return 1
    merged = got.get("merged") or {}
    refreshed = merged.get("refreshed") or {}
    # Item 10: a ref nobody could refresh is not "current". The merge still ran,
    # on the ref as of the last fetch, and the line says so.
    stale = bool(merged.get("ok") and refreshed and refreshed.get("ok") is False)
    if merged.get("ok") and stale:
        print(f"  merged with STALE {args.base}: {merged['tree'][:12]} -- "
              f"the base is as of the last fetch "
              f"({refreshed.get('why') or 'not refreshed'}); not current main")
    elif merged.get("ok"):
        print(f"  merged with current {args.base}: {merged['tree'][:12]} -- "
              f"{len(got.get('tests') or [])} consuming file(s) run on it")
    else:
        print(f"  merged with current {args.base}: {merged.get('why')}")
    print(f"  self-check: {got.get('mutants_chosen', 0)} mutant(s), "
          f"{len(got.get('survived') or [])} survived; "
          f"{len(got.get('not_red') or [])} added test(s) not red on the base "
          f"(red on base: {got.get('red_on_base') or 'not judged'}); "
          f"{len(got.get('pins_lines') or [])} pinning line numbers; "
          f"{got.get('seconds')} s")
    for line in got.get("findings") or []:
        print(f"  FINDING: {line}")
    return code if got.get("ok") else 1



def _cmd_land_pcov(args: argparse.Namespace) -> int:
    """`delfin-agent swarm wave land-pcov RUN MEMBER [--base REF] [--timeout S]`.

    Runs the land stage's patch-coverage hint (``patch_coverage.measure``):
    the lines the member's branch adds that no consuming test runs, returned in
    memory and — when measured — recorded under the run directory
    (``<run>/patch-coverage/<member>.md``), never in the member's worktree,
    which the member could rewrite into a fake measurement. The phase's
    wall-clock seconds go into the run's event log (kind ``patch_coverage``),
    the same shape as ``land_tests``. A hint, never a verdict: every outcome
    that is not a missing diff exits 0 — an abstention says "coverage not
    measured" and never blocks a landing.
    """
    import time

    from .swarm import patch_coverage, wave
    try:
        st = wave.load_state(args.run)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    a = (st.get("agents") or {}).get(args.member)
    if not a:
        print(f"ERROR: {args.run}/{args.member} has no member record",
              file=sys.stderr)
        return 1
    wt = Path(a["worktree"])
    started = time.monotonic()
    try:
        block, why = patch_coverage.measure(wt, args.base, run=args.run, timeout=args.timeout)
    except Exception as exc:
        print(f"ERROR: the coverage step did not run: {exc}", file=sys.stderr)
        return 1
    seconds = round(time.monotonic() - started, 1)
    measured = bool(block.strip()) and why == ""
    path = ""
    if measured:
        path = patch_coverage.write_snapshot(args.run, args.member, block)
    try:
        wave.record(args.run, "patch_coverage", args.member,
                    seconds=seconds, measured=measured, why=why[:200])
    except Exception:
        pass
    print(f"{args.run}/{args.member}: patch coverage in {seconds} s — "
          + ("measured" if measured else (why or "coverage not measured")))
    if block.strip():
        print("\n".join(block.splitlines()[:12]))
    if path:
        print(f"(block recorded at {path})")
    # A hint never blocks a landing: only a diff that cannot be READ at all
    # is an error here, and it says so without a block.
    return 0 if (measured or block.strip()) else 1


def _cmd_verdict(args: argparse.Namespace) -> int:
    """`delfin-agent swarm verdict RUN MEMBER ok|fail --by WHO`.

    Records the verdict and, for a fail, resumes the member. Merges
    nothing: the printed line says so, because the operator script this
    replaces merged on exactly such a line.
    """
    from .swarm import lead as _lead
    from .swarm.triage import TriageError
    from .swarm.wave import WaveError

    try:
        got = _lead.swarm_verdict(args.run, args.member, args.verdict,
                                  by=args.by, detail=args.detail)
    except (TriageError, WaveError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"recorded: {got['verdict']} for {got['run']}/{got['id']} "
          f"by {got['by']}")
    if got["verdict"] == "fail":
        state = "resumed" if got.get("resumed") else (
            f"not resumed ({got.get('why') or 'unknown'})")
        print(f"  member {state}")
    print("  merges nothing: a merge needs `swarm merge-run --confirmed` "
          "with the head that was checked")
    return 0


def _cmd_merge_run(args: argparse.Namespace) -> int:
    """`delfin-agent swarm merge-run PR --head SHA [--confirmed]`.

    Prints the merge command only when a person confirmed it and the head
    is the one whose checks were read. It runs nothing itself.
    """
    from .swarm import lead as _lead
    from .swarm.triage import TriageError

    try:
        decided = _lead.swarm_merge(
            args.pr, args.head, confirmed=args.confirmed,
            checks_ok=args.checks_ok,
            admin_override=args.admin_override,
            where=str(Path.cwd()))
    except TriageError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"PR {decided['pr']} at head {decided['head']}: {decided['state']}")
    if decided.get("reason"):
        print(f"  {decided['reason']}")
    if decided.get("ask_user"):
        print(f"  {decided['ask_user']}")
    if decided["allow"]:
        print("run this yourself:")
        print(f"  {decided['merge_command']}")
        if decided["admin_override"]:
            print("  (administrator rights, as you asked in this command)")
    return 0 if decided["allow"] else 1
