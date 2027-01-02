"""``delfin-agent bench lh`` — grade a long-horizon session from its records.

Two verbs, both reaching the same two modules the F2 pieces already use:

``bench lh export --home DIR --session SID --out transcript.json``
    Turn a live attempt's own session records into the transcript the
    replay grades (:mod:`delfin.agent.longhorizon.export`). Prints how many
    records of each kind were exported and every record that could not
    be — a count with no account of what it left out is not a report.

``bench lh grade <task_id> transcript.json <workspace>``
    Replay that transcript and grade it
    (:func:`delfin.agent.longhorizon.runner.run_task`), writing
    ``.longhorizon_metrics.json`` and ``report.md`` into ``workspace`` —
    the artifacts ``lh_metrics_accept.py`` reads. Exit 0 on accept, 1 on
    reject, 2 on a bad invocation, the same codes ``runner.main`` uses, so
    a script cannot tell the two entry points apart.

Why both verbs and not only ``grade``: the reason a live run was not graded
before was not the grading, it was that its records were never turned into
the thing the grader reads. Splitting the verbs keeps that step visible and
made it testable on its own.

``grade`` mirrors the CLI's own seeding rule: when the workspace holds a
``.longhorizon_task.json`` (written by the task's setup script), the grade
uses the metadata THAT file declares, not the yaml's, so a live run is
graded against what was actually seeded into it (F2-R2 in
``runner.main``). Reading the yaml instead would grade a live run against a
task description the run never saw.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path


def cmd_export(args) -> int:
    """``bench lh export`` — records in a home -> a transcript on disk."""
    from .longhorizon import export

    home = Path(getattr(args, "home", "") or "").expanduser()
    session = str(getattr(args, "session", "") or "").strip()
    out_path = Path(getattr(args, "out", "") or "").expanduser()
    if not getattr(args, "home", ""):
        print("ERROR: --home is required (the attempt's own home directory)",
              file=_err())
        return 2
    if not session:
        print("ERROR: --session is required (the run's session id)", file=_err())
        return 2
    if not home.is_dir():
        # Named, not guessed: the whole failure mode this verb exists for is
        # looking in a place the records never were.
        print(f"ERROR: no such home directory: {home}", file=_err())
        return 2

    report = export.read_records(home, session)
    counts = report.get("counts") or {}
    print(f"session {session} from {report.get('state_root')}")
    print("  exported: " + "  ".join(f"{k}={counts.get(k, 0)}"
                                     for k in ("turn", "tool", "compaction")))
    ignored = int(report.get("requests_ignored") or 0)
    if ignored:
        # Said out loud: these rows are per request, not per turn, and
        # counting them as turns would multiply every token total.
        print(f"  {ignored} per-request row(s) not exported (not turn records)")
    for kind, dropped in sorted((report.get("dropped_fields") or {}).items()):
        if dropped:
            print(f"  {kind}: not passed on (the writer takes no such "
                  f"field): {', '.join(dropped)}")
    skipped = report.get("skipped_events") or []
    if skipped:
        # On stderr, with the counts staying on stdout: a skip is a caveat
        # about the transcript, and a caller piping the counts must not have
        # to parse the caveat out of them.
        print(f"  SKIPPED {len(skipped)} record(s) — the transcript does not "
              f"describe them:", file=_err())
        for entry in skipped[:20]:
            print(f"    [{entry.get('source')}] {entry.get('reason')}",
                  file=_err())
        if len(skipped) > 20:
            print(f"    ... and {len(skipped) - 20} more", file=_err())

    events = report.get("events") or []
    if not events:
        print("ERROR: no records exported for that session/home; nothing to "
              "write. Check --home (the attempt's home, not the "
              "repository) and --session.", file=_err())
        # The per-store reasons are what say WHICH half was wrong -- the home
        # or the session id. Repeating them here keeps the one message a
        # script logs from losing them.
        for entry in (report.get("skipped_events") or [])[:5]:
            print(f"    [{entry.get('source')}] {entry.get('reason')}",
                  file=_err())
        return 1
    try:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(events, indent=1), encoding="utf-8")
    except OSError as exc:
        print(f"ERROR: could not write {out_path}: {exc}", file=_err())
        return 2
    print(f"  written: {out_path} ({len(events)} event(s))")
    return 0


def cmd_grade(args) -> int:
    """``bench lh grade`` — replay a transcript and grade it in a workspace.

    The replay writes through the three REAL record writers
    (``turn_metrics``, ``tool_trace``, ``compaction_log``), which append to
    whatever store this process resolves. Graded in the operator's own home,
    a grade therefore appended a second copy of the session's records to the
    store that was already there, and the next grade of the same transcript
    read BOTH copies: measured on this branch before the redirect -- a second
    grade of a 120-call transcript reported ``tool_calls`` 240 and
    ``redone_work`` 118, and was rejected for work the run never redid.

    So the whole replay runs under a private state directory of its own
    (``RedirectedUserState``), which also means a grade reads none of the
    operator's records. Nothing is copied in or out: the grade's INPUT is the
    transcript and its OUTPUT is the workspace, so the redirect costs the
    verdict nothing -- asserted by the test that grades one transcript twice
    and demands the same numbers both times.
    """
    from . import state_paths
    from .longhorizon import runner

    task_id = str(getattr(args, "task_id", "") or "").strip()

    transcript_path = Path(getattr(args, "transcript", "") or "").expanduser()
    workspace = Path(getattr(args, "workspace", "") or "").expanduser()
    if not task_id:
        print("ERROR: a task id is required", file=_err())
        return 2
    try:
        transcript = runner._load_transcript(transcript_path)
    except (FileNotFoundError, ValueError) as exc:
        print(f"ERROR: {exc}", file=_err())
        return 2
    if not transcript:
        # A transcript of zero events would grade as "no turns, no recall"
        # and report a REJECT that measures nothing. Refused instead, with
        # the reason, so an empty export is never read as a bad run.
        print(f"ERROR: {transcript_path} holds no events; nothing to grade",
              file=_err())
        return 2

    # The seeding rule the runner's own CLI applies: what the setup script
    # wrote into the workspace is what the run was given, so it is what the
    # grade must use. A malformed seed file is refused rather than silently
    # falling back to the yaml -- that would grade against a task the run
    # never saw.
    seeded = None
    seed_file = workspace / ".longhorizon_task.json"
    if seed_file.is_file():
        try:
            seeded = json.loads(seed_file.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            print(f"ERROR: unreadable seed file {seed_file}: {exc}", file=_err())
            return 2

    # The replay runs in a private state directory of its own: see the
    # docstring. ``mkdtemp`` so two grades in one process cannot share it,
    # and removed afterwards whatever the outcome -- it holds nothing the
    # grade has not already reduced into ``payload``.
    scratch_home = Path(tempfile.mkdtemp(prefix="delfin-lh-grade-"))
    # A session id of this grade alone. ``run_task`` defaults to the shared
    # name "replay", so two grades in one state directory would read each
    # other's records; the private directory already separates processes,
    # and this separates the grades inside one.
    grade_session = f"grade-{scratch_home.name}"
    try:
        with state_paths.RedirectedUserState(scratch_home):
            try:
                payload = runner.run_task(task_id, transcript, seeded=seeded,
                                          session=grade_session)
            except KeyError as exc:
                print(f"ERROR: {exc}", file=_err())
                return 2
    finally:
        import shutil
        shutil.rmtree(scratch_home, ignore_errors=True)

    try:
        workspace.mkdir(parents=True, exist_ok=True)
        runner._write_run(workspace, payload)
    except OSError as exc:
        print(f"ERROR: could not write the run into {workspace}: {exc}",
              file=_err())
        return 2
    print(payload["verdict"])
    print(f"  metrics: {workspace / '.longhorizon_metrics.json'}")
    print(f"  report:  {workspace / 'report.md'}")
    skipped = payload.get("skipped_events") or []
    if skipped:
        # The replay's own skips are the transcript's, and they are the
        # difference between "the run was bad" and "the transcript was
        # short". Printed, never folded into the verdict.
        print(f"  {len(skipped)} event(s) the replay skipped: {skipped[:5]}")
    return 0 if payload["accept"] else 1


def _err():
    import sys
    return sys.stderr


def configure_parser(bench_sub) -> None:
    """Register the ``bench lh`` verbs on cli.py's ``bench`` subparser.

    The same pattern as ``cli_swarm.configure_parser``: cli.py holds the
    one-line hook (its own size ceiling leaves no room for this table) and
    every argument lives here. Each leaf binds ``func`` to its handler, so
    ``cli.main`` reaches it through the parser's normal ``args.func``
    dispatch and ``cmd_bench`` is not touched at all.
    """
    bench_lh = bench_sub.add_parser(
        "lh",
        help=("Grade a long-horizon session from the records it wrote: "
              "`lh export` turns an attempt's own home into a transcript, "
              "`lh grade` replays it into .longhorizon_metrics.json"))
    bench_lh_sub = bench_lh.add_subparsers(dest="lh_action", required=True)
    bench_lh_exp = bench_lh_sub.add_parser(
        "export",
        help="Turn a live attempt's session records into a replay transcript")
    bench_lh_exp.add_argument(
        "--home", required=True,
        help=("The attempt's own home directory (the one whose .delfin "
              "holds tool_traces/, turn_metrics/ and compaction_log/), not "
              "the repository"))
    bench_lh_exp.add_argument(
        "--session", required=True,
        help="The run's session id (the name of its records under that home)")
    bench_lh_exp.add_argument(
        "--out", required=True, help="Where to write the transcript JSON")
    bench_lh_exp.set_defaults(func=cmd_export, bench_action="lh",
                              lh_action="export")

    bench_lh_grade = bench_lh_sub.add_parser(
        "grade",
        help=("Replay a transcript for a task and write its metrics into a "
              "workspace, where lh_metrics_accept.py grades them"))
    bench_lh_grade.add_argument("task_id", help="The task id, e.g. lh-...")
    bench_lh_grade.add_argument(
        "transcript", help="The transcript JSON (`lh export` writes one)")
    bench_lh_grade.add_argument(
        "workspace",
        help=("The workspace to grade in; .longhorizon_metrics.json and "
              "report.md are written here"))
    bench_lh_grade.set_defaults(func=cmd_grade, bench_action="lh",
                                lh_action="grade")
