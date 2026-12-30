"""The jobs/doctor/metrics bodies moved; old paths resolve, patches go home.

Package r-split-cli-leaves cut three leaves out of ``delfin/agent/cli.py``:
``cmd_jobs`` into ``cli_jobs.py``, ``_doctor_repair``/``cmd_doctor`` into
``cli_doctor.py``, and the metrics/quality family into ``cli_metrics.py``
(the cli_bench/cli_swarm pattern). cli.py re-exports every moved name, so
``from delfin.agent.cli import cmd_doctor``, ``setattr(cli, ...)`` and
main()'s ``refuses_agent`` identity check all see the same objects as
before the move. A patch on a moved name goes on the OWNER module, where
``configure_parser`` looks it up when the parser is built (dev_map_docs
rule 1, same as the bench cut).

On origin/main the three owner modules do not carry these bodies (two of
them do not exist at all), so every test here except the named control is
red there for that reason; the control drives the machinery patch-path
that works identically on both trees.
"""
from __future__ import annotations

import pytest

from delfin.agent import cli


def test_moved_bodies_live_in_their_module_and_cli_reexports_them():
    """Red on the base: cli_doctor/cli_metrics do not exist on main, and
    cli_jobs there has no cmd_jobs. Green here: every old path names the
    same object as the new module."""
    from delfin.agent import cli_doctor, cli_jobs, cli_metrics

    pairs = [
        (cli_doctor, "_doctor_repair"),
        (cli_doctor, "cmd_doctor"),
        (cli_jobs, "cmd_jobs"),
        (cli_metrics, "cmd_metrics"),
        (cli_metrics, "_print_metrics_usage"),
        (cli_metrics, "_metrics_summary_line"),
        (cli_metrics, "cmd_quality"),
    ]
    for mod, name in pairs:
        assert getattr(mod, name).__module__ == mod.__name__, (
            f"{name} should be DEFINED in {mod.__name__}")
        assert getattr(cli, name) is getattr(mod, name), (
            f"cli.{name} is not the owner-module object: the re-export "
            "was dropped or rebound")


def test_the_parser_dispatches_to_the_reexported_objects():
    """Every moved verb's parsed args.func IS the owner-module object.

    A parser that wired a copy (or a stale cli.py leftover) would pass a
    text diff and fail here: identity through the real parse path.
    """
    from delfin.agent import cli_doctor, cli_jobs, cli_metrics

    parser = cli.build_parser()
    want = {
        ("doctor",): cli_doctor.cmd_doctor,
        ("jobs",): cli_jobs.cmd_jobs,
        ("metrics",): cli_metrics.cmd_metrics,
        ("metrics", "record"): cli_metrics.cmd_metrics,
        ("metrics", "show"): cli_metrics.cmd_metrics,
        ("metrics", "compare"): cli_metrics.cmd_metrics,
        ("metrics", "report"): cli_metrics.cmd_quality,
        # `diff` takes two positionals; parse them or argparse exits 2.
        ("metrics", "diff", "aaaaaaa", "bbbbbbb"): cli_metrics.cmd_quality,
    }
    for argv, func in want.items():
        args = parser.parse_args([*argv])
        assert args.func is func, f"{argv}: args.func is {args.func!r}"


@pytest.mark.parametrize("owner_name,argv", [
    ("delfin.agent.cli_metrics", ["metrics"]),
    ("delfin.agent.cli_jobs", ["jobs"]),
    ("delfin.agent.cli_doctor", ["doctor"]),
])
def test_a_patch_on_the_owner_module_bites_through_cli_main(
        monkeypatch, owner_name, argv):
    """`cli.main(verb)` reaches a body patched on the OWNER module.

    Red on the base: the owner module does not exist there (import
    error). A tripwire inside the real body is not needed: the fake
    returns a distinct code, and any dispatch to the real handler would
    print and return something else.
    """
    import importlib

    mod = importlib.import_module(owner_name)

    def _fake(_args):
        return 43

    monkeypatch.setattr(mod, "cmd_" + argv[0], _fake)
    rc = cli.main(argv)
    assert rc == 43, f"main returned {rc}: the {owner_name} patch did " \
                     "not bite"


def test_the_moved_cmd_jobs_watch_paths_answer_through_cli_main(
        monkeypatch, capsys):
    """`jobs watch --on|--off|--status` runs the MOVED body via cli.main.

    The body's whole job is to call the cli_jobs surface and print; a
    mutant that changes a return code or drops a print on these paths
    fails here. Red on main only if cli_jobs gains cmd_jobs there
    without cli.py -- main's own cmd_jobs answers identically, which is
    exactly the control property (the move changed nothing).
    """
    from delfin.agent import cli_jobs

    monkeypatch.setattr(cli_jobs, "watch_set", lambda mode: f"set:{mode}")
    monkeypatch.setattr(cli_jobs, "watch_report", lambda: "report-line")
    for argv, want in ((["jobs", "watch", "--on"], "set:on"),
                       (["jobs", "watch", "--off"], "set:off"),
                       (["jobs", "watch", "--status"], "report-line")):
        rc = cli.main(argv)
        out = capsys.readouterr().out
        assert rc == 0, f"{argv}: rc {rc}"
        assert want in out, f"{argv}: {out!r}"


def test_the_moved_cmd_jobs_listing_prints_the_surface_table(
        monkeypatch, capsys):
    """The listing branch of the moved cmd_jobs: surface patched, table
    printed, exit 0; --json prints JSON instead. A dropped print or a
    flipped exit code fails here."""
    import json

    from delfin.agent import cli_jobs

    monkeypatch.setattr(cli_jobs, "collect_job_rows", lambda **kw: [
        {"id": "1", "name": "j", "state": "R", "elapsed_s": 5}])
    monkeypatch.setattr(cli_jobs, "render_jobs", lambda rows: "TABLE-TEXT")
    rc = cli.main(["jobs"])
    out = capsys.readouterr().out
    assert rc == 0, rc
    assert "TABLE-TEXT" in out, out
    rc = cli.main(["jobs", "--json"])
    out = capsys.readouterr().out
    assert rc == 0, rc
    assert json.loads(out) == [
        {"id": "1", "name": "j", "state": "R", "elapsed_s": 5}]


def test_doctor_live_asks_the_network_and_bare_does_not(
        monkeypatch, capsys):
    """`--live` is the ONLY way the moved cmd_doctor opens the network.

    The body decides `fast=not --live`; a mutant that hard-codes the
    fast path kills this test on the --live call (the control's bare
    call alone cannot tell the two apart).
    """
    from delfin.agent import doctor as D

    seen: list = []

    def _rows(workspace=None, *, fast=True):
        seen.append(fast)
        return [{"check": "ok", "status": "PASS", "detail": "fine"}]

    monkeypatch.setattr(D, "run_doctor", _rows)
    assert cli.main(["doctor"]) == 0
    assert cli.main(["doctor", "--live"]) == 0
    assert seen == [True, False], seen
    capsys.readouterr()


def test_a_failed_repair_step_exits_nonzero_through_cli_main(
        monkeypatch, capsys):
    """The repair loop's exit code is its own: a step that failed to
    apply must make `doctor --repair` exit 1, not a cheerful 0.

    Drives the moved _doctor_repair through cli.main with a fake
    terminal and an approving input, exactly the path test_u3_doctor.py
    uses; the applied step then reports not-ok.
    """
    from delfin.agent import doctor as D
    from delfin.agent import repair

    monkeypatch.setattr(D, "run_doctor", lambda workspace=None, **kw: [
        {"check": "mcp servers", "status": "WARN", "detail": "x",
         "fix": "y", "command": "delfin-dev mcp-fix"}])
    monkeypatch.setattr("sys.stdin", type("T", (), {"isatty": lambda s: True})())
    monkeypatch.setattr("builtins.input", lambda *_a: "y")
    monkeypatch.setattr(repair, "apply",
                        lambda step, **kw: {"ok": False,
                                            "status": "boom"})
    rc = cli.main(["doctor", "--repair"])
    err = capsys.readouterr().err
    assert rc == 1, f"repair reported success over a failed step (rc={rc})"
    assert "boom" in err, err


def test_a_machinery_patch_bites_through_the_moved_doctor_control(
        monkeypatch, capsys):
    """CONTROL (green on main and on the branch): the doctor tests patch
    the MACHINERY (doctor.run_doctor), and the moved cmd_doctor still
    resolves it at call time -- the patch path test_u3_doctor.py uses.

    If the move had inlined or early-bound run_doctor, this FAILs: the
    real doctor would report and the FAIL row below would not decide rc.
    """
    from delfin.agent import doctor as D

    seen: dict = {}

    def _rows(workspace=None, **kw):
        seen["workspace"] = workspace
        seen.update(kw)
        return [{"check": "docs index", "status": "FAIL",
                 "detail": "no manual", "fix": "index it"}]

    monkeypatch.setattr(D, "run_doctor", _rows)
    rc = cli.main(["doctor"])
    out = capsys.readouterr().out
    assert rc == 1, f"exit {rc}: a FAIL row must still decide the code"
    assert "docs index" in out
    # The moved body still decides `fast` the same way: a bare `doctor`
    # is the fast path; the network path belongs to --live alone.
    assert seen.get("fast") is True, seen
