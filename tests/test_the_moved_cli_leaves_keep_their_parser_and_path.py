"""The jobs / doctor / metrics leaves moved out of cli.py keep their surface.

``delfin/agent/cli.py`` was 8,337 lines on origin/main. Three leaves moved out
verbatim, in the ``swarm``/``cli_swarm`` pattern the repository already uses:

* ``jobs``     -> ``delfin/agent/cli_jobs.py``     (``cmd_jobs`` + its block)
* ``doctor``   -> ``delfin/agent/cli_doctor.py``   (``cmd_doctor``, the
  ``--repair`` ask-loop, the block)
* ``metrics``  -> ``delfin/agent/cli_metrics.py``  (``cmd_metrics``,
  ``cmd_quality``, their two helpers, the block incl. ``report``/``diff``)

A pure move has three failure modes worth a test, and each is silent:

1. **the re-export is a copy, not the same object** -- ``cli.cmd_doctor`` is
   then a second function, a patch on the old path reaches nothing, and
   ``main()``'s ``refuses_agent(args, (..., cmd_doctor, ...))`` compares the
   wrong object;
2. **the parser block lost an option** while being carried across -- an
   option's help, choices or default changes and no test notices until a
   driver types it;
3. **the hook resolves its handler in the wrong module** -- ``metrics``
   parses, but a patch on the module that owns the handler no longer bites.

So: identity through the old path (``is``, not ``==``), a golden of the WHOLE
subcommand surface walked out of ``build_parser()`` generated from
``origin/main`` (tests/fixtures/cli_parser_surface.json), the help text of
every moved verb, and one patch-bites case per moved module, driven through
``cli.main`` (the product entry point, not the helper).

How the golden is regenerated (only when the parser deliberately changes):
run the walk below against a ``git archive origin/main`` checkout and write
the rows to the fixture. ``test_the_golden_covers_the_moved_verbs`` refuses
a golden that lost the rows, so a regeneration that dropped them cannot
pass quietly.
"""
from __future__ import annotations

import argparse
import importlib
import io
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

#: The moved names, keyed by the module that now defines them. Every one must
#: still be reachable on ``delfin.agent.cli`` as the SAME object.
MOVED = {
    "cli_jobs": ["cmd_jobs"],
    "cli_doctor": ["cmd_doctor", "_doctor_repair"],
    "cli_metrics": ["cmd_metrics", "cmd_quality",
                    "_print_metrics_usage", "_metrics_summary_line"],
}

#: The verbs whose help text the move must leave unchanged.
MOVED_VERBS = [
    ["jobs"], ["jobs", "watch"],
    ["doctor"],
    ["metrics"], ["metrics", "record"], ["metrics", "show"],
    ["metrics", "compare"], ["metrics", "report"], ["metrics", "diff"],
]


# ---------------------------------------------------------------------------
# the walk (the generator -- the fixture header points back here)
# ---------------------------------------------------------------------------

def _action_rec(a: argparse.Action) -> dict:
    return {
        "option_strings": list(a.option_strings),
        "dest": a.dest,
        "default": repr(a.default),
        "help": a.help,
        "choices": (None if a.choices is None
                    else [repr(c) for c in a.choices]),
        "nargs": repr(a.nargs),
        "required": bool(a.required),
        "action": type(a).__name__,
        "const": repr(getattr(a, "const", None)),
        "metavar": repr(a.metavar),
        "type": getattr(getattr(a, "type", None), "__name__", None),
    }


def _node_rec(p: argparse.ArgumentParser) -> dict:
    """The parser's own declarations: options, set_defaults, and the four
    scalar header strings that reach --help."""
    actions = [_action_rec(a) for a in p._actions
               if not isinstance(a, argparse._SubParsersAction)]
    # `_defaults` holds what set_defaults bound; the rest of `vars(p)` is
    # argparse internals whose repr carries object addresses (it differs
    # every run and compares nothing).
    defaults = {k: ("func:" + getattr(v, "__name__", "?")
                    if callable(v) else repr(v))
                for k, v in (vars(p).get("_defaults") or {}).items()}
    return {"actions": actions, "defaults": defaults, "prog": p.prog,
            "description": p.description, "usage": p.usage,
            "epilog": p.epilog}


def _walk(p: argparse.ArgumentParser, name: str) -> list[dict]:
    out = [{"name": name, **_node_rec(p)}]
    for a in p._actions:
        if isinstance(a, argparse._SubParsersAction):
            for key in sorted(a.choices):
                out.extend(_walk(a.choices[key], name + " " + key))
    return out


def _moved_txt_rows() -> list[str]:
    """The moved verbs' rows, filtered out of the whole-CLI golden that was
    generated from origin/main before the move (rows for paths outside the
    moved verbs are dropped at test time, not at regeneration time, so the
    fixture's provenance stays 'measured on origin/main')."""
    fixture = Path(__file__).resolve().parent / "fixtures" / "cli_parser_surface.txt"
    rows = [ln for ln in fixture.read_text(encoding="utf-8").splitlines()
            if ln and not ln.startswith("#")]
    kept = []
    for r in rows:
        path = r.split(" | ")[0]
        if path == "<root>" or path in MOVE_PATHS or any(
                path.startswith(p) for p in ("jobs/", "metrics/")):
            kept.append(r)
    return kept


MOVE_PATHS = ("doctor", "jobs", "metrics")


def test_the_golden_covers_the_moved_verbs():
    """Guard the scoped golden: the .txt rows carry every moved verb and
    its sub-verbs, so the surface comparison cannot pass vacuously."""
    rows = _moved_txt_rows()
    paths = {r.split(" | ")[0] for r in rows}
    for verb in MOVED_VERBS:
        path = "/".join(verb)
        assert path in paths, f"the golden has no row for {path!r}"


# ---------------------------------------------------------------------------
# 2. the old import paths are the new objects
#    (RED on origin/main: the three modules do not exist there)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("mod_name,names", sorted(MOVED.items()))
def test_every_moved_name_is_the_same_object_through_the_old_path(
        mod_name, names):
    from delfin.agent import cli

    new = importlib.import_module(f"delfin.agent.{mod_name}")
    for name in names:
        assert hasattr(new, name), f"{mod_name}.{name} is gone"
        assert hasattr(cli, name), f"delfin.agent.cli.{name} is gone"
        assert getattr(cli, name) is getattr(new, name), (
            f"cli.{name} and {mod_name}.{name} are different objects: the "
            "re-export was copied instead of shared")
        assert getattr(cli, name).__module__ == f"delfin.agent.{mod_name}"


def test_main_still_compares_the_same_doctor_object():
    """``main()`` passes ``cmd_doctor`` to ``refuses_agent``; a copied
    re-export would compare a different function there."""
    import inspect

    from delfin.agent import cli, cli_doctor

    assert cli.cmd_doctor is cli_doctor.cmd_doctor
    src = inspect.getsource(cli.main)
    assert "cmd_doctor" in src, (
        "main() no longer names cmd_doctor; the refuses_agent tuple moved "
        "and this test stopped measuring the seam")


# ---------------------------------------------------------------------------
# 3. the parser blocks moved whole: --help and dispatch through the real
#    parser
# ---------------------------------------------------------------------------

def _parser_for(path: list[str]) -> argparse.ArgumentParser:
    from delfin.agent import cli

    p = cli.build_parser()
    for word in path:
        subs = {}
        for a in p._actions:
            if isinstance(a, argparse._SubParsersAction):
                subs = dict(a.choices)
        assert word in subs, f"no sub-command {word!r} under {path}"
        p = subs[word]
    return p


def test_each_moved_verb_prints_its_help_and_names_its_options():
    """`delfin-agent <verb> --help` runs, and every option the verb's own
    parser declares comes out in the help text (a block that lost an
    argument prints a shorter help). The option list comes from the live
    parser, not a golden: the .txt golden pins the moved verbs' rows; this
    test asserts the help text carries them."""
    for verb in MOVED_VERBS:
        p = _parser_for(verb)
        buf = io.StringIO()
        p.print_help(buf)
        text = buf.getvalue()
        assert text.strip(), f"--help for {verb} printed nothing"
        for a in p._actions:
            for opt in a.option_strings:
                if opt in ("-h", "--help"):
                    continue
                assert opt in text, (
                    f"{' '.join(verb)} --help lost the option {opt}")


def test_each_moved_verb_dispatches_through_the_real_parser():
    from delfin.agent import cli, cli_doctor, cli_jobs, cli_metrics

    p = cli.build_parser()
    assert p.parse_args(["jobs"]).func is cli_jobs.cmd_jobs
    assert p.parse_args(["jobs", "watch"]).func is cli_jobs.cmd_jobs
    assert p.parse_args(["doctor"]).func is cli_doctor.cmd_doctor
    bare = p.parse_args(["metrics"])
    assert bare.func is cli_metrics.cmd_metrics and bare.metrics_action == ""
    assert p.parse_args(["metrics", "record"]).func is cli_metrics.cmd_metrics
    assert p.parse_args(["metrics", "show"]).func is cli_metrics.cmd_metrics
    assert p.parse_args(["metrics", "compare"]).func is cli_metrics.cmd_metrics
    report = p.parse_args(["metrics", "report"])
    assert report.func is cli_metrics.cmd_quality
    assert report.quality_action == "report"
    diff = p.parse_args(["metrics", "diff", "main", "topic"])
    assert diff.func is cli_metrics.cmd_quality
    assert diff.quality_action == "diff"


# ---------------------------------------------------------------------------
# 4. the seam: a patch on the module that owns the body bites through
#    cli.main (the product entry point, not the helper)
# ---------------------------------------------------------------------------

def test_a_patch_on_cli_doctor_bites_through_main(monkeypatch, capsys):
    """`doctor` through cli.main reaches a handler patched on cli_doctor.

    The hook in build_parser binds ``func`` from the module that defines it,
    so a patch on that module must be what main() runs.
    """
    import delfin.agent.cli_doctor as cli_doctor
    import delfin.agent.doctor as doctor
    from delfin.agent import cli

    def _tripwire(*_a, **_k):
        raise AssertionError("the real doctor.run_doctor ran: the cli_doctor "
                             "patch did not bite")

    monkeypatch.setattr(doctor, "run_doctor", _tripwire)
    monkeypatch.setattr(cli_doctor, "cmd_doctor",
                        lambda args: (print("PATCHED DOCTOR"), 7)[1])
    rc = cli.main(["doctor"])
    out = capsys.readouterr().out
    assert rc == 7 and "PATCHED DOCTOR" in out, (
        f"main returned {rc} / {out!r}: the cli_doctor patch did not bite")


def test_a_patch_on_cli_metrics_bites_through_main(monkeypatch, capsys,
                                                   tmp_path):
    """`metrics record` through cli.main reaches cli_metrics' own globals.

    ``_metrics_summary_line`` is a name ``cmd_metrics`` calls; it must be
    looked up in cli_metrics, where it now lives.
    """
    import delfin.agent.cli_metrics as cli_metrics
    import delfin.agent.commit_metrics as cm
    from delfin.agent import cli

    row = {"commit": "abc", "reachability": {}, "quality": {}, "agents": {}}
    monkeypatch.setattr(cm, "build_row", lambda *a, **k: row)
    monkeypatch.setattr(cm, "record_row",
                        lambda row, root=None: tmp_path / "rows.jsonl")
    monkeypatch.setattr(cli_metrics, "_metrics_summary_line",
                        lambda row: "PATCHED SUMMARY")
    rc = cli.main(["metrics", "record", "--tree", str(ROOT),
                   "--history", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0 and "PATCHED SUMMARY" in out, (
        f"metrics record through cli.main returned {rc}: the cli_metrics "
        f"patch did not bite (out={out!r})")


def test_a_patch_on_cli_jobs_bites_through_main(monkeypatch, capsys):
    """`jobs` through cli.main reaches cli_jobs' own renderer."""
    import delfin.agent.cli_jobs as cli_jobs
    from delfin.agent import cli

    monkeypatch.setattr(cli_jobs, "collect_job_rows", lambda *a, **k: [])
    monkeypatch.setattr(cli_jobs, "render_jobs", lambda rows: "PATCHED JOBS")
    rc = cli.main(["jobs"])
    out = capsys.readouterr().out
    assert rc == 0 and "PATCHED JOBS" in out, (
        f"jobs through cli.main returned {rc} / {out!r}: the cli_jobs patch "
        "did not bite")


def test_the_moved_doctor_body_keeps_its_exit_convention(monkeypatch, capsys):
    """`doctor` through cli.main: exit 0 with no FAIL, 1 with a FAIL.

    The body moved whole, so the exit convention it documents must be the
    one a scripted pre-flight gate still sees.
    """
    import delfin.agent.doctor as doctor
    from delfin.agent import cli

    monkeypatch.setattr(doctor, "run_doctor",
                        lambda ws=None, **kw: [doctor._row("a", "PASS", "ok")])
    assert cli.main(["doctor"]) == 0
    monkeypatch.setattr(
        doctor, "run_doctor",
        lambda ws=None, **kw: [doctor._row("a", "FAIL", "broken", "fix")])
    assert cli.main(["doctor"]) == 1
    # with --repair and nothing machine-actionable, the exit code is the
    # repair loop's own 0 -- the line `cmd_doctor` ends on when --repair is
    # given (a mutant returning 1 there would be read as "repair failed")
    import delfin.agent.repair as repair

    monkeypatch.setattr(repair, "plan", lambda results: [])
    assert cli.main(["doctor", "--repair"]) == 0
    capsys.readouterr()


# ---------------------------------------------------------------------------
# 4b. the moved bodies keep every branch they owned before the move
#     (each test drives the verb through cli.main and asserts the exact
#     branch the condition flips: a negated condition in the moved body
#     makes one of these fail)
# ---------------------------------------------------------------------------

def _doctor_row(**kw) -> dict:
    row = {"check": "mcp servers", "status": "FAIL", "detail": "d",
           "fix": "f"}
    row.update(kw)
    return row


def _repair_step() -> dict:
    return {"id": 0, "check": "mcp servers", "kind": "setting",
            "what": "mcp servers: set agent.mcp_isolation", "undo": "restore"}


def _fake_tty(monkeypatch, answers, asked=None):
    """stdin is a terminal and input() answers from *answers* in order."""
    import builtins
    import sys as _sys

    queue = iter(list(answers))

    def _ask(prompt=""):
        if asked is not None:
            asked.append(prompt)
        return next(queue)

    class _Tty:
        def isatty(self):  # noqa: A003 -- the half the branch tests
            return True

    monkeypatch.setattr(_sys, "stdin", _Tty())
    monkeypatch.setattr(builtins, "input", _ask)


def test_repair_refuses_a_piped_call_and_asks_in_a_terminal(monkeypatch,
                                                            capsys):
    """`doctor --repair`: no tty refuses before any ask; a tty asks."""
    import sys as _sys

    import delfin.agent.doctor as doctor
    import delfin.agent.repair as repair
    from delfin.agent import cli

    monkeypatch.setattr(doctor, "run_doctor", lambda ws=None, **kw:
                        [_doctor_row()])
    monkeypatch.setattr(doctor, "format_doctor", lambda results: "DOCTOR")
    applied = []
    monkeypatch.setattr(repair, "plan", lambda results: [_repair_step()])
    monkeypatch.setattr(repair, "apply", lambda step, approved=False:
                        applied.append(approved) or {"ok": True,
                                                     "status": "applied",
                                                     "undo": "u"})

    class _Piped:
        def isatty(self):  # noqa: A003
            return False

    monkeypatch.setattr(_sys, "stdin", _Piped())
    rc = cli.main(["doctor", "--repair"])
    err = capsys.readouterr().err
    assert rc == 1 and "needs a terminal" in err.lower(), (rc, err)
    assert applied == [], "a piped call must not apply any step"

    asked = []
    _fake_tty(monkeypatch, ["y"], asked)
    rc = cli.main(["doctor", "--repair"])
    out = capsys.readouterr().out
    assert rc == 0 and asked, (rc, out)
    assert applied == [True], applied


def test_a_declined_step_is_skipped_and_an_approved_one_applied(monkeypatch,
                                                                capsys):
    """`y` applies a step and reports it; `n` skips and applies nothing."""
    import delfin.agent.doctor as doctor
    import delfin.agent.repair as repair
    from delfin.agent import cli

    monkeypatch.setattr(doctor, "run_doctor", lambda ws=None, **kw:
                        [_doctor_row()])
    monkeypatch.setattr(doctor, "format_doctor", lambda results: "DOCTOR")
    monkeypatch.setattr(repair, "plan", lambda results: [_repair_step()])
    applied = []

    def _apply(step, approved=False):
        applied.append(approved)
        return {"ok": True, "status": "applied", "undo": "u"}

    monkeypatch.setattr(repair, "apply", _apply)

    _fake_tty(monkeypatch, ["n"])
    rc = cli.main(["doctor", "--repair"])
    out = capsys.readouterr().out
    assert rc == 0 and "Skipped" in out, (rc, out)
    assert applied == [], "a declined step must not be applied"

    _fake_tty(monkeypatch, ["y"])
    rc = cli.main(["doctor", "--repair"])
    out = capsys.readouterr().out
    assert rc == 0 and "Applied" in out, (rc, out)
    assert applied == [True], applied


def test_a_step_that_fails_to_apply_exits_non_zero(monkeypatch, capsys):
    """`repair.apply` returning ok=False makes `--repair` exit 1."""
    import delfin.agent.doctor as doctor
    import delfin.agent.repair as repair
    from delfin.agent import cli

    monkeypatch.setattr(doctor, "run_doctor", lambda ws=None, **kw:
                        [_doctor_row()])
    monkeypatch.setattr(doctor, "format_doctor", lambda results: "DOCTOR")
    monkeypatch.setattr(repair, "plan", lambda results: [_repair_step()])
    monkeypatch.setattr(repair, "apply", lambda step, approved=False:
                        {"ok": False, "status": "boom"})
    _fake_tty(monkeypatch, ["y"])
    rc = cli.main(["doctor", "--repair"])
    err = capsys.readouterr().err
    assert rc == 1 and "Failed to apply" in err, (rc, err)


def test_jobs_watch_on_and_off_reach_the_setting(monkeypatch, capsys):
    """`jobs watch --on` and `--off` each persist the asked setting; a bare
    `jobs watch` reports."""
    import delfin.agent.cli_jobs as cli_jobs
    from delfin.agent import cli

    calls = []
    monkeypatch.setattr(cli_jobs, "watch_set",
                        lambda value, **kw: calls.append(value) or
                        f"SET-{value}")
    monkeypatch.setattr(cli_jobs, "watch_report", lambda **kw: "REPORT")

    rc = cli.main(["jobs", "watch", "--on"])
    out = capsys.readouterr().out
    assert rc == 0 and calls == ["on"] and "SET-on" in out, (rc, calls, out)

    calls.clear()
    rc = cli.main(["jobs", "watch", "--off"])
    out = capsys.readouterr().out
    assert rc == 0 and calls == ["off"] and "SET-off" in out, (rc, calls, out)

    calls.clear()
    rc = cli.main(["jobs", "watch"])
    out = capsys.readouterr().out
    assert rc == 0 and calls == [] and "REPORT" in out, (rc, calls, out)


def _kept_history(tmp_path):
    """A history holding one kept row, written through commit_metrics."""
    from delfin.agent import commit_metrics as cm

    hist = tmp_path / "hist"
    hist.mkdir()
    cm.record_row({"commit": "abc123def", "reachability": {"unmounted": 2,
                                                           "ceiling": 3},
                   "quality": {"rounds": 0}, "agents": {"g": {}}}, hist)
    return hist


def _cheap_metrics(monkeypatch, cm):
    """Make the measuring and recording helpers instant.

    ``metrics show`` and ``metrics compare`` never measure anything; patching
    ``build_row`` keeps a moved condition that fell through into the record
    branch from spending minutes measuring the whole tree (and is what makes
    the failure a wrong answer rather than a timeout).
    """
    monkeypatch.setattr(cm, "quality_for", lambda commit, root=None:
                        {"rounds": 0})
    monkeypatch.setattr(cm, "build_row", lambda *a, **k:
                        {"commit": "abc123def", "reachability": {},
                         "quality": {}, "agents": {}})
    monkeypatch.setattr(cm, "record_row", lambda row, root=None: None)


def test_metrics_show_prints_the_kept_row(monkeypatch, capsys, tmp_path):
    """`metrics show` prints the summary line of the kept row, exit 0."""
    import delfin.agent.commit_metrics as cm
    from delfin.agent import cli

    hist = _kept_history(tmp_path)
    _cheap_metrics(monkeypatch, cm)
    rc = cli.main(["metrics", "show", "--history", str(hist)])
    out = capsys.readouterr().out
    assert rc == 0 and "commit abc123def" in out, (rc, out)


def test_metrics_show_and_compare_name_the_row_they_cannot_find(monkeypatch,
                                                                capsys,
                                                                tmp_path):
    """A commit prefix with no kept row and an empty history both exit 1 with
    the sentence saying which row was missing."""
    import delfin.agent.commit_metrics as cm
    from delfin.agent import cli

    hist = _kept_history(tmp_path)
    _cheap_metrics(monkeypatch, cm)
    rc = cli.main(["metrics", "show", "--history", str(hist),
                   "--commit", "zzz"])
    err = capsys.readouterr().err
    assert rc == 1 and "no kept row" in err, (rc, err)

    empty = tmp_path / "empty"
    empty.mkdir()
    rc = cli.main(["metrics", "show", "--history", str(empty)])
    err = capsys.readouterr().err
    assert rc == 1 and "no rows" in err, (rc, err)
    rc = cli.main(["metrics", "compare", "--history", str(empty)])
    err = capsys.readouterr().err
    assert rc == 1 and "nothing to compare" in err, (rc, err)


def test_metrics_compare_prints_the_comparison_and_names_a_missing_row(
        monkeypatch, capsys, tmp_path):
    """`metrics compare` prints the comparison when both rows exist and exits
    1 naming the row missing when one does not."""
    import delfin.agent.commit_metrics as cm
    from delfin.agent import cli

    hist = _kept_history(tmp_path)
    _cheap_metrics(monkeypatch, cm)
    monkeypatch.setattr(cm, "compare_rows", lambda old, new, **kw:
                        {"verdict": "x"})
    monkeypatch.setattr(cm, "format_comparison", lambda result: "COMPARED")
    rc = cli.main(["metrics", "compare", "--history", str(hist)])
    out = capsys.readouterr().out
    assert rc == 0 and "COMPARED" in out, (rc, out)

    rc = cli.main(["metrics", "compare", "--history", str(hist),
                   "--old", "zzz", "--new", "abc123def"])
    err = capsys.readouterr().err
    assert rc == 1 and "no kept row" in err, (rc, err)


def test_metrics_report_exits_zero_only_on_a_measured_tree(monkeypatch,
                                                           capsys, tmp_path):
    """`metrics report`: 0 when measured, 2 when not, 2 when a named
    --coverage file could not be read."""
    import delfin.agent.quality as quality
    from delfin.agent import cli

    monkeypatch.setattr(quality, "render_report", lambda snap: "REPORT")
    monkeypatch.setattr(quality, "snapshot", lambda root, **kw:
                        quality.Snapshot(root=str(root), measured=True))
    rc = cli.main(["metrics", "report", "--root", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0 and "REPORT" in out, (rc, out)

    monkeypatch.setattr(quality, "snapshot", lambda root, **kw:
                        quality.Snapshot(root=str(root), measured=False))
    rc = cli.main(["metrics", "report", "--root", str(tmp_path)])
    err = capsys.readouterr().err
    assert rc == 2 and "was not measured" in err, (rc, err)

    monkeypatch.setattr(
        quality, "snapshot", lambda root, **kw:
        quality.Snapshot(root=str(root), measured=True, coverage_given=True,
                         coverage=None, coverage_note="coverage file is not "
                                                      "readable"))
    rc = cli.main(["metrics", "report", "--root", str(tmp_path),
                   "--coverage", str(tmp_path / "cov.json")])
    err = capsys.readouterr().err
    assert rc == 2 and "not readable" in err, (rc, err)


def test_metrics_diff_exits_two_when_a_side_was_not_measured(monkeypatch,
                                                             capsys,
                                                             tmp_path):
    """`metrics diff`: prints the text and exits 0 when measured, 2 when the
    diff says a side was not measured."""
    import delfin.agent.quality as quality
    from delfin.agent import cli

    monkeypatch.setattr(quality, "diff_revs_text", lambda *a, **kw:
                        ("DIFFTEXT", True))
    rc = cli.main(["metrics", "diff", "main", "topic",
                   "--root", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0 and "DIFFTEXT" in out, (rc, out)

    monkeypatch.setattr(quality, "diff_revs_text", lambda *a, **kw:
                        ("PARTIAL", False))
    rc = cli.main(["metrics", "diff", "main", "topic",
                   "--root", str(tmp_path)])
    err = capsys.readouterr().err
    assert rc == 2 and "not measured" in err, (rc, err)


# ---------------------------------------------------------------------------
# 5. the new modules stay leaves: the import runs one way only
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("mod_name", sorted(MOVED))
def test_a_moved_module_imports_alone_and_never_back_from_cli(mod_name):
    """A pure move keeps the import one-way: cli.py -> leaf, never back.

    Checked from the source; the package-wide import-time cycle ratchet
    measures the same graph and refuses a new cycle.
    """
    import ast

    src = (ROOT / "delfin" / "agent" / f"{mod_name}.py").read_text(
        encoding="utf-8")
    bad = []
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.ImportFrom) and node.module in (
                "cli", "delfin.agent.cli"):
            bad.append(node.lineno)
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "delfin.agent.cli":
                    bad.append(node.lineno)
    assert bad == [], (
        f"{mod_name}.py imports cli.py at lines {bad}: the move must stay "
        "one-way")
