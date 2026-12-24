"""Every dispatch condition in ``cmd_bench`` is judged from the entry point.

The land check's mutation pass negated 15 conditions in ``cmd_bench``'s
dispatch chain (``cli_bench.py`` lines 85-191) and the mutants survived: no
added test observed the routing. This file kills them. Each test drives the
product entry point (``cli.main``) and asserts the observable outcome of the
branch the condition selects, so flipping the condition changes what the
test sees.

Run files are written into ``tmp_path``; the runs directory the verbs read
is rerouted through ``benchmark._DEFAULT_RUNS_DIR`` (the same global
``benchmark.runs_dir()`` returns), so nothing touches the network, no model
runs, and no skip binds to the host.

Red on the base for the reason the file states: ``delfin/agent/cli_bench.py``
does not exist on origin/main, so ``cli.cmd_bench`` there resolves to main's
own bench body -- ``cli.main(["bench", "gate", ...])`` never reaches
``bench_gate.cli_gate``, and the module assertions fail for a different
reason: the file this suite tests is not there.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import cli, cli_bench


@pytest.fixture(autouse=True)
def _seam():
    """Every test here stands on the bundle's seam: ``cli.cmd_bench``
    resolves to the moved ``cli_bench`` body, not to main's own.

    Red on the base: origin/main's bench body lives in
    ``delfin.agent.cli``, so this assertion fails there -- each test in
    this file is red on the base for the reason the module docstring
    states, not only for the file being absent.
    """
    assert cli.cmd_bench.__module__ == "delfin.agent.cli_bench", (
        "cli.cmd_bench is not the moved cli_bench body")


def _write_run(path, tasks=2, header=True):
    """A minimal run file ``benchmark.read_run`` accepts."""
    lines = []
    if header:
        lines.append(json.dumps({"run_header": {"model": "m", "pack": "p"}}))
    for i in range(tasks):
        lines.append(json.dumps({"task": f"t{i}", "score": 0.5}))
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _cmp(prov, verdict="same"):
    """A fully-formed ``compare_runs`` result the printers accept.

    ``format_provenance_check`` reads ``instrument`` and ``settings_diff``
    whenever ``instrument_match`` is not None, and the verdict printer reads
    ``summary`` with ``old``/``new`` per-side rows -- so the stub carries the
    real shape instead of the ``None`` headers a bare file produces.
    """
    side = {"pass_rate": 0.5, "avg_quality": 0.5,
            "total_cost_usd": 0.0, "total_duration_s": 1.0}
    return {"provenance": prov,
            "summary": {"n_overlap": 1, "n_better": 0, "n_worse": 0,
                        "n_neutral": 1, "old": dict(side),
                        "new": dict(side)},
            "verdict": verdict,
            "per_task": []}


def _prov_match():
    """Provenance of two arms run with the same instrument."""
    return {"instrument_match": True,
            "instrument": {"a": "x", "b": "x"},
            "heads": {"a": None, "b": None},
            "settings_diff": {}}


def _prov_diff():
    """Provenance of two arms whose instrument differs."""
    return {"instrument_match": False,
            "instrument": {"a": "x", "b": "y"},
            "heads": {"a": None, "b": None},
            "settings_diff": {}}


# --- cli_bench.py:85 -- `action == "gate" and _bgate._is_branch_form(args)` ---

def test_gate_with_branch_form_delegates_to_cli_gate(monkeypatch):
    """`bench gate --yes <branch>` must reach ``bench_gate.cli_gate``.

    Taken side: ``_is_branch_form`` is True, so the dispatch delegates.
    Negating the condition routes the verb into ``_cmd_bench_baseline``
    instead, and the fake ``cli_gate`` never runs -- the assertion on
    ``seen`` fails.
    """
    import delfin.agent.bench_gate as bgate

    assert cli.cmd_bench.__module__ == "delfin.agent.cli_bench"
    seen = []
    monkeypatch.setattr(
        bgate, "cli_gate", lambda args: seen.append(args) or 7)
    monkeypatch.setattr(bgate, "_is_branch_form", lambda args: True)
    rc = cli.main(["bench", "gate", "--yes", "some-branch-name"])
    assert seen, "cli_gate was not reached through the dispatch"
    assert rc == 7


def test_gate_with_run_file_form_falls_through_to_baseline(
        tmp_path, monkeypatch):
    """`bench gate <existing run file>` is the old spelling: the condition is
    False, so the dispatch falls through to ``_cmd_bench_baseline`` with
    ``action == "gate"``. Negating the condition would send the OLD spelling
    to ``cli_gate`` too -- the assertion that the baseline body ran fails on
    the mutant."""
    import delfin.agent.bench_gate as bgate
    from delfin.agent import benchmark as benchmark

    run = _write_run(tmp_path / "run.jsonl")
    gate_seen = []
    monkeypatch.setattr(benchmark, "_DEFAULT_RUNS_DIR", tmp_path)
    monkeypatch.setattr(
        bgate, "cli_gate",
        lambda args: gate_seen.append(args) or 99)

    calls = []
    monkeypatch.setattr(
        cli_bench, "_cmd_bench_baseline",
        lambda args, action: calls.append(action) or 0)
    rc = cli.main(["bench", "gate", str(run)])
    assert calls == ["gate"], f"baseline body not reached: {calls}"
    assert rc == 0
    assert not gate_seen, "cli_gate must not run for the old spelling"


# --- cli_bench.py:91 / 95 / 102 -- the audit block's three conditions ---

def test_audit_missing_run_file_errors_and_exits_two(tmp_path, capsys):
    """`bench audit <missing>` prints the error and exits 2 (line 91 taken).
    Negating the ``exists()`` check skips the error -- the audit then runs on
    a missing file and this assertion fails."""
    rc = cli.main(["bench", "audit", str(tmp_path / "nope.jsonl")])
    assert rc == 2, f"expected the missing-file exit, got rc={rc}"
    assert "not found" in capsys.readouterr().err


def test_audit_resolves_a_bare_run_name_from_the_runs_dir(
        tmp_path, capsys, monkeypatch):
    """`bench audit kept.jsonl` with no directory: the candidate is looked up
    in the runs dir (line 95 taken). Negating the ``candidate.exists()``
    check prints the not-found error for a file the runs dir holds -- rc 2,
    not the audit report."""
    from delfin.agent import benchmark as benchmark

    runs = tmp_path / "runs"
    runs.mkdir()
    _write_run(runs / "kept.jsonl")
    monkeypatch.setattr(benchmark, "_DEFAULT_RUNS_DIR", runs)
    rc = cli.main(["bench", "audit", "kept.jsonl"])
    assert rc == 0, f"the candidate was not resolved, rc={rc}"
    assert "audit" in capsys.readouterr().out.lower()


def test_audit_empty_records_exit_one(tmp_path, capsys):
    """A run file whose content reads as zero records (line 102 taken): the
    audit refuses with exit 1 instead of reporting. Negating the condition
    prints the report for an unreadable file -- the exit-code assertion
    fails."""
    empty = tmp_path / "empty.jsonl"
    empty.write_text("", encoding="utf-8")
    rc = cli.main(["bench", "audit", str(empty)])
    assert rc == 1, f"empty-run guard did not answer, rc={rc}"
    assert "empty or unreadable" in capsys.readouterr().err


# --- cli_bench.py:114 / 122 -- the latest listing's two guards ---

def test_latest_without_runs_dir_says_no_runs(tmp_path, capsys, monkeypatch):
    """`bench latest` with no runs dir at all (line 114 taken): the hint is
    printed and the verb exits 0. Negating the ``rd.exists()`` check walks a
    directory that is not there -- the hint never prints and the message
    assertion fails."""
    from delfin.agent import benchmark as benchmark

    monkeypatch.setattr(benchmark, "_DEFAULT_RUNS_DIR",
                        tmp_path / "absent")
    rc = cli.main(["bench", "latest"])
    assert rc == 0
    assert "No runs yet" in capsys.readouterr().out


def test_latest_with_empty_runs_dir_says_no_runs(tmp_path, capsys,
                                                 monkeypatch):
    """`bench latest` with a runs dir that holds no files (line 122 taken):
    the second guard answers the same hint. Negating it skips the hint for
    the empty dir -- the message assertion fails."""
    from delfin.agent import benchmark as benchmark

    runs = tmp_path / "runs"
    runs.mkdir()
    monkeypatch.setattr(benchmark, "_DEFAULT_RUNS_DIR", runs)
    rc = cli.main(["bench", "latest"])
    assert rc == 0
    assert "No runs yet" in capsys.readouterr().out


def test_latest_lists_a_run_file_when_the_dir_has_one(
        tmp_path, capsys, monkeypatch):
    """`bench latest` with a runs dir that holds a run (line 119 taken):
    the listing prints the run's name and task count, not the hint.

    This kills the surviving mutant at line 119 (`negate_condition` on
    ``rd.exists()``): negated, the verb takes the hint branch even when the
    dir exists and holds files, so this assertion -- the listing appears,
    the hint does not -- fails on the mutant and passes on the real body.
    The two guards' tests above cover the absent/empty dir, where the
    mutant's output happens to match; the populated dir is the input the
    mutant cannot hide from."""
    from delfin.agent import benchmark as benchmark

    runs = tmp_path / "runs"
    runs.mkdir()
    _write_run(runs / "kept.jsonl")
    monkeypatch.setattr(benchmark, "_DEFAULT_RUNS_DIR", runs)
    rc = cli.main(["bench", "latest"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "kept.jsonl" in out, f"the listing was not printed: {out!r}"
    assert "No runs yet" not in out, "the hint and the listing both printed"


# --- cli_bench.py:142 -- the history/trend/diff/schedule delegation ---

def test_history_verb_reaches_the_history_module(monkeypatch):
    """`bench history` is delegated whole into ``bench_history`` (line 142
    taken). Negating the membership test skips the delegation -- the fake
    ``cli_history`` never runs and the assertion on ``seen`` fails."""
    import delfin.agent.bench_history as bench_history

    seen = []
    monkeypatch.setattr(
        bench_history, "cli_history",
        lambda args: seen.append(args) or 0)
    rc = cli.main(["bench", "history"])
    assert seen, "cli_history was not reached through the dispatch"
    assert rc == 0


def test_schedule_verb_also_delegates(monkeypatch):
    """`bench schedule` is a second member of the same membership tuple:
    negating the ``in`` test must be caught on a second verb too, so the
    mutant cannot hide behind the first verb's green run."""
    import delfin.agent.bench_history as bench_history

    seen = []
    monkeypatch.setattr(
        bench_history, "cli_schedule",
        lambda args: seen.append(args) or 0)
    rc = cli.main(["bench", "schedule"])
    assert seen, "cli_schedule was not reached"
    assert rc == 0


# --- cli_bench.py:152 / 157 / 158 -- compare-history routing and guards ---

def test_compare_with_model_routes_to_compare_history(monkeypatch):
    """`bench compare --model X` routes to the rolling baseline (line 152
    taken). Negating the ``and``-condition drops the model form -- the fake
    ``_cmd_bench_compare_history`` never runs."""
    seen = []
    monkeypatch.setattr(
        cli_bench, "_cmd_bench_compare_history",
        lambda args: seen.append(args) or 5)
    rc = cli.main(["bench", "compare", "--model", "probe-model"])
    assert seen, "compare-history body was not reached with --model"
    assert rc == 5


def test_compare_without_baseline_or_candidate_errors(capsys):
    """`bench compare` with neither file (line 158 taken): the usage guard
    answers on stderr with exit 2 and names the two-run spelling. Negating
    the condition skips the guard -- the compare then runs on missing paths
    and the exit-code assertion fails."""
    rc = cli.main(["bench", "compare"])
    assert rc == 2, f"missing-args guard did not answer, rc={rc}"
    assert "baseline candidate" in capsys.readouterr().err


def test_compare_missing_files_error_names_the_missing_one(tmp_path, capsys):
    """`bench compare` with one file missing (line 165 taken): the error
    names the missing file and exits 2. Negating the ``exists()`` check runs
    ``compare_runs`` on a path that is not there -- the error-text assertion
    fails."""
    keep = _write_run(tmp_path / "kept.jsonl")
    rc = cli.main([
        "bench", "compare", str(keep), str(tmp_path / "absent.jsonl"),
    ])
    assert rc == 2
    err = capsys.readouterr().err
    assert "absent.jsonl" in err, "the missing file was not named"
    assert "kept.jsonl" not in err


# --- cli_bench.py:178 / 181 / 188 / 191 -- the compare output forms ---

def test_compare_prints_provenance_lines_for_human_output(tmp_path, capsys,
                                                          monkeypatch):
    """The human compare prints the provenance check (line 178 taken, with
    ``--json`` unset). ``compare_runs`` is stubbed at the seam so the
    provenance dict is fully formed; negating ``not args.json`` suppresses
    the provenance lines for the human form -- the output assertion fails."""
    from delfin.agent import benchmark as benchmark

    base = _write_run(tmp_path / "base.jsonl")
    cand = _write_run(tmp_path / "cand.jsonl")
    monkeypatch.setattr(benchmark, "compare_runs",
                        lambda b, c: _cmp(_prov_match()))
    rc = cli.main(["bench", "compare", str(base), str(cand)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "instrument" in out, "human compare printed no provenance line"


def test_compare_refuses_when_the_instrument_differs(tmp_path, capsys,
                                                     monkeypatch):
    """A comparison whose provenance says the instrument differs is refused
    with exit 4 (line 181 taken, both sides of the ``and``). Negating either
    condition lets the comparison run instead of refusing -- the exit-code
    assertion fails."""
    from delfin.agent import benchmark as benchmark

    base = _write_run(tmp_path / "a.jsonl")
    cand = _write_run(tmp_path / "b.jsonl")
    monkeypatch.setattr(benchmark, "compare_runs",
                        lambda b, c: _cmp(_prov_diff()))
    rc = cli.main(["bench", "compare", str(base), str(cand)])
    assert rc == 4, f"the instrument refusal did not answer, rc={rc}"
    assert "instrument differs" in capsys.readouterr().err


def test_compare_json_form_prints_json_and_skips_human(tmp_path, capsys,
                                                       monkeypatch):
    """`bench compare --json` prints exactly the JSON document and exits 0
    (line 188 taken), before the markdown branch. ``compare_runs`` is
    stubbed so the document is well-formed; negating the ``args.json`` check
    prints the human form instead -- the json.loads assertion fails."""
    from delfin.agent import benchmark as benchmark

    base = _write_run(tmp_path / "a.jsonl")
    cand = _write_run(tmp_path / "b.jsonl")
    monkeypatch.setattr(benchmark, "compare_runs",
                        lambda b, c: _cmp(_prov_match()))
    rc = cli.main([
        "bench", "compare", str(base), str(cand), "--json",
    ])
    assert rc == 0
    parsed = json.loads(capsys.readouterr().out)
    assert isinstance(parsed, dict)


def test_compare_markdown_form_prints_a_table(tmp_path, capsys, monkeypatch):
    """`bench compare --markdown` prints the markdown table (line 191
    taken). ``compare_runs`` is stubbed so the table renderer has its
    input; negating the ``getattr(args, "markdown", False)`` check skips the
    table -- the pipe-character assertion fails."""
    from delfin.agent import benchmark as benchmark

    base = _write_run(tmp_path / "a.jsonl")
    cand = _write_run(tmp_path / "b.jsonl")
    monkeypatch.setattr(benchmark, "compare_runs",
                        lambda b, c: _cmp(_prov_match()))
    rc = cli.main([
        "bench", "compare", str(base), str(cand), "--markdown",
    ])
    out = capsys.readouterr().out
    assert rc == 0
    assert "|" in out, "markdown compare printed no table"


# --- _cmd_bench_baseline -- the gate's exit code is the verdict ---

@pytest.mark.parametrize("verdict, expected", [("regressed", 1),
                                               ("held", 0)])
def test_gate_on_a_run_file_exits_one_only_for_a_regression(
        tmp_path, capsys, monkeypatch, verdict, expected):
    """`bench gate <run file>` against a reference exits 1 for a regressed
    run and 0 otherwise. A script reads only this code, so keying it on any
    other verdict would let a regression land green."""
    import delfin.agent.bench_gate as bgate
    from delfin.agent import benchmark_baseline as bb

    run = _write_run(tmp_path / "run.jsonl")
    monkeypatch.setattr(bgate, "_is_branch_form", lambda args: False)
    monkeypatch.setattr(bb, "load_baseline", lambda path: object())
    monkeypatch.setattr(bb, "compare_to_baseline",
                        lambda rows, baseline: {"verdict": verdict})
    monkeypatch.setattr(bb, "format_baseline_report",
                        lambda result, baseline: f"verdict {verdict}")
    rc = cli.main(["bench", "gate", str(run)])
    assert rc == expected, f"verdict {verdict!r} gave rc={rc}"
    assert f"verdict {verdict}" in capsys.readouterr().out
