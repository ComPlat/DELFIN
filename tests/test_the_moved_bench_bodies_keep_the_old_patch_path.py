"""The bench bodies moved to cli_bench.py, and a patch on the OLD path bites.

Package scl's first cut out of ``delfin/agent/cli.py`` moved the
``cmd_bench`` family to ``delfin/agent/cli_bench.py``. The risk every
extraction of this repo carries (docs, delfin/agent/dev_map_docs.py rule 1)
is the silent unbinding: a plain ``from .cli_bench import cmd_bench`` keeps
callers working, but a test that patches
``monkeypatch.setattr(agent_cli, "_cmd_bench_nightly", ...)`` stops taking
effect, because the moved code resolves its globals in cli_bench's module
dict and the patched value sitting on cli.py is never read.

This test drives the product entry point (``cli.main``) with the ``bench
nightly`` verb and a patched body on the OLD module path, and asserts the
patched body ran -- which is exactly what fails on a plain re-export, and
what cannot even be imported on the base (no cli_bench module there yet).
The control test at the bottom passes before and after the move: it pins
the behaviour a plain re-export would also keep (old import paths resolve),
so a green run of the first test is not credited to a weaker claim.
"""
from __future__ import annotations

from delfin.agent import cli


def test_a_patch_on_the_old_cli_path_bites_inside_the_moved_bodies(monkeypatch):
    """`bench nightly` through cli.main must reach cli.py's patched body.

    cmd_bench lives in cli_bench.py now; its call to _cmd_bench_nightly is
    an intra-family call that a plain re-export would resolve against
    cli_bench's own globals -- the patch would be silently ignored and the
    real nightly would try to run. The seam (_bench_symbol in cli_bench.py)
    must prefer the attribute set on delfin.agent.cli instead.
    """
    called: list = []

    def _fake_nightly(args):
        called.append(args)
        return 42

    # Red on the base for its own reason: on origin/main the body had not
    # moved, so cmd_bench resolved in cli.py and this assertion fails.
    assert cli.cmd_bench.__module__ == "delfin.agent.cli_bench"
    monkeypatch.setattr(cli, "_cmd_bench_nightly", _fake_nightly)
    rc = cli.main(["bench", "nightly", "--model", "scl.probe"])
    assert rc == 42, f"main returned {rc}: the patched body did not run"
    assert len(called) == 1
    assert called[0].model == "scl.probe"


def test_moved_bodies_live_in_cli_bench_and_cli_reexports_them():
    """The module split is real: the body resolves in cli_bench, while every
    old path (attribute and direct import) still names the same object."""
    import delfin.agent.cli_bench as cli_bench
    from delfin.agent.cli_bench import cmd_bench as direct_cmd_bench

    assert cli_bench.cmd_bench.__module__ == "delfin.agent.cli_bench"
    # Old paths: attribute on cli, and `from delfin.agent.cli import cmd_bench`
    assert cli.cmd_bench is cli_bench.cmd_bench is direct_cmd_bench
    for name in ("_cmd_bench_ab", "_cmd_bench_baseline", "_cmd_bench_nightly",
                 "_cmd_bench_compare_history", "_resolve_run_file",
                 "_default_baseline_path", "_print_behavior_rates",
                 "_bench_schedule_hint"):
        assert getattr(cli, name) is getattr(cli_bench, name), name


def test_unpatched_the_seam_resolves_to_the_moved_own_object():
    """Control for the seam itself: with nothing patched on cli.py, the
    lookup answers with cli_bench's own object (identity, not a copy), so
    the seam adds no indirection cost to the normal call."""
    import delfin.agent.cli_bench as cli_bench

    assert cli_bench._bench_symbol("_cmd_bench_ab") is cli_bench._cmd_bench_ab
    assert cli_bench._bench_symbol("_BENCH_SCHEDULE_HINT") is \
        cli_bench._BENCH_SCHEDULE_HINT


def test_control_the_old_public_entry_still_routes_to_the_real_body(capsys):
    """Control that passes on BOTH base and branch: `bench list` through
    cli.main lists the shipped tasks without a model. If this one were the
    only green test, nothing about the extraction would be proven -- the
    first test is what proves it."""
    rc = cli.main(["bench", "list"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "tasks" in out
