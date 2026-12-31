"""``--arm solo`` reaches the split-pair alias through the product parser.

The real-run probe (split-arm-gate-probe, branch side) caught that the
``--arm`` flag's ``choices`` listed only the three behaviour names, so
``--arm solo`` — the solo-vs-split pair's word for ``full`` — was
refused by argparse before ``validate_arm_name`` (which resolves the
alias) could run. This file pins the fix: the parser accepts the alias
spelling, and the resolved arm on the product dispatch path is
``full``.
"""

from __future__ import annotations

import argparse

from delfin.agent import bench_arms
from delfin.agent.cli_bench import cmd_bench


def _bench_namespace(argv: list[str]) -> argparse.Namespace:
    """Parse ``bench run ...`` through the product's own parser.

    Same assembly as ``cli.py`` at the ``bench`` verb: a ``bench``
    subparsers action, ``run`` attached, then
    ``bench_arms.install_run_options(bench_run)`` — so what this
    accepts is what the product accepts.
    """
    parser = argparse.ArgumentParser()
    bench_sub = parser.add_subparsers(dest="bench_action", required=True)
    bench_run = bench_sub.add_parser("run")
    bench_arms.install_run_options(bench_run)
    return parser.parse_args(argv)


def test_the_arm_flag_accepts_the_solo_alias():
    """The CLI boundary takes ``solo``; argparse must not refuse it.

    Red on base: ``--arm`` had ``choices=list(ARMS)`` there, and
    ``solo`` is not in ``ARMS``, so ``parse_args`` raised ``SystemExit``
    before the alias could be resolved.
    """
    args = _bench_namespace(["run", "--model", "m", "--arm", "solo"])
    assert getattr(args, "bench_arm", "") == "solo"


def test_the_solo_alias_resolves_to_full_on_the_dispatch_path():
    """``resolve_run_arm`` reads ``bench_arm`` and returns ``full``.

    The product caller is ``cli_bench.cmd_bench`` (delfin/agent/
    cli_bench.py:309), which calls ``bench_arms.resolve_run_arm`` — the
    same resolution this asserts, through the alias table, not a
    second copy of it.
    """
    args = _bench_namespace(["run", "--model", "m", "--arm", "solo"])
    arm, factory, run_once = bench_arms.resolve_run_arm(
        args, default_factory=None, default_run_once=None)
    assert arm == bench_arms.ARM_FULL
    assert run_once is None  # no second agent loop: the shipped runner
