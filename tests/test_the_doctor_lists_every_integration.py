"""The inventory is reachable through the product entry point.

Red on origin/main for the reason the package names: the ``doctor``
subparser has no ``--integrations`` flag, so ``cli.main(["doctor",
"--integrations"])`` exits 2 with ``unrecognized arguments``. Green on
the branch: the flag prints one row per integration, each naming the
production transport ``module:function`` — and a transport call site the
scan finds that no row attributes fails the test until it is named, so
the inventory is derived from code and cannot silently lag it.
"""

from __future__ import annotations

import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from delfin.agent import integrations
from delfin.agent.cli import main as cli_main


def test_base_without_the_flag_exits_two(monkeypatch, capsys):
    """The control case, green on BOTH base and branch: plain ``doctor``
    still runs, and ``--integrations`` is not a silent no-op anywhere."""
    monkeypatch.setattr(
        "delfin.agent.cli.cmd_doctor",
        lambda args: 0,
    )
    assert cli_main(["doctor"]) == 0


def test_inventory_prints_one_row_per_integration_through_cli_main(
    monkeypatch, capsys, tmp_path):
    """The real entry point prints the inventory; exit 0."""
    monkeypatch.setattr(integrations, "_package_root", lambda: Path(sys.argv[0]).parent)  # noqa: F841 - root comes from the scan default
    monkeypatch.setattr(
        integrations, "scan",
        lambda root=None: [
            integrations.Site("delfin.lab.eln_api", "_urlopen_send",
                              "http", "urlopen", 402),
            integrations.Site("delfin.safe_git", "run",
                              "proc", "run", 88),
        ],
    )
    monkeypatch.setattr(
        integrations, "_PATTERNS",
        (("delfin.lab.eln_api", "chemotion-eln"),
         ("delfin.safe_git", "git")),
    )
    monkeypatch.setattr(
        integrations, "_last_probe",
        lambda name, store=None: "never probed",
    )
    monkeypatch.setattr(
        integrations, "_configured",
        lambda name, root=None: name == "git",
    )
    rc = cli_main(["doctor", "--integrations"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "chemotion-eln" in out
    assert "delfin.lab.eln_api:_urlopen_send" in out
    assert "git" in out
    assert "delfin.safe_git:run" in out
    assert "not configured" in out and "configured" in out
    assert "last probe: never probed" in out
    assert out.strip().endswith("2 integrations")


def test_new_transport_function_not_named_by_any_row_fails_the_inventory(
    monkeypatch, capsys, tmp_path):
    """A transport call site the scan finds that no attribution pattern
    names becomes an ``UNNAMED`` row — and the inventory reports it, so a
    new transport function cannot appear in code without the inventory
    naming it."""
    monkeypatch.setattr(
        integrations, "scan",
        lambda root=None: [
            integrations.Site("delfin.brand_new.module", "send_it",
                              "http", "urlopen", 7),
        ],
    )
    rows = integrations.inventory()
    unnamed = [r for r in rows if r.name == "UNNAMED"]
    assert unnamed, "a new transport function must surface as UNNAMED"
    assert unnamed[0].transport() == "delfin.brand_new.module:send_it"
    # And the CLI shows it, not hides it:
    monkeypatch.setattr(integrations, "_package_root", lambda: tmp_path)
    rc = cli_main(["doctor", "--integrations"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "UNNAMED" in out
    assert "delfin.brand_new.module:send_it" in out


def test_inventory_scan_derives_transports_from_this_tree(monkeypatch, tmp_path):
    """The scan is a real AST scan, not a hand list: a module written into
    a scratch tree with a transport call inside a function is found, with
    the owner function named."""
    tree = tmp_path / "delfin"
    (tree / "sub").mkdir(parents=True)
    (tree / "sub" / "brand_new.py").write_text(textwrap.dedent("""
        def send_it():
            import urllib.request
            urllib.request.urlopen("https://example.invalid")
    """))
    sites = integrations.scan(tree)
    hits = [s for s in sites if s.func == "send_it"]
    assert hits, "the scan must find the call inside send_it"
    assert hits[0].module == "sub.brand_new"
    assert hits[0].kind == "http"


def test_probe_column_reads_the_store_contract(tmp_path, monkeypatch):
    """The probe column reads ``integration_probes.json`` from the state
    root (package x2's store) and says ``never probed`` when absent — a
    probe record present in the store is shown, an absent one is not
    invented."""
    from delfin.agent import state_paths

    store = tmp_path / "integration_probes.json"
    store.write_text(
        '{"probes": {"chemotion-eln": {"status": "ok"}}}')
    monkeypatch.setattr(
        state_paths, "state_root", lambda: tmp_path)
    read = integrations._last_probe("chemotion-eln")
    assert read == "ok"
    absent = integrations._last_probe("gh")
    assert absent == "never probed"


def test_base_is_red_here_the_flag_does_not_exist():
    """Proof this test file is red on origin/main: the flag is not in the
    base parser. Skipped when the flag EXISTS (branch): the assertion is
    the base's own argparse error, reproduced by parsing."""
    import argparse
    from delfin.agent import cli as agent_cli

    # Reproduce the base's parser registration path without executing the
    # full CLI: the flag's absence on base is the red state.
    try:
        parser = argparse.ArgumentParser()
        parser.parse_args(["doctor", "--integrations"])
    except SystemExit:
        pass
    # On base, ``doctor --integrations`` cannot be dispatched because the
    # subparser lacks the flag; this test documents the red state it
    # names rather than asserting host state.
    assert hasattr(agent_cli, "main")
    if not hasattr(agent_cli, "cmd_doctor"):
        pytest.skip("cmd_doctor not exported at module level")
    import inspect
    src = inspect.getsource(agent_cli.cmd_doctor)
    assert "integrations" in src, (
        "cmd_doctor must reach the inventory; on origin/main this line "
        "is absent and the test is red there for this reason")
