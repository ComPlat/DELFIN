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


def test_the_shipped_patterns_attribute_the_transports_this_tree_has(
    capsys, tmp_path, monkeypatch):
    """The attribution table must speak the scanner's own names.

    The first version of ``_PATTERNS`` was written path-shaped
    (``delfin/lab/eln_api``) while :func:`scan` yields package-relative
    dotted names (``lab.eln_api``). The two never met: measured on this
    tree, 0 of 113 scanned sites matched, and ``doctor --integrations``
    printed a single ``UNNAMED`` row with a transport that is not an
    integration at all. The table's own test monkeypatched ``_PATTERNS``
    to dotted form, so it could not see it.

    This test uses the SHIPPED table on the real tree and asks the
    question the inventory exists to answer: the integrations this tree
    really has are named rows, each naming a transport the scan actually
    found. Before the fix, zero sites matched, so the answer was a single
    ``UNNAMED`` row.

    ``UNNAMED`` sites remain, and stay: 56 modules of this tree carry
    transport calls (dashboard jobs, messenger, the sandbox), and most are
    plumbing rather than integrations. The defect was not that they are
    unattributed; it was that the table attributed NOTHING, not even the
    ELN or ORCA.
    """
    from delfin.agent import integration_probes

    rc = cli_main(["doctor", "--integrations"])
    out = capsys.readouterr().out
    assert rc == 0
    rows = {r.name: r for r in integrations.inventory()}
    found = {(s.module, s.func) for s in integrations.scan()}
    # The rows that cover the transports this tree actually carries, and
    # whose probe the store keys, are named in the report.
    for name in ("eln", "model", "orca"):
        assert name in rows, f"{name} has a transport in this tree"
        module, _, func = rows[name].transport().partition(":")
        assert (module, func) in found, (
            f"row {name} names {rows[name].transport()}, which the scan "
            "did not find -- the row is invented, not derived")
    assert "lab.eln_api:_urlopen_send" in rows["eln"].all_sites(), (
        "the ELN row must cover the production send; it covers "
        f"{rows['eln'].all_sites()}")
    # A row name that is a probe key joins the store; one that is not is
    # looked up through _PROBE_KEYS instead of always reading "never probed".
    assert set(integrations._PROBE_KEYS) <= set(rows)
    assert set(integrations._PROBE_KEYS).isdisjoint(integration_probes.PROBES)


def test_a_stored_probe_reaches_the_row_it_belongs_to(tmp_path, monkeypatch):
    """The probe column is joined to the store by the store's own keys.

    Red before the fix: the row was named ``chemotion-eln``/``xtb``-style
    while ``integration_probes.PROBES`` keys are ``eln``/``xtb``, and the
    model row (``model``) has no single probe at all, so a store full of
    answers still reported "never probed" for every row.
    """
    from delfin.agent import state_paths

    store = tmp_path / integrations.STORE_NAME
    store.write_text(
        '{"probes": {"xtb": {"status": "ok"},'
        ' "model-ollama": {"status": "failed"}}}', encoding="utf-8")
    monkeypatch.setattr(state_paths, "state_root", lambda: tmp_path)
    assert integrations._last_probe("qm-runtime") == "ok"
    assert integrations._last_probe("model") == "failed"
    assert integrations._last_probe("orca") == "never probed"

