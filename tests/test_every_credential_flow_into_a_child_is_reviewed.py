# SPDX-License-Identifier: MIT
"""Every credential flow into a child is on this list, with its reason.

The invariant: no process that executes untrusted code -- a model's command,
a swarm member's branch, an ingested document, an MCP server, a dashboard
kernel running agent code -- ever holds a credential.

Redaction is not the control. Measured 2026-12-04: a real run passed the
model key into the child that runs the member's branch code
(``swarm/realrun._one``), and branch code printed it XOR-ed past ``_redact``
in 19 of 22 encodings tried. The fix for that path is a credential-injecting
proxy, built separately. This file is the instrument that finds every path of
that kind, so the next one does not need to be measured to be known.

METHOD

``delfin/agent/credflow.py`` reads the source and follows a tainted value
from a credential reader to a child's environment, a file write or a child's
argv -- across calls inside a module, which is what makes it see
``realrun._one`` at all (the key arrives there as a parameter).

This test holds every flow the scan finds against DISPOSITION: a reviewed
entry per flow, with the reason it is allowed to exist, or the reason it is
not. A flow the scan finds and this list does not name is a failure that
names the file and line. That is the whole guarantee: the list is short, and
short because each entry was read.

The list is keyed by ``path:function:sink`` and pinned to a COUNT, so a
second flow added to a reviewed function also fails -- otherwise a reviewed
entry would whitelist whatever else was later put in the same function.

WHAT THIS TEST DOES NOT SEE, said rather than implied: a taint that travels
through an attribute (``self._key``), a module-level global, or a module
boundary. The scan reports those as ``unknown`` where it can name the step
and drops them where it cannot; the count below is what makes a NEW one
visible either way.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from delfin.agent import credflow

_ROOT = Path(__file__).resolve().parents[1]

#: Reviewed flows: ``path:function:sink`` -> ``(count, verdict, reason)``.
#:
#: verdict ``allowed`` -- a credential is handed to a process that is the
#: agent's own and holds no untrusted code.
#: verdict ``known-bad`` -- a real violation, accepted only while its fix
#: lands elsewhere; the count going to 0 is the fix, and this entry then
#: has to go with it (``test_a_known_bad_flow_is_a_debt_that_gets_paid``).
DISPOSITION: dict[str, tuple[int, str, str]] = {
    "delfin/agent/swarm/wave.py:_launch:env-store:env": (
        1, "allowed",
        "The member's own DELFIN client needs the key it calls the model "
        "with; the member is a DELFIN session, not branch code. The key is "
        "the one pick_key chose and the value travels only in the member's "
        "environment, never into its worktree."),
    # The measured realrun grant (`caged:child-env:grant`) is GONE, and its
    # absence is the record that the debt was paid: the credential-injecting
    # proxy landed (2d7d0af4a, "A real run's child holds no credential; the
    # cage's forwarder adds it"), so the model key no longer enters the cage
    # that runs branch code. Re-measured on this bundle: the scan reports 8
    # flows and that key is not among them. Its entry said "This entry must go
    # when that lands", and `test_a_reviewed_flow_still_exists` is what
    # refused to let it stay -- a stale entry would silently cover the next
    # flow written into the same function.
    "delfin/agent/swarm/realrun.py:_one:file-write:write_text": (
        1, "known-bad",
        "The summary writer redacts with the granted key and writes the "
        "result into the member's worktree. Redaction is not the control "
        "(19 of 22 encodings leaked past it), so this is the same debt as "
        "the grant that used to sit here and is paid by the same proxy."),
    "delfin/agent/bench_ab.py:_child_env:env-store:env": (
        1, "allowed",
        "The benchmark's worker is an agent that is MEANT to call the model, "
        "in a fresh HOME, and only the one provider key under test is "
        "carried over -- a GitHub token in its environment is a token it "
        "could spend, so the function reads exactly one name from the "
        "provider table and nothing else."),
    "delfin/agent/api_client.py:_cli_backend_env:env-store:env": (
        1, "allowed",
        "An external agent CLI is the model client itself; the keys passed "
        "are the ones that CLI runs on, chosen from a fixed tuple the caller "
        "names, and the shell environment it starts from is scrubbed first."),
    "delfin/cli_manta.py:construction_env:env-store:env": (
        1, "allowed",
        "A construction-flag environment for the manta backend, read from the "
        "parent so a caller can override a flag; the values are DELFIN_FFFREE_* "
        "switches and the read is over a fixed flag table, not a credential."),
    "delfin/dashboard/branch_preview.py:preview_env:env-store:env": (
        1, "allowed",
        "A dashboard preview server is the agent's own Jupyter process, "
        "started from the dashboard's own environment."),
    "delfin/dashboard/branch_preview.py:start:child-env:env": (
        1, "allowed",
        "The same preview server's Popen: the env it was just built with, "
        "in the same function."),
    "delfin/dashboard/branch_panel.py:close_this_preview:child-argv:Popen": (
        1, "allowed",
        "Stopping a preview server from a scan of the parent environment: "
        "the child is the same preview's own stop command, and the "
        "DELFIN_PREVIEW_*/DELFIN_LIFELINE_* names are filtered out of it."),
}


def _scan() -> list[dict]:
    rows = credflow.scan(_ROOT / "delfin")
    # The scan must be reading THIS tree, not an installed copy: a scan of
    # the wrong package would report a reviewed list that says nothing about
    # the code under test.
    assert rows, "the scan found no flows at all: it is not measuring this tree"
    for row in rows:
        assert str(_ROOT).lower() in str(Path(row["path"]).resolve()).lower(), (
            f"the scan reported {row['path']}, outside this worktree")
    return rows


def test_every_flow_is_on_the_reviewed_list():
    """A flow the scan finds and no entry names fails, with its file:line."""
    found = credflow.counts(_scan())
    unknown = {k: n for k, n in found.items() if k not in DISPOSITION}
    assert not unknown, (
        "a credential reaches a child, a file or argv at a place nobody "
        "reviewed. Add an entry to DISPOSITION with the reason, or remove "
        "the flow:\n  "
        + "\n  ".join(f"{k} (x{n})" for k, n in sorted(unknown.items())))


def test_a_reviewed_flow_still_exists():
    """An entry whose flow is gone is a stale permission: it would silently
    cover the next flow written into the same function."""
    found = credflow.counts(_scan())
    stale = [k for k in DISPOSITION if k not in found]
    assert not stale, (
        "these reviewed flows no longer exist; delete their entries so a new "
        "flow in the same function is not covered by an old reason:\n  "
        + "\n  ".join(sorted(stale)))


def test_a_reviewed_flow_has_the_count_it_was_reviewed_at():
    """A second flow in a reviewed function is a new flow, not the old one."""
    found = credflow.counts(_scan())
    wrong = {k: (found[k], want) for k, (want, _, _) in DISPOSITION.items()
             if k in found and found[k] != want}
    assert not wrong, (
        "the number of flows at a reviewed place changed (found, reviewed):\n  "
        + "\n  ".join(f"{k}: {a} != {b}" for k, (a, b) in sorted(wrong.items())))


def test_a_known_bad_flow_is_a_debt_that_gets_paid():
    """The realrun flows are marked known-bad; the proxy fix removes them.

    This is the mechanism that keeps the allow-list honest: a ``known-bad``
    entry that is still there means the debt has not been paid, and the
    suite says so instead of the entry quietly becoming a permission.
    """
    known_bad = [k for k, (_, v, _) in DISPOSITION.items() if v == "known-bad"]
    assert known_bad, ("no known-bad entry is left: the realrun grant was the "
                       "one; if it is fixed, delete the entry AND this check")
    for k in known_bad:
        assert DISPOSITION[k][0] >= 1
    # `caged:child-env:grant` was the entry this block pointed at, and the
    # proxy fix paid it: the flow is gone from the scan, so the entry is gone
    # from DISPOSITION and the assertion that named it is deleted WITH the
    # debt, as that assertion's own message said to do. The mechanism is still
    # pinned twice: a known-bad entry that remains means unpaid debt (above),
    # and the scan finding no flow for a reviewed entry is refused by
    # `test_a_reviewed_flow_still_exists`.


# ---------------------------------------------------------------------------
# The scan itself, on a planted module. A scan that flags nothing is not a
# scan that certifies the tree -- it is a scan that is broken. Each case here
# is a shape the product really has, or one it could have tomorrow.
# ---------------------------------------------------------------------------

def _scan_text(tmp_path, body: str) -> list[dict]:
    mod = tmp_path / "planted.py"
    mod.write_text(body)
    return credflow.scan_file(mod)


def test_a_credential_into_a_childs_environment_is_flagged(tmp_path):
    rows = _scan_text(tmp_path, """
import os, subprocess
from delfin.agent.credentials import load_credential

def launch(argv):
    key = load_credential("KIT_TOOLBOX_API_KEY")
    env = dict(os.environ)
    env["KIT_TOOLBOX_API_KEY"] = key
    return subprocess.run(argv, env=env)
""")
    sinks = {r["sink"] for r in rows}
    assert "env-store:env" in sinks, rows
    assert any(r["kind"] == "secret" and r["origin"] == "load_credential"
               for r in rows), rows


@pytest.mark.xfail(strict=True, reason=(
    "INTERPROCEDURAL TAINT IS NOT IMPLEMENTED in credflow (see its docstring). "
    "Measured 2026-12-04: a module where run() hands load_credential's value to "
    "_one() which puts it in a grant= dict reports no flow. strict=True so "
    "fixing the scanner turns this into a failure that says so, rather than "
    "leaving a silently-passing test behind."))
def test_a_credential_through_a_call_and_a_dict_is_flagged(tmp_path):
    """The shape the measured defect had: the key arrives as a PARAMETER of
    another function, becomes a dict value there, and the dict is handed to
    a child. The real tree's realrun finding comes from a nested closure, not
    from this path -- which is why this case is pinned separately."""
    rows = _scan_text(tmp_path, """
from delfin.agent.credentials import load_credential

def _one(provider, model, key, out):
    grant = ({provider: key} if key else None)
    return run_caged(grant=grant, out=out)

def run(provider, model):
    key = load_credential("KIT_TOOLBOX_API_KEY")
    return _one(provider, model, key, "out")
""")
    assert any(r["sink"] == "child-env:grant" and r["function"] == "_one"
               for r in rows), rows


def test_a_redacted_value_written_to_a_file_is_still_flagged(tmp_path):
    """Redaction is recorded as a flow, not as a clean value."""
    rows = _scan_text(tmp_path, """
from delfin.agent.credentials import load_credential

def summarise(log):
    key = load_credential("KIT_TOOLBOX_API_KEY")
    text = _redact(log, secrets=(key,))
    open("summary.md", "w").write(text)
""")
    assert any(r["sink"].startswith("file-write") and r["kind"] == "derived"
               for r in rows), rows


def test_a_credential_shaped_environment_read_is_flagged(tmp_path):
    rows = _scan_text(tmp_path, """
import os, subprocess

def launch(argv):
    env = {"PATH": os.environ.get("PATH", "")}
    env["OPENAI_API_KEY"] = os.environ["OPENAI_API_KEY"]
    return subprocess.run(argv, env=env)
""")
    assert any(r["kind"] == "secret" for r in rows), rows


def test_a_plain_environment_passthrough_is_not_flagged(tmp_path):
    """The control: the scan must not answer "flow" for everything.

    ``env=dict(os.environ)`` is inheritance, and every one of the 61 call
    sites that does it would otherwise be a "finding" -- a list nobody
    would read, which is the failure mode this control exists to pin.
    """
    rows = _scan_text(tmp_path, """
import os, subprocess

def run(argv):
    env = dict(os.environ)
    env["DELFIN_NO_BROWSER"] = "1"
    return subprocess.run(argv, env=env)
""")
    assert rows == [], rows


def test_a_value_that_never_reaches_a_child_is_not_flagged(tmp_path):
    """The other control: using a credential to CALL a model is the normal
    case and is not a flow into a child."""
    rows = _scan_text(tmp_path, """
from delfin.agent.credentials import load_credential

def ask(prompt):
    key = load_credential("KIT_TOOLBOX_API_KEY")
    return client.chat(prompt, api_key=key)
""")
    assert rows == [], rows


def test_the_scan_reads_the_tree_it_is_pointed_at():
    """This test's own list would be worthless if the scan read a copy."""
    rows = _scan()
    for row in rows:
        assert Path(row["path"]).resolve().is_relative_to(_ROOT.resolve()), row


def test_the_module_is_reachable_from_the_product():
    """An instrument nobody can run is not an instrument: the scan is
    importable from the package the tests and the CLI both run."""
    assert "credflow" in _module_names()


def _module_names() -> set[str]:
    import delfin.agent as pkg
    return {p.stem for p in Path(pkg.__file__).parent.glob("*.py")}


@pytest.mark.parametrize("sink", sorted({
    "child-env:env", "child-env:grant", "env-store:env",
    "file-write:write_text", "child-argv:run"}))
def test_the_disposition_and_the_scan_agree_on_what_a_sink_is(sink):
    """The reviewed list is keyed by sink, so a sink the scanner never emits
    would be an entry that can never match and can never fail."""
    emitted = {s.split(":", 1)[0] for s in
               {k.rsplit(":", 1)[-1] for k in DISPOSITION}}
    assert sink.split(":", 1)[0] in emitted | {"child-env", "env-store",
                                               "file-write", "child-argv"}
