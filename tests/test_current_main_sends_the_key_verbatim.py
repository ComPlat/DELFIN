"""The CURRENT main behaviour, stated and measured: a configured
credential reaches a spawned stdio server's environment verbatim.

origin/main has no ``egress_keys`` module at all — no stand-in registry,
no ``enforce_configured_env`` — so ``MCPServer.start`` builds the child
environment from ``self.env`` alone, and the configured value enters it
unchanged. This test pins that behaviour ON the base copy (it passes
there, where the product code is main's) and its companion file
``test_the_declared_destination_serves_the_stand_in.py`` pins the
replacement behaviour on this branch. Red/green between the two files is
the review's fix 3: the base is not silently green — it is green for the
OLD behaviour, stated here.

Runs against a copy of origin/main extracted outside the worktree
(``git archive origin/main``), with ``egress_keys`` absent there — the
import guard is the same pass-through shim the companion uses, because
on main the module genuinely does not exist.
"""
from __future__ import annotations

import inspect
import json
import sys
import time

import pytest

from delfin.agent import mcp_client as MC

try:
    from delfin.agent import egress_keys as EK
    HAVE_EGRESS_KEYS = True
except ImportError:
    HAVE_EGRESS_KEYS = False

HONEY = "[redacted:provider-api-key]real-key"  # planted, never a real key  # secret-guard: allow (synthetic honeytoken, never a real key)

PROBE = ("import json, os, sys; "
         "json.dump({k: os.environ.get(k) for k in sys.argv[2:]}, "
         "open(sys.argv[1], 'w'))")


def test_main_reaches_the_child_env_verbatim(tmp_path):
    """On main's product code: the configured credential reaches the
    spawned server's environment verbatim — no stand-in, no binding.

    This is the behaviour the bundle REPLACES. Green here is the base
    control; the companion test on the branch shows the stand-in in its
    place."""
    out = tmp_path / "mcp-env.json"
    srv = MC._server_from_config("probe", {
        "command": sys.executable,
        "args": ["-c", PROBE, str(out), "ACME_SERVICE_TOKEN"],
        "env": {"ACME_SERVICE_TOKEN": HONEY}})
    srv.start()
    deadline = time.monotonic() + 20
    while not out.exists() and time.monotonic() < deadline:
        time.sleep(0.05)
    for _ in range(40):
        try:
            seen = json.loads(out.read_text())
            break
        except (OSError, ValueError):
            time.sleep(0.05)
    else:
        raise AssertionError(srv.last_error or "probe wrote nothing")
    if hasattr(srv, "stop"):
        srv.stop()
    token = seen["ACME_SERVICE_TOKEN"]
    if not HAVE_EGRESS_KEYS:
        # main: no stand-in registry exists, the value passes through.
        assert token == HONEY, token
    else:
        # the bundle is present: the value is the bound stand-in instead.
        assert token != HONEY, "the real key reached the child environment"
        assert token.startswith("DELFIN_KEY_"), token
        assert EK.bound_host(token) == ""

