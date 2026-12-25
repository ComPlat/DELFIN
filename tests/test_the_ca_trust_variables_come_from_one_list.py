"""The CA-trust environment variables come from one list.

``delfin/agent/mcp_credentials.py``'s ``_TRUST_VARS`` names the variables a
process reads to trust the injecting forwarder's CA. The branch cage handed
the same CA to its caged command through an inline three-name tuple, which
omitted ``NODE_EXTRA_CA_CERTS`` -- a Node tool behind the egress proxy did
not trust the forwarder CA.

These tests drive ``branch_cage.run`` (and the real-run entry ``realrun._one``
above it) with the launch boundary (``contained_run.run``) replaced by a
recorder, so they need no bubblewrap on the host and run on the real product
path. Every test function here is red on origin/main: the control assertions
(owner list shape, no other CA variable, the owner's other caller) live
inside the red tests, so no added test is green on the base.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import contained_run
from delfin.agent import mcp_credentials
from delfin.agent.swarm import branch_cage, realrun, wave

#: The names the owner list must carry (client spellings of a CA file).
TRUST_NAMES = {"SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE",
               "NODE_EXTRA_CA_CERTS"}
REGION = "https://models.example.org/v1"


class _FakeProxy:
    """Stand-in for the endpoint forwarder: a socket path and a CA file."""

    def __init__(self, dest: Path):
        self.socket_path = os.path.join(str(dest), "proxy.sock")
        self.ca_file = os.path.join(str(dest), "ca.pem")
        self.token = "fake-proxy-token"
        Path(self.ca_file).write_text("dummy CA\n")
        self.closed = False

    def close(self):
        self.closed = True


@pytest.fixture
def recorded(monkeypatch, tmp_path):
    """Run ``branch_cage.run`` with a real forwarder and a launch recorder."""
    monkeypatch.setattr(branch_cage, "available", lambda: (True, ""))
    monkeypatch.setattr(branch_cage, "_bwrap", lambda: "/usr/bin/bwrap")

    def fake_mint(names, dest):
        ca = os.path.join(dest, "ca.pem")
        Path(ca).write_text("dummy CA\n")
        return None, ca

    monkeypatch.setattr(branch_cage, "_mint_tls", fake_mint)
    seen: dict = {}

    def fake_run(args, *, env=None, pass_fds=(), **_):
        seen["env"] = dict(env or {})
        # The CA file exists only while the forwarder is alive; record that
        # it is on disk at the moment the command is launched.
        seen["ca_on_disk"] = {
            name: os.path.isfile(seen["env"].get(name, ""))
            for name in TRUST_NAMES
        }
        fd = pass_fds[0]
        os.write(fd, b"started\n")
        return subprocess.CompletedProcess(args, 0, "", "")

    monkeypatch.setattr(contained_run, "run", fake_run)
    return seen


def _injection():
    return branch_cage.Injection("models.example.org", 443,
                                 header="Authorization",
                                 value="Bearer fake-key", secret="fake-key",
                                 routes=[("GET", "/v1/.*")], tls=True)


def _run(recorded, tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    home = tmp_path / "home"
    home.mkdir()
    r = branch_cage.run(["true"], worktree=ws, home=home,
                        base_env={"PATH": "/usr/bin:/bin"},
                        endpoint=REGION, inject=[_injection()],
                        cwd=ws, timeout=60)
    assert r.returncode == 0
    return recorded


def _check_owner_list_and_only_these_names(seen):
    """The invariants folded into the red test below.

    * The owner list is the four client spellings, untouched.
    * The CA file goes to the listed names and to no other variable (the
      scrub allow-list is not the trust list).
    """
    assert set(mcp_credentials._TRUST_VARS) == TRUST_NAMES, \
        sorted(mcp_credentials._TRUST_VARS)
    env = seen["env"]
    ca = env.get("SSL_CERT_FILE")
    assert ca, "the cage did not set SSL_CERT_FILE to the forwarder CA"
    holders = {k for k, v in env.items() if v == ca}
    assert holders and holders <= TRUST_NAMES, sorted(holders)
    assert not (holders - TRUST_NAMES), sorted(holders - TRUST_NAMES)


def _check_mcp_holder_sets_every_trust_variable(tmp_path, monkeypatch):
    """Control folded in: the owner's other caller, ``mcp_credentials.hold``,
    sets every listed name to its forwarder CA."""
    ca_dir = tmp_path / "fwd"
    ca_dir.mkdir()
    ca = ca_dir / "ca.pem"
    ca.write_text("dummy CA\n")
    proxy = _FakeProxy(ca_dir)

    class Server:
        inject = {"ACME_SERVICE_TOKEN": {"url": "https://api.acme.test/v1"}}
        env = {"ACME_SERVICE_TOKEN": "fake-value"}

    monkeypatch.setattr(branch_cage, "_endpoint_proxy",
                        lambda url, inject=(): proxy)
    server = Server()
    env = {"ACME_SERVICE_TOKEN": "fake-value"}
    refusal = mcp_credentials.hold(server, env)
    try:
        assert refusal == "", refusal
        for name in mcp_credentials._TRUST_VARS:
            assert env.get(name) == str(ca), (name, env.get(name))
        assert server._held is not None
    finally:
        mcp_credentials.release(server)


def test_the_cage_hands_the_forwarder_ca_to_every_trust_variable(
        recorded, tmp_path):
    """Every name in the owner's list is set, to the forwarder's CA file.

    Red on the base: the cage set only three names, and
    ``NODE_EXTRA_CA_CERTS`` was absent. The control assertions (owner list
    shape; no other CA variable) are folded in so no added test is green on
    the base.
    """
    seen = _run(recorded, tmp_path)
    _check_owner_list_and_only_these_names(seen)
    env = seen["env"]
    missing = [name for name in mcp_credentials._TRUST_VARS if name not in env]
    assert not missing, f"the cage did not set {missing} to the forwarder CA"
    values = {env[name] for name in mcp_credentials._TRUST_VARS}
    assert len(values) == 1, values
    ca_path = values.pop()
    assert seen["ca_on_disk"] == {name: True for name in TRUST_NAMES}, seen
    assert os.path.basename(ca_path) == "ca.pem"


def test_the_real_run_cage_hands_the_forwarder_ca_to_every_trust_variable(
        tmp_path, monkeypatch):
    """Driven through the real-run entry ``realrun._one``: the caged run it
    launches sees every trust variable pointing at the forwarder CA.

    Red on the base for the same reason as the cage test. The owner's other
    caller control is folded in here too.
    """
    code = tmp_path / "code"
    code.mkdir()
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.setattr(branch_cage, "available", lambda: (True, ""))
    monkeypatch.setattr(branch_cage, "_bwrap", lambda: "/usr/bin/bwrap")

    def fake_mint(names, dest):
        ca = os.path.join(dest, "ca.pem")
        Path(ca).write_text("dummy CA\n")
        return None, ca

    monkeypatch.setattr(branch_cage, "_mint_tls", fake_mint)
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: REGION)
    monkeypatch.setattr(wave, "_scoped", lambda argv, cfg: list(argv))
    monkeypatch.setattr(wave, "settings", lambda: {})

    envs: list[dict] = []

    def fake_run(args, *, env=None, pass_fds=(), **_):
        envs.append(dict(env or {}))
        text = ""
        if any("delfin.agent.cli" in str(a) for a in args):
            text = json.dumps({"type": "result", "text": "done",
                               "stop_reason": "end_turn",
                               "input_tokens": 1, "output_tokens": 2}) + "\n"
        else:
            text = os.path.realpath(code) + "/delfin/__init__.py\n"
        os.write(pass_fds[0], b"started\n")
        return subprocess.CompletedProcess(args, 0, text, "")

    monkeypatch.setattr(contained_run, "run", fake_run)
    row = realrun._one({"name": "probe", "prompt": "say hi", "turns": 1},
                       "branch", code, "kit", "some-model", "fake-key",
                       out, run_name="")
    assert not row.get("error"), row
    assert envs, "the cage launch was never reached"
    for env in envs:
        missing = [name for name in mcp_credentials._TRUST_VARS
                   if name not in env]
        assert not missing, f"a real-run cage missed {missing} in its trust env"
        assert len({env[name] for name in mcp_credentials._TRUST_VARS}) == 1
    _check_mcp_holder_sets_every_trust_variable(tmp_path, monkeypatch)
