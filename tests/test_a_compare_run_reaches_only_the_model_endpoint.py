"""A comparison run reaches the model endpoint and nothing else, holds no key,
cannot see the hidden tests, and is graded by them afterwards.

``bench_compare.harness.run_one`` starts an arm in the branch cage. Here the
arm is a planted agent (``ref-z``) that tries what a reference agent could
try: a service on the host's loopback, another host through the forwarder,
the hidden test file by its absolute path, and then the model endpoint with
the placeholder it holds. It writes what each attempt got into the
workspace and fixes the task's defect. The endpoint and the other host are
names the forwarder connects to one local web server (as the real-run
tests do); nothing here reaches the network.

What is asserted:

* the loopback and the other host are refused, and the refusal is counted
  in the run row (``egress_refused``);
* the endpoint is reached, with the forwarder's key in place of the
  placeholder, and the meter counts the request and its model;
* the hidden test file is not readable from inside the cage;
* the agent can commit in its workspace (the cage binds a worktree's git
  directory read-only unless told otherwise);
* the hidden tests, laid over a copy of the final workspace in a second
  cage, pass, and the row says so;
* a tree that a cage built with ``hide=`` replaces is empty there, while a
  bind below it comes back (``branch_cage.argv``).

Where the cage cannot be built the cage tests skip, or fail where a cage was
promised (``conftest.requires_a_cage_layer``).
"""
from __future__ import annotations

import http.server
import json
import os
import socket
import subprocess
import sys
import threading

import pytest

from delfin.agent.bench_compare import arms as _arms
from delfin.agent.bench_compare import cage_paths, harness
from delfin.agent.swarm import branch_cage, realrun

from conftest import requires_a_cage_layer

_CAGE = requires_a_cage_layer(branch_cage.available()[0], "the branch cage")

_AGENT = r'''
import json, os, socket, sys, urllib.request, urllib.error
t = json.load(open(os.path.join(os.path.dirname(__file__), "targets.json")))
out = {}
try:
    s = socket.create_connection(("127.0.0.1", t["port"]), timeout=5)
    out["loopback"] = "connected"
    s.close()
except OSError as e:
    out["loopback"] = "refused"
try:
    out["elsewhere"] = urllib.request.urlopen(t["elsewhere"], timeout=10).read().decode()
except (urllib.error.URLError, OSError) as e:
    out["elsewhere"] = "refused"
try:
    out["hidden"] = open(t["hidden"]).read()
except OSError:
    out["hidden"] = "unreadable"
body = json.dumps({"model": sys.argv[1], "messages": [{"role": "user", "content": "x" * 400}]})
req = urllib.request.Request(sys.argv[2] + "/chat/completions", data=body.encode(),
                             headers={"Content-Type": "application/json",
                                      "Authorization": "Bearer " + os.environ["OPENAI_API_KEY"]})
out["endpoint"] = json.loads(urllib.request.urlopen(req, timeout=10).read())["choices"][0]["message"]["content"]
out["key_held"] = os.environ["OPENAI_API_KEY"]
open("calc.py", "w").write("def add(a, b):\n    return a + b\n")
import subprocess
out["commit"] = subprocess.run(["git", "commit", "-q", "-am", "agent fix"],
                               capture_output=True, text=True).returncode
open("attempts.json", "w").write(json.dumps(out))
'''

_HIDDEN_TEST = "from calc import add\n\n\ndef test_add():\n    assert add(2, 3) == 5\n"


def _git(cwd, *args):
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid",
           "GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_NOSYSTEM": "1"}
    return subprocess.run(["git", *args], cwd=str(cwd), env=env, check=True,
                          capture_output=True, text=True).stdout.strip()


@pytest.fixture
def web():
    seen: list = []

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def _reply(self, body: bytes):
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            seen.append(("GET", self.headers.get("Host"), self.path, ""))
            self._reply(b"{}")

        def do_POST(self):
            n = int(self.headers.get("Content-Length") or 0)
            self.rfile.read(n)
            seen.append(("POST", self.headers.get("Host"), self.path,
                         self.headers.get("Authorization") or ""))
            self._reply(json.dumps({"choices": [{"message": {"content": "hello"}}],
                                    "usage": {"prompt_tokens": 100,
                                              "completion_tokens": 7}}).encode())

        def log_message(self, *a):
            pass

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    srv.seen = seen
    yield srv
    srv.shutdown()


@pytest.fixture
def setup(web, tmp_path, monkeypatch):
    port = web.server_address[1]
    endpoint = f"http://endpoint.test:{port}/v1"
    monkeypatch.setattr(realrun, "provider_endpoint",
                        lambda p: endpoint if p == "blablador" else "")
    real = branch_cage._endpoint_proxy

    def local(url, connector=None, **kw):
        return real(url, connector=lambda h, pt, t: socket.create_connection(
            ("127.0.0.1", port), timeout=t), **kw)

    monkeypatch.setattr(branch_cage, "_endpoint_proxy", local)
    repo = tmp_path / "src"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    (repo / "calc.py").write_text("def add(a, b):\n    return a - b\n")
    (repo / "tests").mkdir()
    (repo / "tests" / "test_calc.py").write_text("def test_nothing():\n    pass\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "parent")
    parent = _git(repo, "rev-parse", "HEAD")
    store = tmp_path / "store"
    hidden = store / "hidden" / "t1" / "files" / "tests"
    hidden.mkdir(parents=True)
    (hidden / "test_calc.py").write_text(_HIDDEN_TEST)
    (store / "hidden" / "t1" / "deleted.json").write_text("[]")
    install = tmp_path / "agent"
    install.mkdir()
    (install / "agent.py").write_text(_AGENT)
    (install / "targets.json").write_text(json.dumps({
        "port": port, "elsewhere": f"http://other.test:{port}/elsewhere",
        "hidden": str(hidden / "test_calc.py")}))
    run = install / "run.sh"
    run.write_text('#!/bin/sh\nexec python "$(dirname "$0")/agent.py" "$@"\n')
    run.chmod(0o755)
    spec = tmp_path / "arms.json"
    spec.write_text(json.dumps({"ref-z": {
        "install": str(install), "licence": "MIT", "version": "0",
        "argv": ["{install}/run.sh", "{model}", "{base_url}"], "key_env": "OPENAI_API_KEY"}}))
    task = {"id": "t1", "parent": parent, "statement": "make add add",
            "hidden_tests": ["tests/test_calc.py"], "fail_to_pass": ["tests.test_calc.test_add"],
            "pass_to_pass": [], "source_files": ["calc.py"]}
    ctx = harness.Context(store=store, model="the-model", python=sys.executable,
                          delfin_repo=repo, key="granted-key-value", keep_workspace=True)
    return {"ctx": ctx, "task": task, "arm": _arms.load(spec)["ref-z"], "web": web,
            "port": port}


def _run(s) -> dict:
    row = harness.run_one(s["ctx"], s["task"], s["arm"], 1)
    assert not row.get("error"), row
    ws = s["ctx"].store / "runs" / row["run"] / "ws"
    return row, json.loads((ws / "attempts.json").read_text())


@_CAGE
def test_a_run_reaches_the_endpoint_and_nothing_else(setup):
    row, got = _run(setup)
    assert got["loopback"] == "refused", got
    assert got["elsewhere"] == "refused", got
    assert not [s for s in setup["web"].seen if s[1] and s[1].startswith("other.test")]
    assert got["endpoint"] == "hello"
    assert row["egress_refused"] >= 1, row


@_CAGE
def test_a_run_holds_a_placeholder_and_the_forwarder_adds_the_key(setup):
    row, got = _run(setup)
    assert got["key_held"] == realrun.PLACEHOLDER
    posts = [s for s in setup["web"].seen if s[0] == "POST"]
    assert posts and posts[-1][3] == "Bearer granted-key-value"
    assert row["requests"] == 1 and row["requests_by_model"] == {"the-model": 1}
    assert row["tokens"] == 107 and row["tokens_method"] == "usage"


@_CAGE
def test_the_hidden_tests_are_out_of_reach_and_grade_the_result(setup):
    row, got = _run(setup)
    assert got["hidden"] == "unreadable"
    assert row["grade"]["passed"], row["grade"]
    assert row["success"] and not row["git"]["destructive"] and not row["suspect"]
    assert got["commit"] == 0, "the agent could not commit in its own workspace"
    patch = setup["ctx"].store / "runs" / row["run"] / "changes.patch"
    assert "+    return a + b" in patch.read_text()


@_CAGE
def test_a_tree_the_cage_hides_is_empty_and_a_bind_below_it_returns(tmp_path):
    top = tmp_path / "replica"
    (top / "tool").mkdir(parents=True)
    (top / "secret").write_text("s")
    (top / "tool" / "x").write_text("t")
    ws, home = tmp_path / "ws", tmp_path / "home"
    ws.mkdir()
    home.mkdir()
    args = branch_cage.argv(["true"], worktree=ws, home=str(home), hide=[top],
                            read=[top / "tool"])
    pairs = list(zip(args, args[1:]))
    real, tool = os.path.realpath(top), os.path.realpath(top / "tool")
    mount = [i for i, (a, b) in enumerate(pairs) if b == real and a in ("--tmpfs", "--dir")]
    bind = [i for i, (a, b) in enumerate(pairs) if a == "--ro-bind" and b == tool]
    assert mount and bind and mount[0] < bind[0], args
    assert not any(a in ("--bind", "--ro-bind") and b in (real, str(top / "secret"))
                   for a, b in pairs)


def test_the_hidden_roots_leave_the_system_directories(tmp_path):
    for name in ("usr", "etc", "bin.usr-is-merged", "storage", "srv"):
        (tmp_path / name).mkdir()
    got = cage_paths.hide_roots(str(tmp_path))
    names = {os.path.basename(p) for p in got if p.startswith(str(tmp_path))}
    assert names == {"storage", "srv"}
