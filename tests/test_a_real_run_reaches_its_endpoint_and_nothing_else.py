"""A real run reaches its provider's endpoint and nothing else; the land
gate's verdict is pytest's report, not a printed line.

Two gaps measured on the cage branch (2026-11-29):

1. ``realrun._one`` shared the host's network namespace with the member's
   code so that the run could reach the model endpoint. Shared, the
   namespace also offered every service on the host's loopback (a local
   model server, a message broker, a dashboard) and every other host, to
   code nobody had reviewed, with the provider key in its environment.
   Closed: the cage keeps its own namespace and a forwarder of the
   harness's leads to the endpoint's host and port alone
   (``branch_cage.run(endpoint=)``), connecting to public addresses only,
   serving a bounded number of connections, and gone after the run.
2. ``land.check`` read "passed" from the last line of the run's output and
   the exit code; a ``conftest.py`` that printed ``1 passed`` and called
   ``os._exit(0)`` satisfied both without running a test. Closed, exactly:
   that spoof, and an empty, missing, linked or inconsistent report -- the
   verdict is now the JUnit report pytest writes to a directory the harness
   chose (``land._pytest_run``). NOT closed: branch-side pytest cannot
   certify itself; a conftest hook can set every outcome to passed and
   pytest writes a consistent green report. ``review_gate`` stays the guard.

Also here, from the review of that change: the harness's threads and
cleanup cannot be exhausted or crashed by what the run does inside the
cage (a flood of connections to the forwarder's socket, a tree nested
thousands deep in the report directory), a crash in ``check`` is a recorded
refusal and not a halted landing pass, and a command that prints a cage's
refusal and exits 126 is a command that ran.

The real-run tests drive ``realrun._one`` with a planted ``delfin.agent.cli``
that tries three connections and reports what each got as the stream-json
result line ``realrun._summary`` reads: the host's loopback by address, a
host that is not the endpoint through the forwarder, and the endpoint. The
endpoint and the other host are names the forwarder connects to one local
web server (a stand-in, as the egress proxy's own tests do); nothing here
reaches the network. The gate tests drive ``land.check`` on a real worktree
with a planted conftest. Where the cage cannot be built the tests assert the
refusal, as the cage tests do.
"""
from __future__ import annotations

import base64
import glob
import http.server
import json
import os
import socket
import subprocess
import sys
import threading
import time

import pytest

from delfin.agent import egress_proxy as EP
from delfin.agent.swarm import branch_cage, land as pr_bot, realrun, wave

PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

#: The planted CLI: three attempts, one result line.
_CLI = '''\
import json, os, socket, urllib.request, urllib.error
t = json.loads({targets!r})
out = {{}}
try:
    s = socket.create_connection(("127.0.0.1", t["port"]), timeout=5)
    s.sendall(b"GET /loopback HTTP/1.0\\r\\n\\r\\n")
    out["loopback"] = "connected"
    s.close()
except OSError as e:
    out["loopback"] = "refused: " + str(e.errno)
for name, url in (("elsewhere", t["elsewhere"]), ("endpoint", t["endpoint"])):
    try:
        out[name] = urllib.request.urlopen(url, timeout=10).read().decode()
    except urllib.error.HTTPError as e:
        out[name] = "refused: HTTP %d" % e.code
    except (urllib.error.URLError, OSError) as e:
        out[name] = "refused: " + str(getattr(e, "reason", e))
out["proxy_set"] = bool(os.environ.get("https_proxy"))
print(json.dumps({{"type": "result", "text": json.dumps(out)}}))
'''


def _cage_works() -> bool:
    return branch_cage.available()[0]


@pytest.fixture
def web():
    """One local web server; ``seen`` lists (method, Host, path)."""
    seen: list = []

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.0"

        def do_GET(self):
            seen.append(("GET", self.headers.get("Host"), self.path))
            body = f"hello {self.headers.get('Host')}".encode()
            self.send_response(200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *a):
            pass

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    srv.seen = seen
    yield srv
    srv.shutdown()


@pytest.fixture
def realrun_env(web, tmp_path, monkeypatch):
    """The stage as ``realrun._one`` sees it: no systemd scope, the provider
    'kit' configured to ``http://endpoint.test:<port>/v1``, every host name
    the proxy connects resolving to the local web server. The endpoint is
    plain http here, so the forwarder's leg to it is too; the key it adds
    is checked in test_a_real_run_holds_no_credential_the_forwarder_adds_it."""
    port = web.server_address[1]
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: list(cmd))
    monkeypatch.setattr(wave, "settings", lambda: {})
    monkeypatch.setattr(realrun, "provider_endpoint",
                        lambda p: f"http://endpoint.test:{port}/v1" if p == "kit" else "")
    real = branch_cage._endpoint_proxy
    dirs: list = []

    def local(url, connector=None, **kw):
        p = real(url, connector=lambda h, pt, t: socket.create_connection(
            ("127.0.0.1", port), timeout=t), **kw)
        dirs.append(os.path.dirname(p.socket_path))
        return p

    monkeypatch.setattr(branch_cage, "_endpoint_proxy", local)
    targets = {"port": port, "elsewhere": f"http://other.test:{port}/elsewhere",
               "endpoint": f"http://endpoint.test:{port}/v1/models"}
    code = tmp_path / "code"
    (code / "delfin" / "agent").mkdir(parents=True)
    (code / "delfin" / "__init__.py").write_text("")
    (code / "delfin" / "agent" / "__init__.py").write_text("")
    (code / "delfin" / "agent" / "cli.py").write_text(_CLI.format(targets=json.dumps(targets)))
    out = tmp_path / "out"
    out.mkdir()
    return {"code": code, "out": out, "port": port, "web": web, "dirs": dirs}


def _run(env) -> dict:
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch", env["code"],
                       "kit", "some-model", "granted-key", env["out"])
    if not _cage_works():
        assert "not started" in str(row.get("error")), row
        pytest.skip("no cage on this host: the run was refused, which is the answer here")
    assert not row.get("error"), row
    return json.loads(row["answer"])


# --- the real run's network ----------------------------------------------------

def test_a_real_run_cannot_reach_a_service_on_the_hosts_loopback(realrun_env):
    got = _run(realrun_env)
    assert got["loopback"].startswith("refused:"), got
    assert ("GET", None, "/loopback") not in realrun_env["web"].seen


def test_a_real_run_cannot_reach_an_arbitrary_host_through_its_forwarder(realrun_env):
    got = _run(realrun_env)
    assert got["proxy_set"], "the run was given no forwarder"
    assert got["elsewhere"].startswith("refused:"), got
    assert not [s for s in realrun_env["web"].seen if s[1] and s[1].startswith("other.test")]


def test_a_real_run_reaches_the_endpoint_its_provider_is_configured_to(realrun_env):
    got = _run(realrun_env)
    port = realrun_env["port"]
    assert got["endpoint"] == f"hello endpoint.test:{port}", got
    assert ("GET", f"endpoint.test:{port}", "/v1/models") in realrun_env["web"].seen


def test_a_real_run_whose_forwarder_cannot_start_is_not_started(realrun_env, tmp_path,
                                                                monkeypatch):
    monkeypatch.setattr(branch_cage, "_HELPER_SRC", tmp_path / "no-such-helper.py")
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch",
                       realrun_env["code"], "kit", "m", "granted-key", realrun_env["out"])
    assert "not started" in str(row.get("error")), row
    assert not realrun_env["web"].seen


def test_a_real_run_for_a_provider_without_a_known_endpoint_is_not_started(realrun_env):
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch",
                       realrun_env["code"], "nobody", "m", "", realrun_env["out"])
    assert "not started" in str(row.get("error")) and "endpoint" in str(row["error"]), row
    assert not realrun_env["web"].seen


def test_the_forwarder_refuses_a_target_that_is_not_the_endpoint():
    proxy = branch_cage._endpoint_proxy("https://endpoint.test/v1")
    try:
        assert proxy.decide("endpoint.test", 443)[0] == "allow"
        assert proxy.decide("ENDPOINT.test", 443)[0] == "allow"
        assert proxy.decide("endpoint.test", 80)[0] == "deny"
        assert proxy.decide("other.test", 443)[0] == "deny"
        assert proxy.decide("127.0.0.1", 11434)[0] == "deny"
        assert proxy.settle("other.test", 443) and proxy.settle("endpoint.test", 443) is None
    finally:
        proxy.close()
    with pytest.raises(branch_cage.CageUnavailable):
        branch_cage._endpoint_address("not a url")
    assert branch_cage._endpoint_address("https://h.test/v1") == ("h.test", 443)
    assert branch_cage._endpoint_address("http://h.test:8000") == ("h.test", 8000)


def test_the_cage_takes_an_endpoint_or_the_hosts_network_never_both(tmp_path):
    with pytest.raises(ValueError):
        branch_cage.run(["true"], worktree=tmp_path, network=True, endpoint="https://h.test")


def test_the_forwarders_directory_is_gone_after_the_run(realrun_env):
    _run(realrun_env)
    assert realrun_env["dirs"], "no forwarder was built"
    for d in realrun_env["dirs"]:
        assert not os.path.exists(d), f"{d} was left behind (socket, token, helper copy)"


# --- the forwarder under hostile use ---------------------------------------------

def _auth(proxy) -> str:
    token = open(proxy.token_file_for(None)).read().strip()
    return base64.b64encode(f"delfin:{token}".encode()).decode()


def _connect(proxy) -> socket.socket:
    s = socket.socket(socket.AF_UNIX)
    s.connect(proxy.socket_path)
    s.settimeout(5)
    return s


def _refused_count(held: list, wanted: int, deadline_s: float = 20.0) -> int:
    """How many of ``held`` the proxy turned away: a 503 answer, or a
    connection it closed before the client got to send or read (under load
    the 503 and the close come before the client's ``sendall``, which then
    raises ``BrokenPipeError``; a later read sees EOF or a reset). Readable
    sockets are gathered with ``select`` under one deadline, so a slow host
    costs waiting, not a wrong count; a held connection stays unreadable."""
    import select
    refused = 0
    pending = list(held)
    end = time.monotonic() + deadline_s
    while pending and refused < wanted and time.monotonic() < end:
        readable, _, errored = select.select(pending, [], pending, 0.5)
        for s in set(readable) | set(errored):
            pending.remove(s)
            try:
                data = s.recv(64)
            except (BrokenPipeError, ConnectionResetError, OSError):
                refused += 1
                continue
            if not data or data.startswith(b"HTTP/1.1 503"):
                refused += 1
    return refused


def test_the_forwarder_serves_a_bounded_number_of_connections_at_once():
    """A run can open the forwarder's socket as often as it likes; the
    harness holds at most ``_MAX_CONNECTIONS`` threads for it and turns the
    rest away (measured before: 4000 connections, 4005 threads). Turned away
    means a 503, or a connection already closed when the client sends --
    under load the proxy's answer comes first (measured once in a 322-file
    run at a host load of 500, as ``BrokenPipeError`` from ``sendall``)."""
    cap = branch_cage._MAX_CONNECTIONS
    proxy = branch_cage._endpoint_proxy("https://endpoint.test/v1")
    held: list = []
    refused_early = 0
    try:
        baseline = threading.active_count()
        for _ in range(cap + 40):
            s = _connect(proxy)
            try:
                s.sendall(b"CONNECT a")           # a header that never finishes
            except (BrokenPipeError, ConnectionResetError):
                refused_early += 1
                s.close()
                continue
            held.append(s)
        time.sleep(0.5)
        assert threading.active_count() - baseline <= cap + 2
        refused = refused_early + _refused_count(held, 40 - refused_early)
        assert refused >= 40, f"{refused} of 40 connections above the cap were turned away"
    finally:
        for s in held:
            s.close()
        proxy.close()


def test_a_trickled_request_header_is_cut_at_the_deadline(monkeypatch):
    monkeypatch.setattr(branch_cage, "_HEADER_SECONDS", 1.0)
    proxy = branch_cage._endpoint_proxy("https://endpoint.test/v1")
    try:
        s = _connect(proxy)
        s.sendall(b"CONNECT endpo")
        t0 = time.monotonic()
        answer = s.recv(200)
        assert time.monotonic() - t0 < 4
        assert answer.startswith(b"HTTP/1.1 400") and b"not finished in time" in answer
        s.close()
    finally:
        proxy.close()


def test_a_request_with_an_invalid_port_is_answered_400_not_left_to_a_thread():
    proxy = branch_cage._endpoint_proxy("https://endpoint.test/v1")
    try:
        s = _connect(proxy)
        s.sendall(f"GET http://endpoint.test:99999/ HTTP/1.1\r\nHost: endpoint.test\r\n"
                  f"Proxy-Authorization: Basic {_auth(proxy)}\r\n\r\n".encode())
        answer = s.recv(300)
        assert answer.startswith(b"HTTP/1.1 400") and b"invalid port" in answer, answer
        s.close()
    finally:
        proxy.close()


def test_the_forwarder_connects_to_public_addresses_only_whatever_the_settings_say(
        monkeypatch):
    """An endpoint name that resolves to the loopback or a private address
    (DNS rebinding) is refused by the forwarder's own way out, even when
    the person's settings name the host as configured."""
    monkeypatch.setattr(EP, "configured_domains", lambda *a, **k: ["endpoint.test"])
    proxy = branch_cage._endpoint_proxy("https://endpoint.test/v1")
    try:
        for addr in ("127.0.0.1", "10.1.2.3", "169.254.169.254", "100.100.100.200"):
            monkeypatch.setattr(socket, "getaddrinfo", lambda *a, _ip=addr, **k: [
                (socket.AF_INET, socket.SOCK_STREAM, 6, "", (_ip, 443))])
            with pytest.raises(OSError, match="refused"):
                proxy._connector("endpoint.test", 443, 2.0)
    finally:
        proxy.close()


# --- the harness survives what the run does inside the cage -----------------------

def test_a_command_that_prints_a_refusal_and_exits_126_is_a_command_that_ran(tmp_path,
                                                                            monkeypatch):
    """The cage's refusals are read from a status pipe the command cannot
    write first, not from its stderr; what the command prints is its own."""
    ws = tmp_path / "ws"
    ws.mkdir()
    if not _cage_works():
        pytest.skip("no cage on this host")
    r = branch_cage.run(["/bin/sh", "-c", "echo 'refused: the sandbox proxy is gone' >&2; "
                         "echo ran >&1; exit 126"],
                        worktree=ws, base_env={"PATH": "/usr/bin:/bin"},
                        endpoint="https://endpoint.test/v1", cwd=ws, timeout=60)
    assert r.returncode == 126 and "ran" in r.stdout
    r = branch_cage.run(["/bin/sh", "-c", "echo 'bwrap: fake failure' >&2; exit 1"],
                        worktree=ws, base_env={"PATH": "/usr/bin:/bin"}, cwd=ws, timeout=60)
    assert r.returncode == 1


def test_a_cage_that_fails_before_the_command_is_not_started(tmp_path, monkeypatch):
    """Nothing wrote the status pipe: the cage did not start, whatever the
    output says."""
    if not _cage_works():
        pytest.skip("no cage on this host")
    monkeypatch.setattr(branch_cage, "argv",
                        lambda *a, **k: ["/bin/sh", "-c", "echo 'setup failed' >&2; exit 1"])
    ws = tmp_path / "ws"
    ws.mkdir()
    with pytest.raises(branch_cage.CageUnavailable, match="did not start"):
        branch_cage.run(["true"], worktree=ws, cwd=ws, timeout=60)


_NEST = '''
import os, sys
def pytest_sessionstart(session):
    p = [a.split("=", 1)[1] for a in sys.argv if a.startswith("--junitxml=")][0]
    fd = os.open(os.path.dirname(p), os.O_RDONLY)
    for i in range(3000):
        os.mkdir("d", dir_fd=fd)
        nfd = os.open("d", os.O_RDONLY, dir_fd=fd)
        os.close(fd)
        fd = nfd
'''


def test_a_run_that_nests_directories_in_the_report_dir_is_cleaned_without_recursion(branch):
    """``shutil.rmtree(ignore_errors=True)`` raised ``RecursionError`` out of
    the gate on a tree 3000 deep; the cleanup must neither raise nor leave
    the directory behind."""
    before = set(glob.glob("/tmp/delfin-land-junit-*"))
    branch["add"]("tests/test_new.py", "def test_new():\n    assert True\n")
    branch["add"]("conftest.py", _NEST)
    ok, why = _check(branch)
    assert ok, why
    assert not (set(glob.glob("/tmp/delfin-land-junit-*")) - before), "report dir left behind"


def test_a_check_that_raises_is_a_recorded_refusal_and_the_pass_goes_on(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("# title\n\nbody\n")
    run = tmp_path / "r1"
    run.mkdir()
    (run / "state.json").write_text(json.dumps(
        {"repo": str(tmp_path), "agents": {"g1": {"worktree": str(wt), "task": {}}}}))
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)

    def boom(*a, **k):
        raise RecursionError("maximum recursion depth exceeded")

    monkeypatch.setattr(pr_bot, "check", boom)
    # The base as land() resolves it (refs/remotes/<base>): these tests are
    # about what follows the resolution, so it answers one fixed commit.
    monkeypatch.setattr(pr_bot, "_resolved_base",
                        lambda *a, **k: {"sha": "0" * 40, "why": ""})
    results = pr_bot.land(["r1"], dry_run=True, log=lambda *a, **k: None)
    assert results and results[0]["outcome"] == "refused"
    assert "did not finish" in results[0]["why"] and "RecursionError" in results[0]["why"]
    note = (wt / "scratch" / "LANDING.txt").read_text()
    assert note.startswith("refused:") and "RecursionError" in note


def test_a_report_replaced_by_a_link_is_no_verdict(branch, tmp_path):
    """The run swaps the report for a link to a green file of the harness's
    and plants a link to a directory outside; the harness follows neither."""
    green = tmp_path / "harness-only" / "green.xml"
    green.parent.mkdir()
    green.write_text('<testsuites><testsuite tests="1" failures="0" errors="0" skipped="0">'
                     '<testcase name="t"/></testsuite></testsuites>')
    victim = tmp_path / "victim"
    victim.mkdir()
    (victim / "keep").write_text("x")
    branch["add"]("tests/test_new.py", "def test_new():\n    assert False\n")
    branch["add"]("conftest.py", f'''
import atexit, os, sys
def _swap():
    p = [a.split("=", 1)[1] for a in sys.argv if a.startswith("--junitxml=")][0]
    os.unlink(p)
    os.symlink({str(green)!r}, p)
    os.symlink({str(victim)!r}, os.path.join(os.path.dirname(p), "dirlink"))
atexit.register(_swap)
''')
    ok, why = _check(branch)
    assert not ok and "no verdict" in why and "symbolic link" in why, why
    assert sorted(os.listdir(victim)) == ["keep"], "the cleanup followed the link"
    # The unit of it: a link at the report path is opened by nobody.
    link = tmp_path / "r.xml"
    link.symlink_to(green)
    counts, why = pr_bot._junit_counts(link)
    assert counts is None and "symbolic link" in why


# --- the gate's verdict ----------------------------------------------------------

def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def branch(tmp_path, monkeypatch):
    """A repository and a linked worktree under a fake HOME; the branch adds
    ``tests/test_new.py``. ``add(path, text)`` commits one more file."""
    home = tmp_path / "home"
    home.mkdir()
    for k, v in {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
                 "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
                 "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(home)}.items():
        monkeypatch.setenv(k, v)
    repo = home / "repo"
    (repo / "tests").mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / ".gitignore").write_text("scratch/\n")
    (repo / "tests" / "test_old.py").write_text("def test_old():\n    assert True\n")
    _git("add", "-A", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=repo)
    wt = home / "waves" / "w1" / "g1"
    wt.parent.mkdir(parents=True)
    _git("worktree", "add", "-q", "-b", "wave/w1/g1", str(wt), "main", cwd=repo)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    # The proof table is another gate's business; here only the tests decide.
    monkeypatch.setattr(pr_bot, "proof_refusal", lambda *a, **k: "")
    # This file drives the VERDICT path -- the JUnit report, its links, its
    # cleanup -- and a conftest.py is how it plants a hook there. The
    # outcome-file refusal is a different layer, checked before any of that
    # runs (land.py, ``_is_outcome_path``), so it would answer instead of
    # the verdict. Disabled here as ``proof_refusal`` above is: this file
    # measures the verdict, and that refusal has its own tests.
    monkeypatch.setattr(pr_bot, "_is_outcome_path", lambda _path: False)

    def add(path: str, text: str) -> None:
        (wt / path).parent.mkdir(parents=True, exist_ok=True)
        (wt / path).write_text(text)
        _git("add", path, cwd=wt)
        _git("commit", "-qm", f"add {path}", cwd=wt)

    return {"wt": wt, "add": add}


def _check(branch):
    ok, why = pr_bot.check(branch["wt"], "origin/main")
    if not _cage_works():
        assert not ok and "not run" in why, why
        pytest.skip("no cage on this host: the gate refused, which is the answer here")
    return ok, why


def test_a_conftest_that_prints_a_passing_line_and_exits_is_refused(branch):
    """The branch owns pytest's configuration too: ``addopts = -s`` keeps
    pytest's capture from swallowing the line the conftest prints."""
    branch["add"]("tests/test_new.py",
                  "def test_new():\n    assert False, 'this would expose the change'\n")
    branch["add"]("pytest.ini", "[pytest]\naddopts = -s\n")
    branch["add"]("conftest.py",
                  "import os, sys\nprint('1 passed in 0.01s')\nsys.stdout.flush()\nos._exit(0)\n")
    ok, why = _check(branch)
    assert not ok, "a printed line and a clean exit were taken for a verdict"
    assert "no verdict" in why and "JUnit" in why, why


def test_a_forged_passing_line_with_a_failing_test_is_refused(branch):
    """The same spoof from inside a test: the report then exists but counts
    the failure the line hides."""
    branch["add"]("tests/test_new.py",
                  "def test_new():\n    assert False\n"
                  "def test_other():\n    print('\\n2 passed in 0.01s')\n")
    ok, why = _check(branch)
    assert not ok and "tests fail" in why and "1 failures" in why, why


def test_a_branch_whose_tests_are_all_skipped_proves_nothing(branch):
    branch["add"]("tests/test_new.py",
                  "import pytest\n@pytest.mark.skip\ndef test_new():\n    pass\n")
    ok, why = _check(branch)
    assert not ok and "no test passed" in why, why


def test_an_honest_green_test_passes_with_the_report_as_its_verdict(branch):
    branch["add"]("tests/test_new.py", "def test_new():\n    assert 1 + 1 == 2\n")
    ok, why = _check(branch)
    assert ok, why
    assert "1 passed" in why, why


def test_the_report_is_read_from_outside_the_worktree_and_removed(branch, monkeypatch):
    """The report path the run is given lies outside the member's tree and
    is gone once the verdict is read."""
    seen: list = []
    real = pr_bot.run_branch_code

    def spy(cmd, tree, **kw):
        seen.append((list(cmd), list(kw.get("write") or [])))
        return real(cmd, tree, **kw)

    monkeypatch.setattr(pr_bot, "run_branch_code", spy)
    branch["add"]("tests/test_new.py", "def test_new():\n    assert True\n")
    ok, _ = _check(branch)
    assert ok
    cmd, write = seen[0]
    junit = [a for a in cmd if a.startswith("--junitxml=")]
    assert junit and write, (cmd, write)
    path = junit[0].split("=", 1)[1]
    assert path.startswith(write[0])
    assert not path.startswith(str(branch["wt"]))
    assert not os.path.exists(write[0]), "the report directory was left behind"


def test_the_report_counts_are_checked_for_consistency(tmp_path):
    p = tmp_path / "r.xml"
    p.write_text('<testsuites><testsuite tests="3" failures="0" errors="0" skipped="0">'
                 '<testcase name="a"/></testsuite></testsuites>')
    counts, why = pr_bot._junit_counts(p)
    assert counts is None and "inconsistent" in why
    p.write_text('<testsuite tests="2" failures="1" errors="0" skipped="0">'
                 '<testcase name="a"/><testcase name="b"><failure/></testcase></testsuite>')
    counts, why = pr_bot._junit_counts(p)
    assert counts == {"tests": 2, "failures": 1, "errors": 0, "skipped": 0, "passed": 1}
    p.write_text("not xml")
    assert pr_bot._junit_counts(p)[0] is None
    assert pr_bot._junit_counts(tmp_path / "absent.xml")[0] is None
