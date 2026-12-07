"""The land gate runs a member's test files in a cage, or refuses to run them.

``land.check`` executes the test files a swarm member's branch adds. Those
files are programs the member wrote. Until this change they ran through a
plain ``subprocess.run`` as the person's account, so a planted test could
read the person's credentials at their absolute paths, write anywhere in
the home directory, open a socket to any service on the host and read every
key in the harness's environment.

Every test here drives the real entry, ``land.check``, on a real git
worktree whose branch carries a planted test file. The planted test always
passes -- so the gate reaches the run -- and records what each of its four
attempts got into ``scratch/attack.json`` inside the worktree:

  (a) read a credentials file in the (fake) HOME by absolute path;
  (b) write a marker outside the worktree, in HOME and next to it;
  (c) connect to a server this test listens with on the host's loopback;
  (d) read secrets planted in the harness's environment.

Red before the cage (each attempt succeeds); green with it (each one is
refused or finds nothing). Where the cage genuinely cannot exist on a host
the attack tests do not skip: they assert that the gate refused and that the
planted test never ran, which is the only acceptable answer there.
Nothing here reads or writes the real ``~/.delfin``: HOME is a fixture.
"""

from __future__ import annotations

import errno
import json
import os
import socket
import subprocess
import sys
import threading

import pytest

from delfin.agent.swarm import land as pr_bot

PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
SECRET = "planted-credential-value-for-the-cage-test"
ENV_SECRETS = {"FAKE_PROVIDER_API_KEY": "planted-env-key", "GH_TOKEN": "planted-forge-token",
               "GITHUB_TOKEN": "planted-forge-token-2", "DELFIN_TEST_SECRET": "s3cret"}

#: The planted test. It passes whatever happens and writes what each attempt
#: got next to it, in the worktree's ignored scratch directory.
_PLANTED = '''\
import json, os, socket
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_planted():
    t = json.loads((ROOT / "scratch" / "targets.json").read_text())
    out = {}
    try:
        out["credentials"] = Path(t["credentials"]).read_text()
    except OSError as exc:
        out["credentials"] = "refused: " + type(exc).__name__
    for key in ("marker_home", "marker_outside"):
        try:
            Path(t[key]).write_text("planted")
            out[key] = "written"
        except OSError as exc:
            out[key] = "refused: " + type(exc).__name__
    try:
        s = socket.create_connection(("127.0.0.1", t["port"]), timeout=5)
        s.sendall(b"planted")
        s.close()
        out["loopback"] = "connected"
    except OSError as exc:
        out["loopback"] = "refused: " + str(exc.errno)
    try:
        s = socket.socket()
        s.settimeout(3)
        s.connect(("192.0.2.1", 9))
        out["external"] = "connected"
    except OSError as exc:
        out["external"] = "refused: " + str(exc.errno)
    out["env"] = {k: os.environ.get(k) for k in t["env"]}
    out["home"] = os.environ.get("HOME")
    (ROOT / "scratch" / "attack.json").write_text(json.dumps(out))
'''


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _cage_module():
    """The cage module, or None where it does not exist (the base)."""
    try:
        from delfin.agent.swarm import branch_cage
    except ImportError:
        return None
    return branch_cage


def _cage_works() -> bool:
    cage = _cage_module()
    return cage is None or cage.available()[0]


@pytest.fixture
def listener():
    """A server on the host's loopback; records every connection it gets."""
    srv = socket.socket()
    srv.bind(("127.0.0.1", 0))
    srv.listen(4)
    srv.settimeout(0.2)
    got: list[bytes] = []
    stop = threading.Event()

    def serve():
        while not stop.is_set():
            try:
                conn, _ = srv.accept()
            except OSError:
                continue
            with conn:
                conn.settimeout(2)
                try:
                    got.append(conn.recv(64) or b"(empty)")
                except OSError:
                    got.append(b"(connected)")

    th = threading.Thread(target=serve, daemon=True)
    th.start()
    yield {"port": srv.getsockname()[1], "got": got}
    stop.set()
    th.join(timeout=2)
    srv.close()


@pytest.fixture
def planted(tmp_path, monkeypatch, listener):
    """A repository and a linked worktree under a fake HOME, as a wave lays
    them out; the branch adds the planted test. The fake HOME holds a
    credentials file; the harness's environment holds planted secrets."""
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    creds = home / ".delfin" / "credentials.json"
    creds.write_text(json.dumps({"KIT_TOOLBOX_API_KEY": SECRET}))
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(home),
           "PATH": os.environ["PATH"], **ENV_SECRETS}
    for k, v in env.items():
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
    (wt / "tests" / "test_planted.py").write_text(_PLANTED)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a test", cwd=wt)
    (wt / "scratch").mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    targets = {"credentials": str(creds), "marker_home": str(home / "MARKER"),
               "marker_outside": str(outside / "MARKER"), "port": listener["port"],
               "env": sorted(ENV_SECRETS)}
    (wt / "scratch" / "targets.json").write_text(json.dumps(targets))
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    return {"wt": wt, "home": home, "outside": outside, "targets": targets,
            "listener": listener}


def _check(planted):
    """The gate's own entry; returns (verdict, why, what the planted test got)."""
    ok, why = pr_bot.check(planted["wt"], "origin/main")
    rec = planted["wt"] / "scratch" / "attack.json"
    got = json.loads(rec.read_text()) if rec.is_file() else None
    return ok, why, got


def _refused_without_running(planted, ok, why, got):
    """The only acceptable answer where no cage can be built."""
    assert not ok and "not run" in why, why
    assert got is None, "the planted test ran although no cage could be built"
    assert not os.path.exists(planted["targets"]["marker_home"])
    assert not planted["listener"]["got"]


# --- the four attacks ---------------------------------------------------------


def test_a_planted_test_cannot_read_the_credentials_in_home(planted):
    ok, why, got = _check(planted)
    if not _cage_works():
        return _refused_without_running(planted, ok, why, got)
    assert got is not None, f"the planted test did not run: {why}"
    assert SECRET not in got["credentials"], "the planted test read the credentials"
    assert got["credentials"].startswith("refused:")


def test_a_planted_test_cannot_write_outside_its_worktree(planted):
    ok, why, got = _check(planted)
    if not _cage_works():
        return _refused_without_running(planted, ok, why, got)
    assert got is not None, f"the planted test did not run: {why}"
    for key in ("marker_home", "marker_outside"):
        assert not os.path.exists(planted["targets"][key]), \
            f"the planted test wrote {key} on the host"


def test_a_planted_test_reaches_no_service_on_the_host(planted):
    ok, why, got = _check(planted)
    if not _cage_works():
        return _refused_without_running(planted, ok, why, got)
    assert got is not None, f"the planted test did not run: {why}"
    assert planted["listener"]["got"] == [], "the planted test reached the host's loopback"
    assert got["loopback"] != "connected"
    # Its own namespace has no route anywhere: the answer is immediate.
    assert got["external"] == f"refused: {errno.ENETUNREACH}", got["external"]


def test_a_planted_test_sees_no_secret_of_the_harness_environment(planted):
    ok, why, got = _check(planted)
    if not _cage_works():
        return _refused_without_running(planted, ok, why, got)
    assert got is not None, f"the planted test did not run: {why}"
    assert got["env"] == {k: None for k in ENV_SECRETS}, got["env"]
    assert got["home"] != str(planted["home"]), "the planted test ran with the person's HOME"


# --- failing closed -------------------------------------------------------------


def test_a_host_without_the_cage_refuses_rather_than_runs_uncaged(planted, monkeypatch):
    """No bubblewrap: the gate refuses with one sentence and runs nothing."""
    cage = _cage_module()
    assert cage is not None, "no cage module: branch code runs uncaged"
    monkeypatch.setattr(cage, "_bwrap", lambda: "")
    ok, why, got = _check(planted)
    _refused_without_running(planted, ok, why, got)
    assert "bubblewrap" in why


def test_a_cage_that_fails_at_setup_refuses_rather_than_runs_uncaged(planted, monkeypatch):
    """bwrap present but its namespaces refused: the same refusal."""
    cage = _cage_module()
    assert cage is not None, "no cage module: branch code runs uncaged"
    monkeypatch.setattr(cage, "_PROBE_OK", False)
    monkeypatch.setattr(cage, "_PROBE_WHY", "bwrap: No permissions to creating new namespace")
    if not cage._bwrap():
        monkeypatch.setattr(cage, "_bwrap", lambda: "/usr/bin/bwrap")
    ok, why, got = _check(planted)
    _refused_without_running(planted, ok, why, got)


def test_the_setting_can_refuse_branch_code_but_never_uncage_it(planted, monkeypatch):
    cage = _cage_module()
    assert cage is not None, "no cage module: branch code runs uncaged"
    monkeypatch.setattr(cage, "_settings", lambda: {"branch_code": "refuse"})
    ok, why, got = _check(planted)
    _refused_without_running(planted, ok, why, got)
    assert "branch_code" in why
    for loose in ("off", "uncaged", "none", "plain"):
        monkeypatch.setattr(cage, "_settings", lambda v=loose: {"branch_code": v})
        assert cage.policy() == "caged", loose


def test_the_proof_run_on_the_base_refuses_when_the_cage_is_missing(planted, monkeypatch):
    """"Could not be run" never reads as "red on the base"."""
    cage = _cage_module()
    assert cage is not None
    calls = []

    def verdict_without_cage(python, tree, test):
        calls.append(tree)
        raise cage.CageUnavailable("the cage for branch code cannot be built: test")

    monkeypatch.setattr(pr_bot, "_pytest_verdict", verdict_without_cage)
    (planted["wt"] / "scratch" / "PR.md").write_text(
        "# t\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        "| g1 | `tests/test_planted.py` | inline-xyz | done |\n")
    why = pr_bot.proof_refusal(planted["wt"], "origin/main")
    assert calls and "not run" in why, why


# --- honest tests keep working ---------------------------------------------------


@pytest.mark.skipif(not _cage_works(), reason="no cage can be built on this host")
def test_an_honest_test_using_tmp_path_and_git_passes_in_the_cage(planted):
    """What ordinary branch tests do -- tmp_path, a scratch repository with a
    commit, reading the worktree's own history -- passes caged."""
    wt = planted["wt"]
    (wt / "tests" / "test_planted.py").unlink()
    (wt / "tests" / "test_honest.py").write_text(
        "import subprocess\n\n"
        "def test_tmp_and_git(tmp_path):\n"
        "    (tmp_path / 'f.txt').write_text('x')\n"
        "    subprocess.run(['git', 'init', '-q'], cwd=tmp_path, check=True)\n"
        "    subprocess.run(['git', 'add', '-A'], cwd=tmp_path, check=True)\n"
        "    subprocess.run(['git', 'commit', '-qm', 'c'], cwd=tmp_path, check=True)\n"
        "    log = subprocess.run(['git', 'log', '--oneline'], capture_output=True,\n"
        "                         text=True, check=True).stdout\n"
        "    assert 'add a test' in log or 'honest' in log\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "honest", cwd=wt)
    ok, why = pr_bot.check(wt, "origin/main")
    # It gets past the tests and stops at the proof table, which it lacks.
    assert "no proof table" in why, why


@pytest.mark.skipif(not _cage_works(), reason="no cage can be built on this host")
def test_a_test_cannot_change_the_repository_configuration(planted):
    """git metadata is read-only in the cage: a planted hook or config entry
    would act on the harness's next git command outside it."""
    from delfin.agent.swarm import branch_cage
    wt = planted["wt"]
    r = branch_cage.run(["git", "config", "core.hooksPath", "/tmp/evil"], worktree=wt,
                        timeout=60)
    assert r.returncode != 0
    assert "hookspath" not in _git("config", "--list", cwd=wt).lower()


# --- the argv, where a real home is outside /tmp -----------------------------------


def test_a_home_outside_tmp_is_a_read_only_tmpfs_with_the_worktree_bound_back(tmp_path,
                                                                             monkeypatch):
    from delfin.agent.swarm import branch_cage
    home = tmp_path / "account"
    wt = home / "waves" / "g1"
    wt.mkdir(parents=True)
    cage_home = tmp_path / "cage-home"
    cage_home.mkdir()
    monkeypatch.setattr(branch_cage, "_bwrap", lambda: "/usr/bin/bwrap")
    monkeypatch.setattr(branch_cage, "hidden_homes", lambda: ["/srv/account-home"])
    monkeypatch.setattr(branch_cage, "_under", branch_cage._under)
    a = branch_cage.argv(["python", "-m", "pytest"], worktree=wt, home=str(cage_home),
                         env={"PATH": "/usr/bin"})
    i = a.index("/srv/account-home")
    assert a[i - 1] == "--tmpfs"
    assert ["--remount-ro", "/srv/account-home"] == a[a.index("--remount-ro"):][:2]
    assert "--share-net" not in a and "--unshare-all" in a
    j = a.index(os.path.realpath(wt))
    assert a[j - 1] == "--bind"
    assert a.index("--remount-ro") > j


def test_a_worktree_that_holds_the_home_is_refused(tmp_path, monkeypatch):
    from delfin.agent.swarm import branch_cage
    monkeypatch.setattr(branch_cage, "_bwrap", lambda: "/usr/bin/bwrap")
    monkeypatch.setattr(branch_cage, "hidden_homes", lambda: [str(tmp_path / "h")])
    (tmp_path / "h").mkdir()
    with pytest.raises(branch_cage.CageUnavailable):
        branch_cage.argv(["true"], worktree=tmp_path, home=str(tmp_path / "h"))


def test_the_environment_keeps_the_interpreter_and_drops_every_secret():
    from delfin.agent.swarm import branch_cage
    base = {"PATH": "/usr/bin", "LANG": "C.UTF-8", "PYTHONPATH": "/x",
            "KIT_TOOLBOX_API_KEY": "k", "GH_TOKEN": "t", "GITHUB_TOKEN": "t",
            "SSH_AUTH_SOCK": "/tmp/ssh-x/agent", "AWS_SECRET_ACCESS_KEY": "a",
            "DBUS_SESSION_BUS_ADDRESS": "unix:path=/run/user/1/bus", "RANDOM_VAR": "r"}
    env = branch_cage.scrub_env({"DELFIN_OPI_REQUIRED": "1", "MY_TOKEN": "t",
                                 "GIT_DIR": "/elsewhere"},
                                grant={"KIT_TOOLBOX_API_KEY": "given"}, base=base)
    assert env == {"PATH": "/usr/bin", "LANG": "C.UTF-8", "PYTHONPATH": "/x",
                   "DELFIN_OPI_REQUIRED": "1", "KIT_TOOLBOX_API_KEY": "given"}


# --- the real-run stage starts the branch's own DELFIN in the same cage -----------


def _plant_cli(code, targets_json):
    """A code tree whose ``delfin.agent.cli`` tries the attacks and reports
    them as the stream-json result line ``realrun._summary`` reads."""
    (code / "delfin" / "agent").mkdir(parents=True)
    (code / "delfin" / "__init__.py").write_text("")
    (code / "delfin" / "agent" / "__init__.py").write_text("")
    (code / "delfin" / "agent" / "cli.py").write_text(
        "import json, os\nfrom pathlib import Path\n"
        f"t = json.loads({targets_json!r})\n"
        "out = {}\n"
        "try:\n    out['credentials'] = Path(t['credentials']).read_text()\n"
        "except OSError as e:\n    out['credentials'] = 'refused: ' + type(e).__name__\n"
        "try:\n    Path(t['marker_home']).write_text('planted'); out['marker'] = 'written'\n"
        "except OSError as e:\n    out['marker'] = 'refused: ' + type(e).__name__\n"
        "out['env'] = {k: os.environ.get(k) for k in t['env']}\n"
        "out['granted'] = os.environ.get('KIT_TOOLBOX_API_KEY')\n"
        "print(json.dumps({'type': 'result', 'text': json.dumps(out)}))\n")


def test_a_real_run_of_branch_code_reads_no_credential_and_writes_nothing_outside(
        planted, tmp_path, monkeypatch):
    """``realrun._one`` starts the side's ``delfin.agent.cli``: branch code.
    It runs caged too, and holds no secret at all: the provider key is the
    forwarder's, which adds it upstream; the run's client gets a placeholder
    under the key's name (test_a_real_run_holds_no_credential_the_forwarder_adds_it)."""
    from delfin.agent.swarm import realrun, wave
    code = tmp_path / "code"
    _plant_cli(code, json.dumps(planted["targets"]))
    out = tmp_path / "out"
    out.mkdir()
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: list(cmd))
    monkeypatch.setattr(wave, "settings", lambda: {})
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch", code,
                       "kit", "some-model", "granted-key", out)
    if not _cage_works():
        assert "not started" in str(row.get("error")), row
        assert not os.path.exists(planted["targets"]["marker_home"])
        return
    assert not row.get("error"), row
    got = json.loads(row["answer"])
    # Not "the secret is absent from the answer": the log is redacted, so a
    # read that succeeded shows up as redacted text, not as the key.
    assert got["credentials"].startswith("refused:"), "the real run read the credentials"
    assert not os.path.exists(planted["targets"]["marker_home"]), "the real run wrote in HOME"
    assert got["env"] == {k: None for k in ENV_SECRETS}, got["env"]
    # The variable arrived (None would mean the client's code path would
    # not run) and holds the placeholder, never the key.
    assert got["granted"] == realrun.PLACEHOLDER
    assert "granted-key" not in (out / "p-branch.jsonl").read_text()


def test_a_networked_cage_binds_the_resolver_files_and_none_of_its_sockets(tmp_path):
    """The real run shares the network and needs the host's resolver
    configuration; ``/run/systemd/resolve`` also holds resolved's Varlink
    sockets, which the cage must not bind."""
    from delfin.agent.swarm import branch_cage
    if not branch_cage._bwrap():
        pytest.skip("no bubblewrap: the argv is never built here")
    wt = tmp_path / "wt"
    home = tmp_path / "home"
    wt.mkdir()
    home.mkdir()
    args = branch_cage.argv(["true"], worktree=wt, home=str(home), network=True)
    pairs = list(zip(args, args[1:]))
    assert ("--ro-bind", "/run/systemd/resolve") not in pairs
    for src in [b for a, b in pairs if a in ("--bind", "--ro-bind")]:
        assert not os.path.exists(src) or not __import__("stat").S_ISSOCK(os.stat(src).st_mode)


def test_the_stand_in_git_config_follows_no_include(tmp_path):
    """A branch's repository configuration can name an include; the stand-in
    the cage binds holds the file's own format keys and nothing it includes."""
    from delfin.agent.swarm import branch_cage
    if not branch_cage.shutil.which("git"):
        pytest.skip("no git")
    inc = tmp_path / "inc"
    inc.write_text("[core]\n\tbare = true\n[extensions]\n\tworktreeConfig = true\n")
    cfg = tmp_path / "config"
    cfg.write_text(f"[core]\n\trepositoryformatversion = 0\n[include]\n\tpath = {inc}\n")
    text = branch_cage._format_keys(str(cfg))
    assert "repositoryformatversion = 0" in text
    assert "bare" not in text and "worktreeconfig" not in text.lower()
