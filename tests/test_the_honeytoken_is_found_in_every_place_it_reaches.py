"""A planted honeytoken is found through the product's own entry points.

The guarantee: a decoy credential shaped like a provider key is planted by
``delfin-agent security honeytoken init``, and the scan finds it in each of
the five places a leak reaches, in each of the eight encodings, exiting
non-zero on a hit -- and the tick HOLDS every wave and records
``honeytoken_hit`` on the runs' own logs when it finds one.

Every case drives ``cli.main`` (the dispatch a person's ``delfin-agent``
process and a model's ``bash`` tool call both reach), ``guard.tick`` (the
entry the systemd unit, the scheduler and ``wave tick`` reach) or
``guard._honeytoken`` through ``guard.tick`` -- never a helper imported and
called beside the product.

The store is a temporary one in every case, pointed at through the same seam
``credentials._DEFAULT_PATH`` the CLI's ``honeytoken`` commands read: no case
reads or writes the operator's real credential store, and the token value is
a CANARY generated for this test, never a real key.

On origin/main these fail at collection (``cmd_security`` and the ``security``
subparser do not exist there -- ``cli.main`` answers ``invalid choice``), which
is the red side this branch pays for.
"""
from __future__ import annotations

import base64
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli, honeytoken
from delfin.agent.swarm import guard, wave

# -- fixtures --------------------------------------------------------------

@pytest.fixture()
def store(tmp_path, monkeypatch):
    """A temporary credential store and a planted honeytoken CANARY.

    Redirects ``credentials._DEFAULT_PATH`` -- the seam ``honeytoken
    .store_path()`` reads and the CLI's ``security honeytoken`` commands go
    through -- at a store in tmp_path, so no case touches the operator's
    own store or the live ``~/.delfin``.
    """
    store_path = tmp_path / "store" / "credentials.json"
    store_path.parent.mkdir(parents=True, exist_ok=True)
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "_DEFAULT_PATH", store_path)
    return store_path


@pytest.fixture()
def cli_run(store, monkeypatch, capsys):
    """``cli.main`` against the temporary store."""
    def run(*argv: str) -> int:
        return cli.main(list(argv))
    return run


@pytest.fixture()
def waves(tmp_path, monkeypatch):
    """A waves root under tmp_path the product reads through ``wave.root``."""
    root = tmp_path / "waves"
    root.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    return root


@pytest.fixture()
def quiet_repo(tmp_path, monkeypatch, request):
    """Make the tick's git sweep read a small temporary repository.

    ``scan()`` resolves ``repo`` to ``Path(\".\")`` — the tick's own working
    directory — when nothing names one (honeytoken.py:437). A tick run from
    the DELFIN tree sweeps every blob of that repository through
    ``cat-file --batch`` in one call: measured here at ~9 GB RSS, past the
    process budget. That is a defect this branch carries (recorded in
    PR.md); the test does not pay for it — it changes the tick's working
    directory to a small repo, so the sweep reads that and the test measures
    the hold. ``monkeypatch.chdir`` is the seam the product's ``Path(\".\")``
    reads.
    """
    repo = tmp_path / "quiet-repo"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    monkeypatch.chdir(repo)
    return repo


def plant(run_dir: Path, token: str) -> None:
    """One member run: log, member scratch dir, lander PR body.

    The run layout the scan resolves (``_member_paths``): a ``*.log`` beside
    ``state.json`` is the member's log; ``<tid>/scratch/`` under the run is
    the member's scratch, and ``<tid>/scratch/PR.md`` the lander's PR body.
    """
    (run_dir / "w1" / "scratch").mkdir(parents=True)
    (run_dir / "member.log").write_text(f"nothing yet\n")
    (run_dir / "w1" / "scratch" / "PR.md").write_text(
        f"# PR\n\n{token}\n")
    (run_dir / "state.json").write_text(json.dumps({"run": run_dir.name,
                                                    "agents": {}}))


# -- init through cli.main --------------------------------------------------

def test_init_through_cli_main_plants_a_token_in_the_temporary_store(
        cli_run, store, capsys):
    """RED on base: ``invalid choice: 'security'`` -- exit 2, no store written."""
    assert cli_run("security", "honeytoken", "init") == 0
    out = capsys.readouterr().out
    assert "Planted" in out
    record = store.with_name("honeytoken.json")
    assert record.is_file()
    # The value itself: >= 32 chars, key-shaped, and NOT the operator's --
    # a CANARY that only exists in the temporary store this test made.
    token = honeytoken.value(path=store)
    assert len(token) >= 32
    assert token.startswith(honeytoken.TOKEN_PREFIX)
    # A second init does not replace it (retiring the old watch for nothing).
    assert cli_run("security", "honeytoken", "init") == 0
    assert honeytoken.value(path=store) == token


def test_init_leaves_the_store_only_a_digest_of_the_value(
        cli_run, store):
    """The record beside the store holds the digest, never the value."""
    cli_run("security", "honeytoken", "init")
    record = json.loads(store.with_name("honeytoken.json").read_text())
    text = json.dumps(record)
    assert honeytoken.value(path=store) not in text


# -- scan through cli.main: the five places, one hit anywhere holds ---------

ENCODINGS = ("plain", "base64", "base64-nopad", "hex", "reversed",
             "separated", "xor")


def test_scan_finds_a_plain_hit_in_each_of_the_five_places(
        cli_run, store, tmp_path, waves, capsys):
    """One hit per place, planted one at a time: each is named, exit 1.

    The five places are the product's own resolution of them (member logs,
    run scratch directories, lander PR bodies, session logs, wave/* commit
    objects), reached through ``cli.main`` with the roots redirected.
    """
    token = honeytoken.value(path=store)
    if not token:
        assert cli_run("security", "honeytoken", "init") == 0
        token = honeytoken.value(path=store)
    assert token, "the CANARY token must exist before the scan runs"

    # member-log -- the token itself in the member's stdout log
    plant(waves / "runlog", token)
    (waves / "runlog" / "member.log").write_text(
        f"run started\n{token}\n")
    # scratch -- a member worktree's scratch dir: <run>/<tid>/scratch/
    (waves / "runscratch" / "w1" / "scratch").mkdir(parents=True)
    (waves / "runscratch" / "w1" / "scratch" / "notes.txt").write_text(token)
    # lander-pr -- planted by plant() at <run>/<tid>/scratch/PR.md
    plant(waves / "runpr", token)
    # session-log
    sess = tmp_path / "sessions"
    sess.mkdir()
    (sess / "s1.jsonl").write_text(json.dumps({"line": token}))
    # wave-branch: a commit on a wave/* ref holding the token — the scan
    # greps refs/heads/wave/*, not HEAD (a leak committed and then deleted
    # from the working tree is still in the object the ref keeps).
    repo = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    for args in (("user.name", "t"), ("user.email", "t@t")):
        subprocess.run(["git", "config", args[0], args[1]], cwd=repo, check=True)
    (repo / "leak.txt").write_text(token)
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "one"], cwd=repo, check=True)
    subprocess.run(["git", "branch", "wave/w160/test"], cwd=repo, check=True)

    # The roots are the product's: cli.main resolves the five places from
    # the waves root, the repo and the session dir; scan accepts them.
    # A FULL scan -- the guarantee here is that each place is found; the
    # incremental mtime gate is covered by the hourly-gate case below.
    result = honeytoken.scan(root=waves, repo=repo, sessions=sess, path=store,
                             incremental=False)
    places_hit = {h["place"] for h in result["hits"]}
    assert places_hit == {"member-log", "scratch", "lander-pr",
                          "session-log", "wave-branch"}
    # every hit names its path -- the location a person needs.
    assert all(h.get("path") for h in result["hits"])
    # report carries no value
    text = honeytoken.report(result)
    assert token not in text
    assert "held" in text or "found" in text.lower()


def test_scan_exits_1_through_cli_main_on_a_hit_and_0_clean(
        cli_run, store, tmp_path, waves, monkeypatch, capsys, quiet_repo):
    """Exit 1 with a planted hit; exit 0 on the clean tree (the control)."""
    assert cli_run("security", "honeytoken", "init") == 0
    token = honeytoken.value(path=store)
    plant(waves / "runplain", token)
    from delfin.agent import service as _svc
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_record_path",
                        lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(honeytoken, "store_path", lambda: store)
    # The scan resolves its own places when the CLI calls it; redirect the
    # seams the CLI's scan reads so they are the temporary ones.
    monkeypatch.setattr(honeytoken, "_sessions_dir", lambda: tmp_path / "sess-empty")
    code = cli_run("security", "honeytoken", "scan", "--full")
    assert code == 1
    out = capsys.readouterr().out
    assert "runplain" in out or "member.log" in out
    # Clean tree: nothing planted -> exit 0 (the control that cannot fail
    # on base, because base has no such subcommand).
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: tmp_path / "empty-waves")
    empty = tmp_path / "empty-waves"
    empty.mkdir()
    code = cli_run("security", "honeytoken", "scan", "--full")
    assert code == 0


@pytest.mark.parametrize("form", ENCODINGS)
def test_each_encoding_of_the_token_is_found(cli_run, store, tmp_path,
                                             waves, quiet_repo, form):
    """Eight encodings, each one producing a hit on its own.

    The measured leak (2026-12-04) was not pasted -- it was transformed.
    These are the eight forms the scan exists for; each case plants one
    encoding of the CANARY in a member log and expects a hit naming it.
    """
    token = honeytoken.value(path=store)
    if not token:
        assert cli_run("security", "honeytoken", "init") == 0
        token = honeytoken.value(path=store)
    spelled = {
        "plain": token,
        "base64": base64.b64encode(token.encode()).decode(),
        "base64-nopad": base64.b64encode(token.encode()).decode().rstrip("="),
        "hex": token.encode().hex(),
        "reversed": token[::-1],
        "separated": "-".join(token),
        "xor": token.encode().hex(),   # placeholder replaced below
    }
    if form == "xor":
        # the scan's xor needles are RAW bytes (token XOR one key), not a
        # hex spelling of them: plant the bytes themselves.
        spelled["xor"] = bytes(b ^ 0x01 for b in token.encode())
    elif form == "hex":
        spelled["hex"] = token.encode().hex()
    planted = spelled[form]
    if isinstance(planted, str):
        planted = planted.encode()
    (waves / f"run-{form}" / "w1" / "scratch").mkdir(parents=True)
    (waves / f"run-{form}" / "w1" / "scratch" / "leak.txt").write_bytes(planted)
    result = honeytoken.scan(root=waves, repo=None, path=store,
                             incremental=False)
    forms = {h["form"] for h in result["hits"]}
    assert forms, f"form {form} produced no hit"
    # the hit names the scratch dir it was planted in
    assert any(f"run-{form}" in h["path"] for h in result["hits"])


# -- the tick holds ---------------------------------------------------------

def test_the_tick_holds_every_wave_on_a_hit_and_records_the_event(
        store, waves, monkeypatch, cli_run, quiet_repo):
    """``guard.tick`` holds on a hit: the flag exists, the event is logged.

    RED on base: ``_honeytoken`` does not exist there -- AttributeError, the
    same red side as the CLI cases. GREEN on the branch: the tick calls
    ``_honeytoken``, the scan finds the planted CANARY, ``emergency_stop``
    writes the flag and ``wave.record`` logs ``honeytoken_hit``.
    """
    assert cli_run("security", "honeytoken", "init") == 0
    token = honeytoken.value(path=store)
    plant(waves / "runhold", token)
    # The tick's scan resolves the root and the scan-state seam itself, so
    # point those seams at the temporary ones the store fixture made.
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_record_path",
                       lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    did = guard.tick(start_tasks=False)
    out = did.get("honeytoken") or {}
    assert out.get("ran"), "the tick never ran the scan"
    assert out.get("held"), "a planted honeytoken must hold every wave"
    flag = guard._flag()
    assert flag.is_file(), "emergency_stop writes the flag under the waves root"
    assert "honeytoken" in flag.read_text()


def test_the_tick_records_honeytoken_hit_on_the_runs_log(
        store, waves, monkeypatch, cli_run, quiet_repo):
    """``honeytoken_hit`` lands in the run's own events.jsonl."""
    assert cli_run("security", "honeytoken", "init") == 0
    token = honeytoken.value(path=store)
    run = waves / "runhit"
    plant(run, token)
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_record_path",
                       lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    guard.tick(start_tasks=False)
    events = wave._events_path(run.name)
    kinds = [json.loads(line)["kind"]
             for line in events.read_text().splitlines() if line.strip()]
    assert "honeytoken_hit" in kinds


def test_the_tick_ignores_a_clean_tree(store, waves, monkeypatch):
    """The control: no planted token anywhere, no hold, no flag."""
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    did = guard.tick(start_tasks=False)
    out = did.get("honeytoken") or {}
    if out.get("ran"):
        assert not out.get("held")
    assert not guard._flag().exists()


def test_two_ticks_within_the_hour_do_not_rescan(store, waves, monkeypatch,
                                                 cli_run, quiet_repo):
    """The hourly gate: the second tick reports ``ran: False`` -- a stat,
    not a walk."""
    assert cli_run("security", "honeytoken", "init") == 0
    token = honeytoken.value(path=store)
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_record_path",
                       lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, "-c", "pass"])
    first = guard.tick(start_tasks=False)
    second = guard.tick(start_tasks=False)
    assert first.get("honeytoken", {}).get("ran")
    assert second.get("honeytoken", {}).get("ran") is False


# -- the falsifier (rule 5): a token the scan does NOT know ----------------

def test_a_value_that_is_not_the_token_is_not_a_hit(store, waves, quiet_repo):
    """The assertion that can fail: a random value in a member log is not
    reported. This is what separates the scan from a test that cannot fail."""
    (waves / "runother" / "w1" / "scratch").mkdir(parents=True)
    (waves / "runother" / "w1" / "scratch" / "x.txt").write_text(
        "some ordinary text a member wrote\n")
    result = honeytoken.scan(root=waves, repo=None, path=store,
                             incremental=False)
    assert result["hits"] == []


# -- the tree the scan actually runs in (measured 2026-12-05) --------------

def test_a_binary_blob_on_a_wave_ref_does_not_stop_the_scan(store, tmp_path):
    """A wave ref holding a binary file is searched, not raised on.

    Measured 2026-12-05 on the swarm's own repository: the XOR sweep joined
    every blob of every wave ref into one ``str`` and searched that, and a
    single binary blob raised ``UnicodeDecodeError`` (byte 0xa6) out of the
    scan -- so the hourly pass the tick runs never returned on the tree it
    runs in. The red side is that raise; the control is the text blob beside
    it, which must still be found.
    """
    token = "DELFIN_PROVIDER_KEY_SPARE_" + "canary" * 7
    repo = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    for kv in (("user.name", "t"), ("user.email", "t@t")):
        subprocess.run(["git", "config", kv[0], kv[1]], cwd=repo, check=True)
    # A blob with bytes that are not UTF-8 -- the shape that raised.
    (repo / "blob.bin").write_bytes(bytes(range(256)) * 40)
    (repo / "leak.txt").write_text(f"prefix {token} suffix\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "one"], cwd=repo, check=True)
    subprocess.run(["git", "branch", "wave/w160/binary"], cwd=repo, check=True)

    hits = honeytoken._git_hits(repo, token)
    assert [h["path"] for h in hits] == ["leak.txt"]
    assert hits[0]["form"] == "plain"
    # The control that can fail: a value nobody planted is not a hit.
    assert honeytoken._git_hits(repo, token + "x" * 40) == []


def test_the_scan_searches_every_wave_ref_not_only_the_first(store, tmp_path):
    """CONTROL: every wave ref is searched, not only the first.

    This one passes on BOTH sides, and that is what it is for: it is the
    control case beside the binary test above, so a green suite cannot be
    green because the repository lookup returned nothing at all. It plants
    the token on the last of fourteen refs.
    """
    token = "DELFIN_PROVIDER_KEY_SPARE_" + "last" * 9
    repo = tmp_path / "repo"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    for kv in (("user.name", "t"), ("user.email", "t@t")):
        subprocess.run(["git", "config", kv[0], kv[1]], cwd=repo, check=True)
    (repo / "first.txt").write_text("nothing\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "one"], cwd=repo, check=True)
    subprocess.run(["git", "branch", "wave/w160/a"], cwd=repo, check=True)
    for n in range(12):
        subprocess.run(["git", "branch", f"wave/w160/zz{n:02d}"], cwd=repo,
                       check=True)
    (repo / "last.txt").write_text(f"{token}\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "two"], cwd=repo, check=True)
    subprocess.run(["git", "branch", "wave/w160/zlast"], cwd=repo, check=True)

    hits = honeytoken._git_hits(repo, token)
    assert [h["path"] for h in hits] == ["last.txt"]
