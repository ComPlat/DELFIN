"""The harness follows no link in a member's worktree, and what a run does
inside the cage cannot reach the harness's files, threads or cleanup.

Reproduced on the cage branch (2026-11-29): ``land()`` wrote
``scratch/LANDING.txt`` with ``Path.write_text``, so a member that made
that name a link had the lander overwrite any file the person can write,
in a dry run too, with text the member had partly chosen; ``PR.md`` read
through a link made a file of the harness's into a PR body. Every read
and write below a member's worktree now goes through ``member_files``,
which walks the path on ``O_NOFOLLOW`` directory descriptors, opens the
final name ``O_NOFOLLOW``, checks it to be a regular file, and caps reads.

The sites routed through it: ``land.land`` (PR.md existence and text,
LANDING.txt, PR.body.md, the PR.md rename), ``land.proof_refusal`` (PR.md),
``land._probe_log_reached`` (the real-run logs), ``land.review_gate``
(REVIEW.json), ``realrun.read_request`` (realrun.json), ``realrun._one``
(the run's log), ``realrun.run`` (the realrun directory, summary.md),
``wave._launch`` (attached files, the other members' scratch copied in),
``wave.status``/``wave.watch``/``stages.tick`` (the PR.md and realrun.json
probes), ``friction.collect`` (the real-run logs).

Also from the same review: a mode-000 directory no longer survives the
cleanup; a request whose header ends inside the first bytes read is
forwarded whole; the command inherits no end of the status pipe; the
forwarder's 400 and 503 carry their phrases; and the note a crashing check
leaves in the member's tree names the exception's type, not its text.
"""
from __future__ import annotations

import base64
import json
import os
import socket
import subprocess
import sys
import threading
import time

import pytest

from delfin.agent.swarm import branch_cage, land as pr_bot, member_files, realrun, wave


# --- member_files ----------------------------------------------------------------

@pytest.fixture
def tree(tmp_path):
    """A worktree with scratch/PR.md, and a victim file outside it."""
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("# title\n\nbody\n")
    victim = tmp_path / "victim.txt"
    victim.write_text("the person's file\n")
    return {"wt": wt, "victim": victim, "tmp": tmp_path}


def test_a_regular_file_is_read_and_written(tree):
    wt = tree["wt"]
    assert member_files.read_text(wt, "scratch/PR.md") == "# title\n\nbody\n"
    member_files.write_text(wt, "scratch/LANDING.txt", "refused: x\n")
    assert (wt / "scratch" / "LANDING.txt").read_text() == "refused: x\n"
    member_files.write_text(wt, "scratch/realrun/p-branch.jsonl", "{}\n", make_dirs=True)
    assert member_files.list_files(wt, "scratch/realrun", "*.jsonl") == ["scratch/realrun/p-branch.jsonl"]
    assert member_files.is_regular(wt, "scratch/PR.md")
    member_files.rename(wt, "scratch/PR.md", "scratch/PR.md.opened")
    assert not member_files.is_regular(wt, "scratch/PR.md")
    assert member_files.is_regular(wt, "scratch/PR.md.opened")


def test_a_link_at_the_file_is_neither_read_nor_written_through(tree):
    wt, victim = tree["wt"], tree["victim"]
    os.symlink(victim, wt / "scratch" / "LANDING.txt")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.write_text(wt, "scratch/LANDING.txt", "overwritten\n")
    assert victim.read_text() == "the person's file\n"
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_text(wt, "scratch/LANDING.txt")
    assert not member_files.is_regular(wt, "scratch/LANDING.txt")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.rename(wt, "scratch/PR.md", "scratch/LANDING.txt")
    assert victim.read_text() == "the person's file\n"


def test_a_link_at_scratch_itself_refuses_the_whole_path(tree):
    wt, victim = tree["wt"], tree["victim"]
    outside = tree["tmp"] / "outside"
    outside.mkdir()
    (outside / "PR.md").write_text("# planted by the harness's own file\n")
    (wt / "scratch" / "PR.md").unlink()
    (wt / "scratch").rmdir()
    os.symlink(outside, wt / "scratch")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_text(wt, "scratch/PR.md")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.write_text(wt, "scratch/LANDING.txt", "x")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.mkdir(wt, "scratch/realrun")
    assert member_files.list_files(wt, "scratch") == []
    assert not (outside / "LANDING.txt").exists() and not (outside / "realrun").exists()


def test_a_dotdot_an_absolute_path_a_directory_and_a_large_file_are_refused(tree):
    wt = tree["wt"]
    for bad in ("../victim.txt", "/etc/hostname", "scratch/../../victim.txt"):
        with pytest.raises(member_files.MemberPathRefused):
            member_files.read_text(wt, bad)
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_text(wt, "scratch")
    (wt / "scratch" / "big").write_bytes(b"x" * 2048)
    with pytest.raises(member_files.MemberPathRefused):
        member_files.read_text(wt, "scratch/big", limit=1024)
    with pytest.raises(FileNotFoundError):
        member_files.read_text(wt, "scratch/absent")


def test_listing_skips_links_and_mkdir_refuses_a_link_in_place(tree):
    wt, victim = tree["wt"], tree["victim"]
    os.symlink(victim, wt / "scratch" / "linked.jsonl")
    (wt / "scratch" / "real.jsonl").write_text("{}")
    assert member_files.list_files(wt, "scratch", "*.jsonl") == ["scratch/real.jsonl"]
    os.symlink(tree["tmp"], wt / "scratch" / "realrun")
    with pytest.raises(member_files.MemberPathRefused):
        member_files.mkdir(wt, "scratch/realrun")
    assert member_files.list_dirs(wt, "scratch") == []


# --- the lander -------------------------------------------------------------------

@pytest.fixture
def landing(tmp_path, monkeypatch):
    """One run with one member whose scratch/PR.md exists; check() is a stub."""
    wt = tmp_path / "run1" / "t1"
    (wt / "scratch").mkdir(parents=True)
    (wt / "scratch" / "PR.md").write_text("# title\n\nbody\n")
    (tmp_path / "run1" / "state.json").write_text(json.dumps(
        {"repo": str(tmp_path), "agents": {"t1": {"worktree": str(wt), "task": {}}}}))
    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "check", lambda *a, **k: (False, "stub refusal"))
    # The base as land() resolves it (refs/remotes/<base>): these tests are
    # about what follows the resolution, so it answers one fixed commit.
    monkeypatch.setattr(pr_bot, "_resolved_base",
                        lambda *a, **k: {"sha": "0" * 40, "why": ""})
    victim = tmp_path / "harness-file.txt"
    victim.write_text("the person's file\n")
    logged: list = []
    return {"wt": wt, "victim": victim, "log": logged.append, "logged": logged}


def test_a_linked_landing_note_overwrites_nothing(landing):
    wt, victim = landing["wt"], landing["victim"]
    os.symlink(victim, wt / "scratch" / "LANDING.txt")
    res = pr_bot.land(["run1"], dry_run=True, log=landing["log"])
    assert res and res[0]["outcome"] == "refused", res
    assert victim.read_text() == "the person's file\n", "the lander wrote through the link"
    assert os.path.islink(wt / "scratch" / "LANDING.txt")
    assert any("LANDING.txt not written" in m for m in landing["logged"])


def test_a_linked_pr_md_is_refused_and_never_a_pr_body(landing, monkeypatch):
    wt, victim = landing["wt"], landing["victim"]
    (wt / "scratch" / "PR.md").unlink()
    os.symlink(victim, wt / "scratch" / "PR.md")
    called = []
    monkeypatch.setattr(pr_bot, "check", lambda *a, **k: called.append(1) or (True, "ok"))
    res = pr_bot.land(["run1"], dry_run=True, log=landing["log"])
    assert res and res[0]["outcome"] == "refused" and "not a regular file" in res[0]["why"]
    assert not called, "the check ran on a worktree whose PR.md is a link"
    assert "the person's file" not in json.dumps(res)


def test_a_crashing_check_leaves_the_exceptions_type_in_the_tree_and_its_text_in_the_log(
        landing, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("secret detail of the harness: /srv/keys/x")

    monkeypatch.setattr(pr_bot, "check", boom)
    res = pr_bot.land(["run1"], dry_run=True, log=landing["log"])
    assert res[0]["outcome"] == "refused" and "RuntimeError" in res[0]["why"]
    note = (landing["wt"] / "scratch" / "LANDING.txt").read_text()
    assert "RuntimeError" in note and "secret detail" not in note and "/srv/keys" not in note
    assert any("secret detail of the harness" in m for m in landing["logged"])


# --- realrun, wave, stages -------------------------------------------------------

def test_a_linked_realrun_request_is_not_read(tree):
    wt, victim = tree["wt"], tree["victim"]
    victim.write_text(json.dumps({"probes": [{"name": "p", "prompt": "x"}]}))
    os.symlink(victim, wt / "scratch" / "realrun.json")
    with pytest.raises(wave.WaveError, match="missing or not JSON"):
        realrun.read_request(wt)


def test_a_linked_run_log_is_not_written_through(tree, monkeypatch):
    """``realrun._one`` writes its log below the worktree through member_files;
    a link planted at the log's name turns the run into an error row and
    the file it points to is untouched. (Up to the write, the cage is not
    needed: the import check is stubbed.)"""
    wt, victim = tree["wt"], tree["victim"]
    (wt / "scratch" / "realrun").mkdir()
    os.symlink(victim, wt / "scratch" / "realrun" / "p-branch.jsonl")

    class Done:
        stdout, stderr, returncode = '{"type": "result", "text": "hi"}\n', "", 0

    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: "https://endpoint.test/v1")
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: list(cmd))
    monkeypatch.setattr(wave, "settings", lambda: {})
    code = tree["tmp"] / "code"
    code.mkdir()
    monkeypatch.setattr(branch_cage, "run",
                        lambda cmd, **k: type("R", (), {"stdout": str(code) + "/delfin/__init__.py\n",
                                                        "stderr": "", "returncode": 0})()
                        if "-c" in cmd else Done())
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch", code, "kit", "m",
                       "k", wt / "scratch" / "realrun", worktree=wt)
    assert "could not be written" in str(row.get("error")), row
    assert victim.read_text() == "the person's file\n"


def test_a_members_pr_md_that_is_a_link_reads_as_absent_to_status_and_stages(tree):
    wt, victim = tree["wt"], tree["victim"]
    assert wave._member_file(wt, "scratch/PR.md")
    (wt / "scratch" / "PR.md").unlink()
    os.symlink(victim, wt / "scratch" / "PR.md")
    assert not wave._member_file(wt, "scratch/PR.md")


def test_collecting_another_members_scratch_follows_no_link_either_way(tmp_path):
    src = tmp_path / "other"
    (src / "scratch" / "sub").mkdir(parents=True)
    (src / "scratch" / "notes.md").write_text("notes")
    (src / "scratch" / "sub" / "deep.md").write_text("deep")
    secret = tmp_path / "secret.txt"
    secret.write_text("not for members")
    os.symlink(secret, src / "scratch" / "leak.md")
    os.symlink(tmp_path, src / "scratch" / "dirleak")
    dest = tmp_path / "new"
    (dest / "scratch").mkdir(parents=True)
    victim = tmp_path / "victim.md"
    victim.write_text("keep")
    (dest / "scratch" / "arms").mkdir()
    os.symlink(victim, dest / "scratch" / "arms" / "o1")      # where the copy would land
    wave._copy_in(src, dest, "scratch/arms/o1")
    assert victim.read_text() == "keep"
    os.unlink(dest / "scratch" / "arms" / "o1")
    wave._copy_in(src, dest, "scratch/arms/o1")
    got = sorted(str(p.relative_to(dest)) for p in (dest / "scratch" / "arms" / "o1").rglob("*")
                 if p.is_file())
    assert got == ["scratch/arms/o1/notes.md", "scratch/arms/o1/sub/deep.md"], got


# --- the cage's cleanup, forwarder and status pipe ----------------------------------

def test_a_mode_000_directory_does_not_survive_the_cleanup(tmp_path):
    t = tmp_path / "t"
    (t / "locked" / "inner").mkdir(parents=True)
    (t / "locked" / "inner" / "f").write_text("x")
    os.chmod(t / "locked", 0)
    try:
        branch_cage.remove_tree(t)
    finally:
        if t.exists():
            subprocess.run(["chmod", "-R", "u+rwx", str(t)])
    assert not t.exists()


def test_the_cleanup_of_a_path_that_is_a_link_removes_the_link_only(tmp_path):
    victim = tmp_path / "victim"
    (victim / "sub").mkdir(parents=True)
    (victim / "sub" / "f").write_text("keep")
    os.chmod(victim / "sub", 0o500)
    link = tmp_path / "gone"
    os.symlink(victim, link)
    try:
        branch_cage.remove_tree(link)
    finally:
        os.chmod(victim / "sub", 0o700)
    assert not os.path.lexists(link)
    assert (victim / "sub" / "f").read_text() == "keep"


def test_a_buffered_socket_hands_over_everything_it_holds_at_once():
    class Sock:
        def recv(self, n, *a):
            return b""

    b = branch_cage._Buffered(Sock(), b"header\r\n\r\nbody")
    assert b.recv(4) == b"header\r\n\r\nbody"
    assert b.recv(4) == b""


def _canary():
    """An upstream that answers with the number of request bytes it got."""
    srv = socket.socket()
    srv.bind(("127.0.0.1", 0))
    srv.listen(8)

    def one(c):
        c.settimeout(1.0)
        got = b""
        try:
            while True:
                d = c.recv(65536)
                if not d:
                    break
                got += d
                if b"\r\n\r\n" in got:
                    head, _, body = got.partition(b"\r\n\r\n")
                    cl = [l for l in head.split(b"\r\n") if l.lower().startswith(b"content-length:")]
                    if cl and len(body) >= int(cl[0].split(b":")[1]):
                        break
        except OSError:
            pass
        msg = f"got {len(got)}".encode()
        try:
            c.sendall(b"HTTP/1.0 200 OK\r\nContent-Length: %d\r\n\r\n%s" % (len(msg), msg))
            time.sleep(0.1)
            c.close()
        except OSError:
            pass

    def loop():
        while True:
            try:
                c, _ = srv.accept()
            except OSError:
                return
            threading.Thread(target=one, args=(c,), daemon=True).start()

    threading.Thread(target=loop, daemon=True).start()
    return srv


def test_a_request_whose_header_ends_inside_the_first_read_is_forwarded_whole():
    up = _canary()
    port = up.getsockname()[1]
    proxy = branch_cage._endpoint_proxy(
        f"http://endpoint.test:{port}/v1",
        connector=lambda h, p, t: socket.create_connection(("127.0.0.1", port), timeout=t))
    try:
        auth = base64.b64encode(f"delfin:{proxy.token}".encode()).decode()
        body = b"x" * 2000
        head = (f"POST http://endpoint.test:{port}/v1/chat HTTP/1.1\r\nHost: endpoint.test\r\n"
                f"Proxy-Authorization: Basic {auth}\r\nContent-Length: {len(body)}\r\n"
                f"X-Pad: ").encode()
        pad = 3500 - len(head) - 4
        seg1, seg2 = head + b"a" * 2000, b"a" * (pad - 2000) + b"\r\n\r\n" + body
        s = socket.socket(socket.AF_UNIX)
        s.settimeout(10)
        s.connect(proxy.socket_path)
        s.sendall(seg1)
        time.sleep(0.3)
        s.sendall(seg2)
        got = b""
        try:
            while True:
                d = s.recv(4096)
                if not d:
                    break
                got += d
        except OSError:
            pass
        s.close()
        answer = got.split(b"\r\n\r\n")[-1]
        # The proxy strips the Proxy-Authorization line and sets Connection:
        # close; what counts is that the body arrived with the header.
        assert answer.startswith(b"got "), got[:200]
        assert int(answer.split()[1]) >= len(head) - 200 + pad + len(body) - 100, answer
    finally:
        proxy.close()
        up.close()


def test_the_forwarders_refusals_carry_their_own_phrases():
    proxy = branch_cage._endpoint_proxy("https://endpoint.test/v1")
    try:
        auth = base64.b64encode(f"delfin:{proxy.token}".encode()).decode()
        s = socket.socket(socket.AF_UNIX)
        s.settimeout(5)
        s.connect(proxy.socket_path)
        s.sendall(f"GET http://endpoint.test:99999/ HTTP/1.1\r\nHost: e\r\n"
                  f"Proxy-Authorization: Basic {auth}\r\n\r\n".encode())
        assert s.recv(200).startswith(b"HTTP/1.1 400 Bad Request")
        s.close()
        import select
        held = []
        for _ in range(branch_cage._MAX_CONNECTIONS + 5):
            c = socket.socket(socket.AF_UNIX)
            c.settimeout(5)
            c.connect(proxy.socket_path)
            try:
                c.sendall(b"CONNECT a")
            except (BrokenPipeError, ConnectionResetError):
                c.close()           # turned away before the send; the phrase
                continue            # is read off another one below
            held.append(c)
        answers: list = []
        end = time.monotonic() + 20
        while not answers and time.monotonic() < end:
            readable, _, _ = select.select(held, [], [], 0.5)
            for c in readable:
                try:
                    data = c.recv(100)
                except OSError:
                    continue
                if data:
                    answers.append(data)
        assert any(a.startswith(b"HTTP/1.1 503 Service Unavailable") for a in answers), answers
        for c in held:
            c.close()
    finally:
        proxy.close()


def test_the_command_inherits_no_end_of_the_status_pipe(tmp_path):
    if not branch_cage.available()[0]:
        pytest.skip("no cage on this host")
    ws = tmp_path / "ws"
    ws.mkdir()
    r = branch_cage.run([sys.executable, "-I", "-c",
                         "import os; print(sorted(int(x) for x in os.listdir('/proc/self/fd')))"],
                        worktree=ws, cwd=ws, timeout=60)
    assert r.returncode == 0, r.stderr
    fds = json.loads(r.stdout.strip())
    # 0-2 and the descriptor listdir itself holds open; nothing of the harness's.
    assert set(fds) <= {0, 1, 2, 3}, fds
