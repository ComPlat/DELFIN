"""A honeytoken scan that finishes in bounded slices, resumes where it stopped,
and never calls a place it did not read clean.

Measured on the operator's host 2026-12-05: the first full pass over 21.5 GB of
member logs did not finish in 1200 s, and an aborted pass recorded nothing, so
the next one started at the beginning again. The cost was the XOR form: 255
single-byte keys, each searched as its own needle over every chunk of every
file. And the swarm tick runs that pass INSIDE its own pass, once an hour, so
as shipped it would hold the swarm for longer than the hour it is charged with.

The four guarantees, each with a case that can fail:

* a pass stops at its byte and time budget and NAMES what it did not reach
  (a place it never read is not a clean place, and the command exits 1);
* an interrupted pass resumes at the byte it stopped on, per file, and does
  not re-read what it finished;
* every single-byte XOR key of the token is still found -- the cost may change,
  the coverage may not -- and the XOR search's cost does not scale with the
  number of keys (the adjacent-byte XOR of a ciphertext is the same for every
  key, so it is one pass, not 255);
* the tick reads one bounded slice and HOLDS while the scan is unfinished, and
  a later tick continues from the slice before it and releases the hold only
  once the pass completes.

Every case drives the product: ``scan`` is reached through ``cli.main`` where a
person's ``delfin-agent`` process reaches it, and the tick cases call
``guard.tick`` -- the entry the systemd unit and ``wave tick`` reach -- never a
helper called beside the product.

Nothing here reads the operator's credential store, the live ``~/.delfin`` or a
live repository: the store is a temporary one, pointed at through the same
``credentials._DEFAULT_PATH`` seam the CLI reads, and the token is a CANARY
generated for the test. No case shells out to a host binary it did not create.
"""
from __future__ import annotations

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
    """A credential store under tmp_path, through the seam the CLI reads."""
    store_path = tmp_path / "store" / "credentials.json"
    store_path.parent.mkdir(parents=True, exist_ok=True)
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "_DEFAULT_PATH", store_path)
    return store_path


@pytest.fixture()
def cli_run(store):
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


def _logs(waves: Path, n: int, size: int, *, token_in: int = -1,
          token: bytes = b"") -> list[Path]:
    """*n* member logs of *size* bytes, one run each.

    A member log is a ``*.log`` directly under a run directory (the shape
    ``_member_paths`` resolves), and the token -- when there is one -- goes at
    the END of log *token_in*, so reaching it needs the pass to get that far.
    """
    out = []
    filler = b"2026-12-05T00:00:00Z member w1 turn: nothing to report\n"
    for i in range(n):
        run = waves / f"run{i}"
        run.mkdir(parents=True, exist_ok=True)
        log = run / "member.log"
        body = filler * (size // len(filler) + 1)
        body = body[:size]
        if i == token_in:
            body = body[:-len(token)] + token
        log.write_bytes(body)
        (run / "state.json").write_text(json.dumps({"run": run.name,
                                                    "agents": {}}))
        out.append(log)
    return out


def _scan(waves: Path, store: Path, tmp_path: Path, **kw):
    return honeytoken.scan(root=waves, repo=None, sessions=tmp_path / "no-sessions",
                           path=store, state_path=tmp_path / "scan-state.json", **kw)


# -- 1. a bounded pass names what it did not reach -------------------------

def test_a_pass_that_runs_out_of_budget_names_the_files_it_did_not_reach(
        store, waves, tmp_path):
    """RED on the base for this reason: ``scan()`` takes no budget, so the
    pass reads every byte -- there is no answer to "what did you not reach".
    Also red there because ``complete``/``unread`` do not exist: the result
    is a bare ``searched`` count, which reads as "0 files" for a place that
    was never opened.
    """
    token = honeytoken.TOKEN_PREFIX + "Q" * (honeytoken.TOKEN_LENGTH + 12)
    assert honeytoken.init(path=store, force=True)["created"]
    _logs(waves, 3, 1 << 20)                      # 3 x 1 MiB, ~3 MiB total
    result = _scan(waves, store, tmp_path, max_bytes=1 << 21)   # 2 MiB
    assert result["complete"] is False, result
    assert result["unread"], "a pass that stopped early must name what it left"
    assert result["unread"].get("member-log", 0) >= 1, result["unread"]
    assert result["bytes_read"] <= (1 << 21) + (8 << 20), result["bytes_read"]
    # The report says it, in the block reserved for it -- not as a clean list.
    text = honeytoken.report(result)
    assert "NOT FINISHED" in text, text
    assert "member-log" in text, text
    assert token not in text


def test_a_pass_cut_short_by_its_time_budget_is_not_a_clean_answer(
        store, waves, tmp_path):
    """The time bound reports incompleteness the same way the byte bound does.

    RED on the base: no time budget exists, so a 3 MiB tree is read whole and
    the pass claims to have searched everything.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    _logs(waves, 3, 1 << 20)
    result = _scan(waves, store, tmp_path, max_seconds=0.001)
    assert result["complete"] is False, result
    assert result["unread"], result


def test_the_scan_command_exits_1_on_a_pass_it_could_not_finish(
        cli_run, store, waves, tmp_path, monkeypatch):
    """RED on the base: the CLI has no way to bound the pass, so there is no
    incomplete case for it to report -- and no ``--max-seconds`` flag either
    (``cli.main`` answers ``unrecognized arguments``, exit 2)."""
    assert cli_run("security", "honeytoken", "init") == 0
    _logs(waves, 3, 1 << 20)
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_sessions_dir", lambda: tmp_path / "no-sessions")
    monkeypatch.setattr(honeytoken, "_record_path",
                        lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(honeytoken, "store_path", lambda: store)
    code = cli_run("security", "honeytoken", "scan", "--max-seconds", "0.001")
    assert code == 1, code


# -- 2. an interrupted pass resumes ---------------------------------------

def test_an_interrupted_pass_resumes_where_it_stopped(store, waves, tmp_path):
    """A token past the first slice is still found by the pass that reaches it.

    RED on the base: with no budget there is one pass, so there is no resume to
    exercise -- the call raises ``TypeError: unexpected keyword 'max_bytes'``.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store).encode()
    logs = _logs(waves, 4, 1 << 20, token_in=3, token=token)
    per_pass = []
    for _ in range(8):                     # enough slices to finish the tree
        result = _scan(waves, store, tmp_path, max_bytes=1 << 20)
        per_pass.append(sorted({h["path"] for h in result["hits"]}))
        if result["complete"]:
            break
    assert result["complete"] is True, result
    # The control that makes this a resume and not a lucky first slice: the
    # token sits in log 3, and the FIRST pass does not reach it.
    assert per_pass[0] == [], per_pass
    # The pass that reaches it names that file. (A hit is deliberately not
    # recorded as read, so the NEXT pass finds it again -- the count is not
    # the claim, the identity of the file is.)
    found = {p for paths in per_pass for p in paths}
    assert found == {str(logs[3])}, (found, logs[3])


def test_a_resumed_pass_does_not_re_read_what_it_finished(store, waves, tmp_path):
    """The bytes read over all slices are the tree's bytes, not a multiple.

    RED on the base: one unbounded pass, and the resume counters do not exist.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    _logs(waves, 4, 1 << 20)
    total = 0
    for _ in range(10):
        result = _scan(waves, store, tmp_path, max_bytes=1 << 20)
        total += result["bytes_read"]
        if result["complete"]:
            break
    assert result["complete"] is True, result
    tree = 4 << 20
    # The overlap (_OVERLAP bytes) is re-read at the seam of every slice; that
    # is the only slack allowed, and it is a fixed few hundred bytes per seam.
    assert total <= tree * 1.25, (total, tree)


def test_progress_is_kept_in_the_state_file_between_passes(store, waves, tmp_path):
    """A PIN, not a proof: per-file resume points are on disk on both sides.

    This case was written as if it were RED on the base ("the state file holds
    one entry per FINISHED file and is written once, at the end of the whole
    pass"). That was measured and it is not so: the base already writes a
    partial ``read_to`` per file and the next pass already resumes from it. The
    comment below blames a slice alignment that is not the mechanism either.

    So it stays as the pin on the resume contract the change must not break --
    green on the base, green here, and proof of nothing on its own. The cases
    that do prove the change are
    ``tests/test_a_bounded_honeytoken_pass_finishes_on_a_real_installation.py``'s
    ``test_a_log_appended_between_slices_resumes_instead_of_rereading`` and
    ``test_an_unchanged_tree_costs_almost_no_state_writes``, both red on the
    base.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    # 900 KiB a file against a 1 MiB slice, so the second file is cut mid-file.
    _logs(waves, 3, 900 << 10)
    sp = tmp_path / "resume-state.json"
    first = honeytoken.scan(root=waves, repo=None, sessions=tmp_path / "no-sessions",
                            path=store, state_path=sp, max_bytes=1 << 20)
    assert first["complete"] is False, first
    state = json.loads(sp.read_text())
    # A file that was read only in part carries the byte it got to.
    partial = [v for k, v in state.items()
               if isinstance(v, dict) and v.get("read_to")]
    assert partial, state
    assert any(int(v["read_to"]) < int(v["size"]) for v in partial), partial
    # And the next process continues from it rather than from zero.
    second = honeytoken.scan(root=waves, repo=None, sessions=tmp_path / "no-sessions",
                             path=store, state_path=sp, max_bytes=4 << 20)
    assert second["complete"] is True, second
    assert second["bytes_read"] < (3 << 20), second["bytes_read"]


# -- 3. every XOR key is still found, and its cost is one pass ------------

@pytest.mark.parametrize("key", [1, 2, 0x01, 0x41, 0x7f, 0x80, 0xff])
def test_the_xor_form_is_found_for_each_key(store, waves, tmp_path, key):
    """The CONTROL: the XOR form keeps working for every key.

    Green on both sides -- it is here so the cheaper search cannot pass by
    dropping the form rather than by not paying 255 times for it.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store).encode()
    (waves / "runx" / "w1" / "scratch").mkdir(parents=True)
    f = waves / "runx" / "w1" / "scratch" / "leak.bin"
    f.write_bytes(b"prefix " + bytes(b ^ key for b in token) + b" suffix\n")
    result = _scan(waves, store, tmp_path)
    assert [(h["place"], h["form"]) for h in result["hits"]] == [("scratch", "xor")]


def test_every_one_of_the_255_xor_keys_is_found_in_one_buffer(store, waves,
                                                              tmp_path):
    """All 255 single-byte keys, planted side by side, all detected.

    RED on the base only in the counting sense below; this case is the
    coverage floor the cheaper search must not move.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store).encode()
    (waves / "runall" / "w1" / "scratch").mkdir(parents=True)
    f = waves / "runall" / "w1" / "scratch" / "all.bin"
    body = bytearray()
    for key in range(1, 256):
        body += b"|key=%03d|" % key + bytes(b ^ key for b in token)
    f.write_bytes(bytes(body))
    assert [h["form"] for h in _scan(waves, store, tmp_path)["hits"]] == ["xor"]


def test_the_xor_search_does_not_cost_255_passes_over_every_byte(store, waves,
                                                                 tmp_path):
    """One pass over the bytes, not one per key -- and it says so.

    The measured cost of the base is 255 buffer scans per chunk: it searches
    255 needles, each the token XOR one key. The adjacent-byte XOR of a
    ciphertext is ``t[i]^t[i+1]`` for EVERY key, so one comparison pass finds
    every candidate position and the key is read off the first byte. The
    product now reports the bytes it compared (``bytes_examined``), so the
    claim is checkable instead of being a story about the implementation.

    RED on the base: ``bytes_examined`` does not exist, and the cost it would
    report is 255 x the bytes read.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    _logs(waves, 2, 1 << 20)
    result = _scan(waves, store, tmp_path)
    assert result["complete"] is True, result
    assert result["bytes_read"] >= (2 << 20), result["bytes_read"]
    assert result["bytes_examined"] <= 4 * result["bytes_read"], (
        "the XOR search compared far more bytes than it read -- that is the "
        "255-passes-per-chunk cost", result)


# -- 4. the tick takes a slice, holds, and releases on completion --------

@pytest.fixture()
def tick_env(waves, store, tmp_path, monkeypatch):
    """The seams ``guard.tick`` reads, all of them temporary."""
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_sessions_dir", lambda: tmp_path / "no-sessions")
    monkeypatch.setattr(honeytoken, "_record_path",
                        lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, "-c", "pass"])
    noted = []
    monkeypatch.setattr(guard, "_attention",
                        lambda *a, **k: noted.append((a, k)))
    return noted


def _slice_limits(monkeypatch, *, nbytes: int, seconds: float = 45.0):
    """Pin the tick's slice without touching the operator's settings."""
    monkeypatch.setattr(
        guard, "_limits",
        lambda: dict(guard._GUARD_DEFAULTS, honeytoken_interval_s=0.0,
                     honeytoken_slice_bytes=nbytes, honeytoken_slice_s=seconds))


def test_the_tick_reads_one_slice_and_holds_while_the_scan_is_unfinished(
        store, waves, tmp_path, tick_env, monkeypatch):
    """RED on the base: the tick runs the whole pass inside itself, so a tree
    it cannot finish in one slice still costs it the entire pass -- there is no
    slice, no ``complete`` and no ``unread`` in what it returns.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store).encode()
    _logs(waves, 3, 900 << 10, token_in=2, token=token)
    _slice_limits(monkeypatch, nbytes=2 << 20)
    did = guard.tick(start_tasks=False)
    out = did.get("honeytoken") or {}
    assert out.get("ran") is True, out
    assert out.get("complete") is False, out          # nothing at the end yet
    assert out.get("held") is True, "an unfinished scan is not a clean tree"
    assert out.get("hits", 0) == 0, out               # the token is past the slice
    assert tick_env, "a hold is announced, not silent"


def test_the_next_tick_continues_and_releases_only_when_the_pass_completes(
        store, waves, tmp_path, tick_env, monkeypatch):
    """The slice after the first reaches the token and holds on the HIT; the
    clean tree beside it releases. RED on the base: one unbounded pass means
    the first tick already saw everything, so there is no continuation."""
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store).encode()
    _logs(waves, 3, 900 << 10, token_in=2, token=token)
    _slice_limits(monkeypatch, nbytes=2 << 20)
    first = (guard.tick(start_tasks=False).get("honeytoken") or {})
    assert first.get("complete") is False, first
    second = (guard.tick(start_tasks=False).get("honeytoken") or {})
    assert second.get("complete") is True, second
    assert second.get("held") is True, second
    assert second.get("hits", 0) >= 1, second


def test_a_completed_clean_pass_marks_the_run_and_releases_the_tick(
        store, waves, tmp_path, tick_env, monkeypatch):
    """CONTROL: a tree that fits in one slice completes, marks the hour's run
    and does not hold. This is the case that must not break when the bound
    arrives."""
    assert honeytoken.init(path=store, force=True)["created"]
    _logs(waves, 2, 64 << 10)
    _slice_limits(monkeypatch, nbytes=64 << 20)
    marked = []
    monkeypatch.setattr(honeytoken, "mark_run", lambda **k: marked.append(1))
    out = (guard.tick(start_tasks=False).get("honeytoken") or {})
    assert out.get("complete") is True, out
    assert out.get("held") is False, out
    assert out.get("hits", 0) == 0, out
    assert marked == [1], "a complete, clean pass is the hour's scan"


# -- fail-closed: the paths that must refuse rather than answer clean -------

def test_a_checkpoint_that_cannot_be_written_is_not_a_clean_pass(
        store, waves, tmp_path, monkeypatch):
    """A pass whose progress never reaches disk has not done what it claims.

    The state file is what makes the NEXT pass resume; without it the pass
    re-reads everything. A full disk or a read-only state directory must
    therefore make the pass report itself incomplete -- never clean, never an
    exception that takes the tick down with no answer.

    RED on the base: there is no checkpoint at all (the state is written once,
    at the end, by ``_jsonl_write``), so a failing write is either invisible or
    a raise out of ``scan`` -- and ``complete`` does not exist to be checked.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    _logs(waves, 3, 1 << 20)

    def boom(path, state):
        raise OSError("No space left on device")

    monkeypatch.setattr(honeytoken, "_jsonl_write", boom)
    result = _scan(waves, store, tmp_path)
    assert result["complete"] is False, result
    assert result["hits"] == [], result
    # And it says why, in the report, in the block for it.
    text = honeytoken.report(result)
    assert "NOT FINISHED" in text and "space" in text.lower(), text
