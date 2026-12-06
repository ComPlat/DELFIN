# SPDX-License-Identifier: MIT
"""The forge watcher sees a NEW event, and one pass drafts within a budget.

Four defects measured in review of the watcher, each with the input that
made it happen and the assertion that would fail if it came back. Every
test drives the product's entry point (``delfin.agent.cli.main``) or a
``forge_watch`` function the CLI itself calls, with a fake ``gh`` the test
writes and a private state root under ``tmp_path``; nothing here needs
``gh``, a network, or a model.

1. ``run_once`` read ``/repos/<repo>/issues`` with ``state=all``,
   ``direction=asc``, one page of 100, and no ``since``: on a repository with
   more open issues than a page holds, the pass re-read the same 100
   *oldest* items every time and never saw a new one. The fix is three
   things that only work together — ``state=open``, newest-updated first,
   and the repository's recorded ``last_seen`` as the next read's ``since``.
   One test holds each.
2. Every event of a repository was drafted on the first pass, closed issues
   included, each an agent turn of up to 30 minutes: the first run against a
   real repository was hours. Now the first pass marks and records the
   watermark, and drafts nothing; the next pass drafts the new events.
3. Nothing bounded the number of turns in one pass. ``max_drafts_per_pass``
   (default 5) does, and an event over the budget is left handled=False so
   the next pass takes it — the watermark does not advance past it.
4. An empty ``agent.forge_bot.allowlist`` watched whatever ``--repos``
   named, while ``docs/SECURITY_MODEL.md`` calls the allowlist the boundary.
   It now refuses, naming the setting, and exits 2.

Each test is red on the base commit it was written against (land/w153):
the state file had no ``since`` in any request, the first pass drafted,
no budget setting was read, and an empty allowlist passed everything.
"""

from __future__ import annotations

import json
import os
import stat
import subprocess
import sys

import pytest

TOKEN = "gh" + "p_" + "R3viewPr0be0123456789abcdefghij"

ISSUE_A = {"number": 11, "title": "Crash on start", "body": "It crashes.",
           "html_url": "https://forge.invalid/x/y/issues/11",
           "updated_at": "2026-12-01T10:00:00Z"}
ISSUE_B = {"number": 12, "title": "Add a flag", "body": "Please add --json.",
           "html_url": "https://forge.invalid/x/y/issues/12",
           "updated_at": "2026-12-02T10:00:00Z"}

#: The fake gh writes every request path it was given to ``record`` and
#: answers from ``issues`` / ``pulls``, so a test can assert what the
#: watcher ASKED FOR, not only what it made of the answer.
FAKE_GH = r'''#!{python}
import json, os, sys
record = {record!r}
issues = json.loads({issues!r})
pulls = json.loads({pulls!r})
argv = sys.argv[1:]
with open(record, "a", encoding="utf-8") as fh:
    fh.write(json.dumps({{"argv": argv, "env": dict(os.environ)}}) + "\n")
path = argv[1] if len(argv) > 1 else ""
if path.startswith("/repos/x/y/issues"):
    print(json.dumps(issues))
elif path.startswith("/repos/x/y/pulls"):
    print(json.dumps(pulls))
else:
    print("[]")
'''


#: A scripted `delfin-agent run`: the turn's answer is a fixture. On a host
#: with the real entry point installed, `turn_argv` finds it and a real
#: model call would be the thing measured; this shim is first on PATH so
#: the test measures the watcher on any host.
FAKE_AGENT = r'''#!{python}
import json, os, sys
record = {record!r}
with open(record, "a", encoding="utf-8") as fh:
    fh.write(json.dumps({{"argv": sys.argv[1:],
                         "env": dict(os.environ)}}) + "\n")
print(json.dumps({{"text": "Thanks; delfin/agent/cli.py parses it.",
                  "files_changed": [], "input_tokens": 1,
                  "output_tokens": 1, "stop_reason": "end_turn",
                  "error": None}}))
'''


def _exe(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _requests(path):
    if not path.exists():
        return []
    return [json.loads(line) for line in
            path.read_text(encoding="utf-8").splitlines() if line.strip()]


@pytest.fixture()
def forge(tmp_path, monkeypatch):
    """A private state root, a fake gh, a real clone, an allowlist of x/y.

    ``allowlist`` is a parameter a test can empty, and ``gh_issues`` is the
    payload the next pass sees, so one fixture serves the single-pass and
    two-pass tests.
    """
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(home / ".delfin"))
    monkeypatch.delenv("DELFIN_SCRATCH_STATE", raising=False)
    from delfin.agent import credentials
    store = home / ".delfin" / "credentials.json"
    monkeypatch.setattr(credentials, "_DEFAULT_PATH", store, raising=True)
    credentials.set_credential("forge_bot_token", TOKEN, path=store, store="file")
    # The confinement layer claimed present by patching the product's answer:
    # without it these tests pass only where bwrap/Landlock works. The
    # refusal is measured on its own in the red-team suite.
    from delfin.agent import isolation_posture
    monkeypatch.setattr(isolation_posture, "isolation_status",
                        lambda perms=None: isolation_posture.IsolationStatus(
                            True, layer="bwrap"))
    monkeypatch.setattr("delfin.agent.forge_watch.host_cage_kind",
                        lambda: "bwrap")
    record = tmp_path / "gh.jsonl"
    gh = _exe(tmp_path / "bin" / "gh", FAKE_GH.format(
        python=sys.executable, record=str(record),
        issues=json.dumps([ISSUE_A, ISSUE_B]), pulls="[]"))
    _exe(tmp_path / "bin" / "delfin-agent", FAKE_AGENT.format(
        python=sys.executable, record=str(tmp_path / "agent.jsonl")))
    monkeypatch.setenv("PATH", str(tmp_path / "bin")
                       + os.pathsep + os.environ.get("PATH", ""))
    clones = tmp_path / "clones"        # clone_root: the watcher adds owner/name
    clone = clones / "x" / "y"
    clone.mkdir(parents=True)
    git_env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@example.invalid",
               "GIT_COMMITTER_NAME": "t",
               "GIT_COMMITTER_EMAIL": "t@example.invalid"}
    subprocess.run(["git", "init", "-q", str(clone)], check=True)
    (clone / "README.md").write_text("hello\n", encoding="utf-8")
    subprocess.run(["git", "-C", str(clone), "add", "."], check=True,
                   env=git_env)
    subprocess.run(["git", "-C", str(clone), "commit", "-qm", "base"],
                   check=True, env=git_env)
    settings_path = home / ".delfin_settings.json"
    _write_settings(settings_path, allowlist=["x/y"], clone_root=clones,
                    extra={})
    return {"tmp": tmp_path, "home": home, "gh": gh, "record": record,
            "clone": clone, "clones": clones, "settings": settings_path,
            "state": home / ".delfin" / "forge_watch" / "state.json",
            "drafts": home / ".delfin" / "forge_watch" / "drafts"}


def _write_settings(path, *, allowlist, clone_root, extra):
    from delfin import user_settings
    bot = {"clone_root": str(clone_root)}
    if allowlist is not None:
        bot["allowlist"] = list(allowlist)
    bot.update(extra)
    user_settings.save_settings({"agent": {"forge_bot": bot}}, path)


def _set_gh(forge, monkeypatch, issues, pulls=()):
    """Re-point the fake gh at another payload (same executable)."""
    forge["gh"].write_text(FAKE_GH.format(
        python=sys.executable, record=str(forge["record"]),
        issues=json.dumps(list(issues)), pulls=json.dumps(list(pulls))),
        encoding="utf-8")
    forge["gh"].chmod(forge["gh"].stat().st_mode
                      | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)


def _run(argv):
    from delfin.agent import cli
    return cli.main(argv)


def _drafts(forge):
    if not forge["drafts"].exists():
        return {}
    return {p.name: json.loads(p.read_text(encoding="utf-8"))
            for p in sorted(forge["drafts"].glob("*.json"))}


def _state(forge):
    assert forge["state"].exists(), "the state file was never written"
    return json.loads(forge["state"].read_text(encoding="utf-8"))


# ---- 1. the read asks for open, newest-first, and from the watermark -------

def test_the_first_read_asks_for_open_items_newest_first(forge, capsys):
    """The request a pass builds is bounded and ordered, not the oldest page.

    Fails if the query returns to ``state=all`` or ``direction=asc``: with
    one page of 100, an ascending all-state read of a repository with more
    than 100 issues never contains a new one.
    """
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    paths = [r["argv"][1] for r in _requests(forge["record"])
             if r["argv"][1].startswith("/repos/")]
    issues = [p for p in paths if "/issues?" in p]
    pulls = [p for p in paths if "/pulls?" in p]
    assert issues and pulls, paths
    for path in issues + pulls:
        assert "state=open" in path, path
        assert "direction=desc" in path, path
        assert "direction=asc" not in path, path


def test_a_new_event_is_seen_on_the_next_pass(forge, capsys, monkeypatch):
    """The watermark of pass 1 is the ``since`` of pass 2, so a new item lands.

    This is the defect stated as behaviour: on the base the second read was
    identical to the first, so an issue that appeared between two passes was
    never in the page. Fails if ``last_seen`` is written but not read.
    """
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    first = _state(forge)
    watermark = (first.get("repos") or {}).get("x/y", {}).get("last_seen")
    assert watermark, first        # pass 1 records where it stopped

    forge["record"].unlink()       # only pass 2's requests are examined
    capsys.readouterr()
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    requests = _requests(forge["record"])
    issues = [r["argv"][1] for r in requests if "/issues?" in r["argv"][1]]
    assert issues, requests
    assert all(f"since={watermark}" in path for path in issues), (
        "the second pass did not read from the recorded watermark: ", issues)


# ---- 2. the first pass marks, the next one drafts --------------------------

def test_the_first_pass_marks_existing_events_and_drafts_none(forge, capsys):
    """Nothing predating the watch is drafted; the next new event is.

    Fails if the first pass drafts: on a repository with real history that
    is one agent turn per existing issue before the loop ever returns.
    """
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    out = capsys.readouterr()
    assert "nothing new" in out.out, out.out + out.err
    drafts = _drafts(forge)
    assert drafts, "the existing events were not even recorded as marked"
    assert all(d.get("skipped") and "first pass" in d["skipped"]
               for d in drafts.values()), drafts
    assert all(not d.get("answer") for d in drafts.values()), drafts
    assert "x/y:issue:11" in _state(forge).get("handled", {})

    # The next pass, with one genuinely new event: that one drafts.
    newer = dict(ISSUE_B, number=13, title="A new problem",
                 updated_at="2026-12-05T09:00:00Z")
    _set_gh(forge, monkeypatch=None, issues=[ISSUE_A, ISSUE_B, newer])
    capsys.readouterr()
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    out = capsys.readouterr()
    assert "1 draft(s) queued" in out.out, out.out + out.err
    answered = [d for d in _drafts(forge).values() if d.get("answer")]
    assert len(answered) == 1, sorted(_drafts(forge))
    assert answered[0]["event"]["number"] == 13


# ---- 3. one pass drafts at most max_drafts_per_pass ------------------------

def test_one_pass_drafts_at_most_the_budget(forge, capsys):
    """Three new events, a budget of 1: one turn runs, two wait.

    Fails if the budget is not read: the base drafted every event of a pass
    serially, each a turn of up to 30 minutes.
    """
    _write_settings(forge["settings"], allowlist=["x/y"],
                    clone_root=forge["clones"],
                    extra={"max_drafts_per_pass": 1})
    # The first pass marks the two pre-existing events.
    _run(["forge", "watch", "--once", "--repos", "x/y"])
    capsys.readouterr()

    new = [dict(ISSUE_A, number=n, title=f"new {n}",
                updated_at=f"2026-12-0{n}T09:00:00Z") for n in (21, 22, 23)]
    _set_gh(forge, monkeypatch=None,
            issues=[ISSUE_A, ISSUE_B, *new])
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    out = capsys.readouterr()
    assert "1 draft(s) queued" in out.out, out.out + out.err
    answered = [d for d in _drafts(forge).values() if d.get("answer")]
    assert len(answered) == 1, sorted(d["event"]["id"] for d in answered)
    handled = _state(forge).get("handled", {})
    assert sum(1 for i in handled if int(i.rsplit(":", 1)[1]) >= 21) == 1


def test_the_default_budget_is_five_and_a_bad_value_is_not_zero():
    """The setting's default and its refusal of a nonsense value.

    Fails if the default changes silently, or if ``0``/``"many"`` were taken
    literally — 0 would mean a watcher that drafts nothing for ever, and its
    queue would look like an empty forge rather than a misconfiguration.
    """
    from delfin.agent import forge_watch
    assert forge_watch.DEFAULT_MAX_DRAFTS == 5

    def settings(value):
        return {"agent": {"forge_bot": {"max_drafts_per_pass": value}}}

    assert forge_watch.max_drafts_per_pass(settings(None)) == 5
    assert forge_watch.max_drafts_per_pass(settings("many")) == 5
    assert forge_watch.max_drafts_per_pass(settings(0)) == 5
    assert forge_watch.max_drafts_per_pass(settings(-3)) == 5
    assert forge_watch.max_drafts_per_pass(settings(2)) == 2


# ---- 4. an empty allowlist fails closed ------------------------------------

def test_an_empty_allowlist_refuses_instead_of_watching_everything(
        forge, capsys):
    """No allowlist, no watch: the setting is the boundary, so it separates.

    Fails on the base, where ``if allowed:`` skipped the filter entirely and
    ``--repos x/y`` was watched with no allowlist at all. The message names
    the setting an operator has to write.
    """
    _write_settings(forge["settings"], allowlist=[], clone_root=forge["clones"],
                    extra={})
    code = _run(["forge", "watch", "--once", "--repos", "x/y"])
    captured = capsys.readouterr()
    assert code == 2, "an empty allowlist watched anyway: %s%s" % (
        captured.out, captured.err)
    assert "agent.forge_bot.allowlist" in captured.err, captured.err
    assert _requests(forge["record"]) == [], "a refused pass read the forge"
    assert _drafts(forge) == {}


def test_the_control_an_allowlisted_repo_still_drafts(forge, capsys):
    """The control: with the allowlist written, the same command drafts.

    Fails if the refusal swallowed the working case — a boundary that
    refuses everything proves nothing about a boundary.
    """
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    # First pass marks; add one new event so the control has something to
    # draft without depending on the marking pass.
    capsys.readouterr()
    newer = dict(ISSUE_B, number=31, title="new control event",
                 updated_at="2026-12-05T11:00:00Z")
    _set_gh(forge, monkeypatch=None, issues=[ISSUE_A, ISSUE_B, newer])
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    out = capsys.readouterr()
    assert "1 draft(s) queued" in out.out, out.out + out.err


# ---- 5. a huge body and a malformed entry do not break the pass ------------

def test_a_huge_body_is_cut_before_it_becomes_an_argv(monkeypatch):
    """A body over the argv limit is truncated and says so, in the fence.

    The brief is ONE argv element, and the kernel refuses an argv over
    128 KiB with E2BIG — before the turn starts, and after the event was
    marked handled, so the event was consumed without ever being answered.
    Fails if ``brief`` still passes an unbounded body: 200 000 characters
    here, which no argv can carry.
    """
    from delfin.agent import forge_watch, untrusted
    # No title, so the cut is exactly MAX_BODY_CHARS of body text and the
    # count below is arithmetic, not an approximation.
    event = forge_watch.Event(repo="x/y", kind="issue", number=41,
                              title="", body="Q" * 200_000)
    brief = forge_watch.brief(event)
    assert len(brief) < 128 * 1024, len(brief)
    assert len(brief) < 40_000, "the brief is still far too large: %d" % len(brief)
    inside = untrusted.unwrap(brief)
    assert "cut at" in inside, "the truncation was not said in the text"
    # "Q" occurs nowhere in the note the cut appends.
    assert inside.count("Q") == forge_watch.MAX_BODY_CHARS, inside.count("Q")


def test_the_control_a_short_body_reaches_the_turn_whole():
    """The control: truncation does not shorten an ordinary body."""
    from delfin.agent import forge_watch, untrusted
    body = "A short report. " * 100
    event = forge_watch.Event(repo="x/y", kind="issue", number=42,
                              title="t", body=body)
    inside = untrusted.unwrap(forge_watch.brief(event))
    assert body.strip() in inside
    assert "cut at" not in inside


def test_a_malformed_number_is_skipped_not_raised(forge, capsys, monkeypatch):
    """One entry with a non-integer number does not end the pass.

    ``int(raw.get("number") or 0)`` raised ``ValueError`` out of ``poll``;
    the daemon catches only ``ForgeError``, so one malformed entry in a poll
    answer — which is untrusted text — stopped the loop. Fails if the raise
    comes back: this test would end with the traceback, not a code.
    """
    bad = {"number": "not-a-number", "title": "Broken entry",
           "body": "b", "html_url": "u", "updated_at": "2026-12-05T08:00:00Z"}
    _set_gh(forge, monkeypatch=None, issues=[bad, ISSUE_A])
    code = _run(["forge", "watch", "--once", "--repos", "x/y"])
    captured = capsys.readouterr()
    assert code == 0, captured.out + captured.err
    # The control: the well-formed entry beside it was still read.
    assert "x/y:issue:11" in _state(forge).get("handled", {}), _state(forge)
    assert not any("not-a-number" in str(k) for k in _state(forge)["handled"])


def test_a_space_around_a_comma_does_not_break_the_pass(forge, capsys):
    """``--repos "x/y"`` written with padding is the same repository.

    ``cli_forge._repos`` strips each name, but the pass's own watermark and
    allowlist lookups used the unstripped spelling: the allowlist check
    passed on ``" x/y"`` only after the caller stripped it, and the per-repo
    read map was keyed on the raw list, so a padded name raised ``KeyError``
    out of the pass and the daemon's loop (which catches only ``ForgeError``)
    stopped. Fails if the pass stops reading one normalised list.
    """
    assert _run(["forge", "watch", "--once", "--repos", " x/y "]) == 0
    out = capsys.readouterr()
    assert "nothing new" in out.out, out.out + out.err
    assert "x/y" in _state(forge).get("repos", {}), _state(forge)


# ---- 5. no event is lost (second review of #1053, 2026-12-06) --------------
#
# Each test below is red on f05ee403b, measured: the empty-repository pass
# left no watermark, so the first issue opened afterwards was filed as
# "first pass"; one page of 100 was read and the watermark then moved past
# the items that did not fit; a failed turn marked its event handled; a
# ``--once`` took no pid lock beside a running daemon; a dry run listed
# events a real pass would not draft; a wrong-typed allowlist raised.

def test_the_first_issue_on_an_empty_repository_is_drafted(forge, capsys):
    """Pass 1 sees no open item; an issue opened afterwards is NEW, not backfill."""
    _set_gh(forge, None, issues=[])
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    _set_gh(forge, None, issues=[ISSUE_A])
    assert _run(["forge", "watch", "--once", "--repos", "x/y"]) == 0
    capsys.readouterr()
    answered = [d for d in _drafts(forge).values() if d.get("answer")]
    assert [d["event"]["number"] for d in answered] == [11], _drafts(forge)


PAGED_GH = r'''#!{python}
import json, sys, urllib.parse
items = json.load(open({data!r}))
path = sys.argv[2]
q = dict(urllib.parse.parse_qsl(path.split("?", 1)[1])) if "?" in path else {{}}
if "/issues?" in path:
    sel = [i for i in items if i["updated_at"] >= q.get("since", "")]
    sel.sort(key=lambda i: i["updated_at"], reverse=True)
    per, page = int(q.get("per_page", 30)), int(q.get("page", 1))
    print(json.dumps(sel[(page - 1) * per:page * per]))
else:
    print("[]")
'''


def test_more_than_a_page_between_passes_is_drafted_whole(forge, monkeypatch):
    """150 issues changed between two passes: every one is drafted, none skipped."""
    from delfin.agent import forge_watch
    data = forge["tmp"] / "items.json"
    data.write_text(json.dumps([ISSUE_A]), encoding="utf-8")
    forge["gh"].write_text(PAGED_GH.format(python=sys.executable,
                                           data=str(data)), encoding="utf-8")
    _write_settings(forge["settings"], allowlist=["x/y"],
                    clone_root=forge["clones"],
                    extra={"max_drafts_per_pass": 1000})
    drafted = []
    monkeypatch.setattr(forge_watch, "draft_event", lambda ev, **kw: (
        drafted.append(ev.number),
        forge_watch.Draft(event=ev.as_dict(), answer="x"))[1])
    forge_watch.run_once(["x/y"])             # the first pass marks #11
    new = [{"number": 100 + k, "title": f"n{k}", "body": "b", "html_url": "u",
            "updated_at": f"2026-12-05T{k // 60:02d}:{k % 60:02d}:00Z"}
           for k in range(150)]
    data.write_text(json.dumps([ISSUE_A, *new]), encoding="utf-8")
    for _ in range(3):
        forge_watch.run_once(["x/y"])
    assert sorted(drafted) == [100 + k for k in range(150)], len(drafted)


def _failing_agent(forge):
    _exe(forge["tmp"] / "bin" / "delfin-agent",
         f"#!{sys.executable}\nimport sys\nsys.stderr.write('KIT 503')\n"
         "sys.exit(1)\n")


def test_a_failed_turn_leaves_its_event_for_the_next_pass(forge, capsys):
    """A turn that fails (endpoint 503) is retried, and given up after a cap."""
    from delfin.agent import forge_watch
    _run(["forge", "watch", "--once", "--repos", "x/y"])     # marks 11, 12
    _failing_agent(forge)
    newer = dict(ISSUE_B, number=13, updated_at="2026-12-05T09:00:00Z")
    _set_gh(forge, None, issues=[ISSUE_A, ISSUE_B, newer])
    _run(["forge", "watch", "--once", "--repos", "x/y"])
    st = _state(forge)
    assert "x/y:issue:13" not in st["handled"], "a failed turn consumed it"
    assert st["repos"]["x/y"]["last_seen"] != newer["updated_at"], (
        "the watermark moved past an event that is still to be drafted")
    for _ in range(forge_watch.MAX_ATTEMPTS):
        _run(["forge", "watch", "--once", "--repos", "x/y"])
    capsys.readouterr()
    st = _state(forge)
    assert "x/y:issue:13" in st["handled"], "a failing event is retried forever"
    assert st["attempts"].get("x/y:issue:13") is None


def test_a_once_pass_beside_a_running_watch_drafts_nothing(forge, capsys):
    """``--once`` takes the daemon's pid lock: two passes never draft one event."""
    from delfin.agent import cli_forge
    from delfin.agent.scheduler_daemon import acquire_pid_lock, release_pid_lock
    _run(["forge", "watch", "--once", "--repos", "x/y"])     # marks 11, 12
    newer = dict(ISSUE_B, number=13, updated_at="2026-12-05T09:00:00Z")
    _set_gh(forge, None, issues=[ISSUE_A, ISSUE_B, newer])
    lock = cli_forge._pid_path()
    assert acquire_pid_lock(lock)
    try:
        code = _run(["forge", "watch", "--once", "--repos", "x/y"])
    finally:
        release_pid_lock(lock)
    capsys.readouterr()
    assert code == 3
    assert _requests(forge["tmp"] / "agent.jsonl") == []


def test_a_dry_run_lists_only_what_a_pass_would_draft(forge, capsys):
    """Handled events, the first pass and the budget are what a dry run reports."""
    assert _run(["forge", "watch", "--once", "--dry-run", "--repos", "x/y"]) == 0
    out = capsys.readouterr().out
    assert "would be drafted" not in out, out          # a first pass drafts 0
    _run(["forge", "watch", "--once", "--repos", "x/y"])     # marks 11, 12
    capsys.readouterr()
    assert _run(["forge", "watch", "--once", "--dry-run", "--repos", "x/y"]) == 0
    out = capsys.readouterr().out
    assert "would be drafted" not in out, out          # 11, 12 are handled
    _write_settings(forge["settings"], allowlist=["x/y"],
                    clone_root=forge["clones"],
                    extra={"max_drafts_per_pass": 1})
    new = [dict(ISSUE_B, number=n, updated_at=f"2026-12-05T0{n - 20}:00:00Z")
           for n in (21, 22)]
    _set_gh(forge, None, issues=[ISSUE_A, ISSUE_B, *new])
    assert _run(["forge", "watch", "--once", "--dry-run", "--repos", "x/y"]) == 0
    out = capsys.readouterr().out
    assert "1 event(s) would be drafted" in out, out


@pytest.mark.parametrize("value", [123, True, 1.5, {"x/y": False}])
def test_an_allowlist_of_the_wrong_type_refuses(forge, capsys, value):
    """Not a list or a comma string: no repository is allowed, and no traceback."""
    from delfin import user_settings
    user_settings.save_settings({"agent": {"forge_bot": {
        "allowlist": value, "clone_root": str(forge["clones"])}}},
        forge["settings"])
    code = _run(["forge", "watch", "--once", "--repos", "x/y"])
    capsys.readouterr()
    assert code == 2
    assert _requests(forge["record"]) == []


def test_an_empty_dot_git_is_not_a_clone(tmp_path):
    """A clone root entry whose .git git cannot use is not a clone."""
    from delfin.agent import forge_watch
    (tmp_path / "x" / "y" / ".git").mkdir(parents=True)
    settings = {"agent": {"forge_bot": {"clone_root": str(tmp_path)}}}
    assert forge_watch.clone_for("x/y", settings) is None
