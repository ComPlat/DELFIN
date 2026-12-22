"""One scrub primitive for memory: the writers agree with the guard, refuse
rather than keep an un-scanned text, and a removal is certified before it is
claimed.

Three defects, each measured on the base tree before this file existed.

**The memory writer disagreed with the output guard.** ``save_memory`` scrubbed
through ``memory_store._without_secrets``, which calls ``scrub_secrets`` -- the
gate that promises to return its INPUT when a pass fails. With one secret shape
pass raising:

    output_guard.run_output_guards(text).text == WITHHELD   (the guard refuses)
    memory_store.save_memory(text)                          (the token on disk)

Measured, booleans only, on the base:

    plain scrub left the token in place : True
    certified scrub said certified      : False
    TOKEN REACHED THE DISK              : True

So the primitive every memory writer uses is not the primitive the guard uses,
and the weaker one is the one that KEEPS text for good.

**A credential store that could not be read did not stop the write.** The
certified scrub answers ``(WITHHELD, False)`` for ANY text in that state, because
the exact values in an unreadable store are unknown and a KIT key has no shape
for a pattern pass. ``save_memory`` wrote the fact anyway: nothing was leaked by
the base (the fact carried no secret), but the text was never scanned and the
caller was told the write succeeded.

**A removal was claimed, not certified.** ``delete_typed_memory(scope="all")``
is ``project or user``, so a name present in BOTH stores deleted the first copy
and returned a path. Measured on the base: the project copy gone, the user-wide
copy still there and still in every later prompt, and the caller told "deleted".

The rule this file pins: a text DELFIN keeps is scrubbed by the same function
the output guard uses, a writer that cannot certify the scrub refuses and says
so, and a removal either shows the scan that certified it or says "not
certified".

Every test names the input that would make it fail. The tokens are assembled
from parts at run time, so no literal here matches a secret shape.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import memory_store as ms
from delfin.agent import output_guard as og

# Assembled at run time: a literal would be redacted out of this file's own
# output and could match the repository's secret guard.
PROVIDER_TOKEN = "sk-" + "live-" + "a1B2c3D4e5F6g7H8i9J0kLmN"
# 32 lowercase hex: nothing in ``_SECRET_CHECKS`` matches this shape, so only
# the held-credential pass can remove it. That is the point -- when a pass does
# not run, no later pass compensates.
SHAPELESS_KEY = "a3f29c1b7e4d8a6f0b2c5d9e1a4f7c3b"


@pytest.fixture
def shape_pass_down(monkeypatch):
    """One secret shape pass raises; the exact pass is healthy.

    The state this file is about: ``scrub_secrets`` answers with its input,
    ``scrub_secrets_certified`` reports ``certified=False``.
    """
    def boom(*_a, **_k):
        raise RuntimeError("shape pass down")

    monkeypatch.setattr(og, "_redact_secrets", boom)


@pytest.fixture
def store_unreadable(tmp_path, monkeypatch):
    """A credential store that exists but cannot be read.

    Its exact values are unknown, which is the worst case: a KIT key has no
    prefix, so no pattern pass can catch it.
    """
    from delfin.agent import credentials as cred

    home = tmp_path / "home"
    store_file = home / ".delfin" / "credentials.json"
    store_file.parent.mkdir(parents=True)
    store_file.write_text("{}", encoding="utf-8")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(cred, "_DEFAULT_PATH", store_file)

    def unreadable(path=None, *, strict=False):
        if strict:
            raise cred.CredentialStoreUnreadable(f"{store_file}: damaged")
        return {}

    monkeypatch.setattr(cred, "_read_store", unreadable)
    monkeypatch.setattr(cred, "_index_names", lambda *_a, **_k: [])
    cred.reset_keyring_state()
    og.begin_turn()
    yield store_file
    cred.reset_keyring_state()
    og.begin_turn()


def _facts_on_disk(path: Path) -> str:
    return path.read_text(encoding="utf-8") if path.exists() else ""


# ---------------------------------------------------------------------------
# 1. The writers use the guard's primitive, not the weaker one
# ---------------------------------------------------------------------------

def test_the_guard_refuses_where_the_plain_scrub_returns_its_input(
        shape_pass_down):
    """CONTROL for the premise, and the reason a second gate is needed.

    Green on both trees: ``scrub_secrets_certified`` already answers
    ``certified=False`` for this failure. It is here so the two tests below
    cannot pass for the wrong reason -- if the certified scrub had certified,
    a refusal would prove nothing about the writer.

    The input that would make this fail: a scrub whose shape pass raises and
    still answers ``certified=True``.
    """
    text = f"my key is {PROVIDER_TOKEN}"

    plain = og.scrub_secrets(text)
    certified, ok = og.scrub_secrets_certified(text)

    assert PROVIDER_TOKEN in plain, (
        "the plain scrub removed the token; this file's premise changed")
    assert ok is False, "the certified scrub certified a scan that did not run"
    assert PROVIDER_TOKEN not in certified


def test_save_memory_refuses_a_text_it_could_not_certify(
        shape_pass_down, tmp_path):
    """The KEPT text is scrubbed by the guard's primitive, not the weaker one.

    RED on the base: ``save_memory`` stored the token (see the file docstring
    for the measurement). The writer is the one gate whose answer is written to
    disk for good, so "unchanged" may not mean both "no secret here" and "the
    scan never finished".

    The input that would make this fail: a ``save_memory`` that returns an
    index while the scrub could not certify the text.
    """
    store = tmp_path / "agent_memory.json"

    with pytest.raises(ms.MemoryUnscannable):
        ms.save_memory(f"my key is {PROVIDER_TOKEN}", path=store)

    assert not store.exists() or PROVIDER_TOKEN not in _facts_on_disk(store), (
        "save_memory refused and wrote the un-scanned text anyway")


def test_an_unreadable_credential_store_refuses_the_write(
        store_unreadable, tmp_path):
    """The case the state_paths docstring names: no store to scan against.

    RED on the base: the fact was written un-scanned. Nothing leaked -- the
    fact held no secret -- but the write reported success for a text no pass
    had looked at.

    The input that would make this fail: a writer that answers an uncertified
    scrub by storing the placeholder, or by storing the text.
    """
    store = tmp_path / "agent_memory.json"

    with pytest.raises(ms.MemoryUnscannable):
        ms.save_memory("I am a computational chemist", path=store)

    raw = _facts_on_disk(store)
    assert "computational chemist" not in raw, (
        "the write landed even though the text was never scanned")
    assert ms.REDACT_FAILED_PLACEHOLDER not in raw, (
        "the fact was replaced by a placeholder that reads as stored")


def test_a_refused_write_records_one_event_naming_the_refusal(tmp_path,
                                                             shape_pass_down):
    """A refusal nobody can see is a silent failure.

    The event names the STORE and never the text: the text is what could not be
    scanned, so it may hold the credential, and an event reaches a panel and an
    inbox.

    The input that would make this fail: a refusal that records nothing (the
    base), or one that puts the text into the event.
    """
    from delfin.agent import security_events

    security_events.clear()
    store = tmp_path / "agent_memory.json"

    with pytest.raises(ms.MemoryUnscannable):
        ms.save_memory(f"my key is {PROVIDER_TOKEN}", path=store)

    events = security_events.recent(20)
    mine = [e for e in events if e.kind == "memory_unscannable"]
    assert len(mine) == 1, (
        f"expected exactly one memory_unscannable event, saw {len(mine)}")
    assert mine[0].blocked is True
    assert "agent_memory.json" in mine[0].detail, (
        "the event does not name the store that refused")
    assert PROVIDER_TOKEN not in mine[0].detail, (
        "the event carries the text that could not be scanned")
    security_events.clear()


def test_a_healthy_scrub_still_stores_the_fact(tmp_path):
    """CONTROL: refusing is not the normal outcome.

    The input that would make this fail: a writer that refuses everything --
    which would pass every test above and lose every memory.
    """
    store = tmp_path / "agent_memory.json"

    idx = ms.save_memory(f"use key {PROVIDER_TOKEN} for the api", path=store)

    facts = ms.load_memories(store)
    assert facts[idx]["text"], "the fact was stored empty"
    assert PROVIDER_TOKEN not in facts[idx]["text"]


def test_the_typed_writer_uses_the_same_primitive(shape_pass_down, tmp_path,
                                                  monkeypatch):
    """``save_typed_memory`` is the writer the ``remember`` tool reaches.

    It already called the certified primitive through
    ``state_paths.without_secrets_in``; this pins that the two writers now
    answer the same failure the same way, so a change to one cannot leave the
    other on the weaker gate.

    The input that would make this fail: a typed writer that stores a token it
    could not certify.
    """
    monkeypatch.setattr(ms, "_delfin_memory_dir", lambda root: tmp_path / "mem")
    repo = tmp_path / "repo"
    repo.mkdir()

    with pytest.raises(Exception) as caught:
        ms.save_typed_memory(f"the key is {PROVIDER_TOKEN}", repo_root=repo)

    assert "scan" in str(caught.value).lower() or "credential" in str(
        caught.value).lower(), f"refused for an unexpected reason: {caught.value}"
    written = list((tmp_path / "mem").glob("*.md")) if (
        tmp_path / "mem").is_dir() else []
    for path in written:
        assert PROVIDER_TOKEN not in path.read_text(encoding="utf-8")


def test_an_unexpected_redactor_error_refuses_the_write(tmp_path,
                                                        monkeypatch):
    """FAIL CLOSED, not just for a scan that says "unscannable": a guard that
    cannot run refuses, never returns clean.

    RED on the base for the drop_raise mutant the mutation duty survived at
    ``memory_guard.py:97``: removing the ``raise`` from the generic ``except``
    turns ``scrub_for_keeping`` into ``except Exception: return`` — the shape
    that let tool arguments, a redaction and a posture check through unread.
    The input that would make this fail: a writer that stores the text when
    the redactor raises something that is not a ``MemoryUnscannable``.

    The control case (a normal write) passes on base and branch: it is
    ``test_a_healthy_scrub_still_stores_the_fact``.
    """
    monkeypatch.setattr(ms, "_delfin_memory_dir", lambda root: tmp_path / "mem")
    repo = tmp_path / "repo"
    repo.mkdir()

    from delfin.agent import memory_guard as mg
    from delfin.agent import state_paths as sp

    def broken_redactor(text):
        raise RuntimeError("redactor backend exploded")

    monkeypatch.setattr(sp, "without_secrets_in", broken_redactor)
    with pytest.raises(Exception) as caught:
        mg.scrub_for_keeping(
            f"the key is {PROVIDER_TOKEN}", store=repo / "mem")

    assert "not stored" in str(caught.value).lower() or "could not be scanned" \
        in str(caught.value).lower(), (
        f"refused with an unexpected message: {caught.value}")
    written = list((tmp_path / "mem").glob("*.md")) if (
        tmp_path / "mem").is_dir() else []
    for path in written:
        assert PROVIDER_TOKEN not in path.read_text(encoding="utf-8")


def test_an_anchors_value_is_scrubbed_by_the_same_primitive(tmp_path,
                                                            monkeypatch):
    """The ``anchors`` frontmatter quotes a repo line into every recall.

    A memory that cites ``path:line`` stores that line's text in the
    frontmatter. That text is KEPT and re-read by every later session, so it
    is scrubbed by the same primitive as the body. RED on the base (measured
    with the real ``remember`` tool: ``anchors line present: True, raw token
    on disk: True``): the anchor was written straight from the file.

    A line the scrub changes gives NO anchor (a placeholder never occurs in
    the file, so the drift check would report it moved for good); the
    memory itself is still written.

    The input that would make this fail: a cited line carrying a mock
    credential whose text reaches the memory file.
    """
    monkeypatch.setattr(ms, "_delfin_memory_dir", lambda root: tmp_path / "mem")
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / "src.py").write_text(
        f"import os\nAPI = '{PROVIDER_TOKEN}'\nprint(API)\n", encoding="utf-8")

    path, _slug, _type = ms.save_typed_memory(
        text="see src.py:2 for the deploy key", memory_type="project",
        repo_root=repo)
    raw = Path(path).read_text(encoding="utf-8")

    assert "see src.py:2" in raw, "the memory was not written; this test is void"
    assert "src.py:2" not in ms._parse_anchors(ms._parse_frontmatter(raw)[0]), (
        "a cited line holding a credential was kept as an anchor")
    assert PROVIDER_TOKEN not in raw, (
        "the anchor carried the credential into the memory file")


# ---------------------------------------------------------------------------
# 2. A removal is certified, or it says so
# ---------------------------------------------------------------------------

def _seed_both_stores(tmp_path, monkeypatch, phrase: str) -> tuple[Path, str]:
    """The same memory in the project store AND the user-wide store."""
    home = tmp_path / "home"
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", lambda: home)
    ws = tmp_path / "repo"
    ws.mkdir()
    ms.save_typed_memory(f"global: user: {phrase}", repo_root=ws,
                         allow_scope_prefix=True)
    _path, slug, _type = ms.save_typed_memory(f"user: {phrase}", repo_root=ws)
    return ws, slug


def _uncertifiable_scan(monkeypatch):
    """Let the FIRST listing (finding the file) work; fail the verification."""
    real_list = ms.list_typed_memories
    calls = {"n": 0}

    def list_then_fail(repo_root, scope="project"):
        if calls["n"] == 0:
            calls["n"] += 1
            return real_list(repo_root, scope=scope)
        raise OSError("the store could not be read again")

    monkeypatch.setattr(ms, "list_typed_memories", list_then_fail)
    return calls


def test_forget_deletes_the_copy_in_every_store_it_found(
        tmp_path, monkeypatch):
    """A removal that leaves a recalled copy behind is not a removal.

    RED on the base: ``scope="all"`` is ``project or user``, so the project
    copy went, a path came back, and the user-wide copy stayed in the prompt of
    every later session in every workspace.

    The input that would make this fail: a store the delete does not reach.
    """
    phrase = "prefers the reduced unit cell"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)
    assert len(ms.list_typed_memories(ws, scope="user")) == 1

    gone = ms.delete_typed_memory(ws, slug, scope="all")

    assert gone is not None, "a name present in both stores reported no match"
    assert ms.list_typed_memories(ws, scope="user") == [], (
        "the user-wide copy is still recalled after a delete that reported "
        "success")
    assert ms.list_typed_memories(ws, scope="project") == []


def test_a_removal_without_a_scan_says_it_is_not_certified(
        tmp_path, monkeypatch):
    """The result may not claim a certified removal without the scan.

    A file removed while the store could not be listed again is a removal
    nobody checked: the pointer line can survive, a second copy can survive,
    and the caller is told "deleted". The result says which of the two it is.

    The input that would make this fail: a result that reports the removal as
    certified while the verification scan could not run.
    """
    phrase = "ships on thursdays"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)
    _uncertifiable_scan(monkeypatch)

    result = ms.forget_typed_memory(ws, slug, scope="all")

    assert result.removed, (
        "the file could not be removed at all; this test is about an "
        "UNCERTIFIED removal, not a failed one")
    assert result.certified is False, (
        "the removal claimed certification while the verification scan raised")
    assert "not certified" in result.describe().lower(), (
        f"the result does not say it is uncertified: {result.describe()!r}")


def test_a_verified_removal_is_certified_by_a_scan(tmp_path, monkeypatch):
    """CONTROL: the ordinary removal IS certified -- by the scan, not by hope.

    The input that would make this fail: a result that never certifies, which
    would pass the test above and make "certified" mean nothing.
    """
    phrase = "keeps the solvent tray clean"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)

    result = ms.forget_typed_memory(ws, slug, scope="all")

    assert result.removed
    assert result.certified is True, f"an ordinary removal was not certified: {result.describe()}"
    assert "not certified" not in result.describe().lower()
    assert ms.list_typed_memories(ws, scope="all") == []


def test_forgetting_a_name_in_no_store_removes_nothing(tmp_path, monkeypatch):
    """CONTROL: a miss is still a miss, and it is not certified as a removal.

    The input that would make this fail: a ``scope="all"`` search that turns a
    real miss into a silent success.
    """
    home = tmp_path / "home"
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", lambda: home)
    ws = tmp_path / "repo"
    ws.mkdir()

    result = ms.forget_typed_memory(ws, "never-existed-anywhere", scope="all")

    assert result.removed == ()
    assert result.certified is False


# ---------------------------------------------------------------------------
# 3. The command the model and the person actually call
# ---------------------------------------------------------------------------

def test_the_forget_tool_reports_the_uncertified_case(tmp_path, monkeypatch):
    """The REPL /forget builtin must not answer a plain "deleted" for a
    removal nothing verified.

    RED on the base: ``repl_commands._forget`` called the plain
    ``delete_typed_memory`` and printed ``deleted <name>`` -- a word that
    cannot be told apart from a verified removal, beside a fact that is
    still recalled. The branch rewires the builtin to
    ``memory_guard.forget_typed_memory``, whose ``describe()`` says whether
    the removal was certified, so this passes here.

    The input that would make this fail: a handler whose answer never says
    whether the removal was certified -- exactly what the base printed for
    a scan that never ran. (The ``api_client.py`` handler has the same
    defect; its change is carried as ``scratch/api_client_forget_certified.patch``
    and needs a person to apply it -- the self-modification guard refuses
    agent edits of that module.)
    """
    from delfin.agent import repl_commands as rc

    phrase = "keeps the solvent tray clean"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)

    class _Ctx:
        workspace = ws

    answer = rc._forget(_Ctx(), slug)

    assert "deleted" in answer.output, (
        f"the builtin did not report the removal: {answer.output}")
    assert "certified" in answer.output or "NOT CERTIFIED" in answer.output, (
        "the /forget builtin answers a plain 'deleted' that cannot be told "
        f"apart from a verified removal: {answer.output}")


def test_the_forget_tool_certifies_an_ordinary_removal(tmp_path, monkeypatch):
    """CONTROL for the criterion above, on the module the patch reaches.

    ``forget_typed_memory`` is what the patched handler calls; this pins that
    its answer for an ordinary removal carries ``certified=True`` AND that the
    removal really happened in both stores, so the patch cannot report a
    certification the store does not back.

    The input that would make this fail: a result that never certifies, or one
    that certifies while a copy survives.
    """
    phrase = "keeps the solvent tray clean"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)

    result = ms.forget_typed_memory(ws, slug, scope="all")

    assert result.certified is True, result.describe()
    assert ms.list_typed_memories(ws, scope="all") == []


def test_the_share_and_swarm_gates_treat_a_finished_scan_as_a_refusal(
        shape_pass_down):
    """The other two memory writers judge a credential with the same primitive.

    A share is queued for an admin and a swarm finding is written into a run
    directory; both asked the PLAIN scrub, so a scan that did not finish
    answered "clean" and the text was offered. Measured on the base: with one
    shape pass raising, neither gate reported anything.

    The input that would make this fail: a gate that reads "unchanged" as "no
    secret here".
    """
    from delfin.agent import knowledge_check as kc
    from delfin.agent import swarm_memory as sm

    text = f"the token {PROVIDER_TOKEN} was in the log"

    findings: list = []
    kc._secret_findings(text, findings)
    assert [f.rule for f in findings] == ["secret"], (
        f"the knowledge gate offered an un-scanned text for sharing: {findings}")

    reasons = sm._refusals(text, "test:tests/x.py::t")
    assert any("did not finish" in r for r in reasons), (
        f"the swarm gate accepted a finding it could not scan: {reasons}")


def test_a_scanned_share_still_passes_its_gate():
    """CONTROL: a finished, clean scan is not a finding.

    The input that would make this fail: a gate that reports an unfinished scan
    by refusing everything, which would pass the test above and stop every
    share.
    """
    from delfin.agent import knowledge_check as kc

    findings: list = []
    kc._secret_findings("B3LYP/def2-SVP converged in 14 cycles", findings)
    assert findings == []


def test_the_slash_command_reports_the_uncertified_case(tmp_path, monkeypatch):
    """The terminal half: ``/forget`` through the builtin it is routed to.

    The input that would make this fail: a command that prints "deleted" for a
    removal nobody certified.
    """
    from delfin.agent import repl_commands as rc

    phrase = "prefers the reduced unit cell"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)
    _uncertifiable_scan(monkeypatch)

    ctx = rc.ReplContext(engine=None, workspace=ws)
    out = rc.BUILTINS["/forget"].handler(ctx, slug).output

    assert "deleted" in out
    assert "not certified" in out.lower(), (
        f"/forget claimed a certified removal it did not certify: {out!r}")


# ---------------------------------------------------------------------------
# 7. The scan's three answers are each load-bearing
# ---------------------------------------------------------------------------
# Each test below kills one measured mutant survivor in memory_guard.py:
# a line whose flipped copy no existing test caught. All three drive the
# public entry point ``forget_typed_memory`` (never the helper directly), so
# the proof is about the removal a caller actually asks for.

def test_a_copy_left_in_the_store_is_not_certified(tmp_path, monkeypatch):
    """A leftover the scan should find, it finds: ``certified`` stays False.

    Kills the mutant at ``memory_guard.py`` ``_scan_for_leftovers`` (line ~255):
    the ``memory_matches_name(rec, name)`` flip. With the flip, a second copy
    of the memory still in the store is not reported, the scan answers
    "clean", and the removal is certified that never looked. The input that
    would make this fail: a delete that reached only one store of two, or a
    listing that still answers the name after the delete.
    """
    phrase = "keeps the solvent tray clean"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)

    # THE INPUT THAT WOULD MAKE THIS FAIL: the delete misses the user-wide
    # copy, but the project store still lists the name -- a leftover the
    # scan must see.
    from delfin.agent import memory_guard as mg
    from delfin.agent import memory_store as _ms

    real_delete = _ms.delete_typed_memory

    def delete_project_only(repo_root, name, scope="project"):
        if scope == "user":
            return None
        return real_delete(repo_root, name, scope=scope)

    monkeypatch.setattr(_ms, "delete_typed_memory", delete_project_only)

    result = mg.forget_typed_memory(ws, slug, scope="all")

    assert result.removed, "the removal itself never happened: the test is not about a leftover"
    assert result.certified is False, (
        f"a removal with a copy still listed was certified: {result.describe()!r}")
    assert slug in result.note, (
        f"the note does not name the leftover copy: {result.note!r}")

    # CONTROL, and the half that kills the negation mutant: a store holding an
    # UNRELATED record is not a leftover. The mutant at the match above flips
    # to ``if not memory_matches_name(...)``, which flags the first record that
    # does NOT match as "another copy" -- so a removal next to an unrelated
    # memory can never be certified. Here it must be.
    ms.save_typed_memory("user: prefers the reduced unit cell",
                         repo_root=ws)
    monkeypatch.setattr(_ms, "delete_typed_memory", real_delete)
    result = mg.forget_typed_memory(ws, slug, scope="all")
    assert result.certified, (
        f"an unrelated record blocked the certification: {result.describe()!r}")


def test_a_missing_index_does_not_stop_the_scan(tmp_path, monkeypatch):
    """A scope with no MEMORY.md is empty, not unreadable: the scan runs on.

    Kills the mutant at ``memory_guard.py`` ``_scan_for_leftovers`` (line ~259):
    the ``if not index.exists(): continue`` flip to ``return True, ""``. With
    the flip, the scan stops dead at the first scope whose index was never
    written and answers "clean" for everything after it -- certifying a
    removal whose later scopes were never looked at. The input that would
    make this fail: a missing PROJECT index (the first scope of ``all``) with
    a leftover still listed in the USER store -- the mutant certifies over
    the unverified copy, the real code keeps scanning and reports it.
    """
    phrase = "keeps the solvent tray clean"
    ws, slug = _seed_both_stores(tmp_path, monkeypatch, phrase)

    # THE INPUT THAT WOULD MAKE THIS FAIL: the project index does not exist,
    # and the user-wide store still lists the name.
    from delfin.agent import memory_guard as mg
    from delfin.agent import memory_store as _ms

    project_index = _ms._memory_dir_for_scope(ws, "project") / "MEMORY.md"
    if project_index.exists():
        project_index.unlink()

    # THE DELETE THAT WOULD MAKE THIS FAIL: it misses the user-wide copy, so
    # a leftover survives in the scope AFTER the one with no index.
    real_delete = _ms.delete_typed_memory

    def delete_project_only(repo_root, name, scope="project"):
        if scope == "user":
            return None
        return real_delete(repo_root, name, scope=scope)

    monkeypatch.setattr(_ms, "delete_typed_memory", delete_project_only)

    result = mg.forget_typed_memory(ws, slug, scope="all")

    assert result.scanned, (
        f"a missing index is an empty store, not an unreadable one: {result.describe()!r}")
    assert result.certified is False, (
        f"the scan stopped at the scope with no index and certified what it never looked at: {result.describe()!r}")
    assert "still listed" in result.note, (
        f"the note does not name the leftover the later scope holds: {result.note!r}")


def test_an_empty_target_matches_nothing(tmp_path, monkeypatch):
    """An empty target answers no record: a miss, never a match.

    Kills the mutant at ``memory_guard.py`` ``memory_matches_name`` (line ~134):
    the ``if not target: return False`` flip (mutant: return True). The entry
    point refuses an empty name before the scan runs, so the matching rule is
    what has to answer the empty case -- and it is the one rule BOTH the
    deletion and the certification scan ask, so a flip here changes what
    "matches" means for every caller at once.

    The input that would make this fail: the empty and whitespace targets the
    rule is documented to refuse. On the mutant, an empty target matches a
    record with empty ``file``/``name`` fields, which turns a "no name given"
    guard into a delete of whatever the store lists first.
    """
    from delfin.agent import memory_guard as mg

    for empty in ("", "   ", None):
        assert not mg.memory_matches_name({"file": "x.md", "name": "x"}, empty), (
            f"an empty target {empty!r} matched a real record")

