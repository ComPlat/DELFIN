"""The atomic state writers all route through the one keeper.

The 2026-12-20 duplication audit (finding #1) counted a temp-file-then-rename
writer in every store that cared about tearing. ``delfin/agent/state_file.py``
was already the named keeper and already claimed to be the only one; this
file pins that the claim became true for the forks the package merged, and
that each deliberate extra the forks carried (0600 after rename, preserving
a restored file's own permission bits, leaving a dropped record dropped,
each store's exact on-disk JSON shape) still holds at the call site.

Red on origin/main for the reason each test names:
* the delegation tests are red because on main those functions build the
  temp file and the rename themselves (mkstemp/os.replace in their body)
  and never name the keeper;
* ``preserve_mode``/``require_existing``/``mode_best_effort`` are red on
  main because the keeper has no such parameters (TypeError);
* the docstring test is red because main states "The one temp-file-then-rename
  in the code base" while the forks beside it were still hand-rolled.

Controls (green on both): the behaviour pins -- a failed rename leaves the
old file and no debris, the mode outcomes -- prove the keeper is not a stub:
the delegation test says the call ARRIVES here, these say what it must DO.
"""
from __future__ import annotations

import ast
import inspect
import json
import os
import stat

import pytest

from delfin.agent import state_file


#: Functions whose whole job is an atomic write and which must now delegate
#: to the keeper: (module, function-or-method, keeper attribute it must call).
DELEGATING = [
    ("delfin.agent.memory_store", "_atomic_write", "write_bytes_atomic"),
    ("delfin.agent.change_journal", "_atomic_write", "write_bytes_atomic"),
    ("delfin.agent.change_journal", "_atomic_restore", "write_bytes_atomic"),
    ("delfin.agent.change_journal", "_atomic_write_bytes",
     "write_bytes_atomic"),
    ("delfin.agent.change_journal", "_atomic_restore_bytes",
     "write_bytes_atomic"),
    ("delfin.agent.pending_changes", "_atomic_write", "write_bytes_atomic"),
    ("delfin.agent.pending_changes", "_atomic_write_workspace",
     "write_bytes_atomic"),
    ("delfin.agent.session_store", "_atomic_write_text", "write_bytes_atomic"),
    ("delfin.dashboard.reaction_graph", "save", "write_json_atomic"),
    ("delfin.dashboard.session", "write_record", "write_json_atomic"),
    ("delfin.dashboard.session", "refresh_record", "write_json_atomic"),
    ("delfin.dashboard.login_session", "Sessions._save", "write_json_atomic"),
    ("delfin.remote.jobs", "_pending_locked", "write_json_atomic"),
    ("delfin.remote.watch", "_save", "write_json_atomic"),
    ("delfin.messenger.store", "_write", "write_json_atomic"),
    ("delfin.tools.chain_index", "_rewrite", "write_bytes_atomic"),
]

#: The stores the audit counted keep their exact on-disk shape; the
#: behaviour pins below compare bytes for reaction_graph, messenger and
#: chain_index (the three whose bytes other tools read or checksum).


# ---------------------------------------------------------------------------
# The keeper's own new flags (red on main: the parameters do not exist)
# ---------------------------------------------------------------------------

def test_write_bytes_atomic_preserve_mode_keeps_the_destination_bits(tmp_path):
    """A restored user file keeps 0644 instead of silently becoming 0600
    (the change_journal/pending_changes restore sites' deliberate extra)."""
    p = tmp_path / "user.py"
    p.write_text("old\n")
    os.chmod(p, 0o644)
    state_file.write_bytes_atomic(p, b"new\n", preserve_mode=True)
    assert p.read_text() == "new\n"
    assert stat.S_IMODE(p.stat().st_mode) == 0o644


def test_write_bytes_atomic_preserve_mode_falls_back_to_mode_when_new(tmp_path):
    """A destination that does not exist yet gets *mode* -- the
    pending_changes workspace writer's default_mode for a new file."""
    p = tmp_path / "fresh.txt"
    state_file.write_bytes_atomic(p, b"x\n", mode=0o644, preserve_mode=True)
    assert stat.S_IMODE(p.stat().st_mode) == 0o644


def test_write_bytes_atomic_preserve_mode_keeps_group_write(tmp_path):
    """A file in a shared group directory (0664) stays group-writable: the
    preserved-mode cap removes only world write and the special bits."""
    p = tmp_path / "shared.inp"
    p.write_text("old\n")
    os.chmod(p, 0o664)
    state_file.write_bytes_atomic(p, b"new\n", preserve_mode=True)
    assert stat.S_IMODE(p.stat().st_mode) == 0o664


def test_write_bytes_atomic_preserve_mode_drops_world_write_and_says_so(
        tmp_path, caplog):
    """A world-writable or setuid destination is not recreated that way;
    every read bit survives and the narrowing is logged."""
    import logging
    for before, after in ((0o666, 0o664), (0o4755, 0o755), (0o2777, 0o775)):
        p = tmp_path / f"f{before:o}"
        p.write_text("old\n")
        os.chmod(p, before)
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger=state_file.__name__):
            state_file.write_bytes_atomic(p, b"new\n", preserve_mode=True,
                                          mode_best_effort=True)
        assert p.read_text() == "new\n"
        assert stat.S_IMODE(p.stat().st_mode) == after, oct(before)
        assert any(f"{before:o}" in r.getMessage() for r in caplog.records)


def test_write_bytes_atomic_new_file_mode_never_grants_write_to_others(
        tmp_path):
    """The *mode* of a new file is capped at 0755: a caller passing a
    group/world-writable mode still gets a file only its owner can change;
    0600 and 0644, the modes the callers pass, are unchanged."""
    for mode, want in ((0o600, 0o600), (0o644, 0o644), (0o666, 0o644),
                       (0o4777, 0o755)):
        for best_effort in (False, True):
            p = tmp_path / f"n{mode:o}{best_effort}"
            state_file.write_bytes_atomic(p, b"x\n", mode=mode,
                                          mode_best_effort=best_effort)
            assert stat.S_IMODE(p.stat().st_mode) == want, (oct(mode),
                                                            best_effort)


def test_write_bytes_atomic_require_existing_leaves_a_dropped_file_dropped(tmp_path):
    """refresh_record's check: renamed only while the destination exists;
    the return says whether the rename happened."""
    gone = tmp_path / "record.json"
    assert state_file.write_bytes_atomic(
        gone, b"{}", require_existing=True) is False
    assert not gone.exists(), "a renewal must not resurrect a dropped record"
    here = tmp_path / "kept.json"
    here.write_text("old")
    assert state_file.write_bytes_atomic(
        here, b"new", require_existing=True) is True
    assert here.read_text() == "new"
    assert not [q for q in tmp_path.iterdir()
                if q.name != here.name], "no debris from the skipped rename"


def test_write_bytes_atomic_mode_best_effort_survives_a_refused_chmod(tmp_path,
                                                                      monkeypatch):
    """The session record's belt-and-braces: a filesystem that refuses chmod
    still gets the record, because mkstemp already created it 0600."""
    seen = {}

    def boom(path, mode, *a, **k):
        seen["attempted"] = True
        raise OSError("no chmod here")

    target = tmp_path / "rec.json"
    monkeypatch.setattr(state_file.os, "chmod", boom)
    state_file.write_bytes_atomic(target, b"{}", mode_best_effort=True)
    assert seen.get("attempted"), "the best-effort chmod must still be tried"
    assert target.exists() and target.read_bytes() == b"{}"
    assert stat.S_IMODE(target.stat().st_mode) == 0o600, \
        "mkstemp's own 0600 is what the record keeps"
    # Control inside the same test, same refused chmod: without the flag the
    # chmod stays fatal, which is what keeps a secret store from ever
    # landing world-readable. (monkeypatch undoes itself at test end.)
    with pytest.raises(OSError):
        state_file.write_bytes_atomic(tmp_path / "other.json", b"{}")
    assert not (tmp_path / "other.json").exists()


def test_write_json_atomic_passes_the_flags_through(tmp_path):
    """The JSON keeper forwards preserve_mode/require_existing (its return
    tells a renewal caller whether the rename happened)."""
    p = tmp_path / "s.json"
    p.write_text("{}")
    os.chmod(p, 0o640)
    assert state_file.write_json_atomic(p, {"a": 1}, preserve_mode=True) is True
    assert stat.S_IMODE(p.stat().st_mode) == 0o640
    assert state_file.write_json_atomic(
        tmp_path / "absent.json", {"a": 1}, require_existing=True) is False


def test_keeper_docstring_claim_corrected():
    """Main's docstring claimed "The one temp-file-then-rename in the code
    base" while a dozen forks beside it were hand-rolled; the claim was
    already false and had to be corrected in the same change that merges
    them."""
    doc = inspect.getsource(state_file.write_bytes_atomic)
    assert "one temp-file-then-rename in the code base" not in doc
    assert "keeper" in doc.lower()


# ---------------------------------------------------------------------------
# Delegation: every fork the package names now ARRIVES at the keeper
# (red on main: those bodies build mkstemp + os.replace themselves)
# ---------------------------------------------------------------------------

#: The deliberate extra each call site must pass to the keeper (keyword ->
#: required constant value, or "any" for a computed value). Asserted on the
#: AST: dropping or flipping a migrated caller's flag -- the behaviour the
#: audit said must not be lost -- fails the delegation test even though the
#: bytes one payload happens to write may look the same.
CALL_FLAGS = {
    ("delfin.agent.memory_store", "_atomic_write"):
        {"mode_best_effort": True, "chmod_after": 0o600},
    ("delfin.agent.change_journal", "_atomic_write"):
        {"mode_best_effort": True, "chmod_after": 0o600},
    ("delfin.agent.change_journal", "_atomic_restore"):
        {"preserve_mode": True, "mode_best_effort": True},
    ("delfin.agent.change_journal", "_atomic_write_bytes"):
        {"mode_best_effort": True, "chmod_after": 0o600},
    ("delfin.agent.change_journal", "_atomic_restore_bytes"):
        {"preserve_mode": True, "mode_best_effort": True},
    ("delfin.agent.pending_changes", "_atomic_write"):
        {"mode_best_effort": True, "chmod_after": 0o600},
    ("delfin.agent.pending_changes", "_atomic_write_workspace"):
        {"preserve_mode": True, "mode": "any", "mode_best_effort": True},
    ("delfin.agent.session_store", "_atomic_write_text"):
        {"mode_best_effort": True, "chmod_after": 0o600},
    ("delfin.dashboard.reaction_graph", "save"):
        {"indent": 2, "newline": True, "mode_best_effort": True},
    ("delfin.dashboard.session", "write_record"):
        {"indent": 1, "mode_best_effort": True, "ensure_ascii": True},
    ("delfin.dashboard.session", "refresh_record"):
        {"indent": 1, "mode_best_effort": True, "require_existing": True,
         "ensure_ascii": True},
    ("delfin.dashboard.login_session", "Sessions._save"):
        {"indent": None, "mode_best_effort": True, "ensure_ascii": True},
    ("delfin.remote.jobs", "_pending_locked"):
        {"indent": 1, "sort_keys": True, "mode_best_effort": True,
         "ensure_ascii": True},
    ("delfin.remote.watch", "_save"):
        {"indent": 1, "sort_keys": True, "mode_best_effort": True,
         "ensure_ascii": True},
    ("delfin.messenger.store", "_write"):
        {"indent": None, "mode_best_effort": True, "ensure_ascii": True},
    ("delfin.tools.chain_index", "_rewrite"): {"mode_best_effort": True},
}


@pytest.mark.parametrize("module_name,func_name,keeper_attr", DELEGATING)
def test_the_fork_routes_through_the_keeper(module_name, func_name,
                                            keeper_attr):
    """The fork's body calls the keeper and no longer builds its own temp
    file or rename (asserted on the AST, not on prose: a docstring may
    still describe the mechanism it used to hand-roll). Red on main twice
    over: the fork builds mkstemp + os.replace there, and the keeper call
    with its deliberate-extra flags does not exist at all."""
    import importlib
    mod = importlib.import_module(module_name)
    obj = mod
    for part in func_name.split("."):
        obj = getattr(obj, part)
    tree = ast.parse(textwrap_dedent(inspect.getsource(obj)))
    dotted = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        f, parts = node.func, []
        while isinstance(f, ast.Attribute):
            parts.append(f.attr)
            f = f.value
        if isinstance(f, ast.Name):
            parts.append(f.id)
        dotted.add(".".join(reversed(parts)))
    def suffixes():
        return {d.split(".")[-1] for d in dotted}
    assert keeper_attr in suffixes(), (
        f"{module_name}.{func_name} must call state_file.{keeper_attr}; "
        f"calls seen: {sorted(dotted)}")
    own = suffixes() & {"mkstemp", "NamedTemporaryFile"}
    own |= {d for d in dotted if d in ("os.replace", "os.rename")}
    assert not own, (
        f"{module_name}.{func_name} still builds its own temp file/rename: "
        f"{sorted(dotted)}")
    # The deliberate extra survives the migration as a call-site flag.
    required = CALL_FLAGS[(module_name, func_name)]
    seen_flags = {}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        fname = (node.func.attr if isinstance(node.func, ast.Attribute)
                 else node.func.id if isinstance(node.func, ast.Name) else "")
        if fname == keeper_attr:
            for kw in node.keywords:
                if kw.arg in required:
                    try:
                        seen_flags[kw.arg] = ast.literal_eval(kw.value)
                    except ValueError:
                        seen_flags[kw.arg] = "expr"
    for flag, want in required.items():
        got = seen_flags.get(flag, "<absent>")
        if want == "any":
            assert got != "<absent>", (
                f"{module_name}.{func_name} must pass {flag}= to the "
                f"keeper (its fork used the computed default_mode)")
        else:
            assert got == want, (
                f"{module_name}.{func_name} must pass {flag}={want!r} to "
                f"state_file.{keeper_attr}; passes {got!r}")


def textwrap_dedent(src: str) -> str:
    import textwrap
    return textwrap.dedent(src)


# ---------------------------------------------------------------------------
# Behaviour pins (green on main and on the branch -- these are the CONTROL
# for the delegation tests: they show the keeper is not a stub and that the
# merged writers still write what they always wrote)
# ---------------------------------------------------------------------------

def test_keeper_write_survives_a_failed_rename(tmp_path, monkeypatch):
    """The property every migrated caller relies on: a failed rename leaves
    the old file standing and removes the temp file."""
    target = tmp_path / "store.json"
    target.write_text("old")

    def boom(*a, **k):
        raise OSError("the disk is full")

    monkeypatch.setattr(state_file.os, "replace", boom)
    with pytest.raises(OSError):
        state_file.write_json_atomic(target, {"new": True})
    assert target.read_text() == "old"
    assert [q.name for q in tmp_path.iterdir()] == ["store.json"]


def test_keeper_mode_is_set_before_the_bytes_land(tmp_path):
    """A secrets store is never briefly world-readable: the mode goes on the
    temp file before any content (a store the old forks trusted)."""
    seen = {}
    real_write = os.write

    def spy(fd, data):
        # The temp file's mode as it stands at the first write.
        seen["mode"] = stat.S_IMODE(os.fstat(fd).st_mode)
        return real_write(fd, data)

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(state_file.os, "write", spy)
    try:
        state_file.write_bytes_atomic(tmp_path / "secret.bin", b"x" * 16)
    finally:
        monkeypatch.undo()
    assert seen.get("mode") == 0o600


def test_reaction_graph_document_bytes_unchanged(tmp_path):
    """A saved graph document keeps the exact bytes the fork wrote: indent
    2, ensure_ascii False, trailing newline, and owner-only."""
    from delfin.dashboard import reaction_graph as G

    class _FakeGraph:
        folder = str(tmp_path)
        name = "test net"
        temperature = 298.15
        seconds = 1.0
        note = "café"
        nodes: list = []
        edges: list = []
        pending: list = []
        counters: dict = {}

    G.save(_FakeGraph())
    doc = (tmp_path / G.DOCUMENT).read_text(encoding="utf-8")
    expected = json.dumps(
        {"version": G.FORMAT_VERSION, "name": "test net",
         "temperature": 298.15, "seconds": 1.0, "note": "café",
         "nodes": [], "edges": [], "pending": [], "counters": {}},
        indent=2, ensure_ascii=False) + "\n"
    assert doc == expected, "the merge must not re-flow the document"
    assert stat.S_IMODE((tmp_path / G.DOCUMENT).stat().st_mode) == 0o600


def test_messenger_pairing_file_keeps_compact_shape(tmp_path, monkeypatch):
    """The MAC'd pairing document is COMPACT json.dump default output; the
    keeper's pretty-print default must not re-flow it (the MAC covers the
    payload, not the bytes -- but a reader diff would be a silent format
    change for any tool that checksums the file)."""
    from delfin.messenger import store

    d = tmp_path / "pairing"
    d.mkdir()
    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(d))
    monkeypatch.setattr(store, "_REFUSED_SEEN", set())
    store._write({"contacts": {"1": "alice"}, "version": store.VERSION})
    raw = (d / "pair.json").read_bytes().decode("ascii")
    assert raw == json.dumps(json.loads(raw)) , "compact, no indent"


def test_chain_index_stays_jsonl(tmp_path, monkeypatch):
    """chain_index writes JSON-LINES, one sort_keys document per line -- the
    bytes keeper carries that payload unchanged."""
    from delfin.tools import chain_index

    idx = tmp_path / "index.jsonl"
    monkeypatch.setattr(chain_index, "index_path", lambda: idx)
    chain_index._rewrite(idx, [{"chain": "c1", "state": "done"}])
    lines = idx.read_text(encoding="utf-8").splitlines()
    assert lines == [json.dumps({"chain": "c1", "state": "done"},
                                sort_keys=True)]


# ---------------------------------------------------------------------------
# A filesystem that refuses chmod, and durability of the content
# ---------------------------------------------------------------------------

def _drive(name, d):
    """Call the migrated writer *name* once in directory *d*; return the
    file it writes."""
    from delfin.agent import (change_journal, memory_store, pending_changes,
                              session_store)
    from delfin.dashboard import login_session, reaction_graph
    from delfin.tools import chain_index
    text = "one\ncaf\u00e9\n"
    if name == "memory_store._atomic_write":
        memory_store._atomic_write(d / "m.md", text)
        return d / "m.md"
    if name.startswith("change_journal."):
        fn = getattr(change_journal, name.split(".", 1)[1])
        fn(d / "j", text.encode() if name.endswith("_bytes") else text)
        return d / "j"
    if name.startswith("pending_changes."):
        getattr(pending_changes, name.split(".", 1)[1])(d / "p", text)
        return d / "p"
    if name == "session_store._atomic_write_text":
        session_store._atomic_write_text(d / "s.json", text)
        return d / "s.json"
    if name == "reaction_graph.save":
        class _G:
            folder = str(d)
            name = "net"
            temperature = 298.15
            seconds = 1.0
            note = ""
            nodes: list = []
            edges: list = []
            pending: list = []
            counters: dict = {}
        reaction_graph.save(_G())
        return d / reaction_graph.DOCUMENT
    if name == "chain_index._rewrite":
        chain_index._rewrite(d / "c.jsonl", [{"chain": "c1"}])
        return d / "c.jsonl"
    if name == "login_session.Sessions._save":
        s = login_session.Sessions(d / "l.json", idle=60, lifetime=600,
                                   clock=lambda: 5.0)
        s._live = {"a" * 64: [1.0, 2.0]}
        s._save()
        assert s._write_failed is False
        return d / "l.json"
    raise KeyError(name)


#: The writers that never made chmod fatal before the merge: on main a
#: refused chmod (some network and FUSE mounts) still left the file written.
CHMOD_TOLERANT = [
    "memory_store._atomic_write",
    "change_journal._atomic_write",
    "change_journal._atomic_write_bytes",
    "change_journal._atomic_restore",
    "change_journal._atomic_restore_bytes",
    "pending_changes._atomic_write",
    "pending_changes._atomic_write_workspace",
    "session_store._atomic_write_text",
    "reaction_graph.save",
    "chain_index._rewrite",
    "login_session.Sessions._save",
]


@pytest.mark.parametrize("name", CHMOD_TOLERANT)
def test_a_refused_chmod_still_writes_the_file(name, tmp_path, monkeypatch):
    """Pins the old forks' tolerance: none of them failed the write when
    chmod raised. Green on main; the first cut of this merge routed eight of
    these through the keeper's strict chmod and raised PermissionError
    instead of writing (change_journal x4, pending_changes x2,
    reaction_graph, chain_index)."""
    def refuse(*a, **k):
        raise PermissionError("chmod refused")

    monkeypatch.setattr(os, "chmod", refuse)
    target = _drive(name, tmp_path)
    assert target.exists() and target.stat().st_size > 0
    assert stat.S_IMODE(target.stat().st_mode) == 0o600, \
        "mkstemp's own 0600 is what the file keeps"
    assert [q.name for q in tmp_path.iterdir()] == [target.name], "no debris"


@pytest.mark.parametrize("name", [n for n in CHMOD_TOLERANT
                                  if n not in ("reaction_graph.save",
                                               "chain_index._rewrite")])
def test_the_content_is_fsynced_before_the_rename(name, tmp_path, monkeypatch):
    """The keeper fsyncs the temporary file before the rename, so a crash
    right after a write cannot leave a renamed but empty file. Red on main
    for these writers: they renamed without an fsync (only reaction_graph,
    chain_index and the messenger pairing file synced)."""
    synced = []
    real_fsync = os.fsync

    def spy(fd):
        synced.append(fd)
        return real_fsync(fd)

    monkeypatch.setattr(os, "fsync", spy)
    _drive(name, tmp_path)
    assert synced, f"{name} renamed without an fsync of the content"
