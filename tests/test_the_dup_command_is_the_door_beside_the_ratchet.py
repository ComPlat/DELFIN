"""The command that re-records the census cannot be the way a duplicate goes away.

``delfin-dev dup --write`` is a console-script subcommand
(``pyproject.toml``'s ``delfin-dev = "delfin.dev_cli:main"``, the ``dup``
parser at ``delfin/dev_cli.py``) and it is meant to be run by a person after a
merge that genuinely removed copies. It is also the one door through which the
frozen number could go UP: record a clean tree, add a copied function, run
``--write``, and the ratchet is green on a brand-new duplicate -- and the person
who adds a copy is the person who runs the command.

That distinction is not visible from the census's own functions: it is a
property of the COMMAND, so these tests drive the command. Two are needed and
neither alone is a test:

* ``test_the_dup_subcommand_is_the_entry_point`` is the control: the command is
  reachable and re-records a tree that has nothing new (green on both sides of
  the change, because the subcommand existed before it);
* ``test_the_recording_door_refuses_to_raise_the_number`` is the claim: with a
  new duplicate standing, ``--write`` refuses, and the fixture it would have
  rewritten is unchanged and still reports the duplicate.

The failing input for the claim is named in its docstring: one clean tree, one
copied function, one ``--write``. A tree is used, never this repository, so the
test binds to DELFIN and not to the machine or to whatever delfin/ holds today.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

import delfin.agent.dup_census as census_mod
from delfin.dev_cli import main as dev_main


#: Two functions of the same shape with different names and literals: exactly the
#: copy the census exists to catch. Kept over the size floor so the seed is a
#: real candidate rather than a stub the floor would swallow.
_COPY = '''
def {name}(items, limit):
    """Walk the items and keep the ones the limit allows."""
    kept = []
    total = 0
    for item in items:
        if item is None:
            continue
        size = len(item)
        if size > {limit}:
            continue
        total += size
        if total > {budget}:
            break
        kept.append(item)
    last = kept[-1] if kept else None
    labels = []
    for entry in kept:
        labels.append(str(entry))
    joined = ",".join(labels)
    return kept, last, joined, total
'''


def _tree(tmp_path: Path, files: dict[str, str]) -> Path:
    """Write *files* (relative path -> text) under a fresh package tree."""
    root = tmp_path / "seeded"
    for rel, text in files.items():
        target = root / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(textwrap.dedent(text), encoding="utf-8")
    return root


def _fixture_of(root: Path) -> Path:
    return root / "tests" / "fixtures" / "duplication_census.txt"


def _seed_clean(tmp_path: Path) -> Path:
    """A tree with one function and its own recorded fixture (no cluster)."""
    root = _tree(tmp_path, {
        "delfin/one.py": _COPY.format(name="collect", limit=10, budget=100),
    })
    fixture = _fixture_of(root)
    fixture.parent.mkdir(parents=True, exist_ok=True)
    return root


def test_the_dup_subcommand_is_the_entry_point(tmp_path):
    """Control: ``delfin-dev dup`` reaches the census and records a clean tree.

    Failing input: a subcommand name the parser does not register, or a
    dispatch that does not import ``dup_census.main`` -- either makes the exit
    code non-zero instead of the 0 a clean record returns. This passes on both
    sides of the change; it exists so the claim below cannot be satisfied by a
    command that does not exist.
    """
    root = _seed_clean(tmp_path)
    code = dev_main(["dup", "--root", str(root), "--write"])
    assert code == 0, f"`delfin-dev dup --write` on a clean tree exited {code}"
    assert _fixture_of(root).is_file(), "the clean tree recorded no fixture at all"


def test_the_recording_door_refuses_to_raise_the_number(tmp_path):
    """With a new duplicate standing, ``--write`` refuses and writes nothing.

    Failing input, exactly: a tree recorded clean, one copied function added,
    one ``--write``. Before the change that command exits 0 and the fixture
    gains the cluster, so the ratchet that reads the fixture is green on a
    brand-new duplicate; the assertions below are the three ways that shows.

    The command is reached the way a person reaches it (``delfin-dev dup``),
    because the defect is in the command's own decision and not in
    ``Census``'s arithmetic. The census's own functions still gate the tree
    every run -- this test only closes the door beside them.
    """
    root = _seed_clean(tmp_path)
    assert dev_main(["dup", "--root", str(root), "--write"]) == 0, (
        "the clean tree could not be recorded, so the refusal below would be "
        "measured against no baseline")
    before = _fixture_of(root).read_text(encoding="utf-8")
    assert not census_mod.load(_fixture_of(root)).clusters, (
        "the clean tree recorded a cluster, so this test would be measuring "
        "the wrong baseline")

    # The duplicate a reviewer is meant to refuse.
    (root / "delfin" / "two.py").write_text(
        textwrap.dedent(_COPY.format(name="gather", limit=99, budget=7)),
        encoding="utf-8")

    code = dev_main(["dup", "--root", str(root), "--write"])
    assert code == 1, (
        f"re-recording a NEW duplicate exited {code}; the recording door must "
        "refuse with 1, or the person who adds a copy is the person who hides it")
    assert _fixture_of(root).read_text(encoding="utf-8") == before, (
        "the fixture was rewritten even though the command refused")
    recorded = census_mod.load(_fixture_of(root))
    assert not recorded.clusters, (
        f"the new duplicate was written into the fixture: {recorded.clusters}")
    assert census_mod.compare(census_mod.census(root), recorded).clusters_appeared, (
        "the ratchet no longer reports the duplicate the door was refused for")


def test_the_recording_door_still_writes_when_the_number_falls(tmp_path):
    """Control: a tree that lost a cluster is still recordable.

    Without this the refusal above could be satisfied by a command that always
    refuses, which would make a legitimate merge unrecoverable. Failing input:
    a tree whose recorded fixture holds a cluster its code no longer has --
    ``--write`` must exit 0 and drop the row.
    """
    root = _tree(tmp_path, {
        "delfin/one.py": _COPY.format(name="collect", limit=10, budget=100),
        "delfin/two.py": _COPY.format(name="gather", limit=10, budget=100),
    })
    fixture = _fixture_of(root)
    fixture.parent.mkdir(parents=True, exist_ok=True)
    assert dev_main(["dup", "--root", str(root), "--write"]) == 0
    assert census_mod.load(fixture).clusters, (
        "the two copies were not recorded, so there is no row to lower")

    (root / "delfin" / "two.py").unlink()          # the merge this command is FOR
    code = dev_main(["dup", "--root", str(root), "--write"])
    assert code == 0, (
        f"both --write calls recorded nothing: the second exited {code} where a "
        "tree that LOST a cluster must still be recordable")
    assert not census_mod.load(fixture).clusters, (
        "the removed copy is still recorded, so the number could never go down")
