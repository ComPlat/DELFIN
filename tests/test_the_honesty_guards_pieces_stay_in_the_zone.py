"""The honesty guard's pieces stay inside the zone they were split out of.

``delfin/agent/verify_guard.py`` was split into one module per claim kind. The
protected zone and the fail-open census both name their modules one by one --
``auto_guard._GUARD_MODULES``, which ``_ZONE_RULES`` joins into
``delfin/agent/(name1|name2|...)`` + ``.py$`` -- so a module that moved out of the
facade would have left BOTH silently: an unattended loop could edit it, and
the fail-open census would stop counting its handlers, reporting a smaller
number as if nothing had changed.

Each test here fails on the interrupted state (the new module exists and the
list was not extended), which is the state a split passes through.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from delfin.agent import auto_guard

ROOT = Path(__file__).resolve().parents[1]


def _pieces() -> list[Path]:
    """The modules the split produced, found on disk, not from a list.

    Found by glob so a NEW piece added later is covered without editing this
    file -- the failure this guards against is a file nobody remembered to
    name.
    """
    return sorted((ROOT / "delfin" / "agent").glob("verify_guard_*.py"))


def test_the_split_produced_pieces_to_check():
    """The guard on the guard: an empty glob would make every test below pass.

    The failing input: the pieces were renamed to something this test does not
    find, so it asserts nothing.
    """
    pieces = _pieces()
    assert len(pieces) >= 8, [p.name for p in pieces]


def test_every_piece_is_in_the_protected_zone():
    """An edit to a guard piece is a change request, like an edit to the facade.

    The failing input: a new module under ``delfin/agent/`` that the zone
    regex does not match, so ``protected_reason`` returns "" and an unattended
    loop may rewrite the scanner it is judged by.
    """
    # The premise, asserted: with no pieces on disk the list below is empty
    # and this test passes without having looked at anything. That is the
    # green-by-absence the split's own guard test exists to catch, so each
    # test here re-states it -- a run on a tree without the pieces is red.
    pieces = _pieces()
    assert pieces, "no verify_guard pieces on disk: nothing to check"
    unguarded = [p for p in pieces
                 if not auto_guard.protected_reason(f"delfin/agent/{p.name}")]
    assert not unguarded, (
        "these verify_guard pieces are outside the protected zone, so an "
        "unattended iteration may edit them: "
        f"{[p.name for p in unguarded]}. Add each to auto_guard._GUARD_MODULES."
    )


def test_the_facade_itself_is_still_guarded():
    """The control: the file that was already in the zone stayed in it.

    Without this, the test above would pass on a tree where the whole zone
    collapsed -- it only ever asserts a positive.
    """
    assert _pieces(), "no verify_guard pieces on disk: the zone is untested"
    assert auto_guard.protected_reason("delfin/agent/verify_guard.py")


@pytest.mark.parametrize("name", ["delfin/agent/notes.py",
                                  "delfin/agent/verify_guardian.py"],
                         ids=["notes", "verify_guardian"])
def test_a_file_that_only_looks_like_a_guard_is_not_protected(name):
    """The zone is a list of guards, not a name prefix.

    The failing input: ``_GUARD_MODULES`` extended with a wildcard or a
    ``startswith("verify_guard")`` test, which would protect an unrelated
    neighbour and make ``protected_reason`` say "a guard" about a file that
    decides nothing.

    The ids are spelled without a dot on purpose. pytest's parametrize id
    becomes part of the node id, and a reader that splits the node's last
    path segment on "." -- the land duty's ``subtree_case`` does, to separate
    a class from its function, and ``landcheck.added_tests`` records the
    UNparametrized id for such a function -- cuts inside ``notes.py`` and
    matches nothing. The cases then report "no case in the report" and the
    landing gate cannot see this test at all: a green-by-absence, which is
    the opposite of what it is here to prove. The path stays a full path in
    ``name``; only the label is short.
    """
    assert _pieces(), "no verify_guard pieces on disk: no neighbour to tell apart"
    assert auto_guard.protected_reason(name) == ""


def test_the_fail_open_census_can_read_every_piece():
    """The census names its population file by file; every piece must parse.

    A module the census cannot read is a module whose handlers are not
    counted, and a clean census over an unread count is a lie. Each piece is
    parsed here exactly the way the census parses it.
    """
    from delfin.agent import auto_guard as _ag

    pieces = _pieces()
    assert pieces, "no verify_guard pieces on disk: the census reads nothing"
    named = {f"delfin/agent/{n}.py" for n in _ag._GUARD_MODULES}
    missing = [p.name for p in pieces
               if f"delfin/agent/{p.name}" not in named]
    assert not missing, (
        f"the fail-open census does not scan {missing}: their broad handlers "
        "are counted by nobody. Add each to auto_guard._GUARD_MODULES."
    )
    for piece in _pieces():
        ast.parse(piece.read_text(encoding="utf-8"), filename=str(piece))


def test_the_moved_handlers_are_all_marked_best_effort():
    """The zero the census pins is a property of the bodies, not of a filename.

    ``verify_guard.py`` carried no unmarked silent broad handler before the
    split, and a move cannot add one. This reads that property off the pieces
    directly, so the pinned zero keeps meaning what it meant after the file it
    was measured on stopped containing the code.
    """
    from tests.test_no_silent_fail_open_in_a_security_module import (
        silent_handlers,
    )

    pieces = _pieces()
    assert pieces, "no verify_guard pieces on disk: the property is unread"
    found = {p.name: silent_handlers(p) for p in pieces}
    unmarked = {name: rows for name, rows in found.items() if rows}
    assert not unmarked, (
        "a moved scanner body carries an unmarked silent broad handler; the "
        f"pre-split file had none: {unmarked}"
    )
