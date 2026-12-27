"""Moving the specialist routing core out of ``subagents`` changes nothing.

``delfin/agent/subagents.py`` held delegation, presets, report
verification AND the routing core (cue cutting, request tokenising, the
stemmer, the German bridge) in one 5,718-line file. The routing core moved
to ``subagent_routing`` — the same move, on the same pattern, that
``subagent_evidence`` and ``subagent_verify`` record before it.

The move is only a move if a caller cannot tell:

* every moved name is still the SAME object at the old path (re-export,
  not a copy — a copy drifts the moment one side is edited);
* the new module is a leaf: it imports ``re`` and ``german``, never
  ``subagents`` back at import time (that is the cycle the ratchet
  ``tests/test_the_import_time_cycle_set_only_shrinks.py`` refuses), and
  it imports alone in a fresh interpreter;
* the old module's ``dir()`` offers exactly the same name set as before
  the move, pinned by the golden containment test
  ``tests/test_the_moved_verification_names_are_the_same_objects.py``
  (fixture ``subagents_names.txt``), which this move must not redden.

The ``ast.dump``-before/after equality of the moved nodes was measured once
at move time, against dumps recorded from origin/main before the move; it
is a one-shot move proof recorded in the PR text, not a permanent test,
because a dump literal pasted into a test file re-asserts the paste, not
the base. The identity of the moved names is pinned permanently by the
parametrised tests below, with no one-shot artifact behind it.

Red on the base: ``delfin.agent.subagent_routing`` does not exist there,
so importing it fails at collection.
"""
from __future__ import annotations

import ast
import re
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

from delfin.agent import subagent_routing as SR
from delfin.agent import subagents as SA

#: The 15 names cluster C11 moved: the cue cutters, the tokeniser, the
#: stemmer, the German bridge and the cue vocabulary.
MOVED = [
    "_CUE_END", "_CUE_TRIGGER", "_CUE_LIMIT", "_cue",
    "_ROUTE_WORD", "_ROUTE_STOP", "_SUFFIXES_DE", "_SUFFIXES_EN",
    "_DE_BRIDGE", "_COMPOUND_SPLIT", "_DE_BRIDGE_STEMMED",
    "_stem", "_route_tokens", "_cue_tokens", "_cue_weights",
]

ROOT = Path(__file__).resolve().parents[1]


def test_the_new_module_imports_alone_in_a_fresh_interpreter(tmp_path):
    """The leaf claim, measured: importing subagent_routing in a fresh
    interpreter does NOT import subagents.

    A re-export at the OLD side is fine; an import back at the NEW side is
    the import-time cycle the ratchet refuses — and a test in the same
    process could never see it, because pytest has imported subagents
    already. Only a child interpreter can answer. The tree is put first on
    sys.path through PYTHONPATH (never ``python -I``: isolation would pick
    an installed copy, not this tree), and the child prints the file it
    imported so the evidence names the measured tree.

    The child's environment comes from the suite's ``child_env``
    (tests/conftest.py: private HOME + DELFIN_SCRATCH_STATE, credentials
    dropped) merged with this tree's PYTHONPATH: a ``sys.executable -c``
    child resolves its ``~/.delfin`` sinks at import time against the
    environment it inherits, and
    ``test_every_delfin_child_start_passes_child_env`` holds the guard on
    the merged tree.
    """
    code = (
        "import sys\n"
        "import delfin.agent.subagent_routing as SR\n"
        "print(SR.__file__)\n"
        "print(any(m == 'delfin.agent.subagents' for m in sys.modules))\n"
    )
    env = {**child_env(tmp_path), "PYTHONPATH": str(ROOT)}
    res = subprocess.run([sys.executable, "-c", code], cwd=str(ROOT),
                         capture_output=True, text=True, timeout=180, env=env)
    assert res.returncode == 0, res.stderr[-2000:]
    printed = res.stdout.splitlines()
    assert printed[0] == str(ROOT / "delfin" / "agent" / "subagent_routing.py"), (
        f"the child imported a different tree: {printed[0]}")
    assert printed[1] == "False", (
        "importing subagent_routing pulled in subagents: import-time cycle")


def test_the_new_module_does_not_import_the_old_one_at_import_time():
    """The source-level twin of the interpreter check: a top-level
    ``from . import subagents`` / ``from .subagents import X`` is the
    cycle, whatever a run happens to have cached."""
    tree = ast.parse(Path(SR.__file__).read_text(encoding="utf-8"))
    back = []
    for node in tree.body:
        if isinstance(node, ast.ImportFrom):
            names = [node.module or ""] + [a.name for a in node.names]
        elif isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        else:
            continue
        if any(n == "subagents" or n.endswith(".subagents") for n in names):
            back.append(node.lineno)
    assert back == [], f"subagent_routing imports subagents at module level: {back}"


@pytest.mark.parametrize("name", MOVED)
def test_every_moved_name_is_the_same_object_in_both_modules(name):
    """Not a re-implementation and not a wrapper: identity through the old
    path. If subagents handed out a second object, a patch or a drift in
    the copy would be invisible at the path every caller uses."""
    assert hasattr(SA, name), f"{name} left the old module"
    assert getattr(SA, name) is getattr(SR, name), (
        f"subagents.{name} is not the object subagent_routing.{name} defines")


@pytest.mark.parametrize("name", MOVED)
def test_every_moved_name_resolves_to_the_new_module(name):
    """A moved FUNCTION that still reports ``delfin.agent.subagents`` as
    its defining module is a copy that stayed behind, not a move.

    (Compiled patterns and dicts carry no meaningful ``__module__`` — a
    ``re.Pattern`` reports ``re`` wherever it is defined; their identity
    is pinned by the test above: same object, same definition.)"""
    obj = getattr(SR, name)
    if isinstance(obj, type(re.compile(""))):
        return
    owner = getattr(obj, "__module__", None)
    if owner is not None:
        assert owner == "delfin.agent.subagent_routing", (
            f"{name} defines itself in {owner}")


def test_the_moved_definitions_live_only_in_the_new_module():
    """subagents.py holds no def/assignment of a moved name any more — a
    definition that stayed behind is the copy the identity check cannot
    see (the re-export would still be identity-equal if one were added
    LATER, but not if the old one were kept: the import would shadow it,
    and shadowing silently keeps dead code on disk)."""
    tree = ast.parse(Path(SA.__file__).read_text(encoding="utf-8"))
    defs = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in MOVED:
            defs.append(node.name)
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            tgt = node.targets[0] if isinstance(node, ast.Assign) else node.target
            if isinstance(tgt, ast.Name) and tgt.id in MOVED:
                defs.append(tgt.id)
    assert defs == [], f"moved names still defined in subagents.py: {defs}"


def test_a_missing_moved_name_is_named_not_just_counted():
    """The control: the parametrised identity check CAN fail, and says
    which name — it fails for a name that left the old module, by name."""
    missing = [n for n in MOVED if not hasattr(SA, n)]
    # The reporting bites: the message names every missing moved name, so
    # a regression says which one, never an empty count. (The former probe
    # of a hardcoded nonexistent name was a tautology and is gone; this
    # assertion is the one that can fail, and it fails by name.)
    assert missing == [], f"moved names missing from subagents: {missing}"


def test_the_routing_names_are_not_in_all_and_stay_private():
    """Every moved name was private before the move; the move must not
    promote them. subagents' __all__ is the public surface and C11 was not
    part of it."""
    for name in MOVED:
        assert name.startswith("_")
        assert name not in SA.__all__


#: Recorded answers of the moved functions on the unmutated tree (verified
#: equal between origin/main and this branch by the behavioural probe in
#: scratch/PR.md). A move that altered a constant, a suffix list, or a
#: return would change one of these.
def test_the_moved_functions_still_answer_with_their_recorded_values():
    assert SA._CUE_LIMIT == 64
    assert SA._stem("table") == "tabl"          # what the DE bridge depends on
    assert SA._stem("pruefungen") == "pruef"    # the merge the scorer exists for
    assert SA._stem("pruefung") == "pruef"
    assert SA._stem("runs") == "run"            # the floor-on-the-result bug
    assert SA._stem("run") == "run"
    assert SA._stem("convergence") == "convergenc"
    assert SA._cue("Use when the user asks to verify a claim in a report "
                   "that names tests it did not run itself.") == (
        "Use when the user asks to verify a claim in a report that names …")
    assert SA._cue("Use for something. " + "x" * 80) == "Use for something."
    # Mutant kill for subagent_routing.py:106 (swap_operator on
    # ``len(text) > limit``): exactly-at-limit must NOT truncate, and one
    # over-limit character must truncate to limit plus the ellipsis marker.
    # A ``>=`` mutant truncates at exactly 64; ``<``/``<=``/``==`` mutants
    # refuse to truncate at 65 — both fail one of these two.
    assert SA._cue("x" * 64) == "x" * 64 + "."
    assert SA._cue("x" * 65) == "x" * 64 + " …"
    assert SA._route_tokens("pruefe meine ORCA-Eingabedatei") == [
        "pruef", "audit", "check", "test", "orca", "eingabedatei"]
    assert SA._cue_tokens("ts-finder", "Use to find a transition state.") == {
        "find", "stat", "transition", "ts", "use"}
    # Mutant kill for subagent_routing.py:156/158 (drop_constant_element on
    # _SUFFIXES_DE and _SUFFIXES_EN): every suffix in both tuples must be
    # removed EXACTLY from a neutral probe ("xyzq" ends in no suffix and
    # keeps the remainder above the floor). An inequality ("the word
    # changed") cannot kill a drop: the shorter tails ("en", "s", "e") and
    # the other language's list still strip something. An exact answer
    # can: with one element dropped, its probe ends with a shorter tail or
    # none. Measured: this kills every drop except four equivalent ones --
    # the duplicated "ismus" in _SUFFIXES_DE, and "er"/"s", which the
    # other language's list strips identically.
    # The tails are written out here, not read from the module: a loop over
    # the mutated tuple would simply skip the dropped element.
    de_tails = ("ungen", "ung", "heit", "keit", "chen", "lein", "ismus",
                "ieren", "ierte", "ierst", "iert", "ier",
                "ern", "em", "en", "er", "es", "e", "s")
    en_tails = ("ization", "izations", "ing", "ities", "ity", "ies", "ers",
                "er", "ed", "es", "s")
    for tails, english in ((de_tails, False), (en_tails, True)):
        for tail in tails:
            assert SA._stem("xyzq" + tail, english=english) == "xyzq", tail
    # Mutant kill for subagent_routing.py:408/416 (swap_operator on
    # ``len(w) - len(tail) >= 3``, both loops): the result floor is exactly
    # 3. A mutated operator (>, <=, <, ==, !=) moves the floor and one of
    # these four answers changes: each probe sits exactly on or one step
    # off the documented boundary ("never shorter than 3 characters").
    assert SA._stem("abc" + "s", english=True) == "abc"        # floor 3: stems
    assert SA._stem("ab" + "ed", english=True) == "abed"      # floor 3: too short
    assert SA._stem("abc" + "ung", english=False) == "abc"     # floor 3: stems
    # "abchen": "chen" matches first but leaves 2 (< 3), so the floor skips
    # it; "en" matches later and leaves 3 -> "abch". Pins that the floor
    # shifts WHICH tail wins, not just whether stemming happens.
    assert SA._stem("abchen", english=False) == "abch"
    # The second loop (the other language's tails, line 416) has its own
    # floor: a German tail on an english=True call reaches it only there.
    assert SA._stem("abc" + "ung", english=True) == "abc"      # floor 3: stems
    assert SA._stem("ab" + "ung", english=True) == "abung"     # too short
    assert SA._stem("abcd" + "ung", english=True) == "abcd"    # above floor
