"""The lifted engine answers exactly as the tab's own engine did.

The claim this file measures: the reaction-SMARTS engine was LIFTED out of
``delfin/dashboard/tab_chemdarwin.py`` into ``delfin.chemdarwin.morphing``
without changing what it answers. A test that compares the tab's function
with the library function cannot measure that -- after the lift the tab's
function IS a call into the library, so such a comparison compares one code
path with itself and passes however wrong the lift is.

The other side of the comparison is therefore kept as frozen test data:
``tests/fixtures/tab_morphing_engine_before_the_lift.py.txt`` holds the
engine verbatim as the tab carried it before the move. It is not an
independent reimplementation and does not pretend to be; it is the previous
behaviour, nailed down, so that any later change to the engine that alters
an answer turns this file red instead of passing silently.

RED ON THE BASE, for the reason named in ``_require_engine``: on
``origin/main`` there is no ``delfin.chemdarwin.morphing`` -- the engine is
still inline in the tab -- so every test here fails with that sentence
instead of pytest exiting 4 on a collection error (a collection error is not
a verdict a land check can read).

What each test would need to fail: a lift that drops a guard, reorders
products, renames a counter, swallows an error message, or changes the
[DEBUG] text a person reads.
"""

from __future__ import annotations

import io
import contextlib
from pathlib import Path

import pytest
from rdkit import Chem, RDLogger

from delfin.dashboard import tab_chemdarwin as tab

try:
    from delfin.chemdarwin import morphing
except ImportError:  # origin/main: the engine is still inside the tab
    morphing = None

RDLogger.DisableLog("rdApp.*")

FIXTURE = (Path(__file__).resolve().parent / "fixtures"
           / "tab_morphing_engine_before_the_lift.py.txt")

#: Seed, rule box, and the keyword arguments a caller may vary. Each row is a
#: different path through the engine: more rounds, ring preservation on and
#: off, both pattern filters, every validity guard, a seed that is not a
#: molecule, a rule box that is not a reaction, and the debug mark.
CASES = [
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", {}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", {"iterations": 2, "keep_rings": False}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", {"iterations": 3, "keep_rings": True}),
    ("c1ccccc1O", "[OH:1]>>[NH2:1]", {}),
    ("CCO", "[CH3:1]>>[CH2:1]F",
     {"iterations": 3, "keep_rings": False, "forbidden_patterns": "F"}),
    ("c1ccc2ccccc2c1", "[cH:1]>>[c:1]N", {"protected_patterns": "c1ccccc1"}),
    ("CC(=O)Nc1ccccc1", "[NH:1]>>[N:1]C", {"iterations": 2}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl\n[OH:1]>>[NH2:1]",
     {"iterations": 2, "keep_rings": False}),
    ("not-a-molecule", "[cH:1]>>[c:1]Cl", {}),
    ("CCc1ccc(O)cc1", "garbage>>", {}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", {"drop_radicals": False, "iterations": 2}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", {"drop_fragmented": False}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1][C](=O)O", {"max_growth_factor": 1.1}),
    ("C1CCCCC1", "[CH2:1]>>[CH:1]=O", {"keep_rings": True}),
    ("c1ccncc1", "[cH:1]>>[c:1]F", {"iterations": 2, "keep_rings": False}),
    ("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl", {"debug": True}),
    # Each guard, both ways: the case that trips it and the same case with the
    # guard switched off. Without these the comparison never reaches the
    # engine's decisions -- measured: four mutants of the guards survived a
    # table that only held reactions nothing filtered.
    ("CCO", "[C:1][OH:2]>>([C:1].[OH:2])", {}),
    ("CCO", "[C:1][OH:2]>>([C:1].[OH:2])", {"drop_fragmented": False}),
    ("CCc1ccc(O)cc1", "[c:1][OH:2]>>([c:1].[OH:2])", {"iterations": 2}),
    ("CCO", "[CH3:1]>>[CH2:1]", {}),
    ("CCO", "[CH3:1]>>[CH2:1]", {"drop_radicals": False}),
    # 9 heavy atoms, factor 1.5 -> cap 14, product 15: one atom over the line,
    # so a cap computed one too high keeps what this one drops.
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]c1ccccc1", {"max_growth_factor": 1.5}),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]c1ccccc1", {"max_growth_factor": 2.0}),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]C(=O)C", {"max_growth_factor": 1.5}),
    # The ring guard: the same reaction passes with rings unlocked and is
    # dropped with them kept.
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]C1CC1", {"keep_rings": True}),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]C1CC1", {"keep_rings": False}),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]c1ccccc1", {"keep_rings": True,
                                                "max_growth_factor": 4.0}),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]c1ccccc1", {"keep_rings": False,
                                                "max_growth_factor": 4.0}),
    # Ring count unchanged, aromaticity changed: cyclohexane becomes benzene.
    # Without this pair the aromatic half of the ring guard can be deleted and
    # every other case still agrees -- measured, that mutant survived.
    ("C1CCCCC1",
     "[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1"
     ">>[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1", {"keep_rings": True}),
    ("C1CCCCC1",
     "[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1"
     ">>[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1", {"keep_rings": False}),
]



#: Where the lifted engine deliberately answers DIFFERENTLY, and why.
#: Before the lift the engine counted five of its eight rejection reasons,
#: so a call whose products were ALL dropped by the ring filter or all
#: failed sanitisation raised "Reaction SMARTS produced no products." -- a
#: false statement to the person at the dashboard, who had produced
#: products and watched them be filtered. Those reasons are counted now and
#: the message names them. The difference is pinned here, case by case, so
#: this file still fails on any change that is NOT one of these.
INTENDED_DIFFERENCES = {
    ("C1CCCCC1", "[CH2:1]>>[CH:1]=O", (("keep_rings", True),)):
        ("Reaction SMARTS produced no products.",
         "All products were filtered: 6 unsanitisable."),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]c1ccccc1",
     (("max_growth_factor", 2.0),)):
        ("Reaction SMARTS produced no products.",
         "All products were filtered: 1 by ring count."),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]C1CC1", (("keep_rings", True),)):
        ("Reaction SMARTS produced no products.",
         "All products were filtered: 1 by ring count."),
    ("CCc1ccc(O)cc1", "[OH:1]>>[O:1]c1ccccc1",
     (("keep_rings", True), ("max_growth_factor", 4.0))):
        ("Reaction SMARTS produced no products.",
         "All products were filtered: 1 by ring count."),
    ("C1CCCCC1",
     "[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1"
     ">>[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1",
     (("keep_rings", True),)):
        ("Reaction SMARTS produced no products.",
         "All products were filtered: 12 by ring count."),
}

def _require_engine():
    """Fail with the reason, rather than letting the import break collection."""
    if morphing is None:
        raise AssertionError(
            "delfin.chemdarwin.morphing does not exist on origin/main -- the "
            "engine is still inline in delfin/dashboard/tab_chemdarwin.py, so "
            "there is no lifted engine whose answers could be compared with "
            "the tab's own")


def _engine_before_the_lift():
    """The tab's engine as it was, executed into a namespace of its own."""
    namespace: dict = {}
    exec(compile(FIXTURE.read_text(encoding="utf-8"),  # noqa: S102 - frozen data
                 "tab_morphing_engine_before_the_lift", "exec"), namespace)
    return namespace["apply_custom_reaction_iter"]


def _canonical(value):
    """A comparable answer: molecules as canonical SMILES, order preserved."""
    if isinstance(value, tuple):
        return tuple(_canonical(item) for item in value)
    if isinstance(value, Chem.Mol):
        return Chem.MolToSmiles(value)
    return value


def _answer(call, *args, **kwargs):
    """What a caller observes: the products in order, or the raised error."""
    try:
        out = call(*args, **kwargs)
    except Exception as exc:  # the message is part of the behaviour
        return ("raised", type(exc).__name__, str(exc))
    products = getattr(out, "products", out)
    return ("returned", tuple(_canonical(item) for item in products))


@pytest.mark.parametrize("seed,rules,kwargs", CASES,
                         ids=[f"{i}-{c[0][:14]}" for i, c in enumerate(CASES)])
def test_the_lifted_engine_answers_as_the_tab_engine_did(seed, rules, kwargs):
    """Same products, same order, same error text -- case by case.

    Fails if the lift changed any answer: a dropped guard, a reordered
    product list, or an error a caller no longer sees.
    """
    _require_engine()
    before = _answer(_engine_before_the_lift(), seed, rules, **kwargs)
    after = _answer(morphing.apply_rules, seed, rules, **kwargs)
    intended = INTENDED_DIFFERENCES.get(
        (seed, rules, tuple(sorted(kwargs.items()))))
    if intended is not None:
        was, now = intended
        assert before == ("raised", "ValueError", was), (
            f"the pre-lift engine no longer answers {was!r} for {seed!r} "
            f"with {kwargs!r}: it answers {before}")
        assert after == ("raised", "ValueError", now), (
            f"the lifted engine was expected to answer {now!r} for "
            f"{seed!r} with {kwargs!r} -- the counted rejection reason -- "
            f"but answers {after}")
        return
    assert before == after, (
        f"the lifted engine answers differently for {seed!r} with {kwargs!r}:\n"
        f"  before the lift: {before}\n  after the lift:  {after}")


def test_the_comparison_notices_an_engine_that_answers_differently():
    """The control: this instrument is not vacuous.

    Asking the lifted engine for a DIFFERENT thing (one round instead of
    three) must produce a different answer from the frozen engine's
    three-round answer -- otherwise every assertion above would hold no
    matter what the engine does.
    """
    _require_engine()
    seed, rules = "CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl"
    deep = _answer(_engine_before_the_lift(), seed, rules, iterations=3,
                   keep_rings=False)
    shallow = _answer(morphing.apply_rules, seed, rules, iterations=1,
                      keep_rings=False)
    assert deep != shallow, (
        "three rounds and one round gave the same answer, so this file's "
        "comparisons cannot detect a changed engine")


def test_the_debug_text_a_person_reads_is_unchanged():
    """The [DEBUG] lines the tab prints are the tab's, and they did not move.

    The engine itself prints nothing after the lift (it returns its
    counters); the tab prints from that mark at its own call site. What a
    person reads must therefore still be what they read before.
    """
    _require_engine()
    seed, rules = "CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl"
    before_out = io.StringIO()
    with contextlib.redirect_stdout(before_out):
        _engine_before_the_lift()(seed, rules, iterations=2, keep_rings=False,
                                  debug=True)
    after_out = io.StringIO()
    with contextlib.redirect_stdout(after_out):
        tab.apply_custom_reaction_iter(seed, rules, iterations=2,
                                       keep_rings=False, debug=True)
    assert after_out.getvalue() == before_out.getvalue(), (
        "the dashboard's [DEBUG] output changed with the lift")


def _printed(call) -> str:
    """The stdout a call produces; an exception is part of the path."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        try:
            call()
        except Exception:
            pass
    return out.getvalue()


@pytest.mark.parametrize("seed,rules,kwargs", CASES,
                         ids=[f"{i}-{c[0][:14]}" for i, c in enumerate(CASES)])
def test_the_counters_a_person_reads_match_case_by_case(seed, rules, kwargs):
    """The COUNTERS, every case: the products were compared case by case
    above and the printed counters for one case only, so a lift that
    miscounted a rejection in any other path stayed invisible. The tab
    prints its [DEBUG] block from the engine's counters dict, so comparing
    that text compares the counters themselves.

    The three reasons the lifted engine counts in addition (ring count,
    failed sanitisation, duplicates) are not in this block: the pre-lift
    engine never counted them, so there is nothing here to compare them
    with. They are measured in
    ``test_the_morphing_engine_hands_back_what_it_made.py``.
    """
    _require_engine()
    marked = {**kwargs, "debug": True}
    before = _printed(
        lambda: _engine_before_the_lift()(seed, rules, **marked))
    after = _printed(
        lambda: tab.apply_custom_reaction_iter(seed, rules, **marked))
    assert after == before, (
        f"the counters a person reads changed for {seed!r} with "
        f"{kwargs!r}:\n  before the lift:\n{before}\n  after the lift:\n"
        f"{after}")


def test_the_engine_prints_nothing_of_its_own():
    """The library function is silent: printing belongs to the call site.

    Fails if the lift carried the tab's print statements into the library,
    which would make a GA run print into whatever stream it was started
    with.
    """
    _require_engine()
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        morphing.apply_rules("CCc1ccc(O)cc1", "[cH:1]>>[c:1]Cl",
                             iterations=2, keep_rings=False, debug=True)
    assert out.getvalue() == "", (
        f"the engine printed {out.getvalue()!r}; the tab prints, the engine "
        f"returns its counters")
