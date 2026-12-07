"""A German word bridged to a full English word can never match a cue.

``_route_tokens`` stems the request, and ``_cue_tokens`` stems the shipped cue,
so both sides of the comparison are STEMS. ``_DE_BRIDGE``'s KEYS were stemmed
(the docstring records that the first version left 62 of 149 keys unreachable),
but its VALUES were passed through unchanged. A value that is not its own stem
therefore lands beside the stem a cue holds and matches nothing:

    "tabelle": ("table",)  ->  request adds "table", cue holds "tabl"

Measured on wave/w62/s3-a4 before the fix: 43 of the table's 190 values were
in that position. The German rows that needed them lost, and the row said so
-- ``l01`` ("Zieh die Probenamen und Konzentrationen aus den Protokollen in
eine Tabelle") reached nothing, ``c04`` reached nothing.

Both cases below are driven through ``subagents.suggest_specialist``, the
scorer the ``/delegate`` fallback calls; the matrix command that reports the
whole set is ``scripts/routing_matrix_w43s1.py``.
"""
from __future__ import annotations

from delfin.agent import subagents as SA


def test_every_bridge_value_is_a_stem_a_cue_can_hold():
    """The invariant, over the whole table -- not one lucky row.

    A bridge value EXISTS to reach a cue token. So the check is not "every
    value is already a stem" (many values name things no shipped cue mentions
    -- ``wait``, ``ligand``, ``solvent`` -- and one more stem pass cannot help
    them). It is the defect itself: a value that is not a cue token, but
    WHOSE STEM IS ONE, was meant to reach that token and missed it by a tail.

    FALSIFIED by ``"tabelle" -> ("table",)``: "table" is in no cue, and
    ``_stem("table") == "tabl"`` is in ``data-extractor``'s. Before the fix
    this test named 43 such values.
    """
    cue = set()
    for name, preset in SA.SUBAGENT_PRESETS.items():
        cue |= SA._cue_tokens(name, preset.description)
    values = {v for vs in SA._DE_BRIDGE_STEMMED.values() for v in vs}
    missing = sorted(
        v for v in values
        if v not in cue and SA._stem(v.lower()) in cue)
    assert missing == [], (
        f"{len(missing)} bridged value(s) sit one stem away from a cue token "
        f"and can never reach it: {missing[:12]}")


def test_a_german_word_reaches_the_specialist_its_english_cue_describes():
    """The user-visible consequence, on the exact rows that failed.

    FALSIFIED by the shipped table: before the fix both requests below were
    unresolved ties, because 'Tabelle' bridged to 'table' and 'Protokoll'
    matched no cue word at all.
    """
    name, reason, ranked = SA.suggest_specialist(
        "Zieh die Probenamen und Konzentrationen aus den Protokollen in eine Tabelle.")
    assert name == "data-extractor", (name, reason, ranked[:3])
    assert reason, "a pick with no reason cannot be argued with"


def test_a_negative_control_still_reaches_nothing():
    """The control: widening the bridge must not make every request routable.

    Green on both sides. FALSIFIED by a bridge change that loosens matching
    enough for a request about prose to claim a specialist.
    """
    name, reason, _ranked = SA.suggest_specialist("turn the csv into a word table")
    assert name == "", (name, reason)
    assert "unsure" in reason, reason
