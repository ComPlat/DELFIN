"""Finding 6 decision pin: etkdg heads TOOL_PREFERENCE and FALLBACK_ORDER.

With AUTO_ORGANIC_ROUTE off, etkdg is never planned and never built, so the
head entries are inert: substitute_for walks from the failed tool's index and
build_pool sorts only over what was planned.  This pins both.
"""
from delfin.common.auto_builder import TOOL_PREFERENCE, FALLBACK_ORDER, substitute_for


def test_etkdg_heads_the_tables():
    assert TOOL_PREFERENCE[0] == "etkdg"
    assert FALLBACK_ORDER[0] == "etkdg"
    # The measured pair stays the comparison arm behind it.
    assert TOOL_PREFERENCE[1:3] == ("manta2", "molassembler")


def test_substitute_off_leg_unchanged():
    # molassembler failed -> the next in FALLBACK_ORDER that is installed AND
    # not already planned; the measured pair stays planned, so None (normal
    # is the caller's last resort, never proposed here).
    assert substitute_for("molassembler", ["manta2", "rxembed"],
                          ["manta2", "rxembed"]) is None
    assert substitute_for("molassembler", ["manta2", "rxembed"],
                          ["manta2"]) is None
    # rxembed not planned and installed -> it takes over.
    assert substitute_for("molassembler", ["manta2"],
                          ["manta2", "rxembed"]) == "rxembed"
    # etkdg failed and manta2 is already planned -> None (the walk never
    # proposes a planned tool; the caller's last resort handles it).
    assert substitute_for("etkdg", ["etkdg", "manta2"], ["manta2"]) is None
    # etkdg failed and nothing else is planned -> manta2 takes over.
    assert substitute_for("etkdg", ["etkdg"], ["manta2"]) == "manta2"


def test_substitute_never_returns_etkdg_when_unplanned():
    # etkdg is not in planned (switch off) and not installed: no fallback
    # proposes it.
    assert substitute_for("manta2", ["manta2"], ["manta2"]) in (None, "normal")
