"""The engine's token filters are delfin.imag's own compiled patterns.

A previous copy recompiled the same sources locally, so a fix to one
regex could leave the copy behind (SEARCH BEFORE YOU BUILD).  These
tests pin identity with ``is`` -- the same compiled pattern object,
not just an equal pattern -- so a second copy cannot come back.
"""

from delfin.imag import _OPT_TOKEN as IMAG_OPT
from delfin.imag import _FREQ_TOKEN as IMAG_FREQ
from delfin.workflows.engine import verified_minimum as vm


def test_opt_token_is_imag_own_pattern():
    assert vm._OPT_TOKEN_RE is IMAG_OPT


def test_freq_token_is_imag_own_pattern():
    assert vm._FREQ_TOKEN_RE is IMAG_FREQ


def test_patterns_still_match_the_tokens_the_sites_carry():
    # the shared behaviour the two callers depend on, stated not implied
    assert IMAG_OPT.match("OPT")
    assert IMAG_OPT.match("OPTTS")
    assert IMAG_FREQ.match("NumFreq")
    assert not IMAG_FREQ.match("OPT")
