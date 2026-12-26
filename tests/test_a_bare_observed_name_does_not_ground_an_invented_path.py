"""A bare observed basename must not ground a cited deep path.

Red on origin/main for the reason named in each assertion. The field
replay (x-explore-4, re-checked 2026-12-26): with "config.json" in the
observed ledger, the fabricated citation
"erfundener/pfad/config.json" was reported as observed — the symmetric
suffix test in _is_observed let ANY directory prefix ride on a bare
basename — so the invented path never reached the existence check and
the [Verify] nonexistent-path correction turn was skipped. The
docstring justifies suffix tolerance for absolute-vs-relative spellings
of the SAME path; that direction (observed absolute, cited relative)
must and does stay grounded.

The controls pass on main and on the branch: the same path under either
spelling, and a bare citation matched by an observed path that ENDS in
it (a bare name is a name, not a place — the scanner's own bare-name
rule agrees).
"""

import delfin.agent.verify_guard as vg


def _flags(text, observed):
    return [(f.kind, f.path)
            for f in vg.scan_for_ungrounded_code_claims(
                text, observed_files=set(observed))]


def test_bare_observed_name_does_not_ground_an_invented_directory():
    # Red on main: no flag at all — the invented path is "observed".
    assert _flags("Das steht in erfundener/pfad/config.json drin.",
                  {"config.json"}) == [
        ("nonexistent", "erfundener/pfad/config.json")], (
        "observing config.json somewhere says nothing about a path "
        "nobody read; the fabricated prefix must still be caught")


def test_multi_segment_suffix_tolerance_is_kept_for_the_root_spelling():
    # Deliberate boundary of the fix: a multi-segment ledger entry may
    # still answer to a deeper citation ("agent/config.json" is a
    # plausible root-relative spelling of ".../agent/config.json", and
    # the scanner cannot resolve which root an entry names). Only the
    # BARE basename lost its universal-suffix power.
    assert _flags("Siehe src/deep/agent/config.json dafuer.",
                  {"agent/config.json"}) == []


# ---- controls: green on main and on the branch ----

def test_same_path_either_spelling_stays_groundable():
    assert _flags("Das steht in delfin/agent/config.json drin.",
                  {"delfin/agent/config.json"}) == []
    # absolute ledger entry, relative citation (the documented tolerance)
    assert _flags("Das steht in src/x.py drin.", {"/repo/src/x.py"}) == []
    # and mirrored
    assert _flags("Das steht in /repo/src/x.py drin.", {"src/x.py"}) == []


def test_bare_citation_matched_by_an_observed_path_stays_groundable():
    # "x.py" names no directory — an observed src/x.py answers to it.
    assert _flags("Das steht in x.py drin.", {"src/x.py"}) == []


def test_bare_citation_equal_to_observed_bare_stays_groundable():
    assert _flags("Das steht in config.json drin.", {"config.json"}) == []
