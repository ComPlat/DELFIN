"""OPI 3 lists ORCA 7's vocabulary; ORCA 6.1.1's own parser refuses part of it.

The catalog keeps what that parser refused (``orca_parser_rejected`` for
simple keywords, ``blocks_orca_parser_rejected`` for blocks and block
options, measured by probing ORCA 6.1.1). DELFIN refuses them before a run
when the ORCA it would use is older than 7, and accepts them on ORCA 7.
Without an ORCA to ask, the parser the catalog was measured on decides.
"""

from __future__ import annotations

import json

import pytest

from delfin import orca_knowledge as ok


def _catalog() -> dict:
    return json.loads(ok.KEYWORDS_FILE.read_text())


def _rejected_block_entries() -> tuple[list[str], list[str]]:
    entries = _catalog().get("blocks_orca_parser_rejected") or []
    return ([e for e in entries if "." not in e], [e for e in entries if "." in e])


@pytest.fixture
def orca(monkeypatch):
    def use(version):
        monkeypatch.setattr(ok, "_installed_orca_version", lambda: version)
    return use


def test_the_catalog_says_which_parser_it_was_measured_on():
    catalog = _catalog()
    assert catalog["orca_parser_version"] == "6.1.1"
    assert catalog["orca_parser_rejected"]
    assert catalog["blocks_orca_parser_rejected"]


@pytest.mark.parametrize("word", ["SURFF", "COSMO", "CFLOAT", "UCFLOAT"])
def test_a_keyword_611_reads_but_refuses_in_its_input_check_is_refused(orca, word):
    """ORCA 6.1.1's keyword parser takes these; its input check then aborts
    before any SCF ("SURFF is not yet available with ORCA 6.1", "COSMO is
    not supported from Orca 4.0 on", "FLOAT NOT SUPPORTED")."""
    orca((6, 1, 1))
    assert not ok.known_keyword(word)


@pytest.mark.parametrize("version, known", [((6, 1, 1), False), ((7, 0, 0), True),
                                            (None, False)])
def test_an_orca7_keyword_is_known_only_to_orca7(orca, version, known):
    orca(version)
    assert ok.known_keyword("ExtraTightSCF") is known
    assert ok.known_keyword("TightSCF")  # known to both
    for word in _catalog()["orca_parser_rejected"]:
        assert ok.known_keyword(word) is known, word


@pytest.mark.parametrize("version, known", [((6, 1, 1), False), ((7, 0, 0), True),
                                            (None, False)])
def test_an_orca7_block_and_option_are_known_only_to_orca7(orca, version, known):
    orca(version)
    blocks, pairs = _rejected_block_entries()
    for block in blocks:
        assert ok.known_block_option(block) is known, block
    for pair in pairs:
        block, _, option = pair.partition(".")
        assert ok.known_block_option(block, option) is known, pair
    assert ok.known_block_option("scf", "maxiter")  # known to both


def test_the_input_check_refuses_orca7_vocabulary_for_orca_611(orca):
    from delfin.common.orca_input_checks import check_all

    blocks, _pairs = _rejected_block_entries()
    text = ("! ExtraTightSCF\n%" + blocks[0] + "\nend\n"
            "* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n")
    orca((6, 1, 1))
    codes = {i.code for i in check_all(text)}
    assert {"unknown_keyword", "unknown_block"} <= codes
    orca((7, 0, 0))
    codes = {i.code for i in check_all(text)}
    assert not {"unknown_keyword", "unknown_block"} & codes
