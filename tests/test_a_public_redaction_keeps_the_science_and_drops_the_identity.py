"""The redaction drops what belongs to one person and keeps the science.

Every claim is measured through ``search_sources.public_query`` -- the one
function every public source's text goes through -- and, where a leak was
reported through a source rather than through the query string, through
``ac._DocToolExecutor()._execute_web_search`` with a recording fake.

Rework 2 of the public-search package:

* **Item 2** -- the QUOTED error text is redacted by the same function as the
  question. ``error_query`` ran ``_drop_identity`` only, so a quoted message
  kept every private shape that is not a path.
* **Item 3** -- the shapes the draft still sent: a space-separated code whose
  number survived, a non-``http`` scheme, a label with punctuation after it
  (``sample: 12-A``), a number behind a word between it and its label
  (``batch no. 7``), an IPv6 address, and a SMILES with neither ``=`` nor ``#``.
* **Item 5** -- the science. An ID shape is dropped only directly after a label
  word, so ``HSE06``, ``MCM-41``, ``SBA-15``, ``MD17`` and ``S66`` stay; and a
  label that is an ordinary noun no longer eats the word after it.

The controls assert the EXACT public query string, not "the word is in there":
a containment check passes for a query that also carries something it should
not, which is the failure this file exists to catch.
"""

from __future__ import annotations

import pytest

from delfin.agent import search_sources as ss

# -- item 2: the quoted error text goes through the one redaction -------------

def test_a_quoted_error_text_loses_the_path_it_carries():
    """RED on the draft: ``error_query`` ran ``_drop_identity``, not ``_redact``.

    Failing input: a quoted message with a home path AND a compound code. The
    path went (``_drop_identity`` knows it) and the code did not.
    """
    out = ss.error_query('xtb failed with "invalid geometry for compound '
                         'DX-4471 in /home/alice/work/mol.xyz"')
    assert "/home/" not in out and "alice" not in out, out
    assert "DX-4471" not in out and "dx4471" not in out.lower(), out
    # The control in the same breath: the error words the query exists for stay.
    assert "invalid" in out and "geometry" in out, out


def test_an_error_text_without_a_quotation_loses_the_identifier():
    """The other branch of ``error_query``: the six error words, redacted."""
    out = ss.error_query("error: compound DX-4471 failed for project Falcon")
    assert "DX-4471" not in out, out
    assert "Falcon" not in out and "falcon" not in out, out
    assert out, "the whole query was emptied"


def test_the_narrowed_sources_receive_the_redacted_text(monkeypatch):
    """The end of the chain: Stack Exchange, the issue search and the
    metasearch are asked with the narrowed text, and that text is redacted.

    Failing input: an error question naming an identifier. The three narrowed
    sources got it with the identifier in it on the draft.
    """
    from test_a_public_search_sends_a_url_only_through_web_fetch import _Recorder

    rec = _Recorder(monkeypatch)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "on")
    rec.ask('xtb failed with "invalid geometry for compound DX-4471"')
    narrowed = [(host, text) for host, text in rec.queries()
                if host in ("api.stackexchange.com", "api.github.com",
                            "html.duckduckgo.com", "duckduckgo.com")]
    assert narrowed, f"no narrowed source was asked: {rec.sent}"
    leaked = [(host, text) for host, text in narrowed
              if "DX-4471" in text or "dx-4471" in text.lower()]
    assert not leaked, f"the identifier reached a narrowed source: {leaked}"


# -- item 3: the shapes that still travelled ---------------------------------

@pytest.mark.parametrize("question, must_not", [
    ("compound DX 4471 xtb error failed", ("4471",)),
    ("xtb failed for ftp://host/x/inp", ("ftp://", "host/x")),
    ("sample: 12-A failed", ("12-A",)),
    ("batch no. 7 failed", ("7",)),
    ("connect to fe80::1 failed", ("fe80", "::1")),
    ("the SMILES C1CCCCC1O failed", ("C1CCCCC1O",)),
    ("the SMILES c1ccc2ccccc2c1 failed", ("c1ccc2ccccc2c1",)),
])
def test_a_private_shape_does_not_survive_the_redaction(question, must_not):
    """RED on the draft for every one of these, each by a different hole.

    Failing input: the question as written. ``must_not`` is spelled out rather
    than derived, so this table cannot move with the code it checks.
    """
    out = ss.public_query(question)
    for fragment in must_not:
        assert fragment not in out, (question, fragment, out)


def test_a_label_written_with_punctuation_still_names_its_identifier():
    """``sample:`` is the label ``sample`` with a colon after it.

    Failing input: the colon. The label set was compared to the raw token, so
    the punctuation hid the label and ``12-A`` was read as an ordinary word.
    """
    out = ss.public_query("sample: 12-A failed")
    assert "12-A" not in out and "failed" in out, out


def test_a_word_between_the_label_and_its_number_does_not_hide_it():
    """``batch no. 7``: the number is still the batch's number."""
    out = ss.public_query("batch no. 7 failed")
    assert "7" not in out.split(), out
    assert "failed" in out, out


# -- item 5: the science the query is about ----------------------------------

@pytest.mark.parametrize("question", [
    "HSE06 band gap of TiO2",
    "MCM-41 pore size distribution",
    "SBA-15 synthesis conditions",
    "MD17 dataset benchmark",
    "S66 interaction energies",
])
def test_an_identifier_shaped_method_or_material_survives(question):
    """RED on the draft: ``_ID_TOKEN`` alone decided, and it has no memory of
    which shape is a label's identifier.

    Failing input: each of these strings. ``HSE06``, ``MCM-41``, ``SBA-15``,
    ``MD17`` and ``S66`` are identifier-SHAPED and are the subject of the
    question, so the whole question lost its subject and kept the rest.
    """
    out = ss.public_query(question)
    assert question.split()[0] in out, (question, out)


@pytest.mark.parametrize("question", [
    "how to run xtb in parallel",
    "sample preparation for XPS",
    "ligand field splitting",
    "crystal structure of NaCl",
    "molecules MP2 geometry",
])
def test_a_label_that_is_an_ordinary_noun_keeps_the_next_word(question):
    """RED on the draft: the word after a label was dropped whatever it was.

    Failing input: each of these five. ``run``, ``sample``, ``ligand``,
    ``crystal`` and ``molecules`` are ordinary chemistry nouns, so ``xtb``,
    ``preparation``, ``field``, ``structure`` and ``MP2`` went with them.
    """
    assert ss.public_query(question) == question, ss.public_query(question)


def test_the_label_rule_still_drops_a_name_after_its_label():
    """The other direction, in the same breath: a proper name after a label is
    what the rule is FOR, and it must still go.

    Failing input: a question whose label announces a capitalised name that is
    not a method, a tool or a capitalised acronym.
    """
    out = ss.public_query("project Falcon geometry failed")
    assert "Falcon" not in out and "falcon" not in out, out
    assert "geometry" in out and "failed" in out, out


def test_a_tool_name_after_a_label_survives():
    """``run`` is a verb in the questions people ask about a program, and the
    word after it is the program. Measured on the draft: ``xtb`` went."""
    out = ss.public_query("how to run ORCA in parallel")
    assert "ORCA" in out, out


def test_the_fifteen_questions_of_the_package_keep_their_subject():
    """The package's own controls, asserted as exact strings where they are
    exact and by subject where a redaction is expected to touch them.

    A containment check alone would pass for a query that also carried
    something it should not, so this pins the whole string for every one of
    the questions whose text is wholly public.
    """
    for question in (
        "wB97X-D3 vs B3LYP for excited states",
        "def2-TZVP basis set convergence for DFT",
        "M06-2X for thermochemistry",
        "B97-3c geometry optimisation of large complexes",
        "UiO-66 CO2 adsorption isotherm",
        "MIL-101 stability in water",
        "C60 fullerene functionalization",
        "wB97X-D4 range separation",
        "CAM-B3LYP charge transfer excitation",
        "r2SCAN geometry optimisation",
        "TPSS meta-GGA for transition metals",
        "PBE0 def2-TZVP for nickel complex",
    ):
        assert ss.public_query(question) == question, (question, ss.public_query(question))


# -- the controls: an ordinary question is untouched -------------------------

@pytest.mark.parametrize("text", [
    "Was ist eine Glovebox",
    "Chemotion ELN elektronisches Laborbuch",
    "energy of caffeine with B3LYP-D3(BJ)",
    "ORCA TDDFT nroots keyword",
])
def test_an_ordinary_question_comes_back_word_for_word(text):
    """The control: nothing here is private, so nothing may be removed.

    Failing input: any word of these being dropped, which is what an
    over-eager redaction does -- and the reason "the word is in there" is not
    the assertion here.
    """
    assert ss.public_query(text) == text, ss.public_query(text)
