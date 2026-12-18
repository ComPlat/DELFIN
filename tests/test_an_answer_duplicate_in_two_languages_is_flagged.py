"""A German answer followed by its English duplicate slipped the guard.

Bug archive P3: the model hedged its language and said everything twice,
once in German and once in English. ``scan_for_language_mismatch`` needs
a 2x margin between the two function-word vocabularies, so a 50/50 text
has no verdict at all: ``detect_language`` answers "" and the guard said
nothing about a reply that forces the reader through two languages.

The fix detects the duplicated-translation SHAPE -- blank-line-separated
blocks, each with a verdict, both languages holding a substantial share
of the words -- and only then. Legitimately bilingual text is left
alone: a German quote inside an English answer, code (identical in every
language), and German institution names keep one language dominant.

The first test is red on the base: the base returns "" on the reported
text (no verdict, no shape check). The controls are green on both trees;
they would fail if the shape test flagged every two-language text.
"""

from __future__ import annotations

from delfin.agent import verify_guard_language as vg

# An English question whose own verdict is 'en' (question rules out the
# empty-want exit; the guard's silence then rests only on the answer).
QUESTION_EN = ("What is the HOMO-LUMO gap in this calculation and is the "
               "first bright transition in the visible range? Please show "
               "what the excited states table says about it.")

# The reported shape: the German paragraph and its English duplicate,
# each long enough to say everything on its own (50/50 overall).
ANSWER_DUPLICATED = (
    "Die Lücke zwischen HOMO und LUMO beträgt 2,31 eV. Sie ist damit zu "
    "klein für einen Übergang im sichtbaren Bereich. Deshalb ist die "
    "berechnete Absorption im UV-Bereich zu erwarten, so wie die Tabelle "
    "der angeregten Zustände es zeigt.\n\n"
    "The gap between HOMO and LUMO is 2.31 eV. It is therefore too small "
    "for a transition in the visible range. So the calculated absorption "
    "is expected in the UV range, as the table of excited states shows."
)


def test_the_duplicated_answer_had_no_language_verdict_at_all():
    """Why the old guard could not see it: 50/50 is no verdict, not 'de'."""
    assert vg.detect_language(ANSWER_DUPLICATED) == ""


def test_the_duplicated_translation_is_flagged_for_the_users_language():
    """RED on the base: the base returns '' (no verdict, no shape check)."""
    assert vg.scan_for_language_mismatch(ANSWER_DUPLICATED,
                                         QUESTION_EN) == "en"


# --- the bilingual controls: one language stays dominant ------------------

ANSWER_QUOTE = (
    "The gap between HOMO and LUMO is 2.31 eV, which is too small for a "
    "transition in the visible range, so the first bright line stays in "
    "the UV. The report puts it well: „Die Absorption liegt klar im "
    "UV-Bereich und ist damit für die Farbstoffanwendung ungeeignet.“ "
    "The excited states table confirms the picture for every folder."
)

ANSWER_CODE = (
    "I checked every folder and pulled the gap from the orbital block.\n\n"
    "```python\n"
    "# Lücke aus der ORCA-Ausgabe holen und in eV umrechnen\n"
    "gap_ev = (lumo - homo) * 27.2114\n"
    "print(f'Lücke im sichtbaren Bereich? {gap_ev:.2f} eV')\n"
    "```\n\n"
    "The value sits at 2.31 eV for the structure you asked about, so the "
    "brightest line is not in the visible range and every bright "
    "transition this run has lies in the UV instead."
)

ANSWER_NAMES = (
    "The calculation was run for the group at the Max-Planck-Institut für "
    "Kohlenforschung with the Bundesanstalt für Materialforschung as "
    "partner, and the report der Gemeinschaftsausgabe lists the same "
    "values. The gap itself is 2.31 eV, so the absorption stays in the "
    "UV, the excited states table shows no bright line in the visible "
    "range, and the answer for every folder you gave me is the same."
)


def test_an_english_answer_quoting_one_german_sentence_is_left_alone():
    assert vg.scan_for_language_mismatch(ANSWER_QUOTE, QUESTION_EN) == ""


def test_an_english_answer_with_a_german_commented_code_block_is_left_alone():
    assert vg.scan_for_language_mismatch(ANSWER_CODE, QUESTION_EN) == ""


def test_german_institution_names_do_not_make_an_english_answer_bilingual():
    assert vg.scan_for_language_mismatch(ANSWER_NAMES, QUESTION_EN) == ""


# --- controls that pass on both trees (the guard's existing verdicts) -----

def test_a_purely_german_answer_to_an_english_question_is_flagged():
    """Green on base too: the plain mismatch this guard always caught."""
    de = ANSWER_DUPLICATED.split("\n\n")[0]
    assert vg.scan_for_language_mismatch(de, QUESTION_EN) == "en"


def test_a_monolingual_answer_in_the_users_language_is_left_alone():
    en = ANSWER_DUPLICATED.split("\n\n")[1]
    assert vg.scan_for_language_mismatch(en, QUESTION_EN) == ""


# --- the shape guard's defensive branches ---------------------------------

# Two blocks: a German one with a verdict, and a short neutral one with no
# verdict.  That is not the duplicated-translation shape (both languages
# must hold a substantial share and each block must carry a verdict).
PARTIAL_BILINGUAL = (
    "Die Rechnung Molekuel Orbital Energie Uebergang Bereich Tabelle Wert "
    "gut ist und der\n\n"
    "the gap of the table is here"
)


def test_a_two_block_answer_with_one_neutral_block_is_not_flagged():
    """A block verdict set other than exactly {de, en} is not the shape."""
    assert vg.detect_language(PARTIAL_BILINGUAL) == ""
    assert vg.scan_for_language_mismatch(PARTIAL_BILINGUAL, QUESTION_EN) == ""
    assert vg._is_duplicated_translation(PARTIAL_BILINGUAL) is False


# A two-block text the classifier marks de and en, with no words at all in
# either block: total == 0 must stop the helper before the share test.
ZERO_WORD_ANSWER = "----\n\n...."


def _zero_word_stub(real):
    def stub(text, *args, **kwargs):
        if text == QUESTION_EN:
            return "en"
        if text == ZERO_WORD_ANSWER:
            return ""
        if text == "----":
            return "de"
        if text == "....":
            return "en"
        return real(text, *args, **kwargs)
    return stub


def test_a_zero_word_pair_is_not_a_duplicated_translation(monkeypatch):
    """A verdict per block with zero words in total is not the shape."""
    monkeypatch.setattr(vg, "detect_language",
                        _zero_word_stub(vg.detect_language))
    assert vg._is_duplicated_translation(ZERO_WORD_ANSWER) is False
    assert vg.scan_for_language_mismatch(ZERO_WORD_ANSWER,
                                         QUESTION_EN) == ""


# A classifier that raises while the helper inspects a block: the helper is
# best-effort and must answer "not the shape", never demand a correction.
RAISING_ANSWER = "Ein Satz.\n\nA sentence."


def _raising_stub(real):
    def stub(text, *args, **kwargs):
        if text == QUESTION_EN:
            return "en"
        if text == RAISING_ANSWER:
            return ""
        raise RuntimeError("classifier unavailable")
    return stub


def test_a_raising_classifier_does_not_demand_a_correction(monkeypatch):
    """The except branch of _is_duplicated_translation returns False."""
    monkeypatch.setattr(vg, "detect_language",
                        _raising_stub(vg.detect_language))
    assert vg._is_duplicated_translation(RAISING_ANSWER) is False
    assert vg.scan_for_language_mismatch(RAISING_ANSWER,
                                         QUESTION_EN) == ""


# --- multi-paragraph controls that reach the share test -------------------
#
# Each of these has blocks of both languages once its non-text regions are
# counted, so it is the share test (or the stripping before it) that keeps
# it silent. A mutant that drops a stripping step or moves the floor turns
# one of them red.

QUESTION_DE = ("Warum ist die Rechnung abgebrochen und was soll ich jetzt "
               "mit der Eingabe machen, damit sie wieder läuft?")

# A German answer quoting the program's English error as a blockquote.
ANSWER_DE_BLOCKQUOTE = (
    "Die Rechnung ist abgebrochen, weil die SCF nicht konvergiert ist. Das "
    "sieht man in der Ausgabe von ORCA, die folgende Meldung steht am Ende "
    "der Datei:\n\n"
    "> ERROR: the SCF did not converge within the maximum number of "
    "iterations, and the calculation was aborted because there is no way "
    "to continue with this wave function.\n\n"
    "Du kannst die Zahl der Iterationen erhöhen und den Konvergenzhelfer "
    "einschalten, dann sollte die Rechnung wieder durchlaufen."
)


def test_a_german_answer_quoting_an_english_error_is_left_alone():
    assert vg.detect_language(ANSWER_DE_BLOCKQUOTE) == ""
    assert vg._is_duplicated_translation(ANSWER_DE_BLOCKQUOTE) is False
    assert vg.scan_for_language_mismatch(ANSWER_DE_BLOCKQUOTE,
                                         QUESTION_DE) == ""
