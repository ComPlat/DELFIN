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
    """Blocks of one language only leave the other a zero share."""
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


# A German answer with a code block whose comments and strings are English.
ANSWER_DE_CODE = (
    "Ich habe alle Ordner geprüft und die Lücke aus dem Orbitalblock "
    "geholt, das Skript dafür ist hier.\n\n"
    "```python\n"
    "# take the gap from the output and convert it to eV, then print it "
    "for the user\n"
    "# if the value is not there, the run is not finished and we skip "
    "the folder\n"
    "gap_ev = (lumo - homo) * 27.2114\n"
    "print(f'the gap is {gap_ev:.2f} eV and it is in the UV')\n"
    "```\n\n"
    "Der Wert liegt bei 2,31 eV für die Struktur, nach der du gefragt "
    "hast, und damit ist die hellste Linie nicht im sichtbaren Bereich."
)

# A German answer that cites the program's English messages as inline code.
ANSWER_DE_INLINE = (
    "Die Rechnung ist in zwei Ordnern abgebrochen, und die Ausgabe nennt "
    "jeweils den Grund dafür am Ende der Datei.\n\n"
    "Gemeldet wurden `the SCF did not converge in the given number of "
    "cycles` und `the geometry was not found to be a minimum at the end` "
    "und `there is no wave function to continue from in this folder` "
    "sowie `the input has an error in the basis set block`.\n\n"
    "Du kannst die Zahl der Iterationen erhöhen und den Konvergenzhelfer "
    "einschalten, dann sollte die Rechnung wieder durchlaufen."
)

# A German answer with institution names and English-slugged links.
ANSWER_DE_NAMES_URLS = (
    "Die Rechnung wurde für die Gruppe am Max-Planck-Institut für "
    "Kohlenforschung durchgeführt, und die Werte stehen auch in der "
    "Ausgabe von ORCA, die ich dir hier verlinke.\n\n"
    "Quellen: https://example.org/how-to-read-the-output-of-the-"
    "calculation-and-what-it-is-for "
    "https://example.org/what-is-the-gap-and-how-is-it-used-in-the-"
    "tables-of-the-run\n\n"
    "Die Lücke beträgt 2,31 eV, und damit liegt die Absorption im "
    "UV-Bereich und nicht im sichtbaren Bereich, so wie die Tabelle es "
    "zeigt."
)

# A German answer, a table with a German and an English column, and the
# program's one-line English column legend. Each language holds under 30 %
# of the words (the table has no verdict), so neither is a duplicate.
ANSWER_DE_TABLE = (
    "Die Lücke zwischen HOMO und LUMO beträgt 2,31 eV, und damit ist sie "
    "zu klein für einen Übergang im sichtbaren Bereich.\n\n"
    "| Größe | quantity | Wert |\n"
    "|---|---|---|\n"
    "| Lücke HOMO LUMO | gap HOMO LUMO | 2,31 eV |\n"
    "| erster heller Übergang | first bright transition | 3,10 eV |\n"
    "| Oszillatorstärke | oscillator strength | 0,42 |\n"
    "| Lösungsmittel | solvent | Wasser |\n"
    "| Funktional | functional | B3LYP |\n"
    "| Basissatz | basis set | def2-TZVP |\n"
    "| Zustände | states | 10 |\n\n"
    "Column legend, as the program prints it: the quantity is the value "
    "as it is at the end of the run."
)


def _bilingual_but_not_duplicated(answer):
    """Both languages have a block of their own, so only the stripping or
    the share floor keeps the answer from being called a duplicate."""
    assert vg.detect_language(answer) == ""
    assert vg._is_duplicated_translation(answer) is False
    assert vg.scan_for_language_mismatch(answer, QUESTION_DE) == ""


def test_a_german_answer_with_an_english_code_block_is_left_alone():
    _bilingual_but_not_duplicated(ANSWER_DE_CODE)


def test_a_german_answer_citing_english_messages_inline_is_left_alone():
    _bilingual_but_not_duplicated(ANSWER_DE_INLINE)


def test_a_german_answer_with_names_and_links_is_left_alone():
    _bilingual_but_not_duplicated(ANSWER_DE_NAMES_URLS)


def test_a_german_answer_with_a_bilingual_table_is_left_alone():
    _bilingual_but_not_duplicated(ANSWER_DE_TABLE)


# An uneven duplicate: the English half is shorter (about 40 % of the
# words) and is still the same text once more. The floor sits below it.
ANSWER_UNEVEN_DUPLICATE = (
    "Die Lücke zwischen HOMO und LUMO beträgt 2,31 eV. Sie ist damit zu "
    "klein für einen Übergang im sichtbaren Bereich, und deshalb ist die "
    "berechnete Absorption im UV-Bereich zu erwarten, so wie die Tabelle "
    "der angeregten Zustände es zeigt.\n\n"
    "The gap between HOMO and LUMO is 2.31 eV. It is too small for a "
    "transition in the visible range, so the absorption is expected in "
    "the UV."
)


def test_an_uneven_duplicate_is_still_flagged():
    assert vg.detect_language(ANSWER_UNEVEN_DUPLICATE) == ""
    assert vg._is_duplicated_translation(ANSWER_UNEVEN_DUPLICATE) is True
    assert vg.scan_for_language_mismatch(ANSWER_UNEVEN_DUPLICATE,
                                         QUESTION_EN) == "en"


# --- the one verdict the engine uses: answer_language_mismatch -------------

# An English answer with a German note for the group. Its blocks have the
# two-language shape, but the answer as a whole has an English verdict:
# a verdict is trusted, the shape test is only for an answer without one.
ANSWER_EN_WITH_GERMAN_NOTE = (
    "The gap between HOMO and LUMO is 2.31 eV, and that is the value that "
    "the table of the run gives for it. It is too small for a transition "
    "in the visible range, so the first bright line is in the UV and not "
    "in the visible, as the table shows for each of the folders that you "
    "gave me.\n\n"
    "Hinweis für die Gruppe: Dateien im Archiv unter Projektname "
    "Farbstoffe, Ausgaben vollständig, Auswertung morgen früh, Rückfragen "
    "bitte per Mail an Laborleitung, Tabellen folgen nach Besprechung, "
    "Strukturen liegen geprüft bereit, Frequenzen ohne imaginäre Moden."
)


def test_an_answer_with_a_verdict_in_the_wanted_language_is_not_judged_by_shape():
    assert vg.detect_language(ANSWER_EN_WITH_GERMAN_NOTE) == "en"
    assert vg._is_duplicated_translation(ANSWER_EN_WITH_GERMAN_NOTE) is True
    assert vg.answer_language_mismatch(ANSWER_EN_WITH_GERMAN_NOTE,
                                       "en") == ""


def test_the_one_verdict_covers_both_wrong_shapes():
    german = ANSWER_DUPLICATED.split("\n\n")[0]
    assert vg.answer_language_mismatch(german, "en") == "en"
    assert vg.answer_language_mismatch(ANSWER_DUPLICATED, "en") == "en"
    assert vg.answer_language_mismatch(ANSWER_DUPLICATED, "de") == "de"
    assert vg.answer_language_mismatch(ANSWER_DUPLICATED, "") == ""
    assert vg.answer_language_mismatch(german, "de") == ""


# --- through the engine, with the session language pinned ------------------

# No figures in it, so no other check of the guard has anything to say:
# the only reason for a correction turn is the language.
QUESTION_MODULES_EN = ("Can you explain to me what the modules in this "
                       "folder do and how they work together?")
ANSWER_MODULES_DUPLICATED = (
    "Die Module in diesem Ordner lesen die Eingabe, starten die Rechnung "
    "und schreiben am Ende eine kurze Zusammenfassung. Das erste Modul "
    "prüft die Struktur, das zweite baut daraus die Eingabe für das "
    "Programm.\n\n"
    "The modules in this folder read the input, start the calculation and "
    "write a short summary at the end. The first module checks the "
    "structure, the second builds the input for the program from it."
)

def _pinned_engine(tmp_path, replies):
    """A real engine on a minimal pack; the backend streams ``replies``."""
    import textwrap
    from unittest.mock import MagicMock, patch

    from delfin.agent.api_client import StreamEvent
    from delfin.agent.engine import AgentEngine

    modes = tmp_path / "pack_lite" / "modes"
    modes.mkdir(parents=True)
    (modes / "solo.md").write_text("# quick mode")
    (tmp_path / "pack_lite" / "manifest.yaml").write_text(textwrap.dedent("""\
        pack_name: DELFIN_AGENT_LITE
        version: 1
        modes:
          - id: solo
            file: modes/solo.md
            route:
              - session_manager
    """))
    client = MagicMock()
    client._observed_files_session = set()
    calls = {"n": 0}

    def _stream(*a, **k):
        i = calls["n"]
        calls["n"] += 1
        yield StreamEvent(type="text_delta",
                          text=replies[min(i, len(replies) - 1)])
        yield StreamEvent(type="message_delta", output_tokens=5,
                          cost_usd=0.0)

    client.stream_message = MagicMock(side_effect=_stream)
    with patch("delfin.agent.engine.create_client", return_value=client):
        engine = AgentEngine(repo_dir=tmp_path, backend="cli",
                             mode="quick", pack_dir=tmp_path)
    return engine, client


def test_a_pinned_session_corrects_a_duplicated_answer(tmp_path):
    """RED before the shared verdict: the pinned path asked detect_language
    alone, which has no verdict on a 50/50 answer, so nothing fired."""
    assert vg.detect_language(ANSWER_MODULES_DUPLICATED) == ""
    english = ANSWER_MODULES_DUPLICATED.split("\n\n")[1]
    engine, client = _pinned_engine(
        tmp_path, [ANSWER_MODULES_DUPLICATED, english])
    engine.stream_response(QUESTION_MODULES_EN)
    assert engine._session_language == "en", "the session is pinned"
    assert client.stream_message.call_count == 2, "one correction turn"


def test_a_pinned_session_leaves_a_one_language_answer_alone(tmp_path):
    """The control: the same engine, the English half alone, no correction."""
    engine, client = _pinned_engine(
        tmp_path, [ANSWER_MODULES_DUPLICATED.split("\n\n")[1]])
    engine.stream_response(QUESTION_MODULES_EN)
    assert engine._session_language == "en"
    assert client.stream_message.call_count == 1


def test_a_pinned_session_nudges_on_a_duplicated_opening():
    """The mid-turn nudge reads the same verdict as the end-of-turn guard."""
    from delfin.agent.engine import AgentEngine

    class _Client:
        def __init__(self):
            self.notes = []

        def push_run_note(self, text):
            self.notes.append(text)

    engine = AgentEngine.__new__(AgentEngine)
    engine.client = _Client()
    engine._last_user_message = QUESTION_EN
    engine._language_note_sent = False
    engine._session_language = "en"
    engine._nudge_language_if_wrong([ANSWER_DUPLICATED])
    assert len(engine.client.notes) == 1


# A German answer with an English code block fenced by tildes, the other
# fence markdown allows.
ANSWER_DE_TILDE_CODE = ANSWER_DE_CODE.replace("```python", "~~~python",
                                              1).replace("```", "~~~")


def test_a_german_answer_with_an_english_tilde_fenced_block_is_left_alone():
    assert "~~~" in ANSWER_DE_TILDE_CODE and "```" not in ANSWER_DE_TILDE_CODE
    _bilingual_but_not_duplicated(ANSWER_DE_TILDE_CODE)


def test_a_correction_that_comes_back_duplicated_gets_the_caveat(tmp_path):
    """The correction turn is judged by the same verdict: restating the
    answer once per language did not switch it, so the caveat is added."""
    engine, client = _pinned_engine(
        tmp_path, [ANSWER_MODULES_DUPLICATED, ANSWER_MODULES_DUPLICATED])
    out = engine.stream_response(QUESTION_MODULES_EN)
    assert client.stream_message.call_count == 2, "one correction turn"
    assert vg.language_mismatch_caveat("en").strip() in out
