"""Which language the answer came back in.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

import re


# ---------------------------------------------------------------------------
# Which language the answer came back in
# ---------------------------------------------------------------------------
#
# The prompt rule is not enough, and that was measured rather than
# assumed: with the rule delivered to the role, no contradicting memory
# in the sandbox, and five of 1109 prompt lines carrying any German at
# all, Qwen answered an English question in German four times in four
# runs. So this asks the same question the reader asks.
#
# FUNCTION WORDS, not vocabulary. They are the part of a text that does
# not move with the subject: an answer about `beta_HRS_au` and `xTB`
# carries the same English or German scaffolding as one about anything
# else, and a word list of nouns would be defeated by every technical
# term. They are also what survives a code block.
_FUNCTION_WORDS: dict[str, frozenset[str]] = {
    # The question words and pronouns of a user's opener belong here
    # too: "wie funktioniert aktuell der co2 coordinator" had one hit
    # ("der") and no verdict, so a session opened in German ran with no
    # language and the role answered in English (field reports
    # 2026-09-04 and 2026-09-11).
    "de": frozenset("""der die das den dem des ein eine einen einem und
        oder nicht ist sind war waren werden wird wurde für mit von zu
        auf im in dass sich auch noch nur schon aber wenn dann als bei
        nach über unter kann muss soll hat haben wieder sowie damit
        wie was warum wo welche welcher welches kannst du mir mich ich
        wir uns bitte hier jetzt mal aktuell gerade noch keine kein""".split()),
    "en": frozenset("""the a an and or not is are was were be been being
        for with from to on in that it this these those but if then as
        at by can must should has have had do does did will would
        how what why where which you me my your we our please here now
        just currently there any no""".split()),
}


_WORD_RE = re.compile(r"[A-Za-zÄÖÜäöüß]+")


# Below this many words a text says nothing about its language, and a
# guard that guesses there would fire on "OK." and on a bare file path.
MIN_WORDS_FOR_LANGUAGE = 12


def detect_language(text: str, *,
                    min_words: int = MIN_WORDS_FOR_LANGUAGE) -> str:
    """``"de"``, ``"en"``, or ``""`` when the text cannot say.

    The empty answer is a real answer here and is returned often — for a
    path, a number, a code block, a one-word acknowledgement. Every
    caller treats it as "do not judge", because a wrong verdict about
    language would force a correction turn on an answer that was fine.

    ``min_words`` is that caution, and it belongs to that question. The
    session PIN asks a different one — which language did the user open
    in — where the cost of no answer is a session with no language at
    all, and where the discrimination is already done by the two rules
    below: three function-word hits for one language, with a 2× margin
    over the other. "Merk dir: die Kennzahl ist 5309. Antworte nur mit
    OK." is nine words with four German hits and zero English, and the
    default floor refused it.

    Measured over the 85 benchmark prompts: 54 pinned at the default, 58
    at eight, and no English verdict on a German prompt at any floor.
    """
    words = [w.lower() for w in _WORD_RE.findall(text or "")]
    if len(words) < max(1, int(min_words)):
        return ""
    hits = {lang: sum(1 for w in words if w in vocab)
            for lang, vocab in _FUNCTION_WORDS.items()}
    best, other = sorted(hits, key=lambda k: -hits[k])
    if hits[best] < 3:
        return ""
    # A clear margin, not a bare majority: technical German quotes English
    # identifiers and vice versa, and one borrowed "the" must not decide.
    if hits[best] < 2 * max(hits[other], 1):
        return ""
    return best


def scan_for_language_mismatch(answer: str, user_message: str) -> str:
    """The language the answer SHOULD have been in, or ``""``.

    Both sides have to be legible: if either the question or the answer
    is too short, too technical or too full of code to say, nothing is
    claimed. That is the same rule the number pool runs on — unobserved
    is not evidence of the opposite.
    """
    want = detect_language(user_message)
    got = detect_language(answer)
    if not want or not got or want == got:
        return ""
    return want


_LANGUAGE_NAMES = {"de": "German", "en": "English"}


# An explicit request for the answer's language. The session pin decides
# the language a session runs in; a user who writes, in German, "antworte
# auf Englisch" has decided something narrower and more recent, and the
# guard that then rewrote the English answer into German -- "Sie haben
# recht, die Antwort muss in Deutsch sein" -- undid an instruction nobody
# had withdrawn (steering drive, 2026-09-11). German spellings are what a
# German user types; the code stays English.
_EXPLICIT_LANGUAGE_RE = re.compile(
    r"(?i)(?:"
    r"\b(?:antworte|antwortest|antworten|schreib|schreibe|schreiben|"
    r"erkl[äa]r|erkl[äa]re|formulier|formuliere|fass|fasse|zusammen)"
    r"\b[^.!?\n]{0,40}?\bauf\s+(?P<de1>englisch|deutsch)\b"
    r"|\bauf\s+(?P<de3>englisch|deutsch)\b[^.!?\n]{0,30}?"
    r"\b(?:erkl[äa]ren|erkl[äa]rst|antworten|antwortest|schreiben|"
    r"schreibst|zusammenfassen|formulieren|beantworten)\b"
    r"|\b(?:answer|reply|respond|write|explain|summari[sz]e)\b"
    r"[^.!?\n]{0,40}?\bin\s+(?P<en1>english|german)\b"
    r"|(?:^|[.!?\n]\s*)(?:bitte\s+)?auf\s+(?P<de2>englisch|deutsch)"
    r"(?:\s+bitte)?\s*(?:[.!]|$)"
    r"|(?:^|[.!?\n]\s*)(?:please\s+)?in\s+(?P<en2>english|german)"
    r"(?:\s+please)?\s*(?:[.!]|$)"
    r")")


_LANGUAGE_WORDS = {"englisch": "en", "english": "en",
                   "deutsch": "de", "german": "de"}


def explicit_language_request(text: str) -> str:
    """The language the user asked the ANSWER to be in, or "".

    Only an instruction counts -- a verb of answering or writing with
    "auf Englisch" / "in German", or the bare command on its own. "Die
    Doku ist auf Deutsch" is a statement and matches nothing. The last
    request in the text wins. Never raises.
    """
    try:
        found = ""
        for m in _EXPLICIT_LANGUAGE_RE.finditer(text or ""):
            word = next((v for v in m.groupdict().values() if v), "")
            found = _LANGUAGE_WORDS.get(word.lower(), "") or found
        return found
    except Exception:  # best-effort: decides only whether a language correction may fire; '' means do not demand a language
        return ""


def language_mismatch_feedback(want: str) -> str:
    """Sent into the one correction turn.

    Opens by saying who is asking: the model read the old wording as the
    user objecting and answered "Sie haben recht" to a reader who had said
    nothing."""
    if want not in _LANGUAGE_NAMES:
        return ""
    return (
        f"[Verify] Automatic check, not a message from the user: the user "
        f"wrote their message in {_LANGUAGE_NAMES[want]} and this answer "
        f"is not in {_LANGUAGE_NAMES[want]}. Say the same thing in "
        f"{_LANGUAGE_NAMES[want]} — the content is not in question, only "
        "the language. A remembered preference does not override the "
        "message in front of you. What goes into code stays English "
        "either way. Do not apologise; the reader has not said anything."
    )


def language_mismatch_caveat(want: str) -> str:
    """Appended when the correction turn did not switch either.

    English, like every other note the framework writes: the framework
    speaks one language everywhere the user sees it.
    """
    if want not in _LANGUAGE_NAMES:
        return ""
    return (f"\n\n[verify] Note: the question was in "
            f"{_LANGUAGE_NAMES[want]}, the answer is not.")
