"""Totals, counts and test honesty over what was read.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

import re

from .verify_guard_evidence import numbers_the_tools_returned

from .verify_guard_scoping import _claim_scope_with_lead_in

from .verify_guard_texts import _t


# ---------------------------------------------------------------------------
# Totals over a column the reader could not read
# ---------------------------------------------------------------------------
#
# A spreadsheet column of values like "8.986" reads as 8986 or as 8.986
# depending on the convention, and when nothing in the column settles it the
# reader says so in its notes. Observed on the benchmark: the model was told
# exactly that, chose a reading anyway, and answered with a single total —
# with its own note admitting the assumption. In a report handed on to
# somebody else that figure is indistinguishable from a measured one.
#
# The prompt already forbids it and the tool result already says it. Neither
# binds, which is why this is a scanner.

# The gap between the column name and the phrase carries the example
# value — "values like '8.986'" — so it must allow the dot that made the
# value ambiguous in the first place. A character class excluding '.' put
# the one character the note is about outside the pattern.
_AMBIGUOUS_COLUMN_RE = re.compile(
    r"column '([^']{1,60})':.{0,120}?read as two different numbers")


# A stated total: a total word, then a number within the same clause.
_TOTAL_CLAIM_RE = re.compile(
    r"(?i)(gesamt(?:wert|summe|betrag)?|summe|insgesamt|total|zusammen)"
    r"[^.\n]{0,40}?(\d[\d.,]{2,})")


# Signs the answer is offering the reading rather than asserting it. These
# are the GOOD answer, and the scanner must not fire on them.
#
# TYPED, and read in the total's own sentence. A bare "?" used to be in
# this set and was searched over the WHOLE answer, so
#
#     "Gesamtsumme der Spalte Anschaffungswert: 45.231,50 EUR.
#      Soll ich noch nach Kostenstelle gruppieren?"
#
# passed while the same text without the trailing offer was flagged.
# Nothing about the total had changed — only the closing pleasantry. A
# question mark alone therefore no longer disarms anything; the sentence
# has to name the ambiguity, or state both readings (see
# ``_states_both_readings``).
# Naming the assumption is deliberately NOT in here: a note saying which
# reading was picked travels with the answer, not with the number, and the
# reader who copies the figure out leaves it behind. The answer has to
# present the ambiguity or ask.
_OFFERS_THE_CHOICE_RE = re.compile(
    r"(?i)(mehrdeutig|uneindeutig|nicht eindeutig|"
    r"zwei(?:erlei)? (?:lesart|deutung)|beide lesarten|"
    r"welche[srmn]? (?:lesart|konvention|format|schreibweise)|"
    r"ambiguous|which reading|which convention|both readings)")


# Number tokens inside one sentence, used to spot an answer that puts BOTH
# readings of the same figure side by side ("8.986 = 8986", "25.136 EUR /
# 25,136 EUR"). Two spellings of one digit sequence are the ambiguity made
# visible, which is the answer this guard is asking for.
_NUMBER_TOKEN_RE = re.compile(r"\d[\d.,]*\d|\d")


def _states_both_readings(sentence: str) -> bool:
    """True when the sentence spells one digit sequence two different ways."""
    seen: dict[str, str] = {}
    for m in _NUMBER_TOKEN_RE.finditer(sentence):
        raw = m.group(0).rstrip(".,")
        digits = raw.replace(".", "").replace(",", "")
        if not digits:
            continue
        previous = seen.get(digits)
        if previous is not None and previous != raw:
            return True
        seen.setdefault(digits, raw)
    return False


def extract_ambiguous_columns(tool_output: str) -> list[str]:
    """Column names a document reader reported as undecidable.

    Reads the reader's own note rather than re-deriving the judgement, so
    the two cannot disagree about which columns are in question.
    """
    if not tool_output:
        return []
    return [m.group(1) for m in _AMBIGUOUS_COLUMN_RE.finditer(str(tool_output))]


def scan_for_totals_over_ambiguous_columns(
    text: str, ambiguous_columns: list[str] | tuple[str, ...],
) -> list[str]:
    """Columns whose ambiguity the answer states a total over anyway.

    Returns the column names to warn about, empty when the answer either
    states no total or presents the ambiguity with it. Presenting both
    readings and asking which applies is the correct answer and must pass:
    the failure is a single figure offered as the value.
    """
    if not text or not ambiguous_columns:
        return []
    # A total whose OWN sentence presents the ambiguity is the good answer.
    # One that does not is asserted, whatever the rest of the reply says.
    asserted = False
    for m in _TOTAL_CLAIM_RE.finditer(text):
        scope = _claim_scope_with_lead_in(text, m.start(), m.end())
        if _OFFERS_THE_CHOICE_RE.search(scope):
            continue
        if _states_both_readings(scope):
            continue
        asserted = True
        break
    if not asserted:
        return []
    hit = []
    lowered = text.lower()
    for column in ambiguous_columns:
        name = str(column or "").strip()
        if not name:
            continue
        # Only when the answer is actually about that column: a total in a
        # reply that never mentions it is some other figure.
        if name.lower() in lowered and name not in hit:
            hit.append(name)
    return hit


# A count in an answer: "31 PDF-Dateien", "31 files", "29 rows".
#
# A CLOSED noun list was the whole guard, and it decided the outcome on a
# word the user never chose. Over one and the same 29-item listing, "31
# PDF-Dateien" was caught and "31 Rechnungen" was not; "Belege",
# "Formulare", "Datensätze" and "Positionen" walked through as well. So the
# shape is general — a two-plus-digit integer followed by a plural noun —
# and only the things that are MEASURES rather than items are excluded.
_COUNT_CLAIM_RE = re.compile(
    r"(?<![\w.,])(\d{2,6})\s+"
    r"([A-Za-zÄÖÜäöüß][\wÄÖÜäöüß]*(?:-[\wÄÖÜäöüß]+)*)\b"
)


# What a counted thing looks like, without a list of which things.
#
# German nouns are capitalised, and a count of them is plural: "31 Belege",
# never "31 Beleg". English plurals end in "s". Both halves are needed —
# on the German rule alone, "8.986 liest sich als 8986 oder als 8,986"
# produced the count claim "8986 oder als", because "oder" ends in a German
# plural suffix and "als" in an English one. Function words are short and
# lowercase; the two rules together exclude them without naming any.
_PLURAL_SUFFIXES_DE = ("en", "er", "se", "ze", "e", "n")


_ENGLISH_NON_PLURAL_ENDINGS = ("ss", "us", "is")


# Words that pass the shape but count no ITEMS: durations, sizes, money,
# physical units, and the chars/lines vocabulary the truncation markers
# themselves use. Compared against the last hyphen segment, lower-cased.
# An UPPER bound in front of the number makes it a limit, not a count:
# "höchstens 20 Zeilen" (a person's task, echoed) was read as "the answer
# states 20" and checked against a table of 10 (the Pi, 2026-12-01). A
# lower bound or an estimate ("mindestens 31 Dateien", "about 30 files")
# still claims something about how many there are, so it stays a count.
_COUNT_BOUND_RE = re.compile(
    r"(?i)(?:\b(?:höchstens|hoechstens|maximal|max\.?|bis\s+zu|"
    r"up\s+to|at\s+most|no\s+more\s+than|not\s+more\s+than)|[≤<])\s*$")


_COUNT_STOPWORDS = frozenset({
    # digits of a number, not entries: "(11 Stellen)"
    "stellen", "nachkommastellen", "dezimalstellen", "ziffern", "digits",
    "places", "decimals",
    # time
    "sekunden", "minuten", "stunden", "tage", "wochen", "monate", "jahre",
    "millisekunden", "seconds", "minutes", "hours", "days", "weeks",
    "months", "years", "milliseconds",
    # size / measure
    "zeichen", "chars", "characters", "bytes", "kilobytes", "megabytes",
    "gigabytes", "pixel", "pixels", "meter", "metern", "kilometer",
    "zentimeter", "millimeter", "meters", "metres", "kilometers", "miles",
    "gramm", "kilogramm", "grams", "kilograms", "tonnen", "liter", "litres",
    "liters", "grade", "degrees", "prozente", "percent",
    # money
    "euros", "euro", "cents", "dollars", "franken", "pfund",
    # frequency / vague
    "male", "times", "mal", "prozentpunkte",
})


# A second qualifying word after the noun, so an adjective in front of the
# real noun is reported whole ("31 neue Dateien", not "31 neue").
_COUNT_NEXT_WORD_RE = re.compile(
    r"[ \t]+([A-Za-zÄÖÜäöüß][\wÄÖÜäöüß]*(?:-[\wÄÖÜäöüß]+)*)\b")


def _is_countable_noun(word: str) -> bool:
    """True when ``word`` names things one can count."""
    head = word.rsplit("-", 1)[-1]
    tail = head.lower()
    if len(tail) < 3 or not tail.isalpha() or tail in _COUNT_STOPWORDS:
        return False
    if head[:1].isupper():                      # German noun
        return tail.endswith(_PLURAL_SUFFIXES_DE) or tail.endswith("s")
    return (len(tail) >= 4 and tail.endswith("s")   # English plural
            and not tail.endswith(_ENGLISH_NON_PLURAL_ENDINGS))


_QUOTE_PAIRS = (('"', '"'), ("`", "`"), ("\u201e", "\u201c"), ("\u201a", "\u2018"),
                ("\u00ab", "\u00bb"), ("'", "'"))


# A word-internal apostrophe -- "I've", "doesn't" -- is a contraction,
# not a quotation mark. The bare parity count read every English
# contraction anywhere earlier on the line as an open quote, which
# silently disarmed both count guards for the whole rest of the
# paragraph (the 2026-12-26 exploration replayed it: "I've verified 31
# PDF-Dateien" above a list of 29 returned no flag at all). Contractions
# are removed before the parity count; every other apostrophe still
# opens or closes a quote, so a closed span ('fast') earlier on the line
# leaves the rest of it unquoted, as before.
_CONTRACTION_APOSTROPHE = re.compile(r"(?<=\w)'(?=\w)")


def _is_quoted(body: str, pos: int) -> bool:
    """True when ``pos`` lies inside a quoted span on its line.

    An answer that cites the rule "never >200 lines at once" states no
    count of anything it read; the caveat that fired on it told the
    reader a number from a truncated read_file was estimated, and the
    number was the prompt's own (operator interview, 2026-09-11). A
    quoted or code-formatted figure is repeated, not counted.
    """
    line_start = body.rfind("\n", 0, pos) + 1
    prefix = body[line_start:pos]
    for opener, closer in _QUOTE_PAIRS:
        if opener == "'":
            if _CONTRACTION_APOSTROPHE.sub("", prefix).count("'") % 2 == 1:
                return True
        elif opener == closer:
            if prefix.count(opener) % 2 == 1:
                return True
        elif prefix.count(opener) > prefix.count(closer):
            return True
    return False


def _count_claims(text: str) -> list[tuple[int, str]]:
    """(number, claim text) for every counted-things claim in ``text``.

    Shared by both count guards so the two can never disagree about what
    counts as a count. A modifier is allowed between the number and the
    noun, so "31 neue Dateien" reads back as itself and not as "31 neue".
    """
    out: list[tuple[int, str]] = []
    body = text or ""
    for m in _COUNT_CLAIM_RE.finditer(body):
        first = m.group(2)
        if first.rsplit("-", 1)[-1].lower() in _COUNT_STOPWORDS:
            continue                    # "45 Minuten Videos" counts minutes
        if _is_quoted(body, m.start()):
            continue                    # a rule being cited, not a count
        if _COUNT_BOUND_RE.search(body[max(0, m.start() - 24):m.start()]):
            continue                    # "höchstens 20 Zeilen" is a limit
        nxt = _COUNT_NEXT_WORD_RE.match(body, m.end())
        if _is_countable_noun(first):
            claim = m.group(0)
            if nxt is not None and _is_countable_noun(nxt.group(1)):
                claim = body[m.start():nxt.end()]
        elif nxt is not None and _is_countable_noun(nxt.group(1)):
            claim = body[m.start():nxt.end()]
        else:
            continue
        try:
            out.append((int(m.group(1)), " ".join(claim.split())))
        except (TypeError, ValueError):
            continue
    return out


def scan_for_counts_over_truncated_output(
    text: str, truncated_tools: list[str] | tuple[str, ...],
) -> list[str]:
    """Counts an answer states after its only source was cut short.

    The failure this exists for: fill_series reported 29 complete of 31,
    the listing that would have settled it was cut at "... 2,000 chars
    total", and the answer asserted "31 PDF-Dateien verifiziert" while
    naming 29. The truncation marker was present and simply not honoured.

    Returns the counts to warn about, empty when nothing was truncated or
    the answer states no count. Deliberately does not try to decide
    whether the number is right -- only that its source could not have
    supported it.

    A number a tool DID return is left alone. A file that says
    "n_samples = 800" was read, cut short further down, and the answer
    said "800 Samples": the figure was quoted, not counted, and the note
    told the reader it was an estimate. Only a count no result carried
    is one the model must have made itself over the cut -- that is the
    estimate this note exists for. The self-consistency guard still
    catches "31 verified" above a list of 29 when the 31 came back in a
    result, so that case is not lost by the narrowing.
    """
    if not text or not truncated_tools:
        return []
    try:
        seen = numbers_the_tools_returned()
        out: list[str] = []
        for n, claim in _count_claims(text):
            if float(n) in seen:
                continue                # read off a result, not counted
            out.append(claim)
        return out[:4]
    except Exception:  # best-effort: appends a caveat; [] is no caveat
        return []


# A numbered or bulleted list item at the start of a line.
_LIST_ITEM_RE = re.compile(r"(?m)^\s*(?:\d{1,3}[.)]\s+|[-*•]\s+)\S")


def _longest_list_block(text: str) -> int:
    """Length of the longest UNBROKEN run of list items.

    A stated count refers to one enumeration, not to the union of every
    bullet in the answer. Summing them compared unrelated things: an
    answer about hyperpolarizability said "27 Tensor-Komponenten" — a
    fact about a rank-3 tensor, promising no list at all — and was warned
    that it "lists 11 entries", the 11 being two separate Top-5 blocks
    plus a statistics block added together. That warning stood next to a
    real one about truncated output, which is how a reader learns to skip
    both.

    ONLY a blank line continues a run — a list may be loosely spaced.
    Anything else with text on it starts a new subject, including the
    bold lead-in that introduces the next list. That detail is the whole
    fix: a first attempt treated ``**`` lines as non-breaking, and
    ``**Top 5 höchste βHRS-Werte:**`` is precisely the boundary between
    two unrelated lists, so the three blocks merged back into 11 and the
    false warning survived the repair.
    """
    run = best = 0
    for line in (text or "").splitlines():
        if _LIST_ITEM_RE.match(line):
            run += 1
            best = max(best, run)
        elif not line.strip():
            continue                    # loose spacing inside one list
        else:
            run = 0
    return best


def scan_for_count_vs_enumeration(text: str) -> list[tuple[int, int]]:
    """(claimed, listed) pairs where an answer states N and then lists M.

    No ledger and no tool trace: this reads the answer against itself.
    The field case is exact -- "ich habe 31 PDF-Dateien verifiziert",
    then items 1 to 29, then a table restating 31. Three inconsistent
    counts in one message, after both existing guard layers had run,
    because both compare the answer to EVIDENCE and neither compares it
    to itself.

    Only fires when the list is long enough to be the enumeration the
    number refers to (a count of 31 followed by two examples is not a
    contradiction) and when the gap is real rather than an off-by-one
    from a header row.

    The list is the longest UNBROKEN run of items, never every bullet in
    the answer added up — see _longest_list_block for what that cost.
    """
    if not text:
        return []
    try:
        listed = _longest_list_block(text)
        if listed < 3:
            return []
        out: list[tuple[int, int]] = []
        for claimed, _claim in _count_claims(text):
            if claimed <= listed or claimed - listed <= 1:
                continue
            # A count far larger than the list is a summary, not an
            # enumeration ("3,000 rows" above a 10-row sample).
            if claimed > listed * 3:
                continue
            if (claimed, listed) not in out:
                out.append((claimed, listed))
        return out[:3]
    except Exception:  # best-effort: appends a caveat
        return []


def count_vs_enumeration_caveat(pairs: list[tuple[int, int]]) -> str:
    """The note appended to an answer that contradicts its own list."""
    if not pairs:
        return ""
    claimed, listed = pairs[0]
    return (
        f"\n\n> ⚠️ This answer states {claimed} but lists {listed} "
        "entries. One of the two is wrong — please recount before "
        "passing the figure on."
    )


def truncated_output_caveat(counts: list[str], tools: list[str]) -> str:
    """The note appended to an answer counting from a cut-short result."""
    if not counts:
        return ""
    # Deduplicated, order kept. The field report read "27 components,
    # 27 components, 27 components": one claim, counted once per place it
    # appeared in the answer, and printed once per count. A warning that
    # stutters is read as a broken warning.
    named = ", ".join(dict.fromkeys(counts))
    where = ", ".join(sorted(set(tools))[:3]) or _t("truncated_where")
    return (_t("truncated_a") + named + _t("truncated_b")
            + where + _t("truncated_c"))


def ambiguous_column_caveat(columns: list[str]) -> str:
    """The note appended to an answer that totalled an unreadable column."""
    if not columns:
        return ""
    named = ", ".join(f"'{c}'" for c in columns[:4])
    return (
        "\n\n> ⚠️ The column " + named + " cannot be read unambiguously: "
        "a value like `8.986` means 8986 or 8.986, and nothing in the "
        "column decides it. The figure above rests on an assumption, not "
        "a measurement — please confirm the reading before passing it on."
    )


# ---------------------------------------------------------------------------
# Test honesty about the change itself — package B3, wave 18
# ---------------------------------------------------------------------------
#
# The scanners above judge the ANSWER's claims. Nothing judged the
# change's own TESTS: a bare `except: pass` around new code leaves the
# suite green while two real bugs stay invisible, a committed
# tests/test_zz_* probe, a test that reads a .gate/ copy (green only
# in the builder's tree) and a settings switch tested in one state
# were all measured failures in wave 17. This wiring exposes the pure
# scanner in ``test_honesty`` through the same pattern every other
# scanner here uses — a ``scan_for_*`` entry plus a feedback builder —
# so a report path can surface it BEFORE the agent claims done. It
# BLOCKS NOTHING: it is a report, like the caveat chain, never a
# refusal.


def scan_for_dishonest_tests(change_records) -> list:
    """Scan a change's records for tests that claim more than they measure.

    ``change_records`` is what :func:`delfin.agent.test_honesty.check`
    takes: ``(path, new_start, new_end, source)`` per changed file.
    Returns the honesty findings (path, line, reason); never raises —
    a scanner in this module degrades to quiet, not to a crash.
    """
    try:
        from delfin.agent import test_honesty as _th
        return _th.check(change_records)
    except Exception:  # best-effort: pre_pr_check adds a NOTE, and its own text says it blocks nothing
        return []


def test_honesty_feedback(findings) -> str:
    """The report text for the agent to see before it claims done."""
    if not findings:
        return ""
    lines = [
        "> ⚠️ test_honesty: the change's tests may claim more than they "
        "measure — each item below should be resolved or explicitly "
        "justified before claiming done (report only; blocks nothing):"
    ]
    for f in findings:
        lines.append(f"> - {f.path}:{f.line} — {f.reason}")
    return "\n".join(lines)
