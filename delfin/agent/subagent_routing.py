"""The specialist routing core: cues, tokens, stems, the German bridge.

Moved verbatim out of "delfin/agent/subagents.py" (2026-12-25, the
"subagents routing" split step). subagents re-imports every name here,
so the old import path and every patch on it keep working; the entry
points specialist_scores, suggest_specialist and nearest_specialist
still live there and resolve these names at call time.

The module is a leaf: it needs only re, __future__ annotations and
delfin.agent.german (the umlaut-folding rule _route_tokens folds a
request through). It must not import subagents at module level -- that
is the import-time cycle the ratchet
(tests/test_the_import_time_cycle_set_only_shrinks.py) refuses.

What lives here, in one breath: _cue cuts a preset description to the
one clause that says WHEN to pick it; _route_tokens stems a request
(German folded, stop-words dropped, _DE_BRIDGE adding the English cue
vocabulary a German user means); _cue_tokens says which stems a preset
is recognisable by. Nothing reads a file or calls a model.
"""

from __future__ import annotations

import re
from typing import TYPE_CHECKING

from . import german as _de

if TYPE_CHECKING:  # pragma: no cover
    # Annotation-only: _cue_weights takes the registry the entry points
    # that stayed behind pass it. The class stays where it is; importing
    # it here would be the import-time cycle the ratchet refuses, and
    # ``if TYPE_CHECKING`` never runs (delfin/agent/dev_map.py counts it
    # deferred, subagents.py:148 is the same idiom).
    from .subagents import SubagentPreset

#: Where a cue ends: the first sentence end, em/en-dash clause or
#: semicolon. A preset's ``description`` is written for the reader of
#: ``/subagents`` and runs to several clauses; what the model needs in
#: order to CHOOSE is the first one.
_CUE_END = re.compile(r"(?<=[.!?])\s|\s[—–-]\s|;\s")

#: A sentence that opens by naming the SITUATION, not the capability:
#: "Use for ...", "Use when ...", "Use to ...", "Use before ...",
#: "Use sparingly".
#:
#: Measured 2026-11-24 on the 18 shipped presets: 11 of their descriptions
#: carry such a sentence and ``_cue`` took it in 0 of those 11 -- it kept
#: the first clause, which says what the role IS. The table then read
#: "| `ts-finder` | Finds and verifies a reaction transition state. |", so
#: every row named a capability the preset's own NAME already carries
#: while the sentence that would let a model decide whether THIS request
#: belongs to that role was dropped before the prompt was built.
#:
#: The fallback is unchanged, so a description without such a sentence
#: keeps exactly the cue it had.
_CUE_TRIGGER = re.compile(
    r"(?i)^\s*use\s+(for|when|to|before|sparingly)\b")

#: The cue column stays inside this many characters. The table sits in
#: the system prompt, so every row is paid for by every turn of every
#: session; a description that wants more room has ``/subagents``. The
#: limit is the budget, not a formatter.
#:
#: What a cut costs, stated because it is not obvious from the code: the
#: table renders ``_situation_cue``, which prefers the "Use when/before ..."
#: sentence, and that sentence is cut HERE -- not at the first clause. A
#: description whose situation sentence is longer than this therefore loses
#: its what-clause from the only row the model reads. `method-reviewer` is
#: exactly that case: its cell reads "Use before comparing results from two
#: or more calculations ..." and what the role IS must be inferred from the
#: name. Measured 2026-11-26 in real runs on both sides of the change, where
#: each side said so unprompted. Left as it is: this constant is a prompt
#: budget every session pays on every turn, so widening it is its own change,
#: with the whole table's cost re-measured -- see
#: ``test_no_row_outgrows_the_budget_it_is_paid_from``.
_CUE_LIMIT = 64


def _cue(description: str, limit: int = _CUE_LIMIT) -> str:
    """One line saying what a preset is FOR: its first clause.

    Input: the ``description`` a preset already carries. Output: its
    first clause, within ``limit`` characters, ending in a full stop or
    an ellipsis.

    Two callers, with different reasons, and that is why this stays a
    separate function from ``_situation_cue``:

    * ``_cue_tokens`` -- the routed scorer's vocabulary. Every routing
      number in ``scratch/`` was measured with THIS wording, so it must
      not travel when someone rewords the prompt's column. Measured:
      letting it read the situation sentence drops it from 0.846 to 0.615
      accuracy-where-picked, and letting it read the whole description
      buys one thing and spends another (see ``_cue_tokens``).
    * nothing else; the table uses ``_situation_cue``.
    """
    text = " ".join((description or "").split())
    if not text:
        return ""
    match = _CUE_END.search(text)
    if match:
        end = match.start()
        text = text[:end + 1] if text[end] in ".!?" else text[:end]
        text = text.strip()
    if len(text) > limit:
        return text[:limit].rsplit(" ", 1)[0].rstrip(" ,;:.") + " …"
    return text.rstrip(" .") + "."


# ---------------------------------------------------------------------------
# Which specialist: a deterministic reading of the SAME cues the model reads
# ---------------------------------------------------------------------------

#: A request-shaped word. Hyphens SPLIT, because "ORCA-Eingabedatei" is
#: how a German user compounds a tool name onto a noun and both halves are
#: signal. German concatenated compounds ("Eingabedatei") stay one word:
#: splitting them needs a word list and a wrong split invents a match.
_ROUTE_WORD = re.compile(r"[a-z0-9]+")

#: Function words that carry no signal about WHO should do the work, in
#: both languages. Deliberately NO content verbs: the cues are written as
#: verb clauses ("Runs a calculation through the adapters", "Read-only
#: audit of a chemistry input"), so removing "run"/"audit"/"check" from a
#: request while leaving them in the cue -- or vice versa -- deletes the
#: one word that distinguishes a specialist. A verb is weak signal, but it
#: is signal, and the margin below is what decides whether it is enough.
#:
#: German words here are matchers over what the USER writes, which is the
#: one place this project allows a language besides English (see
#: tests/test_the_code_is_english_and_the_matchers_are_german.py).
_ROUTE_STOP = frozenset("""
der die das den dem des ein eine einen einer einem und oder aber sondern denn
weil wenn dass als wie zu nach von mit bei ohne fuer um durch bis an auf ueber
unter vor hinter in im am ans zum zur nicht kein keine nichts man ich du er sie
es wir ihr mich dich sich mir dir uns euer dieses dieser diese jenem dann sowie
obwohl waehrend nachdem bevor wieder weiter werden wird wurde worden sein hat
haben hatte hätte wäre könnte müsste doch mal etwa schon noch sehr mehr wenig
mein dein außer ausser alle allen jede jeder jedes etwas viel wenig heute
the a an of and or to in on for with without from into about at by as is are be
been being do does did done have has had it its this that these those there
here they them their we our you your he him his she her me my so if then than
can could would should will shall may might must please also just now what
which who whom whose how when where why want wants needed not no yes
""".split()
# The umlaut spellings people write instead of ae/oe/ue.
                            + "für über außer außerdem wäre hätte könnte müsst".split()
                            )

#: Inflectional tails, longest first. ``_stem`` removes ONE tail, which
#: is deliberately crude: "Pruefe" -> "pruef", "Pruefung" -> "pruef",
#: "checks" -> "check". It over-stems on purpose (a false merge of two
#: words costs one false co-hit; a missed merge loses the cue entirely).
_SUFFIXES_DE = ("ungen", "ung", "heit", "keit", "chen", "lein", "ismus",
                "ismus", "ieren", "ierte", "ierst", "iert", "ier",
                "ern", "em", "en", "er", "es", "e", "s")
_SUFFIXES_EN = ("ization", "izations", "ing", "ities", "ity", "ies", "ers",
                "er", "ed", "es", "s")


#: German request vocabulary -> the English stems the cues are written
#: with. The measured reason this exists: every preset description is
#: English (``pack/agents/*_subagent.md``), and on a 30-row labelled set
#: the German rows scored ZERO shared words with every cue in seven cases
#: out of thirteen -- not because no specialist fitted, but because
#: "Basissatz" and "basis set" share no surface letters. A router that
#: reads only surface letters is an English-only router, and this
#: framework's users write German.
#:
#: Keys are STEMS (what ``_stem`` leaves), values are English stems. This
#: is a matcher over what the user writes, which is the one place this
#: project allows a language other than English (see
#: ``tests/test_the_code_is_english_and_the_matchers_are_german.py``); the
#: code, comments and this comment stay English.
#:
#: Deliberately small and domain-shaped, and it is NOT a dictionary: an
#: unmapped German word costs one lost word, and the row then reports
#: "unsure"/"no pick" rather than a guess. Growing it should follow the
#: confusion matrix, not a word list.
_DE_BRIDGE: dict[str, tuple[str, ...]] = {
    # asking for the work — kept here rather than as a stop-word because
    # which verb it is IS the signal: pruefen -> audit, recherchieren ->
    # research, schreiben -> write.
    "pruef": ("audit", "check", "review", "verifi"),
    "kontrollier": ("check", "review"),
    "recherch": ("research", "source", "investig"),
    "such": ("search", "find", "locat", "look"),
    "find": ("find", "locat"),
    "bestimm": ("determin", "find"),
    "formulier": ("write", "phrase", "draft", "rephrase"),
    "schreib": ("write",),
    "aender": ("edit", "chang", "modifi"),
    "bearbeit": ("edit",),
    "korrigier": ("fix", "correct"),
    "beheb": ("fix",),
    "ergenz": ("add", "extend"),
    "berechn": ("calculat", "comput", "run"),
    "rechn": ("calculat", "comput"),
    "simulier": ("simul",),
    "extrahier": ("extract",),
    "zieh": ("extract", "read"),
    "list": ("list", "tabulat"),
    "zahl": ("number", "count"),
    "zahlreich": ("many",),
    "mess": ("measur", "data"),
    "auswert": ("analys", "evaluat"),
    "analysier": ("analys",),
    "vergleich": ("compar", "compare"),
    "gegenuberstell": ("compar",),
    "erklar": ("explain", "describ"),
    "beschreib": ("describ",),
    "benenn": ("name", "list"),
    "skizzier": ("draft", "plan"),
    "plan": ("plan",),
    "konzipier": ("plan", "design"),
    "entwurf": ("plan", "draft"),
    "aufteil": ("split",),
    "split": ("split",),
    "koordinier": ("lead", "coordinat"),
    "reich": ("submit",),
    "reich ein": ("submit",),
    "absend": ("submit", "send"),
    "abbrechen": ("cancel",),
    "pruefung": ("audit", "check", "test"),
    "test": ("test",),
    "beweis": ("test", "prove", "verifi"),
    "beleg": ("evidence", "source"),
    "quelle": ("source",),
    "begruendung": ("reason", "source"),
    # what the work is ON — the nouns that separate one specialist from
    # another. A missing one costs a row, and the row says so.
    "eingab": ("input",),
    "datei": ("file",),
    "ordner": ("folder", "director"),
    "verzeichn": ("director",),
    "struktur": ("structur",),
    "code": ("code",),
    "quelltext": ("code", "source"),
    "aenderung": ("chang", "diff"),
    "diff": ("diff",),
    "commit": ("commit", "diff"),
    "verfahren": ("method",),
    "methode": ("method",),
    "method": ("method",),
    "basissatz": ("basis",),
    "basis": ("basis",),
    "funktion": ("function",),
    "funktional": ("functional",),
    "funktionsal": ("functional",),
    "losungsmodell": ("solvent",),
    "dispersion": ("dispers",),
    "korrektur": ("correction",),
    "genauigkeit": ("accurac", "quality"),
    "energie": ("energi", "energy"),
    "geometrie": ("geometri",),
    "strukturparameter": ("geometri",),
    "spektrum": ("spectrum", "absorption"),
    "absorption": ("absorption", "spectrum"),
    "anregungszustand": ("excited", "state"),
    "anglikon": ("excited",),
    "orbital": ("orbital",),
    "gap": ("gap", "homo"),
    "ladung": ("charg",),
    "spin": ("spin",),
    "zustand": ("state",),
    "reaktion": ("reaction",),
    "reaktiv": ("reactiv",),
    "reaktionspfad": ("mechanism",),
    "mechanismus": ("mechanism",),
    "uebergangszustand": ("transition", "state", "ts"),
    "uebergangs": ("transition",),
    "barriere": ("barrier",),
    "pfad": ("path",),
    "endpunkt": ("endpoint",),
    "ausgangsstoff": ("reactant",),
    "produkt": ("product",),
    "komplex": ("complex",),
    "metall": ("metal",),
    "ligand": ("ligand",),
    "wasserstoff": ("hydrogen",),
    "wasserstoffbruecke": ("hydrogen",),
    "molekul": ("molecul",),
    "farbstoff": ("dye",),
    "probe": ("sample", "probe"),
    "konzentration": ("concentration",),
    "messprotokoll": ("log", "result"),
    "protokoll": ("log",),
    "journal": ("log",),
    "ergebnis": ("result",),
    "resultat": ("result",),
    "tabelle": ("table",),
    "wert": ("value", "number"),
    "summe": ("sum",),
    "mittelwert": ("mean",),
    "streuung": ("spread", "deviation"),
    "fehlerbalken": ("error", "bar"),
    "unsicherheit": ("uncertainti",),
    "einheit": ("unit",),
    "absatz": ("paragraph", "section"),
    "schnittstelle": ("interfac",),
    "kapitel": ("chapter", "section"),
    "manuskript": ("manuscript", "paper", "text"),
    "text": ("text", "write"),
    "papier": ("paper",),
    "diskussion": ("discussion",),
    "aufgabe": ("task",),
    "paket": ("packag",),
    "arbeitspaket": ("packag", "work"),
    "team": ("swarm", "member"),
    "schwarm": ("swarm",),
    "mitglied": ("member",),
    "sitzung": ("session",),
    "anfrage": ("request", "question"),
    "frage": ("question",),
    "antwort": ("answer",),
    "werkzeug": ("tool",),
    "umgebung": ("environment",),
    "einrichtung": ("setup", "install"),
    "installation": ("install",),
    "partition": ("partition", "queue"),
    "warteschlange": ("queue",),
    "kern": ("core",),
    "knoten": ("node",),
    "cluster": ("cluster",),
    "job": ("job",),
    "skript": ("script",),
    "rechner": ("machine", "comput"),
    "genehmigung": ("permission", "approval"),
    "erlaubnis": ("permission", "allow"),
    "berechtigung": ("permission", "allow"),
    "regel": ("rule",),
    "sandbox": ("sandbox",),
    "sicherheit": ("security",),
    "sicherheitsmodell": ("security", "sandbox"),
    "anwendung": ("applicat",),
    "programmier": ("code",),
    "fehler": ("error", "bug"),
    "absturz": ("crash",),
    "zeit": ("time", "latency"),
    "laufzeit": ("runtime", "time"),
    "verzug": ("latency", "delay"),
    "wartezeit": ("wait", "latency"),
    "bremse": ("slow", "block"),
    "langsam": ("slow",),
    "engpass": ("bottleneck", "slow"),
    "kosten": ("cost",),
    "budget": ("budget", "cost"),
    "aufwand": ("cost", "effort"),
    "verursach": ("caus",),
    "ursach": ("caus", "reason"),
    "warum": ("whi", "caus"),
    "warumnicht": ("whi",),
    "genehmigungsprofil": ("permission",),
    "genehmigungsregel": ("permission", "rule"),
    "zustandig": ("respons",),
    "verantwortlich": ("respons",),
    "erforderlich": ("need", "requir"),
    "verfueg": ("avail",),
    "vorhanden": ("exist", "avail"),
    "fehlend": ("miss", "lack"),
    "vollstandig": ("complet", "whole"),
    "kurz": ("brief", "short"),
    "knapp": ("brief", "short"),
    "detailliert": ("detailed", "detail"),
    "uebersichtlich": ("clean", "clear"),
    "sauber": ("clean", "correct"),
    "korrekt": ("correct",),
    "schluessig": ("consist",),
    "widerspr": ("refut", "contradict"),
    "entkraft": ("refut",),
    "widerleg": ("refut",),
    "verifiz": ("verifi",),
    "validier": ("valid",),
    "plausib": ("plausib", "believ"),
    "schaetz": ("estim", "guess"),
    "schatz": ("estim", "guess"),
    "annahme": ("assumpt", "guess"),
    "vermu": ("guess", "assumpt"),
}

#: Compound nouns split on the hyphen the user wrote ("ORCA-Eingabedatei")
#: PLUS the whole word, so a compound can hit on either half.
_COMPOUND_SPLIT = re.compile(r"[a-z0-9]+")


def _stem(word: str, english: bool = False) -> str:
    """One crude stem, for matching a request word to a cue word.

    Input: a lower-cased word. Output: the word with one removable tail
    dropped, never shorter than 3 characters. ``english`` only picks
    which tail list to try.

    This is NOT a stemmer. A real one (Snowball) would be a dependency
    for a scorer of last resort, and would over-stem differently than the
    descriptions were written. What it must do -- merge ``pruefe``,
    ``pruefung`` and ``Prüfung`` onto one form -- it does, and a
    merge that goes too far shows up in the confusion matrix as a
    specific wrong column, not as a silent failure.
    """
    w = word
    # Only the RESULT has a floor, never the word: an earlier
    # ``if len(w) < 5: return w`` guard left "runs" as "runs" while a
    # request's "run" stayed "run", so the cue "Runs a calculation" never
    # matched the most natural verb a user writes. Measured: that one
    # guard sent one labelled row to the wrong specialist.
    tails = _SUFFIXES_EN if english else _SUFFIXES_DE
    for tail in tails:
        if w.endswith(tail) and len(w) - len(tail) >= 3:
            return w[:-len(tail)]
    # Try the other language's tails too: a German session writes English
    # technical nouns ("basis set", "functional"), and the request is not
    # checked for its language. A tail both languages share is removed
    # once, which is all the matching needs.
    other = _SUFFIXES_DE if english else _SUFFIXES_EN
    for tail in other:
        if w.endswith(tail) and len(w) - len(tail) >= 3:
            return w[:-len(tail)]
    return w


#: ``_DE_BRIDGE`` keyed by STEM, so a key reaches the lookup no matter how
#: it was hand-written. Without this the table is a list of hopes: the
#: first version had 62 of its 149 keys unreachable, because the lookup
#: stems the request and the table was keyed on full words
#: ("Prüfung" stems to "pruef", not "pruefung").
#:
#: The VALUES are stemmed too, and for the same reason -- a mistake that
#: survived in the keys only. A cue token is always a stem (``_cue_tokens``
#: runs ``_route_tokens``), so a value that is not its own stem can never
#: match one: ``"tabelle" -> ("table",)`` added "table" beside the cue's
#: "tabl", and 43 of the 190 values ended in a position no cue could reach.
#: Measured 2026-12-02 on wave/w62/s3-a4: stemming them raised the labelled
#: set from 11 to 13 correct of 30 with no new wrong pick and no negative
#: control (``turn the csv into a word table`` among five) changing its
#: answer. ``test_a_bridge_value_is_a_stem_a_cue_can_hold`` pins it.
_DE_BRIDGE_STEMMED: dict[str, tuple[str, ...]] = {
    _stem(k): tuple(_stem(v.lower()) for v in v_list)
    for k, v_list in _DE_BRIDGE.items()
}


def _route_tokens(text: str, bridge: bool = True) -> "list[str]":
    """Stemmed content words of a request, German spellings folded first.

    ``_de.transliterate`` folds ``ä/ö/ü/ß`` to ``ae/oe/ue/ss`` (the
    project's one rule, ``german.py``), so ``Prüfung`` and ``pruefung``
    -- the two ways the same user writes the same word in the same
    session -- reach the same stem.

    ``bridge=True`` ADDS the English stems ``_DE_BRIDGE`` knows for each
    word, keeping the original: an English request matches itself, and a
    German one matches both its own words (a user may name a specialist by
    its English cue word) and the cue vocabulary. The original is never
    replaced, because a bridge entry that is wrong should ADD a wrong
    candidate, not erase the word the user actually wrote.
    """
    folded = _de.transliterate(str(text or "")).lower()
    out: list[str] = []
    for raw in _ROUTE_WORD.findall(folded):
        if raw in _ROUTE_STOP:
            continue
        stem = _stem(raw)
        if stem in _ROUTE_STOP:
            continue
        out.append(stem)
        if bridge:
            out.extend(_DE_BRIDGE_STEMMED.get(stem, ()))
    return out


def _cue_tokens(name: str, description: str) -> "set[str]":
    """The stems a preset is recognisable by: its name and its cue.

    The NAME is included because a user who writes "mach das mit dem
    code-rewiewer" is quoting the row they read, and the cue because a
    user who writes "pruefe meine ORCA-Eingabedatei" is describing the
    work.

    It calls ``_cue``, NOT ``_situation_cue``: this vocabulary is the
    one every routing number in ``scratch/`` was measured on, so it is
    pinned to the wording it was measured with. Widening it to the whole
    description was tried and MEASURED to trade one thing for another --
    accuracy on the 21 specialist rows 0.524 -> 0.619, but a request that
    should reach no specialist ("turn the csv into a word table") started
    claiming ``data-extractor`` and
    ``test_an_unresolvable_request_refuses_to_pick_and_names_the_rivals``
    went red. Counting matches over a longer text buys recall by spending
    the negative case, and this scorer's job includes saying nothing.
    """
    toks = set(_route_tokens(name.replace("-", " "), bridge=False))
    toks |= set(_route_tokens(_cue(description or ""), bridge=False))
    return toks


def _cue_weights(presets: "dict[str, SubagentPreset]") -> dict[str, float]:
    """How much a shared cue word is worth: 1 / (how many cues claim it).

    NOT used by ``specialist_scores`` -- kept because it was measured and
    lost. Read ``specialist_scores`` for the numbers. Computed from the
    registry alone (never from the label set), so re-measuring it costs
    one call: ``read`` and ``only`` sit in 9 of the 18 shipped cues,
    ``review`` in 5, ``audit`` and ``check`` in 3, while 81 of 97 cue
    words belong to exactly one preset.
    """
    import collections
    docs = collections.Counter()
    for name, preset in presets.items():
        for tok in _cue_tokens(name, getattr(preset, "description", "")):
            docs[tok] += 1
    return {tok: 1.0 / n for tok, n in docs.items()}
