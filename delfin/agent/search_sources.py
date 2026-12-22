"""More places to look, and an order for what they answer.

``web_search`` used to fall back to two indexes when its web search was
refused (the cluster and the Pi get an anti-bot challenge from DuckDuckGo on
every query): OpenAlex, a scholarly index, and Wikipedia. Measured on twenty
everyday questions from the cluster on 2026-12-04, they answered papers and
encyclopedia articles well and everything practical badly: "how to cancel a
slurm job" -> Futurama, "CREST conformer search command line" -> the Republic
of Singapore Air Force, "Python 3.12 release notes" -> Monty Python, and every
ORCA keyword question -> papers instead of the manual.

A person searching the web does two things those two indexes cannot: goes to
the documentation of the program asked about, and reads what others asked
before. So this module asks, in parallel and under the search's one time limit:

* the documentation of the programs DELFIN drives, through each manual's own
  search index (ORCA and the xtb docs, which carries CENSO's pages, are
  Sphinx: one ``searchindex.js`` download per process). CREST's documentation
  is a Jekyll/just-the-docs site, so its search data (a row per section) is
  read instead of a Sphinx index that does not exist;
* DELFIN's own documentation, read from the local checkout and never fetched:
  a question about a CONTROL key or OCCUPIER is answered from ``docs/`` here,
  so it needs no network at all;
* Stack Exchange (Stack Overflow, Unix & Linux, Matter Modeling), whose public
  API needs no key;
* GitHub's repository search, for a question that names a language or a
  tool or carries error words (``code_question`` / ``names_code``) -- the
  whole question is sent then, so a compound name in such a question
  reaches it too; and -- where the question carries a real
  error text (a quoted message, or at least two specific error words) -- its
  ISSUE search, asked with the narrowed error text and never with the whole
  question, because a program's own tracker is where its errors are
  answered and a private question has no business there;
* a general web metasearch through the ``ddgs`` library -- OFF unless the
  person switches it on by name (the setting ``agent.web_metasearch``, or
  ``DELFIN_WEB_METASEARCH=on`` for a scripted run), never
  because the library happens to be installed: it asks third-party engines
  under a browser identity of its own, which is not what a tool that says it
  is DELFIN may do unasked. When it is switched on it reaches the large
  engines whenever one of them answers, which from a server is often but not
  always.

Words are stemmed the way the index stems them (``porter_stem``: the
snowball ``porter`` algorithm Sphinx runs, so ``optimization`` asks for
``optim``), and split the way Sphinx splits a page, so ``B3LYP-D3(BJ)
def2-TZVP`` is looked up as ``b3lyp``, ``d3``, ``bj``, ``def2``, ``tzvp``.
Every host asked is on one declared list, and the list is what the fetch that
runs is held to: ``search_hosts()`` collects the manual bases in ``DOCS`` and
the fixed APIs, and ``undeclared_host_reason`` refuses any other URL inside
the wrappers ``_gather_and_rank`` and ``_manual_hits`` hand their sources.
Declaring a source is therefore not enough to reach it.


Every request but the metasearch goes through ``web_tools._fetch_bytes`` (the
same URL and redirect checks as every other fetch) and to a host named in
``search_hosts()``; the metasearch sends only the query, which ``web_search``
has already checked for secrets, and only to the engines named in
``METASEARCH_BACKENDS`` -- never to whatever list the library decides on.

``rank`` then orders everything found -- this module's hits and those of the
existing indexes -- by how much of the question each one names, and leaves out
what names none of it: a short, relevant list is worth more to a model than a
long one it must sift.
"""

from __future__ import annotations

import concurrent.futures
import contextvars
import hashlib
import json
import math
import os
import re
import threading
import time
import urllib.parse
import zlib
from collections.abc import Callable
from pathlib import Path

from . import state_paths
from .bug_report import RedactionFailed
from .chat_media import _ELEMENTS as _ELEMENT_TABLE
from .knowledge_check import _UNITS as _kc_UNITS
from .knowledge_check import _EMAIL_RE as _kc_EMAIL_RE
from .knowledge_check import _URL_RE as _kc_URL_RE
from .web_tools import _INDEX_MAX_BYTES

#: Words that say nothing about what is asked for (English and German).
STOPWORDS = frozenset("""
a an the and or of for with from to in on at by as is are was were be been it its
this that these those what which who how why when where about into than then
can could should would do does did not no yes use using used get set via vs
der die das den dem des ein eine einer eines und oder mit von für fuer über
ueber wie was wer warum wann wo ist sind auf aus bei zum zur im in an zu
nicht kein keine man kann soll
erzähl erzaehl mir mich bitte tell me please explain erklär erklaer hallo hello
""".split())


def terms(text: str) -> list[str]:
    """The content words of *text*, lower case, in order, without repeats.

    Split the way Sphinx splits a page (``SearchLanguage.split``: ``\\w+``),
    so a method name keeps its parts: ``B3LYP-D3(BJ) def2-TZVP`` is
    ``b3lyp``, ``d3``, ``bj``, ``def2``, ``tzvp``, and each is looked up in
    the index. Keeping the hyphens (the previous ``[\\w][\\w.+-]*``) made the
    whole compound one token, which matched only ``bj`` -- and the ORCA
    manual's ``bj`` page is the Bibliography, so a method question was
    answered with a citation list. A dotted or hyphenated token that names a
    keyword is kept as well (``%tddft``, ``gfn2-xtb``), because an index may
    hold it whole and the split parts cost nothing.
    """
    out: list[str] = []
    raw = (text or "").lower()
    for w in re.findall(r"\w+", raw):
        if len(w) >= 2 and w not in STOPWORDS and w not in out:
            out.append(w)
    for w in re.findall(r"[\w][\w.+-]*[\w]", raw):
        w = w.strip(".-+")
        if ("-" in w or "." in w) and len(w) >= 4 and w not in STOPWORDS and w not in out:
            out.append(w)
    return out


#: A quoted phrase or a code span, which a question about an error message or
#: a keyword is usually written in.
# A quote mark only where a quotation can start and end: not inside a word.
# "ORCA's optimisation ... isn't converging" read the two apostrophes as
# quotes and sent "s optimisation of my unpublished Ru complex isn" to the
# public issue search (review 2026-12-06).
_QUOTED = re.compile(r"(?<!\w)[\"'`]([^\"'`]{3,200})[\"'`](?!\w)")
# -- the one search vocabulary -------------------------------------------------
#
# Four lists, one section, and a role written next to each. They used to be
# scattered over the file under three spellings of two ideas (``_ERROR_WORDS``,
# ``_CODE_WORDS``, ``CODE_WORDS``) plus a fifth copy of the error words inside
# ``_CODE_QUESTION_WORDS``' regex, so adding ``fails`` in one of them left the
# other four saying no. Each list still answers a DIFFERENT question, and that
# is deliberate: they are not merged into one set, because two of the gates
# below are narrower than the words in them on purpose (see
# ``CODE_QUESTION_WORDS``).

#: What an error message or a program's own output looks like: a line that
#: names an error, an abort, or a missing file, in the words programs use.
#: Asked by ``error_words`` / ``error_query`` -- the query a program's tracker
#: is narrowed to.
ERROR_WORDS = frozenset({
    "error", "errors", "failed", "failure", "fatal", "abort", "aborted",
    "terminated", "crash", "crashed", "exception", "traceback", "segfault",
    "warning", "denied", "refused", "unable", "cannot", "invalid",
    "segmentation", "nan", "diverged", "convergence", "converged", "timeout",
    "killed", "missing", "unknown", "unsupported", "overflow", "underflow",
})
#: A keyword a person writes when asking how to get something DONE, in the
#: words of a manual's headings rather than of prose. Asked by ``error_query``
#: as the second half of what an error question narrows to.
MESSAGE_WORDS = frozenset({
    "keyword", "keywords", "block", "input", "output", "syntax", "flag",
    "option", "options", "setting", "settings", "command", "commandline",
    "example", "examples", "restart", "exit", "exitcode", "status", "log",
})
#: The words that make a question one for the places about code: a language,
#: a tool, or a file format, as a person names one. Asked by ``names_code`` --
#: GitHub's REPOSITORY search is asked only for a question naming one of these.
#: The libraries are a list of their own (``CODE_PACKAGES``) because a dotted
#: name that starts with one is a module path, not a host (``_identity_hits``).
CODE_PACKAGES = frozenset("""
ase cclib h5py jax matplotlib mdanalysis networkx numpy openbabel pandas
pymatgen pyscf rdkit scipy skimage sklearn sympy tensorflow torch xarray
""".split())
CODE_WORDS = CODE_PACKAGES | frozenset("""
api bash c c++ clang cmake code compile compiler conda cpp csharp cuda docker
fortran gcc gfortran git github golang java javascript json julia jupyter
kernel lua make makefile matlab module nvcc package pep perl php pip pytest
python regex rst rust rscript ruby script shell slurm sphinx sql swift tar
tcl tmux tsv ubuntu virtualenv wsl yaml zsh
""".split())
#: The NARROWER set ``code_question`` uses for Stack Overflow and for GitHub's
#: repository search. Deliberately not ``ERROR_WORDS``: ``invalid``,
#: ``converged``, ``missing``, ``terminated`` and ``unknown`` are ordinary
#: words in a chemistry question, and asking the programming places about
#: "invalid geometry" or a "missing basis set" put a private compound in front
#: of two more third parties (measured 2026-12-05). What a TOKEN adds -- a
#: dotted or underscored name, a path, a flag, a call -- is
#: ``_CODE_QUESTION_TOKEN`` below.
CODE_QUESTION_WORDS = frozenset("""
api abort aborted bash compile compiler crash crashed crashes error errors
exception failed fails import module python script segfault segmentation
traceback undefined errno warning
""".split())
#: Phrases, not words: matched as alternatives of the same regex. ``stacktrace``
#: is one token and ``stack trace`` two -- the single regex this list replaced
#: (``stack ?trace``) matched both, and dropping either would send a traceback
#: question to a general index instead of a place that answers it.
_CODE_QUESTION_PHRASES = ("stack trace", "stacktrace")
#: Built from the list above, so the regex cannot drift from it.
_CODE_QUESTION_WORDS_RE = re.compile(
    r"\b(?:" + "|".join(sorted(CODE_QUESTION_WORDS | set(_CODE_QUESTION_PHRASES),
                               key=len, reverse=True)) + r")\b", re.IGNORECASE)


def error_text(text: str) -> str:
    """The part of *text* that is an error message or a code word, or "".

    Measured 2026-12-05: a question that pastes a program's error line
    ("ORCA terminated normally is missing - the run aborted with SIGKILL")
    was sent whole to Stack Exchange's search, which ranks a long paste
    against question text and finds nothing. What finds the earlier question
    is the quoted message, or a short run of its distinctive words.
    """
    m = _QUOTED.search(text or "")
    # Only a quotation that reads as an error message narrows the query: a
    # quoted compound or project name is the user's own text, and it is not
    # sent to a public search on its own.
    if m and error_words(m.group(1)):
        return " ".join(m.group(1).split())[:200]
    return ""


def error_words(text: str) -> list[str]:
    """The content words of *text* that say what went wrong, in order.

    ``terms`` already drops the stopwords, and that matters here: ``not`` sits
    in both ``STOPWORDS`` and ``ERROR_WORDS``, so counting the raw word set
    made "why is my ORCA job not starting" read as an error question whose
    query is the single word ``not``.
    """
    return [w for w in terms(text) if w in ERROR_WORDS]


def carries_error_text(text: str) -> bool:
    """Whether *text* carries a real error text: a quoted message, or at
    least two specific error words.

    Measured 2026-12-05: the gate was a bare membership test over the error
    and code words, which `input`, `output`, `status`, `log` and the stopword
    `not` all satisfy. It read "ORCA optimisation of
    tris(bipyridine)ruthenium(II) for my unpublished complex" as an error
    question and sent it whole to ``api.github.com/search/issues``. A quoted
    message is what a person pastes from a program; two specific error words
    are what a question about one says in its own words.
    """
    if error_text(text):
        return True
    return len(error_words(text)) >= 2


def error_query(text: str) -> str:
    """The shortest query that finds earlier questions about *text*, or "".

    Empty when *text* carries no real error text (``carries_error_text``):
    there is then nothing to narrow to, and narrowing anyway sent the CREST
    question "crest conformer sampling keywords" to a tracker as ``keywords``
    (measured 2026-12-05), which finds every keyword question ever asked. A
    quoted message wins (it is what the person copied); otherwise the content
    words are narrowed to the ones that say what went wrong, capped so the
    query stays short enough for a search that ranks by relevance.

    What it returns is REDACTED here, once, through the SAME ``_redact`` the
    question goes through, because this string is what every narrowed source is
    asked (`github_issue_search`, Stack Exchange, the metasearch) and the
    callers pass it straight on. It used to run ``_drop_identity`` -- paths,
    hosts and e-mails only -- so the quoted message "invalid geometry in
    /home/alice/work/mol.xyz" lost its path but kept every other private shape,
    and "error: compound DX-4471 failed for project Falcon" went to Stack
    Exchange, GitHub's issue search and the metasearch with the identifier and
    the project name in it (measured 2026-12-07).
    """
    if not carries_error_text(text):
        return ""
    quoted = error_text(text)
    if quoted:
        return _redact(quoted)
    words = [w for w in terms(text) if w in ERROR_WORDS or w in MESSAGE_WORDS]
    return _redact(" ".join(words[:6]))


def _drop_identity(text: str) -> str:
    """*text* with every shape ``_identity_hits`` names removed.

    The second caller of that one decision, so the quoted error text and the
    question cannot disagree about what a path or a host name is.
    """
    out = str(text or "")
    for hit in sorted(_identity_hits(out), key=len, reverse=True):
        out = out.replace(hit, " ")
    return " ".join(out.split())


def doi_in(text: str) -> str:
    """The DOI a question is about, or "".

    A DOI is the one private-shaped token with a public answer: it names a
    published document, so resolving it tells no third party anything the
    person did not type. ``source_apis`` already owns the definition of what
    a DOI is (``_normalise_doi`` / ``_DOI_RE``) and the resolver that answers
    it; this finds the bare form inside a sentence and hands it back
    normalised, rather than restating the pattern.
    """
    try:
        from .source_apis import _DOI_RE, _normalise_doi
    except Exception:  # best-effort: no DOI route; the question is answered as "nothing to send"
        return ""
    for token in str(text or "").split():
        candidate = _normalise_doi(token.strip(".,;:()[]<>\"'"))
        if candidate and _DOI_RE.match(candidate):
            return candidate
    return ""


def doi_subject(text: str) -> str:
    """The DOI that IS the question, or "".

    A DOI is resolved rather than searched only when nothing else in the
    question is public text a general index could use: "doi 10.1021/…" and a
    bare DOI qualify, and "the barrier height of 10.1021/…" does not, because
    that sentence is asking about the document's content and deserves a
    search of its own words. The residue is judged by ``public_query``
    itself, so this cannot disagree with what would have been sent.
    """
    doi = doi_in(text)
    if not doi:
        return ""
    rest = " ".join(str(text or "").replace(doi, " ").split())
    residue = public_query(rest)
    if residue and not is_doi_announcement(residue):
        return ""
    return doi


#: The words that ANNOUNCE a DOI or wrap it in a URL, rather than saying
#: anything a search engine could use. "doi 10.1021/…" keeps the first one.
_DOI_ANNOUNCEMENT_RE = re.compile(r"^(?:doi|dx|https?|org)$", re.IGNORECASE)


def is_doi_announcement(text: str) -> bool:
    """Whether *text* is only how a DOI was announced, not question text.

    True for ``"doi"``, ``"DOI"`` and an empty string. False as soon as one
    real word survives, which is what keeps "the barrier height of 10.1021/…"
    an ordinary question.
    """
    words = str(text or "").split()
    return all(_DOI_ANNOUNCEMENT_RE.match(w) for w in words)


# -- what a public source may receive ------------------------------------------
#
# ``web_search`` asks nine third parties, and until now each of them decided on
# its own what part of the question to carry. The issue search was narrowed to
# an error text; the repository search, DuckDuckGo, Wikipedia and OpenAlex were
# handed the question verbatim. Measured 2026-12-06 (second review of #1070),
# with every socket replaced by a recording fake:
#
#   "xtb failed with invalid geometry for compound DX-4471 from Novartis
#    batch 7"
#
# left for ``api.github.com/search/repositories``, ``duckduckgo.com``,
# ``api.duckduckgo.com``, ``en/de.wikipedia.org`` and ``api.openalex.org``
# with the compound name, the customer name and the batch number in it. Only
# Stack Exchange and the issue search got ``failed invalid``.
#
# So there is ONE function that decides, and every source calls it
# (``public_query``). It is a redaction, not an allow-list, and the difference
# is deliberate: "Was ist eine Glovebox" and "Chemotion ELN elektronisches
# Laborbuch" carry no tool and no error word, and an allow-list would send an
# empty query to every general index -- two tests pin that those questions
# still get answers. What is removed is the SHAPE of private text instead: a
# compound/batch/sample identifier (a token after a label such as "sample" or
# "batch", or a token shaped like a code), a path, an e-mail, a URL,
# and any quotation that is not an error message (a quoted compound or project
# name is the person's own text and is never forwarded on its own).

#: Words that make the token AFTER them an identifier rather than a word: a
#: person writes "compound DX-4471", "batch 7", "sample 12-A" this way.
#:
#: Only the labels that are not also ordinary words. ``charge``, ``crystal``,
#: ``ligand``, ``molecule``, ``molecules``, ``run`` and ``series`` were here and
#: were removed 2026-12-07: they are the nouns a chemistry question is written
#: with, so a rule that arms on them takes the next real word of the question.
#: ``run`` is in the list a third time as a verb ("how to run xtb in parallel").
#: What those words can still introduce -- "crystal structure prediction" --
#: keeps its next word; an identifier after them is caught by ``_ID_TOKEN`` on
#: its own shape, which needs no label.
_ID_LABELS = frozenset("""
batch compound compounds experiment job lot project sample samples
""".split())


def _names_private_thing(word: str, *, at: int,
                        after_label: bool = True) -> bool:
    """Whether *word* is the private name a label announces, not a word.

    Two things are dropped after a label: an identifier by its SHAPE, and a
    proper name by its CAPITAL -- ``project Falcon``, ``ligand Bipy``. An
    ordinary lower-case word is the question's subject and stays.

    *after_label* says whether a label word was the token just before. An
    ID-shape is dropped wherever it stands, because a bare ``DX4471`` in a
    question names a compound just as surely as ``compound DX4471`` does. What
    protects the science is the vocabulary, not the position: ``HSE06``,
    ``MCM-41``, ``SBA-15``, ``MD17`` and ``S66`` are identifier-SHAPED and are
    in ``_science_vocabulary()``, so ``is_science_word`` clears them before
    their shape is looked at. On the draft they were not in that vocabulary and
    went with every other ID shape (measured 2026-12-07, item 5 of the rework).
    Position alone cannot tell them apart from an identifier -- that was the
    point -- so a label-gated rule would have kept ``DX4471`` too.

    The capital counts only away from the start of the question and only when
    the word is not a method, a tool, a counted thing (``CO2``, ``HSE06``) or
    an acronym a person writes in capitals (``XPS``, ``NMR``): those are the
    science the query exists for, and a rule that read every capital as a name
    would drop ``XPS`` out of "sample preparation for XPS".
    """
    core = str(word or "").strip("\"'`(),;:")
    if not core:
        return False
    if is_science_word(core) or core.lower() in TOOL_WORDS:
        return False
    has_digit = any(c.isdigit() for c in core)
    if _ID_TOKEN.match(core) or _LABEL_ID_RE.match(core):
        return True
    if not after_label or at == 0 or not core[0].isupper() or core.isupper():
        return False
    # ``MP2``, ``CO2``, ``S66``: a capitalised shape carrying a number is how a
    # method, a model system or a material is written, not how a compound an
    # account is billed for is named (``DX-4471`` is caught by its shape).
    return not has_digit
#: A token whose shape is an identifier and not a word: ``DX-4471``,
#: ``DX4471``, ``AB_1234``, ``m1234``, ``7A3F-09``, ``2024-12-06``. The letter
#: class is not ``[A-Za-z]``: an identifier written in another script
#: (``ДХ-4471``) is the same identifier, and it travelled on the base because
#: only ASCII was recognised (measured 2026-12-07). ``12-A`` is the third
#: alternative: digits, a separator, a letter -- a sample code with its
#: sub-batch, which no other branch reached. A code with a numbered part after
#: it (``AB12-3``, ``DX-4471-02``) is the first alternative with that part.
_ID_TOKEN = re.compile(
    r"^(?:"
    r"[^\W\d_]{1,4}[-_]?\d{2,}[^\W_]*(?:[-_]\d+)*"   # DX-4471, ДХ-4471, AB12-3
    r"|\d{2,}[^\W\d_]{1,4}[-_]?\d*"                   # 12ab, 2024ab
    r"|\d{1,4}[-_][^\W\d_]{1,3}"                      # 12-A, 7b, 2024-Q
    r"|\d{4}-\d{2}-\d{2}"                             # a date
    r")$")
#: A path or a location on somebody's machine. Any token with a separator in
#: it that survives ``terms`` is split there first, so this reads the raw text.
#: ``_PLAIN_PATH_RE`` is the same idea for the shapes the base regex missed:
#: a bare ``dir/file`` with no leading slash, ``./x`` and ``file:///…``
#: (measured 2026-12-07: all three reached every general index). It finds
#: CANDIDATES only: a slash is also how science is written (``B3LYP/6-31G(d)``,
#: ``PBE0/def2-TZVP``, ``MeOH/H2O``, ``HOMO/LUMO``, ``SPC/E``), and reading
#: every ``X/Y`` as a path deleted the method of a method question and left
#: ``) geometry optimization`` (measured 2026-12-08). ``_reads_as_path``
#: decides which candidate is one.
_PATH_TOKEN = re.compile(r"(?:^|[\s\"'(])(/|~[/\\]|[A-Za-z]:\\|\.\./)\S+")
_PLAIN_PATH_RE = re.compile(
    r"(?:^|[\s\"'(])"                       # start, or after a delimiter
    r"(?:file://)?"
    r"(?:\.{0,2}/|[A-Za-z0-9_.-]+/)"        # ./x, ../x, /x, dir/x
    r"\S*")
#: A token ending in a file extension is a name on somebody's disk, not a
#: search word: ``run_DX4471_final.inp``, ``mycomplex_ru_secret.out``. The
#: extension list is short and closed on purpose -- a general "anything.dot"
#: would eat ``def2-TZVP`` style method names.
_FILE_NAME_RE = re.compile(
    r"\S+\.(?:inp|out|xyz|log|err|gbw|bas|pot|hess|engrad|pdb|mol2|sdf|"
    r"csv|dat|json|yaml|yml|toml|sh|py|ipynb|txt|pdf|docx)\b",
    re.IGNORECASE)
#: File names every project of a kind has, so they name no one's disk: a
#: question about packaging asks about ``setup.py`` and ``pyproject.toml``,
#: and the rule above removed them (measured 2026-12-08). Compared whole and
#: in lower case; a path in front of one (``alice/setup.py``) is not this name.
_PUBLIC_FILE_NAMES = frozenset("""
__init__.py __main__.py conftest.py setup.py pyproject.toml requirements.txt
environment.yml environment.yaml meta.yaml docker-compose.yml
docker-compose.yaml package.json cmakelists.txt
""".split())
#: A host name or an IP where the user's job ran: a dotted quad, a FULL dotted
#: host name (``hpc01.university.edu``, not ``kit.edu`` out of the middle of
#: it -- that left ``hpc01.`` behind), a ``<name>-node07`` machine, and
#: a bare ``node07``. An IPv6 address is a fifth shape and is matched as one:
#: two or more colon-separated groups of hex digits, so a bare ``fe80::1`` and
#: the link-local form ``fe80::1%eth0`` are both a location on somebody's
#: network and neither is a search term (measured 2026-12-07: both travelled).
_HOST_TOKEN_RE = re.compile(
    r"\b\d{1,3}(?:\.\d{1,3}){3}\b"                            # IPv4
    r"|\b(?:[A-Fa-f0-9]{0,4}:){2,7}[A-Fa-f0-9]{0,4}%?[\w.-]*\b"  # IPv6
    r"|\b(?:[A-Za-z][A-Za-z0-9-]*\.)+(?:edu|com|org|net|de|uk|fr|ch|at|nl"
    r"|eu|io|gov|info|biz|local|lan|internal)\b"              # an FQDN
    r"|\b[A-Za-z][A-Za-z0-9]*(?:[-_.][A-Za-z0-9]+)*[-_.]"
    r"(?:node|gpu|cpu|login)\d*\b"                            # cluster-node07
    r"|\b(?:node|gpu|cpu|login)[-_.]?\d{2,}\b")               # node07
#: A lab label written onto the identifier: ``batch7``, ``sample12``. The
#: spaced form is handled by ``_ID_LABELS``; this is the same word without the
#: space, which no separator rule can see.
_LABEL_ID_RE = re.compile(
    r"^(?:batch|sample|compound|project|run|job|lot|series|crystal|experiment"
    r"|ligand|molecule|charge)\d+$", re.IGNORECASE)
#: The first half of a SPACED identifier: ``DX`` in "DX 4471", and the same
#: written in another script (Cyrillic capitals). A short code that is not a
#: word: ASCII capitals, or letters outside ASCII at all, optionally with a
#: trailing hyphen. Deliberately NOT "any two to six letters": that matched
#: every ``vs``, ``for`` and ``of`` in a chemistry question and ate the word
#: after it (measured 2026-12-07 on the second version of this pattern).
_LABEL_CODE_RE = re.compile(r"^(?:[A-Z]{2,6}|[^\x00-\x7F]{2,6})-?$")
#: A token that could be a SMILES string: no spaces, at least six atom/ring
#: characters. Whether it IS one is decided by ``_parses_as_smiles`` (RDKit),
#: not by the presence of ``=``/``#``: measured 2026-12-07, a ring SMILES
#: written without a double bond (``C1CCCCC1O``) travelled to every general
#: index because the old rule demanded one. The shape above only bounds the
#: candidates; a method name or a material reaches the same test and fails it.
_SMILES_RE = re.compile(r"(?<![\w=#])[A-Za-z0-9@+\-\[\]()=#$]{6,}(?![\w=#])")
#: The ONE URL and e-mail patterns: ``knowledge_check``'s, reused rather than
#: restated. Two copies of "what a URL is" disagreed -- this module's accepted
#: ``https``/``www`` and let ``ftp://host/x`` through while the other took any
#: scheme (measured 2026-12-07). ``_URL_RE`` there is the wider one; it is
#: extended to ``www.`` rather than narrowed here, so the lesson checker and
#: this redaction cannot drift apart again.
_URL_TOKEN = _kc_URL_RE
_EMAIL_TOKEN = _kc_EMAIL_RE
#: A preposition that says where a labelled thing CAME FROM. The word after it
#: is a customer, a supplier or a site name -- spelled as an ordinary word, so
#: no list of identifiers can see it ("for compound DX-4471 from Novartis").
#: Only used where a label word has just been seen AND a digit-bearing token
#: before it, so an ordinary "energy of caffeine" keeps its preposition.
_NAMING_PREPOSITIONS = frozenset({
    "from", "of", "by", "bei", "von", "fuer", "for", "at",
})


# -- the science a question is about -------------------------------------------
#
# An identifier and a method name have the same SHAPE: ``DX-4471`` and
# ``B97-3c`` are both letters, a separator and digits, and so are ``M06-2X``
# and ``wB97X-D4``. Dropping by shape alone therefore deleted the subject of
# nine of fifteen realistic questions (measured 2026-12-07:
# "wB97X-D3 vs B3LYP for excited states" -> "vs B3LYP states",
# "M06-2X for thermochemistry" -> "", "UiO-66 CO2 adsorption" ->
# "CO2 adsorption").
#
# So a token that DELFIN itself knows as a functional, a basis set or a
# material is never an identifier, whatever its shape. The first two come from
# the tables the CONTROL validator already keeps -- reused rather than
# restated, so a new functional is known here the day it is known there. The
# normalisation is that module's own rule (``re.sub(r"[-_\s]", "", lower)``),
# which is why ``M06-2X`` and ``M062X`` both resolve.
_MATERIAL_NAMES = frozenset("""
UiO-66 UiO-67 UiO-68 MIL-53 MIL-100 MIL-101 MIL-125 MIL-140 ZIF-8 ZIF-67
HKUST-1 MOF-5 MOF-74 PCN-222 PCN-224 NU-1000 C60 C70 C84 graphene fullerene
fullerenes nanotube porphyrin phthalocyanine MOF MOFs COF COFs
MCM-41 MCM-48 MCM-50 SBA-15 SBA-16 ZIF-90
""".split())
#: Methods and benchmark sets that are identifier-SHAPED (letters and digits)
#: and are NOT in the CONTROL validator's tables, because they are not values a
#: CONTROL file takes: HSE06 is a plane-wave-code functional ORCA reaches
#: through ``LibXC(...)`` and DELFIN's methodology notes name but does not
#: offer as a keyword, and MD17/S66 are published test sets, not methods.
#: Named here rather than added to a table the validator uses to REFUSE a
#: CONTROL value -- a search question naming one of them lost its subject on
#: the draft (measured 2026-12-07, item 5 of the rework). The benchmark sets
#: and the force field in the second line went the same way a day later
#: (``S22 benchmark`` -> ``benchmark``, measured 2026-12-08).
_SCIENCE_EXTRA = frozenset("""
HSE03 HSE06 HSE12 MD17 S66 S66x8 QM9 QM7b ISO17
S22 S22x5 S30L X23 X40 GW100 MOR41 ROST61 OE62 GDB-13 GDB-17 GMTKN30 GMTKN55
OC20 OC22 MD22 SPICE ff14SB ff19SB ff99SB GAFF GAFF2
wB97X-D wB97X-D3 wB97X-V wB97M-V wB97X-3c
1H 2H 3H 11B 13C 14C 15N 17O 18O 19F 27Al 29Si 31P 33S 57Fe 59Co 77Se 103Rh 119Sn
125Te 129Xe 183W 195Pt 199Hg 207Pb
MGCDB84 BH76 W4-11 MB16-43 MMFF94 MMFF94s P450
""".split())
#: Programs, standards and data compilations a question cites with a version
#: or a year: ``VASP 6``, ``ISO 8601``, ``CODATA 2018``, ``G16``. Written in
#: capitals and followed by a number, they are the shape of a spaced
#: identifier (``DX 4471``), and the rule for that shape removed both halves
#: (measured 2026-12-08). Compilers and languages are ``CODE_WORDS``; the
#: programs DELFIN drives are ``TOOL_WORDS``.
_PUBLIC_NAMES = frozenset("""
VASP CASTEP CP2K GAMESS MOLCAS MOLPRO TURBOMOLE NWCHEM CHARMM GROMACS LAMMPS
NAMD G09 G16 ISO IUPAC CODATA NIST IEEE ICSD CSD PDB CUDA GCC PEP
NMR EPR ESR IR UV XPS XRD MS MD DFT TDDFT
""".split())


def _normalise_vocab(name: str) -> str:
    """The lookup key for a method name: lower case, separators removed."""
    return re.sub(r"[-_\s]", "", str(name).lower())


_VOCABULARY: frozenset[str] | None = None


def _science_vocabulary() -> frozenset[str]:
    """Every functional, basis set and material name DELFIN knows, normalised.

    Read once, lazily: ``control_validator`` is a configuration module and
    importing it at this module's import time would put it in the path of
    every search. ``except ImportError`` is not used -- a table that cannot be
    read is a reason to say so, not to quietly drop the science the tables
    exist to protect.
    """
    global _VOCABULARY
    if _VOCABULARY is None:
        from delfin.common import control_validator as _cv
        names = set(_MATERIAL_NAMES)
        names.update(_SCIENCE_EXTRA)
        names.update(_PUBLIC_NAMES)
        names.update(_cv.ORCA_FUNCTIONALS)
        names.update(_cv.ORCA_BASIS_SETS)
        _VOCABULARY = frozenset(_normalise_vocab(n) for n in names)
    return _VOCABULARY


def is_science_word(token: str) -> bool:
    """Whether *token* names a method, basis set, material, data set, nuclide
    or cluster.

    The one question that keeps an identifier-shaped method name from being
    mistaken for a compound code. Two shapes are read from the periodic table
    instead of a list (``_names_a_nuclide_or_cluster``): ``13C``/``195Pt`` and
    ``Au55``/``Mn12``.
    """
    core = str(token or "").strip("\"'`(),;:")
    if not core:
        return False
    return (_normalise_vocab(core) in _science_vocabulary()
            or _names_a_nuclide_or_cluster(core))


def _in_science_vocabulary(core: str) -> bool:
    """Whether *core* is a NAMED method, basis set, material or data set --
    the list, without the nuclide and cluster shapes ``is_science_word`` also
    reads from the periodic table."""
    return _normalise_vocab(core) in _science_vocabulary()


#: Element symbols in the periodic table's spelling, from the table
#: ``chat_media`` reads molecule files with (Z = 1..118).
_ELEMENT_Z = {sym: z for z, sym in enumerate(_ELEMENT_TABLE) if sym}
_NUCLIDE_RE = re.compile(r"^(\d{1,3})([A-Z][a-z]?)$")
_CLUSTER_RE = re.compile(r"^((?:[A-Z][a-z]?){1,2})(\d{2,3})$")


def _names_a_nuclide_or_cluster(core: str) -> bool:
    """Whether *core* is a nuclide (``13C``, ``57Fe``, ``195Pt``) or a cluster
    or count of an element (``Au55``, ``Pt13``, ``Mn12``, ``P450``).

    Both are identifier-SHAPED and both were removed (measured 2026-12-08).
    What separates them from a code is the periodic table, in its spelling:
    every symbol must be one, so ``DX4471`` (no ``D``, no ``X``), ``12b`` and
    ``AU55`` stay identifiers. A nuclide's mass number must lie between Z and
    3Z + 10, which every known nuclide does and ``99B`` does not. Two symbols
    written in capitals only (``CS12``, ``BN123``) are as much a code as a
    formula and are not read as one; a count has two or three digits, so
    ``Ni4471`` stays an identifier.
    """
    m = _NUCLIDE_RE.match(core)
    if m:
        z = _ELEMENT_Z.get(m.group(2))
        return bool(z) and z <= int(m.group(1)) <= 3 * z + 10
    m = _CLUSTER_RE.match(core)
    if not m:
        return False
    symbols = re.findall(r"[A-Z][a-z]?", m.group(1))
    if not all(sym in _ELEMENT_Z for sym in symbols) or m.group(2)[0] == "0":
        return False
    if len(symbols) == 1:
        # One symbol of ONE letter and a number is how a sample is numbered
        # (``S123``, ``C045``, ``P001``); a cluster is written with a
        # two-letter metal (``Au55``, ``Pt13``, ``Mn12``).
        return len(symbols[0]) == 2
    return not m.group(1).isupper()


def _is_public_name(core: str) -> bool:
    """Whether *core* names public science or software, never a code: a
    named method, material, data set, technique or standard
    (``_in_science_vocabulary``, which holds ``_PUBLIC_NAMES``) or a program
    DELFIN drives (``TOOL_WORDS``).

    Asked where a capitalised word is followed by a number (``ORCA 6``,
    ``CUDA 12``, ``NMR 400 MHz``). A list, not a shape: ``API 1234`` and
    ``DX 4471 K`` are a code and its number, and a unit after the number does
    not make the code a technique (measured 2026-12-08)."""
    return _in_science_vocabulary(core) or core.lower() in TOOL_WORDS


#: What a caller is told when a redaction step raised. One string, so the
#: answer ``web_search`` gives and the tests that pin it cannot drift.
REDACTION_FAILED_REASON = (
    "the private-text redaction could not run, so nothing was sent to any "
    "search source; this is a DELFIN fault, not a problem with the question")


def _identity() -> dict:
    """Home, account and machine name of the user this process runs as.

    Delegated to ``api_client._identity_for_commit_texts`` rather than read
    again here: the commit-text rule and this one must agree on who the user
    is, and a second reader is a second answer.

    Raises ``RedactionFailed`` when the lookup fails. It used to return ``{}``,
    which silently disabled every identity-shaped removal -- the caller could
    not tell "this user has no home path in the text" from "nobody looked".
    """
    try:
        from .api_client import _identity_for_commit_texts
        return dict(_identity_for_commit_texts())
    except Exception as exc:
        raise RedactionFailed(f"the identity lookup raised {type(exc).__name__}") from exc


def _identity_hits(text: str) -> list[str]:
    """Every shape in *text* that belongs to one person or one machine.

    The ONE place this is decided, for the question and for the quoted error
    text alike. It reuses ``output_guard.home_paths_in`` for what that
    function already knows (home paths, the account name, the host name) and
    adds the shapes it does not: a bare ``dir/file``, ``./x``, ``file://``,
    a file name with an extension, an FQDN/IP and a compute-node name.

    Nothing that names a method, a basis set or a material is returned, so a
    caller can drop every hit without losing the science of the question.
    """
    s = str(text or "")
    if not s:
        return []
    who = _identity()
    hits: list[str] = []
    # No handler here: a home-path pass that raises is a redaction that could
    # not run, and the caller has to hear about it (``RedactionFailed``). It
    # used to be swallowed, and the question went out with the account name in
    # it -- measured 2026-12-07 through the tool dispatch.
    from .output_guard import home_paths_in
    hits.extend(home_paths_in(s, home=who.get("home", ""),
                              account=who.get("account", ""),
                              host=who.get("host", "")))
    # Each shape with what keeps it from being read too widely: a slash that
    # writes science, a file name every project has, a module path whose
    # last part happens to be a top-level domain (``ase.io``, ``scipy.io``).
    for pattern, is_private in ((_PATH_TOKEN, None),
                                (_PLAIN_PATH_RE, _reads_as_path),
                                (_FILE_NAME_RE, _names_a_private_file),
                                (_HOST_TOKEN_RE, _names_a_host)):
        for m in pattern.finditer(s):
            hit = m.group(0).strip("\"'`()[],;").strip()
            if is_private is None or is_private(hit):
                hits.append(hit)
    out: list[str] = []
    for hit in hits:
        hit = hit.strip()
        if not hit or hit in out:
            continue
        # The shapes above already leave a method out (``_reads_as_path``
        # keeps ``def2/J``); what reaches this is an account or a machine
        # whose name IS a method or a material (a host called ``PBE0``), and
        # the method stays the question's subject.
        if is_science_word(hit):
            continue
        out.append(hit)
    # A SMILES is the user's geometry, not a search term -- unless they asked
    # to search for it. Whether a token IS one is RDKit's answer
    # (``chemdarwin.molecule.mol_from_smiles``: the one parser DELFIN already
    # uses to decide what a molecule is), not the presence of a ``=`` or a
    # ``#``: a ring SMILES written without a double bond (``C1CCCCC1O``) went
    # out whole on the base (measured 2026-12-07). A method name
    # (``B3LYP-D3(BJ)``), a functional with a number (``HSE06``) and a material
    # (``MCM-41``) do not parse and stay.
    out.extend(m.group(0) for m in _SMILES_RE.finditer(s)
               if _parses_as_molecule(m.group(0)))
    return out


#: A unit, so ``kcal/mol`` and ``mg/mL`` read as notation: ``knowledge_check``'s
#: list (what a measured value carries) and the units a ratio is built from.
_UNIT_RE = re.compile(
    rf"^(?:{_kc_UNITS}|kJ|J|mol|mmol|L|mL|g|mg|kg|s|ms|min|h|atom|cell|f\.u\.)$")
#: Abbreviations a formula is written with besides element symbols
#: (``MeOH``, ``EtOH``, ``PhH``).
_FORMULA_GROUPS = frozenset({"Me", "Et", "Pr", "Bu", "Ph", "Ac", "Bn", "Ts"})
#: A Pople or correlation-consistent basis set and its auxiliary letter
#: (``6-31G(d)``, ``6-311+G(2d,p)``); the path shape stops before a closing
#: parenthesis, so it may be missing here.
_BASIS_LIKE_RE = re.compile(r"^\d-\d{2,3}\+{0,2}G\*{0,2}(?:\([\w,+]+\)?)?$")


def _reads_as_path(hit: str) -> bool:
    """Whether a ``_PLAIN_PATH_RE`` candidate is a path, not science notation.

    A rooted candidate (``/``, ``./``, ``../``, ``~``, ``file:``) is a path.
    Otherwise notation is an allow-list: every part between the slashes must
    read as science (``_notation_part``) -- ``B3LYP/6-31G(d)``,
    ``PBE0/def2-TZVP``, ``BP86/def2-SVP/J``, ``MeOH/H2O``, ``HOMO/LUMO``,
    ``SPC/E``. A part that does not (``alice/thesis``, ``novartis/aspirin``,
    ``work/DX4471``) makes the whole candidate a path: a rule that looked for
    what a path has let every two-word folder through (measured 2026-12-08).
    The composite ``B3LYP/6-31G(d)//PBE0/def2-TZVP`` is read part by part.
    """
    h = str(hit or "").strip().strip("\"'`()[],;")
    if h.startswith(("/", "./", "../", "~", "file:")):
        return True
    if "//" in h:
        return any(_reads_as_path(part) for part in h.split("//"))
    return not all(_notation_part(seg) for seg in h.split("/"))


def _notation_part(seg: str) -> bool:
    """Whether one side of ``X/Y`` reads as science notation: a named method,
    basis set or material (``B3LYP``, ``6-31G(d)``, ``def2``), a formula of
    element symbols (``H2O``, ``N2``, ``MeOH``), or a short token in capitals
    (``HOMO``, ``QM``, ``SPC``, ``E``, ``J``)."""
    core = seg.strip("\"'`()[],;")
    if not core:
        return False
    if is_science_word(core) or _BASIS_LIKE_RE.match(core):
        return True
    if _UNIT_RE.match(core):
        return True                       # kcal/mol, kJ/mol, mg/mL, eV/atom
    if re.fullmatch(r"[A-Z][A-Z0-9]{0,4}", core):
        return True
    symbols = re.findall(r"[A-Z][a-z]?", core)
    return (bool(re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", core))
            and all(sym in _ELEMENT_Z or sym in _FORMULA_GROUPS
                    for sym in symbols))


def _names_a_private_file(hit: str) -> bool:
    """Whether a ``_FILE_NAME_RE`` hit is somebody's file, not a public name."""
    return hit.lower() not in _PUBLIC_FILE_NAMES


def _names_a_host(hit: str) -> bool:
    """Whether a ``_HOST_TOKEN_RE`` hit is a host, not a module path.

    ``ase.io``, ``scipy.io`` and ``pymatgen.io`` end in a top-level domain and
    are the I/O modules of three libraries (``ase.io.read`` lost ``ase.io`` and
    went out as ``.read``, measured 2026-12-08). Only a TWO-part name whose
    first part is a library in ``CODE_PACKAGES`` is read as one:
    ``pandas.mycompany.com`` has three parts and stays a host.
    """
    parts = hit.split(".")
    return not (len(parts) == 2 and parts[0].lower() in CODE_PACKAGES
                and parts[1].lower() == "io")


def _parses_as_molecule(token: str) -> bool:
    """Whether *token* is a SMILES string RDKit can read as a molecule.

    Imported here, not at module import time: RDKit takes about 40 ms and this
    module is imported by every search, most of which carry no SMILES. A
    question written in a language RDKit spams the log about is normal, so the
    parser's own logging is silenced for the call (``BlockLogs``), the scoped
    form ``chemdarwin.molecule`` uses rather than the process-wide switch.
    """
    try:
        from rdkit import Chem, rdBase
    except ImportError:  # no RDKit: nothing can be read as a molecule, and
        # saying so is the answer -- a shape-driven guess here would be a
        # second, weaker copy of the one parser DELFIN already depends on.
        return False
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(token) is not None


def public_query(query: str) -> str:
    """What a public search source may receive for *query*.

    Every source gets the same answer, a code host included. A code host was
    once asked with the words of a vocabulary instead (``host="code"``), and
    then with the redacted question and the vocabulary only when the
    redaction left nothing; that fallback could not run, because
    ``web_search`` returns before any source is asked when the redaction is
    empty (removed 2026-12-08). The gate that decides WHETHER to ask a code
    host (``code_question`` / ``names_code``) stays with the caller.

    *narrowed* text -- what ``error_query`` decides for a program's own
    tracker -- is NOT a parameter here. It is already redacted by ``error_query``,
    which runs this same ``_redact``, so re-redacting it is a no-op and a
    ``narrowed=`` argument was a second path nothing could tell apart
    (measured 2026-12-07: ``_redact(error_query(q)) == error_query(q)`` for
    every shape, and the test that pinned the argument could not fail). The
    parameter is gone; ``error_query`` is the one place that decides it.

    The redaction keeps the words a search engine needs -- the tool, the error
    words, the subject -- and drops the shape of what belongs to one person:
    an identifier after a label, a token shaped like an ID, a path, an e-mail,
    a URL, and a quotation that is not an error message. Nothing is invented:
    a question with nothing private in it comes back word for word, which is
    what keeps "Was ist eine Glovebox" and every topical question working.

    This bounds what an unattended request carries; it is not a proof that a
    public engine learns nothing, and a proper noun spelled as an ordinary word
    is not distinguishable from a word (see ``docs/SECURITY_MODEL.md``).
    """
    return _redact(query)


def _redact(query: str) -> str:
    """*query* with the shape of private text removed, science kept.

    The one redaction every public source's text goes through -- the question
    and the narrowed error text alike. Split out of ``public_query`` so the
    ``narrowed`` path could not stay unredacted (it did, and a path in a
    quoted message travelled with it).

    Raises ``RedactionFailed`` when a step of the redaction raises. This is the
    one place that rule is stated, so no caller can carry on with a half-
    checked text: a guard that cannot run is a refusal, not an empty answer.
    """
    try:
        return _redact_steps(query)
    except RedactionFailed:
        raise
    except Exception as exc:
        raise RedactionFailed(
            f"a redaction step raised {type(exc).__name__}") from exc


def _redact_steps(query: str) -> str:
    """``_redact``'s steps. Called only by ``_redact``, which wraps them."""
    text = " ".join(str(query or "").split())
    if not text:
        return ""
    # A quotation is the person's own text. It travels only when it IS the
    # error message, and then it is what ``error_query`` returns above; a
    # quoted compound or project name does not leave at all.
    out = _QUOTED.sub(lambda m: (m.group(0) if error_words(m.group(1)) else ""), text)
    # A URL first: it CONTAINS a path, so removing paths first cut a DOI
    # resolver link (``doi.org`` plus the identifier) into "https:// /10.1021/…"
    # and left the pieces in the query (measured 2026-12-07). Whole URLs,
    # then the shapes.
    out = _URL_TOKEN.sub(" ", out)
    out = _EMAIL_TOKEN.sub(" ", out)
    # Every path, host, file name and account name -- from the one function
    # that decides that, so a shape added there is redacted here too.
    out = _drop_identity(out)

    kept: list[str] = []
    dropped_label = False
    #: Whether the identifier this question names has been seen. The naming
    #: preposition is only meaningful directly after it: "compound DX-4471 ...
    #: from Novartis" names a customer, while "energy of caffeine" names a
    #: subject and must keep its preposition.
    saw_identifier = False
    drop_name = False
    words = out.split()
    skip_digits = False
    for i, raw in enumerate(words):
        # Surrounding QUOTES only: a method name keeps its parentheses, so
        # "B3LYP-D3(BJ)" travels whole rather than as "B3LYP-D3(BJ".
        core = raw.strip("\"'`")
        low = core.lower()
        if not core:
            continue
        if skip_digits:
            # The second half of a spaced identifier ("DX 4471", "ДХ-4471
            # written as two tokens"): the number belongs to the code before
            # it, whether or not it is hyphenated.
            skip_digits = False
            if core.strip("-").isdigit():
                saw_identifier = True
                continue
        if dropped_label and core.rstrip(".").lower() == "no" and i + 1 < len(words):
            # ``batch no. 7``: the word between the label and its number is a
            # stopword, not the thing the label introduces. It stays pending
            # rather than being read as an ordinary word, so the number after
            # it is dropped with its label.
            continue
        # A method, a basis set or a material is never an identifier, whatever
        # its shape. Checked first, and it also clears a pending label so
        # "compound B97-3c" does not eat the method name.
        # Directly after a label (``sample Au55``) only a NAMED one clears it:
        # a cluster or nuclide shape there is the sample's number.
        if is_science_word(core) and not (
                dropped_label and not _in_science_vocabulary(core)):
            dropped_label = False
            drop_name = False
            saw_identifier = False
            kept.append(core)
            continue
        # ``batch7`` / ``sample12``: the label and the number as one token.
        if _LABEL_ID_RE.match(core):
            saw_identifier = True
            continue
        if dropped_label and (low in _ID_LABELS or any(c.isdigit() for c in core)):
            # "batch 7", "sample 12-A", "compound DX-4471": the token after
            # the label is the identifier, whatever its width. (``no.`` is
            # looked through above, before this branch, so "batch no. 7" is
            # still the batch's number.)
            dropped_label = False
            saw_identifier = True
            continue
        if dropped_label:
            # What follows a label is dropped only when it LOOKS like the name
            # the label introduces: an identifier shape, or a word capitalised
            # away from the start of the question ("project Falcon", "ligand
            # bipy"). It used to be dropped whatever it was, and six of the
            # label words are ordinary chemistry nouns, so their next word went
            # with them (measured 2026-12-07: "how to run xtb in parallel" lost
            # ``xtb``, "sample preparation for XPS" lost ``preparation`` and
            # ``XPS``, "ligand field splitting" lost ``field``).
            dropped_label = False
            if _names_private_thing(core, at=i):
                saw_identifier = True
                continue
        # ``DX 4471``: a short capitalised or non-Latin code, and the NUMBER
        # that follows it as the next token. Both halves are required, or
        # ``ORCA TDDFT nroots`` would look like a code followed by a word and
        # lose ``ORCA`` (measured 2026-12-07, caught by the existing control
        # that a tool name survives).
        #
        # A name a person cites with a version, a year or a quantity has the
        # same shape and is not a code: ``ORCA 6``, ``CUDA 12``, ``ISO 8601``,
        # ``NMR 400 MHz`` (measured 2026-12-08: all lost both halves).
        if (_LABEL_CODE_RE.match(core) and i + 1 < len(words)
                and words[i + 1].strip("\"'`").strip("-").isdigit()
                and not _is_public_name(core.rstrip("-"))):
            saw_identifier = True
            skip_digits = True
            continue
        dropped_label = low in _ID_LABELS
        if _names_private_thing(core, at=i, after_label=dropped_label):
            saw_identifier = True
            continue
        # The naming preposition only ever took the word directly after the
        # identifier. On the base it also fired on a later word: "BP86 vs PBE0
        # for spin states of iron" lost "spin" because "BP86" looked like an
        # identifier and "for" looked like the preposition after it.
        if saw_identifier and low in _NAMING_PREPOSITIONS:
            drop_name = True
            continue
        if drop_name and not any(c.isdigit() for c in core):
            # The name of whoever supplied the identified thing. A customer,
            # supplier or site name is spelled as an ordinary word, so no
            # vocabulary reaches it -- this position is the only signal there
            # is. Measured 2026-12-06: "for compound DX-4471 from Novartis
            # batch 7" becomes "failed invalid geometry compound batch", which
            # is the search a general index needs and names nobody.
            drop_name = False
            saw_identifier = False
            continue
        drop_name = False
        saw_identifier = False
        kept.append(core)
    if not kept:
        # Nothing survives redaction. An empty ``q`` finds everything, so a
        # source is not asked at all rather than asked nothing.
        return ""
    return " ".join(kept)


#: REMOVED 2026-12-07 (wave w227): ``names_private_material`` lived here as a
#: TEST ORACLE and was called by nothing in the product -- a second decision
#: about what is private, able to disagree with ``public_query``'s. It now
#: lives in ``tests/test_a_public_source_receives_only_public_words.py``, built
#: from the same tables, which is where an oracle belongs. The ledger row in
#: ``tests/fixtures/unmounted_capabilities.txt`` went with it.



#: What a Sphinx index's HTML pages are served as, and where the manual's own
#: searchable text is. CREST's documentation is a Jekyll site running
#: just-the-docs: its search data (a row per section) is read from the site
#: itself, because the site has no Sphinx ``searchindex.js``.
CREST_DOCS_BASE = ("https://crest-lab.github.io/crest-docs", "crest-lab/crest-docs")
#: REMOVED 2026-12-05: ``CREST_PAGES`` and ``CREST_RAW`` named the markdown
#: sources under ``raw.githubusercontent.com``. Nothing ever fetched them --
#: ``crest_docs_search`` reads ``CREST_DOCS_BASE``'s ``search-data.json`` --
#: so the declaration only put an address on the host list that no request
#: could reach, while the host that WAS reached
#: (``crest-lab.github.io`` via ``CREST_DOCS_BASE``) was on no list at all.
#: The list is now only what is fetched; see ``search_hosts``.


#: The vowels of the snowball ``porter`` algorithm (``g_v``); a masked ``Y``
#: is deliberately not one.
_G_V = frozenset("aeiouy")
#: ``g_v_WXY``: the vowels plus the letters that behave like one at the end
#: of a short syllable (``y`` before masking, plus ``w`` and ``x``).
_G_V_WXY = frozenset("aeiouywxY")


def _porter_regions(word: str) -> tuple[int, int]:
    """``(I_p1, I_p2)``: where R1 and R2 end in *word*.

    R1 is the first non-vowel followed by a vowel followed by a non-vowel
    ("based": ``b a s`` -> 3); R2 the same rule applied after R1. Snowball
    computes both once for the whole word and then compares them with a word
    that only ever gets shorter, which is why they are positions here and not
    a mask of the tail.
    """
    n = len(word)

    def end_of_region(start: int) -> int:
        i = start
        while i < n and word[i] not in _G_V:
            i += 1
        while i < n and word[i] in _G_V:
            i += 1
        while i < n and word[i] not in _G_V:
            i += 1
        return i

    p1 = end_of_region(0)
    return p1, end_of_region(p1)


def _porter_mask_y(word: str) -> str:
    """The initial ``y`` and every ``y`` that follows a vowel become ``Y``,
    so step 1c cannot treat them as a vowel."""
    chars = list(word)
    if chars and chars[0] == "y":
        chars[0] = "Y"
    for i in range(1, len(chars)):
        if chars[i] == "y" and chars[i - 1] in _G_V:
            chars[i] = "Y"
    return "".join(chars)


def _porter_short(word: str) -> bool:
    """A short syllable at the end: consonant, vowel, consonant (snowball's
    ``shortv``, with ``g_v_WXY`` for the last letter)."""
    if len(word) < 3:
        return False
    return word[-1] not in _G_V_WXY and word[-2] in _G_V and word[-3] not in _G_V


#: ``a_0`` of the snowball script, longest suffix first.
_PORTER_PLURALS = (("sses", "ss"), ("ies", "i"), ("ss", None), ("s", ""))
#: ``a_2``, longest first.
_PORTER_VERB = ("eed", "ing", "ed")
#: ``a_1``: what is left after -ed/-ing, and what it becomes.
_PORTER_DOUBLES = frozenset({"bb", "dd", "ff", "gg", "mm", "nn", "pp", "rr", "tt"})
#: Step 2's table (snowball ``a_3``), longest suffix first.
_PORTER_STEP2 = tuple(sorted((
    ("anci", "ance"), ("enci", "ence"), ("abli", "able"), ("eli", "e"),
    ("alli", "al"), ("ousli", "ous"), ("entli", "ent"), ("aliti", "al"),
    ("biliti", "ble"), ("iviti", "ive"), ("tional", "tion"),
    ("ational", "ate"), ("alism", "al"), ("ation", "ate"),
    ("ization", "ize"), ("izer", "ize"), ("ator", "ate"),
    ("iveness", "ive"), ("fulness", "ful"), ("ousness", "ous"),
), key=lambda pair: -len(pair[0])))
#: Step 3 (snowball ``a_4``), longest suffix first.
_PORTER_STEP3 = tuple(sorted((("icate", "ic"), ("ative", ""), ("alize", "al"),
                              ("iciti", "ic"), ("ical", "ic"), ("ful", ""),
                              ("ness", "")), key=lambda pair: -len(pair[0])))
#: Step 4 (snowball ``a_5``), longest suffix first.
_PORTER_STEP4 = tuple(sorted(
    ("ic", "ance", "ence", "able", "ible", "ate", "ive", "ize", "iti", "al",
     "ism", "ion", "er", "ous", "ant", "ent", "ment", "ement", "ou"),
    key=len, reverse=True))


def porter_stem(word: str) -> str:
    """The stem a Sphinx manual's search index stores for *word*.

    Sphinx stems with the snowball ``porter`` algorithm
    (``sphinx.search.en.SearchEnglish``: ``snowballstemmer.stemmer('porter')``),
    so the only way to match a manual's index is to produce the same stems:
    it holds ``optim``, ``frequenc`` and ``conform``, and the hand-rolled
    suffix table this replaces asked for ``optimizat``, ``frequencie`` and
    ``conformer`` -- which is why "ORCA excited state optimization" ranked the
    changelog and the publication list above the optimisation chapter.

    Written out here rather than taken from ``snowballstemmer`` because this
    module runs in a bare install with no third-party package, and the
    equivalence is pinned instead by a recorded table of stems in the tests
    (``tests/test_a_manual_is_found_by_the_word_a_person_used.py``). The
    reference algorithm is Porter (1980) as the snowball ``porter`` script
    states it; every rule below is one of its steps.
    """
    if not word:
        return word
    w = _porter_mask_y(word.lower())
    p1, p2 = _porter_regions(w)

    # Step 1a: plural
    for suffix, repl in _PORTER_PLURALS:
        if w.endswith(suffix):
            if repl is not None:
                w = w[: len(w) - len(suffix)] + repl
            break

    # Step 1b: -eed, -ed, -ing
    for suffix in _PORTER_VERB:
        if not w.endswith(suffix):
            continue
        stem = w[: -len(suffix)]
        if suffix == "eed":
            if len(stem) >= p1:            # R1 holds: -eed -> -ee
                w = stem + "ee"
            break
        if not any(c in _G_V for c in stem):
            break
        w = stem
        if w.endswith(("at", "bl", "iz")):
            w += "e"
        elif w[-2:] in _PORTER_DOUBLES:
            w = w[:-1]
        elif len(w) == p1 and _porter_short(w):
            w += "e"
        break

    # Step 1c: a final y after a vowel becomes i
    if w.endswith(("y", "Y")) and any(c in _G_V for c in w[:-1]):
        w = w[:-1] + "i"

    # Steps 2 and 3: both need R1
    for table in (_PORTER_STEP2, _PORTER_STEP3):
        for suffix, repl in table:
            if w.endswith(suffix):
                if len(w) - len(suffix) >= p1:
                    w = w[: len(w) - len(suffix)] + repl
                break

    # Step 4: needs R2, and -ion only after s or t
    for suffix in _PORTER_STEP4:
        if not w.endswith(suffix):
            continue
        if len(w) - len(suffix) >= p2:
            if suffix != "ion" or w[:-3][-1:] in ("s", "t"):
                w = w[: len(w) - len(suffix)]
        break

    # Step 5a: a final e in R2, or in R1 and not a short syllable
    if w.endswith("e"):
        stem = w[:-1]
        if len(stem) >= p2 or (len(stem) >= p1 and not _porter_short(stem)):
            w = stem
    # Step 5b: a final double l in R2
    if w.endswith("ll") and len(w) - 1 >= p2:
        w = w[:-1]

    return w.replace("Y", "y")


def stem_forms(word: str) -> list[str]:
    """The forms *word* may have in a Sphinx index, in lookup order.

    Sphinx stores the stemmed AND the unstemmed word ("add stemmed and
    unstemmed as the stemmer must not remove words from search index"), so
    both are tried: the stem first, then the word as written.
    """
    stem = porter_stem(word)
    return [stem] if stem == word else [stem, word]


# -- documentation of the programs DELFIN drives --------------------------------

#: (label, base URL, words in a question that point at this manual).
DOCS: tuple[tuple[str, str, frozenset], ...] = (
    ("ORCA manual", "https://www.faccts.de/docs/orca/6.1/manual/",
     frozenset({"orca"})),
    ("xtb documentation", "https://xtb-docs.readthedocs.io/en/latest/",
     frozenset({"xtb", "gfn", "gfn2", "gfn1", "gfnff", "gfn-ff", "gfn2-xtb",
                "alpb", "gbsa"})),
    ("CENSO documentation", "https://xtb-docs.readthedocs.io/en/latest/",
     frozenset({"censo", "censo2rc", "crst", "nmrplot", "uvvisplot", "c2anmr"})),
    ("CREST documentation", CREST_DOCS_BASE[0], frozenset({"crest", "imec", "mecp",
                                                           "irmsd", "cregen", "crestopt"})),
    ("Python documentation", "https://docs.python.org/3/",
     frozenset({"python"})),
)

_INDEX_CACHE: dict[str, dict | None] = {}
_INDEX_LOCK = threading.Lock()

#: How long a manual index kept on disk stays usable. A manual is revised; an
#: index from a year ago answers with pages that no longer exist.
_INDEX_DISK_TTL_S = 14 * 24 * 3600.0

#: The whole cache directory's budget. The ORCA manual's ``searchindex.js``
#: alone is a few megabytes and a shared login home has a quota, so the
#: directory is bounded rather than allowed to grow with every manual.
_INDEX_DISK_MAX_BYTES = 64 * 1024 * 1024


def _index_cache_dir() -> Path:
    """Where a manual's downloaded index is kept between agent processes.

    Under the user's state tree, so everything that already redirects or
    sweeps ``state_paths.state_root()`` reaches this cache too, and so a
    cache file is owner-only like the rest of that tree.
    """
    return state_paths.state_root() / "cache" / "manual_index"


def _index_disk_path(base: str) -> Path:
    """The cache file of one manual, named by the manual's base URL.

    A hash and not the URL itself: a base can carry a path with ``/`` and
    ``:`` in it, which is not a filename on every filesystem DELFIN runs on.
    """
    stem = hashlib.sha256(base.encode("utf-8")).hexdigest()[:32]
    return _index_cache_dir() / f"{stem}.json"


def _parse_index(text: str) -> dict | None:
    """A Sphinx index from a ``Search.setIndex({...})`` body, or None.

    One parser for the two ways an index arrives -- downloaded just now, or
    read from the disk cache -- so a body can never be accepted by one path
    and rejected by the other.
    """
    try:
        return json.loads(text[text.index("(") + 1: text.rindex(")")])
    except (ValueError, TypeError):
        return None


def _prune_index_disk() -> None:
    """Drop the least recently used index files while the cache is over budget.

    Least recently USED, not oldest written: a manual asked every day is a
    live index and is not dropped in favour of one downloaded once in
    September. Failing to prune is not a reason to lose the index just
    fetched, so nothing here raises.
    """
    try:
        files = [p for p in _index_cache_dir().glob("*.json") if p.is_file()]
    except OSError:
        return
    sized: list[tuple[float, int, Path]] = []
    total = 0
    for path in files:
        try:
            st = path.stat()
        except OSError:
            continue
        sized.append((st.st_mtime, st.st_size, path))
        total += st.st_size
    if total <= _INDEX_DISK_MAX_BYTES:
        return
    for _mtime, size, path in sorted(sized):
        try:
            path.unlink()
        except OSError:
            continue
        total -= size
        if total <= _INDEX_DISK_MAX_BYTES:
            break
# The cap on a manual's search index lives in web_tools, which downloads it
# (``_fetch_index``): one number, read by the reader and by the parser, so a
# body can never be fetched under one limit and accepted under another.

#: Every word that names a program DELFIN drives, derived from ``DOCS`` so a
#: new manual in that table is also a word here. It is the vocabulary a code
#: host is asked with: ``xtb`` has to survive the narrowing, and it is in no
#: list of languages and no list of error words.
TOOL_WORDS = frozenset(w for _label, _base, keys in DOCS for w in keys)


def search_hosts() -> tuple[str, ...]:
    """Every host the keyless ``web_search`` sources may contact.

    Keyed engines (Google, Brave) and the general engine add their own
    endpoints when the operator configured them; those are not on this list.

    The manual bases come from ``DOCS`` -- so a source's declaration IS its
    permission, and the CREST base (``crest-lab.github.io``) is on the list
    because that is the host that is fetched; the rest are fixed APIs. A query
    is a private thing (a compound name, an error message), so the list is
    declared in one place and enforced in ``undeclared_host_reason``, which the
    fetch wrappers of ``web_tools`` call: adding a third party means editing
    this tuple, which is the point of it existing.
    """
    hosts = {"duckduckgo.com", "api.duckduckgo.com", "api.stackexchange.com",
             "api.github.com", "api.openalex.org", "en.wikipedia.org",
             "de.wikipedia.org",
             # the DOI resolver ``web_tools._doi_answer`` asks for a DOI
             # question (``source_apis.verify_doi``, Crossref)
             "api.crossref.org"}
    for _, base, _keys in DOCS:
        host = urllib.parse.urlparse(base).hostname
        if host:
            hosts.add(host)
    return tuple(sorted(hosts))


def undeclared_host_reason(url: str) -> str | None:
    """Why *url* may not be fetched by a search, or None when it may.

    A declaration nobody checks is documentation, not a boundary: the CREST
    question was answered by fetching ``crest-lab.github.io``, a host that was
    on no list, and ``raw.githubusercontent.com`` sat on the list although no
    request ever reached it (both measured 2026-12-05). This is called from the
    fetch wrappers ``_gather_and_rank`` and ``_manual_hits`` hand their
    sources, so the list is what the running request is held to rather than
    what the module happens to contain.

    Only ``https`` passes. DELFIN's own documentation is read from the local
    checkout by ``local_docs_search`` and never goes through a fetch wrapper,
    so ``file://`` has no reason to pass here, and passing it let the wrapper
    return a local file (review 2026-12-06). A URL without a host is refused
    here rather than guessed at.
    """
    try:
        parsed = urllib.parse.urlparse(str(url or ""))
    except Exception as exc:
        return f"this URL could not be parsed ({exc})"
    if parsed.scheme != "https":
        return f"only https is fetched by a search, not {parsed.scheme or 'no scheme'!r}"
    host = (parsed.hostname or "").strip().lower()
    if not host:
        return f"this URL names no host ({str(url)[:80]!r})"
    if host in search_hosts():
        return None
    return (f"{host!r} is not on the declared search hosts "
            f"({', '.join(search_hosts())})")


def names_code(words) -> bool:
    """True when *words* name a programming language, tool or file format.

    The list is ``CODE_WORDS`` in the vocabulary section at the top of this
    module -- one list, in one place. Measured 2026-12-05: every question
    reached GitHub, so a compound name or a method question left the building
    for a code host that had nothing to say about it.
    """
    return bool(set(words) & CODE_WORDS)


def _stems(word: str) -> list[str]:
    """Kept as the name earlier code and tests use; Sphinx's own stems."""
    return stem_forms(word)


def _read_index_file(path: Path) -> dict | None:
    """The index kept in *path*, or None when it is absent, stale or unreadable."""
    try:
        if time.time() - path.stat().st_mtime > _INDEX_DISK_TTL_S:
            return None
        return _parse_index(path.read_text(encoding="utf-8", errors="replace"))
    except OSError:
        return None


def _load_index(base: str, fetch: Callable, timeout_s: float) -> dict | None:
    """A manual's search index, from memory, from the disk, or downloaded.

    Kept on disk as well as in memory (measured 2026-12-08): the in-memory
    dict lived as long as one agent process, so every new session -- DELFIN
    starts one per turn -- downloaded every manual's multi-megabyte index
    again. What is cached is the INDEX the manual publishes, never a question
    and never an answer, so the privacy rule is untouched: the only thing
    that reaches the host is the index URL, which is the same every time.

    A failure is not an answer: nothing is written when the fetch raised, when
    the body is over ``_INDEX_MAX_BYTES`` or when it does not parse.
    """
    with _INDEX_LOCK:
        if base in _INDEX_CACHE:
            return _INDEX_CACHE[base]
    path = _index_disk_path(base)
    index = _read_index_file(path)
    if index is not None:
        # It was just used, and the budget drops the least recently used.
        try:
            os.utime(path, None)
        except OSError:
            pass
        with _INDEX_LOCK:
            _INDEX_CACHE[base] = index
        return index
    try:
        body = fetch(base + "searchindex.js", timeout_s)[0]
    except Exception:
        return None
    if len(body) > _INDEX_MAX_BYTES:
        return None
    text = body.decode("utf-8", errors="replace")
    index = _parse_index(text)
    if index is None:
        return None
    try:
        state_paths.write_text_atomic(path, text)
        _prune_index_disk()
    except OSError:
        # A cache that cannot be written is a slower next session, not a
        # search that fails.
        pass
    with _INDEX_LOCK:
        _INDEX_CACHE[base] = index
    return index


def _docs_quality(score: float, n_docs: int) -> float:
    """A manual page's own index score, on the 0..2 scale the other sources'
    signals use (an answered question, a starred repository).

    The index's score grows with the corpus, so it is divided by the largest
    score a single page could reach -- a word in every heading of a one-page
    manual -- and capped at 2. It ranks pages of the SAME manual against each
    other, which is all a manual source needs to say.
    """
    ceiling = max(1.0, 3.0 * math.log(1 + n_docs))
    return max(0.0, min(2.0, 2.0 * score / ceiling))


def _score_pages(query: str, pages: list[tuple[str, str, str]],
                 max_results: int) -> list[dict]:
    """Rank ``(title, url, text)`` pages by how many of the question's words
    each names, rare words counting more; the same rule ``docs_search``
    applies to a Sphinx index, for a manual whose pages are plain files.

    Extracted so both manuals are ranked by ONE rule rather than two that
    drift: the Sphinx path gets its document frequencies from the index, this
    one counts them over the pages it was handed.
    """
    words = terms(query)
    if not words or not pages:
        return []
    per_page: list[set] = []
    for _title, _url, text in pages:
        per_page.append(set(terms(text)))
    n = max(1, len(pages))
    scores: dict[int, float] = {}
    matched: dict[int, set] = {}
    for word in words:
        forms = stem_forms(word)
        df = sum(1 for have in per_page if any(f in have for f in forms)) or 1
        idf = math.log(1 + n / df)
        for i, have in enumerate(per_page):
            if any(f in have for f in forms):
                scores[i] = scores.get(i, 0.0) + idf
                matched.setdefault(i, set()).add(word)
    ranked = sorted(scores, key=lambda i: (len(matched[i]), scores[i]), reverse=True)
    hits = []
    for i in ranked[:max_results]:
        title, url, _text = pages[i]
        hits.append({"title": title[:200], "url": url,
                     "snippet": f"matches {', '.join(sorted(matched[i]))}",
                     "source": "docs"})
    return hits


def crest_docs_search(query: str, fetch: Callable, timeout_s: float,
                      max_results: int = 3) -> list[dict]:
    """The CREST documentation's own pages for *query*.

    CREST is documented in a Jekyll site (``crest-docs``, the just-the-docs
    theme), not in a Sphinx manual: there is no ``searchindex.js``, which is
    why a CREST question used to be sent to the xtb documentation and came
    back with unrelated pages. just-the-docs does ship a per-section
    ``assets/js/search-data.json``, and that is what this reads -- one
    download per process, every section of every page, each with the anchor
    of its own heading.
    """
    base = CREST_DOCS_BASE[0]
    with _INDEX_LOCK:
        cached = _INDEX_CACHE.get(base)
    if cached is None:
        try:
            body = fetch(base + "/assets/js/search-data.json", timeout_s)[0]
            if len(body) <= _INDEX_MAX_BYTES:
                cached = json.loads(body.decode("utf-8", errors="replace"))
        except Exception:
            cached = None
        if cached is not None:
            with _INDEX_LOCK:
                _INDEX_CACHE[base] = cached
    if not cached:
        return []
    pages: list[tuple[str, str, str]] = []
    try:
        for row in (cached.values() if isinstance(cached, dict) else cached):
            if not isinstance(row, dict):
                continue
            url = str(row.get("url") or "")
            title = _plain(str(row.get("title") or row.get("doc") or ""))
            doc = _plain(str(row.get("doc") or ""))
            text = _plain(str(row.get("content") or ""))
            if not url.startswith("https://"):
                continue
            pages.append((f"CREST documentation -- {doc} -- {title}" if doc else title,
                          url, text))
    except AttributeError:
        return []
    hits = _score_pages(query, pages, max_results)
    for hit in hits:
        hit["snippet"] = "CREST documentation: " + hit["snippet"]
    return hits


#: DELFIN's own documentation, relative to the repository root. Read from
#: disk, never fetched: these are the files the checkout the agent is running
#: in already holds, and a question about DELFIN must not need the network.
DELFIN_DOC_FILES: tuple[str, ...] = (
    "docs/USER_MANUAL.md", "docs/SETTINGS_AND_SETUP.md",
    "docs/WORKFLOW_CONNECTIVITY.md", "docs/RETRY_LOGIC.md",
    "docs/TROUBLESHOOTING.md", "docs/agent_experiments.md",
    "docs/methodology.md", "docs/RELEASING.md", "docs/SECURITY_MODEL.md",
    "docs/MAIN_PROTECTION.md", "README.md", "CHANGELOG.md",
)
#: Words that send a question to DELFIN's own documentation.
DELFIN_KEYS = frozenset({"delfin", "control", "occupier", "recalc", "occupier.txt",
                         "pipeline", "orca5", "smart"})


def _repo_root() -> str | None:
    """The checkout this module is running from, or None when installed.

    ``delfin/agent/search_sources.py`` -> the directory two levels above
    ``delfin``. A wheel install has no docs/ next to the package, and then
    this source is simply not asked.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(os.path.dirname(here))
    return root if os.path.isdir(os.path.join(root, "docs")) else None


def local_docs_search(query: str, max_results: int = 3,
                      root: str | None = None) -> list[dict]:
    """DELFIN's own manual for *query*, read from the local checkout.

    No request: a question about DELFIN ("what does OCCUPIER do", "which
    CONTROL key sets the number of cores") was answered by OpenAlex papers
    and Wikipedia, because DELFIN's documentation was not a source at all.
    Each hit carries the section heading it matched, so the answer can be
    cited the way ``read_section`` expects.
    """
    base = root or _repo_root()
    if not base:
        return []
    pages: list[tuple[str, str, str]] = []
    for rel in DELFIN_DOC_FILES:
        path = os.path.join(base, rel)
        try:
            with open(path, encoding="utf-8", errors="replace") as handle:
                text = handle.read(400_000)
        except OSError:
            continue
        # Each section is a page of its own, so the link names the heading.
        for heading, body in _markdown_sections(text):
            anchor = re.sub(r"[^a-z0-9]+", "-", heading.lower()).strip("-")
            # A path relative to the checkout, never the absolute one: this hit
            # is handed to the MODEL, and the absolute path carried the home
            # directory and the account name of whoever runs DELFIN (measured
            # 2026-12-06: ``file:///home/<account>/.../docs/USER_MANUAL.md#...``
            # in a tool result). ``rel`` is what a person reads and what
            # ``read_file`` takes.
            url = f"docs:delfin/{rel}" + (f"#{anchor}" if anchor else "")
            pages.append((f"DELFIN: {rel.rsplit('/', 1)[-1]} -- {heading}",
                          url, heading + " " + body))
    hits = _score_pages(query, pages, max_results)
    for hit in hits:
        hit["source"] = "docs:delfin"
        hit["snippet"] = "DELFIN's own documentation: " + hit["snippet"]
    return hits


def _markdown_sections(text: str) -> list[tuple[str, str]]:
    """``(heading, body)`` per Markdown heading; the text before the first
    heading is filed under ``opening``.

    The heading rule is ``indexer._markdown_headings`` -- one rule for both
    readers, so a heading this search names for a ``file://`` anchor is the
    same heading the search index stores a section under. This function only
    shapes that result: a body without its heading line (the caller puts the
    heading in the page title) and the preamble under ``opening``.
    """
    from delfin.doc_server.indexer import _markdown_headings

    text = text or ""
    headings = _markdown_headings(text)
    out: list[tuple[str, str]] = []
    if not headings:
        # An empty file has no section at all, not an empty ``opening``: a
        # page whose only word is ``opening`` would answer that word.
        return [("opening", text)] if text else []
    if headings[0][1] > 0:
        out.append(("opening", text[:headings[0][1]]))
    for i, (_level, _start, title, body_start) in enumerate(headings):
        end = headings[i + 1][1] if i + 1 < len(headings) else len(text)
        out.append((title, text[body_start:end]))
    return out


def docs_search(query: str, label: str, base: str, fetch: Callable,
                timeout_s: float, max_results: int = 3) -> list[dict]:
    """Pages of one manual for *query*, through its Sphinx search index:
    pages weighted by how rare each matched word is, a word in a heading
    counting three times; each page linked at its best-matching section."""
    index = _load_index(base, fetch, timeout_s)
    if not index:
        return []
    try:
        docnames = index["docnames"]
        titles = index.get("titles") or docnames
        all_terms, title_terms = index.get("terms") or {}, index.get("titleterms") or {}
        alltitles = index.get("alltitles") or {}
    except (KeyError, TypeError):
        return []
    n_docs = max(1, len(docnames))
    words = [w for w in terms(query) if w not in TOOL_WORDS
             or len(terms(query)) == 1]
    scores: dict[int, float] = {}
    matched: dict[int, set] = {}
    for word in words:
        for form in _stems(word):
            body_docs = all_terms.get(form)
            head_docs = title_terms.get(form)
            if body_docs is None and head_docs is None:
                continue
            as_list = lambda v: v if isinstance(v, list) else [v]  # noqa: E731
            body_docs, head_docs = as_list(body_docs or []), as_list(head_docs or [])
            df = len(set(body_docs) | set(head_docs)) or 1
            idf = math.log(1 + n_docs / df)
            for d in body_docs:
                scores[d] = scores.get(d, 0.0) + idf
                matched.setdefault(d, set()).add(word)
            for d in head_docs:
                scores[d] = scores.get(d, 0.0) + 3 * idf
                matched.setdefault(d, set()).add(word)
            break
    for d, name in enumerate(docnames):
        path_words = set(terms(str(name).replace("/", " ").replace("_", " ")))
        for word in words:
            if word in path_words:
                n_path = sum(1 for other in docnames if word in str(other).lower())
                scores[d] = scores.get(d, 0.0) + 3 * math.log(1 + n_docs / max(1, n_path))
                matched.setdefault(d, set()).add(word)
    if not scores:
        return []
    # A page that names more of the question beats one that names one rare
    # word many times.
    ranked = sorted(scores, key=lambda d: (len(matched[d]), scores[d]), reverse=True)
    hits = []
    stemmed_words = {f for w in words for f in _stems(w)}
    for d in ranked[:max_results]:
        url = base + docnames[d] + ".html"
        best, best_overlap = "", 0
        for section, places in alltitles.items():
            for place in places:
                if place and place[0] == d:
                    # Compare stems, not spellings: a heading says
                    # "Optimization" where the question said "optimize".
                    overlap = sum(1 for w in terms(section)
                                  if set(_stems(w)) & stemmed_words)
                    if overlap > best_overlap:
                        best, best_overlap = (section, place[1]), overlap
        title = _plain(str(titles[d]))
        if best and best[1]:
            url += "#" + str(best[1])
            title = f"{title} -- {_plain(best[0])}"
        hits.append({"title": title[:200], "url": url,
                     # The words this page matched, and NOT the sentence
                     # "</label>: matches <words>". The ranking below counts
                     # how much of the question a hit's snippet names, so a
                     # snippet that repeats the matched words made every
                     # manual hit relevant by construction: "crest conformer
                     # search" ranked "Abbreviations" first on the real xtb
                     # index (measured 2026-12-05). ``_quality`` carries the
                     # index's own score, which is what the ranking uses.
                     "snippet": f"{label} index: " + ", ".join(sorted(matched[d])),
                     "source": "docs",
                     "_matched": set(matched[d]),
                     "_quality": _docs_quality(scores[d], n_docs)})
    return hits


# -- what others asked before --------------------------------------------------

#: Stack Exchange sites and the words that send a question there.
SE_SITES: tuple[tuple[str, frozenset], ...] = (
    ("stackoverflow", frozenset()),             # only for a code question (code_question)
    ("unix", frozenset({"slurm", "sbatch", "squeue", "scancel", "srun", "bash",
                        "shell", "linux", "ssh", "tmux", "cron", "rsync",
                        "chmod", "grep", "sed", "awk", "systemd"})),
    ("mattermodeling", frozenset({"orca", "xtb", "dft", "tddft", "basis",
                                  "functional", "gaussian", "turbomole", "crest",
                                  "conformer", "conformers", "casscf", "ccsd",
                                  "dispersion", "solvation", "cpcm", "smd",
                                  "geometry", "optimization", "frequency",
                                  "frequencies", "spin", "multiplicity"})),
)


#: The largest a gzip-compressed API body may expand to. A search index is
#: capped at ``_MAX_BYTES`` before JSON, and its compressed body is under a
#: megabyte, so 8 MB is the same order of magnitude as what a real answer
#: takes. Measured 2026-12-05: a 194 KB body was decompressed to 200 MB with
#: no cap at all, because ``gzip.decompress`` has none.
_MAX_JSON_BYTES = _INDEX_MAX_BYTES


def _json(body: bytes) -> dict:
    """Parse an API body, decompressing gzip up to ``_MAX_JSON_BYTES``.

    ``gzip.decompress`` expands whatever it is given; a source that answers
    with a compression bomb would cost the memory before any size check could
    run. The decompressor is therefore given the output limit itself, and a
    body that would exceed it is refused instead of truncated: a truncated
    index is not a smaller index, it is a parse error.
    """
    if body[:2] == b"\x1f\x8b":                  # the API always gzips
        inner = zlib.decompressobj(wbits=31)
        try:
            body = inner.decompress(body, _MAX_JSON_BYTES + 1)
        except zlib.error as exc:
            raise ValueError(f"compressed body could not be read: {exc}") from exc
        if len(body) > _MAX_JSON_BYTES:
            raise ValueError(
                f"compressed body expands past {_MAX_JSON_BYTES} bytes; refused")
    return json.loads(body.decode("utf-8", errors="replace"))


#: When the Stack Exchange API may be asked again: a ``backoff`` in its answer
#: or a spent quota stops the site for every later search in this process.
#: Keyless access is 300 requests a day per address, and on a cluster login
#: node that address is shared, so the quota is spent by other people.
_SE_BACKOFF_UNTIL: dict[str, float] = {}
#: When the spent quota is forgotten: the API's own day is UTC, so the first
#: answer after the next UTC midnight may be asked for. Measured 2026-12-05: a
#: plain ``True`` was never cleared, so one zero quota turned Stack Exchange
#: off for the rest of a long-lived process -- a dashboard or agent session
#: that ran over midnight lost the source although its quota had reset.
_SE_QUOTA_RESET_AT: float | None = None
_SE_LOCK = threading.Lock()


def _utc_now() -> float:
    """Seconds on the UTC wall clock, as a seam a test can move."""
    return time.time()


def _next_utc_midnight(now: float | None = None) -> float:
    """The UTC midnight after *now* (seconds since the epoch)."""
    now = _utc_now() if now is None else now
    return (math.floor(now / 86400.0) + 1) * 86400.0


def _quota_is_spent() -> bool:
    """Whether the remembered quota is still spent; clears it after the reset.

    The quota is per UTC day, so a "spent" flag without a clock is a promise
    the API does not make: it is held only until the next UTC midnight.
    """
    global _SE_QUOTA_RESET_AT
    with _SE_LOCK:
        reset_at = _SE_QUOTA_RESET_AT
        if reset_at is None:
            return False
        if _utc_now() >= reset_at:
            _SE_QUOTA_RESET_AT = None
            return False
    return True


def _quota_reset_left() -> float:
    """Seconds until the remembered reset, 0 when nothing is remembered.

    Locked on its own: ``stack_exchange_paused`` used to read the global a
    second time outside the lock, so a concurrent ``forget`` could turn the
    value back into ``None`` between the two reads.
    """
    with _SE_LOCK:
        reset_at = _SE_QUOTA_RESET_AT or 0.0
    return max(0.0, reset_at - _utc_now())


def stack_exchange_paused(site: str = "") -> str | None:
    """Why Stack Exchange (or one ``site`` of it) may not be asked now, or
    None. Empty ``site`` asks about the whole API."""
    now = time.monotonic()
    if _quota_is_spent():
        return ("the API quota is spent until the next UTC midnight "
                f"({_quota_reset_left():.0f} s)")
    with _SE_LOCK:
        until = _SE_BACKOFF_UNTIL.get(site or "") or _SE_BACKOFF_UNTIL.get("")
    if until and until > now:
        return f"backing off for another {until - now:.0f} s"
    return None


def _note_se_answer(site: str, data: dict) -> None:
    """Record what a Stack Exchange answer said about asking again."""
    global _SE_QUOTA_RESET_AT
    backoff = int(data.get("backoff") or 0)
    quota = data.get("quota_remaining", None)
    with _SE_LOCK:
        if backoff > 0:
            until = time.monotonic() + backoff
            _SE_BACKOFF_UNTIL[site] = max(_SE_BACKOFF_UNTIL.get(site, 0.0), until)
            if data.get("error_name") == "throttle_violation":
                _SE_BACKOFF_UNTIL[""] = max(_SE_BACKOFF_UNTIL.get("", 0.0), until)
        if quota is not None:
            try:
                if int(quota) <= 0:
                    # Remember WHEN, not merely that: the API's quota resets
                    # at the next UTC midnight.
                    _SE_QUOTA_RESET_AT = max(_SE_QUOTA_RESET_AT or 0.0,
                                             _next_utc_midnight())
            except (TypeError, ValueError):
                pass


def forget_stackexchange_pause() -> None:
    """Forget every recorded pause (a new day, a test, a fresh key)."""
    global _SE_QUOTA_RESET_AT
    with _SE_LOCK:
        _SE_BACKOFF_UNTIL.clear()
        _SE_QUOTA_RESET_AT = None


def stackexchange_search(query: str, site: str, fetch: Callable,
                         timeout_s: float, max_results: int = 3) -> list[dict]:
    """Questions on one Stack Exchange site, most relevant first."""
    paused = stack_exchange_paused(site)
    if paused:
        return []
    try:
        url = "https://api.stackexchange.com/2.3/search/advanced?" + urllib.parse.urlencode({
            "order": "desc", "sort": "relevance", "q": query, "site": site,
            "pagesize": max(1, min(int(max_results), 10))})
        data = _json(fetch(url, timeout_s)[0])
    except Exception:
        return []
    if isinstance(data, dict):
        # An answer that carries a backoff or a spent quota is not a "no
        # results" answer, and the next question must not be asked either.
        _note_se_answer(site, data)
    hits = []
    for item in data.get("items") or []:
        title = _unescape(str(item.get("title") or "")).strip()
        link = str(item.get("link") or "")
        if not title or not link.startswith("https://"):
            continue
        answered = "answered" if item.get("is_answered") else "unanswered"
        tags = ", ".join(item.get("tags") or [])[:120]
        hit = {"title": title, "url": link,
               "snippet": f"{site}: {answered}, score {item.get('score', 0)}"
                          + (f"; tags: {tags}" if tags else ""),
               "source": f"stackexchange:{site}",
               "_quality": (1.0 if item.get("is_answered") else 0.0)
               + min(2.0, max(0, int(item.get("score") or 0)) / 10)}
        # The day the API states the question was asked or last active.
        stamp = (_day_stamp(item.get("last_activity_date"))
                 or _day_stamp(item.get("creation_date")))
        if stamp:
            hit["date"] = stamp
        hits.append(hit)
    return hits


def github_search(query: str, fetch: Callable, timeout_s: float,
                  max_results: int = 3) -> list[dict]:
    """Repositories on GitHub (no key: ten searches a minute per address)."""
    try:
        url = "https://api.github.com/search/repositories?" + urllib.parse.urlencode({
            "q": query, "per_page": max(1, min(int(max_results), 10))})
        data = _json(fetch(url, timeout_s)[0])
    except Exception:
        return []
    hits = []
    for repo in data.get("items") or []:
        name, link = str(repo.get("full_name") or ""), str(repo.get("html_url") or "")
        if not name or not link.startswith("https://github.com/"):
            continue
        desc = str(repo.get("description") or "").strip()
        hit = {"title": name, "url": link,
               "snippet": (desc[:220] + f" ({repo.get('stargazers_count', 0)} stars)").strip(),
               "source": "github",
               "_quality": min(2.0, math.log10(1 + int(repo.get("stargazers_count") or 0)) / 2)}
        # The day the API says it last changed: a repository answer from 2019
        # is a different answer from one updated last week. The day, not the
        # second, because that is the precision the stamp supports here.
        stamp = _day_stamp(repo.get("updated_at"))
        if stamp:
            hit["date"] = stamp
        hits.append(hit)
    return hits


def github_issue_search(query: str, fetch: Callable, timeout_s: float,
                        max_results: int = 3) -> list[dict]:
    """Issues and pull requests on GitHub (no key: ten searches a minute).

    A program's error message is usually answered in its own tracker, not in
    a repository description: "ORCA: the run aborted" was answered by
    whichever repository the words happened to describe. Issues are asked
    only where the question names a program, so an ordinary question does not
    spend the rate limit on a tracker.
    """
    try:
        url = "https://api.github.com/search/issues?" + urllib.parse.urlencode({
            "q": query, "per_page": max(1, min(int(max_results), 10)),
            "sort": "relevance"})
        data = _json(fetch(url, timeout_s)[0])
    except Exception:
        return []
    hits = []
    for item in data.get("items") or []:
        title = str(item.get("title") or "").strip()
        link = str(item.get("html_url") or "")
        repo = str((item.get("repository_url") or "").rsplit("/repos/", 1)[-1])
        if not title or not link.startswith("https://github.com/"):
            continue
        state = str(item.get("state") or "")
        comments = int(item.get("comments") or 0)
        body = str(item.get("body") or "")[:200]
        hit = {"title": title[:200], "url": link,
               "snippet": (f"{repo}: {state}, {comments} comments"
                           + (f"; {body}" if body else ""))[:300],
               "source": "github:issues",
               "_quality": (1.0 if state == "closed" else 0.0)
               + min(2.0, comments / 5)}
        # An issue's own stamps: the day it was last touched when the API
        # says, else the day it was opened. Its answer to an error message is
        # worth more when someone hit it recently.
        stamp = (_day_stamp(item.get("updated_at"))
                 or _day_stamp(item.get("created_at")))
        if stamp:
            hit["date"] = stamp
        hits.append(hit)
    return hits


# -- the general web, when one of its engines answers ---------------------------

#: The engines the metasearch may name. An explicit list and not ``auto``:
#: the library treats ``auto`` as "every engine it happens to ship", shuffled
#: per call and widened when a range is short, and it impersonates a random
#: browser while doing it. A search tool that says it is DELFIN picks its
#: engines by name.
METASEARCH_BACKENDS = ("bing", "brave", "duckduckgo", "mojeek", "wikipedia")


def metasearch_enabled() -> bool:
    """Whether the person switched the metasearch on by name.

    OFF unless asked for by name: ``agent.web_metasearch`` in the settings
    file, or ``DELFIN_WEB_METASEARCH=on`` for a scripted run. An installed
    ``ddgs`` is not consent -- it is a package that asks third-party engines
    under a browser identity of its own.
    """
    env = os.environ.get("DELFIN_WEB_METASEARCH", "").strip().lower()
    if env:
        return env in ("on", "1", "yes", "true")
    try:
        from delfin.user_settings import load_settings
        agent = (load_settings() or {}).get("agent") or {}
        return bool(agent.get("web_metasearch", False))
    except Exception:
        return False


def metasearch(query: str, timeout_s: float, max_results: int = 6) -> list[dict]:
    """Results of the large web engines through ``ddgs``, or [] when the
    metasearch is off, the library is not installed, or no engine answered in
    time."""
    if not metasearch_enabled():
        return []
    try:
        from ddgs import DDGS  # optional dependency
    except Exception:
        return []
    try:
        # ``timeout_s`` is what is LEFT of the search's one limit; an int
        # conversion of the caller's request would let a slow engine run past
        # the deadline the caller is holding.
        rows = DDGS(timeout=max(1, int(timeout_s))).text(
            query, max_results=max_results,
            backend=",".join(METASEARCH_BACKENDS)) or []
    except Exception:
        return []
    hits = []
    for row in rows:
        link = str(row.get("href") or row.get("url") or "")
        title = str(row.get("title") or "").strip()
        if title and link.startswith(("https://", "http://")):
            hits.append({"title": title[:200], "url": link,
                         "snippet": str(row.get("body") or "")[:300],
                         "source": "web"})
    return hits


# -- asking them together --------------------------------------------------------

#: What makes a question a code question: a word from ``CODE_QUESTION_WORDS``
#: (built into its regex in the vocabulary section above), or a token that
#: only code has -- a dotted or underscored name, a path, a flag, a call.
#: ``stack trace`` used to be matched as ``stack ?trace``, which also matched
#: the two words apart; it is one phrase in the list now.
_CODE_QUESTION_TOKEN = re.compile(r"[A-Za-z_][\w]*(?:[._:/][\w]+)+|(?<!\w)--?[A-Za-z][\w-]*|\w+\(\)")


def code_question(query: str) -> bool:
    """Whether *query* reads like a question about code or an error message."""
    q = query or ""
    return bool(_CODE_QUESTION_WORDS_RE.search(q) or _CODE_QUESTION_TOKEN.search(q))


def gather(query: str, fetch: Callable, timeout_for: Callable[[], float | None],
           max_results: int = 8, extra: dict | None = None,
           always: list[dict] | None = None,
           metadata: dict | None = None) -> dict[str, list[dict]]:
    """Ask every source that fits *query* at once; {source: hits}.

    ``timeout_for()`` gives each request what is left of the search's time
    limit (None: nothing is left, the request is not sent); the calling
    context is carried into the worker threads so that limit is the one the
    whole search shares. ``always`` are hits already found (DELFIN's own
    documentation, read from disk) which are returned under their own key
    whatever the network does.

    ``metadata``, when given, receives ``sources_asked`` (every source that
    was started) and ``sources_failed`` ({source: kind of failure}). It is an
    out-parameter and not a second return value: what a caller receives here
    is the hits, and changing that would change the question every existing
    caller asks.
    """
    qterms = set(terms(query))
    jobs: dict[str, Callable[[float], list[dict]]] = {}
    for label, base, keys in DOCS:
        if not qterms & keys:
            continue
        if label.startswith("CREST"):
            jobs["CREST documentation"] = lambda t: crest_docs_search(query, fetch, t)
        else:
            jobs[label] = (lambda t, label=label, base=base:
                           docs_search(query, label, base, fetch, t))
    # A real error text -- a quoted message, or at least two specific error
    # words -- is what Stack Exchange and GitHub's issue search are asked
    # about, and they are asked with the narrowed text rather than with the
    # whole paste ("ORCA terminated normally is missing ..." finds nothing as
    # one long query). ``error_query`` is "" when there is nothing real to
    # narrow to, so a caller can still choose the question itself; GitHub's
    # issue search treats that "" as "do not ask me at all".
    #
    # Both strings are ALREADY redacted: ``error_query`` through the same
    # ``_redact`` the question goes through, ``public_query`` by definition.
    # The narrowed text is handed to the sources from here, and this is the only
    # place that decides it -- there is no second argument to pass it through.
    asked = error_query(query)
    public = public_query(query)
    narrowed = asked or public
    # The general programming places (Stack Overflow; GitHub below) only for
    # a question that reads like code or an error message: any other
    # question -- a compound, a person's plan -- would reach two more third
    # parties for nothing they can answer.
    code = code_question(query) or names_code(qterms)
    for site, keys in SE_SITES:
        if (qterms & keys) if keys else code:
            # Never an empty query: a site asked only because the question
            # reads like code is asked with the question when no error text
            # was found ("why is my ORCA job not starting" used to leave the
            # error narrowing to word "not", and to send nothing). What it is
            # asked is ``public_query``'s answer, so the compound name and the
            # batch number in that question do not travel either.
            if not narrowed:
                continue
            jobs[f"stackexchange:{site}"] = (lambda t, site=site, q=narrowed:
                                             stackexchange_search(q, site, fetch, t))
    # GitHub's repository search is asked only for a question that names a
    # language or a tool. Every question used to be sent there, which put a
    # private compound name in front of a code host that had nothing to say
    # about it (measured 2026-12-05: 10 requests to 8 hosts for one question,
    # GitHub one of them whether or not the question was about code).
    #
    # It is asked with ``public_query``'s words, not with the question: this
    # was the last source given the whole text, so "xtb failed with invalid
    # geometry for compound DX-4471 from Novartis batch 7" reached
    # ``api.github.com/search/repositories`` verbatim (measured 2026-12-06).
    if code and public:
        jobs["github"] = lambda t: github_search(public, fetch, t)
    # Its ISSUE search answers a different question -- a program's own error
    # message -- so it needs BOTH a program named in the question and a real
    # error text to narrow to, and it is sent nothing but that narrowed text.
    # The gate used to be the bare presence of a program word, so a private
    # chemistry question naming a program was sent whole to a code host
    # (measured 2026-12-05: "ORCA optimisation of
    # tris(bipyridine)ruthenium(II) for my unpublished complex" reached
    # ``api.github.com/search/issues`` verbatim).
    if asked and (qterms & TOOL_WORDS):
        jobs["github:issues"] = lambda t: github_issue_search(narrowed, fetch, t)
    # The metasearch walks third-party engines turned off unless the person
    # asked for them by name; when it does run it is a general index, so it is
    # told the redacted question and not the person's own text.
    if narrowed:
        jobs["web"] = lambda t: metasearch(narrowed, t, max_results)
    # Hits already found by the caller (DELFIN's own documentation, read from
    # disk) are returned under their own key whatever the network does.
    for label, hits in (always or []):
        jobs[label] = (lambda t, hits=hits: hits)
    jobs.update(extra or {})

    results: dict[str, list[dict]] = {}
    #: Every source that was actually started, and every one of those that
    #: FAILED -- named, never folded into an empty result. A source that raised
    #: and a source that found nothing both answer ``[]``, and that is the
    #: difference between "the literature has nothing" and "OpenAlex could not
    #: be reached". ``_accounting`` hands both to the caller.
    asked: list[str] = []
    failed: dict[str, str] = {}
    lock = threading.Lock()

    def run(name: str, job: Callable[[float], list[dict]]) -> None:
        t = timeout_for()
        if t is None:
            return
        with lock:
            asked.append(name)
        try:
            hits = job(t) or []
        except Exception as exc:
            # The KIND is said, the message is not: an exception's text can
            # carry a host, a path or an account name and this reaches the
            # model and the transcript.
            with lock:
                failed[name] = _failure_kind(exc)
            hits = []
        with lock:
            results[name] = hits

    # The pool is NOT a context manager, and that is the whole fix. Leaving a
    # ``with`` block calls ``shutdown(wait=True)``, which waits for every
    # worker whatever the deadline said -- measured 2026-12-05 with a fake
    # ddgs that slept: 4.0 s of work at a 2 s limit, 8.0 s at 4 s, and about a
    # minute at the default 15 s, all of it *after* ``wait`` had returned.
    #
    # So: wait until the SEARCH's one limit is spent, then
    # ``shutdown(wait=False)``. A worker still running is left to finish (or
    # to its own socket timeout) and its answer is simply not collected; what
    # was found by the deadline is what the caller gets, which is what
    # ``web_search`` promises.
    #
    # The limit to wait for is the search's, not one request's.
    # ``timeout_for()`` answers "what may the NEXT request have", so it falls
    # to the per-request timeout while the search still has time left; waiting
    # that long ended the search at half its budget, and the caller then
    # narrowed the query with the budget unspent (a second OpenAlex request)
    # and was told nothing about a time limit it had not reached. Asking it
    # instead of assuming: keep waiting while it still returns a value, and
    # stop the moment it says the limit is gone -- which is also what marks
    # the budget spent, so the caller is told.
    if timeout_for() is None:
        return {}
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=max(1, len(jobs)))
    try:
        futures = [pool.submit(contextvars.copy_context().run, run, name, job)
                   for name, job in jobs.items()]
        while True:
            _done, pending = concurrent.futures.wait(futures, timeout=0.05)
            if not pending or timeout_for() is None:
                break
    finally:
        pool.shutdown(wait=False, cancel_futures=True)
    with lock:
        # The accounting is kept on the returned dict rather than added as a
        # second return value, which would have changed what every existing
        # caller of ``gather`` receives. ``_ss_accounting`` reads it back.
        #
        # It is MERGED, not replaced: a caller may already have named a source
        # it asked outside this pool (a reader that reports its own failure, a
        # manual merged in afterwards), and overwriting the dict here would
        # throw those names away -- which is how a failing OpenAlex read as an
        # empty answer again.
        found = {k: v for k, v in dict(results).items() if v}
        if metadata is not None:
            known = metadata.setdefault("sources_asked", [])
            known.extend(n for n in asked if n not in known)
            metadata.setdefault("sources_failed", {}).update(failed)
        return found


#: How much a source's kind of answer is worth before its words are counted.
#: GitHub is 0 and not 0.5: a repository that merely shares a name with the
#: subject is not an answer about it ("Was ist eine Glovebox" put
#: ``acme/glovebox``, a sandbox for shell scripts, above the article,
#: measured 2026-12-05). And GitHub is now only asked for a code question
#: (``names_code``), where the name match is meaningful -- so nothing is lost
#: by ranking on the words alone there.
_PRIOR = {"docs": 2.0, "web": 1.5, "stackexchange": 1.0, "github": 0.0,
          "wikipedia": 0.5, "openalex": 0.5}

#: Pages that are a manual's housekeeping rather than its content. A Sphinx
#: index matches "search" in every changelog entry, so "crest conformer
#: search" ranked "Abbreviations" and "DFTB+ 21.2 released" above the page
#: that answers it. They are ranked, not dropped: a question about the version
#: history is a real question.
_LOW_VALUE = re.compile(
    r"(^|/)(abbreviations?|bibliograph\w*|changelogs?|changes|cite|glossar\w*|"
    r"publications?|release[-_]?notes?|references|versions?)(\.|/|$)", re.I)
_LOW_VALUE_PENALTY = 1.5


def _prior(source: str) -> float:
    return _PRIOR.get(source.split(":", 1)[0], 0.0)


def _doi_key(url: str) -> str:
    """The DOI a hit's URL resolves, normalised, or "" when it holds none.

    Two indexes describe one paper with two URLs -- OpenAlex answers with the
    DOI as the registrar spells it, Crossref with the lower-case form, a
    publisher or a Wikipedia citation with ``dx.doi.org`` or ``http``. A DOI
    is case-insensitive, so all of those name ONE document, and ``rank``
    (which de-duplicates by URL) served the same work two or three times.

    The rule for what a DOI is lives in ``source_apis``; this only takes the
    last path segment and hands it there, the way ``doi_in`` already does.
    """
    text = str(url or "").strip()
    parsed = urllib.parse.urlparse(text if "//" in text else "https://" + text)
    host = parsed.hostname or ""
    if host not in ("doi.org", "dx.doi.org", "www.doi.org"):
        return ""
    try:
        from .source_apis import _DOI_RE, _normalise_doi
    except Exception:  # best-effort: without the rule, no de-duplication
        return ""
    candidate = _normalise_doi(parsed.path.lstrip("/").rstrip("/"))
    return candidate if candidate and _DOI_RE.match(candidate) else ""


def rank(query: str, hits: list[dict], max_results: int) -> list[dict]:
    """Order *hits* by how much of the question each names (a word in the
    title twice what it counts in the snippet), plus what its source and its
    own signals (an answered question, a starred repository, a manual page's
    index score) are worth.
    Hits naming none of the question are left out; at most half the list
    comes from any one source, so one index cannot crowd out the others.
    Two hits of one DOI are one hit: the better-ranked one survives whole,
    keeping its own source, URL and snippet.

    A manual hit is scored on the words its index actually matched
    (``_matched``) and not on its snippet: the snippet is generated from those
    words, so scoring it made every manual hit relevant by construction.
    """
    qterms = terms(query)
    if not qterms:
        return hits[:max_results]
    qset = set(qterms)
    scored = []
    seen = set()
    seen_dois: set[str] = set()
    for i, hit in enumerate(hits):
        url = str(hit.get("url") or "").split("#")[0].rstrip("/")
        if url in seen:
            continue
        seen.add(url)
        doi = _doi_key(url)
        if doi:
            # The highest-ranked spelling was kept when it was scored, and the
            # list is walked in ranking order, so a later spelling of the same
            # DOI is the same work arriving twice.
            if doi in seen_dois:
                continue
            seen_dois.add(doi)
        source = str(hit.get("source", ""))
        kind = source.split(":", 1)[0]
        matched = hit.get("_matched")
        if isinstance(matched, (set, frozenset, list, tuple)):
            # The manual's own index says which of the question's words this
            # page carries; nothing else about it is a word match.
            in_title = len(qset & set(matched))
            in_text = 0
        else:
            title = set(terms(hit.get("title", "")))
            text = set(terms(hit.get("snippet", "") + " " + url.replace("/", " ").replace("-", " ").replace("_", " ")))
            if kind == "github":
                # A repository's NAME gets no title bonus: "glovebox" in
                # ``acme/glovebox`` says the project is called that, not that
                # it is about the thing asked for. It still counts as a word
                # match, at the weight a snippet match gets, so a repository
                # that genuinely names the question is not thrown away.
                text |= title
                title = set()
            in_title = sum(1 for w in qterms if w in title)
            in_text = sum(1 for w in qterms if w in text and w not in title)
        if in_title + in_text == 0:
            continue
        coverage = (2 * in_title + in_text) / (2 * len(qterms))
        score = 4 * coverage + _prior(source) + float(hit.get("_quality", 0.0))
        if _LOW_VALUE.search(url):
            score -= _LOW_VALUE_PENALTY
        scored.append((score, -i, hit))
    scored.sort(key=lambda x: (x[0], x[1]), reverse=True)
    cap = max(2, (max_results + 1) // 2)
    per_source: dict[str, int] = {}
    out, rest = [], []
    for _, _, hit in scored:
        src = str(hit.get("source", "")).split(":", 1)[0]
        if per_source.get(src, 0) < cap:
            per_source[src] = per_source.get(src, 0) + 1
            out.append(hit)
        else:
            rest.append(hit)
    out = (out + rest)[:max_results]
    return [{k: v for k, v in h.items() if not k.startswith("_")} for h in out]


def _failure_kind(exc: BaseException) -> str:
    """What kind of failure *exc* is, in words that name no host and no path.

    The message is deliberately not used: an exception's text can carry a
    host, a path or an account name, and this string is shown to the model and
    kept in the transcript. A source that could not be asked is named, never
    reported as an empty result.
    """
    import urllib.error
    if isinstance(exc, urllib.error.HTTPError):
        return f"HTTP error {exc.code}"
    if isinstance(exc, urllib.error.URLError):
        return "network error"
    if isinstance(exc, TimeoutError):
        return "timeout"
    if isinstance(exc, (ValueError, json.JSONDecodeError)):
        return "unreadable answer"
    return f"error ({type(exc).__name__})"


def _day_stamp(value) -> str:
    """The day an API's timestamp names (``2026-12-01T10:11:12Z`` -> the date).

    GitHub and Stack Exchange both answer with ISO-8601 UTC stamps where only
    the day is meaningful for a citation, and Stack Exchange's search API
    gives epoch seconds. A stamp that is missing, malformed or not a string
    that starts with a date yields "" -- a date is never guessed, because an
    invented date in a scientific answer is worse than no date.
    """
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        try:
            return time.strftime("%Y-%m-%d", time.gmtime(float(value)))
        except (OverflowError, OSError, ValueError):
            return ""
    match = re.match(r"\s*(\d{4}-\d{2}-\d{2})", str(value or ""))
    return match.group(1) if match else ""


def _plain(text: str) -> str:
    """Text without markup (Sphinx titles carry section-number spans)."""
    return _unescape(re.sub(r"<[^>]+>", "", text or "")).strip()


def _unescape(text: str) -> str:
    import html
    return html.unescape(text)
