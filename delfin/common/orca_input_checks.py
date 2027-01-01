"""ORCA simple-input checks DELFIN runs before an input reaches SLURM.

Consumed by ``delfin.api.validate_orca_input`` (delfin/api.py, the
function ``delfin.agent.calc_policy.check_orca_text`` calls before every
submit and the ops server exposes). Every finding is returned as a plain
``Issue`` here and mapped to ``ValidationIssue`` by the caller.

Sources of truth:
- keyword/block vocabulary: ``delfin.orca_knowledge`` (OPI 2.0.0 catalog
  + the words ORCA's own parser accepted),
- ``delfin.orca_knowledge.probe.probe_input`` when the static check
  cannot decide.
"""
from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass

from delfin.common.orca_input import KNOWN_BLOCKS as ORCA_TABLE_2_1_BLOCKS
from delfin.common.orca_input import ONE_LINE_SETTINGS as ORCA_ONE_LINE_SETTINGS
from delfin.common.orca_input import _opens_sub_block as _orca_opens_sub_block
from delfin.common.orca_input import _tokens as _orca_tokens
from delfin.common.orca_input import canonical_block_name
from delfin.orca_knowledge.probe import probe_input


@dataclass
class Issue:  # noqa: D401 - mirrors api.ValidationIssue fields
    severity: str   # "error" | "warning" | "info"
    code: str
    message: str
    suggestion: str = ""


#: The ``%`` settings of the ORCA 6.1.1 manual's Table 2.2 ("Input keywords,
#: which are prefixed with % but have no closing end"): base, cclib, id,
#: ljcoefficients, maxcore, moinp, pointcharges.  Their value is the rest of
#: their own line (a number or a quoted file name), never a body up to the
#: next ``end``.  DELFIN writes %maxcore everywhere, %base (ESD, appended
#: property jobs, IMAG) and %moinp (OCCUPIER, ESD, recovery retries).
_ONE_LINE_SETTINGS = frozenset(ORCA_ONE_LINE_SETTINGS)

#: Blocks ORCA knows but the OPI catalog does not list (block NAMES only;
#: their options are still checked against _GAP_BLOCK_OPTIONS below).
#: All are real ORCA blocks DELFIN itself writes. %pal/%maxcore are
#: range-checked in delfin/api.py's validate_orca_input %pal/%maxcore
#: branches; %scan is parsed by ORCA's own scan grammar and checked in
#: check_scan_block here.  The catalog is derived from OPI 2.0.0, which has
#: no block class for %esd and %plots and no field for the Table 2.2
#: settings, so it reproduced exactly those gaps (OPI writer audit,
#: 24-12-2026: %base, %moinp and %ESD were the only "unknown_block" errors
#: on 3,079 inputs DELFIN wrote and ORCA 6.1.1 ran).  %coords is the
#: manual's other way to give the coordinates (2.2.1), which the
#: pre-start check counts as coordinates; OPI has no block for it either.
_CATALOG_GAP_BLOCKS = {"pal", "scan", "esd", "plots", "coords"} | _ONE_LINE_SETTINGS

#: Options of the gap blocks ORCA's manual documents (ORCA 6 manual,
#: chapter 7: %pal and %maxcore are utility blocks with a fixed, tiny
#: option set -- they are not in the OPI typed catalog because OPI does
#: not model utility blocks).  A Table 2.2 setting carries a value, not
#: options, so it has none here.
_GAP_BLOCK_OPTIONS = {
    "pal": {"nprocs", "end"},
    "maxcore": {"end"},
    # ORCA 6.1.1 manual, section 5.5.12 "Complete Keyword List for the ESD
    # Module", plus the ISC Hessian names of section 5.5.4 (both spellings
    # appear there: ISCISHESSIAN/ISCFSHESSIAN and ISCISHESS/ISCFSHESS; DELFIN
    # writes the short one, delfin/esd_input_generator.py ISC writer).
    "esd": {
        "esdflag", "gshessian", "eshessian", "tshessian", "hessflag",
        "states", "modelist", "singlemode", "doht", "fastder", "delq",
        "stda", "approxaden", "usej", "useb", "samefreq", "dele", "tdip",
        "tmdip", "socme", "lasere", "b", "lebedevintegrationpoints",
        "geomstep", "stepscaling", "stepconstr", "coordsys", "tcutfreq",
        "ifreqflag", "uf_dele", "uffreqerr", "temp", "unit", "centraldiff",
        "convder", "scaling", "tdipscaling", "lines", "linew", "inlinew",
        "rrslinew", "rorder", "rrintens", "rrtcutder", "rrtcutj",
        "writehess", "maxtime", "npoints", "specrange", "specres",
        "printvib", "printlevel",
        "iscishess", "iscfshess", "iscishessian", "iscfshessian",
    },
    # ORCA 6.1.1 manual, sections 9.1.1 (contour plots) and 9.1.2 (surface
    # plots): the cube DELFIN's Fukui SPs write (delfin/cli_fukui.py) uses
    # Format, dim1-3 and ElDens("...").
    "plots": {
        "v1", "v2", "v3", "at1", "at2", "at3", "dim1", "dim2", "dim3",
        "min1", "max1", "min2", "max2", "min3", "max3", "usecol",
        "skeleton", "atoms", "ncont", "icont", "format", "mo", "uno",
        "eldens", "spindens",
    },
    # ORCA 6.1.1 manual, 2.2.1 (CTyp, Charge, Mult, Units and the coords
    # sub-block) and 2.2.4 (the pardef sub-block of geometry parameters).
    "coords": {"ctyp", "charge", "mult", "units", "coords", "pardef"},
}

#: Options of catalog blocks that the OPI typed models leave out.  All are
#: in the ORCA 6.1.1 manual and written by DELFIN's ESD/TD-DFT writers
#: (delfin/common/tddft_settings.py: _OWN_KEYS and _PER_JOB_KEYS):
#: DoSOC and NTOThresh (Table 5.8, "%tddft or %cis block input keywords");
#: FollowIRoot (5.6.16 Excited State Geometry Optimization); IRootList and
#: TRootList (5.6.7); SRoot, TRoot, TRootSSL (5.5.4 Intersystem Crossing
#: Rates); NACME and ETF (5.5.5 Internal Conversion Rates, 5.6.18).
#: Also measured on a stratified sample of 5,000 archived inputs (OPI writer
#: audit follow-up, 24-12-2026): every class below was raised on inputs that
#: ORCA 6.x ran to "ORCA TERMINATED NORMALLY".
#: %output Print[ P_... ] (2.4.2, the Print[ p_MOs ] / Print[ p_basis ]
#: rows of the simple-keyword table; DELFIN's classic writer adds
#: print[p_mos]); %elprop Hyperpol (5.20); %scf ConvForced (2.6.1).
#: %method RunTyp: section 2.3.1 and Table 2.5 (review of this check).
_CATALOG_GAP_OPTIONS = {
    "tddft": {"dosoc", "ntothresh", "followiroot", "irootlist", "trootlist",
              "sroot", "troot", "trootssl", "nacme", "etf"},
    "output": {"print"},
    "elprop": {"hyperpol"},
    "scf": {"convforced"},
    "method": {"runtyp"},
}
_CATALOG_GAP_OPTIONS["cis"] = _CATALOG_GAP_OPTIONS["tddft"]  # Table 2.1 synonym

#: Blocks whose body is not "Name Value" options: %compound holds ORCA's
#: compound-script language (manual chapter 8.2), checked by ORCA itself.
_SCRIPT_BLOCKS = frozenset({"compound"})

#: Solvent names of the ORCA 6.1.1 manual's Table 2.56 (C-PCM, SMD,
#: openCOSMO-RS, ALPB) that the OPI enum leaves out -- mostly names with a
#: comma, which an enum member cannot carry ("1,2-dichloroethane").
_MANUAL_SOLVENTS = frozenset({
    "1,1,1-trichloroethane", "1,1,2-trichloroethane", "1,2,4-trimethylbenzene",
    "1,2-dibromoethane", "1,2-dichloroethane", "1,2-ethanediol", "1,4-dioxane",
    "2,2,2-trifluoroethanol", "2,2,4-trimethylpentane", "2,4-dimethylpentane",
    "2,4-dimethylpyridine", "2,6-dimethylpyridine", "cis-1,2-dimethylcyclohexane",
    "e-1,2-dichloroethene", "ethanoate", "n,n-dimethylacetamide",
    "n,n-dimethylformamide", "tetrahydrothiophene-s,s-dioxide",
    "z-1,2-dichloroethene",
})

#: Simple keywords of the ORCA 6.1.1 manual that the OPI catalog leaves out,
#: each one a value DELFIN's CONTROL validator accepts and DELFIN writes on the
#: ``!`` line as given: D30 ("Activates D3 correction with zero damping
#: (D3(0)), equivalent to D3ZERO") and NOVDW ("Deactivates DFT-D dispersion
#: corrections"), Table 3.13 of section 3.4.1; RIJDX (an alias of RIJONX),
#: Table 2.44 of section 2.8.7.  Each one was run through ORCA 6.1.1, which
#: accepts it.  NoSplitRIJK, also in that table, is NOT here: ORCA 6.1.1
#: stops on it ("UNRECOGNIZED ... K", delfin/orca_knowledge/cards/ri.json), so
#: the check keeps reporting it.  Lower case, compared case-blind like the
#: catalog.
_MANUAL_KEYWORDS = frozenset({"d30", "novdw", "rijdx"})

#: !LibXC(<functional>): "Some LibXC functionals are accessible via the
#: simple input keyword !LibXC(Keyword)" (manual 3.x, Table 3.12).
_LIBXC_FORM = re.compile(r"^libxc\([^()\s]+\)$", re.IGNORECASE)  # no space inside: ORCA stops


def _manual_keyword_form(word: str) -> bool:
    """A keyword-line word the manual allows that no catalog can list.

    !LibXC(<name>), and a compound-script variable such as ``&{method}``
    (manual 8.2; also used in the double-hybrid examples of 3.3.5), which
    ORCA substitutes before it reads the line.
    """
    return bool(_LIBXC_FORM.match(word)) or "&{" in word

_SOLVENT_FORMS = ("CPCM", "SMD", "CPCMC")

#: A "Did you mean" suggestion is a fuzzy match against the whole catalog
#: (about 1,400 keywords, ~20 ms a word).  The checker runs before every
#: ORCA start, so an input gets at most this many; every unknown word is
#: still reported, the later ones without a suggestion.
_MAX_SUGGESTIONS = 5

#: Words longer than this are not compared (no ORCA keyword or solvent is
#: near this long) and are quoted shortened: a megabyte-long token is not
#: a typo of anything, and the fuzzy match on it grows with its length.
_MAX_COMPARED_LENGTH = 64


def _keyword_for_message(word: str) -> str:
    """``word`` for a message: cut to _MAX_COMPARED_LENGTH characters."""
    if len(word) <= _MAX_COMPARED_LENGTH:
        return word
    return f"{word[:_MAX_COMPARED_LENGTH]}... ({len(word)} characters)"


def _normalize_line(text: str) -> str:
    """Fullwidth look-alikes to ASCII before scanning (U+FF01 -> '!')."""
    return text.replace("\uff01", "!")


def _closest(words, word):
    """The known keyword closest to ``word`` (case-blind), else "".

    Token-aware: an invented keyword is often a real keyword's tokens in
    the wrong order (OptTight vs TightOpt). The CATALOG word's own best
    split (tight|opt matched against the full invented word) picks the
    closest real keyword. The suggestion carries the CATALOG's casing
    ('tightopt', straight from opi_keywords.json) -- no hand-written
    title-case map, it would drift from the catalog (QS ruling); ORCA
    accepts keywords case-insensitively, so the catalog form is exactly
    what the user can type. Documented in check_keyword_line too.
    """
    from difflib import SequenceMatcher
    pool = sorted(words)
    w = word.lower()

    def _split_ratio(k, w):
        # split the CATALOG word; each half is matched against the FULL
        # invented word. The winning split gives the token boundaries of
        # the real keyword (tight|opt).
        best = 0.0
        for i in range(1, len(k)):
            h1, h2 = k[:i], k[i:]
            score = min(SequenceMatcher(None, h1, w).ratio(),
                        SequenceMatcher(None, h2, w).ratio())
            if score > best:
                best = score
        return best

    from collections import Counter
    in_word = Counter(w)

    def _split_bound(k):
        # The most _split_ratio(k, w) can be: a ratio is
        # 2*matches/(len(a)+len(b)), and the matched characters of a half
        # and w are at most the characters they share (counted with
        # multiplicity).  Counting only -- no matching.
        n, size = len(w), len(k)
        shared_prefix, seen = [0] * (size + 1), {}
        for i, c in enumerate(k):
            seen[c] = seen.get(c, 0) + 1
            shared_prefix[i + 1] = shared_prefix[i] + (seen[c] <= in_word.get(c, 0))
        shared_suffix, seen = [0] * (size + 1), {}
        for i in range(size - 1, -1, -1):
            c = k[i]
            seen[c] = seen.get(c, 0) + 1
            shared_suffix[i] = shared_suffix[i + 1] + (seen[c] <= in_word.get(c, 0))
        best = 0.0
        for i in range(1, size):
            score = min(2.0 * shared_prefix[i] / (i + n),
                        2.0 * shared_suffix[i] / (size - i + n))
            if score > best:
                best = score
        return best

    # The score is full + split.  Matching costs, the split part 2*len(k)
    # matches per catalog word, so both are computed only for words whose
    # bound (quick_ratio, SequenceMatcher's own upper bound of ratio, plus
    # the split bound) can still reach the best score found: the same
    # winner (ties to the alphabetically first word, as the sort did), at a
    # fraction of the cost.
    scored = []
    for k in pool:
        matcher = SequenceMatcher(None, w, k)
        scored.append((matcher.quick_ratio() + _split_bound(k), matcher, k))
    scored.sort(key=lambda t: -t[0])
    best_score, best_word = None, ""
    for bound, matcher, k in scored:
        if best_score is not None and bound < best_score:
            break
        score = matcher.ratio() + _split_ratio(k, w)
        if best_score is None or score > best_score or (score == best_score and k < best_word):
            best_score, best_word = score, k
    if best_score is not None and best_score >= 0.5:
        return best_word
    return ""


#: Solvent names of the catalog (or of the manual's Table 2.56) that ORCA
#: 6.1.1 refuses, with CPCM and with SMD alike ("UNRECOGNIZED OR DUPLICATED
#: KEYWORD"): measured on job 9443670 over every name of DELFIN's solvent
#: list (delfin/analysis_tools/goat_solvent.py _CPCM_REJECTED) and again
#: for SMD with one H2 input per name and model.  Lower case.
ORCA_REFUSED_SOLVENTS = frozenset({
    "conductor", "dce", "ethanoate", "ethyl acetate", "furan", "furane",
    "octanol(wet)", "wetoctanol", "woctanol",
})


def _solvent_key(name: str) -> str:
    """A solvent name as ORCA compares it: case-blind, but every space kept.

    ORCA 6.1.1 reads CPCM(ethyl ethanoate) and refuses CPCM(ethylethanoate),
    reads CPCM(phenylether) and refuses CPCM(phenyl ether): a space is part
    of the name, so dropping spaces (as orca_knowledge.known_keyword does)
    calls names known that stop ORCA.
    """
    return str(name or "").strip().lower()


def _known_solvent(name: str) -> bool:
    """Whether ORCA knows ``name`` as a solvent (case-blind, space-exact).

    Thin wrapper over orca_knowledge's own data (QS ruling: no patch to
    orca_knowledge), over the catalog's solvent list spelled as it spells
    them (_solvent_key) and without the names ORCA 6.1.1 was measured to
    refuse (ORCA_REFUSED_SOLVENTS). Preferred source: solvents_from_opi
    (the OPI enum, what the pinned OPI knows); without the opi package
    installed it falls back to the same opi_keywords.json "solvents" key
    _keywords reads, so the check works everywhere DELFIN runs.
    """
    from delfin.orca_knowledge import _catalog
    try:
        try:
            from delfin.orca_knowledge import solvents_from_opi
            source = solvents_from_opi()
        except ImportError:
            source = _catalog().get("solvents", [])
        known = {_solvent_key(s) for s in source} | _MANUAL_SOLVENTS
    except Exception:  # catalog unreadable: decide nothing, not wrongly
        return True
    key = _solvent_key(name)
    return key in known and key not in ORCA_REFUSED_SOLVENTS


def _solvent_pool() -> list[str]:
    """Solvent names for suggestions, same source order as _known_solvent, refused ones left out."""
    try:
        from delfin.orca_knowledge import solvents_from_opi
        pool = solvents_from_opi()
    except ImportError:
        from delfin.orca_knowledge import _catalog
        pool = list(_catalog().get("solvents", []))
    return [s for s in pool if _solvent_key(s) not in ORCA_REFUSED_SOLVENTS]


#: The solvation forms whose argument is a solvent name (orca_knowledge's
#: _SOLVATION_FORMS: CPCM(...), SMD(...), ALPB(...), ...).
_SOLVATION_FORM = re.compile(r"^(cpcm|smd|alpb|ddcosmo|cosmors|cpcmc|smd18)\((.+)\)$", re.IGNORECASE)
#: A word that opens one of those forms (CPCM(, SMD18(, ...).
_SOLVATION_FORM_START = re.compile(r"^(cpcm|smd|alpb|ddcosmo|cosmors|cpcmc|smd18)\(", re.IGNORECASE)
#: Solvation forms ORCA 6.1.1 does not read on the ``!`` line at all:
#: SMD18(water), SMD18(iodobenzene) and SMD18(ethyl ethanoate) each stop it
#: ("UNRECOGNIZED OR DUPLICATED KEYWORD").
_SOLVATION_FORMS_ORCA_REFUSES = frozenset({"smd18"})


def solvation_form_problem(word: str) -> str:
    """Why ORCA 6.1.1 stops on the solvation form ``word`` before it looks at the solvent; "" if it does not.

    A space next to a parenthesis -- CPCM( water), CPCM(water ) -- and the
    SMD18(...) form each stop ORCA 6.1.1 (UNRECOGNIZED), whatever the
    solvent.
    """
    form = _SOLVATION_FORM.match(str(word or "").strip())
    if not form:
        return ""
    if form.group(1).lower() in _SOLVATION_FORMS_ORCA_REFUSES:
        return f"ORCA 6.1.1 does not read {form.group(1)}(<solvent>) on the ! line"
    if form.group(2) != form.group(2).strip():
        return "ORCA 6.1.1 reads no space next to the parentheses of a solvation keyword"
    return ""


def catalog_is_readable() -> bool:
    """Whether the keyword catalog loaded; without it nothing can be called unknown."""
    from delfin.orca_knowledge import _keywords
    return bool(_keywords()[0])


def known_orca_solvent(name: str) -> bool:
    """Whether ORCA 6.1.1 reads ``name`` as a solvent: the pinned catalog or the manual's Table 2.56.

    Case-blind and space-exact, without the measured refusals, like
    _known_solvent.  Unlike it, the answer never depends on an installed
    opi package, and it is False (not True) when the catalog cannot be
    read: the CONTROL validator accepts a solvent on it.
    """
    from delfin.orca_knowledge import _catalog
    key = _solvent_key(name)
    if not key or key in ORCA_REFUSED_SOLVENTS:
        return False
    try:
        spelled = {_solvent_key(s) for s in _catalog().get("solvents", [])}
    except Exception:  # noqa: BLE001 - unreadable: nothing is known
        return False
    return key in spelled or key in _MANUAL_SOLVENTS


def known_orca_keyword(word: str) -> bool:
    """Whether ORCA 6.1 knows ``word`` as a simple-input keyword (case-blind).

    The same vocabulary check_keyword_line reads: the OPI catalog with the
    words ORCA's own parser accepted, the solvation forms over the catalog's
    and the manual's solvents, the manual's !LibXC(...) and ``&{...}`` forms,
    and _MANUAL_KEYWORDS.  The CONTROL validator asks it about every value
    DELFIN writes on the ``!`` line (delfin/common/control_orca_names.py).
    """
    from delfin.orca_knowledge import known_keyword
    w = str(word or "").strip()
    if not w:
        return False
    form = _SOLVATION_FORM.match(w)
    if form:  # before known_keyword, which drops the spaces of the solvent
        return not solvation_form_problem(w) and known_orca_solvent(form.group(2))
    return bool(known_keyword(w) or _manual_keyword_form(w) or w.lower() in _MANUAL_KEYWORDS)


def closest_orca_keyword(word: str) -> str:
    """The catalog keyword closest to ``word`` ("" when none is close), for a "Did you mean"."""
    from delfin.orca_knowledge import _keywords
    if len(str(word or "")) > _MAX_COMPARED_LENGTH:
        return ""
    kws, _solvents, aliases, _blocks = _keywords()
    return _closest(kws | aliases | _MANUAL_KEYWORDS, str(word))


def known_block_options(block: str) -> frozenset | None:
    """The options the catalog knows for ``%block`` (lower case); None for a block it has no model of."""
    from delfin.orca_knowledge import _keywords
    raw = str(block or "").strip().lstrip("%").lower()
    names = {raw, canonical_block_name(raw)}  # %tddft and %cis are one block (Table 2.1)
    catalog = _keywords()[3]
    if not any(n in catalog for n in names):
        return None
    known: set = set()
    for n in names:
        known |= set(catalog.get(n, ())) | set(_CATALOG_GAP_OPTIONS.get(n, ()))
    return frozenset(known)


def _keyword_line_words(line: str) -> list[str]:
    """The words of one ``!`` line; a solvation keyword's parentheses kept whole.

    ORCA 6.1.1 reads CPCM(ethyl ethanoate) and CPCM(diethyl ether) as one
    keyword (each one runs); split at the space, the halves look like two
    unknown keywords.  Only a word that opens a solvation form (CPCM(,
    SMD(, ALPB(, ...) is joined, and only up to the word that closes it on
    the same line.  Everything else splits at the spaces as ORCA reads it:
    LibXC(SCAN TightSCF) stops ORCA 6.1.1 ("Closing parenthesis missing"),
    and its halves are reported as the unknown words they are.
    """
    tokens = _orca_tokens(line)
    words: list[str] = []
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if _SOLVATION_FORM_START.match(token) and ")" not in token:
            end = next((j for j in range(i + 1, len(tokens)) if ")" in tokens[j]), None)
            if end is not None and "(" not in "".join(tokens[i + 1:end + 1]):
                words.append(" ".join(tokens[i:end + 1]))
                i = end + 1
                continue
        words.append(token)
        i += 1
    return words


def check_keyword_line(text: str) -> list[Issue]:
    """Check every word on the ``!`` line(s) against ORCA's vocabulary."""
    from delfin.orca_knowledge import known_keyword
    issues: list[Issue] = []
    # A line that LOOKS like a keyword line but uses a non-ASCII
    # look-alike of `!` (U+FF01 etc.) is silently ignored by ORCA's
    # parser -- the whole line's keywords are dropped. Flag the line
    # BEFORE normalisation, naming the look-alike character (QS ruling);
    # normalize-then-scan alone can never see it, because no ASCII '!'
    # exists on the line.
    for line in text.splitlines():
        stripped = line.lstrip()
        if not stripped or stripped[0].isascii():
            continue
        import unicodedata
        norm0 = unicodedata.normalize("NFKD", stripped[0])
        if norm0 == "!":
            issues.append(Issue(
                severity="error", code="lookalike_keyword_line",
                message=(f"The line uses {stripped[0]!r} "
                         f"(U+{ord(stripped[0]):04X}) instead of the "
                         "ASCII `!` keyword marker; ORCA ignores this "
                         "line entirely, so its keywords are not set."),
                suggestion="Replace it with the ASCII `!` keyword marker.",
            ))
            break
    text = _normalize_line(text)
    from delfin.orca_knowledge import _keywords
    kws, _solvents, aliases, _blocks = _keywords()
    suggestions_left = _MAX_SUGGESTIONS
    solvent_known: dict[str, bool] = {}
    for line in re.findall(r"^\s*!(.*)$", text, re.MULTILINE):
        # '#' starts a comment (manual 2.1), cut as parse_job cuts it
        for word in _keyword_line_words(line):
            w = word.strip()
            if not w:
                continue
            if w.startswith("%"):
                issues.append(Issue(
                    severity="error", code="block_on_keyword_line",
                    message=f"`{_keyword_for_message(w)}` is a %-block written on the `!` line.",
                    suggestion="Blocks belong on their own line: "
                               f"`%{_keyword_for_message(w.lstrip('%'))} ... end`.",
                ))
                continue
            form_problem = solvation_form_problem(w)
            if form_problem:
                issues.append(Issue(
                    severity="error", code="unknown_keyword",
                    message=f"`{_keyword_for_message(w)}`: {form_problem}.",
                    suggestion="Write the solvent as CPCM(<solvent>) or SMD(<solvent>), with "
                               "no space next to the parentheses.",
                ))
                continue
            m = re.match(r"([A-Za-z][A-Za-z0-9]*)\(([^)]*)\)$", w)
            if m and m.group(1).upper() in _SOLVENT_FORMS:
                solvent = m.group(2)
                if solvent not in solvent_known:
                    solvent_known[solvent] = _known_solvent(solvent)
                if not solvent_known[solvent]:
                    close = ""
                    if suggestions_left > 0 and len(solvent) <= _MAX_COMPARED_LENGTH:
                        suggestions_left -= 1
                        close = _closest(_solvent_pool(), solvent)
                    close = close.capitalize() if close else close
                    issues.append(Issue(
                        severity="error", code="unknown_solvent",
                        message=(f"`{_keyword_for_message(w)}` names a "
                                 "solvent ORCA does not know."),
                        suggestion=(f"Did you mean `{close}`?" if close
                                    else "Check the ORCA manual "
                                         "appendix for solvent names."),
                    ))
                continue
            if _manual_keyword_form(w):
                continue
            # known_keyword's own first test, without rebuilding the catalog
            # sets per word; its solvation forms need the full call
            if w.lower() in kws or w.lower() in aliases or w.lower() in _MANUAL_KEYWORDS \
                    or ("(" in w and (known_orca_keyword(w) if _SOLVATION_FORM.match(w)
                                      else known_keyword(w))):
                continue
            close = ""
            if suggestions_left > 0 and len(w) <= _MAX_COMPARED_LENGTH:
                suggestions_left -= 1
                close = _closest(kws | aliases, w)
            issues.append(Issue(
                severity="error", code="unknown_keyword",
                message=f"`{_keyword_for_message(w)}` is not an ORCA keyword.",
                suggestion=(f"Did you mean `{close}`?" if close
                            else "Check the ORCA manual chapter 6."),
            ))
    return issues


def check_keyword_conflicts(text: str) -> list[Issue]:
    """Keyword combinations ORCA's manual names as exclusive."""
    kw_words = []
    for line in re.findall(r"^\s*!(.*)$", _normalize_line(text), re.MULTILINE):
        kw_words += _orca_tokens(line)
    conflicts = [("NUMFREQ", "FREQ")]
    # The message quotes each token AS THE USER WROTE IT (as-written form
    # wins, uppercase only as fallback) -- a user reading only the message
    # must see their own words back (QS ruling).
    upper_words = [w.upper() for w in kw_words]
    def _as_written(key):
        for w in kw_words:
            if w.upper() == key:
                return w
        return key
    issues: list[Issue] = []
    for a, b in conflicts:
        if a in upper_words and b in upper_words:
            ca, cb = _as_written(a), _as_written(b)
            issues.append(Issue(
                severity="error", code="conflicting_keywords",
                message=f"{ca} and {cb} exclude each other.",
                suggestion=f"Pick one: {ca} for a numerical Hessian, "
                           f"{cb} for the analytic one.",
            ))
    return issues


def check_ri_aux_basis(text: str) -> list[Issue]:
    """RI without a matching auxiliary (/C or /J) basis is an error.

    ORCA 6 manual, section on RI approximations: RIJCOSX/RI need an
    auxiliary basis (def2-SVP/C etc.); without one ORCA aborts.
    """
    kw_words = []
    for line in re.findall(r"^\s*!(.*)$", _normalize_line(text), re.MULTILINE):
        kw_words += [w.upper() for w in _orca_tokens(line)]
    if "RI" not in kw_words:
        return []
    has_aux = any(w.endswith("/C") or w.endswith("/J") or w.endswith("/JK")
                  for w in kw_words)
    if has_aux:
        return []
    return [Issue(
        severity="error", code="ri_without_aux_basis",
        message="RI needs an auxiliary basis (/C or /J) in the keyword line.",
        suggestion="Add e.g. def2-SVP/C matching your orbital basis.",
    )]


def _block_options_text(tail) -> str:
    """The lines of a block body up to the block's own ``end``, sub-blocks left out.

    A nested sub-block (``Scan`` / ``Constraints`` in %geom, multi-line
    ``NewGTO`` in %basis) holds its own grammar, not options of the block
    (``B 15 66 = 4.0, 1.6, 25``), and its ``end`` is not the block's.  The
    opener line itself is kept: it IS an option of the block.  Sub-blocks
    are recognised exactly as delfin.common.orca_input.parse_job does.

    ``tail`` is the text after the opener, or its lines (any iterable, read
    only up to the block's end).
    """
    kept: list[str] = []
    depth = 0
    for line in (tail.splitlines(keepends=True) if isinstance(tail, str) else tail):
        tokens = _orca_tokens(line)
        if tokens and tokens[0][:1] in ("%", "*", "!", "$"):
            break  # the next block, the coordinates: this block is over
        closes = len(tokens) == 1 and tokens[0].lower() == "end"
        if depth:
            if closes:
                depth -= 1
            elif _orca_opens_sub_block(tokens):
                depth += 1
            continue
        if closes:
            break
        if _orca_opens_sub_block(tokens):
            depth = 1
        kept.append(line)
    return "".join(kept)


def _lines_after(lines: list[str], starts: list[int], pos: int):
    """``text[pos:].splitlines(keepends=True)``, lazily, from the text's lines split once.

    ``starts`` are the offsets of ``lines`` in the text.  Splitting the
    whole rest of the text again for every block made an input with many
    blocks quadratic in its length.
    """
    import bisect

    idx = bisect.bisect_right(starts, pos) - 1
    if idx < 0:
        idx = 0
    if idx < len(lines):
        first = lines[idx][pos - starts[idx]:]
        if first:
            yield first
    for j in range(idx + 1, len(lines)):
        yield lines[j]


def check_blocks(text: str) -> list[Issue]:
    """Check ``%block ... end`` names and options against the catalog."""
    from delfin.orca_knowledge import _keywords
    # what known_block_option reads, read once per input instead of once per
    # option line (the catalog sets are rebuilt on every call)
    catalog_blocks = _keywords()[3]
    issues: list[Issue] = []
    text = _normalize_line(text)
    lines = text.splitlines(keepends=True)
    starts, offset = [], 0
    for line in lines:
        starts.append(offset)
        offset += len(line)
    for m in re.finditer(r"^\s*%\s*([A-Za-z0-9_]+)(.*)$", text, re.MULTILINE):
        block = m.group(1)
        block_low = block.lower()
        # '#' starts a comment (manual 2.1): an "end" in it closes nothing
        rest = m.group(2).split("#", 1)[0]
        # Inline utility blocks (%maxcore N, %pal nprocs N end) carry no
        # multi-line body: their options are the rest of the SAME line.
        # A search to the next `end` would swallow the following text.
        # The other Table 2.2 settings carry one value (a quoted file name
        # or string), not options: nothing further to check on them.
        if block_low in _ONE_LINE_SETTINGS and block_low != "maxcore":
            continue
        if block_low in _SCRIPT_BLOCKS:
            continue
        if block_low not in _CATALOG_GAP_BLOCKS and block_low not in catalog_blocks:
            if canonical_block_name(block_low) in ORCA_TABLE_2_1_BLOCKS:
                # a block of the manual's Table 2.1 that OPI has no model
                # for (%chelpg, %nbo, %mrci, ...): the name is right, and
                # there is nothing to check its options against
                continue
            issues.append(Issue(
                severity="error", code="unknown_block",
                message=f"`%{_keyword_for_message(block)}` is not an ORCA block.",
                suggestion="Check the ORCA manual chapter 7 for block names.",
            ))
            continue
        if block_low in ("maxcore",):
            body = rest
        elif re.search(r"\bend\b", rest, re.IGNORECASE):
            body = rest[:re.search(r"\bend\b", rest, re.IGNORECASE).start()]
        else:
            body = _block_options_text(_lines_after(lines, starts, m.end()))
        # options until the block's end, skipping nested % sub-blocks and
        # pure data lines (numbers, coordinates, point charges).
        for line in body.splitlines():
            line = line.strip()
            if not line or line.startswith("%"):
                continue
            if re.match(r"^[-+0-9.eE\s]+$", line):
                continue
            token = re.match(r"([A-Za-z0-9_]+)", line)
            if not token:
                continue
            option = token.group(1)
            if option.lower() == "end":
                break
            # known_block_option(block, option), on the catalog read once
            known = ((option.lower() in catalog_blocks.get(block_low, ())
                      or option.lower() in _CATALOG_GAP_OPTIONS.get(
                          block_low, frozenset()))
                     if block_low not in _CATALOG_GAP_BLOCKS
                     else option.lower() in _GAP_BLOCK_OPTIONS.get(
                         block_low, frozenset()))
            if not known:
                # ORCA warns and continues on unknown block options; the
                # parser probe (phase 3) decides inputs this cannot.
                issues.append(Issue(
                    severity="warning", code="unknown_block_option",
                    message=(f"`{_keyword_for_message(option)}` is not a known option of "
                             f"`%{_keyword_for_message(block)}`."),
                    suggestion="Verify against the ORCA manual or use "
                               "the parser probe for this input.",
                ))
    return issues


def check_scan_block(text: str) -> list[Issue]:
    """Scan-block checks (wave-23 incidents).

    - a constraint named twice (duplicate atoms) is an error;
    - a start value far from the geometry's current value is a warning;
    - an end point duplicating the start across the +-180 wrap is an
      error.
    """
    text = _normalize_line(text)
    m_scan = re.search(r"^\s*%scan\b(.*)$", text, re.MULTILINE | re.IGNORECASE)
    if not m_scan:
        return []
    tail = text[m_scan.end():]
    stop = re.search(r"^\s*end\s*$", tail, re.MULTILINE | re.IGNORECASE)
    body = tail[:stop.start()] if stop else tail

    atoms = _geometry_atoms(text)

    issues: list[Issue] = []
    seen: dict[tuple, int] = {}
    for entry in re.findall(r"\{([^}]*)\}\s*[SA]?", body):
        tokens = entry.split()
        if not tokens or tokens[0].upper() not in ("B", "A", "D", "S"):
            continue
        kind = tokens[0].upper()
        idx: list[int] = []
        rest = tokens[1:]
        while rest and re.fullmatch(r"\d+", rest[0]) and len(idx) < 4:
            idx.append(int(rest[0]))
            rest = rest[1:]
        if len(idx) < 2 or len(rest) < 3:
            continue
        start, end = float(rest[0]), float(rest[1])
        key = (kind, tuple(idx))
        if key in seen:
            issues.append(Issue(
                severity="error", code="duplicate_scan_constraint",
                message=(f"Scan constraint {kind} {idx} appears twice "
                         f"(lines for points {seen[key]} and later)."),
                suggestion="Each constraint may be listed once.",
            ))
        else:
            seen[key] = 1
        current = _geometry_value(kind, idx, atoms)
        if current is not None and abs(start - current) > 0.5:
            issues.append(Issue(
                severity="warning", code="scan_start_far_from_geometry",
                message=(f"Scan {kind} {idx} starts at {start} but the "
                         f"input geometry has {current:.2f}."),
                suggestion="Start the scan at the geometry's value.",
            ))
        if kind == "D" and _wraps_to_start(start, end):
            issues.append(Issue(
                severity="error", code="scan_end_wraps_to_start",
                message=(f"Dihedral scan {idx} ends at {end}, which is "
                         f"the start value {start} across the +-180 "
                         "wrap; the last point repeats the first."),
                suggestion="End the scan inside one branch, e.g. "
                           "179 -> 175 instead of 179 -> -179.",
            ))
    return issues


def _wraps_to_start(start: float, end: float) -> bool:
    """Whether ``end`` equals ``start`` through the +-180 dihedral wrap.

    True when the two values are the same angle represented on opposite
    sides of the +-180 branch (|start|, |end| near 180, opposite signs),
    i.e. the scan's last point repeats its first.
    """
    return (abs(abs(start) - 180.0) < 5.0 and abs(abs(end) - 180.0) < 5.0
            and (start > 0) != (end > 0))


def _geometry_atoms(text: str) -> list[tuple]:
    """(element, x, y, z) from the first * xyz block, if readable."""
    m = re.search(r"^\s*\*\s+xyz\s+[-+0-9]+\s+[-+0-9]+\s*$", text,
                  re.MULTILINE | re.IGNORECASE)
    if not m:
        return []
    tail = text[m.end():]
    stop = re.search(r"^\s*\*\s*$", tail, re.MULTILINE)
    out = []
    for line in (tail[:stop.start()] if stop else tail).splitlines():
        parts = line.split()
        if len(parts) >= 4:
            try:
                out.append((parts[0], float(parts[1]), float(parts[2]),
                            float(parts[3])))
            except ValueError:
                return out
    return out


def _geometry_value(kind: str, idx: tuple, atoms):
    """The geometry's bond (B), angle (A) or dihedral (D) value."""
    import math
    if not atoms or len(idx) < 2 or any(i >= len(atoms) for i in idx):
        return None
    p = [atoms[i][1:4] for i in idx]

    def dist(a, b):
        return math.dist(a, b)

    def angle(a, b, c):
        v1 = [b[i] - a[i] for i in range(3)]
        v2 = [c[i] - b[i] for i in range(3)]
        cos = (sum(v1[i] * v2[i] for i in range(3))
               / (math.dist(a, b) * math.dist(b, c) or 1e-12))
        return math.degrees(math.acos(max(-1.0, min(1.0, cos))))

    def dihedral(a, b, c, d):
        b1 = [b[i] - a[i] for i in range(3)]
        b2 = [c[i] - b[i] for i in range(3)]
        b3 = [d[i] - c[i] for i in range(3)]
        n1 = [b1[(i + 1) % 3] * b2[(i + 2) % 3]
              - b1[(i + 2) % 3] * b2[(i + 1) % 3] for i in range(3)]
        n2 = [b2[(i + 1) % 3] * b3[(i + 2) % 3]
              - b2[(i + 2) % 3] * b3[(i + 1) % 3] for i in range(3)]
        n1len = math.sqrt(sum(x * x for x in n1)) or 1e-12
        n2len = math.sqrt(sum(x * x for x in n2)) or 1e-12
        n1 = [x / n1len for x in n1]
        n2 = [x / n2len for x in n2]
        m1 = [n1[(i + 1) % 3] * b2[(i + 2) % 3]
              - n1[(i + 2) % 3] * b2[(i + 1) % 3] for i in range(3)]
        x = sum(n1[i] * n2[i] for i in range(3))
        y = sum(m1[i] * n2[i] for i in range(3))
        return math.degrees(math.atan2(y, x))

    if kind == "B" and len(idx) == 2:
        return dist(p[0], p[1])
    if kind == "A" and len(idx) == 3:
        return angle(p[0], p[1], p[2])
    if kind == "D" and len(idx) == 4:
        return dihedral(p[0], p[1], p[2], p[3])
    return None


def check_all(text: str, use_probe: bool = False) -> list[Issue]:
    """All static simple-input checks of this module.

    With ``use_probe=True`` an input the static checks cannot fully
    decide (their findings include warnings but no errors) is sent to
    ORCA's own parser (``delfin.orca_knowledge.probe.probe_input``) and
    a ``rejected`` verdict becomes an ``orca_parser_rejects`` error.
    Verdicts are cached by input hash, so the same input is never
    probed twice.
    """
    issues = (check_keyword_line(text) + check_keyword_conflicts(text)
              + check_ri_aux_basis(text) + check_blocks(text)
              + check_scan_block(text))
    if (use_probe and issues
            and not any(i.severity == "error" for i in issues)):
        verdict = _probe_verdict(text)
        if verdict["verdict"] == "rejected":
            issues.append(Issue(
                severity="error", code="orca_parser_rejects",
                message="ORCA's own parser rejects this input: "
                        + "; ".join(verdict["messages"])[:400],
            ))
        # "parsed"/"finished": no error. "unavailable"/"timeout"/"refused":
        # the static warnings stand on their own (recorded above); the
        # caller decides whether a timeout is worth blocking a submit.
    return issues


_PROBE_CACHE: dict[str, dict] = {}


def _probe_cache_key(text: str) -> str:
    """The cache key: sha256 of the input text itself."""
    return hashlib.sha256(text.encode()).hexdigest()


def _probe_verdict(text: str) -> dict:
    """probe_input(text) with a module-level cache keyed by input hash."""
    key = _probe_cache_key(text)
    if key not in _PROBE_CACHE:
        _PROBE_CACHE[key] = probe_input(text)
    return _PROBE_CACHE[key]


def clear_probe_cache() -> None:
    """Empty the probe-verdict cache (for tests and long sessions)."""
    _PROBE_CACHE.clear()
