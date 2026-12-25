"""Which skill a piece of text calls for, from the skills' own metadata.

Input: a user message or a tool result, and the skill registry. Output:
at most two pointers naming a skill and the word that called for it.

THE DEFECT THIS CLOSES. 67 skills are installed and the agent is told
about none of them. The ``skill`` tool's whole schema is 107 tokens --
"Skill name, no slash", no enum -- and 6 of the 67 names appear in the
51k-character system prompt only as coincidental matches of common words
(``loops``, ``merge``, ``pr``, ``push``). ``pipeline-build``, which says
in as many words "work only through the MCP server delfin-tools; never
hand-roll pipeline logic", is not in it.

Measured consequence, on a real 33-minute run: the agent called
``write_file`` 20 times and ``bash`` 46 times to assemble and start ORCA
by hand, 12 of its 14 calculations were abandoned, and the 26 tools of
the ``delfin-tools`` server -- offered on that request -- were called
zero times. The field's two failure modes are exactly these ends: full
documentation floods the context, and no documentation produces invented
calls. This repository sat at the second end.

WHY A POINTER AND NOT A DIRECTORY. Measured here: names plus the
descriptions the registry already resolves cost 1,461 tokens, 12% of a
prompt head whose budget has no slack; names alone cost about 370. A
pointer costs about 60 tokens WHEN IT FIRES and nothing otherwise, and
it answers the question the directory answers badly -- not "what exists"
but "what applies to this". ``repo_error_hints`` already does exactly
this for one skill, section by section, so this is that mechanism
generalised rather than a second one invented beside it. The two differ
in granularity on purpose: that module points at a SECTION of
git-errors, this one points at a skill.

THE TRIGGERS ARE THE METADATA. No trigger table: a second list for 67
skills is a list that drifts from the first, which is the defect this
repository keeps producing. A skill's name and description ARE its
trigger, which also means a skill nobody can find has a DESCRIPTION
problem and is fixed by writing a better one -- not by adding a pattern
here. Ten skills currently carry fewer than two distinctive terms; a
test names them so the gap is visible and reducible.

WHAT COUNTS AS DISTINCTIVE is computed, not listed. A term in many
skills' metadata ("run", "method", "report", "delfin") cannot select
between them, so the cut is on document frequency over the registry
itself. A hand-written stopword list would be the same drift in
miniature.
"""
from __future__ import annotations

import re
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Optional

# --------------------------------------------------------------------------
# The domain vocabulary the catalogue is routed on (audit item 15)
# --------------------------------------------------------------------------
#
# ``memory_store`` already splits sessions into office / code / general for
# its own records, and that split is reused here rather than re-invented:
# its comment says code covers "source, calculations, methodology" because
# they are one workspace in practice. For SKILLS that fold is one step too
# coarse, and the reason is a token bill, not a taxonomy: a session in a
# Python repository with no chemistry in it is charged the description of
# every ORCA and xTB playbook on every request, and cannot execute a step
# of any of them. So the technical half is routed by what the folder
# actually holds, and ``chemistry`` is a REFINEMENT of ``code`` -- never a
# peer that would hide the git and test playbooks from a chemistry session.
DOMAIN_CHEMISTRY = "chemistry"
DOMAIN_CODE = "code"
DOMAIN_OFFICE = "office"
DOMAIN_GENERAL = "general"
SKILL_DOMAINS = (DOMAIN_CHEMISTRY, DOMAIN_CODE, DOMAIN_OFFICE,
                 DOMAIN_GENERAL)

#: Tags shipped before the vocabulary existed, folded onto it so a playbook
#: cannot be orphaned by a word the router does not know. ``data``,
#: ``research`` and ``web`` are disciplines that apply wherever their tools
#: are; ``agent`` / ``agent-orchestration`` direct sub-agents, which is
#: technical work.
_DOMAIN_ALIASES = {
    "data": DOMAIN_GENERAL,
    "research": DOMAIN_GENERAL,
    "web": DOMAIN_GENERAL,
    "agent": DOMAIN_CODE,
    "agent-orchestration": DOMAIN_CODE,
    "descriptors": DOMAIN_CHEMISTRY,
    "solvation": DOMAIN_CHEMISTRY,
    "workflow": DOMAIN_CHEMISTRY,
    "workflows": DOMAIN_CHEMISTRY,
}

#: What a session may EXECUTE, by domain. Never narrower than what it is
#: offered (an advertised skill the executor then refuses is a dead end), and
#: wider for the technical half: a name said out loud is an instruction, and
#: that half can follow a chemistry playbook it was not advertised (the tools
#: are its tools). ``general`` runs everywhere; an office-declared skill runs
#: only in an office session.
_APPLICABLE = {
    "": SKILL_DOMAINS,
    DOMAIN_OFFICE: (DOMAIN_OFFICE, DOMAIN_GENERAL),
    DOMAIN_CODE: (DOMAIN_CODE, DOMAIN_CHEMISTRY, DOMAIN_GENERAL),
    DOMAIN_CHEMISTRY: (DOMAIN_CHEMISTRY, DOMAIN_CODE, DOMAIN_GENERAL),
}

#: What a session is ADVERTISED. Narrower on purpose: the listing rides on
#: every request's ``skill`` schema, so advertising is the part with a price.
#: The empty key is the fail-open tier -- a session whose domain cannot be
#: determined keeps the whole catalogue. ``code`` is wide because it now
#: only arrives UNREFINED (a caller that passed a domain but no folder, or
#: a folder that could not be looked at); ``confirmed_code`` is what
#: ``offered_domain`` returns once it has LOOKED and found no chemistry,
#: and only that tier drops the chemistry playbooks.
DOMAIN_INSPECTED_NOT_CHEMISTRY = "code:not-chemistry"
_OFFERED = {
    "": SKILL_DOMAINS,
    DOMAIN_OFFICE: (DOMAIN_OFFICE, DOMAIN_GENERAL),
    DOMAIN_CODE: (DOMAIN_CODE, DOMAIN_CHEMISTRY, DOMAIN_GENERAL),
    DOMAIN_INSPECTED_NOT_CHEMISTRY: (DOMAIN_CODE, DOMAIN_GENERAL),
    DOMAIN_CHEMISTRY: (DOMAIN_CHEMISTRY, DOMAIN_CODE, DOMAIN_GENERAL),
}

#: Folders that mean "this workspace computes": a DELFIN run directory or a
#: DELFIN checkout. The rule unions the two detectors already in the tree
#  (``api_client._is_delfin_workspace`` on the source layout,
#  ``cli._is_delfin_workspace`` on run artifacts) and adds the two markers a
#  bare run directory has without either. Cost: a few ``exists()`` calls on
#  a path already resolved -- no model call, no clock, no host state.
CHEMISTRY_MARKERS = (
    "delfin/agent/__init__.py", "delfin/__init__.py",
    "CONTROL.txt", "delfin_run.log", "initial_OCCUPIER",
    "calc", "archive", "remote_archive",
)


def fold_domains(domains: Iterable[str] | None) -> frozenset:
    """The canonical domains a ``domains:`` line means.

    Lowercased, aliases folded, and an unrecognised tag read as
    ``general`` -- a typo in one skill's front matter must not be able to
    hide that skill from every session at once, which is the failure mode
    the fourteen stranded playbooks were.
    """
    out = set()
    for raw in domains or ():
        d = str(raw).strip().lower()
        if not d:
            continue
        out.add(_DOMAIN_ALIASES.get(d, d if d in SKILL_DOMAINS
                                    else DOMAIN_GENERAL))
    return frozenset(out)


def _route(table: dict, domain: str, folded: frozenset) -> bool:
    """Membership in one of the two routing tables, alias-folded both ends.

    A skill naming no domain stays universal, exactly as before: the
    curated set declares its half, a user's own playbook need not.
    """
    if not folded:
        return True
    allowed = table.get((domain or "").strip().lower(), SKILL_DOMAINS)
    return bool(folded & set(allowed))


def applies_in(domain: str, domains: Iterable[str] | None) -> bool:
    """Whether a session in *domain* may RUN a skill declaring *domains*."""
    return _route(_APPLICABLE, domain, fold_domains(domains))


def offered_in(domain: str, domains: Iterable[str] | None) -> bool:
    """Whether a session in *domain* is TOLD about a skill declaring them."""
    return _route(_OFFERED, domain, fold_domains(domains))


def is_chemistry_workspace(workspace: Any) -> bool:
    """Whether *workspace* holds DELFIN's own artifacts. False for a folder
    that exists and holds none, and for one that cannot be looked at --
    which is why the routing tier, not this predicate, decides fail-open."""
    if workspace is None:
        return False
    try:
        ws = Path(str(workspace)).expanduser()
        return any((ws / marker).exists() for marker in CHEMISTRY_MARKERS)
    except OSError:
        return False


def offered_domain(workspace: Any, domain: str) -> str:
    """Refine a coarse session domain with the kind of the folder.

    ``api_client._session_domain`` answers office or code -- the vocabulary
    the memory store uses -- and passes the folder on to the loader, which
    is where this runs. Three outcomes for a technical session:

    * folder holds DELFIN's artifacts -> ``chemistry``;
    * folder was read and holds none -> ``code:not-chemistry``, the one
      tier that drops the chemistry playbooks from the listing;
    * no folder, or one that cannot be read -> ``code`` unchanged, the
      wide tier. Dropping half the technical catalogue on the strength of
      a path that could not be stat'ed is failing closed on advertising,
      and advertising is exactly where failing closed hides a playbook a
      session legitimately has.

    An office domain is already decided by role or folder kind and an
    empty one means no caller asked for routing; both pass through.
    """
    d = (domain or "").strip().lower()
    if d != DOMAIN_CODE or workspace is None:
        return d
    try:
        if not Path(str(workspace)).expanduser().is_dir():
            return d
    except OSError:
        return d
    return DOMAIN_CHEMISTRY if is_chemistry_workspace(
        workspace) else DOMAIN_INSPECTED_NOT_CHEMISTRY

#: A term occurring in more than this many skills' metadata cannot
#: select between them. Three of 67 is about 4%: `casscf` (1) selects,
#: `report` (many) does not. Computed against the registry, so adding
#: skills re-tunes it without an edit here.
MAX_SKILLS_PER_TERM = 3

#: Terms shorter than this are noise in both directions.
MIN_TERM_LEN = 4

#: At most two pointers, as repo_error_hints allows at most two sections
#: per result: a turn that is handed five playbooks reads none.
MAX_POINTERS = 2

#: A match needs this many distinctive terms. One is a coincidence --
#: `pipeline` occurs in prose that has nothing to do with assembling
#: one -- and requiring two was measured to be the difference between
#: pointing at `pipeline-build` for "set up a TD-DFT pipeline" and
#: pointing at it for "the CI pipeline is red".
MIN_TERMS_FOR_MATCH = 2

#: Only the tail of a long text is scanned, as repo_error_hints does:
#: the relevant words are near the end of a message or a result.
SCAN_TAIL_CHARS = 4000

_WORD = re.compile(r"[a-z][a-z0-9]{2,}")


def _words(text: Optional[str]) -> set[str]:
    return set(_WORD.findall(str(text or "").lower()))


def _metadata_words(skill: Any) -> set[str]:
    """The terms a skill's own metadata offers as triggers."""
    name = str(getattr(skill, "name", "") or "").replace("-", " ")
    desc = str(getattr(skill, "description", "") or "")
    return {w for w in (_words(name) | _words(desc)) if len(w) >= MIN_TERM_LEN}


def distinctive_terms(skills: Iterable[Any]) -> dict[str, set[str]]:
    """Per skill, the terms that select IT rather than the registry.

    Document frequency over the registry decides: a term in more than
    MAX_SKILLS_PER_TERM skills describes the project, not the skill.
    """
    per: dict[str, set[str]] = {}
    for s in skills:
        name = str(getattr(s, "name", "") or "")
        if name:
            per[name] = _metadata_words(s)
    df: Counter = Counter()
    for words in per.values():
        for w in words:
            df[w] += 1
    return {n: {w for w in words if df[w] <= MAX_SKILLS_PER_TERM}
            for n, words in per.items()}


def unfindable(skills: Iterable[Any]) -> list[str]:
    """Skills whose metadata cannot select them, in name order.

    Reported rather than patched around: a skill here needs a better
    DESCRIPTION, and adding a trigger pattern for it would start the
    second list this module exists to avoid.
    """
    terms = distinctive_terms(skills)
    return sorted(n for n, w in terms.items() if len(w) < MIN_TERMS_FOR_MATCH)




# --------------------------------------------------------------------------
# The session domain: cheap, deterministic, and never empty (audit item 15)
# --------------------------------------------------------------------------
#
# ``memory_store`` already splits sessions into office / code / general for
# its own records, and ``api_client`` already resolves the session domain
# the same way (its _session_skills asks ``domain_for_role`` and
# ``is_office_workspace``). ``toolsets._REQUEST_TERMS`` already pins the
# chemistry and office vocabulary in both directions. This function is the
# one place those three meet for SKILL ROUTING -- no second term list, no
# second registry, no model call: the folder kind and the words the turn
# itself carries decide, and the answer is pure.

#: The domains a session can BE. ``chemistry`` is a refinement of ``code``
#: -- never a peer, so the git and test playbooks stay reachable in a
#: chemistry session and the CREST playbook reaches the session it serves.
SESSION_DOMAINS = (DOMAIN_CHEMISTRY, DOMAIN_CODE, DOMAIN_OFFICE,
                   DOMAIN_GENERAL)


def domain_of(text: str, role: str = "", workspace: Any = None) -> str:
    """Which of the four domains THIS turn is, from cheap evidence only.

    The role wins over the wording (the role that runs the turn is more
    certain than its phrasing), the workspace kind wins over its folder
    colour, and the request terms decide for the text itself. A turn that
    names both halves restricts neither, so it stays ``code`` -- the wide
    half -- rather than an arbitrary one. Never returns ``""``: a caller
    handed an empty answer would offer everything or nothing.
    """
    from .memory_store import domain_for_role, is_office_workspace

    # 1. The role that runs the turn outranks its wording.
    if domain_for_role(role or "") == "office":
        return DOMAIN_OFFICE

    # 2. The workspace kind outranks the folder's decoration.
    if workspace is not None and is_office_workspace(workspace):
        return DOMAIN_OFFICE

    # 3. The request's own vocabulary, from the terms toolsets already
    # pins -- chemistry words, office words -- with the both-halves case
    # answered as ``code`` so no half is filtered out of it.
    from .toolsets import request_groups
    groups = set(request_groups(text))
    chem = "chemistry" in groups
    office = "office" in groups
    if chem and office:
        return DOMAIN_CODE
    if office:
        return DOMAIN_OFFICE
    if chem:
        return DOMAIN_CHEMISTRY

    # 4. Fail open onto the wide technical half: the folder's default
    # session is a code session, and the wide half cannot hide a playbook
    # the turn needed.
    return DOMAIN_CODE


def match(text: str, skills: Iterable[Any], *,
          limit: int = MAX_POINTERS,
          domain: str = "") -> list[tuple[str, tuple[str, ...]]]:
    """``[(skill name, the terms that matched)]``, best first.

    Empty for text that calls for nothing, which is most text. Ranked by
    how many distinctive terms matched, then by name so the order is
    stable across sessions -- a pointer that moves between runs is a
    pointer nobody can test.

    ``domain`` filters the matches to the session's own half: a chemistry
    turn is not pointed at an office playbook (the measured misfire --
    ``fill-form`` beside ``mlp-method``). An empty ``domain`` filters
    nothing, so a caller that has no domain loses nothing it had.
    """
    body = str(text or "")[-SCAN_TAIL_CHARS:]
    found = _words(body)
    if not found:
        return []
    skills = list(skills)
    if domain:
        skills = [s for s in skills if applies_in(domain,
                                                  getattr(s, "domains", ()))]
    # TWO TERMS, ALWAYS, and the plaster that was here is gone.
    #
    # A single term unique to one skill's metadata used to be treated as
    # decisive, because "TD-DFT vertical excitation energies" matched
    # `excitation` and nothing else. That was a workaround for broken
    # metadata, not a rule: three skills carried ">-" as their whole
    # description (a YAML folded block the line-based front-matter
    # reader took literally) and 28 more were described by their title
    # alone. With the block scalars folded and the `>` cue read, the
    # same sentence matches `energies`, `excitation` and `state` -- so
    # the rule is unnecessary, and it cost two false positives that no
    # frequency trick removes: "the CI pipeline is red" selected
    # `pipeline-build` and "thanks, that looks good" selected
    # `provenance`, both on one ambiguous English word.
    out: list[tuple[int, str, tuple[str, ...]]] = []
    for name, terms in distinctive_terms(skills).items():
        hit = tuple(sorted(terms & found))
        if len(hit) >= MIN_TERMS_FOR_MATCH:
            out.append((len(hit), name, hit))
    out.sort(key=lambda row: (-row[0], row[1]))
    return [(name, hit) for _n, name, hit in out[:max(0, int(limit))]]


def pointer(matches: list[tuple[str, tuple[str, ...]]]) -> str:
    """The text a turn carries, or "" for no match.

    Names the skill, the tool that loads it and the words that called
    for it. The words matter: a pointer that cannot be argued with is a
    pointer that gets ignored when it is wrong.
    """
    if not matches:
        return ""
    parts = [f"`{name}` ({', '.join(terms)})" for name, terms in matches]
    return ("A playbook covers this: " + "; ".join(parts)
            + ". `skill(name=...)` loads one; it is a procedure that has "
              "been measured here, not a suggestion.")


def hint(text: str, skills: Iterable[Any], *,
         shown: Optional[set] = None,
         domain: str = "") -> str:
    """``pointer`` for *text*, each skill named at most once per session.

    ``shown`` is the session's set, passed in rather than kept here:
    this module holds no state, so a test cannot be decided by an
    earlier test's run. ``domain`` filters what the pointer names to the
    session's own half. An empty ``domain`` is DERIVED, not skipped:
    ``domain_of`` reads the turn's own words -- cheap, deterministic,
    no model call -- so a mixed task is never pointed at a playbook
    from the other half. An explicit ``domain`` wins, and ``match``
    with an explicitly empty one still filters nothing.
    """
    found = match(text, skills, domain=domain or domain_of(text))
    if shown is not None:
        found = [(n, t) for n, t in found if n not in shown]
    if not found:
        return ""
    if shown is not None:
        for name, _terms in found:
            shown.add(name)
    return pointer(found)
