"""A skill is offered in the domain it serves, and the pointer respects it.

Audit item 15: every skill pointer was offered to the model on every
turn regardless of the domain of the task. This file pins the router
that decides which half a turn is working in, and the two consequences
that follow from it:

  * a chemistry turn is pointed at chemistry playbooks and NOT at office
    ones (the office playbook's first step calls a tool the session
    cannot reach, so the pointer costs a round and reads like the
    agent's own error);
  * the 14 skills that declare a domain no session can BE are reachable
    at all -- before this rule they were offered in no session while the
    "every packaged skill declares a domain" test passed, because each
    did declare something.

The router is cheap and deterministic by contract: table lookups and one
regex sweep, never a model call. ``test_the_router_never_calls_a_model``
pins that, so a later "smarter" classifier cannot quietly cost a request
per turn.

Red on the base commit, for the reasons each test names: ``domain_of``
does not exist there (import error), and the pointer has no ``domain``
parameter.
"""
from __future__ import annotations

import sys

import pytest

from delfin.agent import skill_pointers as sp
from delfin.agent import skills as S


#: The task the pointer mechanism was built for, verbatim in substance.
#: It names methods and a basis set -- unambiguously chemistry.
CHEMISTRY_TASK = (
    "Compute the TD-DFT vertical excitation energies of p-nitroaniline "
    "with PBE0 and wB97X-D4, def2-TZVP, and compare the first bright state."
)

#: A chemistry-sounding task that mentions a spreadsheet word. This is the
#: measured cross-domain misfire: on the base it points at `fill-form`
#: (an office playbook) beside the technical one.
MIXED_TASK = ("Fill the form with the solvation model for each calculation")

#: The office role's own work, phrased the way the office playbooks are
#: described -- verified to match an office skill even at the right domain,
#: so ``test_an_office_turn_keeps_its_own_playbooks`` cannot pass vacuously.
OFFICE_TASK = "Fill the form and reconcile the tables of the spreadsheet"


@pytest.fixture(scope="module")
def installed() -> list:
    return list(S.discover_skills(None))


def _office_names(skills: list) -> set[str]:
    return {s.name for s in skills if "office" in (s.domains or ())}


# ---------------------------------------------------------------------------
# The router: cheap, deterministic, and never empty
# ---------------------------------------------------------------------------

def test_the_router_names_one_of_the_four_domains():
    """Never "" -- a caller handling "" would offer everything or nothing."""
    for text in (CHEMISTRY_TASK, MIXED_TASK, OFFICE_TASK, "", "thanks"):
        assert sp.domain_of(text) in S.SESSION_DOMAINS


def test_a_chemistry_request_is_routed_to_chemistry():
    assert sp.domain_of(CHEMISTRY_TASK) == S.DOMAIN_CHEMISTRY


def test_an_office_request_is_routed_to_office():
    assert sp.domain_of(OFFICE_TASK) == S.DOMAIN_OFFICE


def test_a_plain_code_request_stays_code():
    assert sp.domain_of(
        "Refactor the parser module and add a unit test") == S.DOMAIN_CODE


def test_an_office_role_wins_over_the_words():
    """The role that runs the turn is more certain than its phrasing."""
    assert sp.domain_of("compute the excitation energy", role="office_agent") \
        == S.DOMAIN_OFFICE


def test_a_request_that_names_both_halves_restricts_neither(installed):
    """Both halves named -> neither may be filtered out."""
    both = ("Fill the form with the solvation model, then reconcile the "
            "tables of the excitation energies")
    assert sp.domain_of(both) == S.DOMAIN_CODE


def test_the_router_never_calls_a_model(monkeypatch):
    """No provider is reachable from the router; it is tables and regexes."""
    def _boom(*a, **k):                      # pragma: no cover - must not run
        raise AssertionError("the router reached out to something")
    for mod in ("delfin.agent.api_client", "delfin.agent.model_routing"):
        if mod in sys.modules:
            monkeypatch.setattr(sys.modules[mod], "OpenAIClient", _boom,
                                raising=False)
    # The decision is pure: same input, same answer, and it needs no network.
    first = sp.domain_of(CHEMISTRY_TASK)
    assert first == sp.domain_of(CHEMISTRY_TASK)


# ---------------------------------------------------------------------------
# The defect: a chemistry turn was pointed at an office playbook
# ---------------------------------------------------------------------------

def test_the_pointer_text_itself_stays_inside_the_domain(installed):
    """The behavioural claim, through ``hint`` -- which base already has.

    Every other test in this section needs an API this change adds, so it
    is red on base with an ``AttributeError``: true, but a weaker red than
    the behaviour. ``hint(text, skills)`` has the SAME shape on both
    commits, so this one fails on base because the pointer text names an
    office playbook for a chemistry task -- the defect itself, not a name.
    """
    office = _office_names(installed)
    text = sp.hint(MIXED_TASK, installed)
    assert text, "no pointer at all -- the case proves nothing"
    named = {n for n in office if f"`{n}`" in text}
    assert not named, (
        f"the pointer text offers office playbooks to a chemistry turn: "
        f"{sorted(named)}")


def test_a_chemistry_turn_is_not_pointed_at_an_office_playbook(installed):
    """The measured misfire: `fill-form` (office) beside `mlp-method`."""
    office = _office_names(installed)
    domain = sp.domain_of(MIXED_TASK)
    names = [n for n, _t in sp.match(MIXED_TASK, installed, domain=domain)]
    assert names, "the task matches nothing at all -- the case proves nothing"
    assert not (set(names) & office), (
        f"a {domain} turn is pointed at office playbooks: "
        f"{sorted(set(names) & office)}")
    # And the control: the unfiltered call DOES name one, or the assertion
    # above would hold for a registry that never had the problem.
    unfiltered = {n for n, _t in sp.match(MIXED_TASK, installed)}
    assert unfiltered & office, (
        "no office playbook matches this task even unfiltered, so the "
        "filter is not what removed it")


def test_an_office_turn_keeps_its_own_playbooks(installed):
    """A filter that removes everything protects nothing.

    The office half is small (4 of 72), and this task is its own work, so
    the pinned claim is that the office turn is still shown an office
    playbook -- not merely that the office half is non-empty.
    """
    domain = sp.domain_of(OFFICE_TASK)
    assert domain == S.DOMAIN_OFFICE
    office = _office_names(installed)
    shown = {n for n, _t in sp.match(OFFICE_TASK, installed, domain=domain)}
    assert shown, f"the office turn is pointed at nothing: {sorted(office)}"
    assert shown <= office, (
        f"an office turn is pointed outside its half: {sorted(shown - office)}")


def test_the_chemistry_case_still_reaches_its_playbook(installed):
    """The regression this rule first caused, kept closed.

    The curated chemistry playbooks declare `code` (they call
    `search_docs`), so a chemistry filter that accepted ONLY the
    `chemistry` label removed `orca-spectra-uvvis-esd` from the very turn
    the pointer exists for. Chemistry is a refinement inside the
    technical half.
    """
    domain = sp.domain_of(CHEMISTRY_TASK)
    assert domain == S.DOMAIN_CHEMISTRY
    names = [n for n, _t in sp.match(CHEMISTRY_TASK, installed, domain=domain)]
    assert "orca-spectra-uvvis-esd" in names, (
        f"the chemistry turn lost its playbook; got {names}")


# ---------------------------------------------------------------------------
# Reachability: no skill is offered in no session
# ---------------------------------------------------------------------------

def test_every_declared_skill_is_reachable_in_some_session(installed):
    """The measured hole: 14 skills declared a domain no session can BE.

    `applies_to` answered only office/code, so a skill declaring
    `research` or `data` was offered in neither half -- while
    `test_every_packaged_skill_declares_a_domain` passed. Reachability is
    a weaker claim than relevance, and this is the weakest form that
    cannot be satisfied by a label nobody consults.
    """
    invisible = [s.name for s in installed
                 if not any(s.applies_to(d) for d in S.SESSION_DOMAINS)]
    assert not invisible, (
        f"declared a domain, offered in no session: {invisible}")


def test_the_office_half_never_leaks_into_a_technical_turn(installed):
    """The partition the product depends on, stated as sets.

    The two halves share exactly the ``general`` playbooks (the disciplines
    that apply wherever their tools are); everything else is on one side.
    """
    office = {s.name for s in installed if s.applies_to(S.DOMAIN_OFFICE)}
    code = {s.name for s in installed if s.applies_to(S.DOMAIN_CODE)}
    assert office and code
    shared = {s.name for s in installed
              if not s.domains or "general" in sp.fold_domains(s.domains)}
    assert office & code <= shared, sorted((office & code) - shared)
    assert office - shared and code - shared


def test_every_offered_skill_is_one_the_session_may_run(installed):
    """Advertising never outruns execution.

    The listing a session is offered and the gate the ``skill`` tool applies
    must agree in one direction: a skill named in the listing has to load.
    Measured before this test: an office session was offered the eight
    ``general`` playbooks (``data-sanity-checks``, ``web-cite``, ...) and the
    executor refused every one of them as "does not apply to this workspace".
    """
    stuck = sorted(
        (d, s.name) for d in sp._OFFERED for s in installed
        if sp.offered_in(d, s.domains) and not sp.applies_in(
            d.split(":")[0], s.domains))
    assert not stuck, f"offered but refused at execution: {stuck[:10]}"


# ---------------------------------------------------------------------------
# No new vocabulary, and the ratchets did not move
# ---------------------------------------------------------------------------

def test_the_domain_names_are_the_stores_own():
    """A second vocabulary for the same words is the drift to avoid."""
    from delfin.agent import memory_store as M
    assert S.DOMAIN_OFFICE == M.DOMAIN_OFFICE
    assert S.DOMAIN_CODE == M.DOMAIN_CODE
    assert S.DOMAIN_GENERAL == M.DOMAIN_GENERAL


def test_the_pointer_is_still_optional_for_callers_that_have_no_domain(
        installed):
    """An empty ``domain`` filters nothing: no caller loses what it had."""
    text = CHEMISTRY_TASK
    assert sp.match(text, installed) == sp.match(text, installed, domain="")
