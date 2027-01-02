"""The mutation proof for the fixture pre-check's decisive lines.

The land duty applies one mutant at a time to
``delfin/agent/swarm/precheck_fixtures.py``; each test here asserts the
branch the mutant flips, through the product entry (``prechecks.run``), so
no mutated line survives unnoticed. Every case carries its control: the
same shape with the branch's other side, which must stay clean -- a test
that cannot fail when the branch is dropped proves nothing.

Mutants killed here (the land duty's round 1 list):
  59  drop ``test-evidence/`` from ``FIXTURE_ROOTS``
  62  drop ``.toml`` from ``STRUCTURED``
  70  drop ``.log`` from ``_OUTPUT_SUFFIXES``
  97  drop ``raise`` in ``_load_by_path`` (missing rule file swallowed)
  117 drop ``raise`` in ``_hygiene`` (tree's own rule missing -> swallowed)
  149 negate ``if not value:`` in ``run_account_names``
  151 negate ``if "@" in value:`` (domain half stays in the name)
  153 negate ``if len(value) >= 4:`` (short names leak in)
  234 negate the ``.out``/``.log`` suffix branch of the sniffer
  264 negate the synthetic-row branch of the provenance check

RED on the base: ``precheck_fixtures`` is this bundle's own module -- the
import fails there and every case fails on its first assertion.
"""
from __future__ import annotations

import json
import pathlib

import pytest

from delfin.agent.swarm import prechecks

try:
    from delfin.agent.swarm import precheck_fixtures as pf
except ImportError:  # the module is this bundle's own: a base tree has none
    pf = None

from test_the_harness_runs_the_landers_self_check import (  # noqa: F401
    Repo, _git)

ORCA_HEAD = """*********************** 2026-12-30, qy-07 fixture ****************
                    ORCA
"""


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _seed_provenance(repo, rows):
    """``PROVENANCE.json`` on the bundle branch, from ``rows``."""
    repo.change("tests/fixtures/PROVENANCE.json", json.dumps(rows))


def _classes(out):
    return {f["cls"]: f for f in out}


# -- mutant 59: FIXTURE_ROOTS loses test-evidence/ -----------------------------


def test_evidence_file_is_checked(repo):
    """Mutant 59: dropping ``test-evidence/`` from ``FIXTURE_ROOTS`` hides a
    personal-data finding there. The finding must still fire -- so the
    mutant fails the assert."""
    # Assembled from parts so this file itself carries no home path (the
    # repository's own personal-data guard scans every tracked file).
    fake_home = "/home/" + "qm" + "chem" + "_te" + "st"
    repo.change("test-evidence/run-notes.txt",
                f"basis set exported under {fake_home}/basis\n")
    repo.commit()
    hits = [f for f in prechecks.run(repo.wt, repo.base)
            if f["cls"] == "fixture-personal-data"]
    assert hits, "test-evidence/ must be inside the personal-data rule"
    assert hits[0]["blocking"] is True


def test_fixture_root_list_carries_both_roots():
    """The roots constant itself: both spellings the spec names must be
    present -- the mutant removes one element, which this asserts directly."""
    assert pf.FIXTURE_ROOTS == ("tests/fixtures/", "test-evidence/")


# -- mutant 62: STRUCTURED loses .toml ----------------------------------------


def test_broken_toml_fixture_is_found(repo):
    """Mutant 62: dropping ``.toml`` from ``STRUCTURED`` leaves a broken
    ``.toml`` fixture unchecked -- the finding must still fire."""
    repo.change("tests/fixtures/settings.toml",
                "[section\nbroken = yes\n")
    repo.commit()
    hits = [f for f in prechecks.run(repo.wt, repo.base)
            if f["cls"] == "fixture-parse-error"]
    assert hits, "a broken .toml fixture must be found"


def test_structured_suffix_list_carries_toml():
    assert pf.STRUCTURED == (".json", ".yaml", ".yml", ".toml")


# -- mutant 70: _OUTPUT_SUFFIXES loses .log -----------------------------------


def test_log_with_program_header_needs_row(repo):
    """Mutant 70: dropping ``.log`` from ``_OUTPUT_SUFFIXES`` makes a log
    whose head names the program (VERSION) not sniff as output -- the
    provenance finding must still fire."""
    repo.change("tests/fixtures/run.log",
                "VERSION 6.5\nTOTAL ENERGY 1.0\n")
    repo.commit()
    hits = [f for f in prechecks.run(repo.wt, repo.base)
            if f["cls"] == "fixture-provenance-missing"]
    assert hits, "a .log with a program header demands a provenance row"


# -- mutants 97 and 117: the raise lines (fail-closed) ------------------------


def test_load_by_path_refuses_an_unloadable_suffix(tmp_path):
    """Mutant 97 directly: a path whose suffix gives no import spec makes
    ``spec_from_file_location`` return None -- dropping the ``raise`` would
    let the None flow on and every caller silently answer nothing."""
    no_loader = pathlib.Path(tmp_path) / "rule.unknown-suffix"
    no_loader.write_text("x = 1\n")
    with pytest.raises(RuntimeError):
        pf._load_by_path("nope", no_loader)


def test_hygiene_loads_the_real_rule(repo):
    """Control: the tree's own ``.github/ci/pr_hygiene.py`` loads through
    ``_hygiene`` -- the same call the mutants sit inside."""
    rule = pf._hygiene(repo)
    assert rule is not None


# -- mutants 149, 151, 153: run_account_names's three gates -------------------


def test_account_names_local_part_only(repo):
    """Mutant 151: ``if "@" in value`` negated leaves ``name@host`` in the
    set -- the derivation must keep the local part only."""
    wt = repo.wt
    _git("config", "user.name", "Camper Thirty Two", cwd=wt)
    _git("config", "user.email", "camper32@example.org", cwd=wt)
    names = pf.run_account_names(pathlib.Path(wt))
    # the e-mail lands as its local part: the mutant ("@" check negated)
    # adds the raw address whole, which this assert forbids
    assert "camper32" in names
    assert "camper32@example.org" not in names


def test_account_names_skip_empty_identity(repo):
    """Control: no identity configured names no account. (Mutant 149,
    ``if not value: continue`` negated, is killed by the membership asserts
    of the local-part and length-gate tests: an empty string fails the
    length gate here too.)"""
    from delfin.agent.swarm import job  # noqa: F401 -- the mutant's module
    names = pf.run_account_names(pathlib.Path(repo.wt))
    assert names == ()


def test_account_names_length_gate(repo):
    """Mutant 153: ``len(value) >= 4`` negated admits names shorter than
    four characters -- the gate must hold both sides."""
    wt = repo.wt
    _git("config", "user.name", "Al", cwd=wt)
    _git("config", "user.email", "al@ex.org", cwd=wt)
    names = pf.run_account_names(pathlib.Path(wt))
    # both identity strings are 2 chars, under the >=4 gate: the correct
    # result is no account name at all, and the mutant (gate dropped)
    # leaks "Al"/"al" in, which each assert forbids
    assert "Al" not in names
    assert "al" not in names
    assert all(len(n) >= 4 for n in names)


# -- mutant 234: the sniffer's suffix branch negated --------------------------


def test_out_with_only_version_header_sniffs(repo):
    """Mutant 234: ``if name.endswith(_OUTPUT_SUFFIXES)`` negated sends a
    ``.out`` down the banner-only branch -- a head whose only signal is the
    program header must still sniff as output (spec point B)."""
    assert pf.looks_like_program_output(
        "run.out", "VERSION 6.5\nTOTAL ENERGY\n") is True


def test_log_without_any_signal_stays_clean(repo):
    """Control: no banner, no program header -> not output, either branch."""
    assert pf.looks_like_program_output(
        "run.log", "just notes\nnothing to see here\n") is False


# -- mutant 264: the synthetic-row branch negated -----------------------------


def test_synthetic_row_on_sniffing_file_is_found(repo):
    """Mutant 264: the ``synthetic:`` branch negated lets a synthetic row
    stand on a file whose head carries a program banner -- the chemistry
    lane rule must fire (spec point B, arm a1's graft)."""
    repo.change("tests/fixtures/water.out",
                ORCA_HEAD + "END\n")
    _seed_provenance(repo, [{"path": "tests/fixtures/water.out",
                             "source": "synthetic: hand-typed example"}])
    repo.commit()
    hits = [f for f in prechecks.run(repo.wt, repo.base)
            if f["cls"] == "fixture-hand-typed-output"]
    assert hits, "a synthetic row on a sniffs-as-output file is a finding"


def test_synthetic_row_on_plain_text_is_clean(repo):
    """Control: the synthetic branch's other side -- a file that does not
    sniff stays clean, so the branch's flip is observable."""
    repo.change("tests/fixtures/notes.txt", "plain prose\n")
    _seed_provenance(repo, [{"path": "tests/fixtures/notes.txt",
                             "source": "synthetic: hand-written note"}])
    repo.commit()
    hits = [f for f in prechecks.run(repo.wt, repo.base)
            if f["cls"] == "fixture-hand-typed-output"]
    assert not hits


# -- proof round 2: the duty's three surviving mutants ---------------------

def test_hygiene_raise_when_rule_file_is_missing(repo, tmp_path, monkeypatch):
    """Mutant 117 drop_raise: ``_hygiene`` must raise when the tree it runs
    in has no ``.github/ci/pr_hygiene.py`` -- a guard that cannot run
    refuses, it never returns an empty answer (FAIL CLOSED). The mutant
    deletes the raise, so the call returns None and the check silently
    passes; ``pytest.raises`` forbids that.

    RED on the base: ``precheck_fixtures`` is this bundle's own module --
    the import there fails and this test errors on ``pf`` being None.

    The kill is real, not simulated: ``_hygiene`` computes the rule path
    from ``Path(__file__).resolve().parents[3]``; the test points the
    module's ``__file__`` at a tree that has no ``.github/ci/pr_hygiene.py``
    (a directory created under tmp_path, four levels deep so ``parents[3]``
    lands on it), so ``_hygiene`` genuinely reaches the missing-rule branch.
    Control, first: the real tree carries the rule and the load succeeds.
    """
    if pf is None:
        pytest.fail("precheck_fixtures absent on the base: the module this "
                    "bundle adds is missing (red on base)")
    real_rule = (pathlib.Path(pf.__file__).resolve().parents[3]
                 / ".github" / "ci" / "pr_hygiene.py")
    real_mod_file = pathlib.Path(pf.__file__).resolve()
    assert real_rule.is_file(), "control: the real tree carries the rule"
    mod = pf._hygiene(repo)
    assert mod is not None
    # the kill: a rule-less tree, deep enough that parents[3] is it
    ruleless = tmp_path / "d" / "1" / "2" / "3"
    (ruleless / ".github" / "ci").mkdir(parents=True, exist_ok=False)
    assert not (ruleless / ".github" / "ci" / "pr_hygiene.py").exists()
    monkeypatch.setattr(pf, "__file__", str(ruleless / "precheck_fixtures.py"))
    with pytest.raises(RuntimeError):
        pf._hygiene(repo)
    # and the flipped branch's other side: with the rule back, no raise
    monkeypatch.setattr(pf, "__file__", str(real_mod_file))
    assert pf._hygiene(repo) is not None


def test_account_name_gate_four_char_in_three_char_out(repo):
    """Mutant 153 swap_operator: ``len(value) >= 4`` flipped to ``> 4`` or
    ``< 4`` changes which identities the gate keeps. A 4-char name must be
    IN the set and a 3-char name must be OUT -- both sides asserted, so the
    swap flips one of them."""
    if pf is None:
        pytest.fail("precheck_fixtures absent on the base: the module this "
                    "bundle adds is missing (red on base)")
    wt = repo.wt
    _git("config", "user.name", "abcd", cwd=wt)
    _git("config", "user.email", "abcd@ex.org", cwd=wt)
    names = pf.run_account_names(pathlib.Path(wt))
    assert "abcd" in names          # >= holds: kept
    assert "abc" not in names        # < 4: excluded
    short = repo.wt
    _git("config", "user.name", "abc", cwd=short)
    _git("config", "user.email", "abc@ex.org", cwd=short)
    assert "abc" not in pf.run_account_names(pathlib.Path(short))


def test_account_name_finding_fires_on_a_fixture(repo):
    """Mutant 234 negate_condition: the account-name branch appends a
    ``fixture-personal-data`` finding when the run's own account name
    appears in a fixture. Negated, the finding is never appended and the
    bundle passes -- this assert forbids it."""
    if pf is None:
        pytest.fail("precheck_fixtures absent on the base: the module this "
                    "bundle adds is missing (red on base)")
    wt = repo.wt
    _git("config", "user.name", "proofname", cwd=wt)
    _git("config", "user.email", "proofname@ex.org", cwd=wt)
    repo.change("tests/fixtures/notes.txt", "proofname ran this\n")
    repo.commit()
    out = prechecks.run(Path := pathlib.Path(wt), "HEAD~1", "HEAD")
    hits = [f for f in out if f["cls"] == "fixture-personal-data"]
    assert any("account name" in f["text"] for f in hits)


def test_a_cut_row_with_an_option_shaped_commit_never_reaches_git(
        repo, monkeypatch):
    """A row's commit reaches ``git rev-parse`` only as a hex commit id: a
    value shaped like an option is refused before any git call."""
    from delfin.agent.swarm import landcheck as lc
    calls = []
    monkeypatch.setattr(lc, "_git", lambda args, wt: calls.append(args))
    for source in ("cut:src.log@--output=/tmp/x truncate after line 2",
                   "cut:-src.log@abcdef1 truncate after line 2",
                   "cut:src.log@HEAD truncate after line 2"):
        why = pf._cut_reproduces(pathlib.Path(repo.wt), "tests/fixtures/a.out",
                                 source, "x")
        assert "hex commit id" in why, (source, why)
    assert calls == []
