"""A curated rule FILE is a space source: ``ruleset:<path>``.

Red on the base ``land/cd-space-verb`` (PR #1413), for the reasons each test
names: there ``get_source("ruleset:<path>")`` raises ``KeyError`` -- the
only sources are ``operator:<name>`` -- so every test that resolves the
ruleset family fails at resolution, and the record has no
``file``/``sha256`` keys to read, and the loader has no ``rule_file_digest``.
Where a seam is shared with the base (an operator source still builds; the
shipped organic.txt still loads), the test keeps that anchor AND adds the
new claim, so a red names the new seam, not a broken environment.

What the source is required to guarantee (the package's own words):

* it writes NO second loader and NO second engine -- the file is read by
  ``delfin.chemdarwin.rules.load_rule_file`` (refusal with the 1-based line
  number) and applied by ``delfin.chemdarwin.morphing.apply_rules``;
* a caller who named no file is refused BY NAME before any work;
* the record carries, per source, the file it read and the sha256 of its
  bytes -- a space built from a rule set nobody can identify afterwards is
  not evidence;
* the rule recorded per molecule is the SMARTS line from that file.
"""
from __future__ import annotations

import hashlib
import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

BENZENE = "c1ccccc1"


def _rules_dir():
    from delfin.chemdarwin.rules import shipped_rules_dir
    return shipped_rules_dir()


def _require_family():
    """Fail by name (not by collection error) when the seam is absent."""
    try:
        from delfin.chemdarwin.space import get_source  # noqa: F401
    except ImportError as exc:  # pragma: no cover
        raise AssertionError(
            "delfin.chemdarwin.space cannot be imported: "
            f"{exc}") from exc


def test_the_ruleset_name_resolves_and_the_source_builds(tmp_path):
    """RED ON BASE: get_source('ruleset:<path>') raises KeyError there.

    On the branch it returns a source that grows a real space around
    benzene with the shipped curated set.
    """
    _require_family()
    from delfin.chemdarwin.space import build_space, get_source, get_strategy

    source = get_source(f"ruleset:{_rules_dir() / 'organic.txt'}")
    assert source.needs_data is None
    space = build_space([BENZENE], [source], get_strategy("exhaustive"),
                        depth=1, rng=random.Random(1), max_molecules=50)
    made = [s for s in space.molecules() if s != BENZENE]
    assert made, "the curated set produces nothing on benzene, so this " \
                 "source reaches nothing and proves nothing"


def test_a_caller_who_named_no_file_is_refused_by_name_before_any_work():
    """RED ON BASE: 'ruleset' does not resolve there (KeyError), so the
    needs_data refusal cannot even be reached.

    On the branch, get_source("ruleset") is the UNCONFIGURED source: its
    needs_data names the missing rule-file path, and build_space refuses it
    BY NAME before touching a seed -- never a silently empty space.
    """
    _require_family()
    from delfin.chemdarwin.space import build_space, get_source, get_strategy

    source = get_source("ruleset")
    assert source.needs_data, "the source must declare what data it needs"
    assert "rule file" in source.needs_data
    with pytest.raises(ValueError) as refusal:
        build_space([BENZENE], [source], get_strategy("exhaustive"), depth=1)
    text = str(refusal.value)
    assert "ruleset:" in text and "needs" in text, (
        f"the refusal must name the source and its missing data: {text}")


def test_the_record_names_the_file_and_the_bytes_it_read(tmp_path):
    """RED ON BASE: the record's source rows carry no file/sha256 keys.

    The digest must be the sha256 of the file's actual bytes -- a quote of
    the path without a digest cannot be checked against the file it names.
    """
    _require_family()
    from delfin.chemdarwin.space import build_space, get_source, get_strategy

    rule_file = _rules_dir() / "organic.txt"
    source = get_source(f"ruleset:{rule_file}")
    space = build_space([BENZENE], [source], get_strategy("exhaustive"),
                        depth=1, rng=random.Random(1), max_molecules=50)
    # space_record imported lazily below for the same red-on-base clarity.
    from delfin.chemdarwin.space import space_record
    record = space_record(space, {"seeds": [BENZENE]})
    rows = [s for s in record["sources"] if s["name"].startswith("ruleset:")]
    assert rows, f"no ruleset source row in {record['sources']}"
    row = rows[0]
    assert row["file"] == str(rule_file)
    assert row["sha256"] == hashlib.sha256(
        rule_file.read_bytes()).hexdigest(), (
        "the recorded digest is not the digest of the file's bytes")


def test_the_digest_follows_the_bytes_not_the_path(tmp_path):
    """A mutant that digests a constant, or re-reads late, dies here.

    Same path, different content (copied, edited, copied back): the digest
    must change when the bytes change -- an edited rule set is a different
    space even under the same name.
    """
    _require_family()
    from delfin.chemdarwin.space import RuleSetSource

    a = tmp_path / "one.txt"
    a.write_text("[cH:1]>>[c:1]Cl  # chlorinate\n", encoding="utf-8")
    before = RuleSetSource(a).record_provenance["sha256"]
    a.write_text("[cH:1]>>[c:1]Br  # brominate\n", encoding="utf-8")
    after = RuleSetSource(a).record_provenance["sha256"]
    assert before != after, "the digest ignores the file's bytes"
    assert after == hashlib.sha256(a.read_bytes()).hexdigest()


def test_the_recorded_rule_is_the_smarts_line_from_the_file():
    """RED ON BASE: the source does not exist there.

    Chlorobenzene must record the chlorination SMARTS as loaded -- comments
    stripped, the line as the loader returns it -- not the source name and
    not a hand-typed copy.
    """
    _require_family()
    from delfin.chemdarwin.space import build_space, get_source, get_strategy

    source = get_source(f"ruleset:{_rules_dir() / 'organic.txt'}")
    space = build_space([BENZENE], [source],
                        get_strategy("exhaustive"), depth=1,
                        rng=random.Random(1), max_molecules=200)
    entry = space.entries.get("Clc1ccccc1")
    assert entry is not None, (
        f"chlorobenzene not in the space: {sorted(space.entries)[:10]}")
    assert entry["origin"].rule == "[c&H1:1]>>[c:1]Cl", (
        f"the rule recorded is {entry['origin'].rule!r}, which no one can "
        f"reproduce the step from")


def test_a_malformed_rule_file_is_refused_with_its_line_before_a_build(tmp_path):
    """The guard the loader already gives, wired in: refusal BY NAME,
    with file and 1-based line number, at source construction -- before
    any seed is touched. A source that deferred the load into propose()
    would half-build a space and die mid-round; this refuses at get_source.
    """
    _require_family()
    from delfin.chemdarwin.rules import RuleFileError
    from delfin.chemdarwin.space import get_source

    bad = tmp_path / "bad.txt"
    bad.write_text("[cH:1]>>[c:1]Cl\nthis is not a reaction\n",
                   encoding="utf-8")
    with pytest.raises(RuleFileError) as refusal:
        get_source(f"ruleset:{bad}")
    text = str(refusal.value)
    assert "bad.txt:2" in text, (
        f"the refusal must name the file and the 1-based line: {text}")


def test_the_shipped_forbidden_patterns_constrain_the_source(tmp_path):
    """RED ON BASE: no ruleset source to constrain there.

    One rule plus one forbidden pattern, both through their loaders: the
    space without the pattern file holds the product; with it, the seed
    stands alone and the refusal keeps an example. This is what
    --forbidden-file is FOR, measured on the source, not the flag.
    """
    _require_family()
    from delfin.chemdarwin.space import (RuleSetSource, build_space,
                                         get_strategy)

    rules = tmp_path / "r.txt"
    # [CH2:1] in the product, not [CH3:1]: the mapped carbon keeps its
    # carbon neighbour, so a forced CH3 plus the new Cl would be a
    # five-bonded carbon the engine counts as unsanitisable.
    rules.write_text("[CH3:1]>>[CH2:1]Cl\n", encoding="utf-8")
    forbidden = tmp_path / "f.txt"
    forbidden.write_text("[Cl][#6]\n", encoding="utf-8")

    def _molecules(**kwargs):
        space = build_space(["CC"], [RuleSetSource(rules, **kwargs)],
                            get_strategy("exhaustive"), depth=1,
                            rng=random.Random(1))
        return sorted(s for s in space.molecules() if s != "CC")

    assert _molecules() == ["CCCl"], "the rule must fire without a filter"
    filtered = _molecules(forbidden_file=forbidden)
    assert filtered == [], (
        f"the forbidden pattern did not constrain the source: {filtered}")


# ---------------------------------------------------------------------------
# claims about seams this package shares with the base: each carries the
# NEW assertion that makes it red on the base, so no row here is green on
# both sides (the land gate refuses both-sides controls).
# ---------------------------------------------------------------------------

def test_an_operator_row_carries_explicit_null_provenance():
    """RED ON BASE: on the base the record's source rows carry no
    file/sha256 keys at all. On the branch an operator source that read no
    file carries them as explicit nulls -- always present, null when
    nothing was read, so a reader never mistakes an omitted key for an
    unmodified file.
    """
    _require_family()
    from delfin.chemdarwin.space import build_space, get_source, get_strategy

    source = get_source("operator:mutation:oh_to_nh2")
    space = build_space(["CCO"], [source], get_strategy("exhaustive"),
                        depth=1, rng=random.Random(1))
    assert "CCN" in space.molecules(), (
        "the operator route must still build: the anchor of the red below")
    from delfin.chemdarwin.space import space_record
    row = space_record(space, {})["sources"][0]
    assert "file" in row and "sha256" in row, (
        "the keys must always be present")
    assert row["file"] is None and row["sha256"] is None


def test_the_loader_reads_the_shipped_rule_set_with_a_digestable_identity():
    """RED ON BASE: organic.txt loads there too (18 rules), but the loader
    exposes no ``rule_file_digest`` -- provenance had nowhere to come from.

    The count is the anchor (an unreadable shipped file fails the same on
    both sides and would make the red meaningless); the new claim is that
    the module now hands back the digest of exactly those bytes, so the
    record's sha256 has one defined source instead of every caller hashing
    its own copy.
    """
    from delfin.chemdarwin import rules

    assert len(rules.SHIPPED_ORGANIC_RULES) == 18
    digest = rules.rule_file_digest(_rules_dir() / "organic.txt")
    assert digest == hashlib.sha256(
        (_rules_dir() / "organic.txt").read_bytes()).hexdigest()


def test_the_digest_refuses_a_missing_file_by_name(tmp_path):
    """RED ON BASE: rule_file_digest does not exist there.

    The claim beyond existence: a missing rule file is refused with
    RuleFileError naming the path -- the loader family's own error, not a
    raw FileNotFoundError escaping the record writer. A mutant that drops
    this raise dies here: the bytes read then fails with the WRONG error
    type, and the CLI would print a traceback where it prints a refusal.
    """
    from delfin.chemdarwin.rules import RuleFileError, rule_file_digest

    missing = tmp_path / "absent.txt"
    with pytest.raises(RuleFileError) as exc:
        rule_file_digest(missing)
    assert "absent.txt" in str(exc.value), (
        "the refusal must name the file that is not there")


def test_partners_fuse_only_when_the_driver_offers_them(tmp_path):
    """RED ON BASE: RuleSetSource does not exist there.

    A two-template rule needs a second reactant; the engine takes it from
    the partners map this source builds when -- and only when -- the
    driver handed it more than one molecule. Both halves are asserted
    because a mutant of the guard flips exactly one of them: inverting it
    loses every fusion product (second assert fails), widening it hands
    partners the driver never offered (first assert fails -- the product
    carries a partner atom the single parent cannot supply).
    """
    _require_family()
    import random as _random

    from delfin.chemdarwin.space import Candidate, RuleSetSource

    # The shipped biaryl coupling: TWO reactant templates, so RDKit needs
    # two real molecules -- a product with no second molecule to match is
    # impossible, unlike a rule with an unmapped product atom RDKit could
    # fabricate from nothing.
    rule = tmp_path / "biaryl.txt"
    rule.write_text("[cH:1].[cH:2]>>[c:1][c:2]  # couple two arenes\n",
                    encoding="utf-8")
    source = RuleSetSource(rule)
    solo = source.propose([Candidate(BENZENE, ("seed",))], _random.Random(7))
    assert solo.found == (), (
        f"a single benzene fused with a partner it was never given: "
        f"{solo.found}")
    fused = source.propose([Candidate(BENZENE, ("seed",)),
                            Candidate(BENZENE, ("m",))], _random.Random(7))
    assert any("c2ccccc2" in smiles and smiles.count("c") >= 10
               for smiles, _ in ((f[0], f[1]) for f in fused.found)), (
        f"the partner never reached the engine: {fused.found} "
        f"reason={fused.reason}")


def test_the_source_asks_for_as_many_parents_as_its_widest_rule(tmp_path):
    """RED ON BASE: RuleSetSource does not exist there.

    The driver only offers partners if the source ASKS for more parents,
    so a source that derived parents_wanted wrong would silently never
    fuse -- the same fusion the tab does, dropped without a word. Both
    ends are pinned: a one-template file asks for one (a mutant raising
    it to 2 would hand rules partners they never use), a file whose
    widest rule takes two asks for two (a mutant pinning it to 1 starves
    every fusion rule in the file).
    """
    _require_family()
    from delfin.chemdarwin.space import RuleSetSource

    one = tmp_path / "one.txt"
    one.write_text("[cH:1]>>[c:1]Cl  # one template\n", encoding="utf-8")
    assert RuleSetSource(one).parents_wanted == 1
    two = tmp_path / "two.txt"
    two.write_text("[cH:1]>>[c:1]Cl  # one template\n"
                   "[cH:1].[cH:2]>>[c:1][c:2]  # two templates\n",
                   encoding="utf-8")
    assert RuleSetSource(two).parents_wanted == 2


def test_the_source_hands_the_engine_partners_only_when_offered(tmp_path,
                                                                monkeypatch):
    """The partners contract, observed at the engine boundary.

    Products alone cannot pin every guard variant: a widened guard still
    hands the engine an EMPTY partner list, which the engine ignores, so
    no product changes. This test asserts what the source passes -- None
    when the driver offered one molecule, a populated {rule: partners}
    map when it offered more -- which is the seam this line owns: no
    mutant of the guard (inverted, widened to >=, or reversed) passes
    both halves.
    """
    _require_family()
    import random as _random

    from delfin.chemdarwin import morphing
    from delfin.chemdarwin.space import Candidate, RuleSetSource

    seen = []
    real_apply = morphing.apply_rules

    def spy(*args, **kwargs):
        seen.append(kwargs.get("partners"))
        return real_apply(*args, **kwargs)

    monkeypatch.setattr(morphing, "apply_rules", spy)
    rule = tmp_path / "biaryl.txt"
    line = "[cH:1].[cH:2]>>[c:1][c:2]"
    rule.write_text(f"{line}  # couple two arenes\n", encoding="utf-8")
    source = RuleSetSource(rule)
    source.propose([Candidate(BENZENE, ("seed",))], _random.Random(7))
    assert seen[-1] is None, (
        f"one molecule must pass partners=None, got {seen[-1]!r}")
    source.propose([Candidate(BENZENE, ("seed",)),
                    Candidate("c1ccc(F)cc1", ("m",))], _random.Random(7))
    got = seen[-1]
    assert got == {line: ("c1ccc(F)cc1",)}, (
        f"two molecules must pass the partner to every rule line, got "
        f"{got!r}")
