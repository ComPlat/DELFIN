"""A fragment LIBRARY is a space source: ``fragment:<path>``.

Red on the base ``wave/cd-w6/zz-land`` (b563afe0a), for the reason each test
names: there is no :mod:``delfin.chemdarwin.fragments`` and no
``fragment:<path>`` source, so ``get_source`` raises ``KeyError`` and the
import of the module fails.

What this source is required to guarantee:

* it writes no chemistry of its own -- the cut is RDKit's
  ``rdMMPA.FragmentMol`` (matched-pair analysis's own cutter) and the graft
  is RDKit's ``Chem.molzip``;
* the library is DATA and the record identifies it: path, sha256 of its
  bytes, and the size constraints the cuts were filtered with;
* the rule recorded per molecule is the TRANSFORMATION -- what came out and
  what went in -- not the source name;
* a caller who named no library is refused by name before any work;
* a replacement takes out less than it leaves (matched-pair analysis's
  constraint), so the space does not fill with molecules that kept the new
  group and threw the parent away;
* stereochemistry the cut did not touch survives into the product.
"""
from __future__ import annotations

import hashlib

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

#: 4-dimethylamino-4'-nitrostilbene: donor, bridge and acceptor, each of
#: them a piece a cut can take out.
SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"

#: The same molecule with a tricyanofuran acceptor in place of the nitro
#: group -- the published FTC-type chromophore, and the one product this
#: library is expected to reach from the seed in one step.
TCF_PRODUCT = ("CN(C)c1ccc(/C=C/c2ccc(C3=C(C#N)C(C)(C)OC3=C(C#N)C#N)cc2)"
               "cc1")


def _library(tmp_path, lines: str, name: str = "pieces.txt"):
    path = tmp_path / name
    path.write_text(lines, encoding="utf-8")
    return path


def _space(seeds, sources, depth: int = 1):
    import random

    from delfin.chemdarwin.space import build_space, get_strategy
    return build_space(list(seeds), list(sources), get_strategy("exhaustive"),
                       depth=depth, rng=random.Random(0))


def _shipped(name: str):
    from pathlib import Path

    import delfin.chemdarwin as package
    return Path(package.__file__).parent / "libraries" / name


def test_the_shipped_libraries_load_and_say_what_they_carry():
    """The data that ships is readable data, checked on import of the file.

    Both domains ship: the machinery is property-neutral and the library is
    what makes a space a space of chromophores or of emitters.
    """
    from delfin.chemdarwin.fragments import load_fragment_file

    counts = {}
    for name in ("nlo_acceptors.txt", "nlo_donors.txt", "nlo_bridges.txt",
                 "nlo_ring_systems.txt",
                 "tadf_donors.txt", "tadf_acceptors.txt"):
        path = _shipped(name)
        assert path.is_file(), f"the wheel ships {name}"
        fragments = load_fragment_file(path)
        assert fragments, f"{name} carries entries"
        counts[name] = {fragment.arity for fragment in fragments}
    assert counts["nlo_ring_systems.txt"] == {2}, (
        "a ring system in the chain joins two ends, so every entry carries two "
        f"attachment points: {counts['nlo_ring_systems.txt']}")
    assert counts["nlo_bridges.txt"] == {2}, (
        "a bridge joins two ends, so every bridge carries two attachment "
        f"points: {counts['nlo_bridges.txt']}")
    assert counts["nlo_acceptors.txt"] == {1}
    assert counts["tadf_donors.txt"] == {1}


def test_a_library_entry_without_an_attachment_point_is_refused_by_line(
        tmp_path):
    from delfin.chemdarwin.fragments import (FragmentFileError,
                                             load_fragment_file)

    path = _library(tmp_path, "[*:1]C#N  # cyano\nCCO  # just a molecule\n")
    with pytest.raises(FragmentFileError) as caught:
        load_fragment_file(path)
    assert ":2:" in str(caught.value), str(caught.value)
    assert "attachment point" in str(caught.value)


def test_a_truncated_library_is_refused_against_its_own_header(tmp_path):
    from delfin.chemdarwin.fragments import (FragmentFileError,
                                             load_fragment_file)

    path = _library(tmp_path, "# fragments: 3\n[*:1]C#N  # cyano\n")
    with pytest.raises(FragmentFileError) as caught:
        load_fragment_file(path)
    assert "declares 3" in str(caught.value), str(caught.value)


def test_a_source_that_was_given_no_library_is_refused_by_name():
    from delfin.chemdarwin.space import build_space, get_source, get_strategy

    source = get_source("fragment")
    assert source.needs_data and "library" in source.needs_data
    with pytest.raises(ValueError) as caught:
        build_space([SEED], [source], get_strategy("exhaustive"))
    assert "fragment" in str(caught.value)


def test_the_acceptor_library_reaches_the_published_chromophore(tmp_path):
    """One step from the seed: the nitro group out, tricyanofuran in."""
    from delfin.chemdarwin.space import FragmentSource

    path = _library(tmp_path,
                    "[*:1]C1=C(C#N)C(C)(C)OC1=C(C#N)C#N  # TCF\n")
    space = _space([SEED], [FragmentSource(path)])
    assert TCF_PRODUCT in space.entries, sorted(space.entries)[:5]
    origin = space.entries[TCF_PRODUCT]["origin"]
    assert origin.source == f"fragment:{path}"
    assert ">>" in origin.rule and "TCF" in origin.rule, origin.rule
    assert origin.parents == (SEED,)


def test_putting_the_bridge_back_returns_the_seed_unchanged(tmp_path):
    """The control case: cut and graft are inverse, stereochemistry too.

    The (E)-vinylene bridge is what the seed already has. Grafting it into
    the cut that removed it must reproduce the seed exactly -- including
    its configuration, which is why the product is not merely "a molecule
    with the same atoms".
    """
    from delfin.chemdarwin.fragments import cuts_of, graft, load_fragment_file

    path = _library(tmp_path, "[*:1]/C=C/[*:2]  # (E)-vinylene\n")
    fragment = load_fragment_file(path)[0]
    products = {graft(cut, fragment)[0] for cut in cuts_of(SEED)
                if cut.arity == 2}
    assert SEED in products, sorted(p for p in products if p)[:5]


def test_the_bridge_goes_back_the_same_way_on_every_call(tmp_path):
    """The control case must hold on EVERY call, not on some.

    ``Chem.molzip`` carries the piece's bond directions into the product
    but does not always derive the configuration from them: with RDKit
    2026.03 the (E)-vinylene bridge, whose two reference atoms are both
    attachment points, came back configured in 58 of 200 identical calls
    and flat in the other 142 (RDKit 2025.03 kept it in all 200). A graft
    that answers two different molecules to the same question puts both
    into the space and scores whichever it happened to produce, so the
    repetition is the assertion here.
    """
    from delfin.chemdarwin.fragments import cuts_of, graft, load_fragment_file

    path = _library(tmp_path, "[*:1]/C=C/[*:2]  # (E)-vinylene\n")
    fragment = load_fragment_file(path)[0]
    cuts = [cut for cut in cuts_of(SEED) if cut.arity == 2]
    answers = {graft(cut, fragment)[0] for _ in range(25) for cut in cuts}
    assert SEED in answers, sorted(a for a in answers if a)
    assert "CN(C)c1ccc(C=Cc2ccc([N+](=O)[O-])cc2)cc1" not in answers, (
        "the same graft also answered the molecule without a configuration")


def test_a_cis_bridge_comes_back_cis(tmp_path):
    """Reading the configuration back reads the one the library declared.

    The (Z)-vinylene bridge grafted into the cut that took the (E) one out
    gives the (Z)-stilbene on every call, never the (E) seed: a product
    that merely carried "a configuration" would make the library's cis
    bridge into the trans molecule nobody asked for.
    """
    from rdkit import Chem

    from delfin.chemdarwin.fragments import cuts_of, graft, load_fragment_file

    path = _library(tmp_path, "[*:1]/C=C\\[*:2]  # (Z)-vinylene\n")
    fragment = load_fragment_file(path)[0]
    cuts = [cut for cut in cuts_of(SEED) if cut.arity == 2]
    cis_seed = Chem.MolToSmiles(Chem.MolFromSmiles(
        "CN(C)c1ccc(/C=C\\c2ccc([N+](=O)[O-])cc2)cc1"))
    answers = {graft(cut, fragment)[0] for _ in range(25) for cut in cuts}
    assert cis_seed in answers, sorted(a for a in answers if a)
    assert SEED not in answers, "the cis bridge came back trans"


def test_a_product_keeps_the_configuration_the_cut_did_not_touch(tmp_path):
    from delfin.chemdarwin.space import FragmentSource

    path = _library(tmp_path, "[*:1]C(C#N)=C(C#N)C#N  # tricyanovinyl\n")
    space = _space([SEED], [FragmentSource(path)])
    products = [s for s in space.entries if s != SEED]
    assert products, "the acceptor is replaceable on this seed"
    with_bridge = [s for s in products if "C=C" in s]
    assert with_bridge, products[:3]
    assert all("/C=C/" in s or "\\C=C\\" in s for s in with_bridge), (
        "the stilbene double bond keeps its configuration: "
        f"{[s for s in with_bridge if '/C=C/' not in s][:3]}")


def test_a_replacement_takes_out_less_than_it_leaves(tmp_path):
    """The matched-pair size constraint, measured both ways.

    Without it the cutter offers a cut that keeps the dimethylamino group
    and removes the whole chromophore; with the shipped default it does
    not. Both numbers are asserted so a change to the default is visible
    here rather than in a space nobody reads.
    """
    from delfin.chemdarwin.fragments import cuts_of

    loose = cuts_of(SEED, max_removed_fraction=1.0)
    tight = cuts_of(SEED)
    assert len(tight) < len(loose), (len(tight), len(loose))
    kept_alone = [cut for cut in loose
                  if cut.keep in ("CN(C)[*:1]", "CN(C)[*:2]")]
    assert kept_alone, "the loose cutter does offer the decapitating cut"
    assert not [cut for cut in tight
                if cut.keep in ("CN(C)[*:1]", "CN(C)[*:2]")], (
        "the default cutter does not offer it")


def test_the_record_names_the_library_its_digest_and_the_filter(tmp_path):
    from delfin.chemdarwin.space import FragmentSource

    text = "[*:1]C#N  # cyano\n"
    path = _library(tmp_path, text)
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    space = _space([SEED], [FragmentSource(path)])
    record = space.as_dict() if hasattr(space, "as_dict") else None
    provenance = FragmentSource(path).record_provenance
    assert provenance["file"] == str(path)
    assert provenance["sha256"] == digest, provenance
    assert provenance["max_removed_fraction"] > 0
    assert provenance["min_kept_heavy_atoms"] >= 1
    if record is not None:
        entry = [s for s in record.get("sources", [])
                 if s.get("file") == str(path)]
        assert entry and entry[0]["sha256"] == digest, record.get("sources")
