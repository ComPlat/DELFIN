"""The seventh review: what a review of the SIXTH round of fixes found.

Two reviewers read 93846a622 (the sixth round) and found sixteen defects
between them. These ten are the ones in the code; each test here fails on
93846a622. The other six were tests that passed for a reason other than
the one they state, sharpened in the files they live in.
"""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

import pytest

from delfin.chemdarwin.campaign import run_mismatches
from delfin.chemdarwin.evidence import (read_candidate_evidence,
                                        read_run_manifest, write_evidence)
from delfin.chemdarwin.registry import ORACLES, register_oracle
from delfin.chemdarwin.run import Run, RunConfig


def _manifest(formula: str, direction: str = "maximize",
              method: str = "rdkit-2025.03/qed") -> dict:
    return {"measurement": {"method_version": method},
            "objective": {"formula": formula, "direction": direction},
            "comparison": {"random_seeds": [5], "operators": [],
                           "initial_candidates": ["CCO"]},
            "chemical_domain": {"seed_structure": "CCO"}}


# ---------------------------------------------------------------------------
# 1. an oracle that measures a distance is not an oracle for the quantity
# ---------------------------------------------------------------------------

def test_a_distance_oracle_refuses_a_bare_quantity():
    """penalised_logp returns -|logP - 2.0|, not logP.

    Declaring its quantity words as ("logp",) let a manifest claim the run
    maximised logP -- which it did not -- and the direction check blessed
    both "maximize logp" and "minimize -logp". The oracle says that its
    objective is a distance, and a bare signed quantity is refused for it.
    """
    for formula, direction in (("logp", "maximize"), ("-logp", "minimize"),
                               ("(logp)", "maximize")):
        problems = run_mismatches(_manifest(formula, direction,
                                            "rdkit-2025.03/crippen"),
                                  rng_seed=5, oracle="penalised_logp",
                                  operators=[])
        assert any("DISTANCE" in p for p in problems), (formula, problems)
    # The honest declaration passes: it is not a bare quantity.
    assert run_mismatches(_manifest("-abs(logp - 2.0)", "maximize",
                                    "rdkit-2025.03/crippen"),
                          rng_seed=5, oracle="penalised_logp",
                          operators=[]) == []
    # An oracle that returns the quantity itself is unaffected.
    assert run_mismatches(_manifest("qed"), rng_seed=5, oracle="qed",
                          operators=[]) == []


def test_the_method_version_must_name_the_instrument():
    """With no method words declared, nothing checked the instrument.

    A qed run could declare measurement.method_version "xtb-6.7.1/gfn2"
    and an honest formula of "qed", and the check reported nothing: the
    measurement section then describes a different instrument from the one
    that ran.
    """
    problems = run_mismatches(_manifest("qed", "maximize", "xtb-6.7.1/gfn2"),
                              rng_seed=5, oracle="qed", operators=[])
    assert any("rdkit" in p for p in problems), problems
    assert run_mismatches(_manifest("qed", "maximize", "rdkit-2025.03/qed"),
                          rng_seed=5, oracle="qed", operators=[]) == []


# ---------------------------------------------------------------------------
# 2. the declaration is read defensively
# ---------------------------------------------------------------------------

def test_a_malformed_declaration_falls_back_instead_of_crashing():
    """The attribute was trusted: None crashed the check, a bare string
    was taken apart into letters, and a declared word of several tokens
    ("homo_lumo_gap") could never match the formula's tokens.
    """

    @register_oracle
    class _NoWords:
        name = "broken_words_oracle"
        quantity_words = None

    @register_oracle
    class _BareString:
        name = "bare_string_oracle"
        quantity_words = "qed"

    @register_oracle
    class _Phrase:
        name = "phrase_oracle"
        quantity_words = ("homo_lumo_gap",)
        method_words = ()

    try:
        # None: the words are read off the name instead of raising. The
        # name words that are not the quantity are then required of the
        # method version, so an honest declaration names them there.
        assert run_mismatches(_manifest("broken_words_oracle", "maximize",
                                        "broken-words-1.0"), rng_seed=5,
                              oracle="broken_words_oracle",
                              operators=[]) == []
        # A bare string: not read as three letters, so the honest formula
        # of the NAME passes.
        assert run_mismatches(_manifest("bare_string_oracle", "maximize",
                                        "bare-string-1.0"), rng_seed=5,
                              oracle="bare_string_oracle",
                              operators=[]) == []
        # A declared phrase is compared token by token.
        assert run_mismatches(_manifest("homo_lumo_gap_eV"), rng_seed=5,
                              oracle="phrase_oracle", operators=[]) == []
        assert run_mismatches(_manifest("qed"), rng_seed=5,
                              oracle="phrase_oracle", operators=[]) != []
    finally:
        for name in ("broken_words_oracle", "bare_string_oracle",
                     "phrase_oracle"):
            ORACLES.pop(name, None)


def test_a_formula_that_is_not_text_is_refused():
    """str() on a mapping made its KEYS the declared words.

    {"qed": "whatever"} named the measurement for --oracle qed, and a
    method_version of {"tool": "xtb"} named the method for --oracle
    xtb_gap. A manifest that declares them any other way than as text
    declares nothing this check can read, and is refused as such.
    """
    for formula in ({"qed": "whatever"}, ["qed"], 7, None):
        manifest = _manifest("qed")
        manifest["objective"]["formula"] = formula
        problems = run_mismatches(manifest, rng_seed=5, oracle="qed",
                                  operators=[])
        assert any("must both be" in p for p in problems), (formula, problems)
    manifest = _manifest("homo_lumo_gap_eV")
    manifest["measurement"]["method_version"] = {"tool": "xtb",
                                                 "version": "6.7.1"}
    problems = run_mismatches(manifest, rng_seed=5, oracle="xtb_gap",
                              operators=[])
    assert any("must both be" in p for p in problems), problems


def test_an_oracle_named_in_another_case_is_refused():
    """The registry lookup was case-sensitive while the guess lowercased,
    so --oracle QED silently fell back to the guess and the check
    certified a run the engine cannot start: get_oracle("QED") raises.
    The check names the registered spelling instead.
    """
    problems = run_mismatches(_manifest("qed"), rng_seed=5, oracle="QED",
                              operators=[])
    assert any("not a registered oracle name" in p for p in problems), (
        problems)
    assert any("'qed'" in p for p in problems), problems


def test_a_guessed_word_set_says_that_it_was_guessed():
    """The docstring claimed the guess "is recorded as a guess" and
    nothing did: a refusal for an oracle this package does not know read
    exactly like one for a declared word set.
    """
    problems = run_mismatches(_manifest("something_else"), rng_seed=5,
                              oracle="an_unregistered_oracle", operators=[])
    assert any("read off the oracle name" in p for p in problems), problems


# ---------------------------------------------------------------------------
# 3. the legacy directory is accepted only for the molecule it names
# ---------------------------------------------------------------------------

def _legacy_tree(contents: dict, key: str) -> Path:
    from delfin.chemdarwin.oracles import _legacy_safe_name

    root = Path(tempfile.mkdtemp(prefix="legacy-"))
    written = root / _legacy_safe_name(key)
    written.mkdir(parents=True)
    (written / "candidate.json").write_text(json.dumps(contents),
                                            encoding="utf-8")
    return root


def test_a_legacy_record_that_names_no_molecule_is_not_accepted():
    """The guard only compared when the record happened to say.

    A record with no identity block, an empty canonical_smiles, or an
    identity that is not a mapping at all came back for the molecule that
    was asked for -- or crashed with AttributeError.
    """
    pytest.importorskip("rdkit", reason="canonical SMILES are RDKit's")
    first, second = "C" * 81, "C" * 82
    for contents in ({"coordinates": {}},
                     {"identity": {"canonical_smiles": ""}},
                     {"identity": ["CCO"], "coordinates": {}},
                     {"identity": {"canonical_smiles": None}}):
        root = _legacy_tree(contents, first)
        with pytest.raises(FileNotFoundError):
            read_candidate_evidence(root, second)


def test_a_legacy_record_is_its_own_even_when_it_cannot_be_canonicalised(
        monkeypatch):
    """One side of the comparison fell back to the spelling, the other did
    not, so a key RDKit cannot parse refused its own record with a message
    naming that same molecule as the occupant.
    """
    from delfin.chemdarwin import molecule

    key = "X" * 81
    root = _legacy_tree({"identity": {"canonical_smiles": key},
                         "coordinates": {}}, key)
    monkeypatch.setattr(molecule, "canonical", lambda smiles: None)
    opened = read_candidate_evidence(root, key)
    assert opened["identity"]["canonical_smiles"] == key


# ---------------------------------------------------------------------------
# 4. the readers stay under the directory they were handed
# ---------------------------------------------------------------------------

def test_a_symlinked_evidence_tree_resolves_under_the_directory_handed_in():
    """resolve() followed the link, so the path came back under the link
    TARGET -- not under the directory the record is relative to.
    """
    pytest.importorskip("rdkit", reason="the run measures with RDKit")
    work = Path(tempfile.mkdtemp(prefix="symlink-"))
    record = Run(RunConfig(seed=1, budget=2, oracle="qed",
                           seeds=["CCO", "c1ccccc1"], mode="archive",
                           archive_bins=4)).execute()
    manifest_path = write_evidence(record, work)
    link_root = Path(tempfile.mkdtemp(prefix="linkroot-"))
    link = link_root / "evlink"
    os.symlink(manifest_path.parent, link)
    manifest = read_run_manifest(link)
    named = [cell["candidate_record"] for cell in manifest["cells"].values()]
    if manifest.get("best_off_grid"):
        named.append(manifest["best_off_grid"]["candidate_record"])
    assert named
    for path in named:
        assert str(path).startswith(str(link)), (path, str(link))
        assert Path(path).is_file(), path


# ---------------------------------------------------------------------------
# 5. a run with no best candidate names no cell
# ---------------------------------------------------------------------------

def test_a_run_without_a_best_candidate_lists_no_cell():
    """An empty best SMILES was listed as an occupied cell.

    Its directory was written under the fallback stem "molecule" and the
    manifest named it under the empty string -- a cell that is not a cell,
    in a record that promises one per occupied cell.
    """
    record = {"seed": 1, "best": {"smiles": "", "score": None},
              "generations": [], "oracle_calls": [], "seeds": [],
              "config": {"oracle": "qed", "budget": 0, "seeds": []}}
    work = Path(tempfile.mkdtemp(prefix="no-best-"))
    manifest = json.loads(write_evidence(record, work).read_text(
        encoding="utf-8"))
    assert manifest["cells"] == {}, manifest["cells"]
    assert manifest["best_off_grid"] is None


# ---------------------------------------------------------------------------
# 6. both counters are published, because both are claimed
# ---------------------------------------------------------------------------

def test_the_arms_report_publishes_the_descriptor_count():
    """The docstring said the two counters together say what real work is.

    Only physical_evaluations reached the record and the report, so the
    second number existed for the tests alone.
    """
    from delfin.agent.chemdarwin.benchmark import BenchmarkRecord

    record = BenchmarkRecord(problem="p", strategy="s", seed=1, budget=4,
                             best_of_run=0.5, top10_mean=None, n_distinct=1,
                             physical_evaluations=3,
                             descriptor_computations=7)
    assert record.as_dict()["descriptor_computations"] == 7
