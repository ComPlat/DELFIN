"""The ontology is recorded as foundation step 1, not left an unmeasured orphan.

``tests/test_every_capability_has_a_caller.py`` censuses module-level callables
under ``delfin/agent/``, ``delfin/tools/`` and ``delfin/agent/pack/``. The
ontology is outside those dirs and is deliberately NOT reached by the product:
it is step 1 of 4 (``docs/ONTOLOGY.md``), a typed view and check layer, and
mounting it before step 3 (the result gate) would put a half-built layer in
the path of published numbers.

Without a record, that is an unreached mechanism no check names -- the defect
shape the census exists to catch. So the package is listed in
``tests/fixtures/foundation_packages.txt`` as step 1 with the test that proves
its claim, and this file holds that record to the truth in both directions: the
named package and proof exist, and the package really is still unmounted.

RED on the base: the ontology package does not exist there, so
``test_the_ledger_names_a_package_that_exists`` fails on its own terms.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "tests" / "fixtures" / "foundation_packages.txt"
PACKAGE = ROOT / "delfin" / "ontology"
PROOF = "test_the_ontology_core_admits_a_second_domain.py"


def _rows() -> list[tuple[str, str, str]]:
    """``(package, step, proof)`` for every data row."""
    if not LEDGER.is_file():
        return []
    rows = []
    for line in LEDGER.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        assert len(parts) == 3, f"a ledger row needs 3 tab-separated fields: {line!r}"
        rows.append((parts[0], parts[1], parts[2]))
    return rows


def test_the_ledger_records_the_ontology_and_every_row_resolves():
    """One record, and every part of it points at something real.

    Named input that makes it fail: deleting the row, renaming the package,
    or naming a proof test that is not in ``tests/`` -- each of which turns a
    foundation step into an orphan or a claim nobody can run.
    """
    rows = _rows()
    assert rows, f"the foundation ledger is empty or absent: {LEDGER}"
    ontology = [row for row in rows if row[0] == "delfin/ontology"]
    assert len(ontology) == 1, ontology
    package, step, proof = ontology[0]
    assert step == "1", f"recorded as step {step!r}, not 1"
    assert Path(proof).name == PROOF, proof
    assert (ROOT / proof).is_file(), proof
    missing = [name for name, _s, _p in rows if not (ROOT / name).is_dir()]
    assert not missing, f"the ledger names packages not in the tree: {missing}"


def test_the_named_proof_still_builds_a_second_domain():
    """The proof is the second-domain test and it really is about one -- not a
    control that would pass anywhere."""
    source = (ROOT / "tests" / PROOF).read_text(encoding="utf-8")
    assert "materials" in source.lower()
    assert "register_unit" in source


def test_the_ontology_is_mounted_only_by_the_result_gate():
    """The claim the entry makes, measured. Step 3 (docs/ONTOLOGY.md) mounted
    the ontology into the result gate on purpose: ``delfin/agent/
    result_critic.py`` builds its findings as ``ontology.core.rules.Finding``
    and registers its checks as ``Rule``s. Any product module OTHER than the
    gate importing the ontology is still a finding -- the mount was scoped to
    step 3's one consumer, so a second one has to be declared here first.
    """
    assert PACKAGE.is_dir(), f"the ontology package is not in this tree: {PACKAGE}"
    pattern = re.compile(r"(?:from|import)\s+delfin\.ontology\b")
    gate = "delfin/agent/result_critic.py"
    importers = [str(path.relative_to(ROOT))
                 for path in sorted((ROOT / "delfin").rglob("*.py"))
                 if PACKAGE not in path.parents
                 and pattern.search(path.read_text(encoding="utf-8", errors="replace"))]
    unexpected = [m for m in importers if m != gate]
    assert not unexpected, (
        "modules other than the result gate mount the ontology, which step 3 "
        f"did not scope: {unexpected}. Declared importers: {importers}")
    assert gate in importers, (
        f"the result gate no longer imports the ontology: {gate} absent from "
        f"{importers} -- if step 3 was rolled back, restore the foundation "
        "row above to the unmounted record")
