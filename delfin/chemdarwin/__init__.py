"""ChemDarwin's foundation: seams for a molecule GA, one working path.

What is here:

``types``      Candidate, Operator, Oracle, Selector and their contracts.
``registry``   One registry each; a new operator/oracle/selector is one
               decorated class.
``molecule``   Canonical SMILES and validity -- a molecule's identity.
``operators``  Two RDKit reaction-SMARTS operators (one mutation, one
               crossover).
``oracles``    Two cheap RDKit oracles, and ``BudgetedOracle``, which
               enforces the budget, the cache and the failure discipline for
               every oracle alike.
``selectors``  Tournament selection.
``run``        A seeded, deterministic GA that writes a run record.
``campaign``   The campaign manifest: validated without defaults, hashed
               and frozen before the first measurement, so a campaign
               cannot be re-explained after the fact (``--manifest`` on
               ``delfin chemdarwin run``; documented in
               ``docs/design/chemdarwin.md``).
``qdscore``    The grader: QD-score, coverage and the area under the
               QD-score-versus-budget curve, over a reporting archive
               (archive.jsonl + archive_manifest.json) that any arm
               produces and this module never special-cases.
``cli``        ``delfin chemdarwin run`` and ``delfin chemdarwin score``
               (the ``delfin`` console script).

The design and every extension point are documented in
``docs/design/chemdarwin.md``; the conformance suite a contributed operator
or oracle must pass is ``tests/test_chemdarwin_conformance.py``. The two
``delfin-agent chemdarwin`` verbs -- ``oracle`` (one measured candidate) and
``bench`` (search strategies at equal budget) -- live in
``delfin/agent/chemdarwin/`` and are described in the same doc.

Nothing here imports the dashboard: ChemDarwin's drawing pieces live in
``delfin/dashboard`` and are a separate workstream. This package never
imports them and they do not import it.
"""

from __future__ import annotations

from .types import (
    BudgetExhausted,
    Candidate,
    Oracle,
    OracleFailure,
    Operator,
    OperatorOutcome,
    Selector,
)

__all__ = [
    "BudgetExhausted",
    "Candidate",
    "Oracle",
    "OracleFailure",
    "Operator",
    "OperatorOutcome",
    "Selector",
]
