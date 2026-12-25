"""Documentation measurement harness (work package D0 of the docs plan).

Deterministic checks (links, unevidenced claims, duplicates, coverage) run
from this tree. Model-read metrics take their question bank by path; the
held-out part of every bank is kept outside the repository by the measuring
session, so a builder of the text under test never sees it.

Run ``python -m scripts.docs_measure --help`` from the repository root.
"""
