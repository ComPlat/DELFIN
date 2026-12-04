"""ChemDarwin foundation: the seams another team's swarm extends.

This package deliberately contains SEAMS, not a search engine.  The brief is
that a colleague's own swarm drives ChemDarwin forward, and what it needs from
DELFIN is a small number of stable interfaces with documented contracts:

* :mod:`delfin.agent.chemdarwin.oracle` -- measure one candidate (xTB), with
  three defined outcomes and no exceptions escaping.
* :mod:`delfin.agent.chemdarwin.benchmark` -- compare search strategies at
  equal budget, with the metrics recorded the way PMO reports them
  (best-of-run and top-10 mean).

Both run against an injected runner/strategy in tests, so neither depends on
what a given machine has installed.

The contribution rules for another team are in ``docs/design/chemdarwin.md``.
"""
