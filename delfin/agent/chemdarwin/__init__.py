"""ChemDarwin foundation: the seams another team's swarm extends.

This package deliberately contains SEAMS, not a search engine.  The brief is
that a colleague's own swarm drives ChemDarwin forward, and what it needs from
DELFIN is a small number of stable interfaces with documented contracts:

* :mod:`delfin.agent.chemdarwin.oracle` -- measure one candidate (xTB), with
  three defined outcomes and no exceptions escaping.
* :mod:`delfin.agent.chemdarwin.benchmark` -- compare search strategies at
  equal budget, with the metrics recorded the way PMO reports them
  (best-of-run and top-10 mean).

The search half is a separate package, :mod:`delfin.chemdarwin`: Candidate,
Operator, Oracle, Selector, the registries and the run record behind
``delfin chemdarwin run``. The bridge between the two is
``delfin.chemdarwin.oracles.XtbGapOracle`` -- it embeds a candidate, calls
:class:`~delfin.agent.chemdarwin.oracle.XtbOracle` here, and registers like
any other oracle.

Both run against an injected runner/strategy in tests, so neither depends on
what a given machine has installed.

The contribution rules for another team are in ``docs/design/chemdarwin.md``.
"""
