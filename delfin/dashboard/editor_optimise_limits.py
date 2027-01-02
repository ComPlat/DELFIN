"""Bounds of the editor's optimiser loops: a settle after a release, and the
chain of xtb runs one press of Optimise may make.

Held here rather than inside :func:`structure_editor.build`, which is at its
size ceiling; the build reads them as module names.
"""

#: Letting go with Settle on.  More cycles than a follow step, because
#: nothing is being held any more and the structure should reach somewhere
#: it would stay rather than take one step towards it -- but still a bound,
#: because this happens on every release.
_GFN_SETTLE_CYCLES = 40

#: How many xtb runs one press of Optimise may chain before it stops and
#: says so.
#:
#: A run is one xtb ``--opt`` and xtb's optimiser has a cycle limit of its
#: own: at the limit it hands back the geometry it reached and reports that
#: it did not converge.  That was taken as the end, so the switch went up
#: over a structure that was better than it had been and not at a minimum,
#: and the user pressed again -- which worked, because pressing again is a
#: new process from that geometry with a fresh cycle budget and a fresh
#: optimiser history.  Measured on a pulled-about propane under GFN-FF at
#: three cycles a run: three runs to converge, the largest shift falling
#: 0.253, 0.066, 0.002 A.  The pressing is done here now.
_OPTIMISE_ROUNDS = 12
#: A structure that has stopped improving is finished as far as this can
#: take it, whatever xtb says about convergence.  Same figure as a settle:
#: below this, another round is another process for nothing.
_OPTIMISE_STILL = 0.005

#: How many rounds before it gives up on converging.  Held values that
#: cannot all be met at once never converge -- measured on a propane with
#: two fixed distances and an angle fighting each other, not converged in
#: any round -- and a relaxation that will not end is a process per round
#: for as long as the switch is down, and a structure that visibly jitters.
_GFN_SETTLE_ROUNDS = 12
#: And a round that moved nothing has settled, whatever xtb calls it.
_GFN_SETTLE_STILL = 0.005
