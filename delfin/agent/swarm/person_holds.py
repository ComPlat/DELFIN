"""The waits on a person a later task's start respects.

Two holds stop a dependant from starting, both a person's to lift:

* a member a person STOPPED (``wave.stopped_by_a_person``): it never counts
  towards ``after``/``after_min``, and :func:`waiting_on_a_stop` names it;
* a builder held on its proof (``<tid>.proof_held``, written by
  ``builder_proof`` when the member says BLOCKED or its proof rounds are
  spent): while ANY member of a run named in ``after`` is held so, nothing
  that waits on that run starts (:func:`proof_held_in`) -- a lander bundling
  around a held arm is the jam this hold exists to show a person. The marker
  is one of ``wave.HOLD_MARKERS``, so a person's resume of the member lifts it.

Extracted from ``swarm/wave.py`` (the size ratchet: that module may not grow).
"""
from __future__ import annotations

#: The marker of a builder held on its proof (a name of ``wave.HOLD_MARKERS``).
PROOF_HELD = "proof_held"


def waiting_on_a_stop(task: dict) -> list[str]:
    """The refs in ``after`` that a person stopped, so the gate can say why
    it is holding instead of leaving the stage looking forgotten."""
    from . import wave
    out = []
    for ref in task.get("after") or []:
        run, _, tid = ref.partition("/")
        if not tid.endswith(".final") and wave.stopped_by_a_person(run, tid):
            out.append(ref)
    return out


def proof_held_in(refs) -> list[str]:
    """``run/tid`` of every member held on its proof, in the runs ``refs`` name."""
    from . import wave
    out: list[str] = []
    for run in sorted({str(r).partition("/")[0] for r in refs or []}):
        try:
            d = wave.run_dir(run)
        except wave.WaveError:
            continue
        out += [f"{run}/{p.name[:-len(PROOF_HELD) - 1]}"
                for p in sorted(d.glob(f"*.{PROOF_HELD}"))]
    return out
