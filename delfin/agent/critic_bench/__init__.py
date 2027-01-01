"""Evaluation bench for the result critic (docs/CRITIC_BENCH.md).

The result critic is the chemistry specialist that judges whether a
finished calculation and the report written about it are sound. This
package is its bench, built before the specialist so the specialist is
measured from its first version on:

* :mod:`.bases` -- the committed source outputs and their normalisation;
* :mod:`.cases` -- the case generator (ground truth by construction), the
  case files a critic reads and the labels it never sees;
* :mod:`.scoring` -- recall per defect class, false alarms on clean
  controls, the specialist's done criterion;
* :mod:`.reference` -- the floor: two trivial critics and a deterministic
  critic built from DELFIN's own output readers.

Run ``python -m delfin.agent.critic_bench --help``.
"""

from delfin.agent.critic_bench.cases import (
    DEFECT_CLASSES, SOUND, CriticCase, build_cases, load_cases, load_labels,
    write_cases,
)
from delfin.agent.critic_bench.scoring import (
    Score, meets_done_criterion, score, score_predictions,
)

#: Seed of the public dev set (the holdout's seed is kept with the holdout).
PUBLIC_SEED = 20261222
#: Size of each split: (cases per defect class, clean controls).
DEV_SIZE = (14, 52)
HOLDOUT_SIZE = (9, 33)

__all__ = [
    "DEFECT_CLASSES", "SOUND", "CriticCase", "Score", "PUBLIC_SEED",
    "DEV_SIZE", "HOLDOUT_SIZE", "build_cases", "load_cases", "load_labels",
    "write_cases", "score", "score_predictions", "meets_done_criterion",
]
