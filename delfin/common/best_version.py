"""The best shipped MANTA and WEDDELL, as the constructor funnel asks for them.

The resolvers themselves live where they are defined (PR #1291):

* ``delfin.cli_manta.best_construction(smiles=None) -> dict`` -- the build
  settings of the best MANTA DELFIN ships;
* ``delfin.common.weddell_judge.best_config() -> str`` -- the best judge
  configuration.

This module only asks them, and answers with the same values they give today
when they are not there yet (an older DELFIN), so ``smiles_converter=BEST``,
``AUTO``'s MANTA2 member and the WEDDELL selection already follow them.  When
#1291 is on main the fallbacks below are never reached; they hold the values
#1291 ships, so nothing changes at that moment.

Imported only on the new path (``smiles_converter=AUTO|BEST`` or the WEDDELL
selection); a CONTROL file without those keys never loads it.
"""

from __future__ import annotations

from typing import Any, Dict, Optional

__all__ = ["best_construction", "best_weddell_config", "resolved_versions"]

#: What #1291's ``best_construction`` returns today (MANTA2: the champion
#: construction with the MANTA2 rebuild, quality ``extreme``, the complete
#: manifold, every label variant, UFF on, deterministic).
_FALLBACK_CONSTRUCTION: Dict[str, Any] = dict(
    construction="champion", manta2_rebuild=True, quality_mode="extreme",
    seeds_override=None, num_confs=None, max_isomers=100000,
    collapse=False, deterministic=True, apply_uff=True)

#: What #1291's ``best_config`` returns today.
_FALLBACK_WEDDELL = "paper_2026"


def best_construction(smiles: Optional[str] = None) -> Dict[str, Any]:
    """The build settings of the best shipped MANTA, and where they came from.

    The dict is ``best_construction``'s, plus ``resolver``: ``cli_manta`` when
    the resolver answered, ``fallback`` when this DELFIN has none yet.
    """
    try:
        from delfin.cli_manta import best_construction as _resolver
    except Exception:                               # noqa: BLE001 - older DELFIN
        _resolver = None
    if _resolver is not None:
        try:
            answer = dict(_resolver(smiles))
            answer["resolver"] = "cli_manta.best_construction"
            return answer
        except Exception:                           # noqa: BLE001
            pass
    answer = dict(_FALLBACK_CONSTRUCTION)
    answer["resolver"] = "fallback (no cli_manta.best_construction in this DELFIN)"
    return answer


def best_weddell_config() -> str:
    """The best judge configuration, by ``weddell_judge.best_config`` when it exists."""
    try:
        from delfin.common import weddell_judge
        resolver = getattr(weddell_judge, "best_config", None)
        if resolver is not None:
            return str(resolver())
    except Exception:                               # noqa: BLE001
        pass
    return _FALLBACK_WEDDELL


def resolved_versions(smiles: Optional[str] = None) -> Dict[str, Any]:
    """What the run resolved, for the record in SELECT/selection_report.json."""
    from delfin.common.auto_builder import RULE_TABLE_VERSION
    return {
        "manta": best_construction(smiles),
        "weddell_config": best_weddell_config(),
        "auto_rule_table": RULE_TABLE_VERSION,
    }
