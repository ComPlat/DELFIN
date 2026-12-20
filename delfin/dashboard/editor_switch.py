"""The Optimize switch of the structure editor goes up after the result lands.

The switch going up is what says a run is over. Lifted before the coordinates
and the result line were written, it showed a finished run under the progress
line for as long as those took to land, and a reader polling the switch read
the stale line (measured under CPU load: 3 runs in 30).
"""
from __future__ import annotations

from typing import Callable, Iterable, List


def land_then_lift(apply: Callable[[], None], lift: List[bool],
                   switches: Iterable) -> None:
    """Run *apply* (which writes the result and sets ``lift[0]``), then lift
    and re-enable every switch when ``lift[0]`` says the run is over. In a
    ``finally`` so a result that fails to land cannot leave a switch lit."""
    try:
        apply()
    finally:
        if lift[0]:
            for switch in switches:
                if switch.value:
                    switch.value = False
                switch.disabled = False
