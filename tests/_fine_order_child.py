"""Child of the fine-order tests: WEDDELL readings in a fresh process (the switches are read at import).

    python tests/_fine_order_child.py XYZ [XYZ ...]

Prints one JSON line: per frame the compact judge record, n_hard, the hard findings (type, atoms),
how often the likelihood member's rx_coords ran for that frame, and an error type when the verdict
raised; plus the registry names and whether the fine-order module was imported at all.
"""
import json
import sys

import numpy as np

from delfin.common.weddell_judge import compact_record
from delfin.weddell.detectors import cod_coord_likelihood as L
from delfin.weddell.detectors import full_verdict as FV

_CALLS = [0]
_RX = L.rx_coords


def _fo_counting_rx_coords(*args, **kwargs):
    _CALLS[0] += 1
    return _RX(*args, **kwargs)


def _fo_read(path):
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    syms, pts = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        pts.append([float(x) for x in t[1:4]])
    return syms, np.array(pts, float)


def _fo_child_main():
    L.rx_coords = _fo_counting_rx_coords
    out = []
    for path in sys.argv[1:]:
        syms, pts = _fo_read(path)
        _CALLS[0] = 0
        try:
            v = FV.run_full(syms, pts, None)
        except Exception as exc:                            # noqa: BLE001 - reported to the test
            out.append({"error_type": type(exc).__name__, "rx_calls": _CALLS[0]})
            continue
        out.append({"record": compact_record(v, "full", syms), "n_hard": v["n_hard"],
                    "hard": sorted([f["type"], list(f["atoms"])] for f in v["findings"] if f.get("hard")),
                    "rx_calls": _CALLS[0], "has_field": "cod_fine" in v})
    print(json.dumps({"frames": out, "registry": [row[0] for row in FV._REGISTRY],
                      "fine_imported": "delfin.weddell.detectors.cod_fine" in sys.modules},
                     sort_keys=True))


if __name__ == "__main__":
    _fo_child_main()
