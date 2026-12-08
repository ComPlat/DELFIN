#!/usr/bin/env python3
"""ffree_reife_ueber_die_zeit.py -- wie alt ist ein Verdikt ueber den FF-freien Bauer?

Ein Verdikt vom 02.08. urteilt ueber den Bauer VOM 02.08.  Diese Datei misst auf EINEM
Pool, wie sich der FF-freie Bauer zwischen den Laeufen veraendert hat -- Reichweite
(wieviele Systeme) und Ergiebigkeit (wieviele Frames je System).  Beides kommt aus dem
ARCHIV, nicht aus einem Verdikt.

Voraussetzung: `bauer_je_frame_klassifikation.py` lief auf den Archiven.
NUR LESEN.

    /opt/delfin311/bin/python harness/ffree_reife_ueber_die_zeit.py LABEL [LABEL..]
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import os
import sys
import time

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
_R = _paper_path("MANTA2/results", workspace=True)

from bauervergleich_paarweise import _bauer, _zeilen                # noqa: E402


def main() -> int:
    zeilen = []
    for lab in sys.argv[1:]:
        b = _bauer(lab)
        z = _zeilen(lab)
        ff = {rc: v for rc, v in b.items() if v["ff_lab"] == v["n"]}
        mix = {rc: v for rc, v in b.items() if 0 < v["ff_lab"] < v["n"]}
        lg = {rc: v for rc, v in b.items() if v["ff_lab"] == 0}
        ff_frames = sum(v["ff_lab"] for v in b.values())
        lg_frames = sum(v["n"] - v["ff_lab"] for v in b.values())
        ap = os.path.join(_R, f"axis_{lab}.json")
        dat = time.strftime("%Y-%m-%d", time.localtime(os.path.getmtime(ap))) \
            if os.path.exists(ap) else "?"
        n_ffsys = len(ff) + len(mix)
        # Frames je FF-System und, wo Zeilen da sind, die harte Quote
        zff = [z[rc] for rc in list(ff) + list(mix) if rc in z]
        nb = sum(r.get("n_broken_frames") or 0 for r in zff)
        nh = sum(r.get("n_hard_frames") or 0 for r in zff)
        nf = sum(r.get("n_frames") or 0 for r in zff)
        zeilen.append((dat, lab, len(b), n_ffsys, len(lg), ff_frames, lg_frames,
                       ff_frames / max(1, n_ffsys), len(zff), nb, nh, nf))
    zeilen.sort()
    print(f"{'Datum':<12}{'Lauf':<24}{'Sys':>6}{'FF-Sys':>8}{'LG-Sys':>8}"
          f"{'FF-Frames':>11}{'F/FF-Sys':>10}"
          f"{'Augen-Zeilen(FF)':>18}{'broken/Frame':>14}{'hart/Frame':>12}")
    for (dat, lab, n, nff, nlg, ffr, lgr, fps, nz, nb, nh, nf) in zeilen:
        qb = f"{100.0*nb/nf:.2f} %" if nf else "-"
        qh = f"{100.0*nh/nf:.2f} %" if nf else "-"
        print(f"{dat:<12}{lab:<24}{n:>6}{nff:>8}{nlg:>8}{ffr:>11}{fps:>10.2f}"
              f"{nz:>18}{qb:>14}{qh:>12}"
              + (f"   (Nenner {nf} Frames)" if nf else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
