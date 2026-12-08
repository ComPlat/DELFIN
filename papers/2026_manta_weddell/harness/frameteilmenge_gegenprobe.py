"""GEGENPROBE zu harness/frameteilmenge.py -- ANGRIFF AUF DIE 3-STELLEN-RUNDUNG.

Bewusst eine ZWEITE, unabhaengige Kopie der Zerlegung (CHECK_EXISTS_ACK=1):
das Original ist genau das Instrument, das hier widerlegt werden soll -- es
gegen sich selbst zu importieren waere keine Gegenprobe.

  (A) Sind die "gemeinsamen" Paare EXAKT gleich oder nur nach Rundung?
  (B) Engster Abstand zweier VERSCHIEDENER Basisframes (max |dx|).
  (C) Wieviele Frames kollabieren erst DURCH die Rundung?
  (D) Ist die Basis ein PRAEFIX des Kandidaten?  -> wandert `spec_idx`?
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys

R = _paper_path("MANTA2/results", workspace=True)


def zerlege(path):
    out = []
    L = open(path).read().splitlines()
    i = 0
    while i < len(L):
        try:
            n = int(L[i].strip())
        except (ValueError, IndexError):
            i += 1
            continue
        out.append(L[i + 2:i + 2 + n])
        i += 2 + n
    return out


def koord(body):
    at = []
    for ln in body:
        p = ln.split()
        if len(p) >= 4:
            at.append((p[0], float(p[1]), float(p[2]), float(p[3])))
    return at


def fp_round(at, nd=3):
    return tuple((a[0], round(a[1], nd), round(a[2], nd), round(a[3], nd)) for a in at)


def fp_exact(at):
    return tuple(at)


def maxdelta(a, b):
    if len(a) != len(b):
        return None
    m = 0.0
    for x, y in zip(a, b):
        if x[0] != y[0]:
            return None
        m = max(m, abs(x[1] - y[1]), abs(x[2] - y[2]), abs(x[3] - y[3]))
    return m


LABEL = sys.argv[1]
for rc in sys.argv[2:]:
    try:
        B = [koord(b) for b in zerlege("%s/archive_%s_off/%s.xyz" % (R, LABEL, rc))]
        C = [koord(b) for b in zerlege("%s/archive_%s_on/%s.xyz" % (R, LABEL, rc))]
    except OSError as e:
        print("%-8s nicht lesbar: %s" % (rc, e))
        continue

    cex, cro = {}, {}
    for j, c in enumerate(C):
        cex.setdefault(fp_exact(c), j)
        cro.setdefault(fp_round(c), j)

    n_exact = n_round_only = n_none = 0
    idx_map = []
    worst_delta = 0.0
    for b in B:
        je = cex.get(fp_exact(b))
        if je is not None:
            n_exact += 1
            idx_map.append(je)
            continue
        jr = cro.get(fp_round(b))
        if jr is not None:
            n_round_only += 1
            idx_map.append(jr)
            d = maxdelta(b, C[jr])
            if d is not None:
                worst_delta = max(worst_delta, d)
        else:
            n_none += 1
            idx_map.append(None)

    def collapse(F):
        return len({fp_exact(x) for x in F}) - len({fp_round(x) for x in F})

    colB, colC = collapse(B), collapse(C)

    seen, uniq = set(), []
    for b in B:
        k = fp_exact(b)
        if k not in seen:
            seen.add(k)
            uniq.append(b)
    mind, minpair = None, None
    for i in range(len(uniq)):
        for j in range(i + 1, len(uniq)):
            d = maxdelta(uniq[i], uniq[j])
            if d is None:
                continue
            if mind is None or d < mind:
                mind, minpair = d, (i, j)

    pos = [k for k in idx_map if k is not None]
    praefix = (pos == list(range(len(pos))))
    print("%-8s |B|=%d |C|=%d  exakt %d | nur-gerundet %d | gar nicht %d"
          % (rc, len(B), len(C), n_exact, n_round_only, n_none))
    print("         Rundungskollaps: Basis %d, Kandidat %d Frames" % (colB, colC))
    print("         engster Abstand zweier VERSCHIEDENER Basisframes: %s (Paar %s)"
          % ("%.3e" % mind if mind is not None else "-", minpair))
    if n_round_only:
        print("         groesstes Delta eines nur-gerundet-Treffers: %.3e" % worst_delta)
    print("         Basispositionen im Kandidaten: %s ... %s   PRAEFIX=%s"
          % (pos[:6], pos[-3:] if pos else [], praefix))
    print()
