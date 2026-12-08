"""IST DER BASIS-FRAMESATZ EINE TEILMENGE DES KANDIDATEN?

Das entscheidet, was `isomers_lost` bedeutet -- und `isomers_lost` sperrt 4 von 4
Laeufen, die beide Landeboeden nehmen.  Es ist DIE Wand vor der Landung.

    base ⊆ cand   -> jeder Basisframe ist noch da.  Dann kann ein Isomer nicht
                     wirklich fehlen; die ZUORDNUNG muss sich geaendert haben.
                     ⇒ Instrumentenfrage.
    base ⊄ cand   -> Frames sind verschwunden, der Bau wurde umgebaut.
                     ⇒ echter Deckungsverlust, das Tor hat recht.

ℹ️ `_lies_frames` ist die Zerlegung aus `harness/declash_postpass.py:18` (dort
   `frames(path)`), Form unveraendert uebernommen.  Nicht importiert, weil jene
   Datei beim Import `sys.argv` auswertet und damit sofort losrechnet.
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


def _lies_frames(path):
    """Wortlaut aus declash_postpass.py:18 -- (Kopfzeile, Rumpf) je Frame."""
    out = []
    L = open(path).read().splitlines()
    i = 0
    while i < len(L):
        try:
            n = int(L[i].strip())
        except (ValueError, IndexError):
            i += 1
            continue
        hdr = L[i + 1] if i + 1 < len(L) else ""
        body = L[i + 2:i + 2 + n]
        out.append((hdr, body))
        i += 2 + n
    return out


def _fingerabdruck(body):
    """Symbol + auf 3 Stellen gerundete Koordinaten.  Ohne Rundung macht
    Gleitkomma-Rauschen jeden Frame verschieden und der Vergleich ist wertlos."""
    at = []
    for ln in body:
        p = ln.split()
        if len(p) >= 4:
            at.append((p[0], round(float(p[1]), 3), round(float(p[2]), 3),
                       round(float(p[3]), 3)))
    return tuple(at)


LABEL = sys.argv[1]
for rc in sys.argv[2:]:
    try:
        b = [_fingerabdruck(x[1]) for x in
             _lies_frames("%s/archive_%s_off/%s.xyz" % (R, LABEL, rc))]
        c = [_fingerabdruck(x[1]) for x in
             _lies_frames("%s/archive_%s_on/%s.xyz" % (R, LABEL, rc))]
    except OSError as e:
        print("%-8s  nicht lesbar: %s" % (rc, e))
        continue
    sb, sc = set(b), set(c)
    fehlt = sb - sc
    print("%-8s  Basis %4d Frames (%4d verschieden)   Kandidat %4d (%4d verschieden)"
          % (rc, len(b), len(sb), len(c), len(sc)))
    print("          gemeinsam %4d   NUR Basis %4d   NUR Kandidat %4d"
          % (len(sb & sc), len(fehlt), len(sc - sb)))
    if not fehlt:
        print("          ⇒ base ⊆ cand -- KEIN Basisframe ist verschwunden.")
    else:
        print("          ⇒ %d Basisframes FEHLEN (%.1f %% der Basis)"
              % (len(fehlt), 100.0 * len(fehlt) / max(1, len(sb))))
    print()
