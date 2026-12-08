"""WELCHE SPEC-FRAME-REGEL WAEHLT IN BEIDEN ARMEN DIESELBE STRUKTUR?

Die heutige Regel (find_isomer_coverage.py:1266) nimmt das ERSTE Frame mit voller
CN.  Werden Frames VORANGESTELLT, wandert sie auf ein Frame, das die Grundlinie
nicht hatte -- und mit ihr das ganze Fingerabdruck-Alphabet (atoms0 ->
donor_label, donor_to_ligand, ligand_specs).  Gemessen an monocap19: der
Basisblock beginnt im Kandidaten bei Index 30, 68, 55, 17, 20.

Drei Regeln, je Arm auf STRUKTURgleichheit geprueft:
    A  ERSTES Frame mit voller CN                             (heute)
    B  kleinster Inhaltsschluessel unter denen mit voller CN  (reihenfolgefrei)
    C  gibt es ueberhaupt gemeinsame Frames                   (OBERGRENZE)

⚠️ Eine brauchbare Regel darf den anderen Arm NICHT kennen -- C ist die Messlatte,
   kein Vorschlag.
ℹ️ Gelesen wird mit `parse_multiframe_xyz`, dem KANONISCHEN Leser des Auges;
   CN aus `_find_metal`/`_find_donors`, Schluessel aus `_frame_content_key`
   derselben Datei.  Ein zweiter Zerleger waere eine zweite Wahrheit -- der
   `check_exists_first`-Hook hat mich dreimal darauf gestossen, jedes Mal zu Recht.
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
from pathlib import Path

sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
from find_isomer_coverage import (parse_multiframe_xyz, _find_metal,   # noqa: E402
                                  _find_donors, _frame_content_key)

R = _paper_path("MANTA2/results", workspace=True)


def _frames_mit_cn(pfad):
    """(struktur, inhaltsschluessel, n_donors) je Frame eines Archiv-XYZ."""
    aus = []
    for _kopf, atome in parse_multiframe_xyz(Path(pfad)):
        mi = _find_metal(atome)
        nd = len(_find_donors(atome, mi, cn_cap=None)) if mi is not None else -1
        st = tuple((a[0], round(a[1], 3), round(a[2], 3), round(a[3], 3))
                   for a in atome)
        aus.append((st, _frame_content_key(atome), nd))
    return aus


def _modale_cn(X):
    c = {}
    for _s, _k, nd in X:
        if nd >= 0:
            c[nd] = c.get(nd, 0) + 1
    return max(c, key=c.get) if c else None


LABEL = sys.argv[1]
print("%-9s %-14s %-14s %-9s  %s"
      % ("rc", "A ERSTES", "B KL.SCHLUESSEL", "C moegl.", "Frames off->on / gemeinsam"))
zA = zB = zC = 0
for rc in sys.argv[2:]:
    try:
        O = _frames_mit_cn("%s/archive_%s_off/%s.xyz" % (R, LABEL, rc))
        N = _frames_mit_cn("%s/archive_%s_on/%s.xyz" % (R, LABEL, rc))
    except Exception as e:
        print("%-9s nicht lesbar: %s" % (rc, e))
        continue
    cno, cnn = _modale_cn(O), _modale_cn(N)
    ko = [x for x in O if x[2] == cno]
    kn = [x for x in N if x[2] == cnn]
    a_ok = (ko[0][0] == kn[0][0]) if ko and kn else None
    bo = min(ko, key=lambda x: (x[1] is None, x[1])) if ko else None
    bn = min(kn, key=lambda x: (x[1] is None, x[1])) if kn else None
    b_ok = (bo[0] == bn[0]) if bo and bn else None
    gem = {x[0] for x in O} & {x[0] for x in N}
    zA += 1 if a_ok else 0
    zB += 1 if b_ok else 0
    zC += 1 if gem else 0

    def m(x):
        return "GLEICH" if x is True else ("verschieden" if x is False else "n/a")
    print("%-9s %-14s %-14s %-9s  %d->%d / %d   CN %s/%s"
          % (rc, m(a_ok), m(b_ok), "ja" if gem else "NEIN",
             len(O), len(N), len(gem), cno, cnn))
n = len(sys.argv) - 2
print("\nA (heute)                waehlt dieselbe Struktur in %d von %d" % (zA, n))
print("B (kleinster Schluessel) waehlt dieselbe Struktur in %d von %d" % (zB, n))
print("C (ueberhaupt moeglich)                             in %d von %d" % (zC, n))
