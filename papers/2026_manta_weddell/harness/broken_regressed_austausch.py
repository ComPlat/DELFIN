#!/usr/bin/env python
"""IST `broken_regressed` auf aromrad6k eine VERSCHLECHTERUNG oder ein AUSTAUSCH?

ANLASS (27.08.2026).  `aromrad6k` ist der beste noch lebende Landekandidat nach
`unioniso10k`: n=1568, valid 1268 -> 1310, **cap_LOST=2 gegen cap_GAINED=44**,
mean_delta -3,353.  Er blockiert an einer nennbaren Schadensklasse:
`broken_regressed` auf **72 Systemen** und `ligand bond torn` auf 43.

DIE REGEL, WOERTLICH (loop.py:2185):

    (C.broken - B.broken) > max(0, C.frames - B.frames)

Sie ist additiv-bewusst: neue kaputte Frames sind erlaubt, solange nicht MEHR
kaputte dazukommen als Frames insgesamt.  Damit faengt sie den Fall
"bestehendes Frame degradiert".

🔑 SIE HAT ABER EINE LUECKE, UND DIE IST DER GRUND FUER DIESE MESSUNG.  Tauscht
   der Kandidat Frames AUS -- zehn weg, zehn neu, netto null -- dann ist
   `C.frames - B.frames = 0`, und JEDES neue kaputte Frame zaehlt als
   Verschlechterung, obwohl kein bestehendes Frame angefasst wurde.  Bei einem
   Schalter wie AROM_CRITERION_RADII, der die Aromatizitaetswahrnehmung und
   damit die SETZUNG aendert, ist Austausch der Normalfall, nicht die Ausnahme.

WIE MAN DIE FAELLE TRENNT -- an genau zwei Zahlen je System:
    Frames gefallen UND kaputt gestiegen   -> ECHTE Verschlechterung
    Frames gleich   UND kaputt gestiegen   -> AUSTAUSCH (Verdacht)
    Frames gestiegen, kaputt staerker      -> Mischform, einzeln ansehen

⚠️ DIESE MESSUNG ENTSCHEIDET NICHTS.  Sie sagt, WELCHE Frage als naechstes zu
   stellen ist.  Ob ein ausgetauschtes Frame schlechter ist als das, was es
   ersetzt, steht in dieser Zahl NICHT.  Ein Austausch, der ein GUTES Frame
   durch ein kaputtes ersetzt, IST eine Verschlechterung; einer, der ein
   kaputtes durch ein anderes kaputtes ersetzt, ist keine.

⚠️ DIE BEDINGUNG WIRD ZITIERT, NICHT NACHGEBAUT -- dieselbe Zeile wie im Tor,
   damit die Treffermenge dieselbe ist.  Ein nachgebautes Kriterium misst eine
   andere Menge und nennt sie gleich.

Gebrauch:  python harness/broken_regressed_austausch.py [BASIS] [KANDIDAT]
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

import json
import sys

RES = _paper_path("MANTA2/results", workspace=True)
AUS = RES + "/broken_regressed_austausch.txt"


def _zeilen_nach_refcode(label):
    """rows_<label>.json als {refcode: zeile}."""
    with open("%s/rows_%s.json" % (RES, label)) as fh:
        return {r.get("refcode"): r for r in json.load(fh)}


def main() -> int:
    b_lab = sys.argv[1] if len(sys.argv) > 1 else "aromrad6k_off"
    c_lab = sys.argv[2] if len(sys.argv) > 2 else "aromrad6k_on"
    B = _zeilen_nach_refcode(b_lab)
    C = _zeilen_nach_refcode(c_lab)
    both = sorted(set(B) & set(C))

    def _nbk(r):
        return r.get("n_broken_frames") or 0

    def _nfr(r):
        return r.get("n_frames") or 0

    treffer = [rc for rc in both
               if B[rc].get("topo_correct_frame")
               and (_nbk(C[rc]) - _nbk(B[rc])) > max(0, _nfr(C[rc]) - _nfr(B[rc]))]

    echt, austausch, misch = [], [], []
    for rc in treffer:
        df = _nfr(C[rc]) - _nfr(B[rc])
        db = _nbk(C[rc]) - _nbk(B[rc])
        (echt if df < 0 else austausch if df == 0 else misch).append((rc, df, db))

    L = []
    L.append("=" * 74)
    L.append("broken_regressed:  %s -> %s" % (b_lab, c_lab))
    L.append("=" * 74)
    L.append("  Schnittmenge %d Systeme, Treffer %d" % (len(both), len(treffer)))
    L.append("")

    def _blk(name, lst, erklaerung):
        L.append("  %-34s %4d   %s" % (name, len(lst), erklaerung))
        for rc, df, db in lst[:8]:
            L.append("       %-8s Frames %+d  kaputt %+d" % (rc, df, db))
        if len(lst) > 8:
            L.append("       ... und %d weitere" % (len(lst) - 8))
        L.append("")

    _blk("FRAMES GEFALLEN, kaputt gestiegen", echt, "-> ECHTE Verschlechterung")
    _blk("FRAMES GLEICH, kaputt gestiegen", austausch, "-> AUSTAUSCH-Verdacht")
    _blk("FRAMES GESTIEGEN, kaputt staerker", misch, "-> Mischform")

    L.append("=" * 74)
    L.append("URTEIL")
    L.append("=" * 74)
    if treffer:
        L.append("  echt %d (%.1f %%) · Austausch %d (%.1f %%) · Mischform %d (%.1f %%)"
                 % (len(echt), 100.0 * len(echt) / len(treffer),
                    len(austausch), 100.0 * len(austausch) / len(treffer),
                    len(misch), 100.0 * len(misch) / len(treffer)))
    L.append("")
    L.append("  🔴 UND JETZT DER EINWAND GEGEN DIESE TABELLE SELBST.")
    L.append("     `Frames +0` ist mit ZWEI Lagen vereinbar:")
    L.append("       (a) DIESELBEN Frames, einige davon jetzt kaputt")
    L.append("           -> genau die Verschlechterung, die der Term FANGEN SOLL")
    L.append("       (b) Frames 1:1 AUSGETAUSCHT, die neuen kaputt")
    L.append("           -> kein bestehendes Frame angefasst")
    L.append("     Die Zaehlung oben kann das NICHT trennen.  'Austausch-Verdacht'")
    L.append("     ist deshalb ein Verdacht und kein Befund -- wer hier aufhoert,")
    L.append("     hat sich eine bequeme Lesart gebaut.")
    L.append("")
    L.append("  ⇒ DAS TRENNENDE INSTRUMENT sind die FRAME-ETIKETTEN im Archiv.")
    L.append("     Gleiches Etikett-Multiset  -> (a), dieselben Frames, echte")
    L.append("                                   Verschlechterung, Term hat RECHT")
    L.append("     Anderes Etikett-Multiset   -> (b), Austausch")
    L.append("     Beide Archive sind fertig und liegen vor; siehe Teil B unten.")

    # ===== TEIL B: DAS TRENNENDE INSTRUMENT =================================
    # Etiketten statt Zahlen.  Ein Etikett benennt Anordnung + Konformer; bleibt
    # das Multiset gleich, sind es DIESELBEN Frames und die Erhoehung der
    # kaputten ist eine echte Verschlechterung.
    import os
    A_ARCH = "%s/archive_%s" % (RES, b_lab)
    B_ARCH = "%s/archive_%s" % (RES, c_lab)

    def _etiketten(pfad):
        aus = []
        try:
            with open(pfad) as fh:
                zeilen = fh.read().splitlines()
        except Exception:
            return None
        i = 0
        while i < len(zeilen):
            try:
                n = int(zeilen[i].strip())
            except Exception:
                break
            lab = zeilen[i + 1].strip() if i + 1 < len(zeilen) else ""
            # Refcode und Framenummer weg -- nur Anordnung + Konformer zaehlen.
            teile = lab.split()
            aus.append(" ".join(teile[2:]) if len(teile) > 2 else lab)
            i += 2 + n
        return aus

    L.append("")
    L.append("=" * 74)
    L.append("TEIL B -- ETIKETTEN-MULTISET je System (das trennende Instrument)")
    L.append("=" * 74)
    import collections as _c
    gleich = anders = fehlt = 0
    beisp = []
    for rc, _df, _db in (echt + austausch + misch):
        ea = _etiketten("%s/%s.xyz" % (A_ARCH, rc))
        eb = _etiketten("%s/%s.xyz" % (B_ARCH, rc))
        if ea is None or eb is None:
            fehlt += 1
            continue
        if _c.Counter(ea) == _c.Counter(eb):
            gleich += 1
            if len(beisp) < 5:
                beisp.append("%s (%d Etiketten, identisch)" % (rc, len(ea)))
        else:
            anders += 1
            if len(beisp) < 5:
                nur_a = len(set(ea) - set(eb))
                nur_b = len(set(eb) - set(ea))
                beisp.append("%s (nur Basis %d, nur Kandidat %d)" % (rc, nur_a, nur_b))
    ges = gleich + anders
    L.append("  geprueft %d, Archiv fehlt bei %d" % (ges, fehlt))
    if ges:
        L.append("  ETIKETTEN GLEICH  %4d  (%.1f %%) -> DIESELBEN Frames, der Term"
                 " hat RECHT" % (gleich, 100.0 * gleich / ges))
        L.append("  ETIKETTEN ANDERS  %4d  (%.1f %%) -> Austausch" % (anders, 100.0 * anders / ges))
    for b in beisp:
        L.append("     %s" % b)

    text = "\n".join(L)
    print(text)
    try:
        with open(AUS, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUS)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
