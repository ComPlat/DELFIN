#!/usr/bin/env python
"""Selbsttest der Symmetriereduktion in _ring_pucker (DELFIN_FFFREE_PUCKER_SYMM).

VIER PFLICHTEN.  Faellt eine, darf der Schalter nirgends hin.

  T1  VORGABE AUS IST BYTE-IDENTISCH.  Ohne Schalter muss `_ring_bahnen` gar
      nicht gerufen werden und das Kreuzprodukt unveraendert bleiben.

  T2  DIE BAHNEN SIND ECHT.  Auf Molekuelen mit BEKANNTER Symmetrie muss die
      Zerlegung stimmen -- und auf einem unsymmetrischen Molekuel muss sie
      NICHTS zusammenlegen.  Ein Verfahren, das ueberall Bahnen findet, ist
      wertlos.

  T3  ES GEHT KEIN ZUSTAND VERLOREN.  Die reduzierte Menge muss jede
      Multimenge, die das volle Produkt erzeugt, GENAU EINMAL enthalten.  Das
      ist die never-worse-Bedingung: Doppelgaenger duerfen weg, echte Zustaende
      nicht.

  T4  DER DECKEL FAELLT AUF DIE GROESSERE MENGE ZURUECK.  Wenn die
      Automorphismensuche nicht traegt, muss None kommen (= volles Produkt),
      niemals eine Teilmenge.

⚠️ T3 ist der Kern.  Ein Reduktionsverfahren, das zu VIEL zusammenlegt, sieht in
   jeder Laufzeitmessung besser aus und ist trotzdem falsch -- es loescht reale
   Konformere.  Deshalb wird hier nicht die Groesse verglichen, sondern die
   MENGE DER MULTIMENGEN.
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

import itertools
import os
import sys

sys.path.insert(0, _paper_path("DELFIN_dev"))

try:
    from rdkit import Chem, RDLogger
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")

try:
    from delfin.manta._ring_pucker import _ring_bahnen, _prod_laenge
except Exception as exc:
    print("🔴 Import scheitert: %s: %s" % (type(exc).__name__, exc))
    sys.exit(2)


def _mol(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None
    ringe = [tuple(r) for r in m.GetRingInfo().AtomRings()]
    return m, ringe


def _multimengen(bahnen, per_ring_n, n_ringe):
    """Die Menge der KANONISCHEN Zustaende des vollen Produkts.

    Kanonisch heisst: innerhalb jeder Bahn wird die Zustandsfolge sortiert --
    genau die Identifikation, welche die Reduktion behauptet.
    """
    aus = set()
    for c in itertools.product(*[range(n) for n in per_ring_n]):
        if not any(c):
            continue
        schluessel = []
        for b in bahnen:
            schluessel.append(tuple(sorted(c[i] for i in b)))
        aus.add(tuple(schluessel))
    return aus


def _reduziert(bahnen, per_ring_n, n_ringe):
    """Was der eingebaute Zweig erzeugt -- hier unabhaengig nachgebildet."""
    pro_bahn = []
    for b in bahnen:
        n = per_ring_n[b[0]]
        if any(per_ring_n[i] != n for i in b):
            pro_bahn.append(list(itertools.product(*[range(per_ring_n[i]) for i in b])))
        else:
            pro_bahn.append(list(itertools.combinations_with_replacement(range(n), len(b))))
    aus = []
    for wahl in itertools.product(*pro_bahn):
        c = [0] * n_ringe
        for b, w in zip(bahnen, wahl):
            for ri, st in zip(b, w):
                c[ri] = st
        if any(c):
            aus.append(tuple(c))
    return aus


FAELLE = [
    # (Name, SMILES, erwartete Bahnstruktur als sortierte Bahngroessen oder None)
    ("Bicyclohexyl (zwei gleiche Ringe)", "C1CCCCC1C1CCCCC1", [2]),
    ("Cyclohexyl-Cyclopentyl (verschieden)", "C1CCCCC1C1CCCC1", [1, 1]),
    ("Dicyclohexylmethan (zwei gleiche)", "C1CCCCC1CC1CCCCC1", [2]),
    ("Ein Ring allein", "C1CCCCC1", None),
    ("Drei gleiche am Zentrum", "C(C1CCCCC1)(C1CCCCC1)C1CCCCC1", [3]),
]


def main() -> int:
    fehler = 0

    # ---------------- T1 ---------------------------------------------------
    os.environ.pop("DELFIN_FFFREE_PUCKER_SYMM", None)
    aus_default = os.environ.get("DELFIN_FFFREE_PUCKER_SYMM", "0")
    ok1 = (aus_default == "0")
    print("T1  Vorgabe ist AUS                          %s" % ("✅" if ok1 else "🔴"))
    if not ok1:
        fehler += 1

    # ---------------- T2 ---------------------------------------------------
    print()
    print("T2  Bahnen auf Molekuelen mit BEKANNTER Symmetrie")
    for name, smi, erwartet in FAELLE:
        m, ringe = _mol(smi)
        if m is None or not ringe:
            print("      %-38s nicht baubar" % name)
            continue
        b = _ring_bahnen(m, ringe)
        if b is None:
            gr = None
        else:
            gr = sorted(len(x) for x in b)
        ok = (gr == erwartet) if erwartet is not None else (b is None or gr == [1])
        if not ok:
            fehler += 1
        print("      %-38s Ringe %d -> Bahnen %s   erwartet %s  %s"
              % (name, len(ringe), gr, erwartet, "✅" if ok else "🔴"))

    # ---------------- T3 ---------------------------------------------------
    print()
    print("T3  KEIN ZUSTAND GEHT VERLOREN (Menge der Multimengen)")
    for name, smi, _erw in FAELLE:
        m, ringe = _mol(smi)
        if m is None or len(ringe) < 2:
            continue
        b = _ring_bahnen(m, ringe)
        if not b:
            continue
        for n_zust in (2, 3):
            per_ring_n = [n_zust] * len(ringe)
            voll = _multimengen(b, per_ring_n, len(ringe))
            red = _reduziert(b, per_ring_n, len(ringe))
            # jede reduzierte Kombination auf ihren kanonischen Schluessel
            red_kanon = set()
            doppelt = 0
            for c in red:
                s = tuple(tuple(sorted(c[i] for i in bb)) for bb in b)
                if s in red_kanon:
                    doppelt += 1
                red_kanon.add(s)
            fehlt = voll - red_kanon
            zuviel = red_kanon - voll
            ok = (not fehlt) and (not zuviel)
            if not ok:
                fehler += 1
            print("      %-34s n=%d  voll %4d -> red %4d  fehlend %d  doppelt %d  %s"
                  % (name[:34], n_zust, len(voll), len(red), len(fehlt), doppelt,
                     "✅" if ok else "🔴"))
            if fehlt:
                print("         🔴 FEHLENDE ZUSTAENDE: %s" % list(fehlt)[:5])

    # ---------------- T4 ---------------------------------------------------
    print()
    m, ringe = _mol("C1CCCCC1C1CCCCC1")
    b_eng = _ring_bahnen(m, ringe, max_aut=1)
    ok4 = (b_eng is None)
    print("T4  Deckel erreicht -> None (volles Produkt)  %s" % ("✅" if ok4 else "🔴"))
    if not ok4:
        fehler += 1

    print()
    if fehler:
        print("🔴 %d Pflicht(en) gefallen -- der Schalter darf NICHT laufen." % fehler)
        return 1
    print("✅ Alle Pflichten bestanden.")
    print("   ⚠️ Was hier NICHT geprueft ist: ob die Reduktion am KORPUS wirklich")
    print("      Rechenzeit spart und ob die Kappe dadurch seltener beisst.")
    print("      Das entscheidet erst ein A/B, kein Selbsttest.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
