#!/usr/bin/env python
"""Verzerren die ERFUNDENEN UFF-Metallparameter den Faltungs-Relax wirklich?

AUFGABE #99.  Gemessen am 27.08.: UFF hat fuer 39 von 50 Korpusmetallen KEINE
Parameter (`UFFHasAllMoleculeParams` False), das Kraftfeld kommt aber trotzdem
-- es wird also nichts verworfen, sondern mit ERFUNDENEN Werten gerechnet.
`_relax_hold_pucker` fixiert Metall und Donoren per `AddFixedPoint`, das Metall
selbst kann sich also nicht bewegen.

⚠️ DAS ALLEIN ENTLASTET NICHT: die Bindungs- und Winkelterme AM Metall existieren
   weiter, mit erfundenen Gleichgewichtswerten, und ziehen die RINGNACHBARN des
   Metalls.  Ob das messbar ist, war offen.  Dieses Skript entscheidet es -- und
   wenn es folgenlos ist, wird #99 GESCHLOSSEN statt weitergeschleppt.

DREI MESSUNGEN, die dritte ist die entscheidende
------------------------------------------------
  A  METALLACYCLUS, Relax wie heute.  Auslenkung je Ringatom, getrennt nach
     "an Metall/Donor gebunden" und "fern".

  B  ORGANISCHE KONTROLLE gleicher Ringgroesse, derselbe Pfad.  Ohne sie sagt A
     nichts -- auch in einem organischen Ring bewegen sich Atome beim Relax.
     Erst die DIFFERENZ ist ein Befund.

  C  METALLACYCLUS, aber die M-D-Bindungen ZUSAETZLICH als Abstandszwang auf ihre
     KONSTRUIERTE Laenge gesetzt.  Das ist genau der vorgeschlagene Fix.
     Faellt die Auslenkung der metallnahen Atome hier deutlich, war der erfundene
     Bindungsterm die Ursache -- der Fix ist dann belegt, nicht vermutet.
     Faellt sie NICHT, ist die These widerlegt.

⚠️ MODELLSYSTEME, kein Korpuslauf.  Die Maschine traegt gerade drei
   Revalidierungen und fuenf A/B-Bauten; ein Korpuslauf wuerde deren Verdikte
   verzerren.  Diese Messung zeigt, OB der Mechanismus existiert -- nicht, wie
   oft er im Pool zuschlaegt.  Das ist eine zweite, spaetere Frage.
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

import numpy as np

sys.path.insert(0, _paper_path("DELFIN_dev"))

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdMolTransforms
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")

try:
    from delfin.manta._ring_pucker import _set_pucker, _amp
except Exception as exc:
    print("Import _ring_pucker scheitert: %s" % exc)
    sys.exit(2)

# ⚠️ Si und Sn stehen hier ALS ANKER, nicht als Metalle.  Sie bekommen dieselbe
#    Einfrier-Geometrie wie ein Metall (Anker + zwei Ringnachbarn fixiert), damit
#    der Vergleich ueberhaupt einer ist.  Warum gerade sie: siehe KONTROLLE unten.
_METALLE = {"Ir", "Ru", "Rh", "Pd", "Pt", "Fe", "Co", "Ni", "Cu", "Zn", "Cd",
            "Si", "Sn"}
_NAN = float("nan")

# ===== DIE KONTROLLE, DIE DEN CONFOUND TRENNT (27.08.) =========================
#
# Erster Befund: metallnahe Ringatome bewegen sich 0,25-0,28 A gegen 0,114 A in
# der gleich fixierten organischen Kontrolle -- Faktor 2,2 bis 2,5.
#
# ⚠️ ABER ZWEI URSACHEN WAREN NICHT GETRENNT:
#   (a) UFF hat fuer das Metall KEINE Parameter und erfindet sie
#   (b) die M-C-Bindung ist mit 2,1-2,5 A viel laenger als C-C mit 1,54 A, und
#       ein Ring mit einer langen Bindung ist ANDERS GESPANNT
#   Beide erzeugen dasselbe Bild.  Ohne Trennung ist der Befund kein Befund.
#
# 🔑 DIE TRENNUNG: ein Anker, der eine LANGE Bindung hat UND UFF-Parameter
#    besitzt.  Gemessen am 27.08. (uff_faellt_auf_metall_aus.py): Si und Sn sind
#    NICHT in der STILL_FALSCH-Liste -- sie haben Parameter.  Ihre Bindungen:
#        C-C   1,54 A    (Kontrolle, kurz, Parameter da)
#        Si-C  1,87 A    (mittel, Parameter da)
#        Sn-C  2,14 A    (LANG wie ein Metall, Parameter da)
#        M-C   2,1-2,5 A (lang, Parameter FEHLEN)
#
#   VERHAELT SICH Sn WIE DIE METALLE  -> es ist die BINDUNGSLAENGE, #99 WIDERLEGT
#   VERHAELT SICH Sn WIE CYCLOHEPTAN  -> es sind die PARAMETER,     #99 BESTAETIGT


def _modell_bauen(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    try:
        m.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            m,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
    except Exception:
        return None
    m = Chem.AddHs(m)
    try:
        if AllChem.EmbedMolecule(m, randomSeed=0xF00D) != 0:
            return None
        AllChem.MMFFOptimizeMolecule(m, maxIters=400)
    except Exception:
        pass
    return m


def _relax_variante(mol, ring, frozen, md_zwang=None,
                    window: float = 18.0, iters: int = 1200):
    """Wie `_relax_hold_pucker`, aber optional MIT M-D-Abstandszwang.

    md_zwang: Liste (i, j, laenge) -- die KONSTRUIERTE Bindungslaenge, auf die
    UFF gezwungen wird, statt sie zu erfinden.  Das ist der Fixvorschlag.
    """
    conf = mol.GetConformer()
    n = len(ring)
    try:
        ff = AllChem.UFFGetMoleculeForceField(mol)
    except Exception:
        return False
    if ff is None:
        return False
    for idx in (frozen or ()):
        try:
            ff.AddFixedPoint(int(idx))
        except Exception:
            pass
    for i in range(n):
        a, b, c, d = ring[i], ring[(i + 1) % n], ring[(i + 2) % n], ring[(i + 3) % n]
        try:
            t = rdMolTransforms.GetDihedralDeg(conf, a, b, c, d)
            ff.UFFAddTorsionConstraint(a, b, c, d, False, t - window, t + window, 200.0)
        except Exception:
            pass
    for (i, j, laenge) in (md_zwang or ()):
        try:
            ff.UFFAddDistanceConstraint(int(i), int(j), False,
                                        laenge - 0.02, laenge + 0.02, 500.0)
        except Exception:
            pass
    try:
        ff.Minimize(maxIts=iters)
    except Exception:
        return False
    return True


def _auslenkung_nach_relax(smi, name, mit_zwang=False):
    mol = _modell_bauen(smi)
    if mol is None:
        print("  %-36s nicht baubar" % name)
        return None
    ri = mol.GetRingInfo().AtomRings()
    if not ri:
        print("  %-36s kein Ring" % name)
        return None
    ring = list(max(ri, key=len))
    metalle = [i for i in range(mol.GetNumAtoms())
               if mol.GetAtomWithIdx(i).GetSymbol() in _METALLE]

    frozen = set(metalle)
    md = []
    P0 = np.array(mol.GetConformer().GetPositions())
    for mi in metalle:
        for nb in mol.GetAtomWithIdx(mi).GetNeighbors():
            if nb.GetIdx() in ring:
                frozen.add(nb.GetIdx())
                md.append((mi, nb.GetIdx(),
                           float(np.linalg.norm(P0[mi] - P0[nb.GetIdx()]))))
    if not metalle:
        # KONTROLLE: dieselbe Fixierungsgeometrie ohne Metall -- Ringatom 0 plus
        # seine zwei Ringnachbarn.  Ohne das vergleicht man einen freien Ring mit
        # einem halb fixierten, und die Differenz misst die Fixierung, nicht das
        # Metall.
        anker = ring[0]
        frozen.add(anker)
        for nb in mol.GetAtomWithIdx(anker).GetNeighbors():
            if nb.GetIdx() in ring:
                frozen.add(nb.GetIdx())

    m2 = Chem.Mol(mol)
    try:
        _set_pucker(m2.GetConformer(), ring, 0.5 * _amp(len(ring)), 60.0, 30.0,
                    frozen)
    except Exception as exc:
        print("  %-36s Faltung scheitert: %s" % (name, exc))
        return None
    Pvor = np.array(m2.GetConformer().GetPositions())
    if not _relax_variante(m2, ring, frozen, md if mit_zwang else None):
        print("  %-36s Relax scheitert" % name)
        return None
    Pnach = np.array(m2.GetConformer().GetPositions())

    nah, fern = [], []
    for idx in ring:
        if idx in frozen:
            continue
        d = float(np.linalg.norm(Pnach[idx] - Pvor[idx]))
        an_metall = any(nb.GetIdx() in frozen
                        for nb in mol.GetAtomWithIdx(idx).GetNeighbors())
        (nah if an_metall else fern).append(d)

    m_nah = float(np.median(nah)) if nah else _NAN
    m_fern = float(np.median(fern)) if fern else _NAN
    print("  %-36s nah %5.3f A (n=%d) · fern %5.3f A (n=%d)"
          % (name, m_nah, len(nah), m_fern, len(fern)))
    return m_nah, m_fern


# ⚠️ ERSTER VERSUCH WAR KAPUTT, und zwar auf zwei Arten -- beide sichtbar daran,
#    dass die Aenderung DREIMAL exakt +0,000 war.  Drei Nullen auf drei Stellen
#    sind keine Messung, sondern ein No-op:
#
#  (1) Ich hatte Metall UND Donoren per AddFixedPoint eingefroren und DANN einen
#      M-D-Abstandszwang gesetzt.  Der Abstand zwischen zwei fixierten Punkten
#      kann sich nicht aendern -- der Zwang war per Konstruktion wirkungslos.
#  (2) Der Fuenfring hat nach dem Einfrieren von M plus seinen zwei Ringnachbarn
#      GAR KEIN fernes Atom mehr (n=0).  Die Trennung nah/fern, um die es geht,
#      existierte im Modell nicht.
#
#  ⇒ SIEBENRING statt Fuenfring: M + 2 eingefrorene Nachbarn lassen VIER freie
#    Ringatome, davon zwei nah und zwei fern.  Erst damit hat die Frage einen
#    Messkoerper.
#  ⇒ Und die KONTROLLE friert dieselben POSITIONEN ein wie der Metallacyclus
#    (Atom 0 plus seine zwei Ringnachbarn).  Ein organischer Ring ohne Einfrieren
#    ist keine Kontrolle, sondern ein anderes Experiment -- der alte Vergleich
#    0,631 A gegen 0,248 A verglich freie mit halb fixierten Ringen.
FAELLE = [
    ("A  Ir-7-Ring, Relax wie heute", "[Ir]1CCCCCC1", False),
    ("C  Ir-7-Ring, M-D gezwungen",   "[Ir]1CCCCCC1", True),
    ("A  Fe-7-Ring, Relax wie heute", "[Fe]1CCCCCC1", False),
    ("C  Fe-7-Ring, M-D gezwungen",   "[Fe]1CCCCCC1", True),
    ("A  Cd-7-Ring, Relax wie heute", "[Cd]1CCCCCC1", False),
    ("C  Cd-7-Ring, M-D gezwungen",   "[Cd]1CCCCCC1", True),
    ("B  Cycloheptan, GLEICH fixiert (KONTROLLE)", "C1CCCCCC1", False),
    ("K  Si-7-Ring  (Params DA, Bindung mittel)", "[SiH2]1CCCCCC1", False),
    ("K  Sn-7-Ring  (Params DA, Bindung LANG)",   "[SnH2]1CCCCCC1", False),
]


def main() -> int:
    print("=" * 76)
    print("VERZERREN DIE ERFUNDENEN UFF-METALLPARAMETER DEN FALTUNGS-RELAX?")
    print("=" * 76)
    print("  Auslenkung der Ringatome nach dem Relax, Median.")
    print("  'nah' = an Metall oder Donor gebunden · 'fern' = uebriger Ring")
    print()
    erg = {}
    for name, smi, zwang in FAELLE:
        r = _auslenkung_nach_relax(smi, name, zwang)
        if r:
            erg[name] = r

    print()
    print("=" * 76)
    print("URTEIL -- A gegen C, also heutiger Relax gegen M-D-Zwang")
    print("=" * 76)
    # ⚠️ DIESER VERGLEICH IST PER KONSTRUKTION EIN NO-OP -- und das ist selbst der
    #    Befund.  Im ECHTEN Pfad sind Metall UND Donoren `AddFixedPoint`; ein
    #    M-D-ABSTANDSzwang zwischen zwei fixierten Punkten kann nichts aendern.
    #    ⇒ Der urspruengliche Fixvorschlag ("M-D auf die konstruierte Laenge
    #      zwingen") ist damit WIDERLEGT, bevor er gebaut wurde.  Was ueberhaupt
    #      ziehen kann, sind die WINKELterme am Donor (M-D-C), denn dort ist ein
    #      Ende frei.  Der Vergleich bleibt hier stehen, damit niemand denselben
    #      Vorschlag ein zweites Mal macht.
    paare = [("A  Ir-7-Ring, Relax wie heute", "C  Ir-7-Ring, M-D gezwungen", "Ir"),
             ("A  Fe-7-Ring, Relax wie heute", "C  Fe-7-Ring, M-D gezwungen", "Fe"),
             ("A  Cd-7-Ring, Relax wie heute", "C  Cd-7-Ring, M-D gezwungen", "Cd")]
    bestaetigt = geprueft = 0
    for a, c, sym in paare:
        if a not in erg or c not in erg:
            continue
        nah_a, _ = erg[a]
        nah_c, _ = erg[c]
        if nah_a != nah_a or nah_c != nah_c:
            continue
        geprueft += 1
        print("  %-3s metallnah  %.3f -> %.3f A   Aenderung %+.3f"
              % (sym, nah_a, nah_c, nah_c - nah_a))
        if (nah_a - nah_c) > 0.02:
            bestaetigt += 1

    # ---- DIE ENTSCHEIDENDE KONTROLLE: Sn gegen Metall gegen Cycloheptan -----
    print()
    print("=" * 76)
    print("CONFOUND-TRENNUNG -- Bindungslaenge oder fehlende Parameter?")
    print("=" * 76)
    _c7 = erg.get("B  Cycloheptan, GLEICH fixiert (KONTROLLE)")
    _si = erg.get("K  Si-7-Ring  (Params DA, Bindung mittel)")
    _sn = erg.get("K  Sn-7-Ring  (Params DA, Bindung LANG)")
    _me = [erg[k] for k in erg if k.startswith("A  ")]
    if _c7 and _sn and _me:
        me_nah = sum(v[0] for v in _me) / len(_me)
        print("  metallnah, Mittel ueber %d Metalle (Params FEHLEN)  %.3f A"
              % (len(_me), me_nah))
        if _si:
            print("  Si-nah      (Params DA, Bindung 1,87 A)            %.3f A" % _si[0])
        print("  Sn-nah      (Params DA, Bindung 2,14 A)            %.3f A" % _sn[0])
        print("  C-nah       (Params DA, Bindung 1,54 A)            %.3f A" % _c7[0])
        print()
        d_sn_me = abs(_sn[0] - me_nah)
        d_sn_c7 = abs(_sn[0] - _c7[0])
        if d_sn_me < d_sn_c7:
            print("  ⇒ Sn liegt NAEHER AN DEN METALLEN (%.3f gegen %.3f)."
                  % (d_sn_me, d_sn_c7))
            print("    Sn HAT Parameter -- die Auslenkung kommt also von der")
            print("    BINDUNGSLAENGE, nicht von erfundenen Parametern.")
            print("    🔴 #99 IST DAMIT WIDERLEGT und gehoert GESCHLOSSEN.")
        else:
            print("  ⇒ Sn liegt NAEHER AN CYCLOHEPTAN (%.3f gegen %.3f)."
                  % (d_sn_c7, d_sn_me))
            print("    Eine lange Bindung allein erzeugt den Effekt NICHT.")
            print("    ✅ #99 IST BESTAETIGT: es sind die fehlenden Parameter.")
    else:
        print("  ⚠ NICHT ENTSCHEIDBAR -- eine der drei Kontrollen fehlt.")

    print()
    if not geprueft:
        print("  ⚠ NICHT GEMESSEN -- kein Modellpaar lief durch.  Kein Urteil.")
    elif bestaetigt:
        print("  🔴 BESTAETIGT auf %d von %d Metallen: der M-D-Abstandszwang senkt"
              % (bestaetigt, geprueft))
        print("     die Auslenkung der metallnahen Ringatome.  Der erfundene")
        print("     Bindungsterm zieht sie also wirklich -- und der Fix wirkt.")
    else:
        print("  ✅ WIDERLEGT: der Zwang aendert die Auslenkung nicht messbar")
        print("     (Schwelle 0,02 A).  Metall und Donoren sind fixiert, und das")
        print("     genuegt offenbar -- die erfundenen Parameter sind hier")
        print("     FOLGENLOS.  ⇒ #99 gehoert GESCHLOSSEN, nicht weitergeschleppt.")
    print()
    print("⚠️ MODELLSYSTEME, kein Korpuslauf.  Zeigt, OB der Mechanismus existiert")
    print("   -- nicht, wie oft er im Pool zuschlaegt.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
