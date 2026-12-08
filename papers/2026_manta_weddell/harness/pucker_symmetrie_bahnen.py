#!/usr/bin/env python
"""Sind die FALTBAREN Ringe eines Systems symmetrieaequivalent zueinander?

NUTZERFRAGE 27.08.2026: "auch Symmetrie spielt hier eine wichtige Rolle, auch wie
gleiche Ring-Pucker zueinander stehen" -- und die drei zu faltenden Ringe in TMC001133
"haengen gegenseitig voneinander ab".

DIE FRAGE IN EINER ZAHL: auf wievielen Poolsystemen sind >=2 FALTBARE Ringe
symmetrieaequivalent?  Die Antwort geht in zwei ENTGEGENGESETZTE Richtungen, und
deshalb ist sie das Interessante:

  viele aequivalent  -> Symmetrie ist ERSPARNIS.  "A gefaltet / B flach" und
                        "A flach / B gefaltet" sind unter der Molekuelsymmetrie
                        DASSELBE Frame; ein Kreuzprodukt erzeugt dort Duplikate.
  wenige aequivalent -> die RELATIVE ORIENTIERUNG der Falten ist ein eigener
                        Freiheitsgrad, den heute niemand aufzaehlt -> eine
                        zusaetzliche ACHSE, keine Ersparnis.

⛔ KEIN NACHBAU.  Die Vorlage kommt aus `pucker_allpaths_reichweite.vorlage` -- also
   `CB._config_template_mol` (Metall auf 0, AddHs-Bloecke, M-D dativ) mit dem
   Konformer des GEBAUTEN Archivframes --, das Faltbarkeitsurteil aus
   `RP._is_puckerable`, die Cremer-Pople-Werte aus `RP._cp_theta_phi`, der
   Zustandsabstand aus `RP._cp_abstand`.  Nichts davon ist hier nachgeschrieben.

ZWEI VORBEHALTE, die in JEDE Ausgabezeile gehoeren
--------------------------------------------------
1) OBERGRENZE, keine exakte Bahnzerlegung.  Der Schluessel ist die sortierte
   Multimenge der `Chem.CanonicalRankAtoms(mol, breakTies=False)`-Raenge der
   Ringatome.  Gleiche Multimenge ist NOTWENDIG fuer Aequivalenz, nicht
   HINREICHEND: zwei Ringe koennen dieselbe Multimenge tragen, ohne dass ein
   Automorphismus den einen auf den anderen abbildet.  `--automorph N` rechnet das
   an N Stichproben exakt nach (Automorphismengruppe des Schweratomgeruests) und
   misst damit, wie weit die Obergrenze ueber der Wahrheit liegt.
2) GRAPHENsymmetrie, nicht Punktgruppe.  Zwei im Graphen aequivalente Ringe koennen
   im gebauten Frame VERSCHIEDEN gefaltet sein -- dann ist die Faltung selbst der
   Symmetriebrecher.  Deshalb misst dieses Werkzeug zusaetzlich EMPIRISCH, ob
   graphenaequivalente Ringe im gebauten Frame gleich gefaltet sind.  Die Toleranz
   ist nicht erfunden, sie ist die des ERZEUGERS selbst
   (`DELFIN_FFFREE_PUCKER_CPTOL` 15 Grad Grosskreis UND `..._CPQTOL` 0,15 A):
   was `_ring_pucker.generate` fuer denselben Zustand haelt, gilt auch hier als
   derselbe.

DREI FALTBARKEITS-REGIME, weil "faltbar" eine SCHALTERFRAGE ist
---------------------------------------------------------------
  A  CHAMPION            PUCKER_MC=0, PUCKER_SPACE=0   Fenster 5..8, ein
                         aromatisches Ringatom kippt den ganzen Ring, n_sp3>=3.
                         -> ein Salen-Metallacyclus ist hier NICHT faltbar.
  B  METALLACYCLUS       PUCKER_MC=1                   aromatisch kippt nur, wenn
                         ALLE Nichtmetall-Ringatome aromatisch sind; Schwelle 1.
                         -> das Regime, das TMC001133 ueberhaupt erst betrifft.
  C  B + RAUM            zusaetzlich PUCKER_SPACE=1    Groessenfenster faellt
                         (n>=4, keine Obergrenze) -> Makrozyklen wie der TMC001133-
                         Neunring werden faltbar.
Alle drei werden in EINEM Durchgang gemessen -- der teure Teil ist `decompose`,
nicht das Praedikat.

⚠ KAPPE OFFEN.  Gemessen wird mit `DELFIN_FFFREE_CONFORMER_SEATING=1` und
  `DELFIN_FFFREE_SEATING_HEAVY_CAP=999`: die Frage gilt dem POOL, nicht dem heute
  erreichbaren Viertel davon.  Die Kappe ist ein reiner Zerlegungsdeckel -- ein
  System, das schon bei Kappe 8 durchkommt, liefert mit 999 dasselbe `d`.  Wer den
  Champion-Nenner will, liest die Spalte `arm_max_heavy` der TSV: <= 8 heisst
  "auch heute zerlegbar"; die Gegenprobe unten druckt genau diesen Schnitt.

⛔ Kein Bau, kein Auge, kein Schreiben ins Archiv.  CCDC-abgeleitet -> Ausgaben
   ausschliesslich unter agent_workspace.

    python pucker_symmetrie_bahnen.py <pool.txt> --archiv <verz> [--max N]
                                      [--procs N] [--tsv <datei>] [--automorph N]
"""
from __future__ import annotations

import os
import sys
from collections import Counter, defaultdict

_HIER = os.path.dirname(os.path.abspath(__file__))
if _HIER not in sys.path:
    sys.path.insert(0, _HIER)

# ⚠ DELFIN ZUERST -- `pucker_allpaths_reichweite` setzt DELFIN_dev an den Anfang des
#   Suchpfads und prueft, dass die Module von dort kamen.  Import in dieser
#   Reihenfolge, damit derselbe Stand gemessen wird (Vorfall 23.08.).
import pucker_allpaths_reichweite as REACH                        # noqa: E402
from delfin.manta import decompose as DEC                         # noqa: E402
from delfin.manta import _ring_pucker as RP                       # noqa: E402
from delfin.manta import _elements as EL                          # noqa: E402
from rdkit import Chem                                            # noqa: E402

# Die Toleranz des ERZEUGERS, nicht eine eigene.  `_ring_pucker.generate:1052`.
_CP_TOL = float(os.environ.get("DELFIN_FFFREE_PUCKER_CPTOL", "15") or 15.0)
_CP_QTOL = float(os.environ.get("DELFIN_FFFREE_PUCKER_CPQTOL", "0.15") or 0.15)
# Ab wann ein Ring ueberhaupt als GEFALTET gilt.  Dieselbe Schwelle wie in
# `kemlex_ringe_vermessen.py` -- Q < 0,10 A heisst flach, dort ist nichts zu falten.
_Q_FLACH = 0.10
# Die beiden Zustaende, in denen die Vorlage WIRKLICH die Koordinaten des gebauten
# Frames traegt -- inklusive der bestandenen Bindungslaengen-Gegenprobe.  Alles
# andere zaehlt als "ohne Konformer", damit keine Cremer-Pople-Zahl aus einer
# ungeprueften Zuordnung in eine Statistik laeuft.
_KONF_OK = ("konformer_angehaengt", "konformer_umsortiert")

_REGIME = (
    ("A_champion", {"DELFIN_FFFREE_PUCKER_MC": "0", "DELFIN_FFFREE_PUCKER_SPACE": "0"}),
    ("B_metallacyclus", {"DELFIN_FFFREE_PUCKER_MC": "1", "DELFIN_FFFREE_PUCKER_SPACE": "0"}),
    ("C_mc_plus_raum", {"DELFIN_FFFREE_PUCKER_MC": "1", "DELFIN_FFFREE_PUCKER_SPACE": "1"}),
)


def cp_satz(P, ordn):
    """(Beschriftungssatz, Spiegelsatz) der Cremer-Pople-Werte EINES Rings.

    ⚠ DIE CP-PHASE IST KEINE EIGENSCHAFT DER FALTUNG ALLEIN -- SIE HAENGT AN DER
      ATOMBESCHRIFTUNG.  `_cp_theta_phi` nimmt die Ringatome in EINER Reihenfolge;
      faengt man einen Atom weiter an oder laeuft herum, verschiebt sich phi um ein
      Vielfaches von 720/N Grad und theta kippt bei ungerader Verschiebung auf
      180-theta.  `_ring_order` waehlt Startatom und Laufrichtung nach dem
      ATOMINDEX, also willkuerlich.  Fuer den ERZEUGER ist das harmlos: er
      vergleicht denselben Ring mit sich selbst, die Willkuer kuerzt sich weg.
      Ein Vergleich ZWEIER VERSCHIEDENER Ringe kuerzt sie NICHT weg -- und genau
      den braucht diese Messung.

      Der erste Entwurf hatte diesen Fehler und meldete 75 % "verschieden
      gefaltet".  Von Hand nachgerechnet an TMC027181: zwei Sechsringe mit
      (0,1345 / 68,23 / 170,13) und (0,1345 / 111,77 / 189,87) -- der rohe
      Grosskreisabstand sagt 132 Grad, unter der richtigen Beschriftung sind es
      NULL.  Es war IDENTISCH dieselbe Faltung.

      Deshalb wird hier der GANZE Beschriftungssatz gebildet: N Rotationen x 2
      Laufrichtungen.  Q bleibt davon unberuehrt (die Menge der z-Werte ist
      beschriftungsinvariant) und dient darum weiter als eigenes Kriterium.

    UND DAS SPIEGELBILD SEPARAT.  z -> -z ist die ENANTIOMERE Faltung (delta gegen
    lambda).  Zwei symmetrieaequivalente Ringe, die zueinander spiegelbildlich
    falten, sind ein GANZ anderer Fall als zwei frei verschiedene: sie stehen an
    einem Inversionszentrum oder einer Spiegelebene des Molekuels, ihre Kombination
    ist EINE Struktur, und das Kreuzprodukt erzeugt dort genau einen Doppelgaenger.
    Gespiegelt wird GEOMETRISCH (eine Koordinate negiert), nicht ueber eine
    hergeleitete Formel -- dieselbe Funktion, dasselbe Ergebnis, kein zweiter
    Rechenweg, der falsch sein koennte.
    """
    import numpy as _np
    Pm = _np.array(P, dtype=float, copy=True)
    Pm[:, 0] *= -1.0
    n = len(ordn)
    normal, spiegel = [], []
    for k in range(n):
        rot = list(ordn[k:]) + list(ordn[:k])
        for o in (rot, list(reversed(rot))):
            try:
                normal.append(RP._cp_theta_phi(P, o))
                spiegel.append(RP._cp_theta_phi(Pm, o))
            except Exception:
                pass
    return normal, spiegel


def faltvergleich(a, b):
    """'gleich' | 'spiegelgleich' | 'nur_amplitude' | 'verschieden'.

    Verglichen wird EIN fester Vertreter von a gegen den GANZEN Beschriftungssatz
    von b -- das ist symmetrisch, weil der Satz von b alle Beschriftungen enthaelt.
    Toleranz: die des ERZEUGERS (Grosskreis < _CP_TOL UND |dQ| < _CP_QTOL).

    ⚠ WARUM 'nur_amplitude' EIN EIGENER EIMER IST.  Der Erzeuger fordert BEIDES:
      gleiche FORM (theta/phi) und gleiche TIEFE (Q).  Fuer einen fuenfgliedrigen
      Chelatring ist die zweite Forderung streng bis zur Unbrauchbarkeit -- das
      Auge selbst fuehrt fuer Metallacyclen eine viel groebere Schwelle
      (`find_conformer_coverage._MC_PLANAR_Q` = 0,45 A, mit der Begruendung "a
      5-ring chelate pseudorotates freely").  Zwei Ringe, die auf DERSELBEN Phase
      liegen und sich nur in der Amplitude unterscheiden, sind dieselbe Falte in
      unterschiedlicher Tiefe, nicht zwei Falten.  Sie in denselben Eimer wie eine
      Sessel-gegen-Wanne-Differenz zu werfen, waere genau der Mittelwert, der keine
      tote Klasse sehen kann.  Getrennt gezaehlt, entscheidet der Leser.
    """
    ca = a.get("cp")
    sb, spb = b.get("satz"), b.get("spsatz")
    if ca is None or not sb:
        return None
    dq = abs(ca[0] - sb[0][0])                 # Q ist beschriftungsinvariant
    nah = any(RP._cp_abstand(ca, x) < _CP_TOL for x in sb)
    nah_sp = any(RP._cp_abstand(ca, x) < _CP_TOL for x in (spb or ()))
    if dq < _CP_QTOL:
        if nah:
            return "gleich"
        if nah_sp:
            return "spiegelgleich"
        return "verschieden"
    return "nur_amplitude" if (nah or nah_sp) else "verschieden"


def _arm_max_heavy(d) -> float:
    """Groesste Schweratomzahl je Donorarm -- der Wert, den `decompose` gegen die
    Kappe haelt.  Damit laesst sich der Champion-Nenner (Kappe 8) nachtraeglich aus
    der TSV schneiden, ohne einen zweiten teuren Durchgang."""
    best = 0.0
    for lg in (d.get("ligands") or []):
        if lg.get("is_eta"):
            continue
        try:
            nh = sum(1 for a in lg["mol"].GetAtoms() if a.GetAtomicNum() > 1)
            best = max(best, nh / max(int(lg.get("denticity") or 1), 1))
        except Exception:
            pass
    return best


def _analysiere(smi, rc, archiv):
    """Ein System -> Datensatz.  Reine Messung, kein Urteil."""
    try:
        d = DEC.decompose(smi)
    except REACH._Hang:
        raise
    except Exception:
        return {"status": "zerlegung_fehler"}
    if d is None:
        return {"status": "legacy_zerlegung_none"}
    arm = ("hapto" if d.get("has_eta") else
           "chelat" if d.get("has_chelate") else "monodentat")
    m, syms, konf = REACH.vorlage(d, rc, archiv=archiv)
    rec = {"status": "ok", "arm": arm, "konf": konf, "cn": d.get("cn"),
           "metall": str(d.get("metal") or ""), "geom": d.get("geometry"),
           "arm_max_heavy": round(_arm_max_heavy(d), 2), "ringe": []}
    if m is None:
        rec["status"] = "vorlage_" + str(konf)
        return rec
    try:
        rank = list(Chem.CanonicalRankAtoms(m, breakTies=False,
                                            includeChirality=False))
    except Exception:
        rec["status"] = "rang_fehler"
        return rec
    try:
        rohringe = [tuple(int(x) for x in r) for r in m.GetRingInfo().AtomRings()]
    except Exception:
        rec["status"] = "ringinfo_fehler"
        return rec
    P = None
    if konf in _KONF_OK:
        try:
            P = m.GetConformer().GetPositions()
        except Exception:
            P = None
    alt = {k: os.environ.get(k) for k in
           ("DELFIN_FFFREE_PUCKER_MC", "DELFIN_FFFREE_PUCKER_SPACE")}
    for r in rohringe:
        rr = set(r)
        eintrag = {"n": len(r),
                   "mc": any(EL.is_metal(m.GetAtomWithIdx(int(i)).GetSymbol())
                             for i in rr),
                   "key": tuple(sorted(rank[int(i)] for i in rr)),
                   "arom": sum(1 for i in rr
                               if m.GetAtomWithIdx(int(i)).GetIsAromatic())}
        for name, env in _REGIME:
            for k, v in env.items():
                os.environ[k] = v
            try:
                eintrag[name] = bool(RP._is_puckerable(m, rr))
            except Exception:
                eintrag[name] = False
        for k, v in alt.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        if P is not None:
            try:
                ordn = RP._ring_order(m, rr)
                Q, th, ph = RP._cp_theta_phi(P, ordn)
                eintrag["cp"] = (round(float(Q), 4), round(float(th), 2),
                                 round(float(ph), 2))
                eintrag["_ordn"] = list(ordn)
            except Exception:
                pass
        rec["ringe"].append(eintrag)
    # Der volle Beschriftungssatz kostet 4N Cremer-Pople-Auswertungen je Ring und
    # wird NUR fuer Ringe gebraucht, die ueberhaupt einen Bahnpartner haben.
    if P is not None:
        for name, _e in _REGIME:
            for k, v in _bahnen(rec["ringe"], name).items():
                if len(v) < 2:
                    continue
                for e in v:
                    if "satz" in e or "_ordn" not in e:
                        continue
                    e["satz"], e["spsatz"] = cp_satz(P, e["_ordn"])
    for e in rec["ringe"]:
        e.pop("_ordn", None)
    return rec


def _job(z):
    import signal
    rc, _, smi = z.partition("|")
    archiv = os.environ.get("SYMBAHN_ARCHIV", "")
    signal.signal(signal.SIGALRM, REACH._reach_alarm)
    signal.alarm(int(os.environ.get("SYMBAHN_TIMEOUT", "40")))
    try:
        return (rc, _analysiere(smi, rc, archiv))
    except REACH._Hang:
        return (rc, {"status": "zeitueberschreitung"})
    except Exception as exc:
        return (rc, {"status": "fehler_" + type(exc).__name__})
    finally:
        signal.alarm(0)


# ---------------------------------------------------------------------------
# AUSWERTUNG
# ---------------------------------------------------------------------------
def _bahnen(ringe, regime):
    """{key: [ringeintraege]} nur ueber die FALTBAREN Ringe dieses Regimes."""
    g = defaultdict(list)
    for e in ringe:
        if e.get(regime):
            g[e["key"]].append(e)
    return g


def _auswerten(daten, nur_kappe8=False):
    c = Counter()
    bahngroessen = Counter()
    bahn_typ = Counter()
    emp = Counter()
    emp_beispiel = []
    je_arm = defaultdict(Counter)
    for rc, rec in daten.items():
        st = rec.get("status")
        if nur_kappe8 and (rec.get("arm_max_heavy") or 0) > 8:
            continue
        c["N"] += 1
        if st != "ok":
            c["status__" + str(st)] += 1
            continue
        c["parsebar"] += 1
        c["konf__" + str(rec.get("konf"))] += 1
        arm = rec.get("arm", "?")
        je_arm[arm]["systeme"] += 1
        ringe = rec.get("ringe") or []
        for name, _env in _REGIME:
            falt = [e for e in ringe if e.get(name)]
            if len(falt) >= 1:
                c[name + "__ge1"] += 1
            if len(falt) >= 2:
                c[name + "__ge2"] += 1
                je_arm[arm][name + "__ge2"] += 1
            g = _bahnen(ringe, name)
            multi = {k: v for k, v in g.items() if len(v) >= 2}
            if multi:
                c[name + "__ge2_aequiv"] += 1
                je_arm[arm][name + "__ge2_aequiv"] += 1
            if name != "B_metallacyclus":
                continue
            # --- Detail NUR fuer das Regime, das TMC001133 betrifft ---------------
            for k, v in g.items():
                bahngroessen[len(v)] += 1
                if len(v) >= 2:
                    typ = ("metallacyclus" if all(e["mc"] for e in v)
                           else "organisch" if not any(e["mc"] for e in v)
                           else "gemischt")
                    bahn_typ[typ] += 1
            # --- EMPIRISCH: sind graphenaequivalente Ringe GLEICH gefaltet? ----
            for k, v in multi.items():
                for i in range(len(v)):
                    for j in range(i + 1, len(v)):
                        gl = faltvergleich(v[i], v[j])
                        if gl is None:
                            emp["ohne_konformer"] += 1
                            continue
                        if v[i]["cp"][0] < _Q_FLACH and v[j]["cp"][0] < _Q_FLACH:
                            emp["beide_flach"] += 1
                            continue
                        emp[{"gleich": "GLEICH_gefaltet",
                             "spiegelgleich": "SPIEGELGLEICH_delta_lambda",
                             "nur_amplitude": "NUR_AMPLITUDE_gleiche_Form",
                             "verschieden": "VERSCHIEDEN_gefaltet"}[gl]] += 1
                        if gl == "verschieden" and len(emp_beispiel) < 12:
                            emp_beispiel.append(
                                (rc, v[i]["n"], v[i]["cp"], v[j]["cp"],
                                 round(RP._cp_abstand(v[i]["cp"], v[j]["cp"]), 1)))
    return c, bahngroessen, bahn_typ, emp, emp_beispiel, je_arm


def _drucke(c, bahngroessen, bahn_typ, emp, emp_beispiel, je_arm, titel):
    N = max(1, c["N"])
    print("\n" + "=" * 78)
    print(titel)
    print("=" * 78)
    print(f"  {'geprueft (NENNER)':<38} {c['N']:>6}")
    for k in sorted(x for x in c if x.startswith("status__")):
        print(f"  {k[8:]:<38} {c[k]:>6}   ({c[k]*100.0/N:.1f} %)")
    print(f"  {'PARSEBAR (decompose liefert d)':<38} {c['parsebar']:>6}"
          f"   ({c['parsebar']*100.0/N:.1f} %)")
    p = max(1, c["parsebar"])
    print("  -- kam die Vorlage zu einer Geometrie?  ohne Konformer ist jede Zahl"
          " eine UNTERGRENZE --")
    for k in sorted(x for x in c if x.startswith("konf__")):
        print(f"  {k[6:]:<38} {c[k]:>6}   ({c[k]*100.0/p:.1f} % von parsebar)")
    print("\n  --- DIE KETTE, je Regime ---")
    print(f"  {'Regime':<20} {'>=1 faltbar':>12} {'>=2 faltbar':>12}"
          f" {'>=2 AEQUIV':>12} {'% von >=2':>10}")
    for name, _e in _REGIME:
        g1, g2, ga = c[name + "__ge1"], c[name + "__ge2"], c[name + "__ge2_aequiv"]
        print(f"  {name:<20} {g1:>12} {g2:>12} {ga:>12} "
              f"{ga*100.0/max(1,g2):>9.1f}%")
    print("\n  --- Regime B, aufgeteilt nach ARMTYP (die Trennlinie dieser Kampagne) ---")
    print(f"  {'Arm':<14} {'Systeme':>9} {'>=2 faltbar':>12} {'>=2 AEQUIV':>12}")
    for arm in sorted(je_arm):
        a = je_arm[arm]
        print(f"  {arm:<14} {a['systeme']:>9} {a['B_metallacyclus__ge2']:>12}"
              f" {a['B_metallacyclus__ge2_aequiv']:>12}")
    print("\n  --- BAHNGROESSEN (Regime B, ueber alle faltbaren Ringe) ---")
    tot = sum(bahngroessen.values())
    for g, v in sorted(bahngroessen.items()):
        print(f"  Bahn mit {g:>2} faltbaren Ringen: {v:>6} Bahnen"
              f"   ({v*100.0/max(1,tot):.1f} %)")
    if bahn_typ:
        print("  Bahnen mit >=2 Ringen nach Typ: "
              + ", ".join(f"{k}={v}" for k, v in bahn_typ.most_common()))
    print("\n  --- EMPIRISCH: graphenaequivalente Ringe im GEBAUTEN Frame ---")
    print(f"      (Toleranz des ERZEUGERS: Grosskreis < {_CP_TOL} Grad UND"
          f" |dQ| < {_CP_QTOL} A)")
    print("      (verglichen wird ueber ALLE 2N Atombeschriftungen -- siehe cp_satz)")
    tote = sum(emp.values())
    for k in ("GLEICH_gefaltet", "SPIEGELGLEICH_delta_lambda",
              "NUR_AMPLITUDE_gleiche_Form", "VERSCHIEDEN_gefaltet",
              "beide_flach", "ohne_konformer"):
        print(f"  {k:<28} {emp[k]:>6}   ({emp[k]*100.0/max(1,tote):.1f} % von"
              f" {tote} Ringpaaren)")
    ent = (emp["GLEICH_gefaltet"] + emp["SPIEGELGLEICH_delta_lambda"]
           + emp["NUR_AMPLITUDE_gleiche_Form"] + emp["VERSCHIEDEN_gefaltet"])
    if ent:
        print(f"  ⇒ von {ent} ENTSCHEIDBAREN Paaren (mindestens einer gefaltet):"
              f" {emp['GLEICH_gefaltet']*100.0/ent:.1f} % gleich ·"
              f" {emp['SPIEGELGLEICH_delta_lambda']*100.0/ent:.1f} % spiegelgleich ·"
              f" {emp['NUR_AMPLITUDE_gleiche_Form']*100.0/ent:.1f} % nur Amplitude ·"
              f" {emp['VERSCHIEDEN_gefaltet']*100.0/ent:.1f} % ECHT VERSCHIEDEN")
    for b in emp_beispiel[:8]:
        print(f"     z.B. {b[0]} n={b[1]} Q/th/ph {b[2]} gegen {b[3]}"
              f"  CP-Abstand {b[4]} Grad")


# ---------------------------------------------------------------------------
# EXAKTE NACHRECHNUNG -- wie weit liegt die Obergrenze ueber der Wahrheit?
# ---------------------------------------------------------------------------
def _automorph_pruefung(pool, archiv, rcs, deckel_s=90):
    """Fuer je ein System: bildet ein AUTOMORPHISMUS Ring A auf Ring B ab?

    Der Rangschluessel ist nur NOTWENDIG.  Hier wird die Automorphismengruppe des
    SCHWERATOMGERUESTS aufgezaehlt (`GetSubstructMatches(m, m, uniquify=False)`)
    und geprueft, ob eine ihrer Permutationen die Atommenge des einen Rings auf die
    des anderen wirft.  Wasserstoffe fliegen raus, weil Methylrotationen die Gruppe
    um 3^k aufblasen, ohne eine einzige Ringabbildung hinzuzufuegen.
    """
    import signal
    zeilen = {}
    for l in open(pool):
        rc = l.split("|", 1)[0]
        if rc in rcs:
            zeilen[rc] = l.strip()
    print("\n" + "=" * 78)
    print("STICHPROBE: Rangschluessel gegen ECHTEN Automorphismus")
    print("=" * 78)
    ges = Counter()
    os.environ["DELFIN_FFFREE_PUCKER_MC"] = "1"
    for rc in rcs:
        z = zeilen.get(rc)
        if not z:
            continue
        smi = z.partition("|")[2]
        try:
            d = DEC.decompose(smi)
            m, _s, konf = REACH.vorlage(d, rc, archiv=archiv)
            if m is None:
                print(f"  {rc}: keine Vorlage ({konf})")
                continue
            rank = list(Chem.CanonicalRankAtoms(m, breakTies=False,
                                                includeChirality=False))
            ringe = [tuple(int(x) for x in r) for r in m.GetRingInfo().AtomRings()]
            falt = [r for r in ringe if RP._is_puckerable(m, set(r))]
            gr = defaultdict(list)
            for r in falt:
                gr[tuple(sorted(rank[i] for i in r))].append(set(r))
            paare = [(k, v) for k, v in gr.items() if len(v) >= 2]
            if not paare:
                print(f"  {rc}: keine Bahn mit >=2 faltbaren Ringen")
                continue
            # Schweratomgeruest
            schwer = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
            ab = {g: i for i, g in enumerate(schwer)}
            rw = Chem.RWMol()
            for g in schwer:
                rw.AddAtom(Chem.Atom(m.GetAtomWithIdx(g).GetAtomicNum()))
            for b in m.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in ab and j in ab:
                    rw.AddBond(ab[i], ab[j], Chem.BondType.SINGLE)
            hm = rw.GetMol()
            try:
                Chem.SanitizeMol(hm, catchErrors=True)
            except Exception:
                pass
            signal.signal(signal.SIGALRM, REACH._reach_alarm)
            signal.alarm(int(deckel_s))
            try:
                autos = hm.GetSubstructMatches(hm, uniquify=False,
                                               useChirality=False,
                                               maxMatches=200000)
            finally:
                signal.alarm(0)
            for k, v in paare:
                for i in range(len(v)):
                    for j in range(i + 1, len(v)):
                        A = {ab[x] for x in v[i] if x in ab}
                        B = {ab[x] for x in v[j] if x in ab}
                        tr = any({a[x] for x in A} == B for a in autos)
                        ges["ECHTE_BAHN" if tr else "NUR_RANGGLEICH"] += 1
            print(f"  {rc}: {len(falt)} faltbare Ringe, {len(paare)} Bahn(en) >=2,"
                  f" |Aut|={len(autos)}")
        except REACH._Hang:
            print(f"  {rc}: Automorphismen ueber {deckel_s}s -> abgebrochen")
            ges["zeitueberschreitung"] += 1
        except Exception as exc:
            print(f"  {rc}: Fehler {type(exc).__name__}")
            ges["fehler"] += 1
    t = ges["ECHTE_BAHN"] + ges["NUR_RANGGLEICH"]
    print(f"\n  Ringpaare exakt geprueft: {t}")
    for k, v in ges.most_common():
        print(f"    {k:<22} {v:>5}" + (f"   ({v*100.0/max(1,t):.1f} %)"
                                       if k in ("ECHTE_BAHN", "NUR_RANGGLEICH") else ""))
    if ges["NUR_RANGGLEICH"]:
        print("  ⇒ Die Rangzahl ist eine OBERGRENZE und liegt messbar darueber.")
    elif t:
        print("  ⇒ In dieser Stichprobe faellt die Obergrenze mit der Wahrheit"
              " zusammen (kein Gegenbeispiel gefunden -- kein Beweis).")


def _arg(name, vorgabe=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else vorgabe


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        return 1
    pool = args[0]
    archiv = _arg("--archiv", "") or ""
    procs = int(_arg("--procs", "2"))
    nmax = int(_arg("--max", "0")) or 10 ** 9
    tsv = _arg("--tsv", "")
    naut = int(_arg("--automorph", "0"))

    # DIE KAPPE OEFFNEN -- Begruendung im Modul-Docstring.
    os.environ.setdefault("DELFIN_FFFREE_CONFORMER_SEATING", "1")
    os.environ.setdefault("DELFIN_FFFREE_SEATING_HEAVY_CAP", "999")
    os.environ["SYMBAHN_ARCHIV"] = archiv

    alle = [l.strip() for l in open(pool) if l.strip() and "|" in l]
    # ⚠ KEINE KOPFSCHEIBE -- `pool_6000.txt` ist nach FAMILIEN geordnet.  Gleichverteilt
    #   gezogen; genau daran ist die Reichweitensonde am 18.08. gestorben.
    if nmax < len(alle):
        schritt = len(alle) / float(nmax)
        zeilen = [alle[int(i * schritt)] for i in range(nmax)]
        print(f"[stichprobe] {nmax} von {len(alle)} GLEICHVERTEILT gezogen"
              f" (Schrittweite {schritt:.1f}) -- keine Kopfscheibe")
    else:
        zeilen = alle
    M, M_POOL = len(zeilen), len(alle)
    print(f"[lauf] Pool {pool} | Archiv {archiv or '(keins)'} | procs {procs}"
          f" | Nenner {M} von {M_POOL}")

    daten = {}
    from multiprocessing import Pool as _MP
    with _MP(processes=procs) as p:
        for k, (rc, rec) in enumerate(p.imap_unordered(_job, zeilen, chunksize=4)):
            daten[rc] = rec
            if (k + 1) % 250 == 0:
                print(f"  ... {k+1}/{M}", flush=True)

    if tsv:
        with open(tsv, "w") as fh:
            fh.write("refcode\tstatus\tarm\tkonf\tcn\tmetall\tarm_max_heavy"
                     "\tn_ringe\tB_faltbar\tB_bahnen_ge2\tringe\n")
            for rc, rec in sorted(daten.items()):
                ringe = rec.get("ringe") or []
                falt = [e for e in ringe if e.get("B_metallacyclus")]
                g = _bahnen(ringe, "B_metallacyclus")
                multi = sum(1 for v in g.values() if len(v) >= 2)
                komp = ";".join(
                    f"n{e['n']}{'M' if e['mc'] else 'o'}"
                    f"{'F' if e.get('B_metallacyclus') else '-'}"
                    f"k{hash(e['key']) % 100000}"
                    + (f"Q{e['cp'][0]:.2f}/{e['cp'][1]:.0f}/{e['cp'][2]:.0f}"
                       if e.get("cp") else "")
                    for e in ringe)
                fh.write(f"{rc}\t{rec.get('status')}\t{rec.get('arm','')}\t"
                         f"{rec.get('konf','')}\t{rec.get('cn','')}\t"
                         f"{rec.get('metall','')}\t{rec.get('arm_max_heavy','')}\t"
                         f"{len(ringe)}\t{len(falt)}\t{multi}\t{komp}\n")
        print(f"[tsv] {tsv}")

    r = _auswerten(daten)
    _drucke(*r, "KAPPE OFFEN (heavy-cap 999) -- die Frage gilt dem POOL")
    r8 = _auswerten(daten, nur_kappe8=True)
    _drucke(*r8, "GEGENPROBE: nur Systeme, die AUCH HEUTE zerlegen (arm_max_heavy <= 8)")

    if M < M_POOL:
        import math
        skal = M_POOL / float(M)
        ga = r[0]["B_metallacyclus__ge2_aequiv"]
        g2 = r[0]["B_metallacyclus__ge2"]
        print(f"\n⚠ STICHPROBE {M} von {M_POOL} (Faktor {skal:.2f}).  Hochgerechnet"
              f" waeren das ~{int(round(ga*skal))} Systeme mit >=2 aequivalenten"
              f" faltbaren Ringen und ~{int(round(g2*skal))} mit >=2 faltbaren.")
        ph = ga / float(M)
        se = math.sqrt(max(ph * (1 - ph), 1e-12) / M)
        print(f"    Anteil {ph*100:.2f} % ± {2.58*se*100:.2f} pp (2,58 Sigma)"
              f" -> Pool-Band {int(round((ph-2.58*se)*M_POOL))}"
              f" .. {int(round((ph+2.58*se)*M_POOL))}")
        print("    Die HARTE Zahl bleibt die gemessene; hochgerechnet ist geschaetzt.")

    if naut:
        kand = []
        for rc, rec in sorted(daten.items()):
            if rec.get("status") != "ok":
                continue
            g = _bahnen(rec.get("ringe") or [], "B_metallacyclus")
            if any(len(v) >= 2 for v in g.values()):
                kand.append(rc)
        schritt = max(1, len(kand) // max(1, naut))
        _automorph_pruefung(pool, archiv, kand[::schritt][:naut])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
