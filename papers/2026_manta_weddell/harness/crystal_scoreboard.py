#!/usr/bin/env python
"""crystal_scoreboard -- die ZIELFUNKTION: wie gut stimmt der Bau mit dem KRISTALL ueberein?

WARUM ES DAS GIBT (Umstellung der Arbeitsweise, User 16.08.2026).
Bis hierher war die Entwicklungsschleife ein A/B: zwei Arme, ein Verbotstermtor, ein Verdikt.
Die Bilanz der Woche vom 09.-15.08. ist eindeutig, und sie ist strukturell, nicht Pech:

    sieben A/B-Laeufe, ~40 Maschinenstunden    ->  1 Reparatur, 6 Widerlegungen
    Absolutmessung gegen den Kristall, 0 Bauten ->  6 Befunde, darunter die zwei groessten

Der Grund: ein A/B sieht NUR, was sich zwischen den Armen unterscheidet.  Die Defektmasse
steht in BEIDEN Armen gleich -- Konstanten (SPY-5-Apex 20 Grad daneben), Schwellen
(135 Grad cis/trans), Schluessel (Elementmenge statt Trans-Muster), Klassifikatoren
(14,2 % falsche Polyeder) und UFF, das in jedem Bau laeuft.  Fuer diese Fehlerklasse ist
das A/B per Konstruktion blind.

Der Kristall dagegen ist
  * absolut       -- braucht keinen zweiten Arm, keinen 5000er-Pool, kein Tor,
  * nicht gamebar -- er aendert sich nicht, wenn wir unsere Metrik anfassen,
  * zerlegbar     -- jede Achse benennt die Systeme, die sie verfehlt.

Die 33 Achsen liegen SEIT WOCHEN in jeder rows-Datei (`*_realized`, `*_match`).  Sie wurden
als Nebenbefund behandelt.  Dieses Werkzeug liest sie als Ganzes.

WAS ES NICHT IST.  Kein Tor und kein Ersatz fuer das Landungstor: gelandet wird weiter ueber
`loop.py --ab` auf >= 5000 Systemen (User-Regel 09.08.).  Dies ist die ENTWICKLUNGS-Schleife
davor -- sie sagt, WORAN zu arbeiten ist, nicht, ob etwas ausgeliefert werden darf.

ABGRENZUNG zu `champion_scoreboard.py`: das dortige Werkzeug BAUT und vergleicht ganze
ARCHIVE ueber einen RMSD-p50 ("wo stehen wir gegen die echten Champions").  Dieses hier baut
nichts, liest eine FERTIGE rows-Datei und zerlegt sie in die 33 JA/NEIN-Kristallachsen.

    python harness/crystal_scoreboard.py rows_<label>.json [rows_<vergleich>.json]
    python harness/crystal_scoreboard.py <label> [<vergleich>]

⚠ Die rows-Datei ist EINE JSON-Liste und wird mit json.load gelesen, NICHT mit sed.  Ein
Trennen an "}, {" ist am 16.08. stillschweigend fehlgeschlagen (die Datei schreibt "}, {"
MIT Leerzeichen) und lieferte fuer sieben verschiedene Refcodes identische Zahlen.  Die
Satzzahl wird darum ausgegeben und gehoert geprueft.
"""
import re
import json
import sys
from pathlib import Path

RESULTS = Path(__file__).resolve().parent.parent / "results"

# Zaehler, keine Identitaet: "wie VIELE Anordnungen" kann einen TAUSCH nicht sehen
# (gemessen 15.08.: ccdc_arrangement_realized kippte true->false, waehrend
# arrangement_n_realized unveraendert blieb).  Gehoert nicht in die Zielfunktion.
_NOT_IDENTITY = {"arrangement_n_realized", "arrangement_realized"}


def _read_rows(name):
    """rows_<label>.json aus dem Pfad, dem Dateinamen oder dem blossen Label."""
    for cand in (Path(name), RESULTS / name, RESULTS / f"rows_{name}.json"):
        if cand.exists():
            with open(cand) as fh:
                data = json.load(fh)
            if not isinstance(data, list):
                sys.exit(f"[scoreboard] {cand} ist keine Liste von Datensaetzen")
            return cand, data
    sys.exit(f"[scoreboard] nicht gefunden: {name}")


# ===== EINE MESSUNG, ZWEI NAMEN (20.08.2026) =====
# `ccdc_pucker_realized` und `conf_crystal_realized` sind NICHT zwei unabhaengige
# Implementierungen.  find_conformer_completeness.py:74 importiert find_conformer_coverage
# und ruft in :116/:198 DIESELBE Funktion `_ring_basins_of_frame`, die auch
# find_conformer_coverage.py:370/386 benutzt.  Der EINZIGE Unterschied ist die Frame-Menge:
# completeness.py:148-150 wirft Frames mit hartem Schwerkontakt < 0,75 A vorher raus.
#
# Daraus folgt FORMAL (V ⊆ F ⇒ das Deckungsmaximum kann nur kleiner werden):
#     conf_crystal_realized == True  ⇒  ccdc_pucker_realized == True
# "0 Systeme scheitern nur an pucker" ist damit KEIN Messergebnis, sondern ein SATZ.
# Die frueher hier notierte Lesart "zwei Instrumente, die uebereinstimmen" war falsch --
# es ist eine Tautologie.
#
# ⚠ NICHT STREICHEN, SONDERN VERSCHMELZEN.  Streichen waere unsicher: `conf_crystal` steht
# auf None, wenn ALLE Frames hart kollidieren (completeness.py:175-177) -- dort traegt nur
# noch `ccdc_pucker` die Aussage.  Verschmelzen ist beweisbar zahlneutral, weil
# all({pucker, conf}) == conf ist, wo beide bool sind.
#
# FOLGE FUER DIE HEBELRANGLISTE: die "Verriegelung" (Zugewinn 3 auf Platz 20, dann 227 auf
# Platz 21) war ein reines Doppelzaehlungs-Artefakt -- wer den einen Fehler repariert,
# repariert den anderen zwangslaeufig mit.
# ⚠ NACHGEMESSEN, WEIL DIE ERSTE FASSUNG DIESER ZEILE FALSCH WAR: verschmolzen steht die
# Achse auf Platz 6 der gierigen Kette mit Zugewinn 39, und ihr SOLO-Zugewinn aus dem
# Leerzustand liegt unter 7 -- sie ist NICHT der groesste Einzelhebel.  Die 227 waren ein
# RESIDUUM nach 20 bereits reparierten Achsen, kein Solo-Wert.  Genau diese Verwechslung
# ist der Grund, warum die Leerzustand-Rechnung ueberhaupt existiert.
# Was die Verschmelzung wirklich bringt: 30 statt 31 Achsen, 28 statt 29 fuer 100 %, und
# eine steilere Kette (zehn Achsen 51,0 % -> 54,5 %, dreizehn -> 77,0 %).
_SUBSUMED = {"ccdc_pucker_realized": "conf_crystal_realized"}   # weich -> scharf
_MIN_N = 30          # unterhalb: Quote wird beschriftet, nicht als Aussage gewertet


def _axis_val(rec, axis):
    """Wert einer Achse, mit Rueckfall auf die subsumierte weiche Partnerin.

    Die scharfe Achse (`conf_crystal`) ist None, wenn alle Frames hart kollidieren.  Genau
    dort traegt die weiche (`ccdc_pucker`) die Aussage noch -- ohne diesen Rueckfall
    verlaere die Verschmelzung echte Fehler.
    """
    v = rec.get(axis)
    if v is None:
        for weich, scharf in _SUBSUMED.items():
            if axis == scharf:
                return rec.get(weich)
    return v


def _crystal_axes(rows):
    """Alle Felder, die eine JA/NEIN-Uebereinstimmung mit dem Kristall tragen."""
    found = set()
    for rec in rows:
        for key, val in rec.items():
            if key in _NOT_IDENTITY:
                continue
            if (key.endswith("_realized") or key.endswith("_match")) and isinstance(val, bool):
                found.add(key)
    # subsumierte Achse verwerfen, sobald ihre scharfe Partnerin ueberhaupt vorkommt
    for weich, scharf in _SUBSUMED.items():
        if weich in found and scharf in found:
            found.discard(weich)
    return sorted(found)


def _agreement(rows, axes):
    """Je Achse: Treffer/Fehler NUR dort, wo der Kristall das Merkmal ueberhaupt hat.

    None heisst "nicht anwendbar" und zaehlt NICHT in den Nenner -- ein Nenner aus
    nicht-anwendbaren Systemen war am 14.08. der Fehler, der 'erreicht 0' erzeugt hat.
    """
    table = {}
    for axis in axes:
        hit = miss = 0
        missed_refs = []
        for rec in rows:
            val = _axis_val(rec, axis)
            if val is True:
                hit += 1
            elif val is False:
                miss += 1
                if rec.get("refcode"):
                    missed_refs.append(rec["refcode"])
        if hit + miss:
            table[axis] = {"n": hit + miss, "hit": hit, "miss": miss,
                           "pct": 100.0 * hit / (hit + miss), "refs": missed_refs}
    return table


def _all_axes_clean(rows, axes):
    """Systeme, die auf JEDER anwendbaren Achse mit dem Kristall uebereinstimmen."""
    clean = total = 0
    for rec in rows:
        applicable = [_axis_val(rec, a) for a in axes if isinstance(_axis_val(rec, a), bool)]
        if not applicable:
            continue
        total += 1
        if all(applicable):
            clean += 1
    return clean, total


def _common_refcodes(rows_a, rows_b):
    """Refcodes, die in BEIDEN Laeufen einen Datensatz haben.

    ⚠ WARUM DAS SEIN MUSS (16.08.2026, gefunden BEVOR die erste Vergleichszahl gelesen
    wurde).  Der Vergleich rechnete zuvor jede Prozentzahl ueber die EIGENE Systemmenge
    des jeweiligen Laufs und zog die beiden Prozentzahlen voneinander ab.  Zwei Laeufe
    ueber denselben Pool bauen aber NICHT dieselben Systeme: `spy5geom` hat 965 von 1000,
    `uffoff` eine andere Teilmenge.  Ein `Delta%` konnte damit allein daher kommen, WELCHE
    Systeme gebaut haben -- und haette wie eine Wirkung der Achse ausgesehen.

    Das ist derselbe Fehler wie am 12.08. ("der Boden war mit keinem Lauf vergleichbar --
    disjunkte Achsen"): zwei Zahlen ueber verschiedene Nenner sind keine Differenz.
    Verglichen wird ab hier ausschliesslich auf dem SCHNITT, und die Groesse des Schnitts
    wird ausgegeben, damit ein geschrumpfter Nenner nicht unbemerkt bleibt.
    """
    a = {r.get("refcode") for r in rows_a if r.get("refcode")}
    b = {r.get("refcode") for r in rows_b if r.get("refcode")}
    return a & b


def _restrict(rows, keep):
    return [r for r in rows if r.get("refcode") in keep]


def _polyhedron_confusion(rows):
    """(Kristallform -> gebaute Form) mit Gegenrichtung.

    Symmetrisch = Klassifikatorgrenze des Auges.  Asymmetrisch = systematischer Baufehler.
    Gemessen 16.08.: OC-6 -> TPR-6 19 gegen 2, SS-4 -> T-4 10 gegen 1.
    """
    pairs, both = {}, 0
    for rec in rows:
        built, crystal = rec.get("poly_build"), rec.get("poly_ccdc")
        if isinstance(built, str) and isinstance(crystal, str):
            both += 1
            if built != crystal:
                pairs[(crystal, built)] = pairs.get((crystal, built), 0) + 1
    return both, pairs


def _decompose(rows, axis):
    """Zerlege EINE Achse in ihre Begleitfelder -- generisch, nicht achsenspezifisch.

    WOZU.  Die Zielfunktion nennt die FEHLMENGE ("org_bond 460 Fehler"), aber nicht den
    MECHANISMUS.  Jede rows-Datei traegt zu einer Achse `X_realized` bereits Begleitfelder
    `X_worst_*` (Richtung, Ordnung, Ort, Betrag) -- sie wurden bis 16.08. nie ausgezaehlt.
    Diese Funktion gruppiert die FEHLGESCHLAGENEN Datensaetze nach jedem Begleitfeld mit
    kleiner Wertemenge und stellt jeder Gruppe die TREFFER-Verteilung gegenueber.

    🔑 DER VERGLEICH IST DER PUNKT, NICHT DIE VERTEILUNG.  "582 zu lang gegen 264 zu kurz"
    allein sagt nichts: vielleicht sind zu-lang-Bindungen einfach haeufiger.  Erst der
    Quotient gegen die Verteilung der GELUNGENEN Systeme trennt ein Ungleichgewicht der
    Grundgesamtheit von einem systematischen Baufehler -- dieselbe Logik wie bei der
    Polyeder-Verwechslung (symmetrisch = Klassifikatorgrenze, asymmetrisch = Baufehler).

    Aus einem Ortsfeld wie "C17-C12" wird zusaetzlich das ELEMENTPAAR abgeleitet (Ziffern
    weg, alphabetisch sortiert), damit "C-C" nicht auf hunderte Atomnummern zerfaellt.

    ⚠ DREI BLINDHEITEN, GEFUNDEN 16.08. UND HIER BEHOBEN.  Die erste Fassung meldete auf
    VIER von fuenf geprueften Achsen "keine Begleitfelder" -- obwohl alle vier welche haben.
    Drei verschiedene Ursachen, und jede haette ein Muster verborgen:

      (a) VERSCHACHTELTE DICTS.  `conj_planar_worst` ist ein dict; `isinstance(val, str)`
          verwirft es.  -> eine Ebene flach klopfen ("conj_planar_worst.type").
      (b) NICHT-STRINGS.  `conf_crystal_backbone_frac` ist ein float, `hapto_deficit` ein
          int -- und genau diese beiden trugen die staerkste Anreicherung (2,78x bzw. "nur
          Fehler").  -> Zahlen in Faecher buendeln, die aus der TREFFER-Verteilung stammen:
          kaemen sie aus allen Werten oder gar aus den Fehlern, definierte die Fehlerseite
          ihre eigenen Faecher und jede "Anreicherung" waere ein Zirkelschluss.
      (c) STAMMNAME PASST NICHT.  Zu `ccdc_hapto_modes_realized` heissen die Begleitfelder
          `n_hapto_modes_theory` und `hapto_deficit` -- kein gemeinsamer Praefix.  -> nicht
          ueber den Praefix suchen, sondern ueber das erste UNTERSCHEIDENDE Wort der Achse
          ("hapto"), nachdem generische Teile (ccdc/n/best/worst/...) entfernt sind.

    🔑 Die Lehre ist dieselbe wie beim Feuerzensus am 14.08.: ein Werkzeug, das "nichts
    gefunden" meldet, muss zuerst zeigen, dass es ueberhaupt hinsehen KONNTE.
    """
    stem = axis[:-9] if axis.endswith("_realized") else axis
    stem = stem[:-6] if stem.endswith("_match") else stem
    _generic = {"ccdc", "n", "is", "has", "best", "worst"}
    _toks = [t for t in stem.split("_") if t and t not in _generic]
    _token = _toks[0] if _toks else stem

    def _zerl_flat(rec):
        """Ein Datensatz, EINE Ebene flach: dict-Felder werden zu 'feld.unterfeld'."""
        flat = {}
        for k, v in rec.items():
            if isinstance(v, dict):
                for k2, v2 in v.items():
                    flat[f"{k}.{k2}"] = v2
            else:
                flat[k] = v
        return flat

    def _zerl_relevant(key):
        return key.startswith(stem) or _token in key.split(".")[0].split("_")

    flats = [_zerl_flat(r) for r in rows]
    states = [r.get(axis) for r in rows]

    companions = set()
    for fl in flats:
        for key, val in fl.items():
            if key == axis or not _zerl_relevant(key):
                continue
            if isinstance(val, (str, bool)) or isinstance(val, (int, float)):
                companions.add(key)

    # Zahlenfaecher aus der TREFFER-Verteilung (Quartile).
    cuts = {}
    for key in sorted(companions):
        vals = sorted(v for fl, st in zip(flats, states) if st is True
                      for v in (fl.get(key),)
                      if isinstance(v, (int, float)) and not isinstance(v, bool))
        if len(vals) >= 8:
            q = [vals[int(len(vals) * f)] for f in (0.25, 0.5, 0.75)]
            if len(set(q)) == 3:
                cuts[key] = q

    def _zerl_bucket(key, val):
        if isinstance(val, bool):
            return "true" if val else "false"
        if isinstance(val, str):
            return val
        if not isinstance(val, (int, float)):
            return None
        q = cuts.get(key)
        if not q:
            return None                      # keine tragfaehigen Faecher -> nicht auswerten
        if val <= q[0]:
            return f"<={q[0]:g}"
        if val <= q[1]:
            return f"<={q[1]:g}"
        if val <= q[2]:
            return f"<={q[2]:g}"
        return f">{q[2]:g}"

    out = []
    for key in sorted(companions):
        bad, good = {}, {}
        for fl, state in zip(flats, states):
            if state not in (True, False):
                continue
            b = _zerl_bucket(key, fl.get(key))
            if b is None:
                continue
            (bad if state is False else good)[b] = \
                (bad if state is False else good).get(b, 0) + 1
        if not bad:
            continue
        # Ein Feld, das auf BEIDEN Seiten nur EINEN Wert hat, ist ein totes Feld -- es sagt
        # nichts und verstopft die Ausgabe.  Genau so sah `haxis_worst_mode` aus: null bei
        # 100 % der Fehler UND 100 % der Treffer.  Solche Felder werden gemeldet, nicht
        # verschwiegen -- ein totes Feld ist ein Befund ueber die MESSUNG.
        if len(bad) == 1 and len(good) <= 1 and set(bad) == set(good or bad):
            out.append((key + " [TOTES FELD -- ein Wert auf beiden Seiten]", bad, good))
            continue
        # ⚠ REIHENFOLGE (16.08.): die Elementpaar-Ableitung stand ZUERST hinter der
        # Kardinalitaetsschranke -- also genau hinter der Bedingung, die ein Ortsfeld wie
        # "C17-C12" (hunderte Atomnummern) verwirft.  Damit war der EINE Block, der den
        # hochkardinalen Fall lesbar macht, per Konstruktion unerreichbar.  Erst ableiten,
        # dann schranken.
        if key.endswith("_where"):
            pb, pg = {}, {}
            for fl, state in zip(flats, states):
                val = fl.get(key)
                if state not in (True, False) or not isinstance(val, str):
                    continue
                parts = [p for p in val.replace("=", "-").split("-") if p]
                el = tuple(sorted("".join(c for c in p if c.isalpha()) for p in parts))
                if len(el) != 2 or not all(el):
                    continue
                tgt = pb if state is False else pg
                tgt["-".join(el)] = tgt.get("-".join(el), 0) + 1
            if pb:
                out.append((key + " [ELEMENTPAAR]", pb, pg))
        # Das ROHE Feld nur, wenn es wenige Werte hat -- sonst faellt es in hunderte
        # Atomnummern auseinander und die Tabelle wird unlesbar.
        if len(bad) <= 40:
            out.append((key, bad, good))
    return out


def _print_decomposition(rows, axis):
    blocks = _decompose(rows, axis)
    if not blocks:
        print(f"\n[scoreboard] keine Begleitfelder zu {axis} -- nichts zu zerlegen")
        return
    print(f"\n=== ZERLEGUNG  {axis} ===")
    for key, bad, good in blocks:
        nb, ng = sum(bad.values()), sum(good.values())
        print(f"\n  {key}   (FEHLER {nb} / TREFFER {ng})")
        print(f"    {'Wert':<24}{'FEHLER':>8}{'%F':>7}{'TREFFER':>9}{'%T':>7}{'Anreicherung':>14}")
        for val, cnt in sorted(bad.items(), key=lambda kv: -kv[1]):
            g = good.get(val, 0)
            pf = 100.0 * cnt / nb if nb else 0.0
            pt = 100.0 * g / ng if ng else 0.0
            enr = f"{pf / pt:>13.2f}x" if pt else f"{'nur FEHLER':>14}"
            print(f"    {val[:24]:<24}{cnt:>8}{pf:>6.1f}%{g:>9}{pt:>6.1f}%{enr}")


def _print_decke(rows, axis, feld, muster):
    """DIE OBERGRENZE EINER ACHSE — was koennte ein Mechanismus HOECHSTENS erreichen?

    WOZU (17.08.2026).  Jede der 31 Achsen fragt "hat der Manifold X realisiert?".
    KEINE fragt "haette er gekonnt?".  Die Folge war an einem Tag dreimal dieselbe: eine
    Obergrenze fiel mir erst NACH dem Start auf, und ohne sie liest man ein Ergebnis
    falsch.  Von Hand gerechnet und jedes Mal vor einer Fehllesung bewahrt:

        me42c              28 von 192 ml_len-Fehlern haben ein wirksames Band  -> 14,6 %
        _rotamer_diversity schliesst Koordinationsbindungen aus                -> 69 %
        Atropisomer        6 von 29 Fehlschlaegen sind `wrong_sign`            -> 21 %

    Diese Funktion automatisiert genau das: von den Systemen, die ``axis`` VERFEHLEN,
    wieviele tragen in ``feld`` einen Wert, der zu ``muster`` passt -- also einen, den
    der fragliche Mechanismus ueberhaupt anfassen kann.

    ⚠ SIE SAGT NICHTS UEBER QUALITAET.  Nur "wieviele koennte er im besten Fall".  Eine
    Decke von 14,6 % heisst: +2 pp waeren ein ERFOLG, kein Fehlschlag -- und genau diese
    Verwechslung soll sie verhindern.
    ⚠ Und sie ersetzt keine Vorregistrierung.  Sie gehoert VOR den Lauf, nicht danach.
    """
    miss, hit, match = [], 0, 0
    for r in rows:
        v = r.get(axis)
        if v is None:
            continue
        if v is True:
            hit += 1
            continue
        miss.append(r)
        fv = r.get(feld)
        if fv is None:
            continue
        if re.search(muster, str(fv)):
            match += 1
    n = hit + len(miss)
    print(f"\n=== DECKE  {axis}  ueber  {feld} ~ /{muster}/ ===")
    if not n:
        print("    Achse auf diesen Zeilen nirgends beurteilt -- keine Decke berechenbar")
        return
    print(f"    beurteilt {n}   Treffer {hit}   FEHLER {len(miss)}")
    if not miss:
        print("    keine Fehler -- nichts zu decken")
        return
    print(f"    davon vom Mechanismus erreichbar: {match} von {len(miss)} "
          f"= {100.0 * match / len(miss):.1f} %")
    print(f"    => OBERGRENZE der Achse: {hit} + {match} = {hit + match} von {n} "
          f"= {100.0 * (hit + match) / n:.1f} %  (heute {100.0 * hit / n:.1f} %)")
    print(f"    => ein Lauf, der {match} Systeme dreht, ist VOLLSTAENDIG erfolgreich; "
          f"mehr ist per Konstruktion unmoeglich")


def _print_kreuz(rows, axis, feld_a, feld_b):
    """Kreuztabelle ZWEIER Begleitfelder auf den FEHLERN einer Achse.

    WOZU (20.08.).  `--zerlege` liest jedes Begleitfeld EINZELN.  Damit sieht man
    "Doppelbindungen sind 1,57x angereichert" und "zu lang gegen zu kurz ist flach" --
    aber nicht, ob die Doppelbindungen zu LANG oder zu KURZ sind.  Genau diese Bedingung
    entscheidet zwischen zwei verschiedenen Ursachen (hier: Mesomerie gegen Tabellenwert),
    und ein Randwert kann sie nicht liefern.  Eine flache Randverteilung schliesst einen
    starken Zusammenhang IM INNEREN nicht aus -- das ist Simpsons Paradox in klein.
    """
    zellen, a_vals, b_vals = {}, {}, {}
    n_miss = 0
    for r in rows:
        if r.get(axis) is not False:
            continue
        n_miss += 1
        a, b = r.get(feld_a), r.get(feld_b)
        if a is None or b is None:
            continue
        a, b = str(a), str(b)
        zellen[(a, b)] = zellen.get((a, b), 0) + 1
        a_vals[a] = a_vals.get(a, 0) + 1
        b_vals[b] = b_vals.get(b, 0) + 1
    print(f"\n=== KREUZ  auf den FEHLERN von {axis}   {feld_a} x {feld_b} ===")
    if not zellen:
        print(f"    {n_miss} Fehler, aber keiner traegt beide Felder -- nicht kreuzbar")
        return
    gesamt = sum(zellen.values())
    spalten = sorted(b_vals, key=lambda k: -b_vals[k])[:6]
    print(f"    {gesamt} Fehler mit beiden Feldern (von {n_miss})")
    print("    " + f"{feld_a:<18}" + "".join(f"{c:>14}" for c in spalten) + f"{'Summe':>9}")
    for a in sorted(a_vals, key=lambda k: -a_vals[k])[:8]:
        zeile = f"    {a:<18}"
        for c in spalten:
            v = zellen.get((a, c), 0)
            anteil = 100.0 * v / a_vals[a] if a_vals[a] else 0.0
            zeile += f"{v:>7} ({anteil:>4.0f}%)"
        zeile += f"{a_vals[a]:>9}"
        print(zeile)
    rand = f"    {'RAND':<18}"
    for c in spalten:
        rand += f"{b_vals[c]:>7} ({100.0*b_vals[c]/gesamt:>4.0f}%)"
    print(rand + f"{gesamt:>9}")
    print("    (Zellenprozent = Anteil INNERHALB der Zeile; gegen die RAND-Zeile lesen)")


def _ueberlappung(rows, axes, tiefe=None):
    """Wie KONZENTRIERT ist die Fehlmasse -- und was macht ein System wirklich treu?

    WOZU.  Die Zielfunktion nennt je Achse eine Fehlmenge ("org_bond 470").  Diese Zahlen
    addieren sich auf ein Vielfaches der Systemzahl, also scheitern die Systeme MEHRFACH.
    Damit ist die Fehlmenge einer Achse KEINE Aussage darueber, wie viele Systeme eine
    Reparatur dieser Achse treu machen wuerde -- ein System, das auf sechs Achsen scheitert,
    bleibt nach fuenf Reparaturen unveraendert unrein.

    🔑 DIE ROI-FRAGE IST EINE UEBERDECKUNG, KEINE RANGLISTE.  Gesucht ist die kleinste
    Achsenmenge, deren Reparatur die meisten Systeme treu macht.  Die gierige Auswahl
    beantwortet genau das und ist gegen die naive Rangliste zu lesen: faellt der erste
    Zugewinn nahe null aus, waehrend die Achse die groesste Fehlmenge traegt, dann ist die
    groesste Fehlmenge der schlechteste Angriffspunkt -- sie steht immer neben anderen.

    Zusaetzlich der paarweise HEBEL (beobachtet / erwartet unter Unabhaengigkeit).  Ein
    Hebel deutlich ueber 1 heisst: die beiden Achsen messen denselben Defekt oder haengen
    an derselben Wurzel.  Gerechnet wird nur auf Systemen, wo BEIDE Achsen anwendbar sind
    -- ein gemeinsamer Nenner ist Pflicht, sonst misst der Hebel die Anwendbarkeit.
    """
    fails = []
    for rec in rows:
        applicable = [a for a in axes if isinstance(_axis_val(rec, a), bool)]
        if not applicable:
            continue
        fails.append({a for a in applicable if _axis_val(rec, a) is False})
    total = len(fails)
    if not total:
        return

    print("\n=== UEBERLAPPUNG -- auf WIE VIELEN Achsen scheitert ein System? ===")
    hist = {}
    for f in fails:
        hist[len(f)] = hist.get(len(f), 0) + 1
    kumuliert = 0
    for k in sorted(hist):
        kumuliert += hist[k]
        marke = "  <- kristalltreu" if k == 0 else ""
        print(f"    k={k:<3} {hist[k]:>4} Systeme  ({100.0*hist[k]/total:>5.1f} %)"
              f"   kumuliert {100.0*kumuliert/total:>5.1f} %{marke}")
    summe = sum(len(f) for f in fails)
    unrein = [f for f in fails if f]
    print(f"    Fehlerpunkte gesamt {summe} auf {len(unrein)} unreinen Systemen"
          f"  =  {summe/max(1,len(unrein)):.2f} Achsen je unreinem System")

    print("\n=== GIERIGE UEBERDECKUNG -- welche Achsen machen Systeme WIRKLICH treu? ===")
    print("    (Zugewinn = Systeme, die treu werden, wenn AUCH diese Achse repariert ist)")
    rein0 = total - len(unrein)
    chosen, rest, lauf = set(), list(unrein), rein0
    for _ in range(tiefe if tiefe else len(axes)):
        best, gain = None, 0
        for a in axes:
            if a in chosen:
                continue
            g = sum(1 for f in rest if f <= (chosen | {a}))
            if g > gain:
                best, gain = a, g
        if best is None:
            break
        chosen.add(best)
        rest = [f for f in rest if not (f <= chosen)]
        lauf += gain
        print(f"    +{best:<34} Zugewinn {gain:>4}   treu {lauf:>4}/{total}"
              f" = {100.0*lauf/total:>5.1f} %")
    print(f"    verbleibend unrein nach {len(chosen)} Achsen: {len(rest)}"
          f" ({100.0*len(rest)/total:.1f} %)")

    # ⚠ DIE GIERIGE AUSWAHL IST FUER VERRIEGELTE PAARE BLIND (20.08.).  Sie waehlt nach
    # SOFORTGEWINN.  Scheitern zwei Achsen immer GEMEINSAM, bringt jede Haelfte allein
    # ~null und beide werden ans Ende sortiert -- im Lauf HIST1KV2 stand ccdc_pucker mit
    # Zugewinn 3 auf Platz 20 und conf_crystal mit Zugewinn 227 auf Platz 21.  Die
    # ordnungsunabhaengige Zahl ist "wie viele Systeme werden treu, wenn NUR diese Menge
    # repariert ist" -- gerechnet aus dem Leerzustand, ohne Reihenfolge.
    print("\n=== AUS DEM LEERZUSTAND -- Reparatur NUR dieser Achse(n) ===")
    einzel = sorted(((sum(1 for f in unrein if f <= {a}), a) for a in axes), reverse=True)
    print("    EINZELN:")
    for gain, a in einzel[:6]:
        if gain:
            print(f"      {a:<34} {gain:>4} Systeme = {100.0*gain/total:>4.1f} pp")
    paar_gain = []
    for i, a in enumerate(axes):
        for b in axes[i + 1:]:
            g = sum(1 for f in unrein if f <= {a, b})
            if g:
                paar_gain.append((g, a, b))
    print("    ALS PAAR (Zugewinn ueber die Summe der Einzelnen hinaus = Verriegelung):")
    solo = dict((a, g) for g, a in einzel)
    for gain, a, b in sorted(paar_gain, reverse=True)[:8]:
        extra = gain - solo.get(a, 0) - solo.get(b, 0)
        mark = "  <- VERRIEGELT" if extra >= max(solo.get(a, 0), solo.get(b, 0)) and extra > 10 else ""
        print(f"      {a:<30} + {b:<30} {gain:>4} = {100.0*gain/total:>4.1f} pp"
              f"  (einzeln {solo.get(a,0)}+{solo.get(b,0)}, verriegelt +{extra}){mark}")

    gross = sorted(axes, key=lambda a: -sum(1 for f in fails if a in f))[:8]
    print("\n=== PAARWEISER HEBEL  (beob./erwartet, nur auf gemeinsamem Nenner) ===")
    paare = []
    for i, a in enumerate(gross):
        for b in gross[i + 1:]:
            n = na = nb = nab = 0
            for rec in rows:
                if not (isinstance(rec.get(a), bool) and isinstance(rec.get(b), bool)):
                    continue
                n += 1
                fa, fb = rec[a] is False, rec[b] is False
                na += fa
                nb += fb
                nab += fa and fb
            if n < 30 or not na or not nb:
                continue
            erwartet = na * nb / float(n)
            paare.append((nab / erwartet, a, b, nab, erwartet, n, na - nab, nb - nab))
    # nurA/nurB trennt "haengt zusammen" von "ist DASSELBE".  Ein Hebel von 2,5 kann eine
    # gemeinsame Wurzel sein -- oder zwei Namen fuer EINE Messung.  Nur die Randmengen
    # unterscheiden das, und der Unterschied entscheidet, ob eine Reparatur zwei Achsen
    # bewegt oder nur eine doppelt gezaehlte.  (Vgl. cyclometal = zweite Zaehlung von mdbreak.)
    for hebel, a, b, nab, erw, n, nur_a, nur_b in sorted(paare, reverse=True)[:10]:
        if hebel >= 1.25 and nur_a + nur_b <= 0.1 * nab:
            deutung = "DIESELBE MESSUNG"
        elif hebel >= 1.25:
            deutung = "SELBE WURZEL?"
        else:
            deutung = "unabhaengig" if hebel > 0.8 else "GEGENLAEUFIG"
        print(f"    {hebel:>4.2f}x  {a:<30} + {b:<30} {nab:>4}/{erw:>6.1f}"
              f"  nur-A {nur_a:>3} nur-B {nur_b:>3} (n={n})  {deutung}")


def _schichten(rows, axes, min_gruppe=25):
    """Ist die Fehlmasse GLEICHVERTEILT oder sitzt sie in einer Teilpopulation?

    WOZU.  9,2 % kristalltreu ist ein Mittelwert -- und ein Mittelwert kann eine tote Klasse
    nicht sehen (04.08.).  Liegt die Treue in jeder Schicht bei ~9 %, ist der Defekt
    allgemein und jede zielgruppenspezifische Reparatur waere Rosinenpickerei.  Steht eine
    Schicht bei 40 % und eine bei 2 %, dann ist die zweite die Wurzel und der Mittelwert
    verdeckt sie.

    Gruppiert wird ueber JEDES Begleitfeld mit kleiner Wertemenge -- generisch, nicht nach
    einer Vermutung, welches Feld interessant ist.  Ausgegeben werden nur Gruppen ab
    `min_gruppe`, weil eine Quote ueber acht Systeme nichts entscheidet.
    """
    kandidaten = {}
    for rec in rows:
        for key, val in rec.items():
            if key in _NOT_IDENTITY or key.endswith("_realized") or key.endswith("_match"):
                continue
            if isinstance(val, str) and len(val) <= 24:
                kandidaten.setdefault(key, set()).add(val)
            elif isinstance(val, int) and not isinstance(val, bool) and 0 <= val <= 12:
                kandidaten.setdefault(key, set()).add(val)
    felder = [k for k, v in kandidaten.items() if 2 <= len(v) <= 12]

    print("\n=== SCHICHTEN -- wo sitzt die Kristalltreue? ===")
    zeilen = []
    for feld in sorted(felder):
        gruppen = {}
        for rec in rows:
            val = rec.get(feld)
            if not isinstance(val, (str, int)) or isinstance(val, bool):
                continue
            applicable = [rec[a] for a in axes if isinstance(rec.get(a), bool)]
            if not applicable:
                continue
            g = gruppen.setdefault(val, [0, 0])
            g[1] += 1
            if all(applicable):
                g[0] += 1
        gross = {k: v for k, v in gruppen.items() if v[1] >= min_gruppe}
        if len(gross) < 2:
            continue
        quoten = [100.0 * v[0] / v[1] for v in gross.values()]
        spanne = max(quoten) - min(quoten)
        zeilen.append((spanne, feld, gross))

    for spanne, feld, gross in sorted(zeilen, reverse=True)[:6]:
        print(f"\n  {feld}   Spanne {spanne:.1f} Prozentpunkte")
        for val, (rein, n) in sorted(gross.items(), key=lambda kv: -kv[1][1]):
            print(f"      {str(val):<26} {rein:>4}/{n:<5} = {100.0*rein/n:>5.1f} %")
    if not zeilen:
        print("    kein Feld mit zwei Gruppen ab {} Systemen".format(min_gruppe))


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    ueberlappung = "--ueberlappung" in argv
    if ueberlappung:
        argv.remove("--ueberlappung")
    schichten = "--schichten" in argv
    if schichten:
        argv.remove("--schichten")
    kreuz = None
    if "--kreuz" in argv:
        i = argv.index("--kreuz")
        kreuz = argv[i + 1:i + 4]
        if len(kreuz) < 3:
            sys.exit("[scoreboard] --kreuz braucht ACHSE FELD_A FELD_B")
        del argv[i:i + 4]
    decke = None
    if "--decke" in argv:
        i = argv.index("--decke")
        decke = argv[i + 1:i + 4]
        if len(decke) < 3:
            sys.exit("[scoreboard] --decke braucht ACHSE FELD MUSTER")
        del argv[i:i + 4]
    zerlege = None
    if "--zerlege" in argv:
        i = argv.index("--zerlege")
        zerlege = argv[i + 1] if i + 1 < len(argv) else None
        del argv[i:i + 2]
    path, rows = _read_rows(argv[1])
    n_full = len(rows)

    other = None
    if len(argv) > 2:
        path2, rows2 = _read_rows(argv[2])
        # NUR AUF DEM SCHNITT VERGLEICHEN -- siehe _common_refcodes.  Beide Seiten werden
        # eingeschraenkt, auch die eigene: sonst stuende eine Prozentzahl ueber 985 Systemen
        # neben einer ueber 940 und die Differenz waere nicht die Achse, sondern der Pool.
        n_other_full = len(rows2)
        keep = _common_refcodes(rows, rows2)
        if not keep:
            sys.exit("[scoreboard] kein gemeinsamer Refcode -- die Laeufe sind nicht "
                     "vergleichbar; ein Delta waere hier bedeutungslos")
        rows = _restrict(rows, keep)
        rows2 = _restrict(rows2, keep)
        other = _agreement(rows2, _crystal_axes(rows2))

    axes = _crystal_axes(rows)
    table = _agreement(rows, axes)

    print(f"\n=== KRISTALL-ZIELFUNKTION  {path.name} ===")
    print(f"    Datensaetze {len(rows)}   Achsen mit Kristallbezug {len(table)}")
    if other is not None:
        print(f"    Vergleich   {path2.name}")
        print(f"    SCHNITT     {len(rows)} Systeme  (aus {n_full} bzw. {n_other_full}"
              f" -- nur hier ist ein Delta eine Differenz)")

    clean, total = _all_axes_clean(rows, axes)
    if total:
        print(f"    AUF ALLEN ACHSEN KRISTALLTREU: {clean}/{total} = {100.0*clean/total:.1f} %")
        # ===== DECKELBAND STATT AUSSIEBEN (20.08.2026) =====
        # Vier Achsen urteilen ueber sehr wenige Systeme (ccdc_bridge_config n=12,
        # ccdc_backbone_stereo n=10, conf_lowE n=26).  Sie aus der Konjunktion zu NEHMEN
        # waere Schoenrechnen -- eine Achse zu entfernen kann die Zahl nur ERHOEHEN, und es
        # setzte den Anreiz, eine unbequeme Achse selten anwendbar zu machen.
        # Stattdessen bleibt die Ueberschrift unangetastet, und daneben tritt eine
        # SCHRANKE aus denselben Zeilen: wieviele der unreinen Systeme scheitern
        # AUSSCHLIESSLICH an Achsen mit n < _MIN_N?
        # Nicht gamebar, aus drei Gruenden:
        #   * die Ueberschrift bewegt sich nie, alles steht ueber demselben Nenner;
        #   * eine NEUE Kleinachse kann `clean` nur senken und das Band nur verbreitern;
        #   * das Band schrumpft nur auf zwei ehrliche Wege -- die Achse auf mehr Systemen
        #     messen (groesserer Pool) oder sie reparieren.
        _tab = _agreement(rows, axes)
        _klein = {a for a, d in _tab.items() if d["n"] < _MIN_N}
        if _klein:
            _nur_klein = 0
            for rec in rows:
                appl = [a for a in axes if isinstance(_axis_val(rec, a), bool)]
                if not appl:
                    continue
                bad = {a for a in appl if _axis_val(rec, a) is False}
                if bad and bad <= _klein:
                    _nur_klein += 1
            print(f"      davon NUR an Achsen mit n<{_MIN_N} gescheitert: {_nur_klein}")
            print(f"      => DECKELBAND {100.0*clean/total:.1f} % .. "
                  f"{100.0*(clean+_nur_klein)/total:.1f} %   "
                  f"(Achsen: {', '.join(f'{a}[n={_tab[a]["n"]}]' for a in sorted(_klein))})")

    head = f"\n{'Achse':<34}{'n':>6}{'Treffer':>9}{'%':>8}{'FEHLT':>7}"
    print(head + (f"{'Delta%':>9}" if other else ""))
    print("-" * (64 + (9 if other else 0)))
    for axis, d in sorted(table.items(), key=lambda kv: -kv[1]["miss"]):
        line = f"{axis:<34}{d['n']:>6}{d['hit']:>9}{d['pct']:>7.1f}%{d['miss']:>7}"
        if other:
            prev = other.get(axis)
            line += f"{d['pct'] - prev['pct']:>+9.1f}" if prev else f"{'--':>9}"
        print(line)

    both, pairs = _polyhedron_confusion(rows)
    if pairs:
        print(f"\n=== POLYEDER-VERWECHSLUNG  ({both} Systeme mit beiden Werten) ===")
        seen = set()
        for (crystal, built), count in sorted(pairs.items(), key=lambda kv: -kv[1]):
            if (crystal, built) in seen:
                continue
            back = pairs.get((built, crystal), 0)
            seen.update({(crystal, built), (built, crystal)})
            kind = "SYMMETRISCH  (Klassifikatorgrenze)" if back and count < 2.0 * back \
                else "ASYMMETRISCH (Baufehler)"
            print(f"    {crystal:<26} -> {built:<26} {count:>4} / {back:<4}  {kind}")

    if ueberlappung:
        _ueberlappung(rows, axes)
    if schichten:
        _schichten(rows, axes)
    if kreuz:
        _print_kreuz(rows, kreuz[0], kreuz[1], kreuz[2])
    if decke:
        _print_decke(rows, decke[0], decke[1], decke[2])
    if zerlege:
        _print_decomposition(rows, zerlege)

    worst = sorted(table.items(), key=lambda kv: -kv[1]["miss"])[:3]
    if worst and worst[0][1]["miss"]:
        print("\n=== WORAN ARBEITEN (groesste Fehlmengen, mit Namen) ===")
        for axis, d in worst:
            shown = " ".join(d["refs"][:12])
            more = f" (+{len(d['refs']) - 12})" if len(d["refs"]) > 12 else ""
            print(f"    {axis}  {d['miss']} Fehler: {shown}{more}")
    print()


if __name__ == "__main__":
    main(sys.argv)
