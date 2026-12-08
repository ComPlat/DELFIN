#!/usr/bin/env python
"""Das 95-%-Band nachtraeglich auf den ganzen Reichweiten-Verlauf anwenden.

WOZU.  `loop.py` nennt seit dem 31.08. das Wilson-Band einer Sonde WAEHREND des
A/B (loop.py:5601 ff.).  Der Verlauf `results/reach_history.jsonl` reicht aber bis
zum 17.08. zurueck und traegt nur Punktschaetzer -- und genau ein Punktschaetzer hat
am 31.08. die Vorregistrierung von k3funion215 verzerrt: probeK3F2 meldete
1/24 = 4 %, der Vollbau ergab 2/215 = 0,93 %, Faktor 4,5.  Bei k=1 und n=24 reicht
das Band von 0,7 bis 20,2 % -- es enthaelt die Schwelle, die Sonde konnte die Frage
also nie beantworten, in KEINE Richtung.

Dies ist die EINZIGE Fassung von `wilson` und `urteil` ausserhalb von loop.py.
`selftest_reach_band.py` importiert beide von hier und prueft sie gegen von Hand
nachgerechnete Faelle -- der check_exists_first-Hook hat am 31.08. zwei Anlaeufe
gestoppt, in denen ich sie ein zweites Mal geschrieben haette, und beide Male war
Zusammenlegen die richtige Antwort, nicht eine Kopie.  loop.py fuehrt eine
Inline-Kopie, weil es die Zahl mitten im A/B braucht; der Selbsttest haelt beide
Fassungen auf denselben Werten.

Aufruf:  python harness/reach_band.py [results/reach_history.jsonl]
"""
import json
import math
import os
import sys

MIN_LANDING = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
MIN_AFFECTED = float(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100"))


def wilson(k, n, z=1.96):
    """95-%-Wilson-Score-Intervall fuer k Treffer aus n Ziehungen.

    Wilson statt Wald: bei k <= 2 laeuft das Wald-Intervall unter null und ist
    damit sinnlos -- genau der Bereich, in dem die 24er-Sonden leben.

    ⚠️ FUER DAS URTEIL WIRD ES NICHT BENUTZT.  Wilson ist ANTIKONSERVATIV: seine
    Ueberdeckung liegt bei kleinem k unter den nominellen 95 %.  Wer damit ueber
    48 Bauer und ~50 Stunden entscheidet, behauptet mehr Sicherheit als er hat.
    Bleibt als Referenz, weil loop.py die Zahl im Lauf so nennt.
    """
    k, n = float(k), float(n)
    if n <= 0:
        return 0.0, 1.0
    z2 = z * z
    ctr = (k + z2 / 2.0) / (n + z2)
    hw = (z / (n + z2)) * ((k * (n - k) / n + z2 / 4.0) ** 0.5)
    return max(0.0, ctr - hw), min(1.0, ctr + hw)


def binom_cdf(k, n, p):
    """P(X <= k) fuer X ~ Bin(n, p).  Exakt, n ist hier immer klein (<= 200)."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    return sum(math.comb(n, i) * (p ** i) * ((1.0 - p) ** (n - i))
               for i in range(0, k + 1))


def clopper_pearson(k, n, alpha=0.05):
    """Exaktes 95-%-Clopper-Pearson-Intervall, per Bisektion auf der Binomialtail.

    WARUM DIESES UND NICHT WILSON.  Am 30.08. stand fuer probeRIG (2 von 24) im
    Warteschlangenblock "1,0 % bis 27 %, also 60 bis 1620 Systeme -- die UNTERE
    Schranke liegt UNTER der 100er-Schwelle".  Mein Werkzeug rechnete am 31.08.
    mit Wilson 2,3 % bis 25,8 % = 139 bis 1551 und haette daraus "REICHWEITE
    GESICHERT" gemacht.  Zwei Instrumente, zwei Antworten, und die Entscheidung
    kippt an der 100.

    Clopper-Pearson ist konservativ (Ueberdeckung >= 95 % garantiert).  Fuer ein
    TOR, das Rechenzeit freigibt, ist das die richtige Wahl: lieber einmal zu oft
    "unaufloesbar" sagen als einen 50-Stunden-Lauf auf eine Scheinsicherheit
    stellen.  Keine Fremdbibliothek noetig -- die Bisektion ist exakt genug,
    weil `binom_cdf` selbst exakt ist.
    """
    if n <= 0:
        return 0.0, 1.0
    lo, hi = 0.0, 1.0
    if k > 0:
        # P(X >= k) = alpha/2   <=>   P(X <= k-1) = 1 - alpha/2
        a, b = 0.0, 1.0
        for _ in range(200):
            m = (a + b) / 2.0
            if binom_cdf(k - 1, n, m) > 1.0 - alpha / 2.0:
                a = m
            else:
                b = m
        lo = (a + b) / 2.0
    if k < n:
        # P(X <= k) = alpha/2
        a, b = 0.0, 1.0
        for _ in range(200):
            m = (a + b) / 2.0
            if binom_cdf(k, n, m) > alpha / 2.0:
                a = m
            else:
                b = m
        hi = (a + b) / 2.0
    return lo, hi


def pool_n(path):
    try:
        with open(path) as fh:
            return sum(1 for l in fh if l.strip() and not l.lstrip().startswith("#"))
    except Exception:
        return 0


def urteil(k, n, pn):
    """(lo, hi, Satz) -- Verzweigung wie loop.py:5636 ff., aber auf Clopper-Pearson.

    ⚠️ ABWEICHUNG VON loop.py, MIT ABSICHT.  loop.py nennt im Lauf das Wilson-Band;
    dieses Werkzeug urteilt auf dem konservativen Intervall.  Der Unterschied ist
    nicht kosmetisch: bei probeRIG (2 von 24) sagt Wilson 139 Systeme als
    Untergrenze und damit "gesichert", Clopper-Pearson sagt 62 und damit
    "unaufloesbar" -- und die Schwelle liegt bei 100.  Aufgefallen, weil der
    Warteschlangenblock vom 30.08. bereits "60 bis 1620" notiert hatte und meinem
    Werkzeug widersprach.  Zwei Instrumente, zwei Antworten, das strengere gilt.
    """
    lo, hi = clopper_pearson(k, n)
    if pn < MIN_LANDING:
        # Die Schwelle gilt am KORPUS.  Auf einem Zielpool waere sie eine andere
        # Zahl, und der Vergleich damit waere ein Kategorienfehler.
        return lo, hi, "ZIELPOOL (n=%d)" % pn
    if k == 0:
        # Fuer die Null ist die exakte EINSEITIGE Schranke zustaendig, nicht das
        # zweiseitige Intervall: bei null Treffern gibt es nichts nach unten
        # abzugrenzen, nur nach oben.
        #
        # ⚠️ KORRIGIERT 31.08. (zweite Fassung).  Die erste schrieb hier immer
        #    "unaufloesbar bis X" -- auch dann, wenn X UNTER der Schwelle liegt.
        #    Bei n=200 ist die Schranke 89 von 6000 und damit KLEINER als 100:
        #    eine Null aus 200 Ziehungen ist ein ENTSCHEIDENDES Nein, keine
        #    Ratlosigkeit.  Bei n=24 ist sie 704 und sagt wirklich nichts.
        #    Derselbe Zaehlerstand, zwei gegensaetzliche Urteile -- es haengt
        #    allein an n, und genau das muss dastehen.
        aufl = 1.0 - 0.05 ** (1.0 / max(1, n))
        if aufl * pn < MIN_AFFECTED:
            return lo, aufl, ("NULL und das GENUEGT: Reichweite <= %.0f Systeme "
                              "(95 %%), unter der Schwelle" % (aufl * pn))
        return lo, hi, "NULL: unaufloesbar bis %.0f Systeme" % (aufl * pn)
    if lo * pn >= MIN_AFFECTED:
        return lo, hi, "REICHWEITE GESICHERT"
    if hi * pn < MIN_AFFECTED:
        return lo, hi, "GESICHERT ZU KLEIN"
    return lo, hi, "UNAUFLOESBAR (Schwelle im Band)"


def tabelle(n, pn):
    """Ab WELCHEM k sichert eine Sonde mit n Ziehungen die Schwelle am Pool pn?

    WOZU.  Vorregistrierungen tragen Saetze wie *"Schwelle 100 von 6000 entspricht
    ~3 von 200"*.  Das ist eine Punktschaetzer-Rechnung (3/200 = 1,5 % gegen
    100/6000 = 1,67 %) und beantwortet die Frage NICHT -- genau derselbe Fehler,
    der am 31.08. bei probeK3F2 (1 von 24) und bei probeRIG (2 von 24) gemacht
    wurde.  Diese Tabelle sagt, welches k die Schwelle wirklich SICHERT.
    """
    print("Ziehungen n=%d, Pool=%d, Schwelle=%.0f Systeme (%.2f %%)"
          % (n, pn, MIN_AFFECTED, 100.0 * MIN_AFFECTED / max(1, pn)))
    print("%4s  %-19s %-17s %s" % ("k", "95-%-BAND", "= SYSTEME", "URTEIL"))
    print("-" * 74)
    _erst = None
    for k in range(0, min(n, 40) + 1):
        lo, hi, satz = urteil(k, n, pn)
        if _erst is None and lo * pn >= MIN_AFFECTED:
            _erst = k
        print("%4d  %5.1f %% .. %5.1f %%  %6.0f .. %6.0f  %s"
              % (k, 100 * lo, 100 * hi, lo * pn, hi * pn, satz))
        if _erst is not None and k >= _erst + 1:
            break
    print("-" * 74)
    if _erst is None:
        print("Kein k <= 40 sichert die Schwelle bei n=%d." % n)
    else:
        print("⇒ ERST AB k = %d ist die Reichweite gesichert (untere Schranke >= %.0f)."
              % (_erst, MIN_AFFECTED))
    return 0


def einzeln(k, n, pn):
    """EIN Zaehlerstand, ausgeschrieben -- fuer die Zahl IN der Warteschlangenzeile.

    `--tabelle` bricht eine Zeile nach dem ersten gesicherten k ab (das ist ihr
    Zweck: "ab wann sichert die Sonde?").  Wer eine Sonde mit k = 10 aus 24 hat,
    bekommt daraus nur "ueber 3" -- und schreibt dann eine Schaetzung in die
    Zeile, wo eine GEMESSENE untere Schranke stehen muss.  Diese Fassung gibt
    genau die eine Zeile.  Dieselbe `urteil`, kein zweiter Rechenweg.
    """
    lo, hi, satz = urteil(k, n, pn)
    print("k = %d von %d Ziehungen, Pool %d, Schwelle %.0f" % (k, n, pn, MIN_AFFECTED))
    print("  95-%%-Band   %5.1f %% .. %5.1f %%" % (100 * lo, 100 * hi))
    print("  = Systeme   %6.0f .. %6.0f" % (lo * pn, hi * pn))
    print("  Punktschaetzer %.0f  <- NICHT in die Zeile schreiben" % (pn * k / max(1, n)))
    print("  URTEIL      %s" % satz)
    return 0


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--tabelle":
        return tabelle(int(sys.argv[2]), int(sys.argv[3]))
    if len(sys.argv) > 1 and sys.argv[1] == "--einzeln":
        return einzeln(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    hist = sys.argv[1] if len(sys.argv) > 1 else "results/reach_history.jsonl"
    rows = []
    try:
        with open(hist) as fh:
            for line in fh:
                line = line.strip()
                if line:
                    try:
                        rows.append(json.loads(line))
                    except Exception:
                        pass
    except FileNotFoundError:
        print("kein Verlauf: %s" % hist)
        return 2

    pools, zaehl = {}, {}
    print("%-20s %-32s %6s %8s  %-19s %-17s %s"
          % ("LABEL", "FLAG", "k/n", "POOL", "95-%-BAND", "= SYSTEME", "URTEIL"))
    print("-" * 134)
    for r in sorted(rows, key=lambda x: x.get("ts", "")):
        k, n, p = r.get("changed", 0), r.get("n", 0), r.get("pool", "")
        if p not in pools:
            pools[p] = pool_n(p)
        pn = pools[p]
        lo, hi, satz = urteil(k, n, pn)
        kurz = satz.split(" (")[0].split(":")[0]
        zaehl[kurz] = zaehl.get(kurz, 0) + 1
        print("%-20s %-32s %6s %8d  %5.1f %% .. %5.1f %%  %6.0f .. %6.0f  %s"
              % (str(r.get("label"))[:20], str(r.get("flag"))[:32],
                 "%d/%d" % (k, n), pn, 100 * lo, 100 * hi, lo * pn, hi * pn, satz))
    print("-" * 134)
    print("Schwellen aus derselben Quelle wie das Tor: Stichprobe >= %d, betroffen >= %.0f"
          % (MIN_LANDING, MIN_AFFECTED))
    for u in sorted(zaehl, key=lambda x: -zaehl[x]):
        print("  %-38s %d" % (u, zaehl[u]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
