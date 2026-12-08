#!/usr/bin/env python
"""SELBSTTEST DREIER TORWACHEN -- jede mit Vorgabe AUS, jede mit GEGENPROBE.

    Eine Wache, von der man nur gesehen hat, dass sie DURCHLAESST, ist nicht geprueft.
    Sie muss auch SPERREN -- und zwar genau dort, wo sie nicht greifen darf.
    (Haltung uebernommen aus `gate_selftest.py`, das dieselbe Regel fuer die alten
    Boeden durchsetzt.  Diese Datei ergaenzt sie, sie ersetzt sie nicht.)

GEPRUEFT WERDEN
  1  LOOP_PROBE_GATE_REPORT        Sperrterm-Ableser auf der Reichweitensonde
  2  LOOP_EYEMM_IGNORE_PARALLELISM `eye_mismatch` nicht auf einer Arbeiterzahl
  3  LOOP_GATE_GOODREG_DENOM_GUARD Wache fuer den wandernden Isomer-Nenner

FUER JEDE WACHE DREI LAGEN, und die dritte ist der eigentliche Test:
  * Vorgabe AUS  -> Verhalten unveraendert
  * Schalter AN  -> greift im vorgesehenen Fall
  * Schalter AN  -> greift NICHT im Fall, den er nicht abdecken darf

⚠️ ES WIRD DIE ECHTE FUNKTION AUS loop.py GERUFEN, nie eine nachgebaute -- ein
   nachgebautes Tor prueft sich selbst.  Dafuer werden echte rows-/Stempeldateien unter
   EINEM Wegwerf-Praefix angelegt und danach entfernt; bestehende Ergebnisse werden NIE
   angefasst.

⚠️ KEIN AUGENLAUF.  Fuer Wache 1 wird `eye_validate` fuer die Dauer des Falls durch eine
   Attrappe ersetzt (die Zeilen liegen dann schon da).  Geprueft wird damit der ABLESER,
   nicht das Auge -- und genau das ist hier die Frage.

Gebrauch:  python harness/torwachen_selbsttest.py
           Rueckgabe 0 = alle Faelle bestanden, 1 = mindestens eine Wache ist ein Loch.
"""
import io
import json
import os
import sys
from contextlib import redirect_stdout
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop as L  # noqa: E402

R = L.RESULTS
PFX = "_torwachen_"
BASE, CAND = PFX + "base", PFX + "cand"

ERGEBNIS = []          # (name, bestanden, warum_nicht)


# ────────────────────────────────────────────────────────────────────────────────
#  Werkzeug
# ────────────────────────────────────────────────────────────────────────────────
def _wegwerf_loeschen():
    """Jeder Fall faengt bei null an.  Ein ueberlebender Zustand aus dem vorigen Fall
    liest sich wie eine frische Messung -- genau die Krankheit, gegen die diese Suite
    gebaut ist, in der Suite selbst (dieselbe Lehre steht in `gate_selftest._purge`)."""
    for f in R.glob("*%s*" % PFX):
        try:
            f.unlink()
        except Exception:
            pass


def _schreibe(label, rows, eyever="AAA", schalter=None, chunks_failed=0, systems_lost=0,
              chunkzahlen=True):
    (R / ("rows_%s.json" % label)).write_text(json.dumps(rows))
    stempel = {"eye_version": eyever}
    if schalter is not None:
        stempel["eye_switches"] = schalter
    if chunkzahlen:
        stempel["eye_chunks"] = 12
        stempel["eye_chunks_failed"] = chunks_failed
        stempel["eye_systems_lost"] = systems_lost
    (R / ("eyever_%s.json" % label)).write_text(json.dumps(stempel))


def _augenzeile(rc, gate=1.0, topo=True, missing=None, theory=None, bvr=None):
    """Die kleinste Zeile, die `per_system_never_worse` gattbar findet.

    ⚠ `manifold_gate` MUSS gesetzt sein -- gattbar ist genau, was dieses Feld traegt.
      (Erste Fassung von `chunkverlust_tor_selbsttest.py` ist genau daran gescheitert.)
    ⚠ `best_valid_rmsd` ist in BEIDEN Armen gleich, damit `_frame_switched` falsch ist:
      sonst entschuldigte bei angeschalteter RAHMENwache deren Zweig (A) und der Test
      saehe die Nennerwache gar nicht.  Hier ist die Rahmenwache ohnehin aus."""
    r = {"refcode": rc, "manifold_gate": gate, "topo_correct_frame": topo,
         "n_frames": 3, "n_isomers_built": 1,
         "best_valid_rmsd": (1.0 if bvr is None else bvr)}
    if missing is not None:
        r["n_isomers_missing"] = missing
    if theory is not None:
        r["n_isomers_theory"] = theory
    return r


def _mit_env(**kv):
    """Setzt/entfernt Umgebungsvariablen und gibt den vorigen Stand zurueck."""
    alt = {}
    for k, v in kv.items():
        alt[k] = os.environ.get(k)
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v
    return alt


def _zurueck(alt):
    for k, v in alt.items():
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v


def pruefe(name, bedingung, warum=""):
    ERGEBNIS.append((name, bool(bedingung), "" if bedingung else warum))


def _nw(base_rows, cand_rows, *, base_stempel=None, cand_stempel=None, env=None):
    """Ein Armpaar anlegen und das ECHTE never-worse darauf rechnen."""
    _wegwerf_loeschen()
    _schreibe(BASE, base_rows, **(base_stempel or {}))
    _schreibe(CAND, cand_rows, **(cand_stempel or {}))
    alt = _mit_env(**(env or {}))
    try:
        with redirect_stdout(io.StringIO()):
            return L.per_system_never_worse(BASE, CAND)
    finally:
        _zurueck(alt)


def _augenstand(nw):
    return (nw and nw.get("eye_mismatch"), nw and nw.get("eyemm_ignored_keys"))


# ════════════════════════════════════════════════════════════════════════════════
#  WACHE 1 -- Sperrterm-Ableser auf der Reichweitensonde
# ════════════════════════════════════════════════════════════════════════════════
def _kaputtes_auge(archive, label):
    raise RuntimeError("Augenlauf absichtlich zerbrochen")


def wache1():
    import inspect

    # ---- 1  VORGABE AUS: die VERDRAHTUNG -- der Aufruf haengt am Schalter -------
    # Bewusst ein STRUKTURtest, und er wird auch so benannt: die Aufrufstelle sitzt in
    # `main()` hinter der Sonde und ist ohne echten Bau nicht erreichbar.  Geprueft
    # wird, dass es GENAU EINE Aufrufstelle gibt und ihr `if` der Schalter ist -- was
    # der Ableser dann druckt, pruefen die Faelle danach.
    zeilen = inspect.getsource(L.main).splitlines()
    idx = [i for i, ln in enumerate(zeilen) if "_probe_gate_report(" in ln]
    davor = "\n".join(zeilen[max(0, idx[0] - 6):idx[0]]) if idx else ""
    pruefe("W1 Vorgabe AUS: genau EINE Aufrufstelle, und sie haengt an LOOP_PROBE_GATE_REPORT",
           len(idx) == 1
           and 'os.environ.get("LOOP_PROBE_GATE_REPORT", "0") == "1"' in davor,
           "Aufrufe=%d davor=%r" % (len(idx), davor[-160:]))
    pruefe("W1 Vorgabe AUS: der Schalter steht per Vorgabe auf 0",
           os.environ.get("LOOP_PROBE_GATE_REPORT", "0") != "1",
           "LOOP_PROBE_GATE_REPORT=%s" % os.environ.get("LOOP_PROBE_GATE_REPORT"))

    # ---- 2  DIE ABLESBARE TERMMENGE (gemessen 02.09., nicht gewaehlt) -----------
    # Praezision 274/274 = 100 %, Trefferquote 3/264 = 1,1 % -- aber NUR fuer die
    # ABSOLUTEN Terme.  Die sieben Netto-Achsen kippen auf 24 Systemen in die falsche
    # Richtung (unioniso10k: voll 3 <= 204 sperrt nicht, auf der Sonde 1 <= 0 sperrt),
    # `build_lost`/`battery_blind` haengen am Zeitlimit.
    terme = set(L._probe_absolute_terme())
    alle = set(L._LG_FORBID_TERMS) | set(L._LG_FORBID_LOSS_TERMS)
    pruefe("W1 Termmenge: aus DERSELBEN Quelle wie das Tor abgeleitet (echte Teilmenge)",
           terme < alle and len(terme) > 0,
           "terme=%d alle=%d" % (len(terme), len(alle)))
    pruefe("W1 GEGENPROBE: KEINE der sieben Netto-Achsen wird abgelesen",
           not (terme & set(L._LG_NETTO_TERMS)),
           "faelschlich drin: %s" % sorted(terme & set(L._LG_NETTO_TERMS)))
    pruefe("W1 GEGENPROBE: build_lost und battery_blind werden NICHT abgelesen",
           not (terme & set(L._PROBE_LAST_TERME)),
           "faelschlich drin: %s" % sorted(terme & set(L._PROBE_LAST_TERME)))
    pruefe("W1 Termmenge: die tragenden absoluten Terme sind DRIN",
           {"n_good_regressions", "isomers_lost", "poly_type_lost",
            "tier2_regressed", "broken_regressed"} <= terme,
           "fehlen: %s" % sorted({"n_good_regressions", "isomers_lost", "poly_type_lost",
                                  "tier2_regressed", "broken_regressed"} - terme))

    # ---- Attrappe fuer das Auge: die Zeilen liegen schon da, es wird NICHT gemessen
    _echt = L.eye_validate
    L.eye_validate = lambda archive, label: {}

    def _ableser(base_rows, cand_rows):
        _wegwerf_loeschen()
        _schreibe("probe_" + BASE, base_rows)
        _schreibe("probe_" + CAND, cand_rows)
        puffer = io.StringIO()
        with redirect_stdout(puffer):
            L._probe_gate_report(BASE, CAND, R / "nichts_off", R / "nichts_on", 24)
        return puffer.getvalue()

    try:
        # ---- 3  SCHALTER AN: ein feuernder ABSOLUTER Term wird BENANNT ----------
        # System A: gueltige Grundlinie, Tor steigt schwer (1,0 -> 40,0) -> das ist
        # `n_good_regressions`, ein absoluter Term.
        # System B verliert gleichzeitig sein gueltiges Frame -> `capability_lost`,
        # eine NETTO-Achse.  Sie darf NICHT im Bericht stehen -- genau der Fall, an
        # dem ein naiver Ableser `unioniso10k` erledigt haette.
        txt = _ableser([_augenzeile("A"), _augenzeile("B")],
                       [_augenzeile("A", gate=40.0), _augenzeile("B", topo=False)])
        pruefe("W1 AN: ein feuernder absoluter Sperrterm wird namentlich gemeldet",
               "n_good_regressions" in txt and "Sperrterm(e) feuern" in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 GEGENPROBE: capability_lost feuert, wird aber NICHT als Befund gemeldet",
               "⛔" in txt and "capability_lost = " not in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 AN: die Richtung steht in der GEDRUCKTEN Zeile (Alarm=Beweis)",
               "EIN GEMELDETER TERM IST EIN BEWEIS, EIN SCHWEIGEN IST KEINER" in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 AN: die ausgelassenen Klassen werden benannt, nicht verschwiegen",
               "BEWUSST NICHT ABGELESEN" in txt and "build_lost" in txt,
               "Ausgabe=%r" % txt[-500:])

        # ---- 4  GEGENPROBE: eine leere Liste ist KEIN Freispruch ----------------
        # Der Fall, den der Ableser nicht abdecken darf: aus "kein Term feuert" darf
        # nie "landefaehig" werden -- die Trefferquote ist 1,1 %.
        txt = _ableser([_augenzeile("A"), _augenzeile("B")],
                       [_augenzeile("A"), _augenzeile("B")])
        pruefe("W1 GEGENPROBE: kein Term feuert -> KEIN Freispruch, die Einordnung steht da",
               "kein abgelesener Sperrterm feuert" in txt
               and "EIN SCHWEIGEN IST KEINER" in txt
               and "1,1 %" in txt
               and "Sperrterm(e) feuern" not in txt,
               "Ausgabe=%r" % txt[-500:])
        pruefe("W1 GEGENPROBE: der Ableser faellt nie ein Verdikt (kein never_worse_ok)",
               "never_worse_ok" not in txt, "Ausgabe=%r" % txt[-500:])

        # ---- 5  GEGENPROBE: REIN ADDITIV -- ein kaputter Ableser stoppt nichts ---
        L.eye_validate = _kaputtes_auge
        puffer = io.StringIO()
        with redirect_stdout(puffer):
            L._probe_gate_report(BASE, CAND, R / "nichts_off", R / "nichts_on", 24)
        txt = puffer.getvalue()
        pruefe("W1 GEGENPROBE: ein Fehler im Ableser wird gefangen, der Lauf geht weiter",
               "nicht moeglich" in txt, "Ausgabe=%r" % txt[-500:])
    finally:
        L.eye_validate = _echt

    # ---- 6  GEGENPROBE: das Landungstor liest DIESELBE Quelle -------------------
    # Eine Sonde mit einer Kopie der Termliste driftet vom Tor weg; genau dagegen ist
    # die Reichweitensonde bei den Landeschwellen schon einmal gebaut worden.
    msrc = inspect.getsource(L.main)
    pruefe("W1 GEGENPROBE: das Landungstor liest die Namen von der Modulebene",
           "_LG_FORBID = _LG_FORBID_TERMS" in msrc
           and "_LG_FORBID_LOSS = _LG_FORBID_LOSS_TERMS" in msrc
           and "_LG_NETTO = _LG_NETTO_TERMS" in msrc,
           "das Tor fuehrt eine eigene Liste")


# ════════════════════════════════════════════════════════════════════════════════
#  WACHE 2 -- eye_mismatch soll nicht auf einer Arbeiterzahl feuern
# ════════════════════════════════════════════════════════════════════════════════
#  Der GEMESSENE Anlass, Zeichen fuer Zeichen aus results/eyever_RVPOLY_{off,on}.json:
#  identische Augenfassung 869a1aa2fa625cd6, zehn identische Augenschalter, und der
#  EINZIGE Unterschied ist `"EYE_PARALLEL": "16"` im OFF-Arm.
SCHALTER_GLEICH = {
    "DELFIN_EYE_COVALENT_BONDS": "1", "DELFIN_EYE_ISOMER_VALID_FRAME": "1",
    "DELFIN_EYE_LONE_PAIR": "1", "DELFIN_EYE_NH_STEREO": "1",
    "DELFIN_EYE_ON_LOCAL_GEOM": "1", "DELFIN_EYE_STEREO_G15": "1",
    "DELFIN_EYE_THEORY_FOLD": "0", "DELFIN_EYE_UNIVERSAL_LOCAL_GEOM": "1",
    "EYE_POLYA_ALL_POLYHEDRA": "0", "EYE_TIMEOUT_FACTOR": "2.5",
}
MIT_PARALLEL = dict(SCHALTER_GLEICH, EYE_PARALLEL="16")

ZEILEN = [_augenzeile("A"), _augenzeile("B")]


def wache2():
    aus = {"LOOP_EYEMM_IGNORE_PARALLELISM": None}
    an = {"LOOP_EYEMM_IGNORE_PARALLELISM": "1"}

    def lauf(sb, sc, env, base_extra=None, cand_extra=None):
        return _nw(ZEILEN, ZEILEN,
                   base_stempel=dict({"schalter": sb}, **(base_extra or {})),
                   cand_stempel=dict({"schalter": sc}, **(cand_extra or {})),
                   env=env)

    # ---- 1  VORGABE AUS: der Belegfall sperrt unveraendert -----------------------
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, aus)
    pruefe("W2 Vorgabe AUS: nur EYE_PARALLEL verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 2  SCHALTER AN: der Belegfall wird uebergangen --------------------------
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, an)
    pruefe("W2 AN: nur EYE_PARALLEL verschieden, beide Stempel 0 tote Chunks -> kein Mismatch",
           nw and nw["eye_mismatch"] is False
           and nw.get("eyemm_ignored_keys") == ["EYE_PARALLEL"],
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 3  GEGENPROBE: EYE_TIMEOUT_FACTOR ist eine URTEILSdifferenz -------------
    # Er entscheidet, WELCHE Systeme fertig werden.  Genau der Fall, den die Wache
    # nicht abdecken darf.
    nw = lauf(dict(SCHALTER_GLEICH, EYE_TIMEOUT_FACTOR="2.5"),
              dict(SCHALTER_GLEICH, EYE_TIMEOUT_FACTOR="3.0"), an)
    pruefe("W2 GEGENPROBE: EYE_TIMEOUT_FACTOR verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 4  GEGENPROBE: EYE_CHUNK_REF_MB (Chunkgeometrie) -----------------------
    nw = lauf(SCHALTER_GLEICH, dict(SCHALTER_GLEICH, EYE_CHUNK_REF_MB="8"), an)
    pruefe("W2 GEGENPROBE: EYE_CHUNK_REF_MB verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 5  GEGENPROBE: EYE_PIN_THREADS (Zahlenbestimmtheit, kein Tempo) --------
    nw = lauf(SCHALTER_GLEICH, dict(SCHALTER_GLEICH, EYE_PIN_THREADS="0"), an)
    pruefe("W2 GEGENPROBE: EYE_PIN_THREADS verschieden -> eye_mismatch bleibt WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 6  GEGENPROBE: ein Augenschalter DANEBEN reicht zum Sperren ------------
    nw = lauf(MIT_PARALLEL, dict(SCHALTER_GLEICH, DELFIN_EYE_DONOR_CUT_COVALENT="1"), an)
    pruefe("W2 GEGENPROBE: EYE_PARALLEL UND ein Augenschalter verschieden -> WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 7  GEGENPROBE: ein TOTER CHUNK verbietet das Uebergehen ----------------
    # Genau die Folge, die EYE_PARALLEL haben KANN: andere Chunkgeometrie, ein Chunk
    # stirbt, Zeilen fehlen.  Wird sie gemeldet, wird nicht ignoriert.
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, an,
              cand_extra={"chunks_failed": 1, "systems_lost": 188})
    pruefe("W2 GEGENPROBE: nur EYE_PARALLEL, aber ein Arm meldet einen toten Chunk -> WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 8  GEGENPROBE: FEHLENDE Chunkzahl ist kein Freispruch ------------------
    nw = lauf(MIT_PARALLEL, SCHALTER_GLEICH, an, cand_extra={"chunkzahlen": False})
    pruefe("W2 GEGENPROBE: Chunkzahlen fehlen im Stempel (alter Lauf) -> WAHR",
           nw and nw["eye_mismatch"] is True and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 9  GEGENPROBE: die AUGENFASSUNG bleibt unangetastet -------------------
    _wegwerf_loeschen()
    _schreibe(BASE, ZEILEN, eyever="AAA", schalter=MIT_PARALLEL)
    _schreibe(CAND, ZEILEN, eyever="BBB", schalter=SCHALTER_GLEICH)
    alt = _mit_env(**an)
    try:
        with redirect_stdout(io.StringIO()):
            nw = L.per_system_never_worse(BASE, CAND)
    finally:
        _zurueck(alt)
    pruefe("W2 GEGENPROBE: verschiedene eye_version -> WAHR, die Wache greift dort nie",
           nw and nw["eye_mismatch"] is True,
           "gelesen=%s" % (_augenstand(nw),))

    # ---- 10 GEGENPROBE: ein Stempel ohne Schalterliste (alter Lauf) -------------
    # Fehlt `eye_switches` in EINEM Stempel, ist der Stand unbekannt; der Fail-safe
    # vom 28.08. bleibt zustaendig und die neue Wache darf gar nichts tun.
    nw = _nw(ZEILEN, ZEILEN, base_stempel={"schalter": MIT_PARALLEL},
             cand_stempel={"schalter": None}, env=an)
    pruefe("W2 GEGENPROBE: ein Stempel ohne eye_switches -> die Wache greift nicht",
           nw and not nw.get("eyemm_ignored_keys"),
           "gelesen=%s" % (_augenstand(nw),))


# ════════════════════════════════════════════════════════════════════════════════
#  WACHE 3 -- der wandernde Nenner
# ════════════════════════════════════════════════════════════════════════════════
#  Spalten: (rc, gate_vorher, gate_nachher, missing_v, missing_n, theory_v, theory_n);
#  daraus faellt alles andere:  rest = dTor - 2*(missing_c - missing_b).
#
#  ⚠️ HERKUNFT, GETRENNT AUSGEWIESEN -- weil sie NICHT einheitlich ist:
#     * TMC222240, TMC208623, TMC162417, TMC129320 tragen die ECHTEN Zeilen aus
#       rows_RVD_donor_aus/-an, Feld fuer Feld abgelesen (der Abschnitt "ECHTE ZEILEN"
#       unten rechnet sie live nach).
#     * TMC130259, TMC137965, TMC145817, TMC126539, TMC147930, TMC211423, TMC085227 tragen die UEBERGEBENEN
#       Restwerte (0,10 · 0,02 · 0,70 · 2,25 · 2,10 bzw. Strafen +5,9 und +5,7) aus
#       einem anderen Armpaar; auf RVD_donor stehen sie auf Delta 0,00.  Die uebrigen
#       Felder sind hier so gewaehlt, dass genau dieser Rest herauskommt -- geprueft
#       wird also die WACHE an diesen Resten, nicht die Herkunft der Zeile.
#       ⇒ DER ABSCHNITT "ECHTE ZEILEN" HAT DAS PAAR GEFUNDEN: `torsff6k_off ->
#         torsff6k_on`.  Dort stehen TMC126539 mit Rest 2,25 und TMC147930 mit 2,10 auf die
#         Stelle genau -- die beiden Grenzfaelle, an denen die Toleranz haengt, sind
#         damit an ECHTEN Zeilen nachgerechnet und nicht nur uebernommen.
#       ⚠ EHRLICH DAZU: TMC130259 (dort 0,13) und TMC145817 (dort -0,09) reproduzieren die
#         uebergebenen 0,10 bzw. 0,70 NICHT, und beide haben in `torsff6k` ein
#         FALLENDES Tor, sind dort also gar keine Regression.  Sie stammen aus einem
#         dritten Paar, das hier nicht liegt.  Fuer die Eichung ist das folgenlos --
#         sie haengt an der Luecke zwischen ~0,7 und ~2,1, und die untere Seite ist
#         durch die vier ECHTEN Nullreste aus RVD_donor belegt.
#     * SANKTAB ist frei erfunden und heisst deshalb nicht wie ein Refcode: es gibt
#       den einen Fall, den keine der beiden Messungen liefert -- gesunkene GEBAUTE
#       Zahl bei gleichzeitig gewachsenem Nenner.
FAELLE = [
    # ENTSCHULDIGEN: Nenner erklaert die Strafe, GEBAUT (theory-missing) nicht gesunken
    ("TMC222240", 21.21, 125.21, 10, 62, 14, 66),   # ECHT: gebaut 4 -> 4, Rest 0,00
    ("TMC208623", 7.17, 31.17, 0, 12, 1, 14),       # ECHT: baut MEHR 1 -> 2, Rest 0,00
    ("TMC162417", 12.31, 32.31, 0, 10, 1, 14),      # ECHT: baut MEHR 1 -> 4, Rest 0,00
    ("TMC129320", 7.64, 23.64, 1, 9, 2, 14),        # ECHT: baut MEHR 1 -> 5, Rest 0,00
    ("TMC130259", 12.00, 30.10, 5, 14, 7, 17),      # Rest 0,10  (uebernommen)
    ("TMC137965", 12.00, 30.02, 5, 14, 7, 18),      # Rest 0,02  (uebernommen)
    ("TMC145817", 12.00, 30.70, 5, 14, 7, 17),      # Rest 0,70  (uebernommen)
]
GEGENPROBEN = [
    # NICHT ENTSCHULDIGEN
    ("TMC126539", 12.00, 32.25, 5, 14, 7, 17),      # Rest 2,25 -- Grenzfall, bewusst Sperrer
    ("TMC147930", 12.00, 32.10, 5, 14, 7, 17),      # Rest 2,10 -- Grenzfall, bewusst Sperrer
    ("TMC211423", 10.00, 15.90, 1, 1, 6, 6),        # missing 1->1, Rest 5,90 = echter Schaden
    ("TMC085227", 10.00, 15.70, 0, 0, 6, 6),        # missing 0->0, Rest 5,70 = echter Schaden
    ("SANKTAB", 10.00, 60.00, 5, 30, 40, 60),    # gebaut 35 -> 30 GESUNKEN trotz Nenner
]


def _w3_zeilen(faelle):
    b, c = [], []
    for rc, gb, gc, mb, mc, tb, tc in faelle:
        b.append(_augenzeile(rc, gate=gb, missing=mb, theory=tb))
        c.append(_augenzeile(rc, gate=gc, missing=mc, theory=tc))
    return b, c


def wache3():
    aus = {"LOOP_GATE_GOODREG_DENOM_GUARD": None, "LOOP_GATE_GOODREG_FRAME_GUARD": None,
           "LOOP_GOODREG_DENOM_TOL": None}
    an = dict(aus, **{"LOOP_GATE_GOODREG_DENOM_GUARD": "1"})

    alle = FAELLE + GEGENPROBEN
    b, c = _w3_zeilen(alle)

    # ---- 1  VORGABE AUS: JEDER Fall bleibt ein good_regression -------------------
    nw = _nw(b, c, env=aus)
    pruefe("W3 Vorgabe AUS: alle %d Faelle sperren weiter, kein Feld gefuellt" % len(alle),
           nw and nw["n_good_regressions"] == len(alle)
           and nw.get("n_good_regressions_denom_excused") == 0
           and nw.get("goodreg_denom_guard") is False
           and not nw.get("goodreg_denom_beleg")
           and not nw.get("goodreg_denom_grund"),
           "n_good_regressions=%s entschuldigt=%s wache=%s"
           % (nw and nw.get("n_good_regressions"),
              nw and nw.get("n_good_regressions_denom_excused"),
              nw and nw.get("goodreg_denom_guard")))

    # ---- 2  SCHALTER AN: genau die Nennerfaelle werden entschuldigt --------------
    nw = _nw(b, c, env=an)
    ent = set(nw.get("goodreg_denom_beleg") or {}) if nw else set()
    soll = {f[0] for f in FAELLE}
    pruefe("W3 AN: die %d Nennerfaelle werden entschuldigt" % len(FAELLE),
           ent == soll, "entschuldigt=%s soll=%s" % (sorted(ent), sorted(soll)))
    pruefe("W3 AN: n_good_regressions faellt auf die %d Gegenproben" % len(GEGENPROBEN),
           nw and nw["n_good_regressions"] == len(GEGENPROBEN),
           "n_good_regressions=%s" % (nw and nw.get("n_good_regressions")))

    # ---- 3  GEGENPROBEN, jede einzeln benannt -----------------------------------
    grund = (nw.get("goodreg_denom_grund") or {}) if nw else {}
    for rc in (f[0] for f in GEGENPROBEN):
        pruefe("W3 GEGENPROBE: %s wird NICHT entschuldigt" % rc,
               rc not in ent and rc in grund,
               "in Beleg=%s Grund=%s" % (rc in ent, grund.get(rc)))
    pruefe("W3 GEGENPROBE: SANKTAB wird mit 'GEBAUT GESUNKEN' begruendet",
           "GEBAUT GESUNKEN" in (grund.get("SANKTAB") or ""),
           "Grund=%s" % grund.get("SANKTAB"))
    for rc in ("TMC211423", "TMC085227", "TMC126539", "TMC147930"):
        pruefe("W3 GEGENPROBE: %s wird mit dem REST begruendet" % rc,
               "REST" in (grund.get(rc) or ""), "Grund=%s" % grund.get(rc))

    # ---- 4  DIE RECHNUNG STIMMT (nachrechenbar, nicht geglaubt) -----------------
    bel = ((nw.get("goodreg_denom_beleg") or {}).get("TMC222240") or {}) if nw else {}
    pruefe("W3 Beleg TMC222240: Tor +104,0 = Nenner 104,0, Rest 0,0, gebaut 4->4",
           abs(bel.get("delta", 0) - 104.0) < 1e-6
           and abs(bel.get("nenner_erklaert", 0) - 104.0) < 1e-6
           and abs(bel.get("rest", 9) - 0.0) < 1e-6
           and bel.get("gebaut") == [4, 4],
           "Beleg=%s" % bel)

    # ---- 5  GEGENPROBE: eine FEHLENDE Zahl spricht nie frei ---------------------
    b2 = [_augenzeile("TMC222240", gate=20.0, missing=10, theory=14)]
    c2 = [_augenzeile("TMC222240", gate=124.0, missing=62)]          # theory FEHLT
    nw2 = _nw(b2, c2, env=an)
    pruefe("W3 GEGENPROBE: n_isomers_theory fehlt in einem Arm -> NICHT entschuldigt",
           nw2 and nw2["n_good_regressions"] == 1
           and not (nw2.get("goodreg_denom_beleg") or {})
           and "FEHLT" in ((nw2.get("goodreg_denom_grund") or {}).get("TMC222240") or ""),
           "n_gr=%s Grund=%s" % (nw2 and nw2.get("n_good_regressions"),
                                 nw2 and (nw2.get("goodreg_denom_grund") or {}).get("TMC222240")))

    b3 = [_augenzeile("TMC222240", gate=20.0, missing=10, theory=14)]
    c3 = [_augenzeile("TMC222240", gate=124.0, theory=66)]           # missing FEHLT
    nw3 = _nw(b3, c3, env=an)
    pruefe("W3 GEGENPROBE: n_isomers_missing fehlt in einem Arm -> NICHT entschuldigt",
           nw3 and nw3["n_good_regressions"] == 1
           and not (nw3.get("goodreg_denom_beleg") or {}),
           "n_gr=%s" % (nw3 and nw3.get("n_good_regressions")))

    # ---- 6  DIE TOLERANZ IST WIRKSAM, nicht dekorativ ---------------------------
    # Bei 2,5 muessen TMC126539 (2,25) und TMC147930 (2,10) hineinfallen -- das ist KEINE
    # Empfehlung, sondern der Beweis, dass wirklich der Rest entscheidet und nicht
    # zufaellig etwas anderes.  SANKTAB, TMC211423 und TMC085227 bleiben auch dann draussen.
    nw4 = _nw(b, c, env=dict(an, LOOP_GOODREG_DENOM_TOL="2.5"))
    ent4 = set(nw4.get("goodreg_denom_beleg") or {}) if nw4 else set()
    pruefe("W3 Toleranz: mit 2,5 fallen TMC126539 und TMC147930 hinein, die drei anderen NICHT",
           {"TMC126539", "TMC147930"} <= ent4 and "SANKTAB" not in ent4
           and "TMC211423" not in ent4 and "TMC085227" not in ent4,
           "entschuldigt=%s" % sorted(ent4))

    # ---- 7  GEGENPROBE: ein ruhiges System wird gar nicht angefasst -------------
    b5 = b + [_augenzeile("RUHIG", gate=10.0, missing=1, theory=5)]
    c5 = c + [_augenzeile("RUHIG", gate=10.5, missing=1, theory=5)]
    nw5 = _nw(b5, c5, env=an)
    pruefe("W3 GEGENPROBE: ein ruhiges System (Delta 0,5) taucht in keiner Liste auf",
           nw5 and "RUHIG" not in (nw5.get("goodreg_denom_beleg") or {})
           and "RUHIG" not in (nw5.get("goodreg_denom_grund") or {}),
           "Beleg/Grund enthalten RUHIG")

    # ---- 8  GEGENPROBE: die Wache beruehrt KEIN anderes Tor ---------------------
    # `capability_lost` ist der harte Boden.  Er darf sich durch die Nennerwache nicht
    # um ein Jota bewegen -- weder an noch aus.
    b6 = b + [_augenzeile("KAPUTT", gate=10.0, topo=True, missing=1, theory=5)]
    c6 = c + [_augenzeile("KAPUTT", gate=99.0, topo=False, missing=1, theory=5)]
    nw6a = _nw(b6, c6, env=aus)
    nw6b = _nw(b6, c6, env=an)
    pruefe("W3 GEGENPROBE: capability_lost ist mit und ohne Wache identisch",
           nw6a and nw6b and nw6a["capability_lost"] == nw6b["capability_lost"] == 1,
           "aus=%s an=%s" % (nw6a and nw6a.get("capability_lost"),
                             nw6b and nw6b.get("capability_lost")))


# ════════════════════════════════════════════════════════════════════════════════
#  DIE ZWEITE MESSUNG: gegen ECHTE Zeilen, wenn sie dastehen
# ════════════════════════════════════════════════════════════════════════════════
#  ⚠️ WELCHES PAAR ZU WELCHEM SYSTEM GEHOERT, IST SELBST EIN BEFUND.  Erste Fassung
#     dieser Datei behauptete, ALLE zwoelf Zahlen kaemen aus `RVD_donor` -- der Abschnitt
#     unten hat das widerlegt: dort haben nur TMC222240, TMC208623, TMC162417 und TMC129320 eine
#     Bewegung, die uebrigen stehen auf Delta 0,00.  Sie gehoeren zu einem anderen Paar.
#     Deshalb sucht dieser Abschnitt jedes System in MEHREREN Paaren und schreibt dazu,
#     WO es gefunden wurde.  Eine Zahl ohne ihre Herkunft ist keine Messung.
ECHTE_PAARE = (("RVD_donor_aus", "RVD_donor_an"),
               ("torsff6k_off", "torsff6k_on"),
               ("RVTORS_off", "RVTORS_on"))


def echte_zeilen():
    """EIN INSTRUMENT OHNE ZWEITES SAGT NICHTS.  Die Faelle oben sind nachgebaute Zeilen
    mit gemessenen Groessen; hier laeuft dieselbe Rechnung ueber ECHTE Zeilen.  Fehlen
    die Dateien, wird der Abschnitt uebersprungen und das GESAGT -- ein stumm
    ausgelassener Test ist ein bestandener, den es nie gab."""
    tol = float(os.environ.get("LOOP_GOODREG_DENOM_TOL", "1.0"))
    paare = []
    for bl, cl in ECHTE_PAARE:
        bp, cp = R / ("rows_%s.json" % bl), R / ("rows_%s.json" % cl)
        if bp.exists() and cp.exists():
            paare.append((bl, cl,
                          {r["refcode"]: r for r in json.load(open(bp))
                           if r.get("manifold_gate") is not None},
                          {r["refcode"]: r for r in json.load(open(cp))
                           if r.get("manifold_gate") is not None}))
        else:
            print("  (Paar %s -> %s liegt nicht vor)" % (bl, cl))
    if not paare:
        print("  (uebersprungen: kein Armpaar auf der Platte)")
        return
    print("  %-9s %8s %8s | %6s %6s | %5s %5s | %7s  %-16s %s"
          % ("rc", "delta", "nenner", "miss_b", "miss_c", "geb_b", "geb_c",
             "rest", "Wache", "Paar"))
    interessant = [f[0] for f in FAELLE] + [f[0] for f in GEGENPROBEN]
    bewegt = 0
    for rc in interessant:
        # Das Paar mit der GROESSTEN Bewegung ist das, aus dem die Zahl stammt.
        besser = None
        for bl, cl, B, C in paare:
            b, c = B.get(rc), C.get(rc)
            if not b or not c:
                continue
            gb, gc = b.get("manifold_gate"), c.get("manifold_gate")
            mb, mc = b.get("n_isomers_missing"), c.get("n_isomers_missing")
            tb, tc = b.get("n_isomers_theory"), c.get("n_isomers_theory")
            if None in (gb, gc, mb, mc, tb, tc):
                continue
            d = float(gc) - float(gb)
            if besser is None or abs(d) > abs(besser[0]):
                besser = (d, mb, mc, tb, tc, "%s->%s" % (bl, cl))
        if besser is None:
            print("  %-9s nicht gattbar in einem der vorliegenden Paare" % rc)
            continue
        d, mb, mc, tb, tc, wo = besser
        nenner = 2.0 * (mc - mb)
        rest = d - nenner
        if abs(d) < 1e-9:
            print("  %-9s %8.2f %8s | %6d %6d | %5d %5d | %7s  %-16s %s"
                  % (rc, d, "-", mb, mc, tb - mb, tc - mc, "-",
                     "keine Bewegung", wo))
            continue
        bewegt += 1
        urteil = ("GEBAUT GESUNKEN" if (tc - mc) < (tb - mb)
                  else ("entschuldigt" if rest <= tol else "REST zu gross"))
        print("  %-9s %8.2f %8.2f | %6d %6d | %5d %5d | %7.2f  %-16s %s"
              % (rc, d, nenner, mb, mc, tb - mb, tc - mc, rest, urteil, wo))
    print("  -> %d von %d benannten Systemen bewegen sich in einem vorliegenden Paar."
          % (bewegt, len(interessant)))
    print("     Die uebrigen stammen aus einem Paar, das hier nicht liegt -- ihre Reste "
          "sind UEBERNOMMENE Messungen, keine hier nachgerechneten.")
    # ---- UND JETZT ALS PRUEFUNG, nicht als Ausdruck ----------------------------
    # Ein Abschnitt, der nur druckt, faellt nie auf.  Die Faelle, die eine echte
    # Zeile hergibt, werden deshalb GEPRUEFT -- und wenn die Datei fehlt, wird der
    # Fall als "uebersprungen" verbucht statt stumm als bestanden.
    _echt_pruefen(paare, tol)


def _echt_pruefen(paare, tol):
    def _hole(bl, cl, rc):
        for _bl, _cl, B, C in paare:
            if (_bl, _cl) != (bl, cl):
                continue
            b, c = B.get(rc), C.get(rc)
            if not b or not c:
                return None
            gb, gc = b.get("manifold_gate"), c.get("manifold_gate")
            mb, mc = b.get("n_isomers_missing"), c.get("n_isomers_missing")
            tb, tc = b.get("n_isomers_theory"), c.get("n_isomers_theory")
            if None in (gb, gc, mb, mc, tb, tc):
                return None
            d = float(gc) - float(gb)
            return {"delta": d, "rest": d - 2.0 * (mc - mb),
                    "geb_b": tb - mb, "geb_c": tc - mc}
        return None

    # (1) DER BELEGFALL, Feld fuer Feld aus echten Zeilen.
    k = _hole("RVD_donor_aus", "RVD_donor_an", "TMC222240")
    if k is None:
        pruefe("ECHT: TMC222240 nachgerechnet (uebersprungen, Zeilen fehlen)", False,
               "rows_RVD_donor_{aus,an}.json nicht lesbar -- kein stiller Freispruch")
    else:
        pruefe("ECHT TMC222240: Tor +104,00, Rest 0,00, GEBAUT 4 -> 4 (unveraendert)",
               abs(k["delta"] - 104.0) < 0.01 and abs(k["rest"]) < 0.01
               and k["geb_b"] == 4 and k["geb_c"] == 4, "gemessen=%s" % k)

    # (2) DIE BEIDEN GRENZFAELLE, an denen die Toleranz haengt.
    for rc, soll in (("TMC126539", 2.25), ("TMC147930", 2.10)):
        g = _hole("torsff6k_off", "torsff6k_on", rc)
        if g is None:
            pruefe("ECHT: %s nachgerechnet (uebersprungen, Zeilen fehlen)" % rc, False,
                   "rows_torsff6k_{off,on}.json nicht lesbar -- kein stiller Freispruch")
            continue
        pruefe("ECHT %s: Rest %.2f an echten Zeilen, mit Toleranz %.2f SPERRER"
               % (rc, soll, tol),
               abs(g["rest"] - soll) < 0.01 and g["rest"] > tol, "gemessen=%s" % g)

    # (3) EIN ECHTER FALL VON GESUNKENER GEBAUTER ZAHL -- die Bedingung (b) an Daten.
    x = _hole("torsff6k_off", "torsff6k_on", "TMC137965")
    if x is None:
        pruefe("ECHT: TMC137965 nachgerechnet (uebersprungen, Zeilen fehlen)", False,
               "rows_torsff6k_{off,on}.json nicht lesbar -- kein stiller Freispruch")
    else:
        pruefe("ECHT TMC137965: GEBAUT %d -> %d gesunken -- Bedingung (b) hat echte Faelle"
               % (x["geb_b"], x["geb_c"]), x["geb_c"] < x["geb_b"], "gemessen=%s" % x)


def main():
    print("SELBSTTEST DREIER TORWACHEN -- Vorgabe AUS, Schalter AN, GEGENPROBE")
    print()
    try:
        wache1()
        wache2()
        wache3()
    finally:
        _wegwerf_loeschen()
    # Das zweite Instrument laeuft VOR der Bilanz -- es traegt eigene Pruefungen bei,
    # und eine Bilanz, die vor den letzten Faellen gedruckt wird, zaehlt sie nicht mit.
    print("ECHTE ZEILEN (zweites Instrument):")
    echte_zeilen()
    print()
    fehler = [t for t in ERGEBNIS if not t[1]]
    for name, ok, warum in ERGEBNIS:
        print("  %s  %s%s" % ("OK  " if ok else "FEHL", name,
                              ("\n        <- " + warum) if warum else ""))
    print()
    print("%d von %d Faellen bestanden." % (len(ERGEBNIS) - len(fehler), len(ERGEBNIS)))
    if fehler:
        print("⛔ %d Fall/Faelle NICHT bestanden -- mindestens eine Wache ist ein Loch."
              % len(fehler))
        return 1
    print("✅ alle Faelle bestanden, Gegenproben eingeschlossen.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
