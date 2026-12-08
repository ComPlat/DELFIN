#!/usr/bin/env python
"""DAS HEUTIGE LANDETOR UEBER ALLE GESPEICHERTEN VERDIKTE.

ANLASS (Nutzer, 04.09.2026): *"man kann ja alle dann nochmal durch das neue Tor
lassen wenn es dann passt?"* -- und die Bedingung, die er gleich mitgab:
**ALLE werden neu gerechnet und ALLE Ergebnisse berichtet, auch die, die dabei
SCHLECHTER werden.**  Ein Werkzeug, das nur die Aufsteiger zeigt, waere genau
die Schoenfaerberei, die hier verboten ist.

WELCHE LUECKE DAS SCHLIESST.  `landeabstand_zensus.py` sagt ueber sich selbst:
    "Sie liest die Verdikte, WIE SIE GESCHRIEBEN WURDEN.  Viele stammen von
     einem aelteren Instrument."
Genau das steht hier nicht mehr an.  Das Tor hat sich seit dem 04.08. sechsmal
geaendert (Netto-Achsen, `_nd_base`, der gezaehmte `absolute_not_improved`, der
Kontrollarm des historischen Bodens, `n_intersection` statt `affected`,
`LOOP_HISTORIC_MIN_N`) -- jedes gespeicherte Urteil traegt das Tor SEINES Tages.

⛔ KEINE ZWEITE WAHRHEIT.  Die Feuerregel wird NICHT nachgebaut, sie wird
   importiert: `loop.lg_feuert`, `loop._LG_FORBID_TERMS`,
   `loop._LG_FORBID_LOSS_TERMS`, `loop._LG_HIST_FORBID_TERMS` und der
   never-worse-Rechner `loop.per_system_never_worse` selbst.  Deshalb wurden
   `lg_feuert` und `_LG_HIST_FORBID_TERMS` am 05.09. auf Modulebene gehoben --
   sie waren verschachtelt und damit von aussen unerreichbar.  Dieses Projekt
   ist an nachgebauten Zweitfassungen schon dreimal gestolpert (0,65 gegen 0,70
   beim Ligandenstoss, zwei Mehrframe-Leser, sechs Kovalenzradien fuer Eisen).

WAS SICH TROTZDEM NICHT IMPORTIEREN LAESST: die ZUSAMMENSETZUNG.  Sie steht
inline in `loop.main()` (:6952, :6956, :7012, :7050, :7057, :7133, :7248,
:7257, :7306) und ist hier Zeile fuer Zeile nachgezogen -- die einzige Stelle
dieses Werkzeugs, die abgeschrieben ist.  `--selbsttest` prueft sie gegen ein
gespeichertes Verdikt, dessen Tor von derselben Fassung geschrieben wurde.

ZWEI QUELLEN, STRENG GETRENNT AUSGEWIESEN
    GESPEICHERT  die `never_worse`-Zahlen aus dem Verdikt.  Sie stammen vom
                 Rechner UND vom AUGE ihres Tages -- nur die FEUERREGEL wird
                 erneuert, nicht die Messung.  Fuer alle 683 verfuegbar.
    FRISCH       `per_system_never_worse` laeuft neu ueber die vorhandenen
                 `rows_<label>_{off,on}.json`.  Das erneuert den Rechner (also
                 z.B. die Determinismus-Ausnahme `_nd_base`), NICHT das Auge --
                 dafuer braucht es `--revalidate`.  Nur dort moeglich, wo beide
                 Armdateien noch auf der Platte liegen.

⚠️ WAS AUCH FRISCH NICHT ERNEUERT WIRD, und das entscheidet mit:
    `absolute_on_affected` (cleaner, hard_frame_frac_delta,
    existing_frames_proven_intact) kommt IMMER aus dem gespeicherten Verdikt --
    es wird ueber die ARCHIVE gerechnet, nicht ueber die Zeilen.
    Fehlt der Block, ist das Urteil UNGUELTIG (`absolute_unmessbar`), nie
    "bestanden".  Dieselbe Regel wie ueberall in diesem Tor.
⚠️ `control_values: null` ist zweideutig -- entweder der Kontrollarm war nicht
    rechenbar, oder das Verdikt ist AELTER als die Kontrollarm-Regel (23.08.).
    Beides bekommt hier die STRENGE, absolute Lesart.  Fail-safe: das kann eine
    Landung verhindern, nie eine erfinden.  `--frisch` loest die Zweideutigkeit
    auf, wo die Referenzzeilen noch da sind.

Gebrauch:
    python harness/regate.py                 # alle, nur gespeicherte Zahlen
    python harness/regate.py --frisch        # zusaetzlich neu rechnen, wo Zeilen da sind
    python harness/regate.py --selbsttest    # Zusammensetzung gegen ein frisches Verdikt
    python harness/regate.py --label X       # nur ein Verdikt, ausfuehrlich
"""
import argparse
import collections
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop                                                          # noqa: E402

RES = loop.RESULTS
_HIST_UEBER = []          # von --hist-ref gesetzt, sonst die Referenzen des Verdikts


def schranken():
    """Die drei Zahlen des Tors, aus DERSELBEN Umgebung mit DENSELBEN Vorgaben
    wie `loop.main()` (:7160, :7198, :7108).  Sie stehen dort als Literale im
    Rumpf und lassen sich nicht importieren; `--selbsttest` faengt eine
    Abweichung, indem er ein frisches Verdikt nachrechnet."""
    return {"min_sample": int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000")),
            "min_affected": int(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100")),
            "hist_min_n": int(os.environ.get("LOOP_HISTORIC_MIN_N", "100"))}


def historischer_block(eintraege, hist_min_n):
    """loop.py:7050 / :7057 / :7085-7133, Regel fuer Regel."""
    if not eintraege:
        return ["historic_ref_not_set"]
    block = []
    frisch = []                    # Eintraege mit HIER neu gerechnetem `blocked_by`
    for e in eintraege:
        r = e.get("ref")
        if not e.get("measured"):
            block.append(f"historic_unmeasurable[{r}]")
            # D2b: alte Verdikte fuehren `rows_vorhanden` nicht -- dann hier nachsehen.
            # Existiert die Referenzdatei, war die Schnittmenge leer (und nicht die
            # Referenz ungelesen); nur der erste Fall darf unter den Erlass fallen.
            _e0 = dict(e)
            if "rows_vorhanden" not in _e0:
                _e0["rows_vorhanden"] = (Path(loop.RESULTS)/f"rows_{r}.json").exists()
            frisch.append(_e0)
            continue
        v = e.get("values") or {}
        cv = e.get("control_values")
        if cv is None:
            hb = [k for k in loop._LG_HIST_FORBID_TERMS if (v.get(k) or 0)]
        else:
            hb = [k for k in loop._LG_HIST_FORBID_TERMS
                  if (v.get(k) or 0) > (cv.get(k) or 0)]
        if int(e.get("n_intersection") or 0) < hist_min_n:
            hb = ["insufficient"]
        # D2 (07.09.2026): der Erlass muss auf dem HIER gerechneten Sperrstand fussen,
        # nicht auf dem gespeicherten -- sonst truege ein Boden das Urteil, den regate
        # selbst sperrt.  Die Entscheidung selbst faellt in loop.lg_boden_erlass, damit
        # es EINE Regel bleibt und nicht zwei Leser mit zwei Wahrheiten.
        _e2 = dict(e)
        _e2["blocked_by"] = hb
        frisch.append(_e2)
        block += [f"historic_{k}[{r}]" for k in hb]
    _erlass = loop.lg_boden_erlass(frisch, hist_min_n)
    if _erlass:
        _weg = ({f"historic_insufficient[{r}]" for r in _erlass}
                | {f"historic_unmeasurable[{r}]" for r in _erlass})
        block = [t for t in block if t not in _weg]
    return block


def tor(nw, absout, hist_eintraege, sample, sch):
    """Die Zusammensetzung des Landetors, nachgezogen aus `loop.main()`.

    Rueckgabe: (blocked_by, ok, teile).  `ok` ist Zeichen fuer Zeichen die
    Formel von loop.py:7306 -- (verbessert ODER Bestand beweisbar unangetastet)
    UND kein Sperrterm ausser dem erlassenen `absolute_not_improved`."""
    nw = nw or {}
    block = [k for k in (loop._LG_FORBID_TERMS + loop._LG_FORBID_LOSS_TERMS)
             if loop.lg_feuert(nw, k)]                               # :6952
    if nw.get("quality_agg_regressed"):                              # :6956
        block.append("quality_agg_regressed")

    if not isinstance(absout, dict):
        improves, intact = False, None
        block.append("absolute_unmessbar")
    else:
        improves = (bool(absout.get("cleaner"))
                    or (absout.get("hard_frame_frac_delta") == 0))   # :7010
        intact = (absout.get("added") or {}).get("existing_frames_proven_intact")
    if not improves and intact is not True:                          # :7012
        block.append("absolute_not_improved")

    block += historischer_block(hist_eintraege, sch["hist_min_n"])

    if not isinstance(sample, dict):
        block.append("sample_unmessbar")
        n_comp = n_judged = 0
    else:
        n_comp = int(sample.get("n_compared") or 0)
        # :7226 -- geurteilt wird die SCHNITTMENGE, nicht `affected`.
        n_judged = int(nw.get("n_intersection")
                       or sample.get("n_intersection") or 0)
        n_aff = int(sample.get("n_affected") or 0)
        if n_judged < sch["min_affected"]:                           # :7248
            block.append(
                f"affected_below_{sch['min_affected']}[n={n_judged}_von_{n_aff}]")
        if n_comp < sch["min_sample"]:                               # :7257
            block.append(f"sample_below_{sch['min_sample']}[n={n_comp}]")

    ok = bool((improves or intact is True)
              and not [k for k in block if k != "absolute_not_improved"])  # :7306
    return block, ok, {"improves_absolute": improves,
                       "stock_proven_intact": (intact is True),
                       "n_compared": n_comp, "n_judged": n_judged}


def hist_aus_verdikt(lg):
    """Die per-Referenz-Eintraege, wie sie gespeichert sind."""
    hf = (lg or {}).get("historic_floor")
    if not isinstance(hf, dict):
        return []
    return [e for e in (hf.get("per_ref") or []) if isinstance(e, dict)]


def hist_frisch(refs, off_lbl, on_lbl):
    """Den historischen Boden NEU rechnen -- inklusive Kontrollarm (:7080)."""
    eintr = []
    for r in refs:
        try:
            nwh = loop.per_system_never_worse(r, on_lbl)
        except Exception:
            nwh = None
        if nwh is None:
            eintr.append({"ref": r, "measured": False})
            continue
        try:
            nwc = loop.per_system_never_worse(r, off_lbl)
        except Exception:
            nwc = None
        eintr.append({"ref": r, "measured": True,
                      "n_intersection": nwh.get("n_intersection"),
                      "values": {k: nwh.get(k) for k in loop._LG_HIST_FORBID_TERMS},
                      "control_values": ({k: nwc.get(k)
                                          for k in loop._LG_HIST_FORBID_TERMS}
                                         if nwc is not None else None)})
    return eintr


def sachlich(term):
    """FORMAL heisst: mit mehr Evidenz zu heilen, nicht mit besserer Konstruktion.
    Dieselbe Zweiteilung wie in `landeabstand_zensus.py` (28.08.)."""
    return not (term.startswith("sample_below_") or term.startswith("affected_below_")
                or term.startswith("historic_ref_not_set")
                or term.startswith("historic_unmeasurable")
                or term.startswith("historic_insufficient")
                or term in ("absolute_unmessbar", "sample_unmessbar",
                            "absolute_not_improved"))


def _sperrsysteme(nw, block):
    """Je Sperrterm die Refcodes, die ihn tragen -- aus `<term>_refs`.

    Formale Blocker (Stichprobe, historischer Boden) haben keine Refliste; sie
    erscheinen mit `None`, nicht mit einer leeren Liste.  Eine leere Liste hiesse
    "gemessen und niemand", `None` heisst "diese Frage stellt sich hier nicht"."""
    aus = {}
    for k in block:
        st = k.split("[")[0]
        roh = nw.get(f"{st}_refs")
        if roh is None:
            aus[k] = None
            continue
        rcs = []
        for e in roh:
            rc = e.get("rc") if isinstance(e, dict) else e
            if isinstance(rc, str):
                rcs.append(rc)
        aus[k] = sorted(set(rcs))
    return aus


def ein_verdikt(pfad, sch, frisch):
    lab = pfad.name[len("verdict_"):-len(".json")]
    try:
        d = json.loads(pfad.read_text())
    except Exception as e:
        return {"label": lab, "fehler": f"unlesbar: {e}"}
    lg = d.get("landing_gate") if isinstance(d.get("landing_gate"), dict) else {}
    absout = d.get("absolute_on_affected")
    sample = lg.get("sample")
    hist_gesp = hist_aus_verdikt(lg)

    b_g, ok_g, t_g = tor(d.get("never_worse"), absout, hist_gesp, sample, sch)
    # ⚠️ EIN FEHLENDES TOR IST KEIN BESTANDENES TOR -- und auch kein verschlechtertes.
    #   565 der 683 Verdikte sind AELTER als das Landetor (04.08.2026); ihr
    #   `landing_gate` fehlt ganz.  Wer ihre leere Blockerliste gegen die heutige
    #   haelt, liest ein `null -> Wert` als Verschlechterung -- genau der Fehler,
    #   der mir am 04.09. an `donor-h-clus` unterlaufen ist (194 von 200 "Wirkung",
    #   in Wahrheit 0 von 200: ein Schaltvorgang, kein Effekt).  Deshalb eine
    #   EIGENE Klasse, nicht eine Zeile im Vergleich.
    erg = {"label": lab,
           "hatte_tor": bool(lg) and ("blocked_by" in lg),
           "ok_gespeichert_damals": bool(lg.get("ok")),
           "blocked_by_damals": list(lg.get("blocked_by") or []),
           "ok_heute_gespeicherte_zahlen": ok_g,
           "blocked_by_heute_gespeicherte_zahlen": b_g,
           "teile_gespeichert": t_g,
           "quelle_frisch": None}

    if frisch:
        off_lbl, on_lbl = f"{lab}_off", f"{lab}_on"
        if (RES / f"rows_{off_lbl}.json").exists() and (RES / f"rows_{on_lbl}.json").exists():
            try:
                nw_f = loop.per_system_never_worse(off_lbl, on_lbl)
            except Exception as e:
                nw_f = None
                erg["frisch_fehler"] = str(e)
            if nw_f is not None:
                # --hist-ref: den Boden gegen eine ANDERE Referenz rechnen, ohne Neubau.
                # Ein Boden mit n_intersection 5 sagt nichts ueber den Hebel, nur ueber die
                # Referenz (Lehre 27.08.).  Ob eine zweite Referenz ihn traegt, ist eine
                # Frage an vorhandene Zeilen -- keine Messung, die einen Lauf kostet.
                refs = (_HIST_UEBER if _HIST_UEBER
                        else [e.get("ref") for e in hist_gesp if e.get("ref")])
                hist_f = hist_frisch(refs, off_lbl, on_lbl) if refs else []
                b_f, ok_f, t_f = tor(nw_f, absout, hist_f, sample, sch)
                erg.update({"quelle_frisch": "rows",
                            "ok_heute_frisch": ok_f,
                            "blocked_by_heute_frisch": b_f,
                            "teile_frisch": t_f,
                            "historischer_boden_frisch": hist_f,
                            # ⚠️ NICHT DIE ZAHL, DIE SYSTEME.  "poly_cshm_regressed = 1"
                            #    sagt nicht, WELCHES System sperrt -- und genau das
                            #    entscheidet, ob ein Blocker ein Bauschaden oder ein
                            #    Instrumentenartefakt ist (pairgate6k hing an EINEM
                            #    nichtdeterministischen System).  Jeder Term traegt seine
                            #    `<term>_refs`-Liste; hier wird sie mitgeschrieben.
                            "sperrsysteme": _sperrsysteme(nw_f, b_f),
                            "never_worse_ok_frisch": nw_f.get("never_worse_ok")})
            else:
                erg["quelle_frisch"] = "rows_unlesbar"
        else:
            erg["quelle_frisch"] = "keine_rows"
    return erg


def bericht(erg, sch, frisch, aus):
    zeilen = []
    P = zeilen.append
    P("=" * 78)
    P("DAS HEUTIGE LANDETOR UEBER ALLE GESPEICHERTEN VERDIKTE")
    P(f"  Zeit: {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
    P(f"  Schranken: n_compared >= {sch['min_sample']} · n_intersection >= "
      f"{sch['min_affected']} · historischer Boden n >= {sch['hist_min_n']}")
    P(f"  Verdikte gelesen: {len(erg)}")
    P("=" * 78)

    lesbar = [e for e in erg if "fehler" not in e]
    P(f"unlesbar: {len(erg) - len(lesbar)}")

    # ⚠️ ZWEI KLASSEN, STRENG GETRENNT.  Nur wer DAMALS ein Landetor hatte, kann
    #    heute besser oder schlechter dastehen.  Der Rest wird zum ERSTEN MAL
    #    geurteilt -- eine Messung, keine Aenderung.
    mit_tor = [e for e in lesbar if e.get("hatte_tor")]
    ohne_tor = [e for e in lesbar if not e.get("hatte_tor")]
    damals = sum(1 for e in mit_tor if e["ok_gespeichert_damals"])
    heute = sum(1 for e in lesbar if e["ok_heute_gespeicherte_zahlen"])
    heute_mit = sum(1 for e in mit_tor if e["ok_heute_gespeicherte_zahlen"])
    P("")
    P("── (1) DAS URTEIL, GESPEICHERTE ZAHLEN + HEUTIGE REGEL ──────────────────")
    P(f"  Verdikte MIT gespeichertem Landetor : {len(mit_tor)}   (vergleichbar)")
    P(f"  Verdikte OHNE Landetor              : {len(ohne_tor)}   (aelter als das")
    P("                                        Tor, 04.08.2026 -- ERSTMESSUNG,")
    P("                                        keine Verschlechterung)")
    P(f"  landete DAMALS (von den {len(mit_tor)} vergleichbaren)  : {damals}")
    P(f"  landet HEUTE   (von den {len(mit_tor)} vergleichbaren)  : {heute_mit}")
    P(f"  landet HEUTE   (ueber ALLE {len(lesbar)})              : {heute}")

    # ⚠️ DREI ARTEFAKTE, DIE SICH WIE VERSCHLECHTERUNG LESEN -- alle drei beim
    #    ersten Lauf dieses Werkzeugs aufgetreten und hier ausgeschlossen:
    #    (a) UMBENANNT.  `affected_below_100[n=9]` heisst seit dem 26.08.
    #        `affected_below_100[n=9_von_9]`.  Derselbe Sperrgrund, anderer Text.
    #        ⇒ verglichen wird der STAMM vor der Klammer, die Klammer nur berichtet.
    #    (b) NICHT RECHENBAR.  `absolute_unmessbar` / `sample_unmessbar` heissen
    #        "die Datei traegt den Block nicht", nicht "der Lauf ist schlechter".
    #        ⇒ eigene Klasse, nie in `schlechter`.
    #    (c) EIN FEHLENDES TOR (oben, `hatte_tor`).
    #    Ohne (a)+(b) meldete der erste Lauf 75 Verschlechterungen; echt sind es
    #    weniger.  Genau die Fehlerklasse vom 04.09.: ein Schaltvorgang, der sich
    #    wie ein Effekt liest.
    def _stamm(k):
        return k.split("[")[0]

    UNMESSBAR = {"absolute_unmessbar", "sample_unmessbar"}
    besser, schlechter, gleich, unrechenbar = [], [], [], []
    for e in mit_tor:
        a = {_stamm(k) for k in e["blocked_by_damals"]}
        b = {_stamm(k) for k in e["blocked_by_heute_gespeicherte_zahlen"]}
        e["_neu"] = sorted(b - a - UNMESSBAR)
        e["_weg"] = sorted(a - b)
        e["_unmess"] = sorted((b & UNMESSBAR) - a)
        if e["_neu"]:
            schlechter.append(e)
        elif e["_weg"]:
            besser.append(e)
        elif e["_unmess"]:
            unrechenbar.append(e)
        else:
            gleich.append(e)
    P(f"  Blockerliste WENIGER geworden : {len(besser)}")
    P(f"  Blockerliste MEHR geworden    : {len(schlechter)}   <- die, die dabei "
      f"schlechter dastehen")
    P(f"  unveraendert                  : {len(gleich)}")
    P(f"  aus der Datei nicht rechenbar : {len(unrechenbar)}   (alter Verdiktaufbau,")
    P("                                   kein Urteil ueber die Konstruktion)")

    if besser:
        P("")
        P("  ✅ WENIGER BLOCKER, jeder einzeln:")
        for e in sorted(besser, key=lambda x: x["label"]):
            P(f"     {e['label']:<34} - {', '.join(e['_weg'])}"
              + (f"   (nicht rechenbar: {', '.join(e['_unmess'])})"
                 if e["_unmess"] else ""))

    if schlechter:
        P("")
        P("  ⚠️ SCHLECHTER GEWORDEN, jeder einzeln (Nutzerbedingung 04.09.):")
        for e in sorted(schlechter, key=lambda x: x["label"]):
            P(f"     {e['label']:<34} + {', '.join(e['_neu'])}"
              + (f"   (dafuer weg: {', '.join(e['_weg'])})" if e["_weg"] else "")
              + (f"   (nicht rechenbar: {', '.join(e['_unmess'])})"
                 if e["_unmess"] else ""))
    P("")
    P("── (2) WAS HEUTE NOCH SPERRT ────────────────────────────────────────────")
    zaehl = collections.Counter()
    for e in lesbar:
        for k in e["blocked_by_heute_gespeicherte_zahlen"]:
            zaehl[k.split("[")[0]] += 1
    for k, n in zaehl.most_common(30):
        P(f"     {n:>4}  {k}")

    P("")
    P("── (3) DIE NAECHSTEN AN DER LANDUNG ─────────────────────────────────────")
    P("     SACHLICHE Blocker = Konstruktion/Qualitaet.  FORMALE = zu wenig")
    P("     Evidenz; die heilt ein groesserer Pool, nicht ein besserer Bau.")
    # ⛔ EINE NULL OHNE EVIDENZ IST KEINE NAEHE.  Der erste Lauf setzte
    #    `carbonylCO` mit n_verglichen=0 an die Spitze -- ein Lauf, der nichts
    #    gemessen hat, hat auch nichts zu verlieren.  Dieselbe Lehre wie am
    #    28.08. in `landeabstand_zensus.py`, nur schaerfer: gerankt wird NUR,
    #    wer die Breitenschranke des Tors selbst erfuellt.
    breit = [e for e in lesbar
             if e["teile_gespeichert"]["n_compared"] >= sch["min_sample"]]
    P(f"     Verdikte mit landefaehiger BREITE (n_verglichen >= "
      f"{sch['min_sample']}): {len(breit)} von {len(lesbar)}")
    rang = []
    for e in breit:
        b = e["blocked_by_heute_gespeicherte_zahlen"]
        s = [k for k in b if sachlich(k)]
        f = [k for k in b if not sachlich(k)]
        rang.append((len(s), len(f), e["label"], s, f, e["teile_gespeichert"]))
    rang.sort(key=lambda r: (r[0], r[1]))
    for ns, nf, lab, s, f, t in rang[:25]:
        P(f"     {ns} sachlich / {nf} formal  {lab:<30} "
          f"n_verglichen={t['n_compared']} n_geurteilt={t['n_judged']}")
        if s:
            P(f"           sachlich: {', '.join(s)}")
        if f:
            P(f"           formal  : {', '.join(f)}")

    if frisch:
        mit = [e for e in lesbar if e.get("quelle_frisch") == "rows"]
        P("")
        P("── (4) FRISCH NACHGERECHNET (rows beider Arme vorhanden) ────────────────")
        P(f"  nachgerechnet: {len(mit)} von {len(lesbar)}   "
          f"(ohne Zeilen: {sum(1 for e in lesbar if e.get('quelle_frisch') == 'keine_rows')})")
        f_ok = sum(1 for e in mit if e.get("ok_heute_frisch"))
        P(f"  landet frisch gerechnet: {f_ok}")
        kipp = [e for e in mit
                if bool(e.get("ok_heute_frisch")) != bool(e["ok_heute_gespeicherte_zahlen"])]
        P(f"  Urteil kippt gegenueber den gespeicherten Zahlen: {len(kipp)}")
        for e in sorted(kipp, key=lambda x: x["label"]):
            P(f"     {e['label']:<34} gespeichert={e['ok_heute_gespeicherte_zahlen']} "
              f"-> frisch={e.get('ok_heute_frisch')}")
        f_rang = []
        for e in mit:
            b = e.get("blocked_by_heute_frisch") or []
            f_rang.append((len([k for k in b if sachlich(k)]),
                           len([k for k in b if not sachlich(k)]), e["label"], b))
        f_rang.sort(key=lambda r: (r[0], r[1]))
        P("")
        P("  DIE NAECHSTEN, FRISCH GERECHNET:")
        for ns, nf, lab, b in f_rang[:20]:
            P(f"     {ns} sachlich / {nf} formal  {lab:<30} {', '.join(b) if b else '-'}")

        # ── (5) WIE VIELE SYSTEME TRAEGT JEDER SPERRTERM? ────────────────────────
        # ⚠️ EINE ZAHL IST KEIN BEFUND.  `poly_cshm_regressed = 1` und
        #    `poly_cshm_regressed = 340` sind dasselbe Wort und zwei voellig
        #    verschiedene Lagen.  pairgate6k hing an EINEM System, und dieses eine
        #    war nichtdeterministisch -- ein Instrumentenartefakt, kein Bauschaden.
        #    Erst die Systemzahl sagt, ob eine Determinismusmessung am Blocker
        #    (LOOP_DET_ON_BLOCKERS) den Lauf ueberhaupt erreichen kann.
        P("")
        P("── (5) SPERRTERME MIT IHRER SYSTEMZAHL (breite Laeufe, frisch) ─────────")
        P("     duenne Sperren (1-3 Systeme) sind Kandidaten fuer eine Nachschau,")
        P("     dicke sind Konstruktion.  Formale Terme tragen keine Refliste.")
        _breit_lbl = {e["label"] for e in breit}
        for ns, nf, lab, b in f_rang:
            if lab not in _breit_lbl or not b:
                continue
            e = next(x for x in mit if x["label"] == lab)
            sp = e.get("sperrsysteme") or {}
            duenn = sum(1 for k in b
                        if sachlich(k) and isinstance(sp.get(k), list)
                        and 1 <= len(sp[k]) <= 3)
            P(f"     {lab:<28} {ns} sachlich / {nf} formal"
              + (f"   davon {duenn} auf 1-3 Systemen" if duenn else ""))
            for k in b:
                v = sp.get(k)
                if v is None:
                    P(f"           {k:<42} (formal, keine Refliste)")
                else:
                    P(f"           {k:<42} {len(v):>4} Systeme"
                      + (f": {', '.join(v[:8])}" if len(v) <= 8 else
                         f": {', '.join(v[:8])} ..."))

        # ── (6) DIE WIEDERHOLUNGSTAETER ─────────────────────────────────────────
        # ⛔ DAS IST DIE FRAGE, DIE DIE EINZELTABELLE NICHT STELLT.  Sperren die
        #    23 breiten Laeufe an 23 verschiedenen Schaeden -- oder immer wieder an
        #    DENSELBEN Systemen?  Ein System, das FUENF unabhaengige Achsen sperrt,
        #    ist mit sehr viel groesserer Wahrscheinlichkeit ein Instrumenten- oder
        #    Systemartefakt als fuenf unabhaengige Konstruktionsfehler.
        #    Belegfall: TMC125903 sperrte `pairgate6k` -- und war nichtdeterministisch.
        # ⚠️ DAS IST EIN VERDACHT, KEIN BEFUND.  Haeufigkeit ist keine Ursache
        #    (eigene Lehre 27.08.).  Die Liste sagt, WO die Nachschau anfaengt --
        #    LOOP_DET_ON_BLOCKERS misst, ob es Rauschen ist; alles andere braucht
        #    das WARUM.
        _wt_laeufe, _wt_terme = collections.Counter(), collections.Counter()
        _wt_wo = collections.defaultdict(set)
        for e in mit:
            if e["label"] not in _breit_lbl:
                continue
            sp = e.get("sperrsysteme") or {}
            _hier = collections.Counter()
            for k, v in sp.items():
                if v is None or not sachlich(k):
                    continue
                for rc in v:
                    _hier[rc] += 1
                    _wt_wo[rc].add(e["label"])
            for rc, n in _hier.items():
                _wt_laeufe[rc] += 1
                _wt_terme[rc] += n
        P("")
        P("── (6) DIE WIEDERHOLUNGSTAETER ueber die breiten Laeufe ─────────────────")
        P(f"     {len(_wt_laeufe)} verschiedene Systeme tragen ALLE sachlichen Sperren")
        P(f"     der {len(_breit_lbl)} breiten Laeufe zusammen.")
        _rang6 = sorted(_wt_laeufe, key=lambda rc: (-_wt_laeufe[rc], -_wt_terme[rc], rc))
        P("     Laeufe · Terme · System · wo")
        for rc in _rang6[:25]:
            P(f"     {_wt_laeufe[rc]:>3}  {_wt_terme[rc]:>3}   {rc:<10} "
              f"{', '.join(sorted(_wt_wo[rc])[:6])}"
              + (" ..." if len(_wt_wo[rc]) > 6 else ""))
        _einmal = sum(1 for rc in _wt_laeufe if _wt_laeufe[rc] == 1)
        P(f"     nur in EINEM Lauf: {_einmal} von {len(_wt_laeufe)} "
          f"({100.0*_einmal/max(1,len(_wt_laeufe)):.0f} %)")

    P("")
    P("⚠️ WAS DIESE ZAHLEN NICHT SIND.  Kein Verdikt wird hier NEU GESCHRIEBEN.")
    P("   `absolute_on_affected` kommt immer aus der Datei (es haengt an den")
    P("   Archiven), und das AUGE bleibt das des jeweiligen Laufs -- dafuer gibt")
    P("   es `--revalidate`.  Wer landen will, laesst den Kandidaten durch den")
    P("   Pfad, dem das Urteil gehoert; das hier sagt nur, WEN es lohnt.")
    txt = "\n".join(zeilen)
    Path(aus).write_text(txt + "\n")
    print(txt)


def selbsttest(sch):
    """Die abgeschriebene ZUSAMMENSETZUNG gegen ein Verdikt pruefen, das von der
    heutigen Fassung geschrieben wurde: dieselbe blocked_by-Menge, dasselbe ok.
    Faellt der Test, ist dieses Werkzeug die zweite Wahrheit, vor der sein
    eigener Kopf warnt."""
    kand = sorted(RES.glob("verdict_*.json"), key=lambda p: p.stat().st_mtime,
                  reverse=True)[:12]
    n_ok = n_ab = 0
    for p in kand:
        d = json.loads(p.read_text())
        lg = d.get("landing_gate")
        if not isinstance(lg, dict) or "blocked_by" not in lg:
            continue
        b, ok, _ = tor(d.get("never_worse"), d.get("absolute_on_affected"),
                       hist_aus_verdikt(lg), lg.get("sample"), sch)
        gleich = (sorted(b) == sorted(lg.get("blocked_by") or [])
                  and ok == bool(lg.get("ok")))
        print(f"  {'OK  ' if gleich else 'AB  '}{p.name}")
        if not gleich:
            n_ab += 1
            print(f"      Datei : {sorted(lg.get('blocked_by') or [])}  ok={lg.get('ok')}")
            print(f"      neu   : {sorted(b)}  ok={ok}")
        else:
            n_ok += 1
    print(f"\n  gleich={n_ok}  abweichend={n_ab}")
    print("  ⚠️ Abweichungen bei ALTEN Verdikten sind ERWARTET -- sie tragen das Tor")
    print("     ihres Tages.  Nur die JUENGSTEN duerfen nicht abweichen.")
    return 0 if n_ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--frisch", action="store_true",
                    help="wo beide rows-Dateien liegen, never-worse neu rechnen")
    ap.add_argument("--selbsttest", action="store_true")
    ap.add_argument("--label", default=None, help="nur dieses eine Verdikt")
    ap.add_argument("--hist-ref", default=None,
                    help="komma-separiert: den historischen Boden gegen DIESE Referenzen "
                         "rechnen statt gegen die im Verdikt gespeicherten (nur mit --frisch)")
    ap.add_argument("--aus", default=None)
    a = ap.parse_args()
    sch = schranken()
    global _HIST_UEBER
    _HIST_UEBER = [r.strip() for r in (a.hist_ref or "").split(",") if r.strip()]

    if a.selbsttest:
        return selbsttest(sch)

    dateien = (sorted(RES.glob(f"verdict_{a.label}.json")) if a.label
               else sorted(RES.glob("verdict_*.json")))
    if not dateien:
        print("keine Verdikte gefunden")
        return 2
    erg = []
    for i, p in enumerate(dateien, 1):
        erg.append(ein_verdikt(p, sch, a.frisch))
        if a.frisch and i % 25 == 0:
            print(f"[regate] {i}/{len(dateien)} ...", file=sys.stderr, flush=True)

    stempel = time.strftime("%Y_%m_%d", time.gmtime())
    # ⛔ EIN EINZELABRUF DARF DEN GESAMTLAUF NICHT UEBERSCHREIBEN (05.09.2026).
    #    `--label stereoff6k` schrieb in DIESELBE Datei wie der Lauf ueber alle 683 --
    #    danach stand dort EIN Eintrag, und die Auswertung des Gesamtlaufs las eine
    #    Datei mit 1 statt 683 Zeilen.  Aufgefallen, weil eine jq-Abfrage ueber alle
    #    Sperrterme NULL Treffer meldete: eine Null, die wie ein Befund aussah.
    #    Stehende Regel: niemals ueberschreiben, neuer Name.
    _teil = f"_{a.label}" if a.label else ""
    aus = a.aus or str(RES / f"regate_{stempel}{'_frisch' if a.frisch else ''}{_teil}.txt")
    (RES / f"regate_{stempel}{'_frisch' if a.frisch else ''}{_teil}.json").write_text(
        json.dumps(erg, indent=1, default=str))
    if a.label:
        print(json.dumps(erg, indent=1, default=str))
        return 0
    bericht(erg, sch, a.frisch, aus)
    return 0


if __name__ == "__main__":
    sys.exit(main())
