#!/bin/bash
# PreToolUse guard on Edit/Write: DAS AUGE NICHT AENDERN, WAEHREND ES MISST.
#
# ANLASS (28.08.2026, teuerster Fehler der Nacht).  Ich habe `eye.py` um 20:28 um drei
# Spalten erweitert -- rein additiv, kein Term geaendert, sorgfaeltig kommentiert.  Dazwischen
# lagen zwei Arme derselben Messung:
#
#     RVMIR_1326_off   Start 20:14   -> Stempel 424db00020213c19
#     [meine Aenderung 20:28]
#     RVMIR_1326_on    Start 21:09   -> Stempel d818673f50129f30
#
# Ergebnis: `--compare` meldete "EYE VERSION MISMATCH" und das Paar war UNGUELTIG.  Die Zahlen
# sahen dabei voellig plausibel aus (good_regressions=2, tier2_regressed=1 auf TMC020043, genau
# wie im alten Verdikt) -- ohne den Stempelwaechter haette ich sie gelesen und geglaubt.
#
# DIE URSACHE IST EINE BEKANNTE REGEL, DIE NIEMAND AUF DAS AUGE ANGEWANDT HAT: der
# Prozessstart friert den Code ein (fuer `loop.py` steht das seit dem 27.08. im Register).
# Fuer `eye.py` gilt es genauso -- und dort ist es schlimmer, weil eine Kampagne ihre Arme
# STUNDEN auseinander startet.  Eine Aenderung mittendrin zerschneidet das Instrument still.
#
# WAS DIESER HOOK TUT.  Beruehrt ein Edit/Write das Auge oder einen Detektor, waehrend
# Augenlaeufe aktiv sind, blockiert er und nennt die laufenden Labels.  Er verbietet die
# Aenderung nicht dauerhaft -- er verlangt, dass sie in eine Pause faellt oder dass danach
# ALLE betroffenen Arme neu gelesen werden.
#
# ⚠️ DIE FALLE IM WAECHTER SELBST.  Ein `pgrep -f "weddell/eye"` traegt das Muster in der
#    EIGENEN Kommandozeile und findet sich selbst -- dieselbe Falle, die diese Kampagne
#    fuenfzehnmal getroffen hat.  Deshalb wird ueber `/proc/PID/exe` auf einen Python-Prozess
#    geprueft UND die eigene Prozesskette (dieser Hook, seine Eltern) ausgeschlossen.
#
# ⚠️ FAIL-OPEN, mit Absicht.  Kann der Hook die Lage nicht feststellen (kein /proc, kein
#    pgrep), laesst er durch.  Ein Waechter, der bei Unwissen blockiert, legt die Arbeit
#    still; Unwissen ist kein Nachweis.

set -u
# bewusste Ausnahme -- der Text unten verspricht sie, also muss sie auch greifen
[ "${CHECK_EYE_FROZEN_ACK:-0}" = "1" ] && exit 0
INPUT=$(cat 2>/dev/null || true)

# --- betrifft die Aenderung ueberhaupt das Auge? ---------------------------------
case "$INPUT" in
  *weddell/eye.py*|*weddell/detectors/*|*weddell/manifold_gate.py*) ;;
  *) exit 0 ;;
esac

command -v pgrep >/dev/null 2>&1 || exit 0
[ -d /proc ] || exit 0

# --- die eigene Prozesskette sammeln, damit der Waechter sich nicht selbst sieht --
SELF=""
p=$$
for _ in 1 2 3 4 5 6; do
  [ -z "$p" ] || [ "$p" = "0" ] && break
  SELF="$SELF $p"
  p=$(awk '{print $4}' "/proc/$p/stat" 2>/dev/null)
done

# --- laufende Augenlaeufe finden, ohne auf das eigene Muster hereinzufallen -------
LAEUFT=""
for pid in $(pgrep -f "eyepkg_" 2>/dev/null); do
  case " $SELF " in *" $pid "*) continue ;; esac
  exe=$(readlink "/proc/$pid/exe" 2>/dev/null) || continue
  case "$exe" in *python*) ;; *) continue ;; esac
  lbl=$(tr '\0' ' ' < "/proc/$pid/cmdline" 2>/dev/null \
        | grep -oE 'eyepkg_[A-Za-z0-9_]+' | head -1)
  [ -n "$lbl" ] && case " $LAEUFT " in *" $lbl "*) ;; *) LAEUFT="$LAEUFT $lbl" ;; esac
done

[ -z "$LAEUFT" ] && exit 0

echo "BLOCKED by check_eye_frozen: das Auge wird gerade BENUTZT." >&2
echo "" >&2
echo "  Aktive Augenlaeufe:$LAEUFT" >&2
echo "" >&2
echo "  Der Prozessstart friert den Code ein.  Eine Aenderung an eye.py JETZT gilt nur" >&2
echo "  fuer Laeufe, die DANACH starten -- die beiden Arme einer Messung tragen dann" >&2
echo "  verschiedene Instrumente, und ihr Vergleich ist ungueltig.  Genau so ist am" >&2
echo "  28.08. das Paar RVMIR_1326_off/on gestorben (Stempel 424db000 gegen d818673f)," >&2
echo "  und die Zahlen sahen dabei voellig plausibel aus." >&2
echo "" >&2
echo "  ZWEI WEGE:" >&2
echo "    (a) warten, bis die Laeufe durch sind -- dann ist die Aenderung sauber;" >&2
echo "    (b) aendern und danach ALLE betroffenen Arme neu lesen" >&2
echo "        (loop.py --revalidate LABEL --label LABEL, kein Neubau)." >&2
echo "" >&2
echo "  Ist die Aenderung reine Diagnose und der Stempelunterschied bewusst in Kauf" >&2
echo "  genommen, mit CHECK_EYE_FROZEN_ACK=1 erneut ausfuehren." >&2
exit 2
