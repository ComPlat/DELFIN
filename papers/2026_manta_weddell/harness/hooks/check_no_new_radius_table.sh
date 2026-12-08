#!/bin/bash
# PreToolUse guard on Write/Edit: KEINE 102. KOVALENZRADIENTABELLE.
#
# WARUM ES DAS GIBT.  Am 16.08.2026 haben zwei Zensus-Agenten unabhaengig gezaehlt:
#     36 Radientabellen im Bauer   (ComPlat/DELFIN/delfin/)
#     65 Radientabellen im Auge    (MANTA2/weddell/detectors/, 61 Dateien)
# Der Befund war nicht die Zahl, sondern die Folge:
#   * `_bond_decollapse._COV` fuehrt 15 Elemente und KEIN METALL -- jedes Metall bekommt
#     den Rueckfall 0.90 A -- und 13 AUGEN-Module importieren ausgerechnet diese Tabelle.
#   * Das Auge hat das jahrelang KOMPENSIERT statt repariert: dieselbe Frage "ist X ein
#     Donor von M?" wird mit 1.65 / 1.65 / 1.45 / 1.40 beantwortet.  Fuer Ir-N sind das
#     Schwellen von 2.25 bis 2.66 A -- und gegen `find_arrangement` (echter Radius) 0.72 A.
#   * `_bond_criterion.py` erklaert sich selbst zur "EINEN Quelle" und hat NULL Importe.
#     Die Vereinheitlichung vom 14.08. wurde geschrieben und nie verdrahtet.
#   * Alles davon steht in BEIDEN A/B-Armen gleich -- eine KONSTANTE, kein Test.  Kein A/B
#     kann es finden.  Es wurde nur sichtbar, weil jemand ABSOLUT gezaehlt hat.
#
# Jede dieser 101 Tabellen ist einzeln vernuenftig entstanden ("ich brauche hier schnell
# einen Radius").  Der Schaden entsteht erst im Plural.  Genau dafuer ist die Regel da:
# dreimal gemacht wird Hook -- hier waren es 101-mal.
#
# WAS ER TUT.  Erkennt im geschriebenen Text ein Dict-Literal, das wie eine Radientabelle
# aussieht (>= 5 Paare der Form "El": <Zahl zwischen 0.2 und 2.7>), und meldet die
# kanonische Quelle, statt die Kopie zuzulassen.
#
# ⚠ ER VERBIETET NICHT, ER WARNT.  Eine neue Tabelle ist manchmal richtig: ein anderer
# Radiensatz (Pyykkoe neben Cordero), eine bewusst kleine Kalibriertabelle, ein Testfixture.
# CHECK_RADII_ACK=1 in der Umgebung laesst passieren.  Ein Waechter, der nicht erfuellbar
# ist, wird abgeschaltet -- und ein abgeschalteter Waechter ist schlechter als keiner; diese
# Lehre steht schon in enforce_loop.sh und check_exists_first.sh.
#
# Vertrag: stdin = PreToolUse-JSON.  exit 2 + stderr = BLOCK; exit 0 = ALLOW.

INPUT="$(cat)"
command -v jq >/dev/null 2>&1 || exit 0        # fail-open: nie die Sitzung brechen

FILE="$(printf '%s' "$INPUT" | jq -r '.tool_input.file_path // empty' 2>/dev/null)"
BODY="$(printf '%s' "$INPUT" | jq -r '.tool_input.content // .tool_input.new_string // empty' 2>/dev/null)"
PRIOR="$(printf '%s' "$INPUT" | jq -r '.tool_input.old_string // empty' 2>/dev/null)"
[ -z "$BODY" ] && exit 0
[ -z "$FILE" ] && exit 0
[ "${CHECK_RADII_ACK:-0}" = "1" ] && exit 0
case "$FILE" in *.py) ;; *) exit 0 ;; esac

# Der Hook-Ordner selbst und die kanonischen Quellen duerfen Radien nennen -- sonst waere
# der Waechter auf genau der Datei unerfuellbar, die er schuetzen soll.
case "$FILE" in
  */hooks/*)                        exit 0 ;;
  */delfin/manta/_elements.py)      exit 0 ;;
  */weddell/detectors/_bond_criterion.py) exit 0 ;;
  */tests/*|*/test_*)               exit 0 ;;
esac

# Zaehle Paare  "El": 0.31 .. 2.70  -- der Wertebereich trennt Radien von Toleranzen,
# Winkeln und Gewichten.  Ein Elementsymbol ist 1-2 Buchstaben, gross-klein.
count_pairs() {
  printf '%s' "$1" \
    | grep -oE '"[A-Z][a-z]?"[[:space:]]*:[[:space:]]*[012]\.[0-9]+' \
    | awk -F: '{v=$NF+0; if (v >= 0.2 && v <= 2.7) n++} END{print n+0}'
}

NEW="$(count_pairs "$BODY")"
OLD=0
[ -n "$PRIOR" ] && OLD="$(count_pairs "$PRIOR")"
ADDED=$(( NEW - OLD ))
[ "$ADDED" -lt 5 ] && exit 0

echo "STOP (check_no_new_radius_table): das sieht nach einer NEUEN Radientabelle aus" >&2
echo "  ($ADDED neue Element:Radius-Paare in $FILE)." >&2
echo "" >&2
echo "Am 16.08.2026 gezaehlt: 36 solche Tabellen im Bauer, 65 im Auge -- 101 Kopien" >&2
echo "derselben Zahlen, die sich an den Metallen widersprechen (Fe 1.25 .. 1.52," >&2
echo "Co 1.26 .. 1.50).  Die meistgenutzte davon fuehrt KEIN EINZIGES METALL und gibt" >&2
echo "jedem Metall 0.90 A; 13 Augen-Module haengen daran und gleichen es mit" >&2
echo "aufgeblaehten Faktoren 1.40/1.45/1.65 aus.  Zwei Fehler, die sich in der Mitte" >&2
echo "aufheben und an den Raendern auseinanderlaufen." >&2
echo "" >&2
echo "DIE KANONISCHEN QUELLEN:" >&2
echo "  Radien   ComPlat/DELFIN/delfin/manta/_elements.py  COV_R / covalent_radius()" >&2
echo "  Kriterium MANTA2/weddell/detectors/_bond_criterion.py  BOND_FACTOR" >&2
echo "           (⚠ hat heute NULL Importe -- wer sie braucht, verdrahtet sie)" >&2
echo "  M-D-Faktor _elements.md_factor()  -- EIN Faktor, sobald die Radien echt sind" >&2
echo "" >&2
echo "Wenn es wirklich ein anderer Radiensatz ist (Pyykkoe neben Cordero) oder eine" >&2
echo "bewusst kleine Kalibriertabelle: mit CHECK_RADII_ACK=1 erneut ausfuehren -- und" >&2
echo "in die Datei schreiben, WARUM sie nicht die kanonische benutzt." >&2
exit 2
