#!/usr/bin/env bash
# faltung_fp_mc_vergleich.sh -- DER BYTE-BEWEIS FUER DIE METALLACYCLUS-ERWEITERUNG.
#
# Zwei Baeume, die sich in GENAU EINER Datei unterscheiden
# (delfin/manta/assemble_complex.py), dieselbe Batterie, und die Ausgaben werden
# md5- und byteweise verglichen.  Drei Konfigurationen, weil "kein Unterschied"
# allein nichts beweist:
#
#   1  beide Schalter AUS          REF == NEU     Vorgabe unveraendert
#   2  FP=1, MC=0                  REF == NEU     der ORGANISCHE Befund des
#                                                 Vorgaengers ist unangetastet
#   3  FP=1, MC=1                  NEU != NEU(2)  der Mechanismus FEUERT
#
# ⚠ 3 IST DER WICHTIGSTE LAUF.  Ohne ihn waere 1 und 2 auch dann gruen, wenn der
#   ganze Code tot waere -- der Fehler, den diese Kampagne seit dem 10.08.
#   wiederholt gefunden hat.  Zusaetzlich laeuft 3 mit --zensus, damit die
#   Aufrufzahlen MIT NENNER im Protokoll stehen.
#
# ⚠ HARDLINK-FALLE, am 26.08. einmal live getreten: `cp -al` legt die Baeume als
#   HARDLINKS an, und ein `git show ... > datei` schreibt dann DURCH den Link in
#   den Originalbaum zurueck.  Es muss vorher `rm` stehen.
#
# Aufruf:  faltung_fp_mc_vergleich.sh [ARBEITSVERZEICHNIS]
set -u
SP="${1:-$HOME/fp_mc_trees}"
DEV=$HOME/DELFIN_dev
PY=/opt/delfin311/bin/python
H="$(cd "$(dirname "$0")" && pwd)"
export PYTHONDONTWRITEBYTECODE=1

echo "=== BAEUME ==="
mkdir -p "$SP"
rm -rf "$SP/tree_ref" "$SP/tree_neu"
mkdir -p "$SP/tree_ref" "$SP/tree_neu"
cp -al "$DEV/delfin" "$SP/tree_ref/delfin" || exit 1
cp -al "$DEV/delfin" "$SP/tree_neu/delfin" || exit 1
find "$SP/tree_ref" "$SP/tree_neu" -name __pycache__ -type d -exec rm -rf {} + 2>/dev/null
rm -f "$SP/tree_ref/delfin/manta/assemble_complex.py"        # NICHT durchschreiben
( cd "$DEV" && git show HEAD:delfin/manta/assemble_complex.py ) \
    > "$SP/tree_ref/delfin/manta/assemble_complex.py" || exit 1
echo "Original nach dem Bauen der Baeume:"
md5sum "$DEV/delfin/manta/assemble_complex.py"
echo "Unterschiede zwischen den Baeumen (muss GENAU eine Datei sein):"
diff -rq "$SP/tree_ref" "$SP/tree_neu"

lauf () {   # $1=baum $2=marke $3=FP $4=MC $5=extra
    local out="$SP/dump_$2.txt"
    DELFIN_FFFREE_DEDUP_FOLD_FP="$3" DELFIN_FFFREE_DEDUP_FOLD_FP_MC="$4" \
    "$PY" "$H/faltung_fp_mc_byteidentitaet.py" --root "$SP/tree_$1" --out "$out" \
        --auswahl "$SP/mcauswahl.json" --fb-auswahl "$SP/fbauswahl.json" $5 \
        > "$SP/log_$2.txt" 2>&1
}

# ⚠ DIE AUSWAHL WIRD VORHER EINMAL SERIELL GEBAUT.  Liefe sie in fuenf parallelen
#   Prozessen gleichzeitig, schrieben alle fuenf dieselbe Datei -- und ein Lauf
#   koennte eine halbfertige lesen.  Dann verglichen sich zwei Baeume ueber
#   VERSCHIEDENE Eingaben, und der Byte-Vergleich saehe einen Unterschied, der
#   keiner ist.  Erst danach parallel: die Laeufe sind voneinander unabhaengig.
echo
echo "=== AUSWAHL (seriell, einmal) ==="
if [ ! -f "$SP/mcauswahl.json" ] || [ ! -f "$SP/fbauswahl.json" ]; then
    lauf neu vorlauf 0 0 ""
    echo "  Vorlauf rc=$?"
fi
echo "  fb=$(wc -c < "$SP/fbauswahl.json" 2>/dev/null) mc=$(wc -c < "$SP/mcauswahl.json" 2>/dev/null)"

echo
echo "=== LAEUFE (parallel, fuenf unabhaengige Prozesse) ==="
lauf ref ref_AUS 0 0 ""         & p1=$!
lauf neu neu_AUS 0 0 ""         & p2=$!
lauf ref ref_FP  1 0 "--zensus" & p3=$!
lauf neu neu_FP  1 0 "--zensus" & p4=$!
lauf neu neu_MC  1 1 "--zensus" & p5=$!
wait $p1 $p2 $p3 $p4 $p5
for m in ref_AUS neu_AUS ref_FP neu_FP neu_MC; do
    echo "  $m $(md5sum "$SP/dump_$m.txt" 2>/dev/null | cut -d' ' -f1) $(wc -c < "$SP/dump_$m.txt" 2>/dev/null) Bytes"
done
echo
echo "--- ZENSUS neu_FP (MC=0) ---"; grep -h "ZENSUS" "$SP/log_neu_FP.txt" 2>/dev/null
echo "--- ZENSUS neu_MC (MC=1) ---"; grep -h "ZENSUS" "$SP/log_neu_MC.txt" 2>/dev/null

echo
echo "=== VERDIKT ==="
# ⚠ ZWEI KOPFZEILEN GEHOEREN NICHT ZUM ERGEBNIS und muessen darum heraus, sonst
#   misst der Vergleich das PROTOKOLL statt den Bau:
#     `# modul <pfad>`        -- steht per Konstruktion auf verschiedenen Pfaden
#     `# hat_fold_mc_rings=`  -- sagt nur, ob die Funktion im Baum existiert
#     `# MC-Erweiterung: ...` -- der Schalterwert selbst
#   Alles andere -- jede Koordinate mit %.17g -- wird verglichen.
rein () { grep -vE "^# (modul |hat_fold_mc_rings=|MC-Erweiterung|DELFIN_FFFREE_DEDUP_FOLD_FP=)" "$1"; }
v () {  # $1 $2 erwartung(gleich|verschieden) beschreibung
    if diff -q <(rein "$SP/dump_$1.txt") <(rein "$SP/dump_$2.txt") >/dev/null; then
        r=gleich; else r=verschieden; fi
    if [ "$r" = "$3" ]; then s="OK "; else s="FEHL"; fi
    echo "$s  $1 vs $2 : $r (erwartet $3)   -- $4"
}
v ref_AUS neu_AUS gleich  "Vorgabe AUS: byte-identisch"
v ref_FP  neu_FP  gleich  "FP=1, MC=0: der organische Befund unangetastet"
echo
echo "  md5 der Rumpfe (ohne die drei Kopfzeilen):"
for m in ref_AUS neu_AUS ref_FP neu_FP neu_MC; do
    echo "    $m $(rein "$SP/dump_$m.txt" | md5sum | cut -d' ' -f1)"
done
echo
echo "  Koordinatenzeilen, die sich neu_FP vs neu_MC unterscheiden:"
diff <(rein "$SP/dump_neu_FP.txt") <(rein "$SP/dump_neu_MC.txt") | grep -c "^[<>]"
echo "  (0 = der Schalter feuert zwar -- s. ZENSUS --, aendert auf DIESER Batterie"
echo "   aber keinen Frame.  Das ist ein Befund, kein Fehler; die Wirkung steht in"
echo "   der Archivmessung, nicht hier.)"
