#!/usr/bin/env bash
# FALTUNGSACHSE: zaehlt die Theorie beide Faltungen eines koordinationserzeugten Stereozentrums?
#
# User 2026-08-01: "ja mach das, faltungsachse bauen".
#
# WAS GEMESSEN WURDE, und warum diese Achse ueberhaupt existiert:
#   loop.py:692 setzt DELFIN_EYE_NH_STEREO=1 per setdefault -> der REALISIERTE Fingerabdruck
#   traegt seit je das R/S-Vorzeichen eines Stereozentrums, das erst durch die Koordination
#   entsteht.  _build_ligand_specs ruft _nh_sign aber NIE -> die THEORIEMENGE ist vorzeichenfrei.
#   Ein Kristall mit gesetztem Vorzeichen kann darin nicht enthalten sein.  Gemessen:
#       mit Stereozentrum :  83 Systeme,  0/83 in_expected,  43/83 Kristall-Isomer gebaut (52 %)
#       ohne              : 800 Systeme, 661/800 in_expected, 721/800 gebaut (90 %)
#   Der Testfall, der es beweist: TMC229654 baut das Kristall-Isomer (realized=true), zaehlt 1/1 =
#   100 % Abdeckung -- und in_expected=false.  Ein Widerspruch, den nur die fehlende Faltung
#   erklaert.
#
# DREI ABLESUNGEN, ALLE AUF DENSELBEN BESTEHENDEN ARCHIVEN (kein Bau):
#   _BASE  champion-Auge, ffree + legacy  -> die fehlende Zelle der 2x2 (VF lief schon)
#   _FOLD  ffree mit DELFIN_EYE_THEORY_FOLD=1
# _BASE vs _FOLD auf DEMSELBEN Archiv isoliert die Achse exakt: gleiche Struktur, gleiche
# Frames, nur die Theoriemenge aendert sich.
#
# ERWARTUNG, vorab festgehalten (damit sie nicht nachtraeglich passend gemacht wird):
#   in_expected steigt auf den 83 Stereozentrum-Systemen von 0 auf deutlich >0.
#   n_isomers_theory STEIGT dort (jede Faltung ist ein eigenes Isomer) -> die Abdeckung in
#   Prozent SINKT.  Das ist kein Rueckschritt, sondern das Ende einer Untererfassung: wir
#   sagen jetzt Isomere voraus, die wir vorher nicht einmal kannten.  Der Gewinn kommt erst,
#   wenn der BAUER die Faltungen auch aufzaehlt -- in delfin/manta/ gibt es dazu bisher nichts.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

for A in champ minus; do
  [ -d "results/archive_builderAB_${A}" ] || { echo "[fold] archive_builderAB_${A} fehlt"; exit 2; }
done

export LOOP_ALLOW_EXTRA_AXES=1 LOOP_DETECT_PARALLEL="${LOOP_DETECT_PARALLEL:-96}"

run() {  # label_suffix, src, [NAME=VAL ...]
  local sfx="$1" src="$2"; shift 2
  echo "===== revalidate ${src} -> ${sfx}  ${*:-(champion-Auge)}  $(date -u +%H:%M:%S) ====="
  local kv
  for kv in "$@"; do export "${kv?}"; done
  bash EYE/capped.sh --tier "${FA_TIER:-side2}" "${FA_MEM:-200G}" -- \
    python harness/loop.py --revalidate "$src" --label "${src}${sfx}" \
    > "results/fold_${src}${sfx}.log" 2>&1
  echo "===== rc=$?  $(date -u +%H:%M:%S) ====="
  for kv in "$@"; do unset "${kv%%=*}"; done
}

# VIER ABLESUNGEN, DAMIT SICH DIE ZWEI EINSCHRAENKUNGEN TRENNEN LASSEN.
# Die 83 Systeme mit Vorzeichen zerfallen naemlich in zwei Haelften:
#     45 tragen es NUR auf Gruppe 15  -> der Bauer (STEREOCENTER_ENUM, #18, im Champion) baut
#        diese Faltungen additiv; ihnen fehlt nur die Faltung in der THEORIE      -> _FOLD
#     38 tragen es auch auf O/C/B     -> dort ist es gar kein Stereozentrum: delfin/manta/
#        _stereocenter_enum.py hat 2026-07-14 gemessen, dass O/chalkogen praktisch barrierefrei
#        invertieren und C-H diese Achse nicht ist, und hat sich auf Gruppe 15 beschraenkt,
#        nachdem TMC044653 [OOOO] + TMC050021 [CC] am ccdc-Boden true->false gingen.  Das AUGE wurde
#        nie nachgezogen -> _nh_sign signiert weiter O und C                      -> _G15
# _BOTH ist der eigentliche Kandidat.  Einzeln gefahren, weil sonst nicht unterscheidbar waere,
# welche der beiden Einschraenkungen wirkt.
run _BASE builderAB_champ
run _BASE builderAB_minus
run _FOLD builderAB_champ DELFIN_EYE_THEORY_FOLD=1
run _G15  builderAB_champ DELFIN_EYE_STEREO_G15=1
run _BOTH builderAB_champ DELFIN_EYE_THEORY_FOLD=1 DELFIN_EYE_STEREO_G15=1

echo
echo "===== FALTUNGSACHSE: alle Ablesungen auf DEMSELBEN Archiv ====="
for V in _BASE _FOLD _G15 _BOTH; do
  R="results/rows_builderAB_champ${V}.json"
  [ -f "$R" ] || { echo "  ${V}: keine Zeilen"; continue; }
  jq -r --arg v "$V" '
    def sig: (.ccdc_isomer_fp != null and (.ccdc_isomer_fp|split("|")[0]|test("[+-]")));
    [.[]|select(.ccdc_isomer_fp!=null)] as $R | [$R[]|select(sig)] as $S |
    "  \($v)  in_expected mit Stereozentrum: \($S|map(select(.ccdc_isomer_in_expected==true))|length)/\($S|length)   ohne: \($R|map(select((sig|not) and .ccdc_isomer_in_expected==true))|length)/\($R|map(select(sig|not))|length)   Theorie-Summe: \([.[]|select((.n_isomers_theory//0)>0 and .dedup_method=="coverage_fingerprint")]|map(.n_isomers_theory)|add)"' "$R"
done
