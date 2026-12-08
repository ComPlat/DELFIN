#!/usr/bin/env bash
# HERKUNFT REVALIDIERTER LABEL NACHTRAGEN -- aus dem LOG, nie aus dem Namen.
#
# WARUM ES DAS BRAUCHT.  `loop.py` nimmt seit dem 25.08. Zeitlimits aus
# `build_lost` heraus (70 von 70 Verlusten waren das Zeitlimit).  Der Abzug liest
# `build_<label>.json` -- die ein REVALIDIERUNGS-Label nie hat, weil es nicht
# baut.  Damit fiel jeder `--compare` auf einem revalidierten Paar in den
# Fail-safe und zaehlte die Zeitlimits wieder voll als Faehigkeitsverlust.
# `_load_build_status` folgt jetzt `revalsrc_<label>.json`; diese Datei schreibt
# `--revalidate` ab dem 28.08. selbst.  Fuer die VORHER gelaufenen Label traegt
# dieses Skript sie nach.
#
# ⛔ ABGELEITET WIRD AUS DER LOGZEILE, NICHT AUS DEM LABELNAMEN.  `RVU_x_on`
#    SIEHT aus wie `x_on`, aber ein Name ist keine Messung -- und `RVCN_uni_off`
#    kommt zum Beispiel aus `unioniso10k_off`, was man dem Namen nicht ansieht.
#    Die Quelle steht woertlich im Log:
#        RE-VALIDATE (no build): eye over .../archive_<SRC> -> rows_<DST>.json
#
# ⚠️ NICHTS WIRD UEBERSCHRIEBEN und nichts geraten: fehlt das Log oder die Zeile,
#    bleibt das Label ohne Herkunft und faellt weiter auf das strengere
#    Verhalten zurueck.  Das ist richtig so.
#
# Gebrauch:  bash harness/revalsrc_nachtragen.sh [--schreiben]
#            ohne --schreiben wird nur berichtet.

set -u
ERG="$HOME/agent_workspace/MANTA2/results"
SCHREIBEN=0
[ "${1:-}" = "--schreiben" ] && SCHREIBEN=1

n_ok=0; n_da=0; n_ohne=0; n_kein_bau=0
for logdatei in "$ERG"/*.log; do
  [ -f "$logdatei" ] || continue
  dst=$(basename "$logdatei" .log)
  [ -f "$ERG/rows_${dst}.json" ] || continue
  # Ein Label, das SELBST gebaut hat, braucht nichts -- es hat seine Statusdatei.
  if [ -f "$ERG/build_${dst}.json" ]; then n_kein_bau=$((n_kein_bau+1)); continue; fi
  if [ -f "$ERG/revalsrc_${dst}.json" ]; then n_da=$((n_da+1)); continue; fi
  src=$(grep -o "archive_[A-Za-z0-9_]* -> rows_${dst}\.json" "$logdatei" 2>/dev/null \
        | tail -1 | sed 's/archive_//; s/ ->.*//')
  if [ -z "$src" ]; then
    echo "  --  ${dst}: keine RE-VALIDATE-Zeile im Log -> ohne Herkunft (bleibt streng)"
    n_ohne=$((n_ohne+1)); continue
  fi
  if [ ! -f "$ERG/build_${src}.json" ]; then
    echo "  --  ${dst} <- ${src}: Quelle hat SELBST keine Statusdatei -> nichts gewonnen"
    n_ohne=$((n_ohne+1)); continue
  fi
  echo "  OK  ${dst} <- ${src}"
  if [ "$SCHREIBEN" = "1" ]; then
    printf '{\n "revalidate_src": "%s",\n "note": "nachgetragen aus %s.log; rows_%s stammen aus archive_%s -- nur das AUGE ist anders, der BAU ist derselbe."\n}\n' \
      "$src" "$dst" "$dst" "$src" > "$ERG/revalsrc_${dst}.json"
  fi
  n_ok=$((n_ok+1))
done

echo
echo "  nachtragbar        $n_ok"
echo "  schon vorhanden    $n_da"
echo "  ohne Herkunft      $n_ohne   (bleiben beim strengeren Verhalten)"
echo "  eigener Bau        $n_kein_bau   (brauchen nichts)"
[ "$SCHREIBEN" = "1" ] && echo "  -> geschrieben" || echo "  -> NUR BERICHT, nichts geschrieben (--schreiben zum Ausfuehren)"
