#!/bin/bash
# PreToolUse-Waechter auf Bash: eine Pruefung, die STILL null liefert, sieht aus wie ein
# sauberer Befund.  Sie ist die teuerste Fehlerart dieses Projekts, weil sie nicht
# alarmiert -- sie beruhigt.
#
# WARUM ES DAS GIBT.  Am 29.08.2026 sind DREI davon an einem Tag aufgelaufen:
#
#   1. Die Pflichtpruefung (c) verglich `.system` -- ein Feld, das es in den Zeilen
#      NICHT gibt.  1318 `null` gegen 1318 `null` meldete sie als "0 einseitig".
#      Richtig ist `.refcode`.
#   2. `jq 'never_worse_ok // "null"'` -- der `//`-Operator faengt AUCH `false`.
#      Damit wurde jedes GESPERRTE Verdikt zu "unbekannt": 0 von 296 blockiert.
#   3. `find -newermt "14:00"`.  Das `find` auf dieser Maschine ist **bfs 4.1.1**,
#      nicht GNU findutils, und akzeptiert NUR ISO-8601:
#          bfs: error: Invalid timestamp.
#          Supported timestamp formats are ISO 8601-like, e.g. 2026-08-29T14:00:00
#      Mit `2>/dev/null` wird der Fehler verschluckt und das Ergebnis ist leer.
#      Damit meldeten "neue Ergebnisse seit 10:00" und "seit 13:30" NICHTS -- und
#      "bbre6k baut seit 2 h nichts" war ein Fehlalarm, der beinahe zu einem `kill`
#      gefuehrt haette.  Der Bau lief die ganze Zeit mit 26,1 Systemen je Stunde.
#
#   ⚠️ Und die Gegenprobe war genauso falsch: `2>&1 | wc -l` zaehlte die ZEHN Zeilen
#      der bfs-Fehlermeldung und meldete sie als "10 Treffer".  Beide Ablesungen
#      daneben, in ENTGEGENGESETZTE Richtungen.
#
# 🔑 DIE REGEL: wer stderr wegwirft, wirft die Fehlermeldung weg, nicht den Fehler.
#
# WAS ER TUT.  Er lehnt NICHTS ab -- er warnt.  Drei Muster, alle drei heute real:
#   (a) `-newermt` mit einem Zeitstempel, der nicht ISO-8601 ist
#   (b) `2>/dev/null` an einem Aufruf, dessen Ergebnis in `wc -l` oder `$(...)` geht
#   (c) `jq` mit `//` auf einem Feld, das `false` sein kann
#
# ⚠️ FAIL-OPEN.  Ein Waechter, der bei eigenem Fehler blockiert, haelt die Kampagne
#    an.  Jeder unklare Fall laesst durch.

set -u
# ⚠️ HIER STAND `exec 2>/dev/null` -- und damit ging die WARNUNG selbst nach
#    /dev/null, weil sie mit `>&2` geschrieben wird.  Der Selbsttest zeigte fuenf
#    von fuenf stumm, auch die drei Positiven.  Ein stiller Pruefer im Pruefer
#    gegen stille Pruefungen, beim ersten Lauf gefunden.
#    ⇒ stderr NICHT global umleiten.  Wo Rauschen droht, steht `2>/dev/null` am
#      EINZELNEN Befehl -- dort, wo man sieht, was man wegwirft.

_ein=$(cat 2>/dev/null || true)
[ -z "$_ein" ] && exit 0

_cmd=$(printf '%s' "$_ein" | jq -r '.tool_input.command // empty' 2>/dev/null || true)
[ -z "$_cmd" ] && exit 0

_warn=""

# ── (a) -newermt ohne ISO-8601 ───────────────────────────────────────────────
if printf '%s' "$_cmd" | grep -q -- "-newermt"; then
  # ISO ist: JJJJ-MM-TT, optional mit T und Uhrzeit.  Alles andere ist bei bfs ein Fehler.
  _stempel=$(printf '%s' "$_cmd" | grep -o -- "-newermt[[:space:]]*[\"'][^\"']*[\"']" | head -3)
  if [ -n "$_stempel" ] && ! printf '%s' "$_stempel" | grep -qE "[0-9]{4}-[0-9]{2}-[0-9]{2}"; then
    # ⚠️ NICHT die find-Version ausgeben.  Sie ist SHELL-ABHAENGIG: in der
    #    Arbeits-Shell loest `find` auf bfs 4.1.1 auf, im Hook auf GNU findutils.
    #    Genau diese Abhaengigkeit hat den Vorfall so verwirrend gemacht -- derselbe
    #    Befehl arbeitet an einer Stelle und schweigt an einer anderen.  Eine Meldung,
    #    die eine Version behauptet, waere an der Haelfte der Aufrufe falsch.
    _warn="${_warn}
  ⚠ -newermt ohne ISO-8601-Datum.  Welches find hier laeuft, haengt an der Shell:
    bfs 4.1.1 LEHNT \"14:00\", \"-60 minutes\" und \"today\" ab (GNU findutils nimmt sie).
    Mit 2>/dev/null wird der Fehler verschluckt und das Ergebnis ist STILL NULL.
    Sicher in beiden: -newermt \"$(date '+%Y-%m-%d')T14:00:00\"
    oder eine Referenzdatei (touch -d ... ref; find -newer ref)."
  fi
fi

# ── (b) stderr weggeworfen, Ergebnis gezaehlt ────────────────────────────────
if printf '%s' "$_cmd" | grep -q "2>/dev/null" && \
   printf '%s' "$_cmd" | grep -qE "wc -l|\\\$\("; then
  _warn="${_warn}
  ⚠ 2>/dev/null an einem Aufruf, dessen Ergebnis gezaehlt wird.  Scheitert der Befehl,
    ist das Ergebnis LEER und sieht aus wie ein sauberes Null.  Einmal ohne 2>/dev/null
    laufen lassen, bevor die Null als Befund gilt."
fi

# ── (c) jq // auf einem Feld, das false sein kann ────────────────────────────
if printf '%s' "$_cmd" | grep -q "jq" && printf '%s' "$_cmd" | grep -q "//"; then
  _warn="${_warn}
  ⚠ jq mit dem //-Operator.  Er faengt AUCH false, nicht nur null -- ein false-Feld
    wird damit zu \"unbekannt\".  Fuer Wahrheitswerte: if . == null then ... else ... end."
fi

[ -z "$_warn" ] && exit 0

printf 'STILLE PRUEFUNG? -- pruefen, nicht blockiert:%s\n' "$_warn" >&2
exit 0
