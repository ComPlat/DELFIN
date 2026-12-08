#!/bin/bash
# ============================================================================
#  WARTESCHLANGE — haelt die Maschine voll, ohne sie zu ueberbuchen
#
#  Liest QUEUE.txt Zeile fuer Zeile.  Sobald genug Bauer frei sind, startet der
#  naechste Auftrag.  Nichts wird geloescht: erledigte Zeilen wandern nach
#  QUEUE_DONE.txt, die Datei selbst bleibt ganz.
#
#  Zeilenformat (| getrennt):
#     LABEL | POOL | ON_FLAGS | BAUER | EXTRA_ENV
#
#  ⛔ REGELN, DIE HIER IN CODE STEHEN STATT IM GEDAECHTNIS:
#     * Deckel = BAUER * 1,5 / 0,8, aufgerundet, IMMER mit G-Suffix
#       (nacktes 450 hiesse 450 BYTES).  Der Divisor 0,8 ist die OOM-Reserve
#       und wird hier nirgends gesenkt.
#     * Bauer zaehlen NUR ueber "archive_<label>" / "probe_<label>" --
#       "label X" matcht Warteprozesse und Waechter und luegt.
#     * Jeder Auftrag bekommt einen EIGENEN side-Tier, sonst blockieren sie
#       sich gegenseitig am capped.sh-Lock.
#     * Nur loop.py via capped.sh.  Kein inline-python.
# ============================================================================
set -u
cd $HOME/agent_workspace/MANTA2 || exit 1

Q=harness/QUEUE.txt
DONE=harness/QUEUE_DONE.txt
LOG=results/queue_runner.log
# ---- DER BAUERDECKEL STAND AUF EINEM KERN JE BAUER.  ER BRAUCHT 1,5 (25.08.) --------
#
# 370 hiess: 384 Kerne, etwas Luft, ein Kern je Bauer.  Der letzte Teil ist falsch.
# `loop.py:552` gibt jedem Bau `_tpb = (Kerne-8) // eigenes LOOP_PARALLEL` Threads --
# also 7 bei 48 Bauern.  JEDER Lauf rechnet dabei so, als gehoere ihm die Maschine
# allein; bei sieben gleichzeitigen Laeufen multipliziert sich das.
#
# GEMESSEN am 25.08. bei 446 Bauern:
#     geliefert            0,62 Kerne je Bauer
#     gkfam6kb frueher     40 min je Bau (60 Bauer, 4200 Systeme in 46,7 h)
#     gkfam6kb jetzt       94 min je Bau                   -> Faktor 2,35
#     Bedarf also          0,62 x 2,35 = ~1,46 Kerne je Bauer
#   ⇒ ehrlicher Deckel  376 / 1,46 = 258.  Gesetzt: 240, zur sicheren Seite gerundet,
#     denn die 2,35 ist eine UNTERgrenze -- auch die Vergleichsperiode lief unter Last.
#
# WAS DIE ALTE ZAHL ANGERICHTET HAT.  Laufzeiten der 446 Bauten in Arbeit:
#     p50 48 min · p75 77 · p90 104 · p99 214    gegen ein Zeitlimit von 120 min
# 16,8 % standen ueber 90 Minuten.  Ohne Ueberlast laege p90 bei rund 44 min.  Die
# Ueberbuchung macht die Laeufe also nicht nur langsam, sie TOETET Systeme am
# Zeitlimit -- und zwar in beiden Armen ungleich.  Genau das ist das Flackern.
#
# ⚠ ZU PRUEFEN, NICHT HIER ENTSCHIEDEN (Aufgabe 72): die Wurzel ist `_tpb`.  Der
#   Kommentar an loop.py:548 sagt selbst, Threads im Bau zahlen sich nur mit
#   DELFIN_FFFREE_DET_CLASSIFY_PAR aus -- und der stand in allen sieben laufenden
#   Prozessen auf 0.  Ein `LOOP_THREADS_PER_BUILD=1` in der Zeile wuerde den Bedarf
#   auf ~1 Kern druecken.  Es aendert aber die Reduktionsreihenfolge und damit
#   moeglicherweise Ergebnisse; das gehoert vor einen A/A-Test, nicht in diesen Commit.
# ── DECKEL 240 -> 340 (28.08.2026, auf Anweisung des Nutzers) ────────────────
#
# GEMESSEN, was 240 wirklich bedeutete: bei voller Buchung (238 von 240) lief die
# Maschine auf 119 von 384 Kernen = 31 %.  Eine gebuchte Einheit kostet real
# rund 0,50 Kerne, der Deckel entsprach also ~120 Kernen -- knapp einem Drittel.
# Den groessten Anteil frassen die Augenlaeufe: 56 Chunks x EYEKOST 3 = 168
# Einheiten = 70 % des Deckels.
#
# ⚠️ WARUM NICHT STATTDESSEN `EYEKOST` GESENKT WURDE.  Das Verhaeltnis Chunk zu
#    Bauer wurde zweimal gemessen und kippte von 2,65 (25.08., Maschine
#    gesaettigt) auf 0,71 (27.08., halb leer).  BEIDE Messungen sind richtig:
#    Kerne je Prozess misst unter Saettigung die ZUTEILUNG, nicht den Bedarf.
#    Eine Neueichung aus einer der beiden Zahlen waere derselbe Fehler wie am
#    25.08., der ALLE Chunks in die Zeitgrenze laufen liess.  Der Deckel ist der
#    ehrlichere Knopf: er sagt nur, wie viel Maschine benutzt werden darf.
#
# ⚠️ DAS RISIKO IST NICHT OOM, SONDERN UEBERZEICHNUNG DER KERNE.  Speicher war
#    zum Zeitpunkt der Aenderung mit 1098 von 1511 G frei reichlich; die
#    Augendeckel (Arbeiter x 5,5 + 10 G) begrenzen ihn ohnehin je Lauf.
#    Bei 340 Einheiten x 0,50 Kerne sind ~170 von 384 Kernen zu erwarten.
#    ⛔ Laufen danach Augen-Chunks reihenweise in die Zeitgrenze, ist der Deckel
#       zu hoch -- dann zurueck auf 240, NICHT die Arbeiterzahl senken.
# 🗂️ Fassung davor: harness/queue_runner.sh.vor_maxb340
MAXB=${MAXB:-340}   # ueberschreibbar: MAXB=240 bash harness/queue_runner.sh

# ── Freien side-Tier finden ───────────────────────────────────────────────────
#
# ⛔ EIN HOCHZAEHLENDER ZAEHLER REICHT NICHT, und das hat am 18.08. einen Auftrag
#    verschluckt: der Zaehler fing nach jedem Runder-Neustart wieder bei 400 an,
#    mirror6k hielt side401 bereits, capped.sh wies mbv_on ab -- und die Zeile war
#    zu dem Zeitpunkt schon aus der Warteschlange genommen.
#
# ⛔ "Datei existiert" taugt auch nicht: die Lock-Dateien bleiben nach Jobende
#    liegen, es gibt hunderte.  Gefragt ist, ob der Lock GEHALTEN wird -- also
#    versuchsweise selbst greifen.
#
# ⚠️ Der Name MUSS auf side<Ziffern> passen.  capped.sh loest ueber das Muster
#    side[0-9]* auf; alles andere faellt auf *) durch und greift nach dem
#    MAIN-Lock (EYE/capped.sh:73-74).  Also keine sprechenden Tier-Namen.
next_tier(){
  local n=900
  while [ "$n" -lt 999 ]; do
    if flock -n "/tmp/delfin_side${n}_job.lock" true 2>/dev/null; then echo "$n"; return; fi
    n=$(( n + 1 ))
  done
  echo 999
}

say(){ echo "[$(date -u '+%F %T')] $*" >> "$LOG"; }

# Wie viele Bauer laufen gerade.
#
# ⛔ NICHT ueber Prozesszaehlung: "archive_" matcht meine eigenen Shell-Zeilen und
#    die rt_topo-Helfer und lag damit 283 statt 217 (18.08. gemessen).  Gezaehlt
#    wird die DEKLARIERTE Bauerzahl jedes laufenden loop.py aus /proc/PID/environ --
#    das ist exakt und immun gegen Helferprozesse.
busy(){
  local total=0 p v
  for p in $(pgrep -f "bin/python harness/loop\.py" 2>/dev/null); do
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^LOOP_PARALLEL=' | cut -d= -f2)
    [ -z "$v" ] && v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^EYE_PARALLEL=' | cut -d= -f2)
    case "$v" in ''|*[!0-9]*) v=0 ;; esac
    total=$(( total + v ))
  done
  echo "$total"
}

# ---- AUGENLAEUFE HABEN EIN EIGENES BUDGET (25.08.2026) -----------------------------
#
# WAS ES GEKOSTET HAT.  Ein Augenlauf verbraucht KEINE Bauer -- er liest ein fertiges
# Archiv und braucht nur Speicher (~5,5 G je Chunk).  `busy()` zaehlt ihn trotzdem
# gegen den BAUERdeckel, weil es EYE_PARALLEL mitrechnet.  Folge am 25.08.:
#   * die Schlange stand 18 STUNDEN still, weil die Kopfzeile (ein Augenlauf) 24
#     Arbeiter verlangte und 22 frei waren -- bei 1011 G freiem Speicher;
#   * die "Loesung", die Arbeiterzahl auf 10 zu senken, verdoppelte die Chunkgroesse
#     (Pool/Arbeiter: 5746/10 = 575 statt 239) und liess ALLE Chunks nach vier
#     Stunden in die Zeitgrenze laufen.  `rows_RV_picop6k_off.json`: 2 Bytes.
# Wartezeit gegen Totalausfall getauscht -- und die Ursache war eine Buchung, die
# eine Ressource zaehlt, die gar nicht verbraucht wird.
#
# ⇒ Augenlaeufe werden ab jetzt GETRENNT gezaehlt und gegen `MAXEYE` geprueft.  Das
#   ist kein hoeherer Deckel, sondern der richtige: der Engpass eines Augenlaufs ist
#   SPEICHER, und der Deckel je Lauf (Arbeiter*5,5+10 G) begrenzt ihn bereits.
#   `MAXEYE` verhindert nur, dass beliebig viele gleichzeitig laufen.
# ⚠ Die Chunkgroesse bleibt damit frei waehlbar -- niemand muss sie mehr verbiegen,
#   um einen Lauf starten zu duerfen.  Genau das war der Fehler.
MAXEYE=120        # gleichzeitige Augen-Chunks; 120 x 5,5 G = 660 G, passt in 1 TB

# ---- KORREKTUR DER ZEILE DARUEBER, GEMESSEN AM 25.08. ABENDS ----------------------
#
# Der Satz "ein Augenlauf verbraucht KEINE Bauer" stammt von mir, vom selben Tag, und
# er ist FALSCH.  Er stand auf dem Docstring von `_eye_parallel` ("the eye's per-system
# validate loop is serial (1 core)") -- gemessen habe ich ihn nie.
#
# GEMESSEN, zwei Stichproben ueber 60 s auf /proc/PID/stat (utime+stime):
#     392 Bauer      ->  242,0 Kerne   =  0,62 Kerne je Bauer
#      72 Augenchunks->  118,3 Kerne   =  1,64 Kerne je Chunk   (Maximum 5,50)
# Ein Augen-Chunk kostet also das 2,65-FACHE eines Bauers -- und wurde mit NULL gebucht.
# Jeder Chunk traegt dabei 128 Threads (3 Laeufe x 24 Chunks = 9216), von denen fast
# alle hungern; die Maschine lieferte 360 von 376 Kernen und war damit gesaettigt.
#
# WAS DIE BUECHER SAGTEN GEGEN DAS, WAS DA WAR:
#     Buch:     300 von 370 belegt, 70 frei
#     Wahrheit: 446 Bauer + 72 Chunks a 2,65  =  636 Bauereinheiten
# Also fast das Doppelte des Deckels, und die Schlange haette weiter gestartet.
#
# ⇒ Ein Augen-Chunk wird ab jetzt mit `EYEKOST` Bauereinheiten gebucht.  Aufgerundet
#   auf 3, nicht 2,65: bei einer Reserve rundet man zur sicheren Seite -- dieselbe
#   Regel wie beim Divisor 0,8.
# ⚠ Die Speicherschranke `MAXEYE` bleibt daneben bestehen.  Sie begrenzt eine ANDERE
#   Ressource; ein Augenlauf muss ab jetzt durch BEIDE Tore.
EYEKOST=3

busy_eye(){
  local total=0 p v
  for p in $(pgrep -f "bin/python harness/loop\.py" 2>/dev/null); do
    # Ein AUGENlauf hat EYE_PARALLEL, aber KEIN LOOP_PARALLEL.  Traegt er beides,
    # ist es ein Baulauf (der Bau setzt LOOP_PARALLEL) und gehoert nicht hierher.
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^LOOP_PARALLEL=' | cut -d= -f2)
    [ -n "$v" ] && continue
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^EYE_PARALLEL=' | cut -d= -f2)
    case "$v" in ''|*[!0-9]*) v=0 ;; esac
    total=$(( total + v ))
  done
  echo "$total"
}

# Belegte BAUEREINHEITEN -- Bauer zaehlen 1, Augen-Chunks zaehlen EYEKOST.
# Beide verbrauchen KERNE, und Kerne sind EIN Topf.  Vorher zaehlte diese Funktion
# nur die Bauer und meldete 300 von 370, waehrend 636 Einheiten liefen.
busy_build(){
  local total=0 p v
  for p in $(pgrep -f "bin/python harness/loop\.py" 2>/dev/null); do
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^LOOP_PARALLEL=' | cut -d= -f2)
    case "$v" in ''|*[!0-9]*) v=0 ;; esac
    total=$(( total + v ))
  done
  # Augen-Chunks zaehlen -- und zwar das MAXIMUM aus zwei Zaehlungen, weil jede fuer
  # sich ein Loch hat:
  #   * die laufenden Prozesse verfehlen einen Augenlauf, der gerade STARTET (er hat
  #     seine Chunks noch nicht angeworfen) -- ein Rennen, in dem der Runner sofort
  #     einen zweiten hinterherschickt;
  #   * die deklarierte Zahl verfehlt einen, der schon MERGT (Variable noch da,
  #     Chunks weg) und haelt Platz fest, den es nicht mehr braucht.
  local ec ed
  ec=$(pgrep -fc "weddell/eye\.py validate" 2>/dev/null)
  case "$ec" in ''|*[!0-9]*) ec=0 ;; esac
  ed=$(busy_eye)
  [ "$ed" -gt "$ec" ] && ec=$ed
  echo "$(( total + ec * EYEKOST ))"
}

say "Warteschlange gestartet.  Deckel $MAXB Bauereinheiten, Augen-Chunk zaehlt $EYEKOST."

SELF_SIG=$(sha256sum "$0" | cut -c1-16)   # fuer den Selbst-Neustart in der Schleife
while true; do
  # ── SELBST-NEUSTART BEI GEAENDERTER DATEI (06.09.2026, gemessen) ─────────────
  # bash parst die ganze while-Schleife beim Start; Aenderungen an dieser Datei
  # erreichen einen laufenden Runner NIE.  Der Fix vom 01.09. (Wert-Achsen nur
  # nach Namen suchen) war fuenf Tage lang wirkungslos: der Runner vom 28.08.
  # lief mit dem alten Code weiter und blockierte am 06.09. 65 min lang an
  # monocap19c (DELFIN_FFFREE_MONO_HEAVY_CAP=19) -- derselbe Fehler, den der Fix
  # behoben hatte.  ⇒ Ist die Datei geaendert und syntaktisch heil: exec neu.
  _sig_now=$(sha256sum "$0" | cut -c1-16)
  if [ "$_sig_now" != "$SELF_SIG" ]; then
    if bash -n "$0" 2>/dev/null; then
      say "Runner-Datei geaendert ($SELF_SIG -> $_sig_now) -- starte mich neu (exec)."
      exec bash "$0" "$@"
    else
      say "!! Runner-Datei geaendert, aber SYNTAXFEHLER -- laufe mit altem Code weiter."
      SELF_SIG=$_sig_now
    fi
  fi
  # Erste noch nicht gestartete Zeile holen (Kommentare und Leerzeilen weg).
  LINE=$(grep -vE '^\s*(#|$)' "$Q" 2>/dev/null | head -1)
  if [ -z "$LINE" ]; then
    say "Warteschlange leer -- beende mich."
    exit 0
  fi

  LABEL=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
  POOL=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
  FLAGS=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
  BAUER=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
  XENV=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$5); print $5}')

  # ---- WAS BAUT, WIRD ALS BAULAUF GEBUCHT -- NICHT, WAS "-" IN SPALTE 2 HAT ---------
  #
  # Die Spalte 2 sagt, wie die Zeile GESTARTET wird (Augenlauf: FLAGS ist die
  # vollstaendige Argumentzeile).  Sie sagt NICHT, was die Zeile VERBRAUCHT.  Eine
  # ABLATION steht mit "-" in Spalte 2, weil sie ihren Pool selbst mitbringt -- und
  # BAUT dann beide Arme.  Gebucht wurde sie trotzdem als Augenlauf.
  #
  # GEMESSEN an rhabl10k (25.08., waehrend es lief):
  #     deklariert   EYE_PARALLEL = 48
  #     tatsaechlich              146 Bauer  -- dreimal die Buchung, 429 Threads,
  #                                            doppelt so viel wie jeder andere Lauf
  # Die Maschine stand bei Last 1290 auf 384 Kernen.  Und weil Zeitlimits lastabhaengig
  # sind, traf die Ueberlast die beiden Arme eines A/B UNGLEICH (aromrad6k 229 gegen
  # 234 Zeitlimits) -- jede Differenz ist ein System, ueber das die LAST entschieden
  # hat und nicht der Mechanismus.  Die Ueberbuchung faelscht also Verdikte.
  #
  # Der Merker in der Zeile zu setzen (LOOP_PARALLEL in Spalte 5) hat genau einmal
  # funktioniert und war beim naechsten Mal vergessen.  Darum steht die Frage jetzt
  # im Runner: eine Zeile mit --ablate baut, Punkt.
  case " $FLAGS " in *" --ablate "*) ISABL=1 ;; *) ISABL=0 ;; esac
  if [ "$POOL" = "-" ] && [ "$ISABL" -eq 0 ]; then ISEYE=1; else ISEYE=0; fi

  # ---- KAPAZITAET AUS DEM RICHTIGEN TOPF (25.08.2026) ------------------------------
  # Ein AUGENLAUF wird gegen `MAXEYE` geprueft (Speicher), ein BAULAUF gegen `MAXB`
  # (Kerne).  Vorher lief beides gegen `MAXB`, obwohl ein Augenlauf keinen einzigen
  # Bauer verbraucht -- das hat die Schlange 18 Stunden blockiert und mich dazu
  # gebracht, die Chunkgroesse zu verbiegen, was die Nachlese dann getoetet hat.
  # ⚠ `busy` bleibt fuer das Protokoll erhalten: die Gesamtzahl ist die Zeile, an der
  #   man eine Ueberbuchung ueberhaupt erkennt (siehe die Ablationen, die 48 buchen
  #   und 148 nehmen).
  # ⚠ `$FREI` ist IMMER in der Einheit der Zeile, die gerade geprueft wird: bei einem
  #   Baulauf in Bauern, bei einem Augenlauf in Augen-Arbeitern.  `busy_build` rechnet
  #   dagegen in BAUEREINHEITEN (ein Augen-Chunk = EYEKOST davon), weil Kerne EIN Topf
  #   sind.  Ein Augenlauf muss durch BEIDE Tore -- Kerne und Speicher -- und der
  #   engere gewinnt; welcher es war, steht in der Wartezeile.
  B=$(busy)
  BB=$(busy_build)
  if [ "$ISEYE" -eq 1 ]; then
    BE=$(busy_eye)
    _fk=$(( (MAXB - BB) / EYEKOST ))     # freie Kerne, in Augen-Arbeitern
    _fs=$(( MAXEYE - BE ))               # freier Speicher, in Augen-Chunks
    if [ "$_fk" -lt "$_fs" ]; then FREI=$_fk; ENG="Kerne"; else FREI=$_fs; ENG="Speicher"; fi
    KAP="Augen-Chunks $BE/$MAXEYE, Einheiten $BB/$MAXB, Engpass $ENG"
  else
    FREI=$(( MAXB - BB ))
    KAP="Einheiten $BB/$MAXB"
  fi

  # ---- EINE ZEILE, DIE TEURER IST ALS DER DECKEL, WARTET SONST EWIG ----------------
  #
  # Der Kopf wird geprueft, passt nie, der Runner schlaeft 180 s und probiert
  # DIESELBE Zeile erneut -- fuer immer, und alles dahinter mit ihr.  Von aussen ist
  # das von einem toten Prozess nicht zu unterscheiden; genau so hat die Schlange am
  # 25.08. achtzehn Stunden gestanden.  Frueher konnte das nicht passieren, weil
  # jeder Arbeiter eine Einheit zaehlte; seit ein Augen-Chunk EYEKOST kostet, schon:
  # 96 Augen-Arbeiter waeren 288 Einheiten und damit teurer als der ganze Deckel.
  #
  # ⇒ Das ist ein Fehler in der ZEILE, kein Warten.  Laut abweisen, nicht schlafen.
  #   Die Zeile bleibt stehen (nicht stillschweigend verworfen), aber der Runner geht
  #   an ihr vorbei, statt die ganze Schlange an ihr aufzuhaengen.
  # ⚠ NICHT die Zeile im Speicher austauschen und weiterrechnen -- FREI und KAP sind
  #   dann noch in der Einheit der ALTEN Zeile.  Stattdessen wird die unmoegliche
  #   Zeile in der DATEI auskommentiert (nicht geloescht, wie bei gk10k) und die
  #   Schleife faengt sauber von vorn an.
  if [ "$ISEYE" -eq 1 ]; then _kost=$(( BAUER * EYEKOST )); else _kost=$BAUER; fi
  if [ "$_kost" -gt "$MAXB" ]; then
    say "  !! $LABEL UNMOEGLICH -- braucht $_kost Bauereinheiten, der Deckel ist $MAXB."
    say "     Arbeiterzahl senken (ein Augen-Chunk zaehlt $EYEKOST) oder MAXB heben."
    say "     Zeile wird AUSKOMMENTIERT, nicht geloescht -- sonst haengt die ganze Schlange daran."
    awk -v l="$LINE" '$0==l {print "#!! UNMOEGLICH (Deckel): " $0; next} {print}' "$Q" > "$Q.tmp" \
      && mv "$Q.tmp" "$Q"
    continue
  fi

  if [ "$FREI" -lt "$BAUER" ]; then
    # ── KOPF-BLOCKADE: ein AUGENLAUF darf vorbei, ein BAULAUF nie ───────────────
    # Gefunden 20.08.  `head -1` (:76) nimmt immer nur die oberste Zeile; passt sie
    # nicht, schlaeft der Runner 180 s und probiert DIESELBE erneut.  Ein Augenlauf
    # (POOL "-"), der gar keine Bauer braucht, kam damit nie dran, solange irgendein
    # Baulauf ueber ihm auf freie Bauer wartete -- obwohl er eine voellig ANDERE
    # Ressource belegt (Speicher, und davon ist ein Terabyte frei).
    #
    # ⚠ DIE PRIORITAET BLEIBT UNANGETASTET.  Vorgezogen wird ausschliesslich, was in
    # die RESTluecke passt, die der wartende Baulauf ohnehin nicht nutzen kann.
    # Bauläufe behalten untereinander strikte Reihenfolge -- sonst waere aus einer
    # Warteschlange nach Erwartungswert eine nach Bequemlichkeit geworden.
    _vor=""
    while IFS= read -r _cand; do
      [ -n "$_cand" ] || continue
      _cp=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
      [ "$_cp" = "-" ] || continue
      # ⚠ Eine ABLATION hat auch "-" in Spalte 2, BAUT aber.  Sie darf hier NICHT
      #   vorgezogen werden: die Restluecke, um die es geht, ist Speicher, und eine
      #   Ablation braucht Kerne.  Genau diese Verwechslung hat rhabl10k 146 Bauer
      #   nehmen lassen, wo 48 gebucht waren.
      _cf=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
      case " $_cf " in *" --ablate "*) continue ;; esac
      _cb=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
      # ⚠ `$FREI` steht hier in BAUERN (der Kopf ist ein Baulauf), der Kandidat zaehlt
      #   aber in Augen-Arbeitern -- und einer davon kostet EYEKOST Bauereinheiten.
      #   Ohne die Umrechnung wird ein Augenlauf in eine Luecke gezogen, die dreimal
      #   zu klein ist.  Genau so kam rhabl10k in eine Luecke von 70.
      [ $(( _cb * EYEKOST )) -le "$FREI" ] 2>/dev/null || continue
      _vor="$_cand"; break
    done <<EOF
$(grep -vE '^\s*(#|$)' "$Q" 2>/dev/null | tail -n +2)
EOF

    # ── UND DER UMGEKEHRTE FALL: EIN AUGENLAUF BLOCKIERT DIE BAULAEUFE ──────────
    #
    # Neu am 26.08., und erst durch die ehrliche Buchung moeglich geworden.  Solange
    # ein Augen-Arbeiter eine Einheit zaehlte, war ein Augenlauf billig; seit er
    # EYEKOST kostet, ist eine Nachlese mit 72 Arbeitern 216 von 240 Einheiten.  Sie
    # passt also erst, wenn die Maschine FAST LEER ist -- und blockiert bis dahin als
    # Kopfzeile elf Bauläufe hinter sich.
    #
    # GERECHNET am 26.08. 05:07 auf dem echten Stand: dplane6k gibt in ~3 h 48
    # Einheiten frei, gkfam6kb in ~15 h weitere 60.  Fuer RVpicopB (216) reicht
    # beides nicht; die naechsten rund 23 Stunden waere die Maschine zunehmend leer
    # gelaufen, waehrend bbre6k (22 Einheiten!) daneben gewartet haette.
    #
    # ⚠ DIE PRIORITAET DER BAULAEUFE UNTEREINANDER BLEIBT STRIKT.  Vorgezogen wird
    #   nur der ERSTE passende Baulauf, und nur an einem Augenlauf vorbei.  Damit
    #   gilt weiter, was oben steht: keine Warteschlange nach Bequemlichkeit.
    if [ -z "$_vor" ] && [ "$ISEYE" -eq 1 ]; then
      while IFS= read -r _cand; do
        [ -n "$_cand" ] || continue
        _cp=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
        _cf=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
        _cabl=0; case " $_cf " in *" --ablate "*) _cabl=1 ;; esac
        # Nur BAULAEUFE -- ein anderer Augenlauf ist oben schon geprueft worden.
        [ "$_cp" != "-" ] || [ "$_cabl" -eq 1 ] || continue
        # ⛔ NUR DER ERSTE BAULAUF, egal ob er passt.  Erste Fassung nahm den ersten
        #    PASSENDEN -- und hat damit am 26.08. 10:16 bbre6k (22) an arylabl6k (48)
        #    vorbeigezogen, weil nur 36 Einheiten frei waren.  Das ist genau die
        #    Warteschlange nach Bequemlichkeit, gegen die die Regel oben steht: unter
        #    Bauläufen bleibt die Reihenfolge STRIKT.  Passt der erste nicht, wird
        #    gewartet -- die Luecke ist gleich groesser, ein falsch gesetzter
        #    Erwartungswert bleibt.
        _cb=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
        if [ "$_cb" -gt $(( FREI * EYEKOST )) ] 2>/dev/null; then
          say "  Kopf $LABEL passt nicht, erster Baulauf $(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}') braucht $_cb von $(( FREI * EYEKOST )) -- warte (Reihenfolge bleibt strikt)"
          break
        fi
        # ⚠ `$FREI` steht hier in AUGEN-ARBEITERN (der Kopf ist ein Augenlauf), der
        #   Kandidat zaehlt in Bauern.  Also beide in Einheiten vergleichen.
        [ "$_cb" -le $(( FREI * EYEKOST )) ] 2>/dev/null || continue
        say "  Kopf $LABEL wartet auf Kerne ($BAUER Arbeiter = $(( BAUER * EYEKOST )) Einheiten) -- ziehe BAULAUF vor"
        _vor="$_cand"; break
      done <<EOF
$(grep -vE '^\s*(#|$)' "$Q" 2>/dev/null | tail -n +2)
EOF
    fi

    if [ -n "$_vor" ]; then
      _vl=$(echo "$_vor" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
      say "  Kopf $LABEL passt nicht ($BAUER noetig, $FREI frei) -- ziehe $_vl vor"
      LINE="$_vor"
      LABEL=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
      POOL=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
      FLAGS=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
      BAUER=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
      XENV=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$5); print $5}')
      # ⛔ DIE ART DER ZEILE MUSS MIT.  Solange hier nur AUGENLAEUFE vorgezogen wurden,
      #   stimmte `ISEYE=1` nach dem Tausch zufaellig weiter.  Seit auch ein BAULAUF
      #   vorgezogen werden kann, ist es falsch -- und zwar folgenreich: der Deckel
      #   waere nach der Augenformel bemessen und der Start liefe durch den
      #   Augenzweig, der FLAGS als vollstaendige Argumentzeile behandelt.  Ein
      #   Baulauf, so gestartet, baut nichts und stirbt an "usage:".
      case " $FLAGS " in *" --ablate "*) ISABL=1 ;; *) ISABL=0 ;; esac
      if [ "$POOL" = "-" ] && [ "$ISABL" -eq 0 ]; then ISEYE=1; else ISEYE=0; fi
    else
      # ---- EIN STUMMES WARTEN IST VON EINEM ABSTURZ NICHT ZU UNTERSCHEIDEN ---------
      # Am 25.08. stand die Schlange 18 STUNDEN, ohne eine einzige Zeile zu schreiben:
      # die Kopfzeile passte nicht, kein Augenlauf liess sich vorziehen, also schlief
      # der Runner wortlos und probierte dieselbe erneut.  Von aussen sah das exakt
      # aus wie ein toter Prozess.  Jetzt meldet er periodisch, WORAUF er wartet --
      # aber nur alle ~30 Minuten (jede zehnte Runde), damit das Protokoll nicht
      # zulaeuft und die echten START-Zeilen darin untergehen.
      _wartezaehler=$(( ${_wartezaehler:-0} + 1 ))
      if [ $(( _wartezaehler % 10 )) -eq 1 ]; then
        say "  … wartet: Kopf $LABEL braucht $BAUER, frei $FREI ($KAP).  Kein Augenlauf vorziehbar."
      fi
      sleep 180
      continue
    fi
  fi

  # ── RIEGEL: EXISTIERT DIE ACHSE IM ZIELBAUM UEBERHAUPT? ──────────────────────
  #
  # Am 20.08. starb hplace6k an "REACH 0/24", und die Ursache war banal:
  # _h_placement.py existiert NUR im dev-Baum, die Warteschlange setzte aber kein
  # DELFIN_SRC und lief gegen den Champion.  Dort gibt es weder Modul noch Schalter.
  # ligdof6k, aromrad6k und sp3veto6k waeren ihm gefolgt -- drei weitere Fehlstarts.
  #
  # Ein Lauf, dessen Schalter im Zielbaum nicht vorkommt, kann per Konstruktion
  # keine Reichweite haben.  Er kostet dann eine Sonde (Stunden!) und meldet eine
  # "Nullwirkung", die eine Aussage ueber die VERDRAHTUNG ist, nicht ueber die Idee --
  # exakt die Verwechslung, gegen die die Sonde gebaut wurde.
  if [ "$POOL" != "-" ]; then
    _tree=$(echo " $XENV " | sed -n 's/.*DELFIN_SRC=\([^ ]*\).*/\1/p')
    [ -z "$_tree" ] && _tree=$HOME/ComPlat/DELFIN
    # ── WERT-ACHSEN: NUR DER NAME WIRD GESUCHT (01.09.2026, gemessen) ──────────
    # `loop.py` versteht `FLAG=WERT` seit dem 28.08. (`_norm` schneidet bei "=" ab,
    # loop.py:5030). Diese Pruefung hier tat es NICHT: sie grepte den ganzen Token
    # samt "=10.0" im Zielbaum, fand ihn nie und startete die Zeile nicht.
    # ⚠️ SCHLIMMER ALS VERSCHWENDET: die Entnahme aus der Warteschlange steht erst
    #    unten (:505), also NACH dieser Pruefung. Eine Wert-Achse blieb damit
    #    liegen, wiederholte sich alle 30 s und BLOCKIERTE als Kopfzeile alles
    #    dahinter -- ohne je zu starten.  Gefunden an `shapemax6k`
    #    (DELFIN_FFFREE_SHAPE_MAX=10.0, QUEUE.txt:4027, 48 Arbeiter).
    # ⇒ Nur der NAME wird gesucht; der Wert ist Sache von loop.py.
    _miss=""
    for _f in $(echo "$FLAGS" | tr ',' ' '); do
      _fname=${_f%%=*}
      grep -rqs -- "$_fname" "$_tree/delfin/" || _miss="$_miss $_f"
    done
    if [ -n "$_miss" ]; then
      say "  !! $LABEL NICHT GESTARTET -- Achse(n)$_miss existieren nicht in $_tree"
      say "     Entweder DELFIN_SRC in der Zeile setzen oder den Schalter in den Zielbaum bringen."
      say "     Zeile AUSKOMMENTIERT (#!! NICHT STARTBAR) -- sonst blockiert sie als Kopf alles dahinter."
      # 06.09.2026: Bis hier war "NICHT zurueckgelegt" eine Unwahrheit -- die Zeile
      # wurde nie ENTNOMMEN (Entnahme steht erst unten), blieb Kopf und blockierte
      # alles dahinter, alle 30 s neu.  Jetzt wird sie auskommentiert (wie beim
      # Deckel-Fall), damit die Schlange weiterlaeuft; von Hand pruefen und
      # reparieren.
      awk -v l="$LINE" '$0==l {print "#!! NICHT STARTBAR (Schalter fehlt im Zielbaum): " $0; next} {print}' "$Q" > "$Q.tmp" \
        && mv "$Q.tmp" "$Q"
      sleep 30
      continue
    fi
  fi

  # ── Deckel.  ZWEI FORMELN, und die Verwechslung hat am 18.08. einen Lauf gekostet. ──
  #
  #  BAULAUF   : BAUER * 1,5 / 0,8   -- 1,5G je Bauer, Divisor 0,8 ist die OOM-Reserve.
  #  AUGENLAUF : ARBEITER * 5,5 + 10 -- das Auge braucht ~5,5G je Chunk.  Wird der Deckel
  #              danach NICHT bemessen, drosselt loop.py die Fanout still auf 1 und der
  #              Lauf verhungert: "eye fan-out 128 -> 1: cgroup ceiling 15G / ~5,5G per
  #              chunk".  Genau so starb pcbv nach 14 400 s -- an SPEICHER, nicht an Kernen.
  #
  # Ein Augenlauf wird an POOL == "-" erkannt; dann ist FLAGS die vollstaendige
  # Argumentzeile fuer loop.py (z.B. "--revalidate SRC --label DST").
  if [ "$POOL" = "-" ]; then
    # ⚠ DER DECKEL MUSS DIE RESERVE ENTHALTEN, DIE loop.py SELBST VERLANGT.
    #   loop.py:1312 rechnet `_mem_par = _cg_gb * 0,6 / 5,5` -- also nur 60 % der Decke,
    #   weil Eltern und Detektoren auch Speicher halten.  Die Formel hier gab 24*5,5+10
    #   = 142 G, und loop.py leitete daraus 15 Chunks ab und SAGTE das auch:
    #       eye fan-out 128 -> 15: cgroup ceiling 142G / ~5.5G per chunk
    #   Weil die Zeile aber EYE_PARALLEL=24 setzt, wurde die eigene Warnung ueberstimmt
    #   und 24 Chunks liefen gegen eine Decke, die fuer 15 bemessen war.  Genau so ist
    #   der HIST1K-Bodenlauf zweimal gestorben -- ueberlebter Bau, OOM im Auge.
    #   Jetzt bekommt der Deckel dieselbe Reserve, die loop.py annimmt.
    CAP=$(awk -v b="$BAUER" 'BEGIN{printf "%d", b*5.5/0.6+10}')
    # ⚠ Die Ablation behaelt bewusst die AUGENformel: sie baut UND liest, braucht also
    #   beides.  Sie ist die groessere der zwei Zahlen (48 Bauer: 274 G gegen 91 G).
    #   Nur der NAME wird richtiggestellt -- die START-Zeile soll nicht luegen.
    if [ "$ISABL" -eq 1 ]; then KIND="Ablation (baut)"; else KIND="Augenlauf"; fi
  else
    # ⚠️🔴 DIESELBE LUECKE WIE OBEN -- HIER ABER NOCH OFFEN (gemessen 31.08.2026).
    #
    # Der Augenzweig darueber wurde repariert: sein Deckel traegt seit dem die Reserve,
    # die `loop.py` selbst annimmt (`b*5.5/0.6+10`).  Der BAUZWEIG hier wurde NICHT
    # mitgezogen -- und ein Baulauf hat AUCH eine Augenphase.
    #
    #   Deckel hier          48 Bauer -> int(48*1.5/0.8)+1 =  91 G   (fuer das BAUEN bemessen)
    #   Startzeile setzt     EYE_PARALLEL=24                          (fest, siehe unten)
    #   Augenphase braucht   24 x 5.5 G                    = 132 G   = 145 % des Deckels
    #
    # `loop.py:1956` wuerde daraus selbst 9 Chunks ableiten (91*0.6/5.5) und das auch
    # SAGEN -- aber `EYE_PARALLEL=24` uebersteuert die eigene Warnung, genau der
    # Mechanismus, den der Kommentar im Augenzweig als Todesursache des
    # HIST1K-Bodenlaufs benennt (zweimal OOM, ueberlebter Bau).
    #
    # 📏 ZUM VERGLEICH, gemessen an den zwei Laeufen, die gerade ihre Verdikte liefern:
    #   `mirrleg6k` und `torsff6k` laufen mit Deckel 110 G und EYE_PARALLEL=20,
    #   also 20 x 5.5 = 110 G = 100 % -- ohne Reserve, aber nicht darueber.  Der
    #   HEUTIGE Baupfad waere mit 145 % schlechter als das, was dort gerade laeuft.
    #
    # ⛔ NICHT EINSEITIG GEAENDERT, und der Grund gehoert dazu.  Es gibt zwei Fixe:
    #   (a) Deckel anheben auf `24*5.5/0.6+10` = 230 G statt 91 G.  Sicher, aber jeder
    #       Baulauf reserviert dann das 2,5-fache und es passen viel weniger nebeneinander.
    #   (b) `EYE_PARALLEL` auf dem Baupfad NICHT setzen und `loop.py` seine eigenen
    #       9 Chunks ableiten lassen.  Kostet ~2,7-fache Augenzeit je Baulauf.
    # Beides verschiebt den Durchsatz der ganzen Maschine, und das ist eine
    # Nutzerentscheidung, keine Aufraeumarbeit.  Was OHNE Durchsatzfolge gemacht wurde:
    # `loop.py` MELDET die Uebersteuerung ab 31.08. mit Bedarf, Prozentsatz und dem
    # ausdruecklichen Hinweis, wenn der Puffer weg ist.  Ab jetzt steht es im Log.
    # ⚠ RUECKLAUF (register #428/#433, 14.09.2026): ein --ab-Lauf hat nach dem Bau eine
    # Ruecklaufphase mit RT_PARALLEL (Vorgabe 64) Arbeitern, und die passt NICHT unter den
    # Baudeckel: tfdlokal6k starb dort unter 91 G (OOM), declashH6k/mirrfix6k und die
    # Welle ueberlebten nur, weil der Nutzer die Scopes von Hand auf 250 G gesetzt hat
    # (waehrend des Baus lagen sie bei 1-10 G).  MemoryMax ist eine OBERGRENZE, keine
    # Reservierung -- ein hoeherer Deckel kostet keinen Durchsatz, er verhindert nur den
    # Tod in der letzten Phase.  Deckel = max(Baudeckel, RT_PARALLEL*3,5 + 10 G).
    CAP=$(awk -v b="$BAUER" -v rt="${RT_PARALLEL:-64}" \
          'BEGIN{c=int(b*1.5/0.8)+1; r=int(rt*3.5)+10; printf "%d", (c>r?c:r)}')
    KIND="Baulauf"
  fi
  TIER=$(next_tier)

  # ⚠ `$KAP` nennt den TOPF, aus dem gerechnet wurde (Bauer oder Augen-Chunks), und
  # `$B` die GESAMTbelegung.  Weichen die auffaellig voneinander ab, bucht eine Zeile
  # falsch -- genau so sind die Ablationen aufgefallen, die 48 buchen und 148 nehmen.
  say "START $LABEL ($KIND) -- $BAUER Arbeiter, Deckel ${CAP}G, side${TIER}, Pool $POOL, Achse $FLAGS ($KAP, $FREI frei; gesamt belegt $B)"

  # Zeile aus der Warteschlange nehmen BEVOR gestartet wird, damit ein
  # Neustart des Runners den Auftrag nicht doppelt anwirft.
  grep -vxF "$LINE" "$Q" > "$Q.tmp" && mv "$Q.tmp" "$Q"
  echo "$(date -u '+%F %T') | $LINE" >> "$DONE"

  if [ "$POOL" = "-" ]; then
    # Augenlauf: FLAGS ist die vollstaendige Argumentzeile, kein --ab.
    #
    # ⚠ EINE ABLATION BAUT.  Ohne LOOP_PARALLEL faechert ihr Bau auf seine eigene
    #   Vorgabe auf (aus dem Speicherdeckel abgeleitet) statt auf die gebuchte Zahl,
    #   und `busy_build` kann sie nicht sehen -- eine Zahl, die nirgends gesetzt ist,
    #   laesst sich nicht erraten.  Darum wird sie hier IMMER gesetzt, unabhaengig
    #   davon, ob jemand daran gedacht hat, sie in Spalte 5 zu schreiben.
    _ABLENV=""
    [ "$ISABL" -eq 1 ] && _ABLENV="LOOP_PARALLEL=$BAUER"
    nohup env $XENV $_ABLENV EYE_PARALLEL="$BAUER" \
      EYE/capped.sh --tier "side${TIER}" "${CAP}G" -- \
      python harness/loop.py $FLAGS \
      > "results/${LABEL}.log" 2>&1 &
  else
    # ⛔ --reuse-build WIEDER ENTFERNT (19.08. 11:20) -- ich hatte es um 10:00 als
    #    Rettung fuer Neustarts eingebaut.  Es rettet nicht, es KAPPT:
    #    `_has_build` (loop.py:3398) gibt True zurueck, sobald das Archiv
    #    EXISTIERT und MINDESTENS EINE .xyz enthaelt.  Ein TEILarchiv gilt damit
    #    als fertiger Bau, und der Lauf ueberspringt das Bauen vollstaendig.
    #    Gemessen an planar6kb: nach dem Neustart uebernahm es die 1652 vorhandenen
    #    Systeme und ging sofort in die Augenphase -- Verdikt auf n=1655 statt
    #    6000, also unter der 5000er-Landeschwelle.
    #    Der Kommentar in loop.py:131 sagt es selbst: "per-ARCHIVE and
    #    all-or-nothing".  Es ist fuer das WIEDERHOLEN eines identischen Laufs
    #    gedacht, nicht fuer das FORTSETZEN eines abgebrochenen.
    #    Ein Neustart baut jetzt wieder vollstaendig -- langsamer, aber richtig.
    # ── BAU-CACHE AN (19.08. 11:40) — der groesste Durchsatzhebel, den es gab ──
    #
    # In JEDEM A/B ist der OFF-Arm der Champion, also in allen Laeufen dieselbe
    # Rechnung.  Der Cache war gebaut, aber in KEINEM laufenden Job gesetzt
    # (gemessen: sechs von sechs "NICHT GESETZT").  Sein Kommentar nennt genau
    # diesen Fall: "the normal case -- when two A/Bs share the same champion
    # baseline".
    #
    # Er ist inhaltsadressiert: der Schluessel deckt mtime+Groesse JEDER
    # delfin/**/*.py, die Thread-Variablen (mehrfaedige Summen re-assoziieren,
    # und der Konformer-Dedup entscheidet auf einer RMSD-SCHWELLE) und JEDE
    # DELFIN_/WEDDELL_/LOOP_-Variable.  Ein Patch invalidiert konservativ.
    # Bei Feuer- oder Ausstiegsspur schaltet er sich SELBST ab (loop.py:150-157) --
    # ein Treffer baut nicht, und was nicht baut, kann nicht feuern.
    #
    # ⚠️ BEIM ABLESEN: ein Lauf MIT Cache ist nicht mit einem OHNE vergleichbar,
    #    wenn man Laufzeiten vergleicht.  Genau das war am 12.08. der
    #    "Schnellpool" -- ein Cache-Artefakt, kein schneller Pool.
    # OFF-Feld (24.09.2026, #476): QUEUE_OFF_FLAGS=A,B in EXTRA_ENV -> --off fuer BEIDE Arme (Diagnose-A/B
    # mit abgeschaltetem Champion-Flag; loop.py:6581 gibt --off an beide Arme).  Leer -> wie bisher.
    OFFF=$(printf '%s' "$XENV" | grep -o 'QUEUE_OFF_FLAGS=[^ ]*' | cut -d= -f2)
    nohup env $XENV LOOP_PARALLEL="$BAUER" EYE_PARALLEL=24 \
      LOOP_BUILD_CACHE="$PWD/results/_buildcache" \
      EYE/capped.sh --tier "side${TIER}" "${CAP}G" -- \
      python harness/loop.py --pool "$POOL" --label "$LABEL" --config champion \
        --on "$FLAGS" --off "$OFFF" --ab \
      > "results/${LABEL}.log" 2>&1 &
  fi

  # ⚠ $! MUSS HIER STEHEN, unmittelbar nach dem Start und VOR jedem weiteren Befehl --
  # es gilt fuer den zuletzt in den Hintergrund geschickten Job und ist eine bewegliche
  # Groesse.  Weiter unten abgefragt haette es irgendwann etwas anderes bezeichnet.
  PID=$!
  say "  -> angeworfen, PID $PID"

  # ── Selbstheilung: weist capped.sh ab, kommt die Zeile ZURUECK in die Schlange ──
  # Am 18.08. ging mbv_on verloren, weil die Zeile vor dem Start entnommen wurde und
  # der Lauf dann am Tier-Lock scheiterte.  Entnehmen VOR dem Start bleibt richtig
  # (sonst wirft ein Runner-Neustart den Auftrag doppelt an) -- also muss der
  # Fehlschlag die Zeile zurueckgeben.
  # ⚠️ NICHT NUR "REFUSED" PRUEFEN.  Am 18.08. starb stereoff6k nach fuenf Minuten am
  #    Achsenwaechter ("UNDECLARED AXIS: ... set in the environment but not a champion
  #    flag and not in --on/--off") -- capped.sh hatte den Lock vergeben, der Lauf lief
  #    an, und loop.py stieg danach aus.  Die alte Pruefung sah nur capped.sh und
  #    meldete Erfolg.  Ein zurueckgelegter Auftrag ist harmlos; ein verschluckter nicht.
  # ⚠️ 24.08.: HIER STAND "UNDECLARED AXIS" IM MUSTER, UND DAS WAR EINE WARNUNG, KEIN
  #    ABBRUCH.  loop.py druckt diese Zeile auf BEIDEN Wegen -- danach entscheidet
  #    LOOP_ALLOW_EXTRA_AXES, ob es mit "REFUSING." aussteigt (:3158) oder mit
  #    "-- proceeding" weiterlaeuft (:3161).  picopgate6k lief um 13:03 sauber an,
  #    baute mit 34 Bauern -- und der Runner schrieb ihn 45 s spaeter als
  #    "FEHLGESCHLAGEN beim Start" ins Log und ging zur naechsten Zeile.  Ein Muster,
  #    das den WARNTEXT trifft statt den ABBRUCH, meldet jeden bewusst erlaubten
  #    Sonderfall als Fehlschlag.
  #    ⇒ Gematcht wird jetzt die Abbruchzeile selbst: REFUSING (loop.py) und REFUSED
  #      (capped.sh).  Die Warnung allein zaehlt nicht mehr.
  #    ⇒ UND ein zweites, textunabhaengiges Zeichen: lebt der Prozess nach 45 s nicht
  #      mehr, ist der Start gescheitert -- egal, was im Log steht.  Damit faellt die
  #      Erkennung nicht wieder aus, wenn jemand eine Meldung umformuliert.
  sleep 45
  _tot=0; kill -0 "$PID" 2>/dev/null || _tot=1
  # Ein Lauf, der in unter 45 s REGULAER fertig wurde (61 Systeme aus dem Baucache, 42 s,
  # rc=0 -- NT_alt2 am 14.09., register #449), ist kein Fehlstart: der Exit-Code zaehlt,
  # nicht die Lebensdauer.
  if [ "$_tot" = 1 ] && grep -q "job exited rc=0" "results/${LABEL}.log" 2>/dev/null; then
    say "  $LABEL war nach unter 45 s regulaer fertig (rc=0) -- kein Fehlstart"
    _tot=0
  fi
  if grep -qE "REFUSED|REFUSING|^usage:|Traceback" "results/${LABEL}.log" 2>/dev/null || [ "$_tot" = 1 ]; then
    say "  !! $LABEL FEHLGESCHLAGEN beim Start:"
    if [ "$_tot" = 1 ]; then
      say "     Prozess $PID lebt nach 45 s nicht mehr (textunabhaengiges Zeichen)"
    fi
    say "     $(grep -m1 -E 'REFUSED|REFUSING|^usage:|Traceback' "results/${LABEL}.log" 2>/dev/null | cut -c1-160)"
    say "     -> Zeile NICHT zurueckgelegt (der Fehler wiederholt sich sonst endlos); von Hand pruefen"
    sleep 30
    continue
  fi

  sleep 280     # dem Lauf Zeit geben, seine Bauer hochzufahren, bevor neu gezaehlt wird
done
