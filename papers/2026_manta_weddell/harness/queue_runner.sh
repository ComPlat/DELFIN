#!/bin/bash
# ============================================================================
#  QUEUE — keeps the machine busy without overbooking it
#
#  Reads QUEUE.txt line by line.  As soon as enough builders are free, the
#  next job starts.  Nothing is deleted: finished lines move to
#  QUEUE_DONE.txt, the file itself stays whole.
#
#  Line format (| separated):
#     LABEL | POOL | ON_FLAGS | BAUER | EXTRA_ENV
#
#  ⛔ RULES THAT STAND HERE IN CODE, NOT IN MEMORY:
#     * Cap = BAUER * 1.5 / 0.8, rounded up, ALWAYS with the G suffix
#       (a bare 450 would mean 450 BYTES).  The divisor 0.8 is the OOM reserve
#       and is nowhere lowered here.
#     * Builders are counted ONLY via "archive_<label>" / "probe_<label>" --
#       "label X" matches waiting processes and guards and lies.
#     * Every job gets its OWN side tier, otherwise they block each other
#       on the capped.sh lock.
#     * Only loop.py via capped.sh.  No inline python.
# ============================================================================
set -u
cd $HOME/agent_workspace/MANTA2 || exit 1

Q=harness/QUEUE.txt
DONE=harness/QUEUE_DONE.txt
LOG=results/queue_runner.log
# ---- THE BUILDER CAP STOOD AT ONE CORE PER BUILDER.  THEY NEED 1.5 (25.08.) --------
#
# 370 meant: 384 cores, some headroom, one core per builder.  The last part is wrong.
# `loop.py:552` gives every build `_tpb = (Kerne-8) // eigenes LOOP_PARALLEL` threads --
# i.e. 7 at 48 builders.  EVERY run computes as if it owned the machine
# alone; with seven simultaneous runs it multiplies.
#
# MEASURED on 25.08. at 446 builders:
#     delivered            0.62 cores per builder
#     gkfam6kb earlier     40 min per build (60 builders, 4200 systems in 46.7 h)
#     gkfam6kb now         94 min per build                 -> factor 2.35
#     so the need          0.62 x 2.35 = ~1.46 cores per builder
#   ⇒ honest cap          376 / 1.46 = 258.  Set: 240, rounded to the safe side,
#     because the 2.35 is a LOWER bound -- the comparison period also ran under load.
#
# WHAT THE OLD NUMBER DID.  Runtime of the 446 builds at work:
#     p50 48 min · p75 77 · p90 104 · p99 214    against a time limit of 120 min
# 16.8 % sat above 90 minutes.  Without overbooking p90 would sit at ~44 min.  The
# overbooking does not only make the runs slow, it KILLS systems at the
# time limit -- and unequally in both arms.  That is exactly the flicker.
#
# ⚠ TO CHECK, NOT DECIDED HERE (task 72): the root is `_tpb`.  The
#   comment at loop.py:548 says itself that threads in the build only pay off with
#   DELFIN_FFFREE_DET_CLASSIFY_PAR -- and it sat at 0 in all seven running
#   processes.  A `LOOP_THREADS_PER_BUILD=1` in the line would push the need
#   toward ~1 core.  But it changes the reduction order and possibly results;
#   that belongs in front of an A/A test, not into this commit.
# ── CAP 240 -> 340 (28.08.2026, on the user's instruction) ────────────────
#
# MEASURED, what 240 really meant: at full booking (238 of 240) the machine ran on
# 119 of 384 cores = 31 %.  A booked unit really costs about 0.50 cores, so the
# cap corresponded to ~120 cores -- roughly a third.
# The largest share was eaten by the eye runs: 56 chunks x EYEKOST 3 = 168
# units = 70 % of the cap.
#
# ⚠️ WHY `EYEKOST` WAS NOT LOWERED INSTEAD.  The chunk-to-builder ratio was
#    measured twice and tipped from 2.65 (25.08., machine saturated) to 0.71
#    (27.08., half empty).  BOTH measurements are right: cores per process
#    measures under saturation the ALLOCATION, not the need.  A recalibration
#    from either number would be the same mistake as on 25.08., which sent ALL
#    chunks into the time limit.  The cap is the more honest knob: it only says
#    how much machine may be used.
#
# ⚠️ THE RISK IS NOT OOM, BUT OVERDRAWN CORES.  Memory was, at the time of the
#    change, plentiful with 1098 of 1511 G free; the eye caps (workers x 5.5 + 10 G)
#    bound it per run anyway.  With 340 units x 0.50 cores, ~170 of 384 cores are
#    to be expected.
#    ⛔ If eye chunks then run into the time limit in droves, the cap is too high
#       -- then back to 240, NOT a lower worker count.
# 🗂️ Previous version: harness/queue_runner.sh.vor_maxb340
MAXB=${MAXB:-340}   # override: MAXB=240 bash harness/queue_runner.sh

# ── Find a free side tier ───────────────────────────────────────────────────
#
# ⛔ A COUNTING COUNTER IS NOT ENOUGH, and on 18.08. it swallowed a job: the
#    counter restarted at 400 after every runner restart, mirror6k already held
#    side401, capped.sh refused mbv_on -- and the line had already been taken
#    out of the queue at that point.
#
# ⛔ "file exists" is no use either: the lock files linger after the job ends,
#    there are hundreds.  The question is whether the lock is HELD -- so try
#    and take it yourself.
#
# ⚠️ The name MUST match side<digits>.  capped.sh resolves via the pattern
#    side[0-9]*; everything else falls through to *) and grabs the
#    MAIN lock (EYE/capped.sh:73-74).  So no descriptive tier names.
next_tier(){
  local n=900
  while [ "$n" -lt 999 ]; do
    if flock -n "/tmp/delfin_side${n}_job.lock" true 2>/dev/null; then echo "$n"; return; fi
    n=$(( n + 1 ))
  done
  echo 999
}

say(){ echo "[$(date -u '+%F %T')] $*" >> "$LOG"; }

# How many builders are running right now.
#
# ⛔ NOT via process counting: "archive_" matches my own shell lines and
#    the rt_topo helpers and thus read 283 instead of 217 (measured 18.08).  Counted
#    is the DECLARED builder count of every running loop.py from /proc/PID/environ --
#    that is exact and immune to helper processes.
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

# ---- EYE RUNS HAVE THEIR OWN BUDGET (25.08.2026) -----------------------------
#
# WHAT IT COST.  An eye run consumes NO builders -- it reads a finished archive and
# needs only memory (~5.5 G per chunk).  `busy()` still counts it against the
# builder cap, because it counts EYE_PARALLEL along with it.  Consequence on 25.08.:
#   * the queue stood STILL for 18 HOURS, because the head line (an eye run) asked
#     for 24 workers and 22 were free -- with 1011 G of free memory;
#   * the "fix" of lowering the worker count to 10 doubled the chunk size
#     (pool/workers: 5746/10 = 575 instead of 239) and sent ALL chunks into the
#     time limit after four hours.  `rows_RV_picop6k_off.json`: 2 Bytes.
# Waiting time was traded for total failure -- and the cause was a booking that
# counts a resource that is never consumed.
#
# ⇒ From now on eye runs are counted SEPARATELY and checked against `MAXEYE`.  That
#   is not a higher cap but the right one: the bottleneck of an eye run is
#   MEMORY, and the cap per run (workers*5.5+10 G) already bounds it.
#   `MAXEYE` only prevents arbitrarily many running at once.
# ⚠ The chunk size thereby stays freely choosable -- nobody has to bend it anymore
#   so that a run may start.  That was exactly the mistake.
MAXEYE=120        # concurrent eye chunks; 120 x 5.5 G = 660 G, fits in 1 TB

# ---- CORRECTION OF THE LINE ABOVE, MEASURED ON 25.08. IN THE EVENING --------------
#
# The sentence "an eye run consumes NO builders" comes from me, from the same day, and
# it is WRONG.  It stood on the docstring of `_eye_parallel` ("the eye's per-system
# validate loop is serial (1 core)") -- I never measured it.
#
# MEASURED, two samples over 60 s on /proc/PID/stat (utime+stime):
#     392 builders    ->  242.0 cores   = 0.62 cores per builder
#      72 eye chunks ->  118.3 cores   = 1.64 cores per chunk   (maximum 5.50)
# An eye chunk costs 2.65 TIMES what a builder costs -- and was booked with ZERO.
# Every chunk carried 128 threads (3 runs x 24 chunks = 9216), almost all of which
# starved; the machine delivered 360 of 376 cores and was thereby saturated.
#
# WHAT THE BOOKS SAID AGAINST WHAT WAS THERE:
#     Book:     300 of 370 used, 70 free
#     Truth:   446 builders + 72 chunks at 2.65  =  636 builder units
# So almost twice the cap, and the queue would have kept starting.
#
# ⇒ From now on an eye chunk is booked with `EYEKOST` builder units.  Rounded up
#   to 3, not 2.65: with a reserve you round to the safe side -- the same rule as
#   with the divisor 0.8.
# ⚠ The memory bound `MAXEYE` stays in place alongside.  It bounds a DIFFERENT
#   resource; from now on an eye run must pass through BOTH gates.
EYEKOST=3

busy_eye(){
  local total=0 p v
  for p in $(pgrep -f "bin/python harness/loop\.py" 2>/dev/null); do
    # An EYE run has EYE_PARALLEL but NO LOOP_PARALLEL.  If it carries both,
    # it is a BUILD run (the build sets LOOP_PARALLEL) and does not belong here.
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^LOOP_PARALLEL=' | cut -d= -f2)
    [ -n "$v" ] && continue
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^EYE_PARALLEL=' | cut -d= -f2)
    case "$v" in ''|*[!0-9]*) v=0 ;; esac
    total=$(( total + v ))
  done
  echo "$total"
}

# Occupied BUILDER UNITS -- builders count 1, eye chunks count EYEKOST.
# Both consume CORES, and cores are ONE pot.  Before, this function counted
# only the builders and reported 300 of 370, while 636 units were running.
busy_build(){
  local total=0 p v
  for p in $(pgrep -f "bin/python harness/loop\.py" 2>/dev/null); do
    v=$(tr '\0' '\n' < "/proc/$p/environ" 2>/dev/null | grep -m1 '^LOOP_PARALLEL=' | cut -d= -f2)
    case "$v" in ''|*[!0-9]*) v=0 ;; esac
    total=$(( total + v ))
  done
  # Eye chunks count -- and the MAXIMUM of two counts, because each for itself
  # has a hole:
  #   * the running processes miss an eye run that is just STARTING (it has not
  #     spawned its chunks yet) -- a race in which the runner immediately
  #     sends a second one after it;
  #   * the declared number misses one that is already MERGING (variable still
  #     there, chunks gone) and holds a slot pinned that it no longer needs.
  local ec ed
  ec=$(pgrep -fc "weddell/eye\.py validate" 2>/dev/null)
  case "$ec" in ''|*[!0-9]*) ec=0 ;; esac
  ed=$(busy_eye)
  [ "$ed" -gt "$ec" ] && ec=$ed
  echo "$(( total + ec * EYEKOST ))"
}

say "Queue started.  Cap $MAXB builder units, an eye chunk counts $EYEKOST."

SELF_SIG=$(sha256sum "$0" | cut -c1-16)   # for the self-restart in the loop
while true; do
  # ── SELF-RESTART ON A CHANGED FILE (06.09.2026, measured) ─────────────────
  # bash parses the whole while loop at start; changes to this file NEVER reach a
  # running runner.  The fix of 01.09. (value axes searched only by name) was
  # ineffective for five days: the runner from 28.08. kept running with the old code
  # and blocked on 06.09. for 65 min on monocap19c (DELFIN_FFFREE_MONO_HEAVY_CAP=19)
  # -- the same mistake the fix had repaired.  ⇒ If the file is changed and
  # syntactically sound: exec anew.
  _sig_now=$(sha256sum "$0" | cut -c1-16)
  if [ "$_sig_now" != "$SELF_SIG" ]; then
    if bash -n "$0" 2>/dev/null; then
    say "Runner file changed ($SELF_SIG -> $_sig_now) -- restarting myself (exec)."
      exec bash "$0" "$@"
    else
      say "!! Runner file changed, but SYNTAX ERROR -- continuing with the old code."
      SELF_SIG=$_sig_now
    fi
  fi
  # Grab the first not yet started line (comments and blank lines dropped).
  LINE=$(grep -vE '^\s*(#|$)' "$Q" 2>/dev/null | head -1)
  if [ -z "$LINE" ]; then
    say "Queue empty -- exiting."
    exit 0
  fi

  LABEL=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
  POOL=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
  FLAGS=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
  BAUER=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
  XENV=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$5); print $5}')

  # ---- WHAT BUILDS IS BOOKED AS A BUILD RUN -- NOT WHAT HAS "-" IN COLUMN 2 ---------
  #
  # Column 2 says how the line is STARTED (eye run: FLAGS is the complete argument
  # line).  It does NOT say what the line CONSUMES.  An ABLATION stands with "-"
  # in column 2 because it brings its own pool -- and BUILDS both arms then.  It was
  # still booked as an eye run.
  #
  # MEASURED on rhabl10k (25.08., while it ran):
  #     declared    EYE_PARALLEL = 48
  #     actually                 146 builders -- three times the booking, 429 threads,
  #                               twice as much as any other run
  # Under load the machine sat at 1290 on 384 cores.  And because time limits depend
  # on load, the overload hit the two arms of an A/B UNEQUALY (aromrad6k 229 vs
  # 234 time limits) -- every difference is a system over which the LOAD decided,
  # not the mechanism.  The overbooking thus falsifies verdicts.
  #
  # Setting the marker in the line (LOOP_PARALLEL in column 5) worked exactly once
  # and was forgotten the next time.  So the question now stands in the runner: a
  # line with --ablate builds, period.
  case " $FLAGS " in *" --ablate "*) ISABL=1 ;; *) ISABL=0 ;; esac
  if [ "$POOL" = "-" ] && [ "$ISABL" -eq 0 ]; then ISEYE=1; else ISEYE=0; fi

  # ---- CAPACITY FROM THE RIGHT POT (25.08.2026) ------------------------------------
  # An EYE run is checked against `MAXEYE` (memory), a BUILD run against `MAXB`
  # (cores).  Before, both ran against `MAXB`, even though an eye run does not consume
  # a single builder -- that blocked the queue for 18 hours and led me to bend the
  # chunk size, which the follow-up reading then killed.
  # ⚠ `busy` stays intact for the log: the total is the line where an overbooking is
  #   recognized at all (see the ablations that book 48
  #   and take 148).
  # ⚠ `$FREI` is ALWAYS in the unit of the line being checked: for a build run in
  #   builders, for an eye run in eye workers.  `busy_build` by contrast computes in
  #   BUILDER UNITS (an eye chunk = EYEKOST of them), because cores are ONE pot.  An
  #   eye run must pass through BOTH gates -- cores and memory -- and the tighter
  #   one wins; which it was stands in the waiting line.
  B=$(busy)
  BB=$(busy_build)
  if [ "$ISEYE" -eq 1 ]; then
    BE=$(busy_eye)
    _fk=$(( (MAXB - BB) / EYEKOST ))     # free cores, in eye workers
    _fs=$(( MAXEYE - BE ))               # free memory, in eye chunks
    if [ "$_fk" -lt "$_fs" ]; then FREI=$_fk; ENG="Kerne"; else FREI=$_fs; ENG="Speicher"; fi
    KAP="Augen-Chunks $BE/$MAXEYE, Einheiten $BB/$MAXB, Engpass $ENG"
  else
    FREI=$(( MAXB - BB ))
    KAP="Einheiten $BB/$MAXB"
  fi

  # ---- A LINE MORE EXPENSIVE THAN THE CAP WOULD WAIT FOREVER ----------------------
  #
  # The head is checked, never fits, the runner sleeps 180 s and tries THE SAME line
  # again -- forever, and everything behind it with it.  From the outside that is
  # indistinguishable from a dead process; exactly that is how the queue stood still
  # for eighteen hours on 25.08.  It could not happen earlier because every worker
  # counted one unit; since an eye chunk costs EYEKOST, it can: 96 eye workers would
  # be 288 units and thus more expensive than the whole cap.
  #
  # ⇒ That is an error in the LINE, not a wait.  Reject loudly, do not sleep.
  #   The line stays in the file (not silently dropped), but the runner moves past
  #   it instead of hanging the whole queue x on it.
  # ⚠ DO NOT swap the line in memory and keep computing -- FREI and KAP would then
  #   still be in the unit of the OLD line.  Instead the impossible line is commented
  #   out in the FILE (not deleted, as with gk10k) and the loop starts cleanly
  #   from the top.
  if [ "$ISEYE" -eq 1 ]; then _kost=$(( BAUER * EYEKOST )); else _kost=$BAUER; fi
  if [ "$_kost" -gt "$MAXB" ]; then
    say "  !! $LABEL IMPOSSIBLE -- needs $_kost builder units, the cap is $MAXB."
    say "     Lower the worker count (an eye chunk counts $EYEKOST) or raise MAXB."
    say "     Line will be COMMENTED OUT, not deleted -- otherwise the whole queue hangs on it."
    awk -v l="$LINE" '$0==l {print "#!! UNMOEGLICH (Deckel): " $0; next} {print}' "$Q" > "$Q.tmp" \
      && mv "$Q.tmp" "$Q"
    continue
  fi

  if [ "$FREI" -lt "$BAUER" ]; then
    # ── HEAD BLOCKADE: an EYE run may pass, a BUILD run never ─────────────────
    # Found 20.08.  `head -1` (:76) always takes only the topmost line; if it does
    # not fit, the runner sleeps 180 s and tries THE SAME line again.  An eye run
    # (POOL "-"), which needs no builders at all, never came up under this while
    # any build run above it waited for free builders -- although it occupies a
    # completely DIFFERENT resource (memory, and a terabyte of it is free).
    #
    # ⚠ THE PRIORITY STAYS UNTOUCHED.  Preferred is exclusively what fits into the
    # REST gap that the waiting build run could not use anyway.  Build runs keep a
    # strict order among themselves -- otherwise a queue by expected value would
    # have become one by convenience.
    _vor=""
    while IFS= read -r _cand; do
      [ -n "$_cand" ] || continue
      _cp=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
      [ "$_cp" = "-" ] || continue
      # ⚠ An ABLATION also has "-" in column 2 but BUILDS.  It must NOT be
      #   preferred here: the rest gap at stake is memory, and an ablation needs
      #   cores.  Exactly this mix-up let rhabl10k take 146 builders where 48 were
      #   booked.
      _cf=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
      case " $_cf " in *" --ablate "*) continue ;; esac
      _cb=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
      # ⚠ `$FREI` stands here in BUILDERS (the head is a build run), the candidate
      #   counts in eye workers -- and one of them costs EYEKOST builder units.
      #   Without the conversion an eye run is pulled into a gap three times too
      #   small.  That is exactly how rhabl10k ended up in a gap of 70.
      [ $(( _cb * EYEKOST )) -le "$FREI" ] 2>/dev/null || continue
      _vor="$_cand"; break
    done <<EOF
$(grep -vE '^\s*(#|$)' "$Q" 2>/dev/null | tail -n +2)
EOF

    # ── AND THE REVERSED CASE: AN EYE RUN BLOCKS THE BUILD RUNS ─────────────────
    #
    # New on 26.08., and only possible through the honest booking.  As long as an
    # eye worker counted one unit, an eye run was cheap; since it costs EYEKOST, a
    # follow-up reading with 72 workers is 216 of 240 units.  It only fits when the
    # machine is ALMOST EMPTY -- and until then blocks eleven build runs behind
    # itself as head line.
    #
    # COMPUTED on 26.08. 05:07 on the real state: dplane6k frees 48 units in ~3 h,
    # gkfam6kb another 60 in ~15 h.  For RVpicopB (216) neither suffices; for the
    # next ~23 hours the machine would have run increasingly empty, while bbre6k
    # (22 units!) had waited beside it.
    #
    # ⚠ THE PRIORITY OF THE BUILD RUNS AMONG THEMSELVES STAYS STRICT.  Preferred is
    #   only the FIRST fitting build run, and only past an eye run.  What stands
    #   above keeps holding: no queue by convenience.
    if [ -z "$_vor" ] && [ "$ISEYE" -eq 1 ]; then
      while IFS= read -r _cand; do
        [ -n "$_cand" ] || continue
        _cp=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
        _cf=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
        _cabl=0; case " $_cf " in *" --ablate "*) _cabl=1 ;; esac
        # Only BUILD runs -- another eye run has already been checked above.
        [ "$_cp" != "-" ] || [ "$_cabl" -eq 1 ] || continue
        # ⛔ ONLY THE FIRST BUILD RUN, whether it fits or not.  The first version took
        #    the first FITTING one -- and thereby passed bbre6k (22) past arylabl6k
        #    (48) on 26.08. at 10:16, because only 36 units were free.  That is exactly
        #    the queue by convenience the rule above stands against: among
        #    build runs the order stays STRICT.  If the first does not fit, we wait
        #    -- the gap grows soon enough; a wrongly set
        #    expected value stays.
        _cb=$(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
        if [ "$_cb" -gt $(( FREI * EYEKOST )) ] 2>/dev/null; then
          say "  head $LABEL does not fit, first build run $(echo "$_cand" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}') needs $_cb of $(( FREI * EYEKOST )) -- wait (order stays strict)"
          break
        fi
        # ⚠ `$FREI` stands here in EYE WORKERS (the head is an eye run), the candidate
        #   counts in builders.  So compare both in units.
        [ "$_cb" -le $(( FREI * EYEKOST )) ] 2>/dev/null || continue
        say "  head $LABEL waits for cores ($BAUER workers = $(( BAUER * EYEKOST )) units) -- move BUILD RUN up"
        _vor="$_cand"; break
      done <<EOF
$(grep -vE '^\s*(#|$)' "$Q" 2>/dev/null | tail -n +2)
EOF
    fi

    if [ -n "$_vor" ]; then
      _vl=$(echo "$_vor" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
      say "  head $LABEL does not fit ($BAUER needed, $FREI free) -- move $_vl up"
      LINE="$_vor"
      LABEL=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
      POOL=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
      FLAGS=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
      BAUER=$(echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$4); print $4}')
      XENV=$( echo "$LINE" | awk -F'|' '{gsub(/^ +| +$/,"",$5); print $5}')
      # ⛔ THE KIND OF THE LINE MUST MOVE WITH IT.  As long as only EYE runs were
      #   preferred, `ISEYE=1` after the swap stayed right by accident.  Since a
      #   BUILD run can also be preferred, it is wrong -- and with consequence: the
      #   cap would be computed by the eye formula and the start would run through
      #   the eye branch, which treats FLAGS as a complete argument line.  A build
      #   run started that way builds nothing and dies on "usage:".
      case " $FLAGS " in *" --ablate "*) ISABL=1 ;; *) ISABL=0 ;; esac
      if [ "$POOL" = "-" ] && [ "$ISABL" -eq 0 ]; then ISEYE=1; else ISEYE=0; fi
    else
      # ---- A SILENT WAIT IS INDISTINGUISHABLE FROM A CRASH -------------------------
      # On 25.08. the queue stood for 18 HOURS without writing a single line: the
      # head line did not fit, no eye run could be preferred, so the runner slept
      # wordlessly and retried the same one.  From the outside that looked exactly
      # like a dead process.  Now it reports periodically WHAT it is waiting on --
      # but only every ~30 minutes (every tenth round), so the log does not run
      # away and the real START lines do not drown in it.
      _wartezaehler=$(( ${_wartezaehler:-0} + 1 ))
      if [ $(( _wartezaehler % 10 )) -eq 1 ]; then
        say "  … waiting: head $LABEL needs $BAUER, free $FREI ($KAP).  No eye run preferable."
      fi
      sleep 180
      continue
    fi
  fi

  # ── BOLT: DOES THE AXIS EXIST IN THE TARGET TREE AT ALL? ────────────────────
  #
  # On 20.08. hplace6k died on "REACH 0/24", and the cause was trivial:
  # _h_placement.py exists ONLY in the dev tree, but the queue set no DELFIN_SRC and
  # ran against the champion.  There, neither module nor switch exists.
  # ligdof6k, aromrad6k and sp3veto6k would have followed it -- three more false starts.
  #
  # A run whose switch does not occur in the target tree can have no reach by
  # construction.  It then costs a probe (hours!) and reports a "null effect", which
  # is a statement about the WIRING, not about the idea -- exactly the mix-up the
  # probe was built against.
  if [ "$POOL" != "-" ]; then
    _tree=$(echo " $XENV " | sed -n 's/.*DELFIN_SRC=\([^ ]*\).*/\1/p')
    [ -z "$_tree" ] && _tree=$HOME/ComPlat/DELFIN
    # ── VALUE AXES: ONLY THE NAME IS SEARCHED (01.09.2026, measured) ──────────
    # `loop.py` understands `FLAG=VALUE` since 28.08. (`_norm` cuts at "=",
    # loop.py:5030).  This check here did NOT: it grepped the whole token including
    # "=10.0" in the target tree, never found it and did not start the line.
    # ⚠️ WORSE THAN WASTED: the take from the queue only stands below (:505), i.e.
    #    AFTER this check.  A value axis thus stayed behind, repeated itself every
    #    30 s and BLOCKED as head line everything behind it -- without ever
    #    starting.  Found on `shapemax6k`
    #    (DELFIN_FFFREE_SHAPE_MAX=10.0, QUEUE.txt:4027, 48 workers).
    # ⇒ Only the NAME is searched; the value is loop.py's business.
    _miss=""
    for _f in $(echo "$FLAGS" | tr ',' ' '); do
      _fname=${_f%%=*}
      grep -rqs -- "$_fname" "$_tree/delfin/" || _miss="$_miss $_f"
    done
    if [ -n "$_miss" ]; then
      say "  !! $LABEL NOT STARTED -- axis(es)$_miss do not exist in $_tree"
      say "     Either set DELFIN_SRC in the line or bring the switch into the target tree."
      say "     Line COMMENTED OUT (#!! NOT STARTABLE) -- otherwise it blocks everything behind it as head."
      # 06.09.2026: up to here "NOT put back" was a lie -- the line was never
      # TAKEN (the take stands below), stayed head and blocked everything behind
      # it, anew every 30 s, all over again.  Now it is commented out (as in the
      # cap case), so the queue keeps running; check and repair
      # by hand.
      awk -v l="$LINE" '$0==l {print "#!! NICHT STARTBAR (Schalter fehlt im Zielbaum): " $0; next} {print}' "$Q" > "$Q.tmp" \
        && mv "$Q.tmp" "$Q"
      sleep 30
      continue
    fi
  fi

  # ── Cap.  TWO FORMULAS, and the mix-up cost a run on 18.08. ──
  #
  #  BUILD RUN  : BAUER * 1.5 / 0.8   -- 1.5 G per builder, divisor 0.8 is the OOM reserve.
  #  EYE RUN    : WORKERS * 5.5 + 10 -- the eye needs ~5.5 G per chunk.  If the cap is
  #              NOT sized after that, loop.py silently throttles the fanout to 1 and the
  #              run starves: "eye fan-out 128 -> 1: cgroup ceiling 15G / ~5.5G per
  #              chunk".  That is exactly how pcbv died after 14,400 s -- on MEMORY, not cores.
  #
  # An eye run is recognized on POOL == "-"; FLAGS is then the complete argument
  # line for loop.py (e.g. "--revalidate SRC --label DST").
  if [ "$POOL" = "-" ]; then
    # ⚠ THE CAP MUST CONTAIN THE RESERVE THAT loop.py ITSELF DEMANDS.
    #   loop.py:1312 computes `_mem_par = _cg_gb * 0.6 / 5.5` -- i.e. only 60 % of the
    #   ceiling, because parents and detectors also hold memory.  The formula here gave
    #   24*5.5+10 = 142 G, and loop.py derived 15 chunks from it and SAID SO:
    #       eye fan-out 128 -> 15: cgroup ceiling 142G / ~5.5G per chunk
    #   Because the line sets EYE_PARALLEL=24, its own warning was overridden and 24
    #   chunks ran against a ceiling sized for 15.  That is how the HIST1K baseline run
    #   died twice -- survived build, OOM in the eye.  Now the cap gets the same
    #   reserve that loop.py assumes.
    CAP=$(awk -v b="$BAUER" 'BEGIN{printf "%d", b*5.5/0.6+10}')
    # ⚠ The ablation deliberately keeps the EYE formula: it builds AND reads, so it
    #   needs both.  It is the larger of the two numbers (48 builders: 274 G vs 91 G).
    #   Only the NAME is corrected -- the START line must not lie.
    if [ "$ISABL" -eq 1 ]; then KIND="Ablation (baut)"; else KIND="Augenlauf"; fi
  else
    # ⚠️🔴 THE SAME GAP AS ABOVE -- BUT STILL OPEN HERE (measured 31.08.2026).
    #
    # The eye branch above was repaired: its cap carries since then the reserve that
    # `loop.py` itself assumes (`b*5.5/0.6+10`).  The BUILD branch here was NOT pulled
    # along -- and a build run ALSO has an eye phase.
    #
    #   Cap here             48 builders -> int(48*1.5/0.8)+1 =  91 G   (sized for BUILDING)
    #   Start line sets      EYE_PARALLEL=24                          (fixed, see below)
    #   Eye phase needs      24 x 5.5 G                    = 132 G   = 145 % of the cap
    #
    # `loop.py:1956` would itself derive 9 chunks from it (91*0.6/5.5) and SAY SO --
    # but `EYE_PARALLEL=24` overrides that own warning, exactly the mechanism the
    # comment in the eye branch names as the cause of death of the
    # HIST1K baseline run (twice OOM, survived build).
    #
    # 📏 FOR COMPARISON, measured on the two runs that are currently delivering their
    #   verdicts: `mirrleg6k` and `torsff6k` run with cap 110 G and EYE_PARALLEL=20,
    #   i.e. 20 x 5.5 = 110 G = 100 % -- without reserve, but not above it.  The
    #   CURRENT build path would be 145 % worse than what is running there now.
    #
    # ⛔ NOT CHANGED ONE-SIDEDLY, and the reason belongs with it.  There are two fixes:
    #   (a) Raise the cap to `24*5.5/0.6+10` = 230 G instead of 91 G.  Safe, but every
    #       build run then reserves 2.5 times as much and far fewer fit side by side.
    #   (b) NOT set `EYE_PARALLEL` on the build path and let `loop.py` derive its own
    #       9 chunks.  Costs ~2.7-fold eye time per build run.
    # Both shift the throughput of the whole machine, and that is a user decision, not
    # clean-up work.  What was done WITHOUT a throughput consequence: `loop.py` REPORTS
    # the override since 31.08. with demand, percentage and the explicit note when the
    # buffer is gone.  From now on it stands in the log.
    # ⚠ BACKFLOW (register #428/#433, 14.09.2026): a --ab run has, after the build, a
    # backflow phase with RT_PARALLEL (default 64) workers, and it does NOT fit under
    # the build cap: tfdlokal6k died there under 91 G (OOM), declashH6k/mirrfix6k and
    # the wave survived only because the user set the scopes by hand to 250 G
    # (during the build they sat at 1-10 G).  MemoryMax is an UPPER BOUND, not a
    # reservation -- a higher cap costs no throughput, it only prevents death in the
    # last phase.  Cap = max(build cap, RT_PARALLEL*3.5 + 10 G).
    CAP=$(awk -v b="$BAUER" -v rt="${RT_PARALLEL:-64}" \
          'BEGIN{c=int(b*1.5/0.8)+1; r=int(rt*3.5)+10; printf "%d", (c>r?c:r)}')
    KIND="Baulauf"
  fi
  TIER=$(next_tier)

  # ⚠ `$KAP` names the POT that was computed from (builders or eye chunks), and `$B`
  # the TOTAL occupancy.  If the two conspicuously diverge, a line is booking wrongly
  # -- that is exactly how the ablations stood out that book 48 and take 148.
  say "START $LABEL ($KIND) -- $BAUER workers, cap ${CAP}G, side${TIER}, pool $POOL, axis $FLAGS ($KAP, $FREI free; total occupied $B)"

  # Take the line out of the queue BEFORE starting, so a runner restart does not
  # throw the job twice.
  grep -vxF "$LINE" "$Q" > "$Q.tmp" && mv "$Q.tmp" "$Q"
  echo "$(date -u '+%F %T') | $LINE" >> "$DONE"

  if [ "$POOL" = "-" ]; then
    # Eye run: FLAGS is the complete argument line, no --ab.
    #
    # ⚠ AN ABLATION BUILDS.  Without LOOP_PARALLEL its build fans out to its own
    #   default (derived from the memory cap) instead of the booked number, and
    #   `busy_build` cannot see it -- a number set nowhere cannot be guessed.  So it is
    #   ALWAYS set here, independent of whether anyone thought of writing it in
    #   column 5.
    _ABLENV=""
    [ "$ISABL" -eq 1 ] && _ABLENV="LOOP_PARALLEL=$BAUER"
    nohup env $XENV $_ABLENV EYE_PARALLEL="$BAUER" \
      EYE/capped.sh --tier "side${TIER}" "${CAP}G" -- \
      python harness/loop.py $FLAGS \
      > "results/${LABEL}.log" 2>&1 &
  else
    # ⛔ --reuse-build REMOVED AGAIN (19.08. 11:20) -- I had added it at 10:00 as
    #    a rescue for restarts.  It does not rescue, it TRUNCATES: `_has_build`
    #    (loop.py:3398) returns True as soon as the archive EXISTS and holds AT
    #    LEAST ONE .xyz.  A PARTIAL archive thus counts as a finished build, and
    #    the run skips building entirely.  Measured on planar6kb: after the restart
    #    it adopted the 1652 existing systems and went straight into the eye phase
    #    -- verdict on n=1655 instead of 6000, below the 5000 landing
    #    threshold.
    #    The comment at loop.py:131 says it itself: "per-ARCHIVE
    #    and all-or-nothing".  It is meant for REPEATING an identical run,
    #    not for CONTINUING an interrupted one.  A restart now builds
    #    fully again -- slower, but right.
    # ── BUILD CACHE ON (19.08. 11:40) — the biggest throughput lever there was ──
    #
    # In EVERY A/B the OFF arm is the champion, i.e. in all runs the same
    # computation.  The cache was built, but set in NO running job
    # (measured: six of six "NOT SET").  Its comment names exactly this case:
    # "the normal case -- when two A/Bs share the same champion baseline".
    #
    # It is content-addressed: the key covers mtime+size of EVERY
    # delfin/**/*.py, the thread variables (multi-threaded sums re-associate,
    # and the conformer dedup decides on an RMSD THRESHOLD) and EVERY
    # DELFIN_/WEDDELL_/LOOP_ variable.  A patch invalidates conservatively.
    # On a fire or exit path it switches itself
    # OFF (loop.py:150-157) -- a hit does not build, and what does not build
    # cannot catch fire.
    #
    # ⚠️ WHEN COMPARING: a run WITH cache is not comparable to one WITHOUT if you
    #    compare runtimes.  That was exactly the "fast pool" of 12.08. -- a cache
    #    artefact, not a faster pool.
    # OFF field (24.09.2026, #476): QUEUE_OFF_FLAGS=A,B in EXTRA_ENV -> --off for BOTH arms (diagnosis
    # A/B with the champion flag switched off; loop.py:6581 gives --off to both arms).  Empty -> as before.
    OFFF=$(printf '%s' "$XENV" | grep -o 'QUEUE_OFF_FLAGS=[^ ]*' | cut -d= -f2)
    nohup env $XENV LOOP_PARALLEL="$BAUER" EYE_PARALLEL=24 \
      LOOP_BUILD_CACHE="$PWD/results/_buildcache" \
      EYE/capped.sh --tier "side${TIER}" "${CAP}G" -- \
      python harness/loop.py --pool "$POOL" --label "$LABEL" --config champion \
        --on "$FLAGS" --off "$OFFF" --ab \
      > "results/${LABEL}.log" 2>&1 &
  fi

  # ⚠ $! MUST STAND HERE, immediately after the start and BEFORE any further command --
  # it applies to the job last sent into the background and is a movable quantity.
  # Queried further down it would eventually have designated something else.
  PID=$!
  say "  -> started, PID $PID"

  # ── Self-healing: if capped.sh rejects, the line RETURNS to the queue ──
  # On 18.08. mbv_on was lost, because the line was taken before the start and the
  # run then failed on the tier lock.  Taking out BEFORE the start stays right
  # (otherwise a runner restart would throw the job twice) -- so the failure must
  # give the line back.
  # ⚠️ DO NOT ONLY CHECK FOR "REFUSED".  On 18.08. stereoff6k died after five minutes on
  #    the axis guard ("UNDECLARED AXIS: ... set in the environment but not a champion
  #    flag and not in --on/--off") -- capped.sh had granted the lock, the run started,
  #    and loop.py exited afterwards.  The old check only saw capped.sh and reported
  #    success.  A returned job is harmless; a swallowed one is not.
  # ⚠️ 24.08.: "UNDECLARED AXIS" STOOD IN THE PATTERN HERE, AND THAT WAS A WARNING,
  #    NOT AN EXIT.  loop.py prints this line on BOTH paths -- afterwards
  #    LOOP_ALLOW_EXTRA_AXES decides whether it exits with "REFUSING." (:3158) or
  #    keeps running with "-- proceeding" (:3161).  picopgate6k started cleanly at
  #    13:03, built with 34 builders -- and 45 s later the runner wrote it into the
  #    log as "FAILED at start" and moved to the next line.  A pattern that matches
  #    the WARNING text instead of the EXIT reports every deliberately allowed
  #    special case as a failure.
  #    ⇒ What is matched now is the exit line itself: REFUSING (loop.py) and REFUSED
  #      (capped.sh).  The warning alone no longer counts.
  #    ⇒ AND a second, text-independent sign: if the process is no longer alive after
  #      45 s, the start failed -- no matter what the log says.  That way the detection
  #      does not fall out again when someone reformulates a message.
  sleep 45
  _tot=0; kill -0 "$PID" 2>/dev/null || _tot=1
  # A run that finished REGULARLY in under 45 s (61 systems from the build cache, 42 s,
  # rc=0 -- NT_alt2 on 14.09., register #449), is not a false start: the exit code
  # counts, not the lifetime.
  if [ "$_tot" = 1 ] && grep -q "job exited rc=0" "results/${LABEL}.log" 2>/dev/null; then
    say "  $LABEL finished regularly in under 45 s (rc=0) -- not a false start"
    _tot=0
  fi
  if grep -qE "REFUSED|REFUSING|^usage:|Traceback" "results/${LABEL}.log" 2>/dev/null || [ "$_tot" = 1 ]; then
    say "  !! $LABEL FAILED at start:"
    if [ "$_tot" = 1 ]; then
      say "     Process $PID is no longer alive after 45 s (text-independent sign)"
    fi
    say "     $(grep -m1 -E 'REFUSED|REFUSING|^usage:|Traceback' "results/${LABEL}.log" 2>/dev/null | cut -c1-160)"
    say "     -> line NOT put back (otherwise the error repeats endlessly); check by hand"
    sleep 30
    continue
  fi

  sleep 280     # give the run time to spin up its builders before counting anew
done
