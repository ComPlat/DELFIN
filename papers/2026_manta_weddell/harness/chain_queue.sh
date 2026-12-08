#!/usr/bin/env bash
# ONE process runs the whole queue, instead of N processes chained by PID.
#
# WHY (2026-07-31).  The PID chain lost four runs today without a trace.  haptoHAB, piRankAB,
# mdbiteAB and trilatAB each sat in `while kill -0 $PREV; do sleep 60; done`, and each died
# while still waiting -- their last log line is the wait announcement, their archives are
# empty.  Two independent faults in the same design:
#
#   * a waiter is only as durable as the shell that started it, and nothing notices when one
#     disappears -- the queue simply gets shorter and still looks healthy;
#   * a PID can be RECYCLED.  chain_poly6AB waited 2.5 h on 4028564 after that process was
#     gone, because some unrelated process had taken the number.  Related to the known rule
#     that a waiter must not match itself, and just as silent.
#
# Sequential steps in ONE shell have neither problem: no PID is watched, and if this process
# dies the whole queue is visibly gone rather than quietly truncated.
#
# Usage:  chain_queue.sh [WAIT_PID] CHAIN [CHAIN ...]
#   chain_queue.sh 90960 chain_haptoHAB.sh chain_piRankAB.sh
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

# A leading all-digits argument is a one-time wait for a job already running (the tier lock is
# what actually serialises us; this only avoids queueing behind a REFUSED lock).
if [[ "${1:-}" =~ ^[0-9]+$ ]]; then
  W="$1"; shift
  # Guard against the recycling trap: remember what the process WAS, and stop waiting if the
  # command line behind that number changes into something else.
  WCMD="$(ps -o args= -p "$W" 2>/dev/null | head -1)"
  if [ -z "$WCMD" ]; then
    echo "[queue] pid $W already gone -- starting immediately"
  else
    echo "[queue] waiting for pid $W :: $WCMD"
    while kill -0 "$W" 2>/dev/null; do
      NOW="$(ps -o args= -p "$W" 2>/dev/null | head -1)"
      if [ "$NOW" != "$WCMD" ]; then
        echo "[queue] pid $W is now a DIFFERENT process -- the number was recycled; proceeding"
        break
      fi
      sleep 60
    done
  fi
fi

# ---------------------------------------------------------------------------
# PRIORITY MODE:  chain_queue.sh --prio TIER
# ---------------------------------------------------------------------------
# User 2026-08-01: "mach die wichtigsten nach vorne ... und das wir auch in Zukunft wichtige
# weiter vorne einreihen koennen".
#
# The fixed argument list below cannot do that: once started its order is frozen, so a
# measurement that becomes the most important thing an hour later still waits behind whatever
# was queued yesterday.  That cost real time today -- piRankAB held the 700G tier for four
# hours to judge ONE corrector flag while the scope census, the run the whole roll-out depends
# on, had not even started.
#
# So: the queue is a DIRECTORY, re-read after every job.  Priority is the filename prefix.
#   harness/queue/10_main_scopecensus.sh     <- runs first on the main tier
#   harness/queue/50_side_foldaxis.sh
# Insert at any time, INCLUDING while a job runs: write a lower number and it goes next.
# One runner per tier (the tier lock already serialises the machine), so main/side/side2 stay
# busy without ever putting two heavy jobs on the same tier.
#
# Deliberately a MODE of the queue that already exists, not a second queue system, and it
# keeps the property that made this file replace the PID chain: no PID is watched, and if a
# runner dies its queue is visibly stopped rather than quietly truncated.
if [ "${1:-}" = "--prio" ]; then
  TIER="${2:-side}"
  Q="harness/queue"; mkdir -p "$Q/.running" "$Q/.done"
  # the very lock capped.sh takes for this tier (see EYE/capped.sh)
  #
  # 2026-08-03: this used to be a HAND-MAINTAINED LIST of side..side6, and adding side7/side8
  # to capped.sh alone made both new runners fall into the *) branch and wait on the MAIN
  # lock -- held by a 1000-system job -- so they sat idle while their queue had work.  Two
  # lists of the same tiers in two files WILL drift; the rule is derived instead, and it is
  # the rule capped.sh already follows: every side tier locks /tmp/delfin_<tier>_job.lock,
  # everything else is main and locks the heavy lock.  Adding a tier to capped.sh is now
  # enough -- there is no second place to remember.
  case "$TIER" in
    side|side[0-9]*) LOCKF="/tmp/delfin_${TIER}_job.lock" ;;
    *)               LOCKF="/tmp/delfin_heavy_job.lock" ;;
  esac
  IDLE=0; MAX_IDLE="${QUEUE_MAX_IDLE:-7200}"      # give up after 2 h with nothing to do
  echo "[queue:$TIER] priority runner up -- $Q/NN_${TIER}_*.sh, lowest number first"
  while :; do
    JOB="$(ls "$Q"/[0-9]*_"${TIER}"_*.sh 2>/dev/null | sort | head -1)"
    if [ -z "$JOB" ]; then
      [ "$IDLE" -ge "$MAX_IDLE" ] && { echo "[queue:$TIER] idle ${MAX_IDLE}s -- stopping"; break; }
      sleep 30; IDLE=$((IDLE+30)); continue
    fi
    # DO NOT CLAIM A JOB THE TIER CANNOT RUN.  capped.sh refuses instantly when another job of
    # the same tier holds its flock, and a claimed-then-refused job was being filed under
    # .done/ without ever building anything -- 20_side_holdout_baseline and 30_side2_hfollow2
    # were both consumed in ZERO seconds.  Over three unattended days that silently empties the
    # queue, which is exactly what this file exists to prevent.
    # Testing the LOCK is the robust check: matching the "REFUSED" text does not work, because
    # a job that redirects its own output into a logfile never shows it to the runner (that is
    # how the holdout job slipped through a first attempt at this guard).
    if ! flock -n "$LOCKF" true 2>/dev/null; then
      sleep 30; IDLE=$((IDLE+30)); continue
    fi
    IDLE=0
    B="$(basename "$JOB")"
    # AN EMPTY JOB FILE IS NOT A JOB (2026-08-03).  A redirect whose source did not exist left
    # a ZERO-BYTE 20_side22_lpsib1k.sh; the runner claimed it, ran it in no time with rc=0 and
    # filed it under .done/ -- a 1000-system confirmation that looked completed and had never
    # run.  Same class as the tier-lock refusal guarded below: consumed without building
    # anything.  Never delete it (the rule is: never delete) -- move it OUT of the pending
    # glob under a visible name so the tier keeps moving and the mistake stays findable.
    # (ERE, not PCRE: \s is undefined here and matched nothing, which parked EVERY job --
    #  caught only because the guard was tested in both directions before it went live.)
    if [ ! -s "$JOB" ] || ! grep -qvE '^[[:space:]]*(#|$)' "$JOB" 2>/dev/null; then
      echo "[queue:$TIER] ⛔ $B is EMPTY (or comments only) -- NOT run, parked as $B.EMPTY"
      mv "$JOB" "$JOB.EMPTY" 2>/dev/null || true
      continue
    fi
    # Claim by MOVING it out of the pending set: two runners can never take the same job, and
    # a running job is visibly not pending.
    mv "$JOB" "$Q/.running/$B" 2>/dev/null || continue
    echo "[queue:$TIER] ===== $B  start $(date -u +%H:%M:%S) ====="
    OUT="$Q/.running/$B.out"
    bash "$Q/.running/$B" > "$OUT" 2>&1; RC=$?
    cat "$OUT"
    # A TIER-LOCK REFUSAL IS NOT A COMPLETED JOB (found 2026-08-01 within minutes of the first
    # runner start, by the monitor).  capped.sh refuses instantly when another job of the same
    # tier holds the flock, and the runner counted that as done: 20_side_holdout_baseline and
    # 30_side2_hfollow2 were both consumed in ZERO seconds and filed under .done/ without ever
    # building anything.  Over three unattended days that would have silently emptied the whole
    # queue -- exactly the failure this file exists to prevent.
    # rc alone cannot tell them apart (a reach-probe abort also exits 3), so match the refusal
    # message and put the job BACK under its original name, priority intact.
    if grep -q "^REFUSED:" "$OUT" 2>/dev/null; then
      echo "[queue:$TIER] $B REFUSED by the $TIER lock -- requeued, NOT consumed"
      rm -f "$OUT"; mv "$Q/.running/$B" "$JOB" 2>/dev/null || true
      sleep 60; continue
    fi
    echo "[queue:$TIER] ===== $B  rc=$RC  end $(date -u +%H:%M:%S) ====="
    mv "$Q/.running/$B" "$Q/.done/$B" 2>/dev/null || true
  done
  echo "[queue:$TIER] runner down $(date -u +%H:%M:%S)"
  exit 0
fi

for c in "$@"; do
  if [ ! -x "harness/$c" ]; then
    echo "[queue] SKIP $c -- not found or not executable"; continue
  fi
  echo "[queue] ===== $c  start $(date -u +%H:%M:%S) ====="
  bash "harness/$c"
  echo "[queue] ===== $c  rc=$?  end $(date -u +%H:%M:%S) ====="
done
echo "[queue] ALL DONE $(date -u +%H:%M:%S)"
