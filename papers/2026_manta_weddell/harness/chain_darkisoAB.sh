#!/usr/bin/env bash
# ALL DARK SWITCHES vs the champion, measured against ISOMER COVERAGE.
#
# User 2026-08-01: "decollapse einreihen und alle dunklen flags gegen isomer-abdeckung testen."
#
# WHAT THE MEASUREMENT CHAIN SAYS, end to end:
#     the paper claims "complete by construction"
#     FF-free realises 522 of 706 Polya-predicted isomers   = 73 %   (legacy: 97 %)
#     of the isomers it loses: 0 fail to BUILD, 24 are dropped by the SELF-GATE
#     the dominant gate reason, named:  GATE_COLLAPSED_BOND
#     and the mechanism against exactly that -- DELFIN_FFFREE_CHELATE_DECOLLAPSE -- is DARK
#
# That is the third time in one day that a measurement pointed at a switch which already
# exists and is off (after D8_SQ_ISO and LP_ORIENT).  Three is a pattern, not a coincidence:
# 40 boolean switches in the FF-free path are dark against 23 in the champion.  We have built
# far more than we ship, and nobody knew which of it mattered because nothing measured the one
# quantity the paper stands on.
#
# SO: SCREEN FIRST, BISECT ONLY ON A WIN.  Testing 40 switches one at a time is 40 runs.  One
# run with all of them on answers the cheap question -- can they raise coverage at all? -- and
# only a positive answer earns the bisection.  A negative answer is equally informative: then
# the gap is not in any existing switch and the work is genuinely new construction.
#
# THE METRIC IS n_isomers_built / n_isomers_theory, never never_worse_ok.  All-on is NOT a
# landing candidate and is not meant to be: interactions between 40 switches are unknown by
# construction.  This run locates value, it does not ship it.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

SW=/tmp/dark_switches.txt
[ -s "$SW" ] || { echo "[darkiso] switch list missing"; exit 2; }
[ -s /tmp/pool_ffonly.txt ] || { echo "[darkiso] pool missing"; exit 2; }
FLAGS="$(tr '\n' ',' < "$SW" | sed 's/,$//')"
echo "[darkiso] $(wc -l < $SW) dark switches on the FF-free path"

export DELFIN_FFFREE_ISO_TRACE=1 LOOP_ALLOW_EXTRA_AXES=1
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL="${LOOP_PARALLEL:-120}" LOOP_DETECT_PARALLEL=64

echo "===== starte darkisoAB  $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier "${DK_TIER:-side}" "${DK_MEM:-150G}" -- \
  python harness/loop.py --pool /tmp/pool_ffonly.txt --label darkisoAB --config champion \
  --on "$FLAGS" --off '' --ab > results/darkisoAB.log 2>&1
echo "===== darkisoAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PART|AFFECTED|never_worse|VERDICT" results/darkisoAB.log | tail -8

for arm in off on; do
  R="results/rows_darkisoAB_${arm}.json"
  [ -f "$R" ] || { echo "[darkiso] no rows for arm $arm"; continue; }
  jq -r --arg a "$arm" '[.[] | select(.n_isomers_theory and .n_isomers_theory>0 and .n_isomers_built)] as $R
    | ($R|map(.n_isomers_built)|add) as $b | ($R|map(.n_isomers_theory)|add) as $t
    | "[isocov] \($a): n=\($R|length)  built=\($b)  theory=\($t)  coverage=\((100*$b/$t)|floor) %  complete=\($R|map(select(.n_isomers_built >= .n_isomers_theory))|length)/\($R|length)"' "$R"
done
