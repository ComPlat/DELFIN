#!/usr/bin/env bash
# H_FOLLOW + SP_LINEAR measured against ISOMER COVERAGE, not against the never-worse gate.
#
# WHY THE TARGET CHANGED (user 2026-08-01: "h_follow und sp_linear gegen die Isomer-Abdeckung
# testen").  The paper's central claim is "complete by construction": Burnside-Polya enumerates
# the coordination-isomer manifold and every member is realised.  Measured over the 187 systems
# where the FF-free builder actually fires:
#
#     FF-free   522 of 706 predicted isomers   73 %
#     legacy    692 of 706                     97 %
#
# The 27 % is not an enumeration hole.  The ISO_DROP trace says where it goes:
#
#     enumerated 66   dropped by the SELF-GATE 24   build failed 0
#
# Every isomer is enumerated AND built; the self-gate then rejects one in three because the
# GEOMETRY is collapsed, clashing or over-coordinated.  So isomer coverage is a SEATING
# metric, and the seating roots are already measured:
#
#     metal out of the donor plane, tetradentate   beta p50 15.9 deg, 38 % beyond 20
#     pyramidal_sp2                                15.7 % of frames vs 1.0 % of crystals
#     sp centres bent to 105-116 deg               0 % in crystals
#     hydrogens left behind by the per-donor rescale
#
# H_FOLLOW and SP_LINEAR address the last two, and both live in assemble_complex.py -- which is
# exactly the path the FF-free builder uses.  Yesterday's zero-reach verdicts (TRILAT_BOUNDS
# 0/57, LP_ORIENT 0/118) were measured on pools dominated by systems that take the LEGACY path;
# on this pool the same code is on the critical path.
#
# THE METRIC IS n_isomers_built / n_isomers_theory, not never_worse_ok.  A run can be
# never-worse and still not close the gap, and it can raise coverage while the folded gate
# reads worse -- those are different questions and this one is the paper's.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

for F in DELFIN_FFREE_H_FOLLOW DELFIN_FFREE_SP_LINEAR; do
  grep -q "$F" $HOME/ComPlat/DELFIN/delfin/manta/assemble_complex.py || {
    echo "[isoSP_LINEAR] $F ABSENT from the source -- refusing to measure nothing."; exit 2; }
done
[ -s /tmp/pool_ffonly.txt ] || { echo "[isoSP_LINEAR] pool missing"; exit 2; }

# ISO_TRACE is behaviour-NEUTRAL: it only writes to stderr, so having it in both arms adds no
# axis to what is built.  It is declared here because the loop refuses undeclared DELFIN_ flags
# and that refusal should cost a sentence, not be silently bypassed.
export DELFIN_FFFREE_ISO_TRACE=1 LOOP_ALLOW_EXTRA_AXES=1
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL="${LOOP_PARALLEL:-120}" LOOP_DETECT_PARALLEL=64

echo "===== starte isoSP_LINEAR  $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier "${ISO_TIER:-side}" "${ISO_MEM:-150G}" -- \
  python harness/loop.py --pool /tmp/pool_ffonly.txt --label isoSP_LINEAR --config champion \
  --on DELFIN_FFREE_SP_LINEAR --off '' --ab > results/isoSP_LINEAR.log 2>&1
echo "===== isoSP_LINEAR rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PART|AFFECTED|never_worse|VERDICT" results/isoSP_LINEAR.log | tail -8

# THE ACTUAL QUESTION -- isomer coverage per arm, straight from the census rows.
for arm in off on; do
  R="results/rows_isoSP_LINEAR_${arm}.json"
  [ -f "$R" ] || { echo "[isoSP_LINEAR] no rows for arm $arm"; continue; }
  jq -r --arg a "$arm" '[.[] | select(.n_isomers_theory and .n_isomers_theory>0 and .n_isomers_built)] as $R
    | ($R|map(.n_isomers_built)|add) as $b | ($R|map(.n_isomers_theory)|add) as $t
    | "[isocov] \($a): n=\($R|length)  built=\($b)  theory=\($t)  coverage=\((100*$b/$t)|floor) %  complete=\($R|map(select(.n_isomers_built >= .n_isomers_theory))|length)/\($R|length)"' "$R"
done
