#!/usr/bin/env bash
# chain_haptoHAB.sh — restore the hydrogens the INPUT SMILES drops on hapto donors.
#
# THE DEFECT, found by the user on a built frame (TMC129451, 2026-07-31): the hydrogens are
# missing on the eta2 alkene coordinating the Pd.  They are missing BEFORE construction --
# the SMILES writes the pi interaction as a sigma bond,
#
#     ... [C+]1=[C+](C6H5) -> [Pd-4] ...
#
# and a bracketed carbon with no H spec carries ZERO hydrogens.  Every eta2 alkene CH,
# eta5 Cp CH and eta6 arene CH loses its proton.  The builder is not at fault; no seating
# can rescue a molecule that is short an atom.
#
# MEASURED over this exact pool with the hapto discriminator (in a hapto block SEVERAL
# CONTIGUOUS carbons bond the SAME metal; in a sigma bond exactly one -- which is what
# separates a real eta2 alkene from an NHC carbene carbon or a sigma-aryl ipso carbon,
# both correctly H-free):  52 of 1000 systems, 322 hydrogens.
#
# THE REPAIR ALREADY EXISTED AND WAS CORRECT.  _fix_hapto_donor_h only ever ran under the
# experimental hapto_approx mode, so it never reached a normal build.  Same shape as the
# other holes this week: not a missing mechanism, a mechanism out of its scope.
#
# WHY THIS IS A GOOD LANDING CANDIDATE, and it is a different shape from the others:
#   * the scope is narrow and provable -- ~948 of 1000 systems come out BYTE-IDENTICAL,
#     which is never-worse by proof, not by measurement;
#   * the claim is not a preference but an atom count.  A CH that is built without its H
#     is wrong under every eye, every metric and every reference;
#   * it touches only blocks of >=2 contiguous metal-bound carbons, so carbenes and
#     sigma-aryls -- which correctly carry no hydrogen -- are never touched.
# So the verdict should read: ~948 byte-identical (proven safe) + ~52 affected.  If those
# 52 do not regress, it lands.
set -u
cd $HOME/agent_workspace/MANTA2

if ! grep -q "DELFIN_FFFREE_HAPTO_H" $HOME/ComPlat/DELFIN/delfin/smiles_converter.py 2>/dev/null; then
  echo "ABBRUCH: DELFIN_FFFREE_HAPTO_H steht nicht in der Quelle."
  exit 2
fi

WAIT_PID="${1:-}"
if [ -n "$WAIT_PID" ]; then
  echo "===== warte auf PID $WAIT_PID  $(date -u +%H:%M:%S) ====="
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
fi
echo "===== starte haptoHAB  $(date -u +%H:%M:%S) ====="

export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL=300 LOOP_DETECT_PARALLEL=128
# TIER OVERRIDABLE (2026-07-31).  A tier lock serialises whole RUNS, so the TAIL of one run
# blocks the start of the next: measured at 17:17 with 384 cores, ablateCD at 994/1000 and
# lporientAB at 116/120 left 17 straggler builds running (oldest 3:55 h, per-system timeout
# 4 h) and the box at load 25 -- about 6 % of the machine, with three queued runs waiting on
# six slow systems.  The lock is an OOM guard, and two 1000-system A/Bs fit comfortably
# (0.25 GB per build), so when another tier is idle the queue should use it instead of
# watching cores go to waste.
: "${HAPTO_TIER:=main}" ; : "${HAPTO_MEM:=700G}"
bash EYE/capped.sh --tier "$HAPTO_TIER" "$HAPTO_MEM" -- python harness/loop.py --pool full:1000 \
  --label haptoHAB --config champion \
  --on DELFIN_FFFREE_HAPTO_H --off '' --ab > results/haptoHAB.log 2>&1
echo "===== haptoHAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|build (off|on)" results/haptoHAB.log | tail -8
echo "===== FERTIG  $(date -u +%H:%M:%S) ====="
