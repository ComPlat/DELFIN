#!/usr/bin/env bash
# d8 CN4 MUST be square-planar: impose it on the PRIMARY frame, not only as a sibling.
#
# THE CASE (user, 2026-07-31, by opening one file).  results/probe_ablateCD_off/TMC147282.xyz is
# a Pt(II) with a RIGID PLANAR tetradentate ligand, and the manifold carries frames labelled
# "see-saw N0-N1-ax" and "trans-SS".  The eye has been saying so in plain words on every
# affected frame, hard, severity 4:
#
#     d8 Pt CN4 built TETRAHEDRAL (T-4 0.3 < SP-4 37); must be square-planar
#
# MEASURED over 300 champion systems / 7155 frames: 353 such findings, ALL of them this one
# case (265 Pt, 88 Pd), and 194 of the 353 sit on frames where it is the ONLY hard finding.
# Over the full 995-system archive core_geom is 1041 frames with 609 SOLO = +2.18 points of
# clean frames from this single cause.  Nothing here is a judgement call: a d8 Pt(II)/Pd(II)
# cannot be tetrahedral.
#
# WHY THE CHAMPION DOES NOT CATCH IT.  D8_SQ_ADD is ADDITIVE by design -- it appends an SP-4
# sibling and leaves the tetrahedral primary in place, deliberately, so a bulky ligand that
# clashes under SP-4 keeps a valid frame.  That is the right rule for Rh/Ir (the comment cites
# TMC062079, an Ir pincer whose isomers collapsed when a square was forced).  It is the wrong
# rule for Ni/Pd/Pt/Au, which the same file already calls "reliably SP-4" and separates into
# _D8_SQ_ISO_METALS for exactly this reason.
#
# DELFIN_FFFREE_D8_SQ_ISO already implements the imposition and is DARK (not a champion flag).
# So this run switches on something that exists, on the metals the code itself has already
# scoped, rather than adding a mechanism.
#
# THE RISK, stated up front: this REMOVES frames (the tetrahedral ones), and the gate has an
# absolute completeness floor plus a hard ccdc_isomer_lost axis.  If a T-4 frame is what
# MolBar counts as a distinct isomer, the run will show isomer loss and must not land.  The
# user's position is that losing unrealistic frames is a gain -- but that is a decision about
# the GATE, and this A/B is what turns it into a measured question instead of an opinion.
set -uo pipefail
cd $HOME/agent_workspace/MANTA2

if ! grep -q "DELFIN_FFFREE_D8_SQ_ISO" $HOME/ComPlat/DELFIN/delfin/smiles_converter.py; then
  echo "[d8isoAB] FLAG ABSENT from the source -- refusing to measure nothing."; exit 2
fi

: "${D8_TIER:=main}" ; : "${D8_MEM:=700G}"
export LOOP_PER_TIMEOUT=14400 LOOP_PARALLEL="${LOOP_PARALLEL:-180}" LOOP_DETECT_PARALLEL=96
echo "===== starte d8isoAB  $(date -u +%H:%M:%S) ====="
bash EYE/capped.sh --tier "$D8_TIER" "$D8_MEM" -- python harness/loop.py --pool full:1000 \
  --label d8isoAB --config champion \
  --on DELFIN_FFFREE_D8_SQ_ISO --off '' --ab > results/d8isoAB.log 2>&1
echo "===== d8isoAB rc=$?  $(date -u +%H:%M:%S) ====="
grep -iE "REACH|BYTE-PARTITION|AFFECTED NEVER-WORSE|never_worse_ok|VERDICT|isomer|reality" \
  results/d8isoAB.log | tail -14
