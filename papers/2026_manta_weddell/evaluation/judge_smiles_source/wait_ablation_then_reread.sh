#!/usr/bin/env bash
# wait_ablation_then_reread.sh -- after the level-C finisher has finished the rxembed ablation (out_ec/ABLATION.done,
# its distinct counts on the old rows exist), re-read the ablation's affected systems with the built SMILES.
# Pinned off the CPUs of the runtime measurement (LAUFZEIT_MESSUNG: 72-95,168-191).
O=$HOME/agent_workspace/PENDINGS_2026_11_24/out_ec
until [ -e "$O/ABLATION.done" ] || [ -e "$O/STOP" ]; do sleep 300; done
[ -e "$O/STOP" ] && exit 1
H=$(cd "$(dirname "$0")" && pwd)
exec taskset -c 0-71,96-167,192-383 bash "$H/reread_label.sh" rxembed_cs2000 canon_cmp_rxembed_s1_cs2000 48
