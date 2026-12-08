#!/usr/bin/env bash
# kalib_vergleich.sh -- external identity check (ident.py) on the 145 calibration systems (dev pool, no lockbox) for all
# six tools, same ids, same frame cap (100, canonical/as-built order), one after the other. 10.11.2026.
cd "$(dirname "$0")"; mkdir -p kalib_ccdc_; I=kalib_v1_schluessel_ccdc_/calib.ids
cp "$I" kalib_ccdc_/calib.ids
nice -n 10 env_x2m/bin/python eingabe_check.py eingabe_check_ccdc_.tsv; echo "[$(date -Is)] eingabe_check fertig"
run() { [ -s "kalib_ccdc_/$1.jsonl" ] && return; nice -n 10 env_x2m/bin/python ident.py "$2" kalib_ccdc_/calib.ids "kalib_ccdc_/$1.jsonl" --workers 16 --max-frames 100 > "kalib_ccdc_/$1.log" 2>&1; echo "[$(date -Is)] $1 fertig"; }
run kristall ~/agent_workspace/MANTA2/ccdc/clean_v2
run manta $HOME/agent_workspace/MANTA2/results/archive_canon_l10a_cod
run architector $HOME/agent_workspace/MANTA2/results/archive_canon_cmp_architector_calib
run molsimplify $HOME/agent_workspace/MANTA2/results/archive_canon_cmp_molsimplify_calib
run mace $HOME/agent_workspace/MANTA2/results/archive_canon_cmp_mace_calib
run molassembler ~/agent_workspace/KONKURRENZ_MOLASSEMBLER/runner/out/molassembler_calib/archive_molassembler_calib
run rxembed ~/agent_workspace/KONKURRENZ_RXEMBED/runner/out/rxembed_calib/archive_rxembed_calib
echo "alle fertig"
