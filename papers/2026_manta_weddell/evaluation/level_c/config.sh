#!/usr/bin/env bash
# config.sh -- level C (VORREGISTRIERUNG_PAPER_NACHTRAG_2026_11_13_EBENEN.md, item 1 C): one GFN2-xTB protocol on the
# level-B frames of every tool, on the 1000 CREST/GOAT molecules.  Sourced by every script in this folder.
#
# A tool is named by its level-A/B READING label L (= the cmp chain label without "cmp_"), e.g. molsimplify_s1,
# mace_s1, mace_ext_s1, mecobi_norelax_s1, architector_norelax_s1, rxembed_s1, molassembler_s1.  Everything else
# is derived from the cmp chain (FREEZE2_AUSWERTUNG/cmp_part.sh):
#   MANTA2/results/archive_cmp_<L>/        the tool's frames in ITS OWN ORDER (symlinks to the returned archive)
#   MANTA2/results/archive_canon_cmp_<L>/  the same frames in canonical order (md5 of the atom block)
#   MANTA2/results/rows_RVF_canon_cmp_<L>.json   the frozen WEDDELL reading of the canonical archive
# MANTA: never here before the user's release (Lockbox); ec_guard refuses any label starting with manta unless
# FREEZE2_AUSWERTUNG/out/LOCKBOX_GEOEFFNET exists.
set -uo pipefail
EC=$HOME/agent_workspace/EBENE_C
XPKG=$HOME/agent_workspace/justus_batch/RUN_2026_10_xtb          # the xTB package (tools/, server/, inputs/)
M2=$HOME/agent_workspace/MANTA2
R=$M2/results
FZ=$HOME/agent_workspace/FREEZE2_AUSWERTUNG
LIST1000=$HOME/agent_workspace/justus_batch/RUN_2026_10_crestgoat/inputs/crestgoat_1000_v3.txt
SMILES=$HOME/agent_workspace/justus_batch/RUN_2026_10/inputs/Batch_v2.txt
SPIN_TABLE=$XPKG/inputs/spin_table_v2.tsv
XS=$HOME/agent_workspace/justus_returned/runs_2026_10_xtb_server   # xtb env (xtb 6.7.1 lock) + the stage-2 RDs
XD=$HOME/agent_workspace/justus_returned/ebene_c_xtb               # NEW: level-C RDs (gitignored, never overwritten)
SD=$R/ebene_c                                                      # NEW: server-private stages (WEDDELL types)
MAN=$EC/manifests                                                  # selection manifests (no crystal data, in git)
XPY=$XS/xtb_env/bin/python
XTB_BIN=$XS/xtb_env/bin/xtb
EYE_STAMP_EXPECTED=7f75025a34445ade      # eye_version of every level-A reading (eyever_RVF_canon_cmp_*_s1.json)
# xTB protocol: the one the stage-2 server runs used (config.sh of the package): 1 thread, 3600 s, all spins
XTB_SHA256_EXPECTED=481a1e7d8151fc08e0341b8e06ab60ac09cf1c2628738eeb83346271274bf8f4   # = package config.sh
EC_THREADS=1
EC_TIMEOUT=3600
EC_SPIN_MODE=all
EC_NONE_SLOTS=3
EC_UNITS_PER_SHARD=600
# PYTHONNOUSERSITE=1 only for the xtb env and the selection interpreter (NUS below); the eye and probe chain runs
# exactly as in level A (FREEZE2_AUSWERTUNG), whose interpreters take numpy from ~/.local -- never set it there.
NUS=(env PYTHONNOUSERSITE=1)
unset PYTHONPATH || true

ec_guard() {   # ec_guard LABEL -- refuse MANTA before the lockbox release
    case "$1" in
        manta*|*manta*) [ -f "$FZ/out/LOCKBOX_GEOEFFNET" ] || { echo "FATAL: $1 = MANTA, Lockbox nicht freigegeben"; exit 2; };;
    esac
}

ec_tool() {    # ec_tool LABEL -> ARCH (real archive dir, tool order), TOOLNAME, CANON, ROWS, EYEVER; checks
    L=$1; ec_guard "$L"
    local A=$R/archive_cmp_$L f d
    [ -d "$A" ] || { echo "FATAL: $A fehlt (cmp-Kette fuer $L noch nicht gelaufen)"; exit 2; }
    f=$(find "$A" -maxdepth 1 -name '*.xyz' | sort | head -1)
    if [ -L "$f" ]; then
        d=$(dirname "$(readlink -f "$f")")
        # every link must point into the same folder, else use the link folder itself
        if find "$A" -maxdepth 1 -name '*.xyz' -printf '%l\n' | sed 's|/[^/]*$||' | sort -u | grep -qvx "$d"; then ARCH=$A; else ARCH=$d; fi
    else
        ARCH=$A
    fi
    TOOLNAME=${L%_s1}                       # tool name inside units/manifests (molsimplify, mace, mecobi_norelax, ...)
    CANON=$R/archive_canon_cmp_$L
    ROWS=$R/rows_RVF_canon_cmp_$L.json
    EYEVER=$R/eyever_RVF_canon_cmp_$L.json
    [ -f "$ROWS" ] || { echo "FATAL: $ROWS fehlt (Augenlesung $L nicht fertig)"; exit 2; }
    grep -q "\"eye_version\": \"$EYE_STAMP_EXPECTED\"" "$EYEVER" \
        || { echo "FATAL: $EYEVER traegt nicht das Freeze-Auge $EYE_STAMP_EXPECTED"; exit 2; }
}
