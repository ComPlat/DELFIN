#!/usr/bin/env bash
# xtb.sh STEP LABEL [...] -- Ebene C, step 2: the GFN2-xTB units of one tool on the SERVER, with the programs and
# the per-shard job of the Stufe-2 server runs (justus_batch/RUN_2026_10_xtb: tools/make_xtb_units.py,
# server/local_shard.sh = scripts/xtb_array.slurm in tmpdir mode, tools/xtb_shard.py, tools/xtb_unit.py,
# tools/collect_xtb.py), unchanged.  Protocol: xtb 6.7.1 (sha256 checked) --gfn 2 --opt --chrg Q --uhf U, gas
# phase, default level and cycles, 1 OpenMP thread (bit-reproducible), 3600 s per call (time-out = result), every
# allowed spin state (spin_slots.spin_states_all, no rule: 3 slots).  One platform: everything of Ebene C on
# qmchemserver (AMD EPYC 9654).
#
#   xtb.sh prepare LABEL [MANIFEST]   units + shards from the Ebene-C selection (select.sh); RD must not exist
#   xtb.sh seed    LABEL OLD_RD        re-use provably identical units of an earlier run (seed_reuse.py)
#   xtb.sh run     LABEL [PAR]         every shard without a final tar, PAR at a time x SLOTS x 1 thread
#   xtb.sh status  LABEL
#   xtb.sh collect LABEL               RD/collected (collect_xtb.py; role archives, frames_spins, ml_bonds)
# Env: RDNAME (default <LABEL>_c1000all_xtb), IDS (restrict prepare to these ids: tests), SLOTS (48),
#      TIER (side1115), CAP (default PAR x 40G), MANIFEST via argument (default $MAN/sel_c1000all_<LABEL>.tsv.gz)
# Long runs: setsid nohup nice -n 15 ionice -c3 bash xtb.sh run LABEL PAR > LOG 2>&1 &
H=$(cd "$(dirname "$0")" && pwd); source "$H/config.sh"
STEP=${1:?usage: xtb.sh prepare|seed|run|status|collect LABEL}; L=${2:?label}
ec_tool "$L"
RD=$XD/${RDNAME:-${L}_c1000all_xtb}
export XPY XTB_BIN XTB_SHA=$XTB_SHA256_EXPECTED PKG=$XPKG
export SLOTS=${SLOTS:-48} THREADS=$EC_THREADS TIMEOUT=$EC_TIMEOUT
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[ "$(sha256sum "$XTB_BIN" | cut -d' ' -f1)" = "$XTB_SHA" ] || { echo "FATAL: xtb sha256"; exit 2; }
case $STEP in
prepare)
    SEL=${3:-$MAN/sel_c1000all_$L.tsv.gz}
    [ -f "$SEL" ] || { echo "FATAL: $SEL fehlt (erst select.sh)"; exit 2; }
    ( cd "$(dirname "$SEL")" && grep "  $(basename "$SEL")\$" SHA256SUMS | tail -1 | sha256sum -c --quiet ) || { echo "FATAL: Pruefsumme $SEL"; exit 2; }
    [ -e "$RD" ] && { echo "FATAL: $RD existiert -- nie ueberschrieben"; exit 2; }
    mkdir -p "$XD"
    IDARG=(); [ -n "${IDS:-}" ] && IDARG=(--ids "$IDS")
    "$M2/EYE/capped.sh" --tier "${TIER:-side1115}" 40G -- "${NUS[@]}" nice -n 15 "$XPY" "$XPKG/tools/make_xtb_units.py" --archive "$ARCH" \
        --spin-table "$SPIN_TABLE" --tool "$TOOLNAME" --out "$RD" --select manifest --selection "$SEL" \
        --spin-mode "$EC_SPIN_MODE" --none-slots "$EC_NONE_SLOTS" --units-per-shard "$EC_UNITS_PER_SHARD" \
        --workers 8 "${IDARG[@]}" > "$XD/prep_$(basename "$RD").log" 2>&1
    head -1 "$XD/prep_$(basename "$RD").log" | cut -c1-300
    m=$(grep -o '"n_iso_key_mismatch": [0-9]*' "$XD/prep_$(basename "$RD").log" | awk '{print $2}')
    [ "${m:-1}" = 0 ] || { echo "FATAL: Isomerschluessel abweichend: ${m:-?}"; exit 2; }
    printf '{"tool":"%s","slots":%s,"threads":%s,"timeout_s":%s,"archive":"%s","protocol":"xtb --gfn 2 --opt --chrg Q --uhf U","io_mode":"server","keep_log":1,"ebene":"C","label":"%s"}\n' \
        "$TOOLNAME" "$SLOTS" "$THREADS" "$TIMEOUT" "$ARCH" "$L" > "$RD/run_meta.json"
    "${NUS[@]}" "$XPY" "$XPKG/server/provenance_server.py" --rd "$RD" --selection "$SEL" --archive "$ARCH" \
        --xtb "$XTB_BIN" --lock "$XPKG/env/xtb_explicit.lock" --repo "$HOME/agent_workspace" \
        --eye-label "RVF_canon_cmp_$L" --eye-env "$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt" \
        > "$RD/provenance_server.json"
    echo "$RD vorbereitet: $(ls "$RD/shards" | grep -c '^shard_') Shards, $(grep -o '"n_units": [0-9]*' "$RD/manifest.json" | head -1)"
    ;;
seed)
    OLD=${3:?old RD}
    nice -n 15 python3 "$H/seed_reuse.py" --new "$RD" --old "$OLD"
    ;;
run)
    PAR=${3:-1}
    [ -f "$RD/manifest.json" ] || { echo "FATAL: erst prepare"; exit 2; }
    todo=$(cd "$RD/shards" && ls shard_*.txt | sed 's/shard_\([0-9]*\)\.txt/\1/' | while read -r n; do [ -f "$RD/out/shard_$n.tar" ] || echo "$n"; done)
    n=$(echo "$todo" | grep -c . || true)
    echo "[$(date -Is)] $L: $n Shards offen, $PAR gleichzeitig x $SLOTS Slots x $THREADS Thread"
    [ "$n" -gt 0 ] || exit 0
    "$M2/EYE/capped.sh" --tier "${TIER:-side1115}" "${CAP:-$((PAR * 40))G}" -- \
        bash -c 'echo "$1" | xargs -P "$2" -I{} nice -n 15 ionice -c3 bash "$3/server/local_shard.sh" "$4" "$5" "$6" {}' _ \
        "$todo" "$PAR" "$XPKG" "$RD" "$ARCH" "$TOOLNAME"
    ;;
status)
    nt=$(ls "$RD/shards" | grep -c '^shard_.*\.txt$'); nf=$(ls "$RD/out" 2>/dev/null | grep -c '^shard_[0-9]*\.tar$' || true)
    nu=$(find "$RD/res" -name 'f*_u*.json' 2>/dev/null | wc -l)
    echo "$L: Shards fertig $nf/$nt, Einheiten-JSON $nu/$(grep -o '"n_units": [0-9]*' "$RD/manifest.json" | head -1 | awk '{print $2}')"
    ;;
collect)
    [ -e "$RD/collected" ] && { echo "FATAL: $RD/collected existiert"; exit 2; }
    ST=$(mktemp -d "$XD/.collect_XXXX")
    "$M2/EYE/capped.sh" --tier "${TIER:-side1115}" 40G -- "${NUS[@]}" nice -n 15 "$XPY" "$XPKG/tools/collect_xtb.py" \
        --results "$RD" --label "${L}_c1000_xtb" --stage "$ST" --commit "$(git -C "$HOME/agent_workspace" rev-parse HEAD)"
    rc=$?; rm -rf "$ST"; exit $rc
    ;;
*) echo "prepare|seed|run|status|collect"; exit 1;;
esac
