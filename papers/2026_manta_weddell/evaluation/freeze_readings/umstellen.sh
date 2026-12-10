#!/usr/bin/env bash
# umstellen.sh -- 10.11.2026: cmp_all.sh (night parallelism) stops after its current run via WAECHTER_STOPP, which also
# ends guard_srv.sh; once cmp_all.sh has exited, remove the stop file and restart guard_srv.sh and the
# day/night-aware cmp_all2.sh.
H=$(cd "$(dirname "$0")" && pwd)
while pgrep -f "bash cmp_all.sh" >/dev/null || pgrep -f "bash guard_srv.sh" >/dev/null; do sleep 60; done
rm -f "$H/WAECHTER_STOPP"
cd "$H" && nohup bash guard_srv.sh >> out/waechter_srv.log 2>&1 < /dev/null &
cd "$H" && nohup bash cmp_all2.sh >> out/cmp_alle.log 2>&1 < /dev/null &
echo "[$(date -Is)] umgestellt"
