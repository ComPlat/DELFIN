#!/usr/bin/env bash
# umstellen.sh -- 10.11.2026: cmp_alle.sh (night parallelism) stops after its current run via WAECHTER_STOPP, which also
# ends waechter_srv.sh; once cmp_alle.sh has exited, remove the stop file and restart waechter_srv.sh and the
# day/night-aware cmp_alle2.sh.
H=$(cd "$(dirname "$0")" && pwd)
while pgrep -f "bash cmp_alle.sh" >/dev/null || pgrep -f "bash waechter_srv.sh" >/dev/null; do sleep 60; done
rm -f "$H/WAECHTER_STOPP"
cd "$H" && nohup bash waechter_srv.sh >> out/waechter_srv.log 2>&1 < /dev/null &
cd "$H" && nohup bash cmp_alle2.sh >> out/cmp_alle.log 2>&1 < /dev/null &
echo "[$(date -Is)] umgestellt"
