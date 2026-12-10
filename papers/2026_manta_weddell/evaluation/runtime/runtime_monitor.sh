#!/usr/bin/env bash
# runtime_monitor.sh OUTFILE CPULIST -- once a minute: load average, busy share of the measurement's pinned logical CPUs and of
# their SMT siblings (from /proc/stat deltas), and the running processes on the machine by user and by command name
# (other users' and other jobs' load).  One JSON line per minute.  Ends when OUTFILE.stop exists.
OUT=${1:?out}; LIST=${2:?cpulist}
expand() { local r a b; for r in ${1//,/ }; do if [[ $r == *-* ]]; then a=${r%-*}; b=${r#*-}; seq "$a" "$b"; else echo "$r"; fi; done; }
mapfile -t PIN < <(expand "$LIST")
declare -A SIB
for c in "${PIN[@]}"; do s=$(tr ',' '\n' < /sys/devices/system/cpu/cpu$c/topology/thread_siblings_list | grep -vx "$c" | head -1); SIB[$c]=$s; done
snap() { awk '/^cpu[0-9]/{id=substr($1,4); t=0; for(i=2;i<=NF;i++) t+=$i; idle=$5+$6; print id, t, idle}' /proc/stat; }
declare -A T0 I0
while read -r id t i; do T0[$id]=$t; I0[$id]=$i; done < <(snap)
while [ ! -e "$OUT.stop" ]; do
  sleep 60
  declare -A T1 I1
  while read -r id t i; do T1[$id]=$t; I1[$id]=$i; done < <(snap)
  bp=0; bs=0
  for c in "${PIN[@]}"; do
    dt=$(( T1[$c] - T0[$c] )); di=$(( I1[$c] - I0[$c] )); [ $dt -gt 0 ] && bp=$(( bp + 1000 * (dt - di) / dt ))
    s=${SIB[$c]}; dt=$(( T1[$s] - T0[$s] )); di=$(( I1[$s] - I0[$s] )); [ $dt -gt 0 ] && bs=$(( bs + 1000 * (dt - di) / dt ))
  done
  n=${#PIN[@]}
  for k in "${!T1[@]}"; do T0[$k]=${T1[$k]}; I0[$k]=${I1[$k]}; done
  users=$(ps -eo stat=,user= | awk '$1 ~ /^R/ {c[$2]++} END {s=""; for (u in c) s=s sprintf("\"%s\":%d,", u, c[u]); sub(/,$/, "", s); print s}')
  cmds=$(ps -eo stat=,comm= | awk '$1 ~ /^R/ {c[$2]++} END {n=0; for (k in c) {print c[k], k}}' | sort -rn | head -8 | awk '{printf "\"%s\":%d,", $2, $1}' | sed 's/,$//')
  printf '{"t":"%s","load":"%s","pinned_busy_pct":%.1f,"sibling_busy_pct":%.1f,"running_by_user":{%s},"running_by_cmd":{%s}}\n' \
    "$(date -Is)" "$(cut -d' ' -f1-3 /proc/loadavg)" "$(echo "$bp / $n / 10" | bc -l)" "$(echo "$bs / $n / 10" | bc -l)" "$users" "$cmds" >> "$OUT"
done
