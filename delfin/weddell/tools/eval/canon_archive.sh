#!/usr/bin/env bash
# canon_archive.sh SRC_DIR DST_DIR -- copy of an archive with every system's frames in a canonical order
# (sorted by the md5 of the frame's atom block; 30.10.2026).  The probe (and partly the eye) read frame 0
# specially, so their verdicts on the SAME frames change with the order (one system: A_inter 0 -> 23 on the
# reversed frame file).  Comparing a ranked arm with an unranked one therefore needs one common order.
# Both directories are plain arguments; no private layout.
set -uo pipefail
S=$1; D=$2
[ -e "$D" ] && { echo "$D exists"; exit 2; }
mkdir -p "$D"
for f in "$S"/*.xyz; do
    awk 'NF==1 && $1 ~ /^[0-9]+$/ {n=$1; getline h; blk=""; for(i=0;i<n;i++){getline l; blk=blk l "\n"}
         cmd="md5sum"; printf "%s", blk |& cmd; close(cmd, "to"); cmd |& getline m; close(cmd); split(m, b, " ");
         k++; key[k]=b[1] sprintf("%06d", k); hdr[k]=h; body[k]=blk; cnt[k]=n}
         END {for(i=1;i<=k;i++) idx[i]=i; for(i=2;i<=k;i++){j=i; while(j>1 && key[idx[j-1]] > key[idx[j]]){t=idx[j]; idx[j]=idx[j-1]; idx[j-1]=t; j--}}
              for(i=1;i<=k;i++){q=idx[i]; printf "%d\n%s\n%s", cnt[q], hdr[q], body[q]}}' "$f" > "$D/$(basename "$f")"
done
echo "fertig $2 $(ls "$D" | wc -l)"
