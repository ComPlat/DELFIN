#!/usr/bin/env bash
# canon_one.sh SRC_XYZ DST_XYZ -- one system's frames in canonical order (md5 of the atom block), the awk program of
# ANALYSE_2026_10_20_ml_targets/skripte/canon_archive.sh verbatim (byte-identical output, checked 09.11.2026).
awk 'NF==1 && $1 ~ /^[0-9]+$/ {n=$1; getline h; blk=""; for(i=0;i<n;i++){getline l; blk=blk l "\n"}
     cmd="md5sum"; printf "%s", blk |& cmd; close(cmd, "to"); cmd |& getline m; close(cmd); split(m, b, " ");
     k++; key[k]=b[1] sprintf("%06d", k); hdr[k]=h; body[k]=blk; cnt[k]=n}
     END {for(i=1;i<=k;i++) idx[i]=i; for(i=2;i<=k;i++){j=i; while(j>1 && key[idx[j-1]] > key[idx[j]]){t=idx[j]; idx[j]=idx[j-1]; idx[j-1]=t; j--}}
          for(i=1;i<=k;i++){q=idx[i]; printf "%d\n%s\n%s", cnt[q], hdr[q], body[q]}}' "$1" > "$2.part" && mv "$2.part" "$2"
