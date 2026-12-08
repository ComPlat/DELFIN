#!/usr/bin/env bash
# Stratified, DETERMINISTIC pool sampler over Batch.txt.
#
# WHY NOT head -50000 OR A RANDOM DRAW.  Batch.txt is refcode-sorted, so `head` gives an
# alphabetical slice -- a biased sample of whatever refcode prefixes happen to come first.
# A uniform random draw is better but still reproduces the corpus imbalance: the frequent
# metals (Cu, Zn, Fe, Co) and the small ligands would dominate, and exactly the systems that
# STRESS the builder -- rare metals, huge polydentates, multi-metal cages -- would appear only
# in proportion to their rarity.  A pool meant to certify a release has to cover the space,
# not mirror its histogram.
#
# WHAT IT DOES.  Two axes, both read straight off the SMILES, no chemistry toolkit needed:
#   METAL   = the first bracketed element that is NOT in the organic subset (B C N O P S
#             F Cl Br I H).  That is the DELFIN convention for "this is the metal".
#   SIZE    = SMILES length in 40-character bands (0-39, 40-79, ...).  Length correlates with
#             ligand count, denticity and ring systems -- it is a crude but honest proxy for
#             "how hard is this to build", and it needs no parsing that could go wrong.
# Bucket = METAL_SIZEBAND.  The sampler then ROUND-ROBINS across buckets, taking one system
# from each in turn, until the target is reached.  Effect: every metal and every size band is
# present from the first thousand onward; a bucket with 3 members contributes all 3, a bucket
# with 20 000 contributes its share but never crowds the others out.
#
# Deterministic: buckets and members are sorted by refcode, no RNG, same input -> same output.
# Exclusions: refcodes already used for landing decisions are dropped, so the pool is NEW.
#
# Usage: make_diverse_pool.sh <N> <out.txt> [exclude.txt ...]
set -uo pipefail
N="${1:?Zielgroesse fehlt}"
OUT="${2:?Ausgabedatei fehlt}"
shift 2
SRC=$HOME/agent_workspace/MANTA2/Batch.txt
[ -s "$SRC" ] || { echo "[pool] ABBRUCH: $SRC fehlt"; exit 2; }

EXC=$(mktemp); : > "$EXC"
for f in "$@"; do
  [ -s "$f" ] && cut -d'|' -f1 "$f" | cut -d';' -f1 >> "$EXC"
done
sort -u "$EXC" -o "$EXC"
echo "[pool] Ausschluss: $(wc -l < "$EXC") Refcodes"

awk -v N="$N" -v EXC="$EXC" -v MINAT="${MINAT:-0}" '
BEGIN {
  FS=";"
  split("B C N O P S F Cl Br I H", o, " "); for (i in o) org[o[i]] = 1
  while ((getline line < EXC) > 0) excl[line] = 1
}
function heavy(smi,   t, k, n) {
  # SCHWERATOME zaehlen, ohne Chemie-Toolkit: jede eckige Klammer ist GENAU EIN Atom
  # ([Cd-3], [N+], [C@H] -- der Wasserstoff darin ist implizit und zaehlt nicht), danach
  # bleiben die unbeklammerten Organik-Atome uebrig.  Zweistellige Symbole (Cl, Br) zuerst,
  # sonst zaehlt man sie doppelt.  Ergebnis ist eine knappe Untergrenze, nie eine Ueberzaehlung.
  t = smi; n = 0
  n += gsub(/\[[^]]*\]/, "", t)          # bracketed atoms -> 1 each, then removed
  n += gsub(/Cl|Br/, "", t)
  n += gsub(/[BCNOPSFI]/, "", t)         # remaining uppercase organic-subset atoms
  n += gsub(/[bcnops]/, "", t)           # lowercase aromatic
  return n
}
{
  rc = $1; smi = $2
  if (rc == "" || smi == "" || (rc in excl)) next
  if (MINAT > 0 && heavy(smi) < MINAT) { skipped_small++; next }
  # METAL: first bracketed element outside the organic subset.
  metal = "?"
  s = smi
  while (match(s, /\[[A-Z][a-z]?/)) {
    tok = substr(s, RSTART+1, RLENGTH-1)
    if (!(tok in org)) { metal = tok; break }
    s = substr(s, RSTART+RLENGTH)
  }
  band = int(length(smi) / 40)
  key = metal "_" band
  n[key]++
  item[key, n[key]] = rc "|" smi
}
END {
  # buckets in a stable order
  nk = 0
  for (k in n) { keys[++nk] = k }
  # insertion sort on the key names -> deterministic, no asort dependency
  for (i = 2; i <= nk; i++) { v = keys[i]; j = i - 1
    while (j > 0 && keys[j] > v) { keys[j+1] = keys[j]; j-- }
    keys[j+1] = v }
  taken = 0; round = 1
  while (taken < N) {
    progress = 0
    for (i = 1; i <= nk; i++) {
      k = keys[i]
      if (round <= n[k]) { print item[k, round]; taken++; progress = 1
                           if (taken >= N) break }
    }
    if (!progress) break          # every bucket exhausted
    round++
  }
  printf("[pool] %d Systeme aus %d Buckets (%d Runden); %d zu klein uebersprungen\n", taken, nk, round, skipped_small) > "/dev/stderr"
}' "$SRC" > "$OUT"

rm -f "$EXC"
echo "[pool] geschrieben: $OUT  ($(wc -l < "$OUT") Zeilen)"
echo "[pool] Metall-Verteilung (Top 15):"
cut -d'|' -f2 "$OUT" | grep -oE '\[[A-Z][a-z]?' | tr -d '[' | sort | uniq -c | sort -rn | head -15 | sed 's/^/    /'
echo "[pool] Groessenbaender:"
awk -F'|' '{b=int(length($2)/40); c[b]++} END {for (k in c) printf "    %3d-%3d Zeichen: %6d\n", k*40, k*40+39, c[k]}' "$OUT" | sort -n
