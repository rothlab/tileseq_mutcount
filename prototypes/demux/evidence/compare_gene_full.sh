#!/bin/bash
#SBATCH -J cmp_gene
#SBATCH --partition=dept_cpu
#SBATCH --mem=16g
#SBATCH -c 2
#SBATCH -t 02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# Whole-gene output of one physical sample against the intern's per-tile output. Read-only.
# usage: sbatch compare_gene_full.sh <physical> <logical>:<tile> [<logical>:<tile>]
#   e.g. sbatch compare_gene_full.sh 102 102:6 198:7
set -uo pipefail
export LC_ALL=C

PHYS=${1:?usage: sbatch compare_gene_full.sh <physical> <logical>:<tile> [<logical>:<tile>]}
shift
RAW=$HOME/tsm_mutcount_test/Plate2
RUN=$SLURM_SUBMIT_DIR/gene_full_$PHYS
NEW=$RUN/tile_fastqs
OLD=$RAW/tile_fastqs
TMP=/scr/$SLURM_JOB_ID
mkdir -p "$TMP" || { TMP=/tmp/cmpg_$SLURM_JOB_ID; mkdir -p "$TMP"; }
trap 'rm -rf "$TMP"' EXIT
declare -A TILE
LOGICALS=()
for pair in "$@"; do l=${pair%%:*}; TILE[$l]=${pair##*:}; LOGICALS+=("$l"); done
echo "host $(hostname), physical sample $PHYS, logical samples ${LOGICALS[*]}"

ids() { zcat -f "$1" | awk 'NR%4==1{print $1}' | sort -S 4G -T "$TMP"; }

for t in "${LOGICALS[@]}"; do
  new=$NEW/${t}_S${t}_R1_001.fastq.gz; old=$OLD/${t}_S${t}_R1_001.fastq.gz
  if [ ! -s "$new" ] || [ ! -s "$old" ]; then echo "$t: MISSING $new or $old"; continue; fi
  ids "$new" > $TMP/new_$t.ids; ids "$old" > $TMP/old_$t.ids
  said=$(awk -F'\t' -v k="assigned:${TILE[$t]}" '$1==k{print $2}' $RUN/summary.tsv)
  gz=$(file "$new" "${new/_R1_/_R2_}" | grep -vc "gzip compressed")
  sync=$(cmp -s <(zcat "$new" | awk 'NR%4==1{print $1}') <(zcat "${new/_R1_/_R2_}" | awk 'NR%4==1{print $1}') && echo in-sync || echo DESYNC)
  printf "%s (tile %s): intern %d | new %d (script said %s) | recovered %d, missing %d, new-only %d | non-gzip %s, %s\n" \
    "$t" "${TILE[$t]}" "$(wc -l < $TMP/old_$t.ids)" "$(wc -l < $TMP/new_$t.ids)" "$said" \
    "$(comm -12 $TMP/old_$t.ids $TMP/new_$t.ids | wc -l)" "$(comm -23 $TMP/old_$t.ids $TMP/new_$t.ids | wc -l)" \
    "$(comm -13 $TMP/old_$t.ids $TMP/new_$t.ids | wc -l)" "$gz" "$sync"
done
if [ ${#LOGICALS[@]} -eq 2 ] && [ -s $TMP/new_${LOGICALS[0]}.ids ] && [ -s $TMP/new_${LOGICALS[1]}.ids ]; then
  echo "pairs in both new outputs: $(comm -12 $TMP/new_${LOGICALS[0]}.ids $TMP/new_${LOGICALS[1]}.ids | wc -l)"
fi
