#!/bin/bash
# Read-only checks of prototype_gene.py runs in scratch_small. Run with: bash check_gene_results.sh
cd "$(dirname "$0")" || exit 1
[ -d baseline ] || { echo "no baseline/ folder in $PWD - is this script in scratch_small?"; exit 1; }
export LC_ALL=C
SPECS=("97 1:97 12:193" "102 6:102 7:198" "103 7:103 1:199" "181 1:181 12:277")
echo "working in $PWD"

echo; echo "=== 1. running jobs and non-empty error files"
squeue -u "$USER" -h -o "%i %j %T" 2>/dev/null | grep -v " bash " || echo "no jobs running"
for f in gene_*.err; do
  [ -s "$f" ] && { echo "--- $f (non-empty)"; cat "$f"; }
done

echo; echo "=== 2. what each run reported"
for f in gene_*.out; do echo "--- $f"; cat "$f"; done

echo; echo "=== 3. outputs checked independently of the script's own report"
for spec in "${SPECS[@]}"; do
  set -- $spec; phys=$1; shift
  d=gene_$phys
  [ -d "$d/tile_fastqs" ] || { echo "$phys: no output folder (job not run or failed)"; continue; }
  logicals=()
  for pair in "$@"; do
    tile=${pair%%:*}; logical=${pair##*:}; logicals+=("$logical")
    r1=$d/tile_fastqs/${logical}_S${logical}_R1_001.fastq.gz; r2=${r1/_R1_/_R2_}
    if [ ! -f "$r1" ] || [ ! -f "$r2" ]; then echo "$phys tile $tile -> $logical: MISSING output files"; continue; fi
    zcat "$r1" | awk 'NR%4==1{print $1}' | sort > $d/out_$logical.ids
    written=$(wc -l < $d/out_$logical.ids)
    said=$(awk -F'\t' -v k="assigned:$tile" '$1==k{print $2}' $d/summary.tsv)
    sort baseline/$logical.ids > $d/base_$logical.ids
    base=$(wc -l < $d/base_$logical.ids)
    rec=$(comm -12 $d/base_$logical.ids $d/out_$logical.ids | wc -l)
    miss=$(comm -23 $d/base_$logical.ids $d/out_$logical.ids | wc -l)
    extra=$(comm -13 $d/base_$logical.ids $d/out_$logical.ids | wc -l)
    gz=$(file "$r1" "$r2" | grep -vc "gzip compressed")
    sync=$(cmp -s <(zcat "$r1" | awk 'NR%4==1{print $1}') <(zcat "$r2" | awk 'NR%4==1{print $1}') && echo in-sync || echo DESYNC)
    printf "%s tile %-3s -> %-4s written %8d (script said %s) | baseline %8d, recovered %8d, missing %6d, new-only %7d | non-gzip %s, %s\n" \
      "$phys" "$tile" "$logical" "$written" "$said" "$base" "$rec" "$miss" "$extra" "$gz" "$sync"
  done
  if [ ${#logicals[@]} -eq 2 ]; then
    echo "$phys: pairs in both outputs: $(comm -12 $d/out_${logicals[0]}.ids $d/out_${logicals[1]}.ids | wc -l)"
  fi
done
