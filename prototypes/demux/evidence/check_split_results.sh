#!/bin/bash
# Read-only checks of prototype_split.py runs. Run with: bash check_split_results.sh
cd "$(dirname "$0")" || exit 1
[ -d baseline ] || { echo "no baseline/ folder in $PWD - is this script in scratch_small?"; exit 1; }
echo "working in $PWD"

echo; echo "=== 1. running jobs and non-empty error files"
squeue -u "$USER" -h -o "%i %j %T" | grep -v " bash " || echo "no jobs running"
for f in split_*.err; do
  [ -s "$f" ] && { echo "--- $f (non-empty)"; cat "$f"; }
done

echo; echo "=== 2. each output set against the baseline (IDs)"
for p in "97 97 193" "102 102 198" "103 103 199" "181 181 277"; do
  set -- $p; phys=$1; shift
  for t in "$@"; do
    f=split_t1_${phys}/tile_fastqs/${t}_S${t}_R1_001.fastq.gz
    if [ ! -f "$f" ]; then echo "$t: MISSING $f (job not run or failed)"; continue; fi
    cmp -s <(zcat "$f" | awk 'NR%4==1{print $1}' | sort) baseline/$t.ids \
      && echo "$t: ids identical to baseline" || echo "$t: ids DIFFER from baseline"
  done
done

echo; echo "=== 3. records against the intern's output (sorted, byte for byte)"
for p in "97 97 193" "102 102 198" "103 103 199" "181 181 277"; do
  set -- $p; phys=$1; shift
  for t in "$@"; do for m in R1 R2; do
    new=split_t1_${phys}/tile_fastqs/${t}_S${t}_${m}_001.fastq.gz
    old=tile_fastqs/${t}_S${t}_${m}_001.fastq.gz
    if [ ! -f "$new" ] || [ ! -f "$old" ]; then echo "$t $m: skipped (missing file)"; continue; fi
    a=$(zcat "$new" | paste - - - - | sort | md5sum); b=$(zcat "$old" | paste - - - - | sort | md5sum)
    [ "$a" = "$b" ] && echo "$t $m records identical" || echo "$t $m records DIFFERENT"
  done; done
done

echo; echo "=== 4. gzip validity and R1/R2 pair order, every new output"
echo "non-gzip files: $(ls split_*/tile_fastqs/*.fastq.gz 2>/dev/null | xargs -r file | grep -vc 'gzip compressed')"
for f in split_*/tile_fastqs/*_R1_001.fastq.gz; do
  [ -f "$f" ] || continue
  cmp -s <(zcat "$f" | awk 'NR%4==1{print $1}') <(zcat "${f/_R1_/_R2_}" | awk 'NR%4==1{print $1}') \
    && echo "$f: pair in sync" || echo "$f: DESYNC"
done

echo; echo "=== 5. pairs present in both outputs of a physical sample"
for p in "97 97 193" "102 102 198" "103 103 199" "181 181 277"; do
  set -- $p; phys=$1; a=$2; b=$3
  fa=split_t1_${phys}/tile_fastqs/${a}_S${a}_R1_001.fastq.gz; fb=split_t1_${phys}/tile_fastqs/${b}_S${b}_R1_001.fastq.gz
  [ -f "$fa" ] && [ -f "$fb" ] || { echo "$phys: skipped"; continue; }
  echo "$phys: $(comm -12 <(zcat $fa | awk 'NR%4==1{print $1}' | sort) <(zcat $fb | awk 'NR%4==1{print $1}' | sort) | wc -l) pairs in both outputs"
done

echo; echo "=== 6. -p 4 vs -p 1 (sample 97)"
for t in 97 193; do
  a=split_t1_97/tile_fastqs/${t}_S${t}_R1_001.fastq.gz; b=split_t4_97/tile_fastqs/${t}_S${t}_R1_001.fastq.gz
  [ -f "$a" ] && [ -f "$b" ] || { echo "$t: skipped (missing)"; continue; }
  cmp -s <(zcat $a | awk 'NR%4==1{print $1}' | sort) <(zcat $b | awk 'NR%4==1{print $1}' | sort) \
    && echo "$t: -p 1 and -p 4 give the same IDs" || echo "$t: -p 1 and -p 4 DIFFER"
done

echo; echo "=== 7. summary lines from the .out files"
grep -H -E "nt\):|->|pairs by number|peak RSS|CPU seconds" split_*.out
