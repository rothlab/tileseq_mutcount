#!/bin/bash
#SBATCH -J cmp_full
#SBATCH --partition=dept_cpu
#SBATCH --mem=16g
#SBATCH -c 2
#SBATCH -t 02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -uo pipefail
export LC_ALL=C

RAW=$HOME/tsm_mutcount_test/Plate2
NEW=$SLURM_SUBMIT_DIR/split_full_97/tile_fastqs
TMP=/scr/$SLURM_JOB_ID
mkdir -p "$TMP" || { TMP=/tmp/cmp_$SLURM_JOB_ID; mkdir -p "$TMP"; }
trap 'rm -rf "$TMP"' EXIT

echo "host $(hostname), temp dir $TMP"
ok=0; bad=0
for t in 97 193; do
  for m in R1 R2; do
    new=$NEW/${t}_S${t}_${m}_001.fastq.gz
    old=$RAW/tile_fastqs/${t}_S${t}_${m}_001.fastq.gz
    if [ ! -s "$new" ] || [ ! -s "$old" ]; then
      echo "$t $m: MISSING or empty file (new: $new, intern: $old)"; bad=$((bad+1)); continue
    fi
    echo "$t $m: reads new $(( $(zcat "$new" | wc -l) / 4 )), intern $(( $(zcat -f "$old" | wc -l) / 4 ))"
    a=$(zcat "$new" | paste - - - - | sort -T "$TMP" -S 4G | md5sum)
    b=$(zcat -f "$old" | paste - - - - | sort -T "$TMP" -S 4G | md5sum)
    if [ "$a" = "$b" ]; then echo "$t $m: records identical"; ok=$((ok+1))
    else echo "$t $m: records DIFFERENT"; bad=$((bad+1)); fi
  done
done
echo "summary: $ok identical, $bad different or missing (of 4)"
