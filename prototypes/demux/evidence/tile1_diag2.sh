#!/bin/bash
#SBATCH -J tile1_diag2
#SBATCH --partition=dept_cpu
#SBATCH --mem=4g
#SBATCH -c 4
#SBATCH -t 01:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -uo pipefail
export LC_ALL=C
RAW=$HOME/tsm_mutcount_test/Plate2
REF=$SLURM_SUBMIT_DIR/split_full_97/ref
OUT=$SLURM_SUBMIT_DIR/tile1_diag
R1=$RAW/97_S97_R1_001.fastq.gz; R2=$RAW/97_S97_R2_001.fastq.gz
echo "host $(hostname)"

echo "=== A. seed sensitivity, tile 1, reads 5,000,001-6,000,000"
echo "(default should give aligned 400859 for R1 and 416431 for R2)"
profile() {
  awk -F'\t' '{
    n++; md=""
    for (i = 12; i <= NF; i++) if ($i ~ /^MD:Z:/) md = substr($i, 6)
    c = $4 - 1
    while (md != "") {
      if (match(md, /^[0-9]+/))         { c += substr(md, 1, RLENGTH); md = substr(md, RLENGTH + 1) }
      else if (substr(md, 1, 1) == "^") { match(md, /^\^[ACGTN]+/); c += RLENGTH - 1; md = substr(md, RLENGTH + 1) }
      else                              { c++; mm[c]++; md = substr(md, 2) }
    }
  }
  END { printf "aligned %d | mismatches at tile positions 1-36:", n; for (p = 1; p <= 36; p++) printf " %d", mm[p]; printf "\n" }'
}
BT="bowtie2 --no-head --no-sq --no-unal --local --rdg 12,1 --rfg 12,1 -p 4 -x $REF/tile_1 -s 5000000 -u 1000000"
for cfg in "default|" "seed at every offset|-i C,1,0" "short seeds (L=10), every offset|-L 10 -i C,1,0"; do
  name=${cfg%%|*}; opts=${cfg#*|}
  for m in 1 2; do
    flag=$([ $m = 1 ] && echo --norc || echo --nofw)
    printf "%s, R%s: " "$name" "$m"
    $BT $flag $opts -U $RAW/97_S97_R${m}_001.fastq.gz 2>/dev/null | profile
  done
done

echo; echo "=== B. mean base quality by cycle block (tile 1 is at R1 cycles 93-128, R2 cycles 23-58)"
qual() {
  zcat "$1" | awk -F: -v want="1101 1301 1401 1114 1212 1313 1412" '
    BEGIN { for (i = 33; i < 127; i++) Q[sprintf("%c", i)] = i - 33
            split(want, w, " "); for (k in w) ok[w[k]] = 1
            split("1 21 61 93 129", lo, " "); split("20 60 92 128 151", hi, " ") }
    NR % 4 == 1 { t = $5; if (t + 0 > 1414) exit; use = (t in ok) }
    use && NR % 4 == 0 { cnt[t]++; for (b = 1; b <= 5; b++) { s = 0; for (i = lo[b]; i <= hi[b]; i++) s += Q[substr($0, i, 1)]; sum[t, b] += s / (hi[b] - lo[b] + 1) } }
    END { for (t in ok) { printf "flowcell tile %s (%d reads):", t, cnt[t]; for (b = 1; b <= 5; b++) printf "  %s-%s: %.1f", lo[b], hi[b], sum[t, b] / cnt[t]; printf "\n" } }' | sort
}
echo "R1:"; qual $R1
echo "R2:"; qual $R2

echo; echo "=== C. R2-only pairs from flowcell tile 1114"
awk -F: '$5 == "1114"' $OUT/R2only.ids > $OUT/R2only_1114.ids
echo "count: $(wc -l < $OUT/R2only_1114.ids)"
echo "tile 1 reference:"; tail -n +2 $REF/tile_1.fasta
show() { awk 'NR==FNR{ids[$1]; next} FNR%4==1{id=substr($1,2); keep=(id in ids); if(keep) n++} keep && FNR%4==2{print id, $0} keep && FNR%4==2 && n>=6{exit}' $OUT/R2only_1114.ids <(zcat "$1"); }
show $R1 > $OUT/exb1.txt; show $R2 > $OUT/exb2.txt
paste -d'\n' <(cut -d' ' -f1 $OUT/exb1.txt) <(cut -d' ' -f2 $OUT/exb1.txt | sed 's/^/R1 /') <(cut -d' ' -f2 $OUT/exb2.txt | sed 's/^/R2 /')
