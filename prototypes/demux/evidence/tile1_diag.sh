#!/bin/bash
#SBATCH -J tile1_diag
#SBATCH --partition=dept_cpu
#SBATCH --mem=8g
#SBATCH -c 4
#SBATCH -t 02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -uo pipefail
export LC_ALL=C
RAW=$HOME/tsm_mutcount_test/Plate2
REF=$SLURM_SUBMIT_DIR/split_full_97/ref
OUT=$SLURM_SUBMIT_DIR/tile1_diag; mkdir -p "$OUT"
BT="bowtie2 --no-head --no-sq --no-unal --local --rdg 12,1 --rfg 12,1 -p 4 -x $REF/tile_1"
R1=$RAW/97_S97_R1_001.fastq.gz; R2=$RAW/97_S97_R2_001.fastq.gz
echo "host $(hostname)"

# 1. aligned IDs per mate, strands as in the pipeline (expect 3,920,565 / 4,265,157 / 413,687)
$BT --norc -U $R1 2>/dev/null | cut -f1 | sort -S 2G > $OUT/R1.ids
$BT --nofw -U $R2 2>/dev/null | cut -f1 | sort -S 2G > $OUT/R2.ids
comm -13 $OUT/R1.ids $OUT/R2.ids > $OUT/R2only.ids
echo "aligned: R1 $(wc -l < $OUT/R1.ids), R2 $(wc -l < $OUT/R2.ids); R2 only $(wc -l < $OUT/R2only.ids)"

# 2. the other strands: do the missing R1 reads align the other way round?
echo "other strand: R1 reverse $($BT --nofw -U $R1 2>/dev/null | wc -l), R2 forward $($BT --norc -U $R2 2>/dev/null | wc -l)"

# 3. tile 1 alignment rate per flowcell tile (field 5 of the read name)
by_tile() { awk -F: '{c[$5]++} END{for(t in c) print t, c[t]}' | sort; }
zcat $R1 | awk -F: 'NR%4==1{c[$5]++} END{for(t in c) print t, c[t]}' | sort > $OUT/total.txt
by_tile < $OUT/R1.ids > $OUT/c1.txt; by_tile < $OUT/R2.ids > $OUT/c2.txt; by_tile < $OUT/R2only.ids > $OUT/c3.txt
join $OUT/total.txt $OUT/c1.txt | join - $OUT/c2.txt | join - $OUT/c3.txt | \
  awk '{printf "flowcell tile %s: %9d reads, R1 %5.1f%%, R2 %5.1f%%, R2-only %4.1f%%\n", $1, $2, 100*$3/$2, 100*$4/$2, 100*$5/$2}'

# 4. eight example R2-only pairs, with the tile 1 reference
echo "tile 1 reference:"; tail -n +2 $REF/tile_1.fasta
show() { awk 'NR==FNR{ids[$1]; next} FNR%4==1{id=substr($1,2); keep=(id in ids); if(keep) n++} keep && FNR%4==2{print id, $0} keep && FNR%4==2 && n>=8{exit}' $OUT/R2only.ids <(zcat "$1"); }
show $R1 > $OUT/ex1.txt; show $R2 > $OUT/ex2.txt
paste -d'\n' <(cut -d' ' -f1 $OUT/ex1.txt) <(cut -d' ' -f2 $OUT/ex1.txt | sed 's/^/R1 /') <(cut -d' ' -f2 $OUT/ex2.txt | sed 's/^/R2 /')
