#!/bin/bash
#SBATCH -J pairs_vs_gene
#SBATCH --partition=dept_cpu
#SBATCH --mem=4g
#SBATCH -c 4
#SBATCH -t 01:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -uo pipefail
export LC_ALL=C
RAW=$HOME/tsm_mutcount_test/Plate2
D=$SLURM_SUBMIT_DIR/tile1_diag
R1=$RAW/97_S97_R1_001.fastq.gz; R2=$RAW/97_S97_R2_001.fastq.gz
echo "host $(hostname)"

# whole-gene reference from the sheet, as tileseq_mut builds it
python - <<'PY'
import csv, os
base = os.environ["SLURM_SUBMIT_DIR"]
rows = list(csv.reader(open(os.path.join(base, "AAT.csv"))))
seq = [r[1] for r in rows if r and r[0].strip() == "Sequence:"][0].upper()
open(os.path.join(base, "tile1_diag", "gene.fasta"), "w").write(">gene\n" + seq + "\n")
PY
bowtie2-build --quiet $D/gene.fasta $D/gene

# R2-only pairs, and a control of pairs that passed both mates
shuf -n 100000 --random-source=<(yes) $D/R2only.ids | sort > $D/set_R2only.ids
comm -12 $D/R1.ids $D/R2.ids | shuf -n 100000 --random-source=<(yes) | sort > $D/set_both.ids

pull() { awk 'NR==FNR{ids[$1]; next} FNR%4==1{keep=(substr($1,2) in ids)} keep' "$1" <(zcat "$2") | gzip > "$3"; }
for set in R2only both; do
  pull $D/set_$set.ids $R1 $D/set_${set}_R1.fastq.gz &
  pull $D/set_$set.ids $R2 $D/set_${set}_R2.fastq.gz &
done
wait

# tileseq_mut's alignment flags (alignment.py): no --no-unal, so unmapped reads stay in the SAM
for set in R2only both; do
  for m in 1 2; do
    flag=$([ $m = 1 ] && echo --norc || echo --nofw)
    bowtie2 --no-head --no-sq $flag --rdg 12,1 --rfg 12,1 --local --reorder -p 4 -x $D/gene \
      -U $D/set_${set}_R${m}.fastq.gz -S $D/set_${set}_R${m}.sam 2>/dev/null
  done
done

# classify like the loop in count_mut.py: tile 1 = AA 2-13, CDS start 111, minimum coverage 0.9
#   -> tile_begins 4, min mapped length ceil(35*0.9) = 32; a pair is off-tile if r_end - 111 < 36
classify() {
  paste <(cut -f1,2,4,10 "$1") <(cut -f1,2,4,10 "$2") | awk -F'\t' -v cds=111 -v tb=4 -v ml=32 '
    $1 != $5 { bad++; next }
    { n++
      u1 = int($2/4)%2; u2 = int($6/4)%2
      if (u1 || u2) k = (u1 && u2) ? "both mates unmapped" : (u1 ? "R1 unmapped, R2 mapped" : "R1 mapped, R2 unmapped")
      else if (($3 + length($4) - cds) < tb + ml || ($7 + length($8) - cds) < tb + ml) k = "both mapped, off-tile (offreads)"
      else k = "both mapped, passes the tile filter"
      c[k]++ }
    END { for (k in c) printf "  %-40s %7d  (%.1f%%)\n", k, c[k], 100*c[k]/n
          if (bad) print "  WARNING: " bad " pairs with mismatched names" }' | sort
}
for set in R2only both; do echo "$set (100000 pairs sampled):"; classify $D/set_${set}_R1.sam $D/set_${set}_R2.sam; done
