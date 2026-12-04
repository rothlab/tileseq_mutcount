#!/bin/bash
#SBATCH -J sweep
#SBATCH --partition=dept_cpu
#SBATCH --mem=8g
#SBATCH -c 6
#SBATCH -t 02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# One physical sample, 250,000-pair subset: tile-based run, then whole-gene run compared with it.
# usage: sbatch subset_sweep.sh <physical> <tile>:<logical> <tile>:<logical>
set -euo pipefail
PHYS=${1:?usage: sbatch subset_sweep.sh <physical> <tile>:<logical> <tile>:<logical>}
shift
cd "$SLURM_SUBMIT_DIR"
tiles=""; for p in "$@"; do tiles="$tiles --tile $p"; done
echo "=== tile-based (the intern's method, streamed)"
python -u prototype_split.py --sheet AAT.csv --fastq-dir . --physical $PHYS $tiles --out split_t1_$PHYS --threads 1
mkdir -p baseline
for p in "$@"; do
  L=${p##*:}
  zcat split_t1_$PHYS/tile_fastqs/${L}_S${L}_R1_001.fastq.gz | awk 'NR%4==1{print $1}' | LC_ALL=C sort > baseline/$L.ids
done
echo "=== whole-gene, compared with the tile-based output"
python -u prototype_gene.py --sheet AAT.csv --fastq-dir . --physical $PHYS $tiles --baseline-dir baseline --out gene_$PHYS --threads 1
