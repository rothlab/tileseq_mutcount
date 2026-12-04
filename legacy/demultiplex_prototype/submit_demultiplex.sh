#!/bin/bash
#SBATCH -J demulti
#SBATCH --output=fullref.out
#SBATCH --error=fullref.err
#SBATCH -t 5-00:00:00
#SBATCH --partition=dept_cpu
#SBATCH --mem=64g
#SBATCH --cpus-per-task=16

set -euo pipefail

PLATE_DIR=/net/dali/home/roth/wav14/AAT_PhageDisplayLS_WT_20260719/Plate2

# clear out any previous run's intermediate/output files so old tileN_*
# files don't get mixed in with the newly-named output
rm -rf ./ref ./sam ./tile_fastqs

python demultiplex.py AAT.csv "$PLATE_DIR" "$PLATE_DIR"
