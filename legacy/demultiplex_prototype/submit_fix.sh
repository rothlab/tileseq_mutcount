#!/bin/bash
#SBATCH -J fix_demulti
#SBATCH --output=fixref.out
#SBATCH --error=fixref.err
#SBATCH -t 5-00:00:00
#SBATCH --partition=dept_cpu
#SBATCH --mem=96g
#SBATCH --cpus-per-task=16

python repair_fastq_pairs.py --dir /net/dali/home/roth/wav14/AAT_PhageDisplayLS_WT_20260719/Plate2/tile_fastqs