#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 03:00:00
#SBATCH -J qc_tileseq_mut
#SBATCH -o qc_tileseq_mut_%j.out
#SBATCH -e qc_tileseq_mut_%j.err
# Runs tileseq_mut on the output of tileseq_demux, as a check that tileseq_mut can use it (ticket 1.8).
#
#   conda activate py37                 # the environment that has tileseq_mut; a job inherits it
#   sbatch qc_tileseq_mut.sbatch FASTQ_DIR OUTPUT_DIR SHEET NAME [more tileseq_mut options]
#
# FASTQ_DIR is the output folder of tileseq_demux (tileseq_mut's -f), OUTPUT_DIR a new or empty folder for tileseq_mut's
# run, SHEET the parameter sheet and NAME the name of the run. The options are those of the F6 run: -env GALEN and -c 8.
#
# This job only starts and watches tileseq_mut, so one CPU is enough. tileseq_mut itself submits its alignment and counting
# jobs with sbatch (to the cluster's default partition, as in F6) and looks at them every 5 minutes, so even a small run
# takes at least 10 minutes. The limit above is for a small run; for whole samples give a longer one on the command line,
# for example: sbatch -t 1-00:00:00 qc_tileseq_mut.sbatch ...
#
# --calibratePhredPhix is not given, because it needs Undetermined_* files in FASTQ_DIR. Add it as a further option if the
# folder has them. CORES is the -c of tileseq_mut's jobs (default 8). Run it from a folder outside the repository clone.
set -uo pipefail

usage="usage: sbatch qc_tileseq_mut.sbatch FASTQ_DIR OUTPUT_DIR SHEET NAME [more tileseq_mut options]"
if [ $# -lt 4 ]; then
    echo "$usage" >&2
    exit 2
fi
FASTQ=$(readlink -f "$1"); OUTPUT=$(readlink -f "$2"); SHEET=$(readlink -f "$3"); NAME=$4; shift 4
CORES=${CORES:-8}

[ -d "$FASTQ" ] || { echo "cannot find the FASTQ folder $FASTQ" >&2; exit 2; }
[ -f "$SHEET" ] || { echo "cannot find the sheet $SHEET" >&2; exit 2; }
command -v tileseq_mut > /dev/null || { echo "tileseq_mut is not on the PATH: activate its environment first" >&2; exit 2; }
command -v python > /dev/null || { echo "python is not on the PATH" >&2; exit 2; }
if [ -z "$(ls "$FASTQ"/*.fastq.gz 2> /dev/null)" ]; then
    echo "$FASTQ has no .fastq.gz file directly in it, and tileseq_mut would find nothing" >&2
    exit 2
fi
if [ -n "$(ls -A "$OUTPUT" 2> /dev/null)" ]; then
    echo "$OUTPUT already has files in it: use a new or an empty folder" >&2
    exit 2
fi
mkdir -p "$OUTPUT"

echo "== environment"
echo "date:      $(date -Is)"
echo "host:      $(hostname)    job: ${SLURM_JOB_ID:-none}"
echo "python:    $(python --version 2>&1)"
echo "tileseq_mut: $(command -v tileseq_mut)"
echo "== what tileseq_mut will see in $FASTQ (the *.fastq.gz files directly in it)"
python - "$FASTQ" <<'PYEOF'
import glob
import os
import sys

folder = sys.argv[1]
found = sorted(os.path.basename(path) for path in glob.glob(folder + "/*.fastq.gz"))
links = sum(1 for name in found if os.path.islink(os.path.join(folder, name)))
print(f"{len(found)} files ({len(found) - links} regular files, {links} links)")
for name in found[:12]:
    print("  " + name)
if len(found) > 12:
    print(f"  ... and {len(found) - 12} more")
for name in sorted(os.listdir(folder)):
    path = os.path.join(folder, name)
    if os.path.isdir(path) and name != "demux_logs":
        count = len(glob.glob(os.path.join(path, "*.fastq.gz")))
        print(f"folder {name}/ holds {count} FASTQ files, which tileseq_mut does not see")
PYEOF

echo "== tileseq_mut"
echo "command:   tileseq_mut -f $FASTQ -o $OUTPUT -p $SHEET -n $NAME -env GALEN -c $CORES $*"
tileseq_mut -f "$FASTQ" -o "$OUTPUT" -p "$SHEET" -n "$NAME" -env GALEN -c "$CORES" "$@" 2>&1 \
    | tee "$OUTPUT/tileseq_mut.console"
STATUS=${PIPESTATUS[0]}

echo "== result"
echo "tileseq_mut exit status:             $STATUS (it may not show jobs that failed)"
echo "counts files (counts_sample_*.csv):  $(find "$OUTPUT" -name 'counts_sample_*.csv' 2> /dev/null | wc -l)"
LOGS=(--include='*.log' --include='*.console')
echo "log lines with ERROR:                $(grep -rh 'ERROR' "$OUTPUT" "${LOGS[@]}" 2> /dev/null | wc -l)"
# the folder and its files, not the text off_tile, which is also in the name of a folder that has it
NAMED=$(grep -rl -e '/off_tile/' -e '_off_tile_R[12]_' "$OUTPUT" "${LOGS[@]}" 2> /dev/null | wc -l)
echo "log files that name the off_tile folder: $NAMED"
echo "output is in $OUTPUT"
exit "$STATUS"
