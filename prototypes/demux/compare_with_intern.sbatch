#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -J compare_plate
#SBATCH -o compare_plate_%j.out
#SBATCH -e compare_plate_%j.err
# Compares a whole-plate tileseq_demux run with the per-tile files of the first demultiplexer (ticket 1.8). It only reads.
#
#   sbatch compare_with_intern.sbatch SHEET OLD_DIR NEW_DIR RESULT.tsv [more options of compare_with_intern.py]
#
# Run it from a folder outside the repository clone, so that its log files do not make the clone look changed. It starts
# WORKERS groups at the same time (default 8), each needing about 3 GB, which is what --mem asks for; 16 CPUs are 8
# physical cores. Reading all the files takes about half an hour with 8 workers. TOOL is the script to run (default: the
# one in the clone, ~/tsm_mutcount_test/demux_check/prototypes/demux/compare_with_intern.py).
set -uo pipefail

if [ $# -lt 4 ]; then
    echo "usage: sbatch compare_with_intern.sbatch SHEET OLD_DIR NEW_DIR RESULT.tsv [more options]" >&2
    exit 2
fi
SHEET=$1; OLD=$2; NEW=$3; RESULT=$4; shift 4
TOOL=${TOOL:-$HOME/tsm_mutcount_test/demux_check/prototypes/demux/compare_with_intern.py}
WORKERS=${WORKERS:-8}

[ -f "$TOOL" ] || { echo "cannot find the tool $TOOL: copy it there, or set TOOL" >&2; exit 2; }
[ -f "$SHEET" ] || { echo "cannot find the sheet $SHEET" >&2; exit 2; }
[ -d "$OLD" ] || { echo "cannot find the old folder $OLD" >&2; exit 2; }
[ -d "$NEW" ] || { echo "cannot find the new folder $NEW" >&2; exit 2; }
[ ! -e "$RESULT" ] || { echo "$RESULT exists: remove it or choose another name" >&2; exit 2; }
if [ -e "$NEW/INCOMPLETE_RUN.txt" ]; then
    echo "WARNING: $NEW holds INCOMPLETE_RUN.txt, so the run is not finished; groups without files are reported as missing"
fi

echo "== compare a plate run with the first demultiplexer"
echo "date:      $(date -Is)"
echo "host:      $(hostname)    job: ${SLURM_JOB_ID:-none}    cpus: ${SLURM_CPUS_PER_TASK:-?}    workers: $WORKERS"
echo "python:    $(python --version 2>&1)"
echo "command:   python $TOOL --sheet $SHEET --old $OLD --new $NEW --out $RESULT --workers $WORKERS $*"
exec python "$TOOL" --sheet "$SHEET" --old "$OLD" --new "$NEW" --out "$RESULT" --workers "$WORKERS" "$@"