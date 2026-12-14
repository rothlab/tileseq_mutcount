#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 6
#SBATCH --mem=12G
#SBATCH -t 02:00:00
#SBATCH -J plate_lost
#SBATCH -o plate_lost_%j.out
#SBATCH -e plate_lost_%j.err
# W1 at plate scale (ticket 2.6): for every sample of the plate, the pairs that the strict plate run has in the tile file and the
# new run (lies-in, off-tile files) has set aside, and the pairs it added. It only reads the two folders. See plate_lost_pairs.py.
#
#   module load anaconda && conda activate py37
#   sbatch [--dependency=afterok:JOBID] plate_lost_pairs.sbatch STRICT_DIR NEW_DIR [OUTDIR]
#
#   STRICT_DIR  the output folder of the strict plate run          NEW_DIR  the output folder of the plate rerun
#   OUTDIR      where the table and the lost read IDs go (default: plate_lost_<jobid> in the folder you submit from)
#   --dependency=afterok:JOBID starts it when the plate run has ended well. If the plate run ends in any other way (a time limit),
#   this job waits for ever: cancel it, resume the plate run, and submit this again.
#
# It takes about a minute for each index group and under 1 GB for each of the 6 workers: about half an hour for 96 groups.
# Environment: TOOL is plate_lost_pairs.py (default ~/tsm_mutcount_test/plate_lost_pairs.py; with the repository:
# TOOL=$REPO/prototypes/demux/plate_lost_pairs.py), LINE is the lost pairs per strict pair above which a sample is flagged (1e-5).
set -uo pipefail
if [ $# -lt 2 ]; then
    echo "usage: sbatch plate_lost_pairs.sbatch STRICT_DIR NEW_DIR [OUTDIR]" >&2
    exit 2
fi
STRICT=$1; NEW=$2; OUT=${3:-$PWD/plate_lost_${SLURM_JOB_ID:-manual}}
TOOL=${TOOL:-$HOME/tsm_mutcount_test/plate_lost_pairs.py}
LINE=${LINE:-1e-5}
WORKERS=${SLURM_CPUS_PER_TASK:-2}
[ -f "$TOOL" ] || { echo "cannot find $TOOL: set TOOL to plate_lost_pairs.py" >&2; exit 2; }
for folder in "$STRICT" "$NEW"; do
    [ -f "$folder/demux_manifest.tsv" ] || { echo "$folder has no demux_manifest.tsv: it is not the output of a finished run" >&2; exit 2; }
done
command -v python > /dev/null || { echo "python is not on the PATH: activate the environment before sbatch" >&2; exit 2; }
mkdir -p "$OUT" || exit 2
echo "== plate_lost_pairs: $STRICT (strict) against $NEW (new)"
echo "date: $(date -Is)    host: $(hostname)    job: ${SLURM_JOB_ID:-none}    workers: $WORKERS    line: $LINE"
python "$TOOL" "$STRICT" "$NEW" --out "$OUT/plate_lost_pairs.tsv" --lost-dir "$OUT/lost_names" --workers "$WORKERS" --line "$LINE"
STATUS=$?
echo "== finished with exit code $STATUS ($(date -Is)); results are in $OUT"
exit $STATUS
