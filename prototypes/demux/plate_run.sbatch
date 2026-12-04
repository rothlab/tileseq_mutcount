#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 8
#SBATCH --mem=4G
#SBATCH -t 3-00:00:00
#SBATCH -J plate_demux
#SBATCH -o plate_demux_%j.out
#SBATCH -e plate_demux_%j.err
# Runs tileseq_demux on a whole plate in one job (ticket 1.8).
#
#   module load anaconda && conda activate py37           # the environment with bowtie2; a job inherits it
#   sbatch prototypes/demux/plate_run.sbatch SHEET FASTQ_DIR OUTPUT_DIR [more tileseq_demux options]
#
# If the job stops for any reason (a time limit, a crash, scancel), run the same command again with --resume at the end:
# the index groups that are complete are kept, and only the rest is done.
#
# Measured on two whole samples with 8 cores and --threads 4: about 23 minutes for an index group, so about 37 hours for 96
# groups, and about 28 GB of output. The limit above is three days. Memory does not grow with the size of the run (about
# 25 MB for Python and 110 MB for each bowtie2); 4G is generous.
#
# Environment variables: REPO (the clone to run; default ~/tsm_mutcount_test/demux_check), THREADS (for each of the two
# bowtie2 processes; default 4, so 8 cores), MIN_FREE_GB (the free space the output folder's parent must have; default 40).
set -uo pipefail

if [ $# -lt 3 ]; then
    echo "usage: sbatch plate_run.sbatch SHEET FASTQ_DIR OUTPUT_DIR [more tileseq_demux options]" >&2
    exit 2
fi
SHEET=$1; FASTQ=$2; OUTPUT=$3; shift 3
REPO=${REPO:-$HOME/tsm_mutcount_test/demux_check}
THREADS=${THREADS:-4}
MIN_FREE_GB=${MIN_FREE_GB:-40}

[ -f "$SHEET" ] || { echo "cannot find the sheet $SHEET" >&2; exit 2; }
[ -d "$FASTQ" ] || { echo "cannot find the FASTQ folder $FASTQ" >&2; exit 2; }
[ -d "$REPO/TileSeqDemux" ] || { echo "$REPO is not a clone of the repository (no TileSeqDemux folder)" >&2; exit 2; }
command -v bowtie2 > /dev/null || { echo "bowtie2 is not on the PATH: activate the environment before sbatch" >&2; exit 2; }
PARENT=$(dirname "$OUTPUT")
mkdir -p "$PARENT" 2> /dev/null
FREE_GB=$(( $(df -Pk "$PARENT" 2> /dev/null | awk 'NR==2 {print $4}') / 1024 / 1024 ))
if [ "$FREE_GB" -lt "$MIN_FREE_GB" ]; then
    echo "only $FREE_GB GB are free under $PARENT and the output needs about 28 GB: free some space," \
         "or lower MIN_FREE_GB if you are sure" >&2
    exit 2
fi

echo "== environment"
echo "date:      $(date -Is)"
echo "host:      $(hostname)    job: ${SLURM_JOB_ID:-none}    cpus: ${SLURM_CPUS_PER_TASK:-?}"
echo "python:    $(python --version 2>&1)"
echo "bowtie2:   $(bowtie2 --version 2>&1 | head -1)"
echo "free:      $FREE_GB GB under $PARENT"
echo "== code under test"
echo "commit:    $(git -C "$REPO" log -1 --oneline 2> /dev/null || echo unknown)"
if [ -n "$(git -C "$REPO" status --short 2> /dev/null)" ]; then
    echo "WARNING:   the clone has uncommitted changes; the run record will say git_dirty"
fi
echo "== tileseq_demux, one run for the whole plate ($THREADS threads for each bowtie2)"
echo "command:   python -m TileSeqDemux -p $SHEET -f $FASTQ -o $OUTPUT --threads $THREADS --checksums $*"
# exec: Slurm sends the cancel signal to this shell only, and tileseq_demux must receive it,
# to clean up and say where it stopped
PYTHONPATH="$REPO" exec python -m TileSeqDemux -p "$SHEET" -f "$FASTQ" -o "$OUTPUT" --threads "$THREADS" --checksums "$@"