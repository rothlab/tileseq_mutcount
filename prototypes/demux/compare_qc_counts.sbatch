#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -J compare_qc
#SBATCH -o compare_qc_%j.out
#SBATCH -e compare_qc_%j.err
# Compares the counts of two QC runs of tileseq_mut, when they have finished (ticket 2.6). It only reads.
#
#   conda activate py37                 # a job inherits the environment of the shell that submits it
#   sbatch --dependency=afterany:DRIVER[:DRIVER ...] compare_qc_counts.sbatch OLD_RUN NEW_RUN SAMPLE [SAMPLE ...]
#
#   OLD_RUN, NEW_RUN  the output folders of the two runs: the OUTPUT_DIR that was given to qc_tileseq_mut.sbatch
#   DRIVER            the job numbers that qc_tileseq_mut.sbatch printed ("Submitted batch job N") for those runs
#   SAMPLE            the IDs of the samples to compare, as in the sheets of the runs
#
# --dependency=afterany starts this job when the drivers have ended, however they ended. A driver that ran out of time, or
# that failed after submitting the counting, leaves counting jobs that may still be running, so the job does not trust that
# the runs are finished: for each sample it looks for counts_sample_<ID>.csv in both folders and for the line
# "#Final read-depth:", which a counting job that failed halfway has not written (it can leave a file with only the header).
# A sample that is not ready is reported with the command to run later; the other samples are compared anyway, each on its
# own. Logs of the counting jobs that mention a memory failure are listed. The tables of all the variants are written next to
# the output file of this job. Run it from the folder where you submitted the runs, outside the repository clone.
# Environment: TOOL is compare_counts.py (default ~/tsm_mutcount_test/demux_check/prototypes/demux/compare_counts.py).
set -uo pipefail
if [ $# -lt 3 ]; then
    echo "usage: sbatch --dependency=afterany:DRIVER[:DRIVER ...] compare_qc_counts.sbatch OLD_RUN NEW_RUN SAMPLE [SAMPLE ...]" >&2
    exit 2
fi
OLD=$1; NEW=$2; shift 2
TOOL=${TOOL:-$HOME/tsm_mutcount_test/demux_check/prototypes/demux/compare_counts.py}
ID=${SLURM_JOB_ID:-manual}
for folder in "$OLD" "$NEW"; do [ -d "$folder" ] || { echo "cannot find the folder $folder" >&2; exit 2; }; done
[ -f "$TOOL" ] || { echo "cannot find $TOOL: set TOOL to compare_counts.py" >&2; exit 2; }

echo "== compare the counts of two QC runs of tileseq_mut"
echo "date: $(date -Is)    host: $(hostname)    job: $ID"
echo "old: $OLD"
echo "new: $NEW"
echo "samples: $*"
echo
echo "== counting logs that mention a memory failure (a sample with one needs more memory: -mm, or a resubmit with --mem)"
failed=$(for folder in "$OLD" "$NEW"; do find "$folder" -path '*GALEN_jobs/*.log' -print0 2> /dev/null; done \
         | xargs -0 -r grep -l -e MemoryError -e Killed -e 'out of memory' -e 'Out Of Memory' 2> /dev/null)
if [ -n "$failed" ]; then echo "$failed" | sed 's/^/   /'; else echo "   none"; fi

ready=(); notready=(); compared=(); broken=()
ready_file() {      # a counts file of the sample in the folder that ends with its final read depth
    local file; file=$(find "$1" -name "counts_sample_${2}.csv" -print -quit 2> /dev/null)
    [ -n "$file" ] && grep -q '^#Final read-depth:' "$file"
}
echo
for sample in "$@"; do
    if ready_file "$OLD" "$sample" && ready_file "$NEW" "$sample"; then
        ready+=("$sample")
    else
        notready+=("$sample")
        why=""
        ready_file "$OLD" "$sample" || why="$why no finished counts file in the old folder;"
        ready_file "$NEW" "$sample" || why="$why no finished counts file in the new folder;"
        echo "== sample $sample is NOT READY:${why%;}"
    fi
done
for sample in "${ready[@]}"; do
    echo
    echo "== sample $sample"
    tsv="compare_qc_${ID}_variants_${sample}.tsv"
    if python "$TOOL" --old "$OLD" --new "$NEW" --samples "$sample" --tsv "$tsv"; then
        compared+=("$sample")
    else
        broken+=("$sample")
        echo "!! compare_counts.py could not compare sample $sample"
    fi
done

echo
echo "== summary"
echo "compared:  ${compared[*]:-none}"
echo "not ready: ${notready[*]:-none}"
echo "failed:    ${broken[*]:-none}"
if [ ${#notready[@]} -gt 0 ]; then
    echo "when the counting jobs have finished (squeue -u \$USER), run by hand:"
    echo "  python $TOOL --old $OLD --new $NEW --samples ${notready[*]}"
fi
[ ${#notready[@]} -eq 0 ] && [ ${#broken[@]} -eq 0 ] && exit 0
exit 1
