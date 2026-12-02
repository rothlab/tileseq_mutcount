#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH -t 04:00:00
#SBATCH -J demux_f4
#SBATCH -o demux_f4_%j.out
#SBATCH -e demux_f4_%j.err
#
# Stages F4 and F5 of ticket 1.4: the whole files of samples 97 and 102 go through tileseq_demux, as two jobs of one run, and the
# result is compared with the counts of the 1.2 runs of the prototype (prototypes/demux/expected/). It also records what the run
# costs: wall time, CPU and memory of each job, and how long the integrity check takes.
#
#   module load anaconda && conda activate py37        # the job inherits your shell's environment
#   sbatch f4_full.sbatch SHEET FASTQ_DIR [WORKDIR]
#
#   SHEET      the sheet with the index groups 97/193 and 102/198 (the one stage F2 used)
#   FASTQ_DIR  the folder with the whole raw files, ~/tsm_mutcount_test/Plate2
#   WORKDIR    where to put the results (default: a new folder in ~/tsm_mutcount_test)
#
# Environment: REPO is the checkout to test (default ~/tsm_mutcount_test/demux_check). EXTRA adds options to the command, for
# example EXTRA="--checksums" to see what checksums cost.
set -euo pipefail

SHEET=$(readlink -f "${1:?usage: sbatch f4_full.sbatch SHEET FASTQ_DIR [WORKDIR]}")
FASTQ=$(readlink -f "${2:?usage: sbatch f4_full.sbatch SHEET FASTQ_DIR [WORKDIR]}")
WORK=${3:-$HOME/tsm_mutcount_test/f4_$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-0}}
REPO=${REPO:-$HOME/tsm_mutcount_test/demux_check}
TOOLS=$REPO/prototypes/demux
EXTRA=${EXTRA:-}
THREADS=$(( ${SLURM_CPUS_PER_TASK:-4} / 2 ))          # there are two bowtie2 processes for each job
[ "$THREADS" -ge 1 ] || THREADS=1

for needed in "$SHEET" "$FASTQ" "$REPO/TileSeqDemux/__main__.py" "$TOOLS/check_acceptance.py" \
              "$TOOLS/expected/plate2_97_full.tsv" "$TOOLS/expected/plate2_102_full.tsv"; do
    [ -e "$needed" ] || { echo "cannot find $needed" >&2; exit 2; }
done
mkdir -p "$WORK"

for tool in python bowtie2 bowtie2-build; do
    if ! command -v "$tool" > /dev/null; then
        echo "cannot find $tool on the PATH: run 'module load anaconda && conda activate py37' before sbatch" >&2
        exit 2
    fi
done

echo "== environment"
python --version
command -v python bowtie2 bowtie2-build
bowtie2 --version | head -1
PYTHONPATH="$REPO" python -m TileSeqDemux --version

echo "== code under test"
cd "$REPO"
git rev-parse --abbrev-ref HEAD
git log -1 --oneline
git status --short | head -5

echo "== space for the results"
df -h "$WORK" | tail -1
echo "the raw files of samples 97 and 102 that will be read:"
ls -l "$FASTQ"/97_S97_R?_001.fastq.gz "$FASTQ"/102_S102_R?_001.fastq.gz | awk '{print "  " $5 " bytes  " $9}'

echo "== tileseq_demux: both index groups, one run ($THREADS threads for each bowtie2)"
STARTED=$(date +%s)
PYTHONPATH="$REPO" python -m TileSeqDemux -p "$SHEET" -f "$FASTQ" -o "$WORK/demux" --threads "$THREADS" --min-cover 0.9 $EXTRA
echo "the run took $(( $(date +%s) - STARTED )) s"

echo "== the comparison with the 1.2 counts"
set +e
python "$TOOLS/check_acceptance.py" "$WORK/demux/demux_manifest.tsv" \
    --job 97="$TOOLS/expected/plate2_97_full.tsv" --job 102="$TOOLS/expected/plate2_102_full.tsv" --folder
STATUS=$?
set -e

echo "== what the run cost, from the run record and the job records"
python - "$WORK/demux/demux_logs" <<'PYEOF'
import json, os, sys
from datetime import datetime
logs = sys.argv[1]
record = json.load(open(os.path.join(logs, "demux_run.json")))
for job, summary in sorted(record["jobs"].items(), key=lambda item: int(item[0])):
    job_record = json.load(open(os.path.join(logs, "jobs", job, "job.json")))
    started, finished = (datetime.fromisoformat(job_record[key]) for key in ("started", "finished"))
    outside = (finished - started).total_seconds() - summary["wall_seconds"]
    print(f"job {job}: {summary['pairs_in']:,} pairs, the pass took {summary['wall_seconds']:.0f} s")
    print(f"   cpu {summary['cpu_seconds']}, peak memory {summary['peak_rss_mb']} MB")
    print(f"   the rest of the job (index, re-reading the files, commit): about {outside:.0f} s, "
          f"{1e6 * outside / summary['pairs_in']:.1f} microseconds per pair in")
print("verification:", record["verification"])
print("checksums:", record["checksums"])
PYEOF
echo "== size of the results"
du -sh "$WORK/demux" | awk '{print "  " $1 "  (links count as almost nothing)"}'
echo "results are in $WORK"
exit $STATUS
