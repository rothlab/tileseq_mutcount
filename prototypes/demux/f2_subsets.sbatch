#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 4
#SBATCH --mem=4G
#SBATCH -t 00:30:00
#SBATCH -J demux_f2
#SBATCH -o demux_f2_%j.out
#SBATCH -e demux_f2_%j.err
#
# Stage F2 of ticket 1.4: the subset FASTQ files of samples 97 and 102 go through tileseq_demux (both index groups in one run)
# and, separately, through the prototype. The counts must agree exactly.
#
#   module load anaconda && conda activate py37        # the job inherits your shell's environment
#   sbatch f2_subsets.sbatch SHEET FASTQ_DIR [WORKDIR]
#
#   SHEET      a sheet with the index groups 97/193 and 102/198 (make_two_group_sheet.py makes it from the check-B sheet)
#   FASTQ_DIR  the folder with the subset files, for example ~/tsm_mutcount_test/scratch_small
#   WORKDIR    where to put the results (default: a new folder in ~/tsm_mutcount_test)
#
# Environment: REPO is the checkout to test (default ~/tsm_mutcount_test/demux_check); PROTOTYPE is prototype_gene.py.
set -euo pipefail

SHEET=$(readlink -f "${1:?usage: sbatch f2_subsets.sbatch SHEET FASTQ_DIR [WORKDIR]}")
FASTQ=$(readlink -f "${2:?usage: sbatch f2_subsets.sbatch SHEET FASTQ_DIR [WORKDIR]}")
WORK=${3:-$HOME/tsm_mutcount_test/f2_$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-0}}
REPO=${REPO:-$HOME/tsm_mutcount_test/demux_check}
PROTOTYPE=${PROTOTYPE:-$REPO/prototypes/demux/prototype_gene.py}
EXTRA=${EXTRA:-}
TOOLS=$REPO/prototypes/demux
THREADS=$(( ${SLURM_CPUS_PER_TASK:-2} / 2 ))          # there are two bowtie2 processes for each job
[ "$THREADS" -ge 1 ] || THREADS=1

for needed in "$SHEET" "$FASTQ" "$PROTOTYPE" "$REPO/TileSeqDemux/__main__.py" "$TOOLS/check_acceptance.py"; do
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

echo "== tileseq_demux: both index groups, one run ($THREADS threads for each bowtie2)"
PYTHONPATH="$REPO" python -m TileSeqDemux -p "$SHEET" -f "$FASTQ" -o "$WORK/demux" \
    --threads "$THREADS" --min-cover 0.9 --checksums $EXTRA

echo "== the prototype on the same files"
python "$PROTOTYPE" --sheet "$SHEET" --fastq-dir "$FASTQ" --physical 97 --tile 1:97 --tile 12:193 \
    --out "$WORK/prototype_97" --threads "$THREADS" --min-cover 0.9 $EXTRA
python "$PROTOTYPE" --sheet "$SHEET" --fastq-dir "$FASTQ" --physical 102 --tile 6:102 --tile 7:198 \
    --out "$WORK/prototype_102" --threads "$THREADS" --min-cover 0.9 $EXTRA

echo "== the comparison"
set +e
python "$TOOLS/check_acceptance.py" "$WORK/demux/demux_manifest.tsv" \
    --job 97="$WORK/prototype_97/summary.tsv" --job 102="$WORK/prototype_102/summary.tsv" --folder
STATUS=$?
set -e

echo "== resources, from the run record"
python - "$WORK/demux/demux_logs/demux_run.json" <<'PYEOF'
import json, sys
record = json.load(open(sys.argv[1]))
for job, summary in sorted(record["jobs"].items()):
    print(f"job {job}: {summary['pairs_in']:,} pairs, wall {summary['wall_seconds']} s, cpu {summary['cpu_seconds']}, "
          f"peak memory {summary['peak_rss_mb']} MB")
print("verification:", record["verification"])
PYEOF
echo "results are in $WORK"
exit $STATUS