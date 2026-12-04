#!/bin/bash
#SBATCH --job-name=fix_mislabeled_gz
#SBATCH --output=fix_mislabeled_gz_%j.out
#SBATCH --error=fix_mislabeled_gz_%j.err
#SBATCH -t 3-00:00:00
#SBATCH --partition=dept_cpu
#SBATCH --mem=32g
#SBATCH --cpus-per-task=16
#
# fix_mislabeled_gz.sh
#
# Scans a directory for *.fastq.gz files that are actually plain text
# (a leftover from the pre-patch demultiplex.py bug) and properly
# gzip-compresses them in place. Real gzip files are left untouched.
#
# Submit with the target directory as an argument -- SLURM forwards
# anything after the script name straight through as $1, $2, etc:
#
#   sbatch fix_mislabeled_gz.sh /path/to/tile_fastqs
#   sbatch fix_mislabeled_gz.sh /path/to/tile_fastqs --dry-run
#
# (Running it directly with bash, same way, also works.)

set -euo pipefail

if [[ -z "${1:-}" ]]; then
    echo "ERROR: no directory argument was received by the script." >&2
    echo "Usage: sbatch fix_mislabeled_gz.sh <directory> [--dry-run]" >&2
    echo "Example: sbatch fix_mislabeled_gz.sh /path/to/tile_fastqs" >&2
    exit 1
fi

DIR="$1"
DRY_RUN="${2:-}"

if [[ ! -d "$DIR" ]]; then
    echo "ERROR: '$DIR' is not a directory." >&2
    exit 1
fi

n_fixed=0
n_ok=0

for f in "$DIR"/*.fastq.gz; do
    [[ -e "$f" ]] || continue

    filetype=$(file -b "$f")
    if [[ "$filetype" == gzip* ]]; then
        n_ok=$((n_ok + 1))
        continue
    fi

    echo "[MISLABELED] $f  ($filetype)"
    if [[ "$DRY_RUN" == "--dry-run" ]]; then
        continue
    fi

    plain="${f%.gz}"
    mv "$f" "$plain"
    gzip "$plain"
    n_fixed=$((n_fixed + 1))
    echo "  -> re-gzipped: $f"
done

echo ""
echo "Done. Already-correct gzip files: $n_ok, re-gzipped: $n_fixed"
[[ "$DRY_RUN" == "--dry-run" ]] && echo "(dry run - no files were changed)"
