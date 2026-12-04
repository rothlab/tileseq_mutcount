#!/bin/bash
#SBATCH --job-name=fix_mislabeled_gz_single
#SBATCH --output=fix_mislabeled_gz_single_%j.out
#SBATCH --error=fix_mislabeled_gz_single_%j.err
#SBATCH -t 3-00:00:00
#SBATCH --partition=dept_cpu
#SBATCH --mem=8g
#SBATCH --cpus-per-task=4
#
# fix_mislabeled_gz_single.sh
#
# Same idea as fix_mislabeled_gz.sh, but scoped to exactly one file
# instead of scanning a whole directory.
#
# Give it the file's full path. It handles two situations:
#
#   1. The file is named "*.fastq.gz" but is actually plain text
#      (the demultiplex.py bug) -> it gets properly gzip-compressed
#      in place.
#
#   2. The file is named "*.fastq" (no .gz) and is plain text
#      -> it gets gzip-compressed and ends up as "*.fastq.gz".
#
# If the file already turns out to be real gzip data, nothing is
# touched (other than a rename if it was missing the .gz suffix).
#
# Submit like:
#
#   sbatch fix_mislabeled_gz_single.sh /path/to/tile_fastqs/175_S175_R2_001.fastq
#   sbatch fix_mislabeled_gz_single.sh /path/to/tile_fastqs/175_S175_R2_001.fastq --dry-run
#
# (Running it directly with bash, same way, also works.)

set -euo pipefail

if [[ -z "${1:-}" ]]; then
    echo "ERROR: no file argument was received by the script." >&2
    echo "Usage: sbatch fix_mislabeled_gz_single.sh <file> [--dry-run]" >&2
    echo "Example: sbatch fix_mislabeled_gz_single.sh /path/to/tile_fastqs/175_S175_R2_001.fastq" >&2
    exit 1
fi

F="$1"
DRY_RUN="${2:-}"

# Allow the caller to pass either the .fastq or the .fastq.gz name,
# and figure out which one actually exists on disk.
if [[ -e "$F" ]]; then
    TARGET="$F"
elif [[ -e "${F}.gz" ]]; then
    TARGET="${F}.gz"
elif [[ "$F" == *.gz && -e "${F%.gz}" ]]; then
    TARGET="${F%.gz}"
else
    echo "ERROR: could not find '$F' (also tried '${F}.gz' and '${F%.gz}')." >&2
    exit 1
fi

if [[ -d "$TARGET" ]]; then
    echo "ERROR: '$TARGET' is a directory, not a file." >&2
    echo "Pass the full path to the specific fastq file, e.g.:" >&2
    echo "  sbatch fix_mislabeled_gz_single.sh ${TARGET%/}/175_S175_R2_001.fastq" >&2
    exit 1
fi

filetype=$(file -b "$TARGET")

if [[ "$filetype" == gzip* ]]; then
    if [[ "$TARGET" == *.gz ]]; then
        echo "OK: '$TARGET' is already correctly gzip-compressed. Nothing to do."
        exit 0
    else
        echo "'$TARGET' is real gzip data but missing the .gz suffix."
        if [[ "$DRY_RUN" == "--dry-run" ]]; then
            echo "(dry run - would rename to '${TARGET}.gz')"
            exit 0
        fi
        mv "$TARGET" "${TARGET}.gz"
        echo "  -> renamed to: ${TARGET}.gz"
        exit 0
    fi
fi

echo "[MISLABELED] $TARGET  ($filetype)"

plain="${TARGET%.gz}"
dest="${plain}.gz"

# If TARGET itself already ends in .gz, dest == TARGET, so there's no
# separate file to conflict with. Only check for a conflict when we're
# about to gzip into a *different* path than TARGET.
if [[ "$TARGET" != "$dest" && -e "$dest" ]]; then
    dest_type=$(file -b "$dest")
    echo "NOTE: '$dest' already exists  ($dest_type)"
    if [[ "$dest_type" == gzip* ]]; then
        echo "That existing file is already valid gzip data."
        echo "It looks like '$TARGET' is a stale duplicate left over from the bug."
        if [[ "$DRY_RUN" == "--dry-run" ]]; then
            echo "(dry run - would leave '$dest' as-is and NOT touch '$TARGET'; delete it manually if you're sure it's stale)"
            exit 0
        fi
        echo "Leaving both files as-is. If you're sure '$TARGET' is stale, remove it manually:"
        echo "  rm '$TARGET'"
        exit 0
    else
        echo "That existing file is ALSO not valid gzip data (same bug)."
        if [[ "$DRY_RUN" == "--dry-run" ]]; then
            echo "(dry run - would delete the bad '$dest' and re-gzip '$TARGET' in its place)"
            exit 0
        fi
        rm -f "$dest"
    fi
elif [[ "$DRY_RUN" == "--dry-run" ]]; then
    echo "(dry run - no files were changed)"
    exit 0
fi

if [[ "$TARGET" != "$plain" ]]; then
    mv "$TARGET" "$plain"
fi
gzip "$plain"
echo "  -> re-gzipped: ${plain}.gz"
