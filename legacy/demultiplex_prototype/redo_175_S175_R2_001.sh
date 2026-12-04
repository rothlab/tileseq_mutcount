#!/bin/bash
#SBATCH --job-name=redo_175_S175_R2_001
#SBATCH --output=redo_175_S175_R2_001_%j.out
#SBATCH --error=redo_175_S175_R2_001_%j.err
#SBATCH -t 3-00:00:00
#SBATCH --partition=dept_cpu
#SBATCH --mem=8g
#SBATCH --cpus-per-task=4
#
# redo_175_S175_R2_001.sh
#
# Hardcoded, one-off fix for:
#   175_S175_R2_001.fastq.gz  (corrupted / truncated)
#   175_S175_R2_001.fastq     (complete plain-text leftover)
#
# Verifies the .fastq.gz is indeed bad, removes it, and re-gzips the
# complete plain .fastq in its place. Then verifies the new .gz has
# the expected line count.
#
# Submit with no arguments:
#   sbatch redo_175_S175_R2_001.sh

set -euo pipefail

DIR="/net/dali/home/roth/wav14/AAT_PhageDisplayLS_WT_20260719/Plate2/tile_fastqs"
PLAIN="${DIR}/175_S175_R2_001.fastq"
GZ="${DIR}/175_S175_R2_001.fastq.gz"

if [[ ! -e "$PLAIN" ]]; then
    echo "ERROR: '$PLAIN' not found. Nothing to re-gzip from." >&2
    exit 1
fi

expected_lines=$(wc -l < "$PLAIN")
echo "Plain file '$PLAIN' has $expected_lines lines."

if [[ -e "$GZ" ]]; then
    gz_type=$(file -b "$GZ")
    echo "Existing '$GZ' is: $gz_type"
    if [[ "$gz_type" == gzip* ]]; then
        # Confirm it's actually bad before nuking it, in case something changed.
        if zcat "$GZ" > /dev/null 2>/tmp/zcat_err_$$; then
            actual_lines=$(zcat "$GZ" | wc -l)
            if [[ "$actual_lines" -eq "$expected_lines" ]]; then
                echo "'$GZ' already decompresses cleanly with matching line count ($actual_lines). Nothing to do."
                rm -f /tmp/zcat_err_$$
                exit 0
            else
                echo "'$GZ' decompresses without error but line count ($actual_lines) doesn't match plain file ($expected_lines) -- treating as bad."
            fi
        else
            echo "'$GZ' failed to decompress cleanly ($(cat /tmp/zcat_err_$$)) -- confirmed corrupted."
        fi
        rm -f /tmp/zcat_err_$$
    fi
    echo "Removing bad '$GZ'..."
    rm -f "$GZ"
fi

echo "Re-gzipping '$PLAIN'..."
gzip -k "$PLAIN"   # -k keeps the original .fastq around until we verify

new_lines=$(zcat "$GZ" | wc -l)
if [[ "$new_lines" -eq "$expected_lines" ]]; then
    echo "OK: '$GZ' now has $new_lines lines, matching the original plain file."
    rm -f "$PLAIN"
    echo "Removed the now-redundant plain '$PLAIN'."
else
    echo "ERROR: new '$GZ' has $new_lines lines, expected $expected_lines. Keeping both files for inspection -- NOT deleting '$PLAIN'." >&2
    exit 1
fi
