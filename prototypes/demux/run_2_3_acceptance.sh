#!/bin/bash
# Ticket 2.3, acceptance on real bowtie2: the off-tile files are written by default and hold every pair that goes to no tile.
#
# It demultiplexes the F2 subset (the raw reads of samples 97, 193, 102 and 198 of Plate 2) three times with the real bowtie2:
#   strict      --tile-rule strict, no option about the off-tile files (so the default)
#   lies_in     --tile-rule lies-in, no option about the off-tile files
#   no_off_tile --tile-rule strict --no-off-tile
# and checks the output. The runs of ticket 2.2 (f2_2_2) are the reference for the tile files.
#
#   module load anaconda && conda activate py37      # bowtie2 and Python 3.7 must be on the PATH
#   bash run_2_3_acceptance.sh                        # runs the three, then checks (about 13 minutes)
#   MODE=compare bash run_2_3_acceptance.sh           # only checks, on runs that exist
#
# Check A: a default run writes the off-tile files; the run with --no-off-tile writes none.
# Check B: for each job and each default run, the tile files and the off-tile files together hold every pair of the raw
#          files exactly once (no pair in two places, none missing).
# Check C: for each job, the off-tile files hold as many pairs as the manifest counts for the categories that go to no tile
#          (off_tile, r1_unmapped, r2_unmapped, both_unmapped, and ambiguous when the run dropped them).
# Check D: check_off_tile.py passes on both default runs.
# Check E: the tile files are unchanged: the same SHA-256 as the runs of 2.2, for both rules, and as the run without the files.
# Reported, not checked: the size of the off-tile files against the tile files.
# Nothing is written outside OUT; the runs refuse a folder that exists.
set -u
BASE=${BASE:-$HOME/tsm_mutcount_test}
REPO=${REPO:-$BASE/demux_check}
SHEET=${SHEET:-$BASE/scratch_small/checkB_two_groups.csv}
RAW=${RAW:-$BASE/scratch_spread}
OUT=${OUT:-$BASE/f2_2_3}
REF_STRICT=${REF_STRICT:-$BASE/f2_2_2/strict}
REF_LIES=${REF_LIES:-$BASE/f2_2_2/lies_in}
MODE=${MODE:-all}
read -r -a SAMPLES <<< "${SAMPLES:-97 193 102 198}"
read -r -a SHARED <<< "${SHARED:-97 97 102 102}"        # the sample whose raw files each sample belongs to
export PYTHONPATH=$REPO
export LC_ALL=C
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

names() { zcat "$1" | awk 'NR % 4 == 1 {print $1}' | sort; }
failed=0
fail() { echo "FAIL: $*"; failed=$((failed + 1)); }

if [ "$MODE" != "compare" ]; then
    for need in "$SHEET" "$RAW"; do
        [ -e "$need" ] || { echo "cannot find $need" >&2; exit 2; }
    done
    command -v bowtie2 > /dev/null || { echo "bowtie2 is not on the PATH: activate the py37 environment" >&2; exit 2; }
    mkdir -p "$OUT" || exit 2
    run() {      # name, then the options
        local name=$1; shift
        [ -e "$OUT/$name" ] && { echo "$OUT/$name exists: remove it or set OUT to another folder" >&2; exit 2; }
        echo "== running $name ($(date +%H:%M:%S))"
        python -m TileSeqDemux -p "$SHEET" -f "$RAW" -o "$OUT/$name" --threads 2 --min-cover 0.9 --checksums "$@" \
            > "$OUT/$name.log" 2>&1 || { echo "the run failed; see $OUT/$name.log" >&2; tail -n 5 "$OUT/$name.log" >&2; exit 1; }
        echo "   done ($(date +%H:%M:%S))"
    }
    run strict --tile-rule strict
    run lies_in --tile-rule lies-in
    run no_off_tile --tile-rule strict --no-off-tile
fi

for need in "$OUT/strict" "$OUT/lies_in" "$OUT/no_off_tile" "$REF_STRICT" "$REF_LIES"; do
    [ -d "$need" ] || { echo "cannot find $need" >&2; exit 2; }
done

# the pairs that the manifest says go to no tile, for one job
manifest_no_tile() {     # manifest, job
    local dropped=0
    grep -q "^# ambiguous pairs: dropped" "$1" && dropped=1
    awk -F'\t' -v job="$2" -v dropped="$dropped" '
        /^## / {table = $0; header = 1; next}
        table == "## categories" && header == 1 {for (i = 1; i <= NF; i++) column[$i] = i; header = 0; next}
        table == "## categories" && NF > 0 && $column["job"] == job {
            c = $column["category"]
            if (c == "off_tile" || c == "r1_unmapped" || c == "r2_unmapped" || c == "both_unmapped" || (c == "ambiguous" && dropped)) total += $column["pairs"]
        }
        END {print total + 0}' "$1"
}

echo
echo "== check A: the off-tile files are written by default, and not with --no-off-tile"
expected_files=$(( 2 * $(printf "%s\n" "${SHARED[@]}" | sort -u | wc -l) ))        # an R1 and an R2 file for each job
for run in strict lies_in; do
    count=$(find "$OUT/$run/off_tile" -name "*.fastq.gz" 2> /dev/null | wc -l)
    if [ "$count" = "$expected_files" ]; then echo "   $run: $count off-tile files written by default"
    else fail "$run has $count off-tile files by default, not $expected_files"; fi
done
if [ -d "$OUT/no_off_tile/off_tile" ] && [ -n "$(find "$OUT/no_off_tile/off_tile" -name '*.fastq.gz' 2> /dev/null)" ]; then fail "no_off_tile wrote off-tile files"; else echo "   no_off_tile: no off-tile files, as asked"; fi

echo
echo "== check B and C: every raw pair is in a tile file or an off-tile file, once; and the manifest agrees"
printf "   %-12s %-5s %9s %9s %9s %7s %9s %9s\n" run job raw tile off-tile twice missing manifest
for run in strict lies_in; do
    for job in $(printf "%s\n" "${SHARED[@]}" | sort -u); do
        raw_file=$RAW/${job}_S${job}_R1_001.fastq.gz
        off_file=$OUT/$run/off_tile/${job}_S${job}_off_tile_R1_001.fastq.gz
        if [ ! -f "$raw_file" ] || [ ! -f "$off_file" ]; then fail "$run job $job: the raw file or the off-tile file is missing"; continue; fi
        : > "$TMP/tiles"
        for i in "${!SAMPLES[@]}"; do
            [ "${SHARED[$i]}" = "$job" ] && names "$OUT/$run/${SAMPLES[$i]}_S${SAMPLES[$i]}_R1_001.fastq.gz" >> "$TMP/tiles"
        done
        names "$raw_file" > "$TMP/raw"; names "$off_file" > "$TMP/off"
        cat "$TMP/tiles" "$TMP/off" | sort > "$TMP/all"
        twice=$(uniq -d "$TMP/all" | wc -l)
        missing=$(uniq "$TMP/all" | comm -3 - "$TMP/raw" | wc -l)
        n_raw=$(wc -l < "$TMP/raw"); n_tile=$(wc -l < "$TMP/tiles"); n_off=$(wc -l < "$TMP/off")
        in_manifest=$(manifest_no_tile "$OUT/$run/demux_manifest.tsv" "$job")
        verdict=ok
        if [ "$twice" != "0" ] || [ "$missing" != "0" ] || [ "$n_off" != "$in_manifest" ]; then verdict=FAIL; failed=$((failed + 1)); fi
        printf "   %-12s %-5s %9s %9s %9s %7s %9s %9s   %s\n" "$run" "$job" "$n_raw" "$n_tile" "$n_off" "$twice" "$missing" "$in_manifest" "$verdict"
        r2=$OUT/$run/off_tile/${job}_S${job}_off_tile_R2_001.fastq.gz
        if [ -f "$r2" ] && [ "$(zcat "$r2" | awk 'END {print NR / 4}')" != "$n_off" ]; then fail "$run job $job: the off-tile R2 file has a different number of records than R1"; fi
    done
done

echo
echo "== check D: check_off_tile.py"
for run in strict lies_in; do
    if python "$REPO/prototypes/demux/check_off_tile.py" --output "$OUT/$run" --raw "$RAW" > "$TMP/verifier.txt" 2>&1; then
        echo "   $run: $(tail -n 1 "$TMP/verifier.txt")"
    else
        fail "check_off_tile.py found problems in $run:"; sed 's/^/      /' "$TMP/verifier.txt" | head -12
    fi
done

echo
echo "== check E: the tile files are unchanged (same SHA-256)"
for i in "${!SAMPLES[@]}"; do
    sample=${SAMPLES[$i]}
    for mate in 1 2; do
        file=${sample}_S${sample}_R${mate}_001.fastq.gz
        a=$(sha256sum "$OUT/strict/$file" 2> /dev/null | cut -c1-16); b=$(sha256sum "$REF_STRICT/$file" 2> /dev/null | cut -c1-16)
        c=$(sha256sum "$OUT/lies_in/$file" 2> /dev/null | cut -c1-16); d=$(sha256sum "$REF_LIES/$file" 2> /dev/null | cut -c1-16)
        e=$(sha256sum "$OUT/no_off_tile/$file" 2> /dev/null | cut -c1-16)
        if [ -n "$a" ] && [ "$a" = "$b" ] && [ "$a" = "$e" ] && [ -n "$c" ] && [ "$c" = "$d" ]; then
            echo "   $file unchanged (strict $a, lies-in $c)"
        else
            fail "$file differs: strict $a, its reference $b, without the files $e; lies-in $c, its reference $d"
        fi
    done
done

echo
echo "== reported: the size of the off-tile files against the tile files (strict run)"
for job in $(printf "%s\n" "${SHARED[@]}" | sort -u); do
    off=$(( $(stat -c %s "$OUT/strict/off_tile/${job}_S${job}_off_tile_R1_001.fastq.gz") + $(stat -c %s "$OUT/strict/off_tile/${job}_S${job}_off_tile_R2_001.fastq.gz") ))
    tile=0
    for i in "${!SAMPLES[@]}"; do
        [ "${SHARED[$i]}" = "$job" ] || continue
        tile=$(( tile + $(stat -c %s "$OUT/strict/${SAMPLES[$i]}_S${SAMPLES[$i]}_R1_001.fastq.gz") + $(stat -c %s "$OUT/strict/${SAMPLES[$i]}_S${SAMPLES[$i]}_R2_001.fastq.gz") ))
    done
    echo "   job $job: off-tile files $off bytes, tile files $tile bytes ($(awk -v o=$off -v t=$tile 'BEGIN {printf "%.1f", 100 * o / t}')% more)"
done

echo
if [ "$failed" = "0" ]; then echo "TICKET 2.3 ACCEPTANCE: PASS (checks A to E)"; exit 0; fi
echo "TICKET 2.3 ACCEPTANCE: FAIL, $failed problem(s) above"; exit 1
