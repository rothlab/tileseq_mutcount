#!/bin/bash
# Ticket 2.2, acceptance on real bowtie2: does the new tile rule do what ticket 2.1 measured, and leave the old rule alone?
#
# It takes the small test set of earlier work (the F2 subset: the raw reads of samples 97, 193, 102 and 198 of Plate 2,
# about 490,000 pairs) and demultiplexes it twice with the real bowtie2, once with --tile-rule strict (the rule of 1.1.0)
# and once with --tile-rule lies-in (the new rule). Then it compares the files.
#
#   module load anaconda && conda activate py37      # bowtie2 and Python 3.7 must be on the PATH
#   bash run_2_2_acceptance.sh                        # runs both, then compares (about 10 minutes)
#   MODE=compare bash run_2_2_acceptance.sh           # only compares, on runs that exist
#
# Check A: the strict rule still makes exactly the tile files that 1.1.0 made (same SHA-256, all eight files).
# Check B: the lies-in rule, against the strict rule, for each sample:
#            - adds exactly the pairs that ticket 2.1 measured: 97 +31, 193 +28, 102 +364, 198 +111;
#            - loses no pair that the strict rule had;
#            - every pair it adds was one that the strict rule had set aside (an off-tile pair).
# Nothing is written outside OUT; the runs refuse a folder that exists.
set -u
BASE=${BASE:-$HOME/tsm_mutcount_test}
REPO=${REPO:-$BASE/demux_check}
SHEET=${SHEET:-$BASE/scratch_small/checkB_two_groups.csv}
RAW=${RAW:-$BASE/scratch_spread}
REFERENCE=${REFERENCE:-$BASE/f2_off_tile/demux}
OUT=${OUT:-$BASE/f2_2_2}
MODE=${MODE:-all}
SAMPLES=(97 193 102 198)
SHARED=(97 97 102 102)             # the sample whose raw files and off-tile files each sample belongs to
EXPECTED=(31 28 364 111)
export PYTHONPATH=$REPO
export LC_ALL=C

names() { zcat "$1" | awk 'NR % 4 == 1 {print $1}' | sort; }
failed=0
fail() { echo "FAIL: $*"; failed=$((failed + 1)); }

if [ "$MODE" != "compare" ]; then
    for need in "$SHEET" "$RAW" "$REFERENCE"; do
        [ -e "$need" ] || { echo "cannot find $need" >&2; exit 2; }
    done
    command -v bowtie2 > /dev/null || { echo "bowtie2 is not on the PATH: activate the py37 environment" >&2; exit 2; }
    mkdir -p "$OUT" || exit 2
    for rule in strict lies-in; do
        dir=$OUT/${rule//-/_}
        [ -e "$dir" ] && { echo "$dir exists: remove it or set OUT to another folder" >&2; exit 2; }
        echo "== running --tile-rule $rule ($(date +%H:%M:%S))"
        python -m TileSeqDemux -p "$SHEET" -f "$RAW" -o "$dir" --threads 2 --min-cover 0.9 --off-tile --checksums \
            --tile-rule "$rule" > "$OUT/${rule//-/_}.log" 2>&1 || { echo "the run failed; see $OUT/${rule//-/_}.log" >&2; tail -n 5 "$OUT/${rule//-/_}.log" >&2; exit 1; }
        echo "   done ($(date +%H:%M:%S))"
    done
fi

STRICT=$OUT/strict
LIES=$OUT/lies_in
for need in "$STRICT" "$LIES" "$REFERENCE"; do
    [ -d "$need" ] || { echo "cannot find $need" >&2; exit 2; }
done

echo
echo "== check A: the strict rule makes the same tile files as the earlier run of 1.1.0 (same SHA-256)"
for sample in "${SAMPLES[@]}"; do
    for mate in 1 2; do
        file=${sample}_S${sample}_R${mate}_001.fastq.gz
        if [ ! -f "$STRICT/$file" ] || [ ! -f "$REFERENCE/$file" ]; then fail "$file is missing in one of the runs"; continue; fi
        a=$(sha256sum "$STRICT/$file" | cut -c1-16); b=$(sha256sum "$REFERENCE/$file" | cut -c1-16)
        if [ "$a" = "$b" ]; then echo "   $file identical ($a)"; else fail "$file differs: strict run $a, earlier run $b"; fi
    done
done

echo
echo "== check B: the lies-in rule against the strict rule"
printf "   %-7s %9s %9s %7s %9s %12s %18s\n" sample strict lies-in extra expected "lost" "not off-tile before"
for i in "${!SAMPLES[@]}"; do
    sample=${SAMPLES[$i]}; shared=${SHARED[$i]}; expected=${EXPECTED[$i]}
    file=${sample}_S${sample}_R1_001.fastq.gz
    off=off_tile/${shared}_S${shared}_off_tile_R1_001.fastq.gz
    if [ ! -f "$STRICT/$file" ] || [ ! -f "$LIES/$file" ] || [ ! -f "$STRICT/$off" ]; then fail "files of sample $sample are missing"; continue; fi
    names "$STRICT/$file" > /tmp/whatif_strict.$$; names "$LIES/$file" > /tmp/whatif_lies.$$; names "$STRICT/$off" > /tmp/whatif_off.$$
    n_strict=$(wc -l < /tmp/whatif_strict.$$); n_lies=$(wc -l < /tmp/whatif_lies.$$)
    lost=$(comm -23 /tmp/whatif_strict.$$ /tmp/whatif_lies.$$ | wc -l)
    comm -13 /tmp/whatif_strict.$$ /tmp/whatif_lies.$$ > /tmp/whatif_extra.$$
    extra=$(wc -l < /tmp/whatif_extra.$$)
    not_off=$(comm -23 /tmp/whatif_extra.$$ /tmp/whatif_off.$$ | wc -l)
    verdict=ok
    if [ "$extra" != "$expected" ] || [ "$lost" != "0" ] || [ "$not_off" != "0" ]; then verdict=FAIL; failed=$((failed + 1)); fi
    printf "   %-7s %9s %9s %7s %9s %12s %18s   %s\n" "$sample" "$n_strict" "$n_lies" "$extra" "$expected" "$lost" "$not_off" "$verdict"
    r2=${sample}_S${sample}_R2_001.fastq.gz
    if [ -f "$LIES/$r2" ] && [ "$(zcat "$LIES/$r2" | awk 'END {print NR / 4}')" != "$n_lies" ]; then fail "sample $sample: R2 has a different number of records than R1"; fi
    rm -f /tmp/whatif_strict.$$ /tmp/whatif_lies.$$ /tmp/whatif_off.$$ /tmp/whatif_extra.$$
done

echo
if [ "$failed" = "0" ]; then echo "TICKET 2.2 ACCEPTANCE: PASS (checks A and B)"; exit 0; fi
echo "TICKET 2.2 ACCEPTANCE: FAIL, $failed problem(s) above"; exit 1
