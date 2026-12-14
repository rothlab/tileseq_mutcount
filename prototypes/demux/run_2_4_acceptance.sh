#!/bin/bash
# Ticket 2.4, acceptance on real bowtie2: the default rule is lies-in, the version is 2.0.0, and --tile-rule strict is still 1.x.
#
# It demultiplexes the F2 subset (the raw reads of samples 97, 193, 102 and 198 of Plate 2) twice with the real bowtie2:
#   default   no option about the rule or the off-tile files
#   strict    --tile-rule strict
# and compares them with the runs of ticket 2.3 (f2_2_3), and leaves a finished run of 1.1.0 alone.
#
#   module load anaconda && conda activate py37      # bowtie2 and Python 3.7 must be on the PATH
#   bash run_2_4_acceptance.sh                        # runs the two (about 9 minutes), then checks
#   MODE=compare bash run_2_4_acceptance.sh           # only checks, on runs that exist
#
# Check A: tileseq_demux --version says "TileSeqDemux release 2.0.0".
# Check B: the default run has the same tile files and off-tile files, byte for byte (SHA-256), as the lies-in run of 2.3.
# Check C: the run with --tile-rule strict has the same files as the strict run of 2.3.
# Check D: --resume on a COPY of a finished run of 1.1.0 (f2_off_tile/demux) leaves every file of the copy as it was.
#          Whatever --resume says is printed. The original run is never touched.
# Nothing is written outside OUT and a temporary folder; the runs refuse a folder that exists.
set -u
BASE=${BASE:-$HOME/tsm_mutcount_test}
REPO=${REPO:-$BASE/demux_check}
SHEET=${SHEET:-$BASE/scratch_small/checkB_two_groups.csv}
RAW=${RAW:-$BASE/scratch_spread}
OUT=${OUT:-$BASE/f2_2_4}
REF_LIES=${REF_LIES:-$BASE/f2_2_3/lies_in}
REF_STRICT=${REF_STRICT:-$BASE/f2_2_3/strict}
OLD_RUN=${OLD_RUN:-$BASE/f2_off_tile/demux}
MODE=${MODE:-all}
EXTRA=${EXTRA:-}                      # more options for the commands (the tests use it to point at a stand-in for bowtie2)
export PYTHONPATH=$REPO
export LC_ALL=C
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
failed=0
fail() { echo "FAIL: $*"; failed=$((failed + 1)); }

fastq_hashes() { (cd "$1" && find . -type f -name '*.fastq.gz' -print0 | sort -z | xargs -0 sha256sum); }
all_hashes() { (cd "$1" && { find . -type f -print0 | sort -z | xargs -0 sha256sum; find . -type l | sort; }); }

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
        python -m TileSeqDemux -p "$SHEET" -f "$RAW" -o "$OUT/$name" --threads 2 --min-cover 0.9 --checksums $EXTRA "$@" \
            > "$OUT/$name.log" 2>&1 || { echo "the run failed; see $OUT/$name.log" >&2; tail -n 5 "$OUT/$name.log" >&2; exit 1; }
        echo "   done ($(date +%H:%M:%S))"
    }
    run default
    run strict --tile-rule strict
fi

for need in "$OUT/default" "$OUT/strict" "$REF_LIES" "$REF_STRICT" "$OLD_RUN"; do
    [ -d "$need" ] || { echo "cannot find $need" >&2; exit 2; }
done

echo
echo "== check A: the version"
shown=$(python -m TileSeqDemux --version 2>&1)
if [ "$shown" = "TileSeqDemux release 2.0.0" ]; then echo "   $shown"; else fail "the version says \"$shown\", not \"TileSeqDemux release 2.0.0\""; fi

compare_runs() {     # label, run, reference
    fastq_hashes "$2" > "$TMP/a"; fastq_hashes "$3" > "$TMP/b"
    local n; n=$(wc -l < "$TMP/a")
    if [ "$n" -gt 0 ] && cmp -s "$TMP/a" "$TMP/b"; then echo "   $1: $n files, all identical"
    else fail "$1: the files differ from the reference"; diff "$TMP/a" "$TMP/b" | head -8 | sed 's/^/      /'; fi
}
echo
echo "== check B: no option about the rule gives the lies-in run of 2.3 (tile files and off-tile files)"
compare_runs "default against lies_in of 2.3" "$OUT/default" "$REF_LIES"
echo
echo "== check C: --tile-rule strict gives the strict run of 2.3"
compare_runs "strict against strict of 2.3" "$OUT/strict" "$REF_STRICT"

echo
echo "== check D: --resume on a copy of a finished run of 1.1.0 changes nothing"
cp -a "$OLD_RUN" "$TMP/old_copy" || { fail "cannot copy $OLD_RUN"; }
all_hashes "$TMP/old_copy" > "$TMP/before"
python -m TileSeqDemux -p "$SHEET" -f "$RAW" -o "$TMP/old_copy" --threads 2 --min-cover 0.9 $EXTRA --resume > "$TMP/resume.out" 2> "$TMP/resume.err"
code=$?
all_hashes "$TMP/old_copy" > "$TMP/after"
echo "   --resume said (exit code $code): $(tail -n 1 "$TMP/resume.out" | cut -c1-140)$(head -n 1 "$TMP/resume.err" | cut -c1-140)"
if cmp -s "$TMP/before" "$TMP/after" && [ "$(wc -l < "$TMP/before")" -gt 0 ]; then echo "   the copy is unchanged ($(wc -l < "$TMP/before") entries)"
else fail "the copy of the 1.1.0 run was changed by --resume"; diff "$TMP/before" "$TMP/after" | head -8 | sed 's/^/      /'; fi

echo
if [ "$failed" = "0" ]; then echo "TICKET 2.4 ACCEPTANCE: PASS (checks A to D)"; exit 0; fi
echo "TICKET 2.4 ACCEPTANCE: FAIL, $failed problem(s) above"; exit 1
