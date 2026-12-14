#!/bin/bash
# Ticket 2.1: runs whatif_routing.py on the four sets of pairs and prints the rule decided for tileseq_demux 2.0.
#
#   conda activate py37          # any Python 3.7 or later, with the repository clone importable
#   bash run_2_1_whatifs.sh
#
# The four sets (the files are those made during ticket 1.8; BASE is the folder that holds them):
#   job97          the 3,349 pairs that the current rule leaves out in job 97 of the F2 run (tiles 1 and 12)
#   job102         the 3,822 such pairs of job 102 (tiles 6 and 7, which abut)
#   tile12_old     the 802 pairs that the old files of sample 193 have and the new files lack
#   tile9_old      the 3,355 such pairs of sample 196 (tile 9)
# Each full output is saved in OUT (default BASE/whatif_2_1). Nothing else is written, and nothing is changed.
# BASE, REPO and OUT can be set in the environment; REPO is the clone with prototypes/demux/whatif_routing.py.
set -u
BASE=${BASE:-$HOME/tsm_mutcount_test}
REPO=${REPO:-$BASE/demux_check}
OUT=${OUT:-$BASE/whatif_2_1}
TOOL=$REPO/prototypes/demux/whatif_routing.py
export PYTHONPATH=$REPO

[ -f "$TOOL" ] || { echo "cannot find $TOOL: put the new whatif_routing.py there first" >&2; exit 2; }
grep -q "decided_section" "$TOOL" || { echo "$TOOL is an older version, without the rule decided for 2.0: replace it" >&2; exit 2; }
mkdir -p "$OUT" || exit 2

# the one file that a glob finds, or nothing
single() {
    local found
    found=$(ls $1 2> /dev/null)
    [ "$(echo "$found" | grep -c .)" = "1" ] && echo "$found"
}

missing=0
summary=""
run_set() {
    local name=$1 sheet=$2 sample=$3 sam1 sam2 names=$6
    sam1=$(single "$4"); sam2=$(single "$5")
    local lacking=""
    [ -f "$sheet" ] || lacking="$lacking $sheet"
    [ -n "$sam1" ] || lacking="$lacking $4"
    [ -n "$sam2" ] || lacking="$lacking $5"
    [ -f "$names" ] || lacking="$lacking $names"
    if [ -n "$lacking" ]; then
        echo "== $name: NOT RUN, missing (or more than one file matches):$lacking"
        missing=$((missing + 1))
        summary="$summary$(printf '%-12s %s' "$name" 'not run')"$'\n'
        return
    fi
    if ! python "$TOOL" --sheet "$sheet" --sample "$sample" --sam1 "$sam1" --sam2 "$sam2" --names "$names" --floors 0 \
            > "$OUT/$name.txt" 2> "$OUT/$name.err"; then
        echo "== $name: the tool failed:"; cat "$OUT/$name.err"
        missing=$((missing + 1))
        summary="$summary$(printf '%-12s %s' "$name" 'failed')"$'\n'
        return
    fi
    echo "== $name"
    sed -n '/^the rule decided/,$p' "$OUT/$name.txt"
    local routed extra
    routed=$(sed -n 's/^routed by this rule: \([0-9,]*\);.*/\1/p' "$OUT/$name.txt")
    extra=$(sed -n 's/.*does not assign \([0-9,]*\) of them.*/\1/p' "$OUT/$name.txt")
    summary="$summary$(printf '%-12s routed %-8s extra %-8s' "$name" "$routed" "$extra")"$'\n'
}

R=$BASE/investigate_routing
run_set job97      "$BASE/scratch_small/checkB_two_groups.csv" 97  "$R/off_97_R1.sam"  "$R/off_97_R2.sam"  "$R/off_97_names.txt"
run_set job102     "$BASE/scratch_small/checkB_two_groups.csv" 102 "$R/off_102_R1.sam" "$R/off_102_R2.sam" "$R/off_102_names.txt"
run_set tile12_old "$BASE/plate_qc/old_group97.csv" 193 \
    "$BASE/plate_qc/old_dept/qc_plate_old_*/sam_files/193_S193_R1_001.sam" "$BASE/plate_qc/old_dept/qc_plate_old_*/sam_files/193_S193_R2_001.sam" \
    "$BASE/investigate_1160/old_only_names.txt"
run_set tile9_old  "$BASE/plate2_sheet.csv" 196 "$BASE/investigate_tile9/old_only_R1.sam" "$BASE/investigate_tile9/old_only_R2.sam" \
    "$BASE/investigate_tile9/old_only_names.txt"

echo
echo "== summary (pairs that the rule routes, and how many of them the current rule does not assign)"
printf "%s" "$summary"
echo "full outputs: $OUT"
[ "$missing" = "0" ] || { echo "$missing set(s) not run: see above" >&2; exit 1; }
