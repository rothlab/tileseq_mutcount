#!/bin/bash
# Cuts one index group out of a parameter sheet, for a run of tileseq_mut on the samples of that group only (ticket 2.6).
#
#   bash cut_group_sheet.sh SHEET SHARED_ID OUT_SHEET [--qc]
#
# SHEET is the parameter sheet of the plate; SHARED_ID the ID of the group's shared sample (the sample that holds the raw files,
# the `job` of tileseq_demux; for a unique sample, the script says which group it is in); OUT_SHEET a new file, which is
# never overwritten. The new sheet is the old one without the sample rows and the index row of every other group. Everything
# else is kept as it is: the tile table, which has numbers in its first column like the sample rows, and the parameters.
# Windows line endings (a sheet saved from Excel) are fine: lines are matched without them and written with them.
# --qc also turns the sheet into a QC sheet, which is what tileseq_mut needs for a check run: its converter (tsm csv2json)
# refuses a sheet whose conditions are those of the real experiment. It sets the conditions to QC with one replicate and one
# time point, gives the group's sample rows the condition QC,1,1, and removes the lines that relate conditions to each other
# (for example WT,is_wt_control_for,NonSelect), as in the QC sheets of ticket 1.8.
# Give each run of tileseq_mut its own copy: it writes a .json file next to its sheet.
set -uo pipefail
QC=0
if [ $# -eq 4 ] && [ "$4" = "--qc" ]; then QC=1; set -- "$1" "$2" "$3"; fi
if [ $# -ne 3 ]; then
    echo "usage: bash cut_group_sheet.sh SHEET SHARED_ID OUT_SHEET [--qc]" >&2
    exit 2
fi
SHEET=$1; SHARED=$2; OUT=$3
[ -f "$SHEET" ] || { echo "cannot find the sheet $SHEET" >&2; exit 2; }
[ ! -e "$OUT" ] || { echo "$OUT exists: remove it or choose another name" >&2; exit 2; }
case "$SHARED" in ''|*[!0-9]*) echo "SHARED_ID must be a sample ID (a number), not '$SHARED'" >&2; exit 2;; esac

# the IDs of the group: the whole index row of the shared sample (the rows of the Index Samples section)
IDS=$(awk -F, -v s="$SHARED" '
    {sub(/\r$/, "")}
    /^Index Samples,/ {sec = 1; next}
    /^Variant calling parameters,/ {sec = 0}
    sec && $1 == s {for (i = 1; i <= NF; i++) if ($i != "") printf "%s ", $i}' "$SHEET")
if [ -z "$IDS" ]; then
    OWN=$(awk -F, -v s="$SHARED" '
        {sub(/\r$/, "")}
        /^Index Samples,/ {sec = 1; next}
        /^Variant calling parameters,/ {sec = 0}
        sec && $1 ~ /^[0-9]+$/ {for (i = 2; i <= NF; i++) if ($i == s) print $1}' "$SHEET" | head -n 1)
    if [ -n "$OWN" ]; then
        echo "$SHARED is a unique sample: it is in the group of the shared sample $OWN; use $OWN" >&2
    else
        echo "no index group has $SHARED as its shared sample in the Index Samples section of $SHEET" >&2
    fi
    exit 1
fi

awk -F, -v OFS=, -v ids=" $IDS" -v qc="$QC" '
    {orig = $0; sub(/\r$/, ""); cr = (orig ~ /\r$/) ? "\r" : ""}
    qc && /^Condition IDs:,/ {print "Condition IDs:,QC,,," cr; next}
    qc && /^Number of Replicates:,/ {print "Number of Replicates:,1,,," cr; next}
    qc && /^Number of time points:,/ {print "Number of time points:,1,,," cr; next}
    qc && /^[^,]+,is_[a-z_]+_for,/ {next}
    /^Sequencing samples,/ {sec = 1; samples = 1; print orig; next}
    /^Index Samples,/ {sec = 1; samples = 0; print orig; next}
    /^Variant calling parameters,/ {sec = 0; samples = 0}
    sec && $1 ~ /^[0-9]+$/ {
        if (index(ids, " " $1 " ")) {
            if (qc && samples) {$3 = "QC"; $4 = "1"; $5 = "1"; print $0 cr} else print orig
        }
        next
    }
    {print orig}' "$SHEET" > "$OUT" || { rm -f "$OUT"; exit 1; }

# what was kept: a sample row for every ID of the group, and the index row
for id in $IDS; do
    if ! awk -F, -v id="$id" '{sub(/\r$/, "")} /^Sequencing samples,/ {sec = 1; next} /^Index Samples,/ {sec = 0} sec && $1 == id {found = 1} END {exit !found}' "$OUT"; then
        echo "the sample $id of the group has no row in the Sequencing samples section of $SHEET" >&2
        rm -f "$OUT"; exit 1
    fi
done
echo "group of the shared sample $SHARED: samples ${IDS% }"
echo "kept $(wc -l < "$OUT") of $(wc -l < "$SHEET") lines; removed $(( $(wc -l < "$SHEET") - $(wc -l < "$OUT") )) (the other groups' sample rows and index rows)"
[ "$QC" = 1 ] && echo "made a QC sheet: condition QC, 1 replicate, 1 time point, no relationships between conditions"
echo "written: $OUT"
