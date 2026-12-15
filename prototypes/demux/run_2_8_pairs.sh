#!/bin/bash
# Ticket 2.8, stage 1 of the round trip: where does every pair of the original samples go?
#
#   bash run_2_8_pairs.sh POOL_SHEET RAW_DIR WORK_DIR [THREADS]
#
#   POOL_SHEET  the parameter sheet with an Index Samples section: the pairs are the ones it defines (written by the
#               user, as for a real pool; nothing here makes or assigns pairs)
#   RAW_DIR     the folder with the original FASTQ files of the samples, each sample on its own (only read)
#   WORK_DIR    a new folder: pool/ (the originals joined as the sheet says), strict/ and lies_in/ (the output of
#               tileseq_demux with each rule), logs/, layer1_strict.tsv, layer1_lies_in.tsv
#
# For each index group the shared sample's R1 and R2 files are joined with those of its unique sample(s) by cat (gzip
# files can be joined without recompressing, so no record changes) and keep the shared sample's file names. Links to the
# Undetermined_* files are added, as in a real run. tileseq_demux then runs on the pool with --tile-rule strict and with
# --tile-rule lies-in (the default), and check_roundtrip.py compares what each wrote with the original files. The last
# table shows, for each sample, how many pairs each rule put in its tile's file. The environment needs bowtie2 and
# bowtie2-build, as tileseq_demux does. PYTHON names the python to use (default: python).
# Exit status: 0 when both rules pass, 1 when one does not, 2 when something could not be done.
set -u
PYTHON=${PYTHON:-python}
SHEET=${1:?usage: bash run_2_8_pairs.sh POOL_SHEET RAW_DIR WORK_DIR [THREADS]}
RAW=${2:?usage: bash run_2_8_pairs.sh POOL_SHEET RAW_DIR WORK_DIR [THREADS]}
WORK=${3:?usage: bash run_2_8_pairs.sh POOL_SHEET RAW_DIR WORK_DIR [THREADS]}
THREADS=${4:-4}
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"

die() { echo "run_2_8_pairs: $*" >&2; exit 2; }
[ -f "$SHEET" ] || die "cannot find the sheet $SHEET"
[ -d "$RAW" ] || die "cannot find the folder $RAW"
[ ! -e "$WORK" ] || die "$WORK exists: give a new folder"
command -v bowtie2 > /dev/null || die "bowtie2 is not on the PATH: activate the environment that has it"

# the pairs, as the sheet's reader of tileseq_demux reads them: one line for each group, the shared sample first
GROUPS_FILE=$(mktemp)
reader_refused() { rm -f "$GROUPS_FILE"; die "tileseq_demux's reader does not accept the sheet"; }
"$PYTHON" - "$SHEET" > "$GROUPS_FILE" <<'PYEOF' || reader_refused
import sys
from TileSeqDemux.sheet import SheetReader
with open(sys.argv[1], newline="") as handle:
    sheet = SheetReader().parse(handle.read(), sys.argv[1])
for group in sheet.groups:
    print(group.shared, *group.unique)
PYEOF
[ -s "$GROUPS_FILE" ] || { rm -f "$GROUPS_FILE"; die "the sheet has no index group: there is nothing to pool"; }

mate_file() {   # sample, mate: the one file of that mate of the sample in RAW
    local found
    found=$(find "$RAW" -maxdepth 1 -name "${1}_*_R${2}_*.fastq.gz" | sort)
    [ "$(echo "$found" | grep -c .)" = "1" ] \
        || die "sample $1: need exactly one R$2 file in $RAW, found: ${found:-none}"
    echo "$found"
}

mkdir -p "$WORK/pool" "$WORK/logs" || die "cannot make $WORK"
while read -r shared uniques; do
    for mate in 1 2; do
        first=$(mate_file "$shared" "$mate") || exit 2
        files=("$first")
        for unique in $uniques; do
            other=$(mate_file "$unique" "$mate") || exit 2
            files+=("$other")
        done
        cat "${files[@]}" > "$WORK/pool/$(basename "$first")" || die "cannot write the pool"
    done
    echo "pooled: $shared + $uniques"
done < "$GROUPS_FILE"
rm -f "$GROUPS_FILE"
for undetermined in "$RAW"/Undetermined_*.fastq.gz; do
    [ -e "$undetermined" ] && ln -s "$(readlink -f "$undetermined")" "$WORK/pool/$(basename "$undetermined")"
done

status=0
for rule in strict lies-in; do
    folder=$WORK/${rule//-/_}
    echo "=== tileseq_demux, rule $rule"
    name=${rule//-/_}
    if [ "$rule" = "lies-in" ]; then rule_option=(--tile-rule lies-in); else rule_option=(--tile-rule "$rule"); fi
    "$PYTHON" -m TileSeqDemux -p "$SHEET" -f "$WORK/pool" -o "$folder" --threads "$THREADS" --log-level ERROR \
        "${rule_option[@]}" > "$WORK/logs/demux_$name.out" 2>&1 \
        || { tail -n 12 "$WORK/logs/demux_$name.out" >&2; die "tileseq_demux failed with rule $rule"; }
    tail -n 4 "$WORK/logs/demux_$name.out"
    "$PYTHON" "$HERE/check_roundtrip.py" --sheet "$SHEET" --raw "$RAW" --demux "$folder" \
        --table "$WORK/layer1_$name.tsv" | tee "$WORK/logs/check_$name.out"
    code=${PIPESTATUS[0]}
    [ "$code" = "2" ] && die "the check could not be made for rule $rule"
    [ "$code" = "0" ] || status=1
done

echo "=== pairs in their own tile's file, by rule"
awk -F'\t' 'NR == FNR {if (FNR > 1) strict[$1] = $5; next}
            FNR > 1 {printf "%-8s pairs %-9s strict %-9s lies-in %-9s lies-in minus strict %+d\n",
                            $1, $4, strict[$1], $5, $5 - strict[$1]}' \
    "$WORK/layer1_strict.tsv" "$WORK/layer1_lies_in.tsv"
if [ $status = 0 ]; then echo "PASS (both rules): see $WORK"; else echo "FAIL: see $WORK/logs/check_*.out"; fi
exit $status