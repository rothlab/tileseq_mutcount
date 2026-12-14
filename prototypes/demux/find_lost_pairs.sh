#!/bin/bash
# Finds the pairs that a strict run put in the tile file of a sample and a default (lies-in) run did not, copies their records out of
# the raw files, aligns the copies like tileseq_mut does, and says what each rule makes of them and why. The raw files are only READ
# (and the script checks at the end that their size and time did not change); everything it writes is in WORKDIR.
#
#   module load anaconda && conda activate py37       # bowtie2 and Python 3.7 must be on the PATH
#   bash find_lost_pairs.sh STRICT_DIR DEFAULT_DIR SAMPLE RAW_DIR SHEET INDEX [WORKDIR]
#
#   STRICT_DIR   the output folder of the strict run         DEFAULT_DIR  the output folder of the default run
#   SAMPLE       the sample whose tile file lost pairs (for example 97)
#   RAW_DIR      the folder with the raw files (the pairs are read from the file of the sample that holds them: SHARED, default SAMPLE)
#   SHEET        the sheet of the run                         INDEX        the bowtie2 index of the gene (its prefix; the one of tileseq_mut's ref folder)
#   WORKDIR      default: a new folder lost_pairs_<sample> in the current folder
# Environment: REPO is the checkout to use (default ~/tsm_mutcount_test/demux_check); SHARED is the sample of the raw files.
set -u
STRICT=${1:?usage: bash find_lost_pairs.sh STRICT_DIR DEFAULT_DIR SAMPLE RAW_DIR SHEET INDEX [WORKDIR]}
DEFAULT=${2:?missing DEFAULT_DIR}; SAMPLE=${3:?missing SAMPLE}; RAW=${4:?missing RAW_DIR}; SHEET=${5:?missing SHEET}; INDEX=${6:?missing INDEX}
WORK=${7:-$PWD/lost_pairs_$SAMPLE}
REPO=${REPO:-$HOME/tsm_mutcount_test/demux_check}
SHARED=${SHARED:-$SAMPLE}
export PYTHONPATH=$REPO LC_ALL=C
for need in "$STRICT/${SAMPLE}_S${SAMPLE}_R1_001.fastq.gz" "$DEFAULT/${SAMPLE}_S${SAMPLE}_R1_001.fastq.gz" "$RAW/${SHARED}_S${SHARED}_R1_001.fastq.gz" \
            "$RAW/${SHARED}_S${SHARED}_R2_001.fastq.gz" "$SHEET" "$REPO/prototypes/demux/whatif_routing.py"; do
    [ -e "$need" ] || { echo "cannot find $need" >&2; exit 2; }
done
command -v bowtie2 > /dev/null || { echo "bowtie2 is not on the PATH: activate the py37 environment" >&2; exit 2; }
[ -e "$WORK" ] && { echo "$WORK exists: remove it or give another WORKDIR" >&2; exit 2; }
mkdir -p "$WORK" || exit 2
RAW_FILES=("$RAW/${SHARED}_S${SHARED}_R1_001.fastq.gz" "$RAW/${SHARED}_S${SHARED}_R2_001.fastq.gz")
raw_state() { stat -c "%n %s %Y" "${RAW_FILES[@]}"; }
BEFORE=$(raw_state)
names() { zcat "$1" | awk 'NR % 4 == 1 {print substr($1, 2)}' | sort -S 1G -T "$WORK"; }

echo "== the pairs that the strict run has in the tile file of sample $SAMPLE and the default run does not"
names "$STRICT/${SAMPLE}_S${SAMPLE}_R1_001.fastq.gz" > "$WORK/strict_names"
names "$DEFAULT/${SAMPLE}_S${SAMPLE}_R1_001.fastq.gz" > "$WORK/default_names"
comm -23 "$WORK/strict_names" "$WORK/default_names" > "$WORK/lost_names.txt"
count=$(wc -l < "$WORK/lost_names.txt")
rm -f "$WORK/strict_names" "$WORK/default_names"
echo "   $count pair(s)"
[ "$count" -gt 0 ] || { echo "   nothing is lost: there is nothing to look at"; exit 0; }
[ "$count" -le 2000 ] || { echo "   that is a lot: look at the first ones only (set a smaller set by hand)" >&2; exit 1; }
head -n 5 "$WORK/lost_names.txt" | sed 's/^/   /'

echo "== copying their records out of the raw files of sample $SHARED (the raw files are only read; the copies go to $WORK)"
for mate in 1 2; do
    zcat "$RAW/${SHARED}_S${SHARED}_R${mate}_001.fastq.gz" \
        | awk 'NR == FNR {want["@" $1] = 1; next} FNR % 4 == 1 {keep = ($1 in want)} keep' "$WORK/lost_names.txt" - \
        | gzip -c > "$WORK/lost_S${SAMPLE}_R${mate}_001.fastq.gz"
    echo "   R$mate: $(( $(zcat "$WORK/lost_S${SAMPLE}_R${mate}_001.fastq.gz" | wc -l) / 4 )) record(s)"
done

echo "== aligning them as tileseq_mut does (local mode, R1 forward only, R2 reverse only)"
bowtie2 --no-head --norc --no-sq --rdg 12,1 --rfg 12,1 --local -x "$INDEX" -U "$WORK/lost_S${SAMPLE}_R1_001.fastq.gz" -S "$WORK/lost_R1.sam" 2> "$WORK/lost_r1.log"
bowtie2 --no-head --nofw --no-sq --rdg 12,1 --rfg 12,1 --local -x "$INDEX" -U "$WORK/lost_S${SAMPLE}_R2_001.fastq.gz" -S "$WORK/lost_R2.sam" 2> "$WORK/lost_r2.log"
echo "   where each mate aligned (first pairs): name, mate, position in the reference, CIGAR, length of the read"
for mate in 1 2; do
    awk -v mate=$mate '!/^@/ {print "   " $1 "  R" mate "  pos=" $4 "  cigar=" $6 "  length=" length($10)}' "$WORK/lost_R${mate}.sam" | head -n 6
done

echo "== what the rules make of them (the sheet gives the tiles; the first line is the strict rule, the last section the new rule)"
python "$REPO/prototypes/demux/whatif_routing.py" --sheet "$SHEET" --sample "$SAMPLE" --sam1 "$WORK/lost_R1.sam" --sam2 "$WORK/lost_R2.sam" \
    --names "$WORK/lost_names.txt" --floors 0 | sed -n '1,4p;/^the rule decided/,$p'
echo
if [ "$(raw_state)" = "$BEFORE" ]; then echo "the raw files were not touched (same size and modification time as at the start)"
else echo "WARNING: the size or the modification time of a raw file changed while this ran; it was not this script (it does not write there): look at the files" >&2; fi
echo "results are in $WORK"
