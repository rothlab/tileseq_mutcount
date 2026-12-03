#!/bin/bash
# Runs the tileseq_demux unit tests with a real parameter sheet, so that the one test that needs one is not skipped (ticket 1.6).
# That test (RealSheetTest in tests/test_demux_sheet.py) is skipped by default because the repository holds no real sheet:
# sheets are lab data and .gitignore excludes *.csv. It reads the sheet that TILESEQ_TEST_SHEET names.
#
#   module load anaconda && conda activate py37
#   bash prototypes/demux/run_unit_tests.sh [SHEET]          # from the repository root
#
# SHEET is a parameter sheet with an Index Samples section. Without an argument the script uses TILESEQ_TEST_SHEET if it is set,
# and otherwise the check-B two-group sheet of the acceptance runs. Without bowtie2 on the PATH the tests that use the real
# bowtie2 are skipped, and the script says so. The exit status is the one of the tests.
set -uo pipefail

SHEET=${1:-${TILESEQ_TEST_SHEET:-$HOME/tsm_mutcount_test/scratch_small/checkB_two_groups.csv}}
if [ ! -f "$SHEET" ]; then
    echo "cannot find the sheet $SHEET: give one as the first argument, or set TILESEQ_TEST_SHEET" >&2
    exit 2
fi
if [ ! -d tests ] || [ ! -d TileSeqDemux ]; then
    echo "run this from the repository root, where tests/ and TileSeqDemux/ are" >&2
    exit 2
fi
command -v bowtie2 > /dev/null || echo "note: bowtie2 is not on the PATH, so the tests with the real bowtie2 are skipped"

export TILESEQ_TEST_SHEET=$SHEET
echo "real sheet: $SHEET"
python -m unittest discover -s tests -p "test_demux_*.py" 2>&1 | tail -n 4
exit "${PIPESTATUS[0]}"