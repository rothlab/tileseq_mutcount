#!/bin/bash
# Ticket 2.8, stage 1: adds the rows of check_roundtrip.py and run_2_8_pairs.sh to prototypes/demux/README.md: one edit, checked
# by hash. Run it from the root of the repository, after the three files are in place:
#   prototypes/demux/check_roundtrip.py   prototypes/demux/run_2_8_pairs.sh   tests/test_demux_check_roundtrip.py
#
#   bash apply_roundtrip_readme.sh --check     # says what it would do
#   bash apply_roundtrip_readme.sh
# The same edit is written out in edits_roundtrip_readme.md, for doing it by hand.
set -u
CHECK=0; [ "${1:-}" = "--check" ] && CHECK=1
[ -f prototypes/demux/README.md ] && [ -d tests ] || { echo "run this from the root of the repository" >&2; exit 2; }
missing=0
for file in prototypes/demux/check_roundtrip.py prototypes/demux/run_2_8_pairs.sh tests/test_demux_check_roundtrip.py; do
    [ -f "$file" ] || { echo "  missing: $file"; missing=1; }
done
[ $missing = 0 ] || { echo "put the files where they belong first: nothing changed"; exit 1; }
python3 - "$CHECK" <<'PYEOF' || exit 1
import hashlib, sys
check = sys.argv[1] == "1"
BEFORE, AFTER = '17722c74548fc78c', 'ac6a418a083e3a24'
FIND, REPLACE = '| `compare_qc_counts.sbatch` | A job that waits (`--dependency=afterany`) for two QC runs and then compares their counts with `compare_counts.py`, sample by sample. It checks that each counts file ends with its final read depth, lists the counting logs with a memory failure, and names the samples that are not ready. | ticket 2.6 |', "| `compare_qc_counts.sbatch` | A job that waits (`--dependency=afterany`) for two QC runs and then compares their counts with `compare_counts.py`, sample by sample. It checks that each counts file ends with its final read depth, lists the counting logs with a memory failure, and names the samples that are not ready. | ticket 2.6 |\n| `check_roundtrip.py` | Layer 1 of the round trip of ticket 2.8. For every sample of every index group of a pool's sheet, where each pair of its original R1 file went in the output of `tileseq_demux`: its own tile's file, another sample's tile file (wrong), the group's off-tile file, or nowhere. It also finds strangers in a tile file, a pair written twice or out of order. It decides nothing about which pairs belong in a tile: that is the rule under test. Only reads. | ticket 2.8; tests in `tests/test_demux_check_roundtrip.py` |\n| `run_2_8_pairs.sh` | Stage 1 of the round trip of ticket 2.8. Pools the original files of the samples as the sheet's Index Samples section says (plain `cat`: the pairs are the user's, nothing here makes or assigns them), runs `tileseq_demux` with `--tile-rule strict` and with `--tile-rule lies-in`, checks each output with `check_roundtrip.py`, and prints how many pairs each rule put in each tile's file. | ticket 2.8, by hand, on the cluster |"
path = "prototypes/demux/README.md"
data = open(path, "rb").read()
h = lambda b: hashlib.sha256(b).hexdigest()[:16]
if h(data) == AFTER:
    print("  prototypes/demux/README.md: already has the rows of check_roundtrip.py and run_2_8_pairs.sh"); sys.exit(0)
if h(data) != BEFORE:
    print("  prototypes/demux/README.md is %s, not the %s that this edit was made for: nothing changed" % (h(data), BEFORE)); sys.exit(1)
text = data.decode()
if text.count(FIND) != 1:
    print("  the line to add the rows after is not there exactly once: nothing changed"); sys.exit(1)
if check:
    print("  prototypes/demux/README.md: 1 edit would apply cleanly"); sys.exit(0)
open(path, "wb").write(text.replace(FIND, REPLACE).encode())
if h(open(path, "rb").read()) != AFTER:
    print("  the result is not the expected file"); sys.exit(1)
print("  prototypes/demux/README.md: 1 edit applied")
PYEOF
echo "Done. Next: python -m pytest tests -q"
