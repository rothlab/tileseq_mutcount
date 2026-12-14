#!/bin/bash
#SBATCH -p dept_cpu
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH -t 05:00:00
#SBATCH -J demux_2_5
#SBATCH -o demux_2_5_%j.out
#SBATCH -e demux_2_5_%j.err
#
# Ticket 2.5: what tileseq_demux 2.0.0 costs and does on whole samples. The two index groups of samples 97 and 102 (97/193
# and 102/198, about 10 million pairs each) go through tileseq_demux twice, back to back, in this one job:
#   strict    --tile-rule strict --no-off-tile   what 1.1.0 did
#   default   no option about the rule or the off-tile files (2.0.0)
# and the two are compared. It is f4_full.sbatch (stage F4 of ticket 1.4) run for both rules.
#
#   module load anaconda && conda activate py37        # the job inherits your shell's environment
#   sbatch run_2_5_whole_sample.sbatch SHEET FASTQ_DIR PLATE_DIR [WORKDIR]
#
#   SHEET      the sheet with the index groups 97/193 and 102/198 (the one of stage F2: scratch_small/checkB_two_groups.csv)
#   FASTQ_DIR  the folder with the whole raw files, ~/tsm_mutcount_test/Plate2
#   PLATE_DIR  the output of the plate run (plate2_demux): its tile files for the four samples are the strict reference
#   WORKDIR    where to put the results (default: a new folder in ~/tsm_mutcount_test)
#
# Check A: the strict run has the same tile files, byte for byte (SHA-256), as the plate run, and check_acceptance.py passes
#          against the expected counts of the 1.2 prototype.
# Check B: for each of the four samples, the default run has every tile pair of the strict run, or the pairs that it does not have
#          are counted as lost and reported as WATCH (not a failure, not judged: they are pairs whose mates lie in different places); for each job the
#          accounting of the manifests holds (the pairs added to the tiles are exactly those that left the off_tile category,
#          the unmapped and ambiguous categories do not change); tile pairs plus off-tile pairs equal the raw pairs;
#          check_off_tile.py passes on the default run.
# Check C: for each job, the time of the pass and the total CPU time (python and bowtie2) of the default run are within
#          MAX_RATIO (1.05) of the strict run's. One run each: a ratio between MAX_RATIO and 1.10 says "repeat", not "slower".
# Reported, not checked: the pairs that the new rule adds to each sample, the python CPU time (the part that the rule changes)
# and its peak memory, the size of the off-tile files.
#
# Environment: REPO is the checkout to test (default ~/tsm_mutcount_test/demux_check). MODE=compare only compares runs that
# exist in WORKDIR (WORKDIR is then the first argument after the three others, or set WORK). SAMPLES and SHARED name the four
# samples and the job each belongs to (default "97 193 102 198" and "97 97 102 102").
set -uo pipefail

if [ "${MODE:-all}" = "compare" ]; then
    SHEET=${SHEET:-}; FASTQ=${FASTQ:-}; PLATE=${PLATE:-}; WORK=${WORK:?set WORK to the folder with strict and default}
else
    SHEET=$(readlink -f "${1:?usage: sbatch run_2_5_whole_sample.sbatch SHEET FASTQ_DIR PLATE_DIR [WORKDIR]}")
    FASTQ=$(readlink -f "${2:?usage: sbatch run_2_5_whole_sample.sbatch SHEET FASTQ_DIR PLATE_DIR [WORKDIR]}")
    PLATE=$(readlink -f "${3:?usage: sbatch run_2_5_whole_sample.sbatch SHEET FASTQ_DIR PLATE_DIR [WORKDIR]}")
    WORK=${4:-$HOME/tsm_mutcount_test/whole_2_5_$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-0}}
fi
REPO=${REPO:-$HOME/tsm_mutcount_test/demux_check}
TOOLS=$REPO/prototypes/demux
MAX_RATIO=${MAX_RATIO:-1.05}
SKIP_EXPECTED=${SKIP_EXPECTED:-0}                 # the tests set it: the expected counts belong to the real samples 97 and 102
THREADS=$(( ${SLURM_CPUS_PER_TASK:-4} / 2 )); [ "$THREADS" -ge 1 ] || THREADS=1       # two bowtie2 processes for each job
read -r -a SAMPLES <<< "${SAMPLES:-97 193 102 198}"
read -r -a SHARED <<< "${SHARED:-97 97 102 102}"
export PYTHONPATH=$REPO
export LC_ALL=C
failed=0
watch=0
fail() { echo "FAIL: $*"; failed=$((failed + 1)); }
mkdir -p "$WORK/tmp" || exit 2
TMP=$WORK/tmp
trap 'rm -rf "$TMP"' EXIT
names() { zcat "$1" | awk 'NR % 4 == 1 {print $1}' | sort -S 1G -T "$TMP"; }

if [ "${MODE:-all}" != "compare" ]; then
    for needed in "$SHEET" "$FASTQ" "$PLATE" "$REPO/TileSeqDemux/__main__.py" "$TOOLS/check_acceptance.py" "$TOOLS/check_off_tile.py" \
                  "$TOOLS/expected/plate2_97_full.tsv" "$TOOLS/expected/plate2_102_full.tsv"; do
        [ -e "$needed" ] || { echo "cannot find $needed" >&2; exit 2; }
    done
    for tool in python bowtie2 bowtie2-build; do
        command -v "$tool" > /dev/null || { echo "cannot find $tool on the PATH: run 'module load anaconda && conda activate py37' before sbatch" >&2; exit 2; }
    done
    echo "== environment"; python --version; command -v python bowtie2 bowtie2-build; bowtie2 --version | head -1
    echo "tileseq_demux: $(python -m TileSeqDemux --version)"
    echo "== code under test"; (cd "$REPO" && git rev-parse --abbrev-ref HEAD && git log -1 --oneline && git status --short | head -5)
    echo "== space for the results"; df -h "$WORK" | tail -1
    for name in strict default; do
        [ -e "$WORK/$name" ] && { echo "$WORK/$name exists: use another WORKDIR" >&2; exit 2; }
    done
    run() {      # name, then the options
        local name=$1; shift
        echo "== running $name: both index groups, one run ($THREADS threads for each bowtie2) ($(date +%H:%M:%S))"
        local started=$(date +%s)
        python -m TileSeqDemux -p "$SHEET" -f "$FASTQ" -o "$WORK/$name" --threads "$THREADS" --min-cover 0.9 "$@" \
            || { echo "the $name run failed" >&2; exit 1; }
        echo "the $name run took $(( $(date +%s) - started )) s"
    }
    run strict --tile-rule strict --no-off-tile
    run default
else
    PLATE=${PLATE:-}
fi
STRICT=$WORK/strict; DEFAULT=$WORK/default
for need in "$STRICT" "$DEFAULT"; do [ -d "$need" ] || { echo "cannot find $need" >&2; exit 2; }; done
JOBS=$(printf "%s\n" "${SHARED[@]}" | sort -u)

echo
echo "== check A: the strict run is what the plate run made"
if [ -n "$PLATE" ] && [ -d "$PLATE" ]; then
    for sample in "${SAMPLES[@]}"; do
        for mate in 1 2; do
            file=${sample}_S${sample}_R${mate}_001.fastq.gz
            a=$(sha256sum "$STRICT/$file" 2> /dev/null | cut -c1-16); b=$(sha256sum "$PLATE/$file" 2> /dev/null | cut -c1-16)
            if [ -n "$a" ] && [ "$a" = "$b" ]; then echo "   $file identical ($a)"; else fail "$file differs: strict run $a, plate run $b"; fi
        done
    done
else
    fail "the folder of the plate run was not given, so the tile files cannot be compared"
fi
if [ "$SKIP_EXPECTED" = "1" ]; then echo "   (the expected counts of the 1.2 prototype are not checked in this run)"
else
    if python "$TOOLS/check_acceptance.py" "$STRICT/demux_manifest.tsv" --job 97="$TOOLS/expected/plate2_97_full.tsv" \
            --job 102="$TOOLS/expected/plate2_102_full.tsv" --folder > "$TMP/acceptance.txt" 2>&1; then
        echo "   check_acceptance.py: $(tail -n 1 "$TMP/acceptance.txt")"
    else
        fail "check_acceptance.py does not pass on the strict run:"; sed 's/^/      /' "$TMP/acceptance.txt" | tail -12
    fi
fi

echo
echo "== check B: the default run against the strict run"
printf "   %-7s %10s %10s %9s %7s %12s\n" sample strict default added lost "(new pairs)"
for i in "${!SAMPLES[@]}"; do
    sample=${SAMPLES[$i]}
    file=${sample}_S${sample}_R1_001.fastq.gz
    names "$STRICT/$file" > "$TMP/strict_names"; names "$DEFAULT/$file" > "$TMP/default_names"
    n_strict=$(wc -l < "$TMP/strict_names"); n_default=$(wc -l < "$TMP/default_names")
    lost=$(comm -23 "$TMP/strict_names" "$TMP/default_names" | wc -l)
    added=$(comm -13 "$TMP/strict_names" "$TMP/default_names" | wc -l)
    verdict=ok; [ "$lost" = "0" ] || { verdict=WATCH; watch=$((watch + lost)); }
    printf "   %-7s %10s %10s %9s %7s %12s   %s\n" "$sample" "$n_strict" "$n_default" "$added" "$lost" "$added" "$verdict"
    [ "$lost" = "0" ] || printf "   %-7s lost: %s pair(s) in %s, one in %s\n" "" "$lost" "$n_strict" "$(( n_strict / lost ))"
done
if [ "$watch" != "0" ]; then
    echo "   WATCH: a lost pair is a pair that the strict rule assigned to the tile and the new rule sets aside (its mates lie in different"
    echo "   places). It is counted here and not judged: find_lost_pairs.sh shows what such a pair is; see ticket 2.5."
fi
echo "   the accounting of the manifests, for each job (pairs moved from off_tile to the tiles; nothing else changes):"
python - "$STRICT/demux_manifest.tsv" "$DEFAULT/demux_manifest.tsv" <<'PYEOF'
import sys

def table(path, title):
    rows, collecting = [], False
    for line in open(path).read().splitlines():
        if line.startswith("## "):
            if collecting:
                break
            collecting, rows = line == f"## {title}", []
        elif collecting and line.strip():
            rows.append(line.split("\t"))
    return rows[1:]

def categories(path):
    result = {}
    for job, category, pairs, *_ in table(path, "categories"):
        result.setdefault(job, {})[category] = int(pairs)
    return result

strict, default = categories(sys.argv[1]), categories(sys.argv[2])
bad = 0
print(f"   {'job':>5} {'assigned':>20} {'off_tile':>20} {'moved':>8} {'unmapped, ambiguous':>20}")
for job in sorted(strict, key=int):
    a, b = strict[job], default.get(job, {})
    assigned = lambda c: sum(v for k, v in c.items() if k.startswith("assigned:"))
    other = lambda c: {k: v for k, v in c.items() if k not in ("off_tile",) and not k.startswith("assigned:")}
    moved = assigned(b) - assigned(a)
    ok = moved == a.get("off_tile", 0) - b.get("off_tile", 0) and other(a) == other(b)
    bad += not ok
    print(f"   {job:>5} {assigned(a):>9,} to {assigned(b):>9,} {a.get('off_tile', 0):>9,} to {b.get('off_tile', 0):>9,} {moved:>8,} "
          f"{'unchanged' if other(a) == other(b) else 'CHANGED':>20}   {'ok' if ok else 'FAIL'}")
sys.exit(1 if bad else 0)
PYEOF
[ $? -eq 0 ] || fail "the manifests of the two runs do not account for each other"
echo "   every pair of the raw files is in a tile file or an off-tile file, once (default run):"
for job in $JOBS; do
    raw=$FASTQ/${job}_S${job}_R1_001.fastq.gz; off=$DEFAULT/off_tile/${job}_S${job}_off_tile_R1_001.fastq.gz
    if [ -z "$FASTQ" ] || [ ! -f "$raw" ]; then raw=$WORK/raw_names_$job; fi
    [ -f "$raw" ] || { fail "job $job: no raw file to compare with"; continue; }
    [ -f "$off" ] || { fail "job $job: no off-tile file"; continue; }
    : > "$TMP/tiles"
    for i in "${!SAMPLES[@]}"; do [ "${SHARED[$i]}" = "$job" ] && names "$DEFAULT/${SAMPLES[$i]}_S${SAMPLES[$i]}_R1_001.fastq.gz" >> "$TMP/tiles"; done
    names "$raw" > "$TMP/raw"; names "$off" > "$TMP/off"
    cat "$TMP/tiles" "$TMP/off" | sort -S 1G -T "$TMP" > "$TMP/all"
    twice=$(uniq -d "$TMP/all" | wc -l); missing=$(uniq "$TMP/all" | comm -3 - "$TMP/raw" | wc -l)
    verdict=ok; { [ "$twice" = "0" ] && [ "$missing" = "0" ]; } || { verdict=FAIL; failed=$((failed + 1)); }
    echo "   job $job: raw $(wc -l < "$TMP/raw"), tile $(wc -l < "$TMP/tiles"), off-tile $(wc -l < "$TMP/off"), twice $twice, missing $missing   $verdict"
done
if python "$TOOLS/check_off_tile.py" --output "$DEFAULT" --raw "$FASTQ" > "$TMP/verifier.txt" 2>&1; then echo "   check_off_tile.py: $(tail -n 1 "$TMP/verifier.txt")"
else fail "check_off_tile.py found problems in the default run:"; sed 's/^/      /' "$TMP/verifier.txt" | head -12; fi

echo
echo "== check C and what the runs cost (the run records)"
python - "$STRICT" "$DEFAULT" "$MAX_RATIO" <<'PYEOF'
import json, os, sys
strict_dir, default_dir, limit = sys.argv[1], sys.argv[2], float(sys.argv[3])
def jobs(folder):
    return json.load(open(os.path.join(folder, "demux_logs", "demux_run.json")))["jobs"]
a, b = jobs(strict_dir), jobs(default_dir)
ratio = lambda before, after: after / before if before and before > 0 else 1.0
total = lambda record: sum(record["cpu_seconds"].values())
bad = 0
print("   (strict, default and their ratio; the limit applies to the pass and to the total CPU; the python CPU is the part that the")
print("    rule changes, and is reported only: bowtie2 is most of the total)")
print(f"   {'job':>5} {'pairs':>11} | {'pass s':>7} {'':>7} {'ratio':>6} | {'cpu s':>7} {'':>7} {'ratio':>6} | {'python s':>8} {'':>8} {'ratio':>6} | {'python MB':>9} {'':>9}")
for job in sorted(a, key=int):
    x, y = a[job], b[job]
    wall, cpu = ratio(x["wall_seconds"], y["wall_seconds"]), ratio(total(x), total(y))
    py = ratio(x["cpu_seconds"]["python"], y["cpu_seconds"]["python"])
    worst = max(wall, cpu)
    verdict = "ok" if worst <= limit else ("REPEAT" if worst <= 1.10 else "FAIL")
    bad += verdict != "ok"
    print(f"   {job:>5} {x['pairs_in']:>11,} | {x['wall_seconds']:>7.0f} {y['wall_seconds']:>7.0f} {wall:>6.3f} | {total(x):>7.0f} {total(y):>7.0f} {cpu:>6.3f} | "
          f"{x['cpu_seconds']['python']:>8.0f} {y['cpu_seconds']['python']:>8.0f} {py:>6.3f} | {x['peak_rss_mb']['python']:>9} {y['peak_rss_mb']['python']:>9}   {verdict}")
print(f"   the limit is {limit}; 'REPEAT' means above it but within 1.10: one run each cannot tell that from noise")
sys.exit(1 if bad else 0)
PYEOF
[ $? -eq 0 ] || fail "the cost of the default run is above the limit (see above)"

echo "== reported: the size of the off-tile files against the tile files (default run)"
for job in $JOBS; do
    off=$(( $(stat -c %s "$DEFAULT/off_tile/${job}_S${job}_off_tile_R1_001.fastq.gz") + $(stat -c %s "$DEFAULT/off_tile/${job}_S${job}_off_tile_R2_001.fastq.gz") ))
    tile=0
    for i in "${!SAMPLES[@]}"; do
        [ "${SHARED[$i]}" = "$job" ] && tile=$(( tile + $(stat -c %s "$DEFAULT/${SAMPLES[$i]}_S${SAMPLES[$i]}_R1_001.fastq.gz") + $(stat -c %s "$DEFAULT/${SAMPLES[$i]}_S${SAMPLES[$i]}_R2_001.fastq.gz") ))
    done
    echo "   job $job: off-tile files $off bytes, tile files $tile bytes ($(awk -v o=$off -v t=$tile 'BEGIN {printf "%.1f", 100 * o / t}')% more)"
done
echo "results are in $WORK"
echo
if [ "$failed" = "0" ] && [ "$watch" = "0" ]; then echo "TICKET 2.5 ACCEPTANCE: PASS (checks A, B and C; the added pairs are in the table of check B)"; exit 0; fi
if [ "$failed" = "0" ]; then echo "TICKET 2.5 ACCEPTANCE: PASS (checks A, B and C), with $watch lost pair(s) to watch, counted above and not judged"; exit 0; fi
echo "TICKET 2.5 ACCEPTANCE: FAIL, $failed problem(s) above"; exit 1
