# prototypes/demux

Tools and records from the development of `tileseq_demux` (tickets 1.2 to 2.6). **None of it is part of the package.** Nothing here is installed by `pip install TileSeqMut`, and a test in `tests/test_demux_packaging.py` keeps this folder, and `legacy/`, from becoming packages or scripts.

## What is here

| Path | What it is | Used by |
|---|---|---|
| `prototype_gene.py` | The whole-gene prototype of ticket 1.2. Each mate is aligned to the whole gene with tileseq_mut's bowtie2 flags, and each pair is assigned to a tile with tileseq_mut's tile test plus an overlap check, in one streaming pass over the FASTQ files. `TileSeqDemux` reproduces its output exactly. | `f2_subsets.sbatch` runs it beside the command and compares the two |
| `check_acceptance.py` | Compares the `demux_manifest.tsv` of a run with the counts of the prototype, or with the tables in `expected/`, and exits non-zero on any difference. | F2 and F4; its tests are in `tests/test_demux_acceptance.py` |
| `make_two_group_sheet.py` | Adds the second index group (samples 102 and 198) to the check-B sheet, so that one run has two jobs. | F2 |
| `make_spread_subset.py` | Takes every Nth read pair of whole samples, so the subset spans every lane and flowcell tile instead of the first few. It checks R1 against R2 pair by pair and never leaves a half-written file. | F2 on data from the whole file; tests in `tests/test_demux_spread_subset.py` |
| `make_plate_sheet.py` | Builds the parameter sheet of a whole plate from its template (`AAT.csv`, with an empty sample table) and its assignment file (`AAT_WT.csv`): the samples and the Index Samples section, checked against the FASTQ files and read back with the sheet reader of `tileseq_demux`. | ticket 1.8; tests in `tests/test_demux_plate_sheet.py` |
| `plate_run.sbatch` | One Slurm job for a whole plate: it checks its inputs and the free space, prints the environment and the commit, and runs `tileseq_demux` with checksums. Rerun it with `--resume` at the end if it stops. | ticket 1.8 |
| `f2_subsets.sbatch` | Acceptance run F2: subset FASTQ files go through `tileseq_demux` (both index groups in one run) and, separately, through the prototype. The counts must agree exactly. | by hand, on the cluster |
| `f4_full.sbatch` | Acceptance run F4: the two whole samples (97 and 102) go through `tileseq_demux` and are compared with the counts recorded in 1.2. | by hand, on the cluster |
| `run_unit_tests.sh` | Runs the unit tests with a real sheet, so the one test that needs one is not skipped. | by hand, on the cluster |
| `expected/` | The counts of whole samples 97 and 102 from the 1.2 table, one row per category. | `f4_full.sbatch`, `check_acceptance.py` |
| `evidence/` | The scripts of ticket 1.2 that produced the evidence for the method: what each one is for and what it showed. See `evidence/README.md`. | nothing; kept as a record |
| `compare_with_intern.py` | Compares a whole-plate run with the first demultiplexer's per-tile files: for each sample the share of the old pairs the new output has, the pairs it adds, the pairs in two tiles of a group, and whether R2 agrees with R1. Read-only. | ticket 1.8; tests in `tests/test_demux_compare_with_intern.py` |
| `compare_with_intern.sbatch` | Runs it as a Slurm job with 8 workers, about half an hour for a plate. | ticket 1.8 |
| `check_off_tile.py` | Checks the off-tile files of a finished run (one made without `--no-off-tile`) against the manifest, the tile files and the raw FASTQ files: the counts, that no pair is also in a tile file, and that every record is the raw one, in the raw order. `--jobs ID [ID ...]` checks only some jobs (index groups), and each job is reported as it finishes, so a plate can be checked in pieces as a Slurm array. Read-only. | tickets 1.8 and 2.6; tests in `tests/test_demux_check_off_tile.py` and `tests/test_demux_check_off_tile_jobs.py` |
| `summarize_plate.py` | Summarises the manifest of a whole-plate run: the totals, a table by kind of group (the two tiles that share an index), and the groups that differ from the others of their kind. Read-only. | tickets 1.8 and 2.6; tests in `tests/test_demux_summarize_plate.py` |
| `whatif_routing.py` | Shows what a rule that only routes read pairs would do with given pairs (the strict rule, and the lies-in rule that became the default of 2.0), and what `tileseq_mut` would count. Read-only. | tickets 2.1 and 2.6; tests in `tests/test_demux_whatif_routing.py` |
| `run_2_1_whatifs.sh` | Runs `whatif_routing.py` on the four sets of pairs of ticket 2.1 and prints the rule decided for 2.0. | ticket 2.1, by hand |
| `explain_pairs.py` | Says how the classifier would sort given read pairs, and why, from the SAM files of a `tileseq_mut` run; for the pairs that are not assigned, what each mate lacks. Read-only. | ticket 1.8; tests in `tests/test_demux_explain_pairs.py` |
| `compare_counts.py` | Compares the mutation counts that `tileseq_mut` made from two sets of FASTQ files of the same samples: the read depth, the share of pairs with mutations, and the variants whose frequencies differ by more than counting noise. Reads the counts files only. | tickets 1.8 and 2.6; tests in `tests/test_demux_compare_counts.py` |
| `plate_lost_pairs.py` | For every sample of a plate: the pairs of the strict plate run that the new run sets aside (lost) and the pairs it adds, with the accounting against both manifests; the lost read IDs go to a file for each sample. Read-only. | ticket 2.6; tests in `tests/test_demux_plate_lost_pairs.py` |
| `plate_lost_pairs.sbatch` | Runs it as a Slurm job (6 workers, about half an hour for a plate). Chain it to the plate run with `--dependency=afterok:JOB`. | ticket 2.6 |
| `find_lost_pairs.sh` | Finds the pairs that one output folder has in the tile file of a sample and another lacks, copies their records out of the raw files (which it only reads), aligns them as `tileseq_mut` does, and says what each rule makes of them. Used for the 3 lost pairs of 2.6 and for the first demultiplexer's missing pairs. | ticket 2.6, by hand |
| `qc_tileseq_mut.sbatch` | Starts and watches `tileseq_mut` on the output of `tileseq_demux` (`tileseq_mut` submits its own alignment and counting jobs), lists the files it will see, and summarises the result. | tickets 1.8 and 2.6 |
| `cut_group_sheet.sh` | Cuts one index group out of a plate sheet, for a run on that group only. With `--qc` it also makes a QC sheet (condition `QC`, one replicate, one time point, no relationships between conditions), which the sheet converter of `tileseq_mut` requires for a check run. Windows line endings are fine. | ticket 2.6 |
| `compare_qc_counts.sbatch` | A job that waits (`--dependency=afterany`) for two QC runs and then compares their counts with `compare_counts.py`, sample by sample. It checks that each counts file ends with its final read depth, lists the counting logs with a memory failure, and names the samples that are not ready. | ticket 2.6 |
| `check_roundtrip.py` | Layer 1 of the round trip of ticket 2.8. For every sample of every index group of a pool's sheet, where each pair of its original R1 file went in the output of `tileseq_demux`: its own tile's file, another sample's tile file (wrong), the group's off-tile file, or nowhere. It also finds strangers in a tile file, a pair written twice or out of order. It decides nothing about which pairs belong in a tile: that is the rule under test. Only reads. | ticket 2.8; tests in `tests/test_demux_check_roundtrip.py` |
| `run_2_8_pairs.sh` | Stage 1 of the round trip of ticket 2.8. Pools the original files of the samples as the sheet's Index Samples section says (plain `cat`: the pairs are the user's, nothing here makes or assigns them), runs `tileseq_demux` with `--tile-rule strict` and with `--tile-rule lies-in`, checks each output with `check_roundtrip.py`, and prints how many pairs each rule put in each tile's file. | ticket 2.8, by hand, on the cluster |
| `check_depth_model.py` | The diagnostic of ticket 2.8, made before the rule is changed. Aligns the original pairs of each sample as `tileseq_mut` does and asks of every pair: would `tileseq_mut` count it in the read depth of the sample's tile (an independent copy of its test in `count_mut.py`, run beside the copy in `tileseq_demux`), what does the lies-in rule do with it, and what would a rule do that writes a pair to every tile of its job that a mate overlaps. With the January counts it checks that the predicted depth is the final read depth of every sample; with the tables of `check_roundtrip.py` it checks that it sees the pairs as the real run did. It splits the pairs that `tileseq_mut` counts and the lies-in rule does not write to the sample's tile into those that a rule can recover and those that only add to the depth. Reads the raw files and the sheet, writes only to its own new work folder and the tables it is asked for. | ticket 2.8, by hand |
| `run_2_2_acceptance.sh` | Acceptance of ticket 2.2 on real bowtie2, on the F2 subset: the lies-in rule against the strict one, and the strict rule against 1.1.0. Ends with PASS or FAIL. | by hand, on the cluster |
| `run_2_3_acceptance.sh` | Acceptance of ticket 2.3: the off-tile files are written by default and hold every pair that goes to no tile. | by hand, on the cluster |
| `run_2_4_acceptance.sh` | Acceptance of ticket 2.4: the default rule is lies-in, the version is 2.0.0, and `--tile-rule strict` is still 1.x. | by hand, on the cluster |
| `run_2_5_whole_sample.sbatch` | Acceptance of ticket 2.5: the two whole-sample groups (97 and 102) with the strict and with the default rule, back to back; compares the files, the manifests and the cost. | by hand, on the cluster |

## Running the acceptance

On the cluster, with the environment that has `tileseq_demux` and bowtie2 active (a Slurm job inherits it):

```bash
module load anaconda && conda activate py37
sbatch prototypes/demux/f2_subsets.sbatch SHEET FASTQ_DIR [WORKDIR]     # the subsets, against the prototype
sbatch prototypes/demux/f4_full.sbatch SHEET FASTQ_DIR [WORKDIR]        # the whole samples, against the 1.2 counts
bash prototypes/demux/run_unit_tests.sh                                 # the unit tests, with a real sheet
```

Each script prints `PASS` for the jobs and the folder, and `ACCEPTED` at the end if everything agrees. The scripts have cluster paths as defaults (`~/tsm_mutcount_test/...`); pass your own folders as arguments.


## Acceptance of 2.0

The acceptance runs of 2.2 to 2.5 use the F2 subset and compare with the run before them (their default folders are in `~/tsm_mutcount_test/`):

```bash
bash prototypes/demux/run_2_2_acceptance.sh        # the new rule against the old one, about 10 minutes
bash prototypes/demux/run_2_3_acceptance.sh        # the off-tile files by default, about 13 minutes
bash prototypes/demux/run_2_4_acceptance.sh        # the default rule and the version, about 9 minutes
sbatch -t 04:00:00 prototypes/demux/run_2_5_whole_sample.sbatch SHEET FASTQ_DIR PLATE_DIR [WORKDIR]    # whole samples, about 2.5 hours
```

## Checking a whole-plate run

After a plate run (ticket 2.6):

```bash
python prototypes/demux/summarize_plate.py NEW/demux_manifest.tsv                         # totals, and the groups that differ from their kind
sbatch --dependency=afterok:JOB prototypes/demux/plate_lost_pairs.sbatch STRICT NEW      # the pairs added and lost, for each sample
sbatch prototypes/demux/compare_with_intern.sbatch SHEET OLD NEW RESULT.tsv               # against the first demultiplexer's files
python prototypes/demux/check_off_tile.py --output NEW --raw RAW --jobs 97 98 ...         # the off-tile files, some jobs at a time
```

The counts, on a QC subset. `tileseq_mut` writes a `.json` next to its sheet, so each run gets its own copy, and a check run needs a QC sheet:

```bash
bash prototypes/demux/cut_group_sheet.sh PLATE_SHEET SHARED_ID plate_qc/group.csv --qc
sbatch -t 06:00:00 prototypes/demux/qc_tileseq_mut.sbatch FASTQ_DIR OUTPUT_DIR plate_qc/group.csv NAME --queue dept_cpu [-mm 90]
sbatch --dependency=afterany:DRIVER[:DRIVER] prototypes/demux/compare_qc_counts.sbatch OLD_RUN NEW_RUN SAMPLE [SAMPLE ...]
```

On the cluster of ticket 2.6, a job asking for 12 hours or more did not start while jobs of up to 10 hours did. `plate_run.sbatch` asks for 3 days, so the plate was run as a chain of 8-hour pieces, each continuing the last with `--resume`: `sbatch -t 08:00:00 plate_run.sbatch SHEET FASTQ_DIR OUT`, then the same command with `--dependency=afterany:PREVIOUS` and `--resume` added at the end. A sample such as 97 (tile 1) needs `-mm 90` for the counting.