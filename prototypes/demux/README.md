# prototypes/demux

Tools and records from the development of `tileseq_demux` (tickets 1.2 to 1.6). **None of it is part of the package.** Nothing here is installed by `pip install TileSeqMut`, and a test in `tests/test_demux_packaging.py` keeps this folder, and `legacy/`, from becoming packages or scripts.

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
| `check_off_tile.py` | Checks the off-tile files of a finished run (one made with `--off-tile`) against the manifest, the tile files and the raw FASTQ files: the counts, that no pair is also in a tile file, and that every record is the raw one, in the raw order. Read-only. | ticket 1.8; tests in `tests/test_demux_check_off_tile.py` |

## Running the acceptance

On the cluster, with the environment that has `tileseq_demux` and bowtie2 active (a Slurm job inherits it):

```bash
module load anaconda && conda activate py37
sbatch prototypes/demux/f2_subsets.sbatch SHEET FASTQ_DIR [WORKDIR]     # the subsets, against the prototype
sbatch prototypes/demux/f4_full.sbatch SHEET FASTQ_DIR [WORKDIR]        # the whole samples, against the 1.2 counts
bash prototypes/demux/run_unit_tests.sh                                 # the unit tests, with a real sheet
```

Each script prints `PASS` for the jobs and the folder, and `ACCEPTED` at the end if everything agrees. The scripts have cluster paths as defaults (`~/tsm_mutcount_test/...`); pass your own folders as arguments.
