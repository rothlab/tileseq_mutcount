# legacy/demultiplex_prototype

The first demultiplexer for pooled FASTQ files, and the scripts that repaired its output. A former lab member wrote them during a short internship, and they were run on Plate 2. `tileseq_demux` replaces them.

**They are kept exactly as found: not maintained, not part of the package, and not safe to run again.** `SHA256SUMS` lists the checksum of every file, so anyone can see that nothing has been edited (`sha256sum -c SHA256SUMS`). Do not run any of them from this folder. In particular, `submit_demultiplex.sh` begins by deleting its previous output with a relative `rm -rf` (`./ref`, `./sam` and `./tile_fastqs`), and wherever you start it, it deletes whatever it finds there.

## The files

| File | What it does | Known problems |
|---|---|---|
| `demultiplex.py` | Reads `AAT.csv` (the tile definitions) and `AAT_WT.csv` (which tile each sample has). For each physical sample, only its assigned tile or tiles are aligned against: bowtie2 in local mode, once per tile and mate, R1 on the forward strand only and R2 on the reverse only. A pair goes to a tile only if both mates pass (at least 80% identity over the aligned part and the default minimum score). The reads are written straight to their final sample-numbered file names. | Writes SAM files. Loads whole FASTQ files into memory, and hit a `MemoryError` at 16 GB. Before its patch it wrote plain text into files named `.fastq.gz`, and it filtered R1 and R2 in two separate passes, so a duplicated or missing read ID could leave the two files out of step. |
| `submit_demultiplex.sh` | The Slurm wrapper for `demultiplex.py`: 16 CPUs, 64 GB, five days. | Fixed log names. Starts with the relative `rm -rf` described above. No environment setup. The resources asked for do not match what the run used. |
| `repair_fastq_pairs.py` | Repairs the "Read pair IDs did not map, please check fastq files" errors of a finished `demultiplex.py` run, without running bowtie2 again, working from the finished output files. | A repair for the second problem above, not a fix of its cause. |
| `submit_fix.sh` | The Slurm wrapper for the repair: 16 CPUs, 96 GB, five days. | As `submit_demultiplex.sh`. |
| `fix_mislabeled_gz.sh` | Scans a folder for `*.fastq.gz` files that are really plain text, and gzips them in place. Real gzip files are left alone. Takes the folder, and `--dry-run`. | Exits with a non-zero status when it succeeds (its last command is a `&&`). Renames, then compresses, so an interruption can leave a file half done. |
| `fix_mislabeled_gz_single.sh` | The same for exactly one file, given by its full path. | As above. |
| `redo_175_S175_R2_001.sh` | A one-off, with the file name written in it: `175_S175_R2_001.fastq.gz` was corrupted or truncated, and a complete plain-text `175_S175_R2_001.fastq` was left over. It checks that the `.gz` is bad, removes it, and gzips the plain file in its place. | Hard-coded, and has an absolute cluster path. |

## What went wrong, in order

1. **Mislabeled files.** The first version of `demultiplex.py` wrote plain text into names ending in `.fastq.gz`. `fix_mislabeled_gz.sh` and its single-file twin compress them.
2. **R1 and R2 out of step.** Filtering the two mates separately meant that one duplicated or missing ID made the pair files differ, and `tileseq_mut` then stopped with "Read pair IDs did not map". `repair_fastq_pairs.py` repairs finished output.
3. **One damaged file.** `175_S175_R2_001.fastq.gz`, repaired by `redo_175_S175_R2_001.sh`.
4. **Tools kept with the data.** All of these scripts sat inside the output folder `tile_fastqs/`, which `submit_demultiplex.sh` empties.

## What it means for the data

`Plate2/tile_fastqs/` was made by these scripts and patched in place, so it is not a clean reference. Do not delete it until the acceptance run on the real plate (ticket 1.8) passes.

Comparing the method with `tileseq_demux`'s, in `prototypes/demux/evidence/README.md`: the whole-gene method recovers 99.99% of this method's pairs in the full files of samples 97 and 102 (2,555 of 18,303,705 missing), adds 818,074 pairs, and none passes two tiles. The per-tile alignment loses reads with a mismatch inside the short tile 1, so that `tileseq_mut`, run on its output, has no variants at 20 of tile 1's 36 positions.

## Where the files came from

All seven were found in `~/tsm_mutcount_test/Plate2/` on the cluster (the last three in `Plate2/tile_fastqs/`), last modified on 16 November 2026. The header of `demultiplex.py` carries the author's name and a date of `7/6/2026`, which is earlier than that modification time: the script was written first and patched after. Two other copies, in `scratch_plate2/` and `scratch_small/`, are byte-identical to it and are not kept. Three of the scripts (`submit_demultiplex.sh`, `submit_fix.sh` and `redo_175_S175_R2_001.sh`) contain an absolute cluster path (`/net/dali/...`), which has been left as it was.