# Changelog

What changed in `tileseq_demux`, newest first. The version of `tileseq_demux` (`TileSeqDemux/__init__.py`, shown by
`tileseq_demux --version`) is not the release number of the TileSeqMut package (`setup.py`): it changes when the same
input would give different output files or records. A run that was started with another version cannot be resumed.

## 2.0.0 (in development)

`tileseq_demux` now only decides which tile of its index group a pair belongs to. Which reads count is left to
`tileseq_mut`, for samples that were demultiplexed and for samples that were not.

### Changed

- **The default rule is `lies-in`.** A pair goes to the tile it lies in, if that is one of the two tiles of its index
  group: both mates lie in the same place (the tile of the sheet that each overlaps most), and the pair passes
  `tileseq_mut`'s own test for that tile (each read ends far enough into it), whatever the mates cover of the tile. In
  1.x each mate also had to overlap the tile by the minimum coverage (`--min-cover`, 0.9 of the tile's length), a test
  that `tileseq_mut` does not have, so that a sample in a pool was filtered more strictly than one that was not. On
  the test subset of Plate 2 (samples 97, 193, 102 and 198) the new rule gives 59 more pairs to the two tiles of the
  job of sample 97 (31 to tile 1, 28 to tile 12) and 475 more to the two tiles of the job of sample 102 (364 to tile
  6, 111 to tile 7). It moves no pair that 1.x had assigned: every added pair was an off-tile pair before.
- **The off-tile files are written by default.** For each index group an R1 and an R2 file in `off_tile/` hold every
  pair that goes to no tile file: the pairs that fit no tile, the pairs with an unmapped mate, and the pairs that the
  strict rule drops as ambiguous. Records are copied unchanged and in the order of the raw files, so each pair of the
  raw files is in a tile file or in an off-tile file, once (except the ambiguous pairs that `--tile-rule strict
  --ambiguous both` writes to two tiles). On the test subset they are 3.6% and 4.1% of the size of the tile files.
  `tileseq_mut` does not see them: they are in a folder of their own.
- `--no-off-tile` skips the off-tile files. `--off-tile` is still accepted so that scripts for 1.1 still run, does
  nothing and prints a warning. Giving both is an error.
- `--ambiguous` matters only with `--tile-rule strict`: with the new rule a pair lies in one tile and none is
  ambiguous.
- In the manifest, the header says which rule was used (`# tile rule: ...`) and what happens to the off-tile pairs;
  the pairs of `## off_tile_files` are the pairs that went to no tile; the reasons for a set-aside pair are in `##
  off_tile_regions` (the tile it lies in, `mixed`, `outside_tiles`, or a tile of the job when it lies there but fails
  `tileseq_mut`'s test). The run record has the rule (`tile_rule`) and each job's count of pairs that went to no tile
  (`no_tile`).
- The version is 2.0.0. A run of 1.x that was interrupted cannot be resumed (the message says that `tool_version`
  changed); a finished run is left alone by `--resume`.
- `prototypes/demux/check_off_tile.py` expects every pair that went to no tile in the off-tile files, not only the
  `off_tile` category.

### Added

- `--tile-rule {lies-in,strict}`.
- In `prototypes/demux/` (not part of the package): `whatif_routing.py` (what a rule would do with given pairs),
  `explain_pairs.py` (why a pair is not assigned to a tile) and `compare_counts.py` (the counts of two `tileseq_mut`
  runs).

### To get what 1.1.0 did

`--tile-rule strict --no-off-tile`. The tile files are then byte for byte those of 1.1.0 (checked on the test subset).

## 1.1.0

### Added

- `--off-tile` (off by default): also writes, for each index group, the pairs that fit none of its tiles to
  `off_tile/`. The manifest has a table `## off_tile_files` and the header a line `# off-tile pairs`.
- `prototypes/demux/check_off_tile.py`, which checks the off-tile files of a finished run against the raw files.

## 1.0.0

The first version of `tileseq_demux`: it splits sequencing files in which two tiles share one sequencing index into
one FASTQ pair per sample, so that `tileseq_mut` can run on them as it always does. Each pair is aligned to the whole
gene with bowtie2, and a pair goes to a tile when each mate passes that tile's test (the rule that 2.0.0 calls
`strict`). It writes a manifest and a record of the run, can write checksums, can be resumed, and has a dry run.
