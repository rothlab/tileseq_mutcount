## TileSeq mutation count package

This package is made to parse input sequecning files (fastq) with user provided parameter.csv file.
Output of this pipeline is mutation counts for each pair of fastq files.

## Dependencies

`python 3.7/3.8 (tested mainly under py3.7)`

`R 3.6+` and [tileseqMave](https://github.com/jweiletileseqMave)

`Bowtie2` and `Bowtie2-build` (need to be in the same folder)

## Installation 
Please use conda to set up the environment before installing the package: 

* if you don't have python3.7 installed:  `conda install python==3.7`

* create a python3.7 environment:  `conda create -n py37 python=3.7`

* activate an environment: `conda activate py37`

You will also need the scripts: `csv2json.R` and `calibratePhred.R` which can be installed via installing [tileseqMave](https://github.com/jweiletileseqMave). Make sure `csv2json.R` can be found in `$PATH`

To install the package (please visit [pypi page](https://pypi.org/project/TileSeqMut/) for the newest version number):

`python -m pip install TileSeqMut==newest_version`

### Execution
---

After installation, you can run the package (on DC): 

```
tileseq_mut -p /path/to/paramSheet.csv -o /path/to/output_folder -f ~/path/to/fastq_file_folder/ -name name_of_the_run 
```

**Examples:**

``` bash
# on DC
tileseq_mut -p $HOME/dev/tilseq_mutcount/190506_param_MTHFR.csv -o $HOME/dev/tilseq_mutcount/output/ -f $HOME
/tileseq_data/WT/ -name MTHFR_test -env DC

# on GALEN
tileseq_mut -p $HOME/dev/tilseq_mutcount/190506_param_MTHFR.csv -o $HOME/dev/tilseq_mutcount/output/ -f $HOME
/tileseq_data/WT/ -name MTHFR_test
```
* This command will analyze fastq files in the folder: `~/tileseq_data/WT/` and make a time stamped output folder
 with the prefix: `MTHFR_test` in `$HOME/dev/tilseq_mutcount/output/` (Using all default parameters, see below)


**Parameters**

* Run `tileseq_mut --help`

``` bash
(py37) [rli@dc06 DC_jobs]$ tileseq_mut -h

TileSeq mutation counts

Required arguments:
  -f FASTQ, --fastq FASTQ
                        Path to all fastq files you want to analyze
  -o OUTPUT, --output OUTPUT
                        Output folder
  -p PARAM, --param PARAM
                        csv paramter file
  -n NAME, --name NAME  Name for this run

Optional arguments
  -h, --help            show this help message and exit
  --skip_alignment      skip alignment for this analysis, ONLY submit jobs for
                        counting mutations in existing output folder
  -r1 R1                r1 SAM file
  -r2 R2                r2 SAM file
  -log LOG_LEVEL, --log_level LOG_LEVEL
                        set log level: debug, info, warning, error, critical.
                        (default = info)
  -env ENVIRONMENT, --environment ENVIRONMENT
                        The cluster used to run this script (default = GALEN)
  -at AT                Alignment time (default = 8h)
  -mt MT                Mutation call time (default = 36h)
  -mm MM                Mutation call request memory (default = 15GB)
  -c C                  Number of cores (default = 8)
  -b BASE, --base BASE  ASCII code base (default = 33)
  -test                 Turn on testing mode
  -rc                   Turn on rc mode, both direction of the reads will be
                        aligned to the reference. Variant calling will be
                        performed on all the reads that are aligned (BE
                        CAREFUL!)
  --sr_Override         Provide this argument when there is only one replicate
  --posteriorQC         Turn on posterior QC mode, this requires more memory
                        and runtime, please change the variable accordingly
  --wt_override         When no wt conditions defined in the parameter sheet,
                        turn on this option will treat EVERYTHING as wt (not
                        recommended). Phred scores will be adjusted based on
                        the first replicate
  --calibratePhredWT    When this parameter is provided, use wt to calibrate
                        phred scores
  --calibratePhredPhix  When this parameter is provided, use phix alignments
                        to calibrate phred scores
  --resubmit            For a finished run, batch resubmit failed scripts (if
                        any)
  --version VERSION     print version and exit
```

**Start the run**

* Once the run starts, it will first submit alignment jobs to the cluster and keep tracking of all the submitted
 alignment jobs. Once all the jobs are finished, the pipeline will automatically submit another batch of jobs for
  mutation calling.
 
 * if you want to skip alignment and only do mutation calls for existing sam files you can run the following command:
 
* **Example of skipping alignment:**

```
tileseq_mut -p ~/dev/tilseq_mutcount/190506_param_MTHFR.csv -o /home/rothlab1/rli/dev/tilseq_mutcount/output
/190506_MTHFR_WT_2020-01-29-17-07-04/ --skip_alignment -n rerun_mut_count
```

 * if you want to resubmit mutation calls for failed samples:
 
* **Example of resubmit:**

```
tileseq_mut -p ~/dev/tilseq_mutcount/190506_param_MTHFR.csv -o /home/rothlab1/rli/dev/tilseq_mutcount/output
/190506_MTHFR_WT_2020-01-29-17-07-04/190506_MTHFR_WT_2020-01-29-17-07-04_mut_count/ --resubmit -n resub
```

### Input files
---

`/path/to/fastq/` - Full path to input fastq files

`parameters.csv` - CSV file contains information for this run (please see example
[here](https://docs.google.com/spreadsheets/d/1tIblmIFgOApPNzWN2KUwj8BKzBiJ1pOL7R4AOUGrqvE/edit?usp=sharing)
).
This file is required to be comma-seperated and saved in csv format.


### Output files
---

One output folder is created for each run. The output folder are named with `name_time-stamp`

Within each output folder, the following files and folders will be generated:

`./main.log` - main logging file for alignment

`./args.log` - arguments for this run

`./ref/` - Reference fasta file and bowtie2 index

`./env_jobs/` - Bash scripts for submitting the alignment jobs. If any of the sam file(s) didn't generate correctly, use `sbatch *.sh` to resubmit job for this sample

`./sam_files/` - Alignment output (SAM) and log files for bowtie2. Also contains alignment log file. Use this to check alignment rate.

`./name_time-stamped_mut_count/` - Mutation counts in each sample are saved in csv files
    
    - `./count_sample_*.csv` - Raw mutation counts for each sample. With meta data in header. Variants are represented in hgvs format
  
    - `./offreads_samplename.csv` - Contains information for all the reads that did not cover 90% of the tile

    - `./env_jobs/` - Bash scripts for summitting the mutation count jobs, also log files for each sample. 
    
        * `./env_jobs/*.log` - log file from the cluster
        * `./env_jobs/*.sh`  - submission script
    
    - `coverage_sample_name.csv` - File contains read counts for each position in the tile. There are
     four columns in the file: 
     pos: nt position of the tile 
     m_both: Number of variants found on both reads covering the site 
     m_r1: Number of variants found only on Read 1
     m_r2: Number of variants found only on Read 2
     passed: Number of variants passed filter
    
    - `*_R1/R2_calibrate_phred.csv` - Calibrated Phred scores (if applicable)

The count_sample_\*\*.csv is passed to tileseqMave for further analysis. If, for some reason, some of the count_sample_*.csv file did not generate correctly, you can resubmmit the job with the argument `--resubmit` (see example above)

### Alignment
---

The pipeline takes the sequence in the parameter file as reference and align the fastq files
to the whole reference sequence. This is the sequence specified by user in the parameter file.

For each pair of fastq files (R1 and R2), the pipeline submits one alignment job to the cluster. In the folder `env_sh` you can find all the scripts that were submitted to the cluster when you run `main.py`.

Alignments were done using `Bowtie2` with following parameters:

```
bowtie2 --no-head --norc --no-sq --rdg 12,1 --rfg 12,1 --local -x {ref} -U {r1} -S {r1_sam_file}
bowtie2 --no-head --nofw --no-sq --rdg 12,1 --rfg 12,1 --local -x {ref} -U {r2} -S {r2_sam_file}
```

If `-rc` is provided, the following parameters are used. BE CAREFUL! In this case, the reads are aligned to both fw
 and rc reference and variants are called regardless of which strand the read mapped to.

```
bowtie2 --no-head --no-sq --rdg 12,1 --rfg 12,1 --local -x {ref} -U {r1} -S {r1_sam_file}
bowtie2 --no-head --no-sq --rdg 12,1 --rfg 12,1 --local -x {ref} -U {r2} -S {r2_sam_file}
```

### Mutation Calls
---

From each pair of sam files we count mutations for each sample.

We first filter out reads that did not map to reference or reads that are outside of the tile. Then pass the rest of the reads to `count_mut.py`. Please read the wiki page about how to call mutations using CIGAR string and MD:Z tag.

In order to eliminate sequencing errors. We apply a posterior probability cut-off. The posterior probability of a mutation was calculated using the Phred scores provided in SAM files.


### Other pacakges
---

The following pacakges are also installed with TileSeqMut. 

`posterior_QC`
* Process posterior probability files, generate posteriorQC output. It can only be used when the run was executed with `--posteriorQC`
* To run posterior_QC:

```
usage: posterior_QC [-h] -i INPUT -p PARAM

TileSeq mutation posterior QC, this will generate posterior_QC folder in
*_mut_count

optional arguments:
  -h, --help            show this help message and exit
  -i INPUT, --input INPUT
                        Path to folder that contains mutation counts
                        (*_mut_count)
  -p PARAM, --param PARAM
                        json paramter file
```

`random_ds`
* Random downsampling of sequencing data. Note that after downsampling, the output fastq files are saved in the same
 dir as the original fastq files. You will need to gzip them.
* To run random_ds:
```
usage: random_ds [-h] [-input INPUT] [-n N]

optional arguments:
  -h, --help    show this help message and exit
  -input INPUT  input folder contains original fastq files
  -n N          number of reads to downsample to
```

`makePRC`
* Before you run this, please install: [yogiroc](https://github.com/jweile/yogiroc)
* The script plots balanced Precision Recall Curve (PRC) given the score file (*_simple_aa.csv) and gene name. Plots
 are made using R package [yogiroc](https://github.com/jweile/yogiroc)
* It gets variants from public databases: Clinvar and gnomAD. The pathogenic/likely pathogenic variants from clinvar
 are used as pathogenic set. The benign/likely benign from clinvar and common variants from gnomAD (MAF > 1e-4) are
  used as benign set
* GRCh38 is used
* Currently only supports [VARITY](http://varity.varianteffect.org/) as a comparison
* To run makePRC:
```
usage: makePRC [-h] -s SCORES -g GENE [-c CLINVAR] [-o OUTPUT]
               [-r RANGE RANGE] [-v VARITY]

Make PRC curve using DMS scores

optional arguments:
  -h, --help            show this help message and exit
  -s SCORES, --scores SCORES
                        Input score file to make prc curve. score file ends
                        with _simple_aa.csv (required)
  -g GENE, --gene GENE  Gene symbol (required)
  -c CLINVAR, --clinvar CLINVAR
                        Path to Clinvar data, if not provided, the clinvar
                        database will be download to output dir, this might
                        take sometime.
  -o OUTPUT, --output OUTPUT
                        Output folder, if not specified, output plots will be
                        saved with score file
  -r RANGE RANGE, --range RANGE RANGE
                        Two integers to indicate the start/end of the targeted
                        region. If specified, only variants in this range will
                        be included. e.g -r 0 180 means variants in the range
                        of (0, 180] will be included for PRC curve
  -v VARITY, --varity VARITY
                        File contains hgvsp and VARITY scores (VARITY_R and
                        VARITY_ER) must be in columns.
```

`mergeRuns`
* Merge mut_counts file from two runs
* The script will ONLY add counts from samples with the same condition name, tile, time point and replicate
* The script output merged counts files in the output dir, also output a csv file contains the new file names
* To run mergeRuns
```
usage: mergeRuns [-h] [-p1 PARAMONE] [-p2 PARAMTWO] [-d1 DIR1] [-d2 DIR2] -o
                 OUTPUT [--covOverride] [--subtractWT] [-log LOG_LEVEL]

TileSeq mutation counts - Merge two runs

optional arguments:
  -h, --help            show this help message and exit
  -p1 PARAMONE, --paramOne PARAMONE
                        Path to parameter sheet (JSON) for the first run
  -p2 PARAMTWO, --paramTwo PARAMTWO
                        Path to parameter sheet (JSON) for the second run
  -d1 DIR1, --dir1 DIR1
                        Path to *_mut_count folder for the first run
  -d2 DIR2, --dir2 DIR2
                        Path to *_mut_count folder for the second run
  -o OUTPUT, --output OUTPUT
                        Output folder
  --covOverride         Ignore coverage files, please use this if there's no coverage_* file for either of the run
  --subtractWT          Subtract wt counts from non-select before merging
  -log LOG_LEVEL, --log_level LOG_LEVEL
                        set log level: debug, info, warning, error, critical.
                        (default = debug)
```
## tileseq_demux

`tileseq_demux` splits sequencing files in which **two tiles share one sequencing index** into one FASTQ pair per sample, so that `tileseq_mut` can run on them as it always does. You run it once, before `tileseq_mut`, and give `tileseq_mut` the folder it makes. `pip install TileSeqMut` installs both commands.

It never changes your raw files. It writes a new folder with one R1 and one R2 file for every sample on the sheet, and links to the raw files of the samples that did It also writes, for each index group, the pairs that go to none of its tile files (`--no-off-tile` skips them).

### Quick start

```bash
# 1. Check the inputs and see what would be written. Nothing is written.
tileseq_demux -p sheet.csv -f raw_fastq/ -o demux/ --dry-run

# 2. Run it. --threads is for each of the two bowtie2 processes of a job.
tileseq_demux -p sheet.csv -f raw_fastq/ -o demux/ --threads 4

# 3. Run tileseq_mut on the new folder instead of the raw one.
tileseq_mut -p sheet.csv -f demux/ -o results/ -n run1 --calibratePhredPh
```

You need Python 3.7 or later, and `bowtie2` and `bowtie2-build` on the `PATH` (tested with bowtie2 2.5.5). `-o` is the folder that `tileseq_demux` makes (unlike `tileseq_mut -o`, it does not have to exist), and it must not be the raw folder.

The dry run prints the plan: the tiles it found with the shortest alignment that counts for each, the jobs, and the files it would write. This is its output for four samples from Plate 2:

```
minimum coverage 0.9, CDS start 111
index shared by 2 samples:
  sample 97       tile 1   CDS 4-39, minimum mapped length 32  (shared: holds the FASTQ files)
  sample 193      tile 12  CDS 1117-1188, minimum mapped length 64
index shared by 2 samples:
  sample 102      tile 6   CDS 481-585, minimum mapped length 94  (shared: holds the FASTQ files)
  sample 198      tile 7   CDS 586-687, minimum mapped length 91
job 97: reads 97_S97_R1_001.fastq.gz and 97_S97_R2_001.fastq.gz
  writes 97_S97_R1_001.fastq.gz, 97_S97_R2_001.fastq.gz, 193_S193_R1_001.fastq.gz, 193_S193_R2_001.fastq.gz
job 102: reads 102_S102_R1_001.fastq.gz and 102_S102_R2_001.fastq.gz
  writes 102_S102_R1_001.fastq.gz, 102_S102_R2_001.fastq.gz, 198_S198_R1_001.fastq.gz, 198_S198_R2_001.fastq.gz
links to raw files (unshared samples and other FASTQ files): 12
```

A real run logs a line for every million pairs, then ends with a summary:

```
run complete: 2 job(s) run now, 0 already complete
  job 97: 250,000 pairs in, 245,406 assigned, 4,594 unassigned
  job 102: 250,000 pairs in, 244,572 assigned, 5,428 unassigned
manifest: demux/demux_manifest.tsv
```

### What you need to give it

**The parameter sheet** is the same CSV that `tileseq_mut` reads, plus one section that says which samples share an index:

```
,,,,
Index Samples,,,,
Shared Sample ID,Unique Sample ID,,,
97,193,,,
102,198,,,
```

The shared ID is the sample whose raw FASTQ files hold both tiles. The unique ID names the sample of the second tile. Both must also be in the ordinary sample table, which gives each one its tile. The empty row above `Index Samples` is required: without it `tsm csv2json` reads the section as part of the table above. A sheet without the section is not an error: no samples share an index, so there is nothing to split, and `tileseq_demux` says so and exits with 0. A label that is only spelled differently (`index samples`) is an error, because that is more likely a typo.

A pair goes to the tile it lies in, if that is one of the two tiles of its index group: both mates must lie in the same place (the tile of the sheet that each overlaps most), and the pair must pass `tileseq_mut`'s own test for that tile, which uses the sheet's `Minimum coverage` (or `--min-cover`) and the tile's length: each read must end far enough into the tile. Which reads then count is left to `tileseq_mut`, as for any sample. The dry run prints, for each tile, its `minimum mapped length`. With `--tile-rule strict`, the rule of 1.x, each mate must also overlap the tile by that length. With `--tile-rule overlap` the pair goes to every tile of its group that at least one mate overlaps by at least one aligned base, whatever the other mate does: there is no reach test and the minimum coverage is not used, and a pair over both tiles is an ambiguous pair (`--ambiguous`), which by default is written to the files of both tiles; `tileseq_mut` then judges each file itself, and counts the pair for the earlier tile only.

**Tiles that lie close together.** With `--tile-rule overlap` a pair goes to every tile of its group that a read overlaps. If the two tiles of a group touch, nearly every pair overlaps both: in job 102 of the plate, whose tiles 6 and 7 touch, 98% of the pairs were written to both files, so each sample would be counted with the pairs of the other. For each group `tileseq_demux` therefore works out whether one pair can be counted by `tileseq_mut` for both tiles. That is possible if the bases of the gene between the two tiles are `read length - minimum mapped length of the later tile - 2` or fewer (49 with reads of 150 bases and a minimum mapped length of 99). The read length is the longest of the first 1,000 reads of the files of the group, or `--read-length`; the minimum coverage is the sheet's. **A group whose tiles lie that close uses `lies-in` instead of `overlap`**, which gives each pair to the one tile it lies in; the other groups keep `overlap`. The change is printed as a notice, written to the log, recorded in the record of the job and in the header of the manifest, and part of the fingerprint of the job. It does not depend on the policy. The tiles are compared by where they lie on the gene, not by their numbers. With `--tile-rule strict` and the policy `both` the check only prints a warning. In the plate sheet the groups that pair tile 6 with tile 7, which touch, change rule.

**The raw FASTQ folder** is read, never written. Only files directly in it that end in `.fastq.gz` are seen. A sample's ID is the first `_` part of the file name, and R1 and R2 are recognised by `_R1_` and `_R2_` in the name, as in `tileseq_mut`. Each shared sample needs exactly one R1 file and one R2 file there.

### What a run makes

```
demux/
    97_S97_R1_001.fastq.gz  97_S97_R2_001.fastq.gz       the pairs of the shared sample's tile
    193_S193_R1_001.fastq.gz  193_S193_R2_001.fastq.gz   the pairs of the second tile
    off_tile/97_S97_off_tile_R1_001.fastq.gz ...         the pairs that go to none of the job's tile files (not with --no-off-tile)
    98_S98_R1_001.fastq.gz ...                           links to the raw files of everything else, Undetermined_* included
    demux_manifest.tsv                                   what is in the folder and what became of every pair; written last
    demux_logs/                                          demux.log, demux_run.json, output_plan.json, jobs/<ID>/job.json
    INCOMPLETE_RUN.txt                                   there while the run has not finished
```

The tile files are named `{ID}_S{ID}_R1_001.fastq.gz` and `{ID}_S{ID}_R2_001.fastq.gz`, the way `tileseq_mut` expects, and their records are copied as they are, in the order of the raw file. The links are absolute symbolic links, so `tileseq_mut` finds every sample in one folder, and the `Undetermined_*` files that `--calibratePhredPh` needs are among them. Pairs that were not assigned to a tile are counted in the manifest and, by default, written nowhere. With `--off-tile` the pairs of the `off_tile` category (both mates aligned to the gene, but the pair passes no tile's test) are also written, unchanged and in the order of the raw file, to an R1 and an R2 file for each index group, so that the pairs of a pooled sample can be accounted for. These files are in their own folder, `off_tile/`, and named `{ID}_S{ID}_off_tile_R1_001.fastq.gz` and `..._R2_...` after the job's shared sample; `tileseq_mut` reads only the files directly in its `-f` folder, so it does not see them. The other unassigned pairs (a mate that did not align, and ambiguous pairs that are dropped) are never written.

Each job (the samples that share one index) is committed on its own: while it runs its files end in `.tmp`, which `tileseq_mut` ignores, and they get their final names only after they have been re-read and found whole. **A file with a final name is complete.**

**What became of every pair** (the `categories` of the manifest):

| Category | Meaning |
|---|---|
| `assigned:<tile>` | the pair lies in that tile and passed its test (with `--tile-rule strict`: it passed that tile's test; with `--tile-rule overlap`: a mate overlaps that tile and no other tile of the group); it is in that sample's files |
| `r1_unmapped`, `r2_unmapped`, `both_unmapped` | one or both mates did not align to the gene |
| `off_tile` | both mates aligned, but the pair goes to no tile; written to the job's files in `off_tile/`, with the unmapped pairs and the ambiguous pairs that were dropped |
| `ambiguous` | only with `--tile-rule strict` or `overlap`: more than one tile takes the pair; written to every tile that takes it (`--ambiguous both`, the default of `overlap`) or dropped (`--ambiguous drop`, the default of `strict`) |

For example, in a whole sample of 10,351,886 pairs from Plate 2, run with --tile-rule strict: 4,657,621 pairs.to tile 1, 5,493,189 to tile 12, 135,827 off-tile, 27,129 with R1 unmapped, 26,732 with R2 unmapped, 11,388 with both unmapped, and none ambiguous. Off-tile pairs are described in the manifest by where they lie, and written, unchanged, to the job's files in off_tile/unless--no-off-tile is given.

### The manifest

`demux_manifest.tsv` is for people and for scripts. `tileseq_mut` does not read it. Lines that start with `# ` say how the run was made (tool version, git commit, bowtie2, the sheet, the raw folder, the strands, the minimum coverage, what was done with ambiguous pairs, whether the off-tile pairs were written). Each `## name` line starts a table:

| Table | One row for | Columns |
|---|---|---|
| `## samples` | each sample the folder holds files for | `sample`, `job`, `role` (shared or unique), `tile`, `r1_file`, `r2_file`, `pairs`, `percent_of_job`, `r1_bytes`, `r2_bytes`, and with `--checksums` `r1_sha256`, `r2_sha256` |
| `## jobs` | each index group | `job`, `pairs_in`, `assigned`, `unassigned`, `assigned_percent`, `r1_aligned`, `r2_aligned`, `wall_seconds` |
| `## categories` | each category of each group, including those with none | `job`, `category`, `pairs`, `percent_of_job` |
| `## off_tile_regions` | where the off-tile pairs lie: a tile number, `mixed` (the mates lie in different places), or `outside_tiles` | `job`, `region`, `pairs`, `percent_of_off_tile`, `meaning` |
| `## off_tile_files` | each job that wrote its off-tile files (none with `--no-off-tile`) | `job`, `r1_file`, `r2_file`, `pairs`, `percent_of_job`, `r1_bytes`, `r2_bytes`, and with `--checksums` `r1_sha256`, `r2_sha256` |
| `## links` | each raw file the folder links to | `name`, `target` |

`demux_logs/demux_run.json` records the command that was run, the versions of `tileseq_demux`, Python and bowtie2, the git commit, the sheet's SHA-256, the size and time of every input, and for every job its time, CPU and peak memory.

### Options

| Option | |
|---|---|
| `-p`, `--param` | the parameter sheet (CSV), with an Index Samples section |
| `-f`, `--fastq` | the folder with the raw FASTQ files; nothing in it is changed |
| `-o`, `--output` | the folder to make; it must not be the FASTQ folder |
| `--threads N` | threads for each bowtie2 process; there are two for a job (default 1) |
| `--min-cover C` | override the sheet's `Minimum coverage` |
| `--read-length N` | the read length of the data, for the check of tiles that lie too close (see below); by default the longest of the first 1,000 reads of the files of each group |
| `--ambiguous {drop,both}` | what to do with a pair that more than one tile takes: `both` writes it to the files of every tile that takes it, `drop` writes it to no tile (default `both` with `--tile-rule overlap` and `drop` with `strict`; only those two rules have such pairs) |
| `--tile-rule {strict,lies-in,overlap}` | what says which tile takes a pair: `strict`, the rule of 1.x (each mate must overlap the tile by the minimum coverage), `lies-in` (the pair goes to the tile it lies in, if `tileseq_mut`'s own test passes for it) or `overlap` (the pair goes to every tile of its group that at least one mate overlaps by one aligned base, with no other test; `--min-cover` is not used); default `lies-in` |
| `--rc` | align both strands for both mates, like `tileseq_mut -rc` (see below) |
| `--no-off-tile` | do not write the off-tile files, the pairs that go to no tile (default: they are written, to `off_tile/`) |
| `--off-tile` | does nothing and prints a warning: the off-tile files are written by default; kept so that scripts for 1.1 still run |
| `--resume` | finish an unfinished run, redoing only what is not complete |
| `--force` | start over in a folder an earlier run made |
| `--keep-tmp` | keep the `.tmp` files of a job that failed, for looking at them |
| `--verify-all` | with `--resume`, also re-read the files of the finished jobs |
| `--skip-verify` | do not re-read the new files before they get their names; this saves about 7% of a run, but nothing then checks that each file is whole |
| `--checksums` | put a SHA-256 for every file in the manifest (about 5 seconds for 560 MB) |
| `--dry-run` | check the inputs, print what would be written and stop |
| `--bowtie2`, `--bowtie2-build` | the commands to use when they are not on the `PATH` |
| `--log-level` | what is shown on screen: `DEBUG`, `INFO`, `WARNING` or `ERROR`; the log file always keeps `INFO` |
| `-v`, `--version` | print the version of `tileseq_demux` |

Options can be written `-p sheet.csv`, `-psheet.csv` or `--param=sheet.csv`. They cannot be shortened (`--res` is refused), and a mistyped option is named in the error, with the nearest real one.

### Read direction and `--rc`

Like `tileseq_mut`, `tileseq_demux` aligns R1 to the forward strand and R2 to the reverse strand. If a library runs the other way round, most pairs will show as unmapped in the manifest (this has not been tried on a real library of that kind); `--rc` then aligns both strands of both mates, as `tileseq_mut -rc` does, and you should give `tileseq_mut` the same setting. On a normal library `--rc` hardly matters: in a test with 250,000 pairs it moved one pair. The `# strands` line at the top of the manifest says which was used.

### If a run stops, and the exit codes

If a run is cut off, by a time limit, a crash or Ctrl-C, the folder keeps `INCOMPLETE_RUN.txt`, which says which job was running and how many are complete, and the unfinished job's `.tmp` files. Run the same command again with `--resume` and only the jobs that are not complete are redone. The message of every failure ends with the exact command to run next.

| The folder | Without a flag | `--resume` | `--force` |
|---|---|---|---|
| does not exist, or is empty | runs | runs | runs |
| holds an unfinished run | refused | finishes it | starts over |
| holds a complete run | refused | says there is nothing to do | starts over |
| was not made by `tileseq_demux` | refused | refused | refused: nothing in it is touched |

`--resume` refuses, and tells you why, if a finished job no longer matches: the sheet or a setting changed, a raw file changed size, a finished file is missing or changed, or `tileseq_demux` itself changed in a way that matters (its own version number differs). Use `--force` to start over, or put things back as they were. It only warns, and carries on, if the git commit of the code differs from the one the run was last worked on with.

| Exit code | Meaning |
|---|---|
| `0` | done, or nothing to do |
| `1` | refused or failed; the message ends with the command to run next |
| `2` | a mistake in the command line |
| `130` | interrupted with Ctrl-C |
| `143` | cancelled by SIGTERM, which is what `scancel` sends |

### Running it on a cluster (Slurm)

A job inherits the environment you submit it from, so activate the environment that has `tileseq_demux` and `bowtie2` before `sbatch`, or activate it inside the script.

```bash
#!/bin/bash
#SBATCH -p dept_cpu            # your partition
#SBATCH -c 8                   # two bowtie2 processes of 4 threads each, plus Python
#SBATCH --mem=2G               # a run needs about 120 MB in all; this is generous
#SBATCH -t 04:00:00            # see the timings below
#SBATCH -J demux
#SBATCH -o demux_%j.out
#SBATCH -e demux_%j.err

exec tileseq_demux -p sheet.csv -f raw_fastq/ -o demux/ --threads 4
```

Use `exec` when `tileseq_demux` is the only command in the script. Slurm sends the cancel signal (from `scancel` or a time limit) only to the script's shell, so without `exec` `tileseq_demux` never sees it; with `exec` it cleans up, records which job was running, and exits with 143. If the script has other commands, start `tileseq_demux` in the background and pass the signal on:

```bash
tileseq_demux -p sheet.csv -f raw_fastq/ -o demux/ --threads 4 &
PID=$!
trap 'kill -TERM "$PID"; wait "$PID"' TERM
wait "$PID"
```

Either way, a run that is stopped can be continued with `--resume`. (`srun` inside a batch script failed with a CPU-binding error on the Pitt cluster, so it is not recommended here.)

**Timings.** On 8 cores (`--threads 4`), two whole samples of Plate 2 took 46 minutes: 10.4 million pairs in 31 minutes and 9.2 million in 12 minutes, plus about 10 seconds per million pairs for the check that re-reads the new files. That is between 1.3 and 3 minutes per million pairs, depending on the sample. The groups of a run go one after another, so a full plate of 96 groups of this size would take about 37 hours in one job: ask for a long enough time limit, or use `--resume` after each limit. Memory is flat, about 25 MB for Python and 100 MB for bowtie2, whatever the size of the sample. More cores speed up bowtie2, but a sample like the 9.2 million one is already close to the limit of one Python thread (about 15,000 pairs per second). Times vary with the node.

### What to back up

Back up the raw FASTQ files and the parameter sheet: they are the data. The `demux` folder can be made again from them. `demux_logs/demux_run.json` records the version, the commit and the settings that made a folder, and `--checksums` puts a SHA-256 for every file in the manifest, so a copy can be checked later. Two runs with the same inputs, settings, version and bowtie2 give identical files.

### If something goes wrong

| What you see | What to do |
|---|---|
| `the following arguments are required: ...` | `-p`, `-f` and `-o` are all needed; the message also names any option it did not recognise |
| `shared sample 97: expected one R1 file in raw_fastq, found 0` | name the files `97_..._R1_...fastq.gz` and `97_..._R2_...fastq.gz` and put them directly in the folder |
| `output folder ... is the same folder as the raw FASTQ folder` | give `-o` a new folder; a tile file can have the raw file's name and would overwrite it |
| `... is not empty and was not made by tileseq_demux` | choose another folder, or empty it yourself |
| `This run did not finish` (the marker file) or a refusal naming `--resume` | run the same command with `--resume` |
| `a finished job no longer matches this run` | read the reasons; put things back, or use `--force` |
| `cannot find bowtie2 on the PATH` | activate the environment that has bowtie2, or give `--bowtie2` and `--bowtie2-build` |

### Versions and releases

There are two version numbers, and they are changed for different reasons.

| | Where it is written | It changes when | Shown by |
|---|---|---|---|
| The release of `TileSeqMut`, which installs all the commands | `version=` in `setup.py` | you upload a new build; PyPI never accepts the same number twice | `pip show TileSeqMut`, `tileseq_mut --version` |
| `tileseq_demux`'s own number | `__version__` in `TileSeqDemux/__init__.py` | the same input would give different output files or records | `tileseq_demux --version`, `tool_version` in the run record |

A change to `mergeRuns` is a new release and does not touch `tileseq_demux`'s number. A change to how `tileseq_demux` assigns pairs changes its number, and then a run started with the old number cannot be resumed. To make a release: change `version=` in `setup.py`, then `make wheel`, `make install` or `make upload`.

### Installing for development, and the tests

```bash
git clone https://github.com/rothlab/tileseq_mutcount && cd tileseq_mutcount
pip install -e .                                     # also makes TileSeqMut.egg-info/ in the folder
python -m pytest tests                               # or, without pytest:
python -m unittest discover -s tests -p "test_demux_*.py"
PYTHONPATH=$PWD python -m TileSeqDemux --help        # the command, without installing
```

The tests of `tileseq_demux` do not need bowtie2: they use a stand-in for it. `TileSeqDemux` imports nothing from `TileSeqMut`, and a test checks that.