"""
demultiplex.py
Author: Diana Manzanes
Date: 7/6/2026
Description: Reads AAT.csv (the tile reference definitions) and AAT_WT.csv (the
sample -> tile mapping, expected to live in the same directory as the R1/R2
fastq.gz files). For each physical sample, only the specific tile(s) assigned
to it in AAT_WT.csv are aligned against, and the resulting reads are written
directly to their final sample-numbered filenames -- no separate rename step
required.

AAT_WT.csv mapping logic (per row):
  Block 1: Sample ID, Tile ID, Condition, Background, Replicate
      -> primary tile for physical sample N keeps the same number N.
  Block 2: Tile ID, Condition, Background, Replicate (no Sample ID of its own)
      -> second tile pulled from the same physical sample N is renumbered as
         N + OFFSET, where OFFSET = number of rows in AAT_WT.csv.

script command line: python demultiplex.py AAT.csv r1_dir r2_dir
    (AAT_WT.csv must be present inside r1_dir, alongside the fastq.gz files)
"""
import sys
import pandas as pd
import os
import subprocess
from Bio import SeqIO
import gzip
import re

'''
make_ref will take in the reference's path. The reference or the tiles sequences will
be converted into fasta format and then index format by running it through bowtie2. The 
address to those index files will then be returned

@param {name} the name of the tile (ex: tile_1)
@param {ref_seq} the sequence of the tile
@param {ref_path} the directory for the output fasta

@returns {address of index files}

'''
def make_ref(name, ref_seq, ref_path):
    # initialize fasta path
    ref_fasta = os.path.join(ref_path, name + ".fasta")
    # write tiles to fasta in fasta format
    with open(ref_fasta, "w") as fasta:
        fasta.write(">" + name + "\n")
        fasta.write(ref_seq + "\n")

    # initialize index files path
    index_prefix = os.path.join(ref_path, name)
    # run bowtie2 to convert fasta to indexs
    build_cmd = ["bowtie2-build", "--quiet", "-f", ref_fasta, index_prefix]
    subprocess.run(build_cmd, check=True)

    # return address of indexes
    return index_prefix

'''
align_reads will align a pair of fastq files, one forward and the other reverse,
against a reference index(the tiles). The alignment will be put in the outpput SAM files.

@param {ref} The index files of the tiles reference.
@param {r1} The path to the forward strands fastq file
@param {r2} The path to the reverse strands fastq file
@param {sam_path} The output directory path
@param {rc} says whether reads can be on either strand

@returns {path to SAM files which have the alignment of both R1 and R2}

'''
def align_reads(ref, r1, r2, sam_path, tag, rc=False):
    r1_sam_file = os.path.join(sam_path, tag + "_R1.sam")
    r2_sam_file = os.path.join(sam_path, tag + "_R2.sam")

    if not rc:
        r1_cmd = ["bowtie2", "--no-head", "--norc", "--no-sq",
                   "--rdg", "12,1", "--rfg", "12,1", "--local",
                   "-x", ref, "-U", os.path.abspath(r1), "-S", r1_sam_file]
        r2_cmd = ["bowtie2", "--no-head", "--nofw", "--no-sq",
                   "--rdg", "12,1", "--rfg", "12,1", "--local",
                   "-x", ref, "-U", os.path.abspath(r2), "-S", r2_sam_file]
    else:
        r1_cmd = ["bowtie2", "--no-head", "--no-sq",
                   "--rdg", "12,1", "--rfg", "12,1", "--local",
                   "-x", ref, "-U", os.path.abspath(r1), "-S", r1_sam_file]
        r2_cmd = ["bowtie2", "--no-head", "--no-sq",
                   "--rdg", "12,1", "--rfg", "12,1", "--local",
                   "-x", ref, "-U", os.path.abspath(r2), "-S", r2_sam_file]
 
    subprocess.run(r1_cmd, check=True)
    subprocess.run(r2_cmd, check=True)
 
    return r1_sam_file, r2_sam_file


def parse_nm_tag(fields):
    for field in fields[11:]:
        if field.startswith("NM:i:"):
            return int(field[len("NM:i:"):])
    return None

def percent_identity(cigar, nm):
    m_len = i_len = d_len = 0
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        length = int(length)
        if op == "M":
            m_len += length
        elif op == "I":
            i_len += length
        elif op == "D":
            d_len += length
 
    if m_len == 0 or nm is None:
        return 0.0
 
    mismatches = nm - i_len - d_len
    matches = m_len - mismatches
    return matches / m_len

'''
mapped_read_ids looks through the SAM files and collects only the successful sequences
that aligned to the reference

@param {sam_path} The path to the SAM file

@returns {the sequences that were successfully aligned}

'''
def mapped_read_ids(sam_file, min_identity=0.8):
    ids = set()
    with open(sam_file) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            flag = int(fields[1])
            cigar = fields[5]
 
            if flag & 0x4 or cigar == "*":  # unmapped
                continue
 
            nm = parse_nm_tag(fields)
            identity = percent_identity(cigar, nm)
            if identity >= min_identity:
                ids.add(fields[0])
    return ids

def open_fastq(fastq_path, mode="rt"):
    if fastq_path.endswith(".gz"):
        return gzip.open(fastq_path, mode)
    return open(fastq_path, mode.replace("t", ""))


def verify_gzip_output(path):
    """Safety net: confirm a file we just wrote as '<name>.gz' is actually
    gzip-compressed (checks the real magic bytes, not just the name). Raises
    if not, so a mislabeled/plain-text output can never slip through
    silently -- this is exactly the bug that caused downstream tools to see
    files ~4x their real gzip size."""
    if not path.endswith(".gz"):
        return
    with open(path, "rb") as f:
        magic = f.read(2)
    if magic != b"\x1f\x8b":
        raise RuntimeError(
            f"INTERNAL ERROR: wrote '{path}' but it is not actually gzip-compressed "
            f"(got magic bytes {magic!r}). Refusing to continue with a mislabeled output."
        )


def write_tile_fastq(fastq_path, read_ids, out_fastq):
    # NOTE: out_fastq's name (e.g. "..._001.fastq.gz") must match its actual
    # format, or downstream tools/scripts that open it by extension will
    # break. Use open_fastq for the output too so a ".gz" name always means
    # actually-gzipped content.
    with open_fastq(fastq_path) as handle, open_fastq(out_fastq, "wt") as out:
        for rec in SeqIO.parse(handle, "fastq"):
            if rec.id in read_ids:
                SeqIO.write(rec, out, "fastq")
    verify_gzip_output(out_fastq)


'''
sync_and_write_pairs loads BOTH mate fastq files in one pass each (instead of
filtering them independently, like write_tile_fastq does), and only writes an
id if it is confirmed present in *both* mate files. This guarantees the R1 and
R2 outputs contain the exact same read ids in the exact same order, which is
required by downstream tools (e.g. TileSeqMut) that pair R1/R2 SAM lines
positionally rather than by id. Writing the two files from two fully
independent passes (the old approach) can silently desync them whenever a
read id is duplicated within one mate file, or is missing from one mate file
for any reason -- which is what causes "Read pair IDs did not map" errors
downstream.

@param {r1_path} path to the full R1 fastq(.gz) for this physical sample
@param {r2_path} path to the full R2 fastq(.gz) for this physical sample
@param {ids} the read ids to keep (e.g. paired_ids = r1_ids & r2_ids)
@param {r1_out} output path for the filtered R1 fastq
@param {r2_out} output path for the filtered R2 fastq

@returns {number of read pairs actually written}
'''
def sync_and_write_pairs(r1_path, r2_path, ids, r1_out, r2_out):
    def load(path):
        recs = {}
        n_dups = 0
        with open_fastq(path) as handle:
            for rec in SeqIO.parse(handle, "fastq"):
                if rec.id in recs:
                    n_dups += 1
                recs[rec.id] = rec  # last occurrence wins
        return recs, n_dups

    r1_recs, r1_dups = load(r1_path)
    r2_recs, r2_dups = load(r2_path)

    if r1_dups:
        print(f"    [WARN] {r1_dups} duplicate read id(s) in {r1_path} (kept last occurrence)")
    if r2_dups:
        print(f"    [WARN] {r2_dups} duplicate read id(s) in {r2_path} (kept last occurrence)")

    # keep only ids that were requested AND actually exist in *both* mate
    # files -- this is what guarantees the outputs stay 1:1 paired
    final_ids = [rid for rid in ids if rid in r1_recs and rid in r2_recs]

    dropped = len(ids) - len(final_ids)
    if dropped:
        print(f"    [WARN] {dropped} read id(s) were requested but missing from one mate file - dropped to keep R1/R2 in sync")

    with open_fastq(r1_out, "wt") as out1, open_fastq(r2_out, "wt") as out2:
        for rid in final_ids:
            SeqIO.write(r1_recs[rid], out1, "fastq")
            SeqIO.write(r2_recs[rid], out2, "fastq")

    verify_gzip_output(r1_out)
    verify_gzip_output(r2_out)

    return len(final_ids)


def parse_sample_num(sample_id):
    """Extract the integer number from a string like 'sample97' -> 97"""
    m = re.search(r"(\d+)", str(sample_id))
    if not m:
        return None
    return int(m.group(1))

# -------------------------------------------------------------------------------------------------- #

# open the csv parameter sheet
ref_path = sys.argv[1]
df = pd.read_csv(ref_path, header=None)

# Find the row in the first column that matches the ref_seq
ref_seq_header = "Sequence:"
first_col = df[0].astype(str)

mask = first_col.str.contains(ref_seq_header, case=False, na=False)
matching_row = df[mask]

# error check in case there is more than 1 occurence
assert len(matching_row) == 1, f"Expected 1 match, found {len(matching_row)}"

# get the reference seq which is the column beside the matching ref_seq_header
ref_seq = str(matching_row.iloc[0, 1])

# find the CDS start so tile AA coordinates are chunked into codons starting
# at the actual start codon, not at position 0 of the raw sequence (which may
# include 5' UTR before the CDS begins)
cds_start_header = "CDS start:"
mask_cds = first_col.str.contains(cds_start_header, case=False, na=False)
matching_cds_row = df[mask_cds]

assert len(matching_cds_row) == 1, f"Expected 1 match for '{cds_start_header}', found {len(matching_cds_row)}"

cds_start = int(matching_cds_row.iloc[0, 1])

# trim off the 5' UTR so codon 1 (AA 1) starts exactly at the first base of the CDS
coding_seq = ref_seq[cds_start - 1:]

# divide into groups of 3 (codons), now correctly in-frame with the CDS
groups = [coding_seq[i:i+3] for i in range(0, len(coding_seq), 3)]

# extract the information about the tiles
# find the section with tile number first
tile_header = "Tile Number"
mask2 = first_col.str.contains(tile_header, case=False, na=False)

# index for the tile numbers header
start_idx = df[mask2].index[0]

tile_numbers= []
tile_sequences = []
row = start_idx + 1 # index of row following that header

# for each following row after the Tile header, create a new unique string for the corresponding tile
while row < len(df):
    cell = df.iloc[row, 0]
    # stop the loop if a string instead of a num appears
    if pd.isna(cell) or not str(cell).strip().replace('.', '', 1).isdigit():
        break

    tile_numbers.append(cell)
    
    # get the tile starting group and end group
    tile_start = int(df.iloc[row, 1])
    tile_end = int(df.iloc[row, 2])

    selected_groups = groups[tile_start - 1:tile_end]
    tile_sequence = ''.join(selected_groups)
    # put the tiles ref sequence into tile_sequences
    tile_sequences.append(tile_sequence)    

    row += 1


# -------------------------------------------------------------------------------------------------- #

ref_dir = "./ref"
os.makedirs(ref_dir, exist_ok=True)

# tile_files maps tile_number (as string, matching AAT_WT.csv's Tile ID column
# once cast) -> bowtie2 index prefix for that tile's sequence
tile_files = {}
for tile_num, tile_seq in zip(tile_numbers, tile_sequences):
    tile_files[str(int(float(tile_num)))] = make_ref(
        name=f"tile_{tile_num}",
        ref_seq=tile_seq,
        ref_path=ref_dir
    )

sam_path = "./sam"
out_path = "./tile_fastqs"
os.makedirs(sam_path, exist_ok=True)
os.makedirs(out_path, exist_ok=True)

# -------------------------------------------------------------------------------------------------- #
r1_dir = sys.argv[2]
r2_dir = sys.argv[3]

# AAT_WT.csv is expected to live alongside the fastq.gz files
wt_csv_path = os.path.join(r1_dir, "AAT_WT.csv")
if not os.path.exists(wt_csv_path):
    raise FileNotFoundError(
        f"Could not find AAT_WT.csv in {r1_dir}. It must sit in the same "
        f"directory as the R1/R2 fastq.gz files."
    )

wt_df = pd.read_csv(wt_csv_path)

required_cols = ["Sample ID", "Tile ID", "Tile ID.1"]
for c in required_cols:
    if c not in wt_df.columns:
        raise ValueError(f"Expected column '{c}' not found in AAT_WT.csv. Columns are: {list(wt_df.columns)}")

offset = len(wt_df)  # number of rows -> used to renumber the "second tile" block
print(f"Loaded {len(wt_df)} rows from {wt_csv_path}. Using OFFSET={offset} for second-tile numbering.")

# Build a lookup: physical sample number -> list of (tile_num_str, final_sample_num)
sample_tile_map = {}
for _, wt_row in wt_df.iterrows():
    phys_num = parse_sample_num(wt_row["Sample ID"])
    if phys_num is None:
        continue

    tile1 = wt_row["Tile ID"]
    tile2 = wt_row["Tile ID.1"]

    entries = []
    if pd.notna(tile1):
        entries.append((str(int(tile1)), phys_num))  # primary keeps same number
    if pd.notna(tile2):
        entries.append((str(int(tile2)), phys_num + offset))  # second tile renumbered

    sample_tile_map[phys_num] = entries

# -------------------------------------------------------------------------------------------------- #

fastq_exts = (".fastq", ".fastq.gz", ".fq", ".fq.gz")
r1_files = [f for f in os.listdir(r1_dir) if f.endswith(fastq_exts) and "R1" in f]
r2_files = [f for f in os.listdir(r2_dir) if f.endswith(fastq_exts) and "R2" in f] 

r2_lookup = {f.replace("R2", "R1"): f for f in r2_files}
 
# Pair up every R1 file with its corresponding R2 file
sample_pairs = []
for r1_file in r1_files:
    if r1_file not in r2_lookup:
        raise ValueError(f"No matching R2 file found for R1 file: {r1_file}")
    r2_file = r2_lookup[r1_file]
    sample_pairs.append((r1_file, r2_file))

# regex to pull the physical sample number and the R1/R2 + trailing suffix
# apart, e.g. "100_S100_R1_001.fastq.gz" -> num="100", suffix="_001.fastq.gz"
name_re = re.compile(r"^(\d+)_S\d+_R[12](.*)$")

n_processed = 0
n_skipped = 0

for r1_file, r2_file in sample_pairs:
    r1_path = os.path.join(r1_dir, r1_file)
    r2_path = os.path.join(r2_dir, r2_file)

    m = name_re.match(r1_file)
    if not m:
        print(f"  [SKIP] could not parse physical sample number from '{r1_file}'")
        n_skipped += 1
        continue

    phys_num = int(m.group(1))
    suffix = m.group(2)  # e.g. "_001.fastq.gz"

    tile_entries = sample_tile_map.get(phys_num)
    if not tile_entries:
        # this physical sample isn't in AAT_WT.csv (e.g. belongs to another plate)
        print(f"  [SKIP] physical sample {phys_num} not found in AAT_WT.csv")
        n_skipped += 1
        continue

    for tile_num_str, final_num in tile_entries:
        ref = tile_files.get(tile_num_str)
        if ref is None:
            print(f"  [SKIP] tile {tile_num_str} (for physical sample {phys_num}) not found in AAT.csv tile references")
            continue

        tag = f"sample{phys_num}_tile{tile_num_str}"
        r1_sam, r2_sam = align_reads(ref, r1_path, r2_path, sam_path, tag)

        r1_ids = mapped_read_ids(r1_sam)
        r2_ids = mapped_read_ids(r2_sam)

        # Require BOTH mates to individually pass the identity threshold, and
        # write that SAME id set to both R1 and R2 outputs. Filtering each
        # side independently (as before) can leave R1 and R2 with different
        # subsets of read IDs, which breaks mate-pairing for downstream tools
        # like TileSeqMut ("Read pair IDs did not map").
        paired_ids = r1_ids & r2_ids

        r1_out_name = f"{final_num}_S{final_num}_R1{suffix}"
        r2_out_name = f"{final_num}_S{final_num}_R2{suffix}"

        n_written = sync_and_write_pairs(
            r1_path, r2_path, paired_ids,
            os.path.join(out_path, r1_out_name),
            os.path.join(out_path, r2_out_name),
        )

        print(f"  physical sample {phys_num}, tile {tile_num_str}  ->  {r1_out_name} / {r2_out_name}  ({n_written} read pairs)")
        n_processed += 1

print(f"\nDone. Tile/sample combinations processed: {n_processed}, physical samples skipped: {n_skipped}")