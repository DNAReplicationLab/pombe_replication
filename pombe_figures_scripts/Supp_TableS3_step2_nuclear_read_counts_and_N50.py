#!/usr/bin/env python3
"""
Supplementary Table S3: DNAscent metrics of the main datasets (IDS_52, IDS_65, IDS_126), nuclear reads only.

  Table S3A  number and percentage of nuclear aligned reads that are BrdU-positive, carry at least one fork,
             initiation or termination call, carry a fork on a read of at least 30 kb, or carry a pause call
  Table S3B  N50 of aligned read length for nuclear aligned reads, for BrdU-positive reads and for reads with at
             least one fork, initiation or termination call

Run after Supp_TableS3_step1_read_table_from_modbam.sh, with the same output_dir.

USAGE
  python Supp_TableS3_step2_nuclear_read_counts_and_N50.py /path/to/input_dir /path/to/output_dir

INPUT FILES (<ds> = IDS_52, IDS_65 and IDS_126)
  in output_dir (written by step 1 from <ds>-R9-ASM294v2.mod.bam)
    read_table-<ds>-R9-ASM294v2.tsv.gz             one row per aligned read: read_id, reference sequence, start,
                                                   mapping quality, read length
  in input_dir
    brdU_positive_read_ids-<ds>-R9-ASM294v2.txt    read ids with a mean BrdU fraction >= 0.05 (one per line; the
                                                   brdU_read_ids.txt list written by the DNAscent pipeline)
    left_forks-<ds>-R9-ASM294v2.bed                forkSense calls, one row per call; column 4 = read id
    right_forks-<ds>-R9-ASM294v2.bed
    initiations-<ds>-R9-ASM294v2.bed
    terminations-<ds>-R9-ASM294v2.bed
    pauses-<ds>-R9-AW2224_assembly.tsv             one row per pause more than 5 kb from both ends of the molecule
                                                   (written by apply_read_end_rule.py); columns used: contig, read_id

OUTPUT FILES (written to output_dir)
  Supp_TableS3A_nuclear_read_counts.tsv            rows as in Table S3A; for each dataset the number of reads and
                                                   the percentage of nuclear aligned reads
  Supp_TableS3B_N50.tsv                            rows as in Table S3B; N50 of aligned read length in kb

DEFINITIONS
  nuclear       reads aligned to chromosomes I-III of ASM294v2 (NC_003424.3, NC_003423.3, NC_003421.2); reads
                aligned to the mitochondrial genome (NC_001326.1) are excluded from every row
  read length   length of the read sequence in the mod.bam, which in these files equals the aligned length
  pause calls   pauses were called on reads aligned to the AW2224 assembly; reads are matched by read id
  N50           the length such that reads of that length or longer contain half of the summed length

REQUIREMENTS  python >= 3.9, numpy, pandas
"""
import sys, os
import numpy as np, pandas as pd
if len(sys.argv) != 3: sys.exit(__doc__)
IN = sys.argv[1].rstrip("/") + "/"; OUT = sys.argv[2].rstrip("/") + "/"
DS = ["IDS_52", "IDS_65", "IDS_126"]
NUCLEAR = {"NC_003424.3": "chrI", "NC_003423.3": "chrII", "NC_003421.2": "chrIII"}        # ASM294v2 sequence names
NUCLEAR_AW2224 = {"chrI", "chrII", "chrIII"}
COLS = ["chrom", "start", "end", "read", "chrom2", "rstart", "rend", "strand"]

def n50(x):
    x = np.sort(np.asarray(x))[::-1]; c = np.cumsum(x); return x[np.searchsorted(c, c[-1] / 2)]
def bed(kind, ds): return pd.read_csv(IN + f"{kind}-{ds}-R9-ASM294v2.bed", sep=r"\s+", header=None, names=COLS)

A, Bt = {}, {}
for ds in DS:
    M = pd.read_csv(OUT + f"read_table-{ds}-R9-ASM294v2.tsv.gz", sep="\t", header=None, names=["read", "contig", "pos", "mapq", "rlen"])
    assert M.read.is_unique, "a read appears more than once in the read table"
    n_all = len(M); M = M[M.contig.isin(NUCLEAR)].copy()
    brdu = set(l.strip() for l in open(IN + f"brdU_positive_read_ids-{ds}-R9-ASM294v2.txt") if l.strip())
    fk = pd.concat([bed("left_forks", ds), bed("right_forks", ds)]); fk = fk[fk.chrom.isin(NUCLEAR)]
    M["brdu"] = M.read.isin(brdu); M["fork"] = M.read.isin(set(fk.read))
    M["ini"] = M.read.isin(set(bed("initiations", ds).read)); M["ter"] = M.read.isin(set(bed("terminations", ds).read))
    p = pd.read_csv(IN + f"pauses-{ds}-R9-AW2224_assembly.tsv", sep="\t", comment="#"); p = p[p.contig.isin(NUCLEAR_AW2224)]
    M["pause"] = M.read.isin(set(p.read_id))
    print(f"{ds}: {n_all:,} aligned reads, {n_all - len(M):,} mitochondrial reads excluded; reads with a pause call found among nuclear reads: {int(M.pause.sum()):,} of {p.read_id.nunique():,}")
    tot = len(M)
    A[ds] = {"Aligned": tot, "BrdU-positive (mean >=0.05)": int(M.brdu.sum()), ">=1 fork call": int(M.fork.sum()), ">=1 initiation": int(M.ini.sum()),
             ">=1 termination": int(M.ter.sum()), ">=1 fork on a read >=30 kb": int((M.fork & (M.rlen >= 30000)).sum()), ">=1 pause call": int(p.read_id.nunique())}
    Bt[ds] = {"Nuclear aligned": n50(M.rlen) / 1e3, "BrdU-positive reads": n50(M[M.brdu].rlen) / 1e3, "Reads with >=1 fork": n50(M[M.fork].rlen) / 1e3,
              "Reads with >=1 initiation": n50(M[M.ini].rlen) / 1e3, "Reads with >=1 termination": n50(M[M.ter].rlen) / 1e3}

rows = []
for k in A[DS[0]]:
    row = {"Nuclear reads": k}
    for ds in DS: row[f"{ds}-R9 reads"] = A[ds][k]; row[f"{ds}-R9 % of nuclear aligned"] = round(100 * A[ds][k] / A[ds]["Aligned"], 1)
    rows.append(row)
TA = pd.DataFrame(rows); TA.to_csv(OUT + "Supp_TableS3A_nuclear_read_counts.tsv", sep="\t", index=False)
TB = pd.DataFrame([{"Sequencing dataset": k, **{f"{ds}-R9 N50 (kb)": round(float(Bt[ds][k]), 1) for ds in DS}} for k in Bt[DS[0]]])
TB.to_csv(OUT + "Supp_TableS3B_N50.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(TA.to_string(index=False)); print(); print(TB.to_string(index=False))
print("wrote tables to", OUT)
