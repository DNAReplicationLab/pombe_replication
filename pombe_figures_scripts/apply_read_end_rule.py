#!/usr/bin/env python3
"""
Read-end rule for genome-wide pauses, and the pause-count tracks made from the pauses that pass it.

The pause-detection pipeline writes one row per called pause to pause_detect/pauseList_processed, with four keep_ columns.
For the unique genome the manuscript uses one of them only: a pause is kept if it lies more than 5 kb from both alignment
ends of the molecule (column keep_if_pause_not_close_to_end). The two BrdU-density columns are not used for the unique
genome (they are used for the rDNA, see the Methods). This script applies that rule to the pipeline table of one dataset
and writes the pause list and the pause-count tracks read by the other scripts in this folder.

USAGE
  python apply_read_end_rule.py pauseList_processed reference_AW2224_assembly.fasta DATASET /path/to/output_dir
      DATASET   IDS_52, IDS_65 or IDS_126 (used in the output file names)

OUTPUT FILES (written to output_dir; <ds> = DATASET)
  pauses-<ds>-R9-AW2224_assembly.tsv                       the rows of pauseList_processed that pass the rule, all columns.
                                                           The two density keep_ columns are set to True and the
                                                           pipeline's values are kept in two pipeline_keep_ columns.
  count_pauses_500bpwindow-<ds>-R9-AW2224_assembly.bedgraph   pauses per 500 bp window
  count_pauses_10kbwindow-<ds>-R9-AW2224_assembly.bedgraph    pauses per 10 kb window
  count_left_pauses-<ds>-R9-AW2224_assembly.bedgraph          pauses on leftward-moving forks per 500 bp window
  count_right_pauses-<ds>-R9-AW2224_assembly.bedgraph         pauses on rightward-moving forks per 500 bp window

DEFINITIONS
  window          a pause at pauseSite is counted in window pauseSite // window size of its chromosome; the last window
                  of a chromosome ends at the chromosome end. Tracks name the chromosomes chr1, chr2, chr3 (as the
                  pipeline's tracks do); the pause list keeps chrI, chrII, chrIII. The mitochondrial genome is left out.
  fork direction  the L or R in the pause name (detectIndex: <read>_<contig>_<start>_<end>_<fwd|rev>_<L|R>_<left>_<right>),
                  which is the direction of the drop in BrdU fraction at the pause.

REQUIREMENTS  python >= 3.9, numpy, pandas
"""
import sys, os
import numpy as np, pandas as pd
if len(sys.argv) != 5: sys.exit(__doc__)
PLP, FASTA, DS, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].rstrip("/") + "/"; os.makedirs(OUT, exist_ok=True)
CHROMS = {"chrI": "chr1", "chrII": "chr2", "chrIII": "chr3"}
DENSITY = ["keep_min_300T_sliding_window_along_fork_gt_0pt01", "keep_max_300T_sliding_window_along_fork_gt_0pt50"]

length = {}
for line in open(FASTA):
    if line.startswith(">"): name = line[1:].split()[0]; length[name] = 0
    else: length[name] += len(line.strip())

header = [l for l in open(PLP) if l.startswith("#")]
P = pd.read_csv(PLP, sep="\t", comment="#", dtype=str)
keep = P.keep_if_pause_not_close_to_end == "True"
K = P[keep].copy()
for c in DENSITY: K["pipeline_" + c] = K[c]; K[c] = "True"
with open(OUT + f"pauses-{DS}-R9-AW2224_assembly.tsv", "w") as fh:
    fh.writelines(header)
    fh.write("# read-end rule only: rows kept if keep_if_pause_not_close_to_end is True (pause more than 5 kb from both alignment ends); "
             "density rules not applied (their keep_ columns set True; pipeline values in pipeline_keep_* columns)\n")
    K.to_csv(fh, sep="\t", index=False)

site = K.pauseSite.astype(int).values; contig = K.contig.values
direction = K.detectIndex.str.extract(r"_(?:fwd|rev)_([LR])_\d+_\d+$")[0].values
assert pd.notna(direction).all(), "a pause name does not end in _<fwd|rev>_<L|R>_<left>_<right>"

def track(mask, win, name):
    n_total = 0
    with open(OUT + name, "w") as fh:
        for c, short in CHROMS.items():
            nwin = -(-length[c] // win); m = mask & (contig == c)
            counts = np.bincount(np.minimum(site[m] // win, nwin - 1), minlength=nwin); n_total += int(counts.sum())
            starts = np.arange(nwin) * win; ends = np.minimum(starts + win, length[c])
            fh.write("".join(f"{short} {s} {e} {v}\n" for s, e, v in zip(starts, ends, counts)))
    return n_total

allp = np.isin(contig, list(CHROMS))
n = track(allp, 500, f"count_pauses_500bpwindow-{DS}-R9-AW2224_assembly.bedgraph")
track(allp, 10000, f"count_pauses_10kbwindow-{DS}-R9-AW2224_assembly.bedgraph")
nl = track(allp & (direction == "L"), 500, f"count_left_pauses-{DS}-R9-AW2224_assembly.bedgraph")
nr = track(allp & (direction == "R"), 500, f"count_right_pauses-{DS}-R9-AW2224_assembly.bedgraph")
print(f"{DS}: {len(P):,} pauses called, {int(keep.sum()):,} more than 5 kb from both ends of the molecule; in the tracks: {n:,} ({nl:,} on leftward- and {nr:,} on rightward-moving forks)")
