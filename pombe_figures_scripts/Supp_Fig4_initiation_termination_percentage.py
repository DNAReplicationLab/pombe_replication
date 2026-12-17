#!/usr/bin/env python3
"""
Supplementary Figure S4: initiation and termination events as a percentage of fork coverage (dataset IDS_65).

USAGE
  python Supp_Fig4_initiation_termination_percentage.py /path/to/input_dir /path/to/output_dir

INPUT FILES (in input_dir; <ref> = ASM294v2 for panel A and AW2224_assembly for panels B and C)
  left_forks-IDS_65-R9-<ref>.bed, right_forks-IDS_65-R9-<ref>.bed, initiations-IDS_65-R9-<ref>.bed,
  terminations-IDS_65-R9-<ref>.bed          forkSense calls, one row per call
  The AW2224 files must be in the coordinates of reference_AW2224_assembly.fasta.

OUTPUT FILES (written to output_dir)
  Supp_Fig4.png, Supp_Fig4.svg, Supp_Fig4_values.tsv (the plotted values, one row per 2 kb window)

Calculation (as for the deposited percentage_*-IDS_65-R9-ASM294v2.bedgraph tracks): in each 2 kb window, fork coverage is
the mean number of leftward-moving forks per base, rounded to the nearest whole number, plus the same for rightward-moving
forks. The percentage is 100 x (number of initiation or termination site midpoints in the window) / fork coverage.
Midpoints are rounded half up, as in the pipeline's count tracks.

REQUIREMENTS  python >= 3.9, numpy, pandas, matplotlib
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) != 3: sys.exit(__doc__)
IN, OUT = [a.rstrip("/") + "/" for a in sys.argv[1:3]]; os.makedirs(OUT, exist_ok=True); OUTP = OUT + "Supp_Fig4"
WIN = 2000
PANELS = [  # key, title, reference, contig, x-axis label, window (bp), x ticks (kb), y-limit and ticks for initiation and termination
    ("A", "", "ASM294v2", "NC_003424.3", "Chromosome I (kb)", (820000, 920000), list(range(820, 921, 20)), (40, [0, 20, 40]), (20, [0, 10, 20])),
    ("B", "mating-type locus", "AW2224_assembly", "chrII", "Chromosome II (kb)", (2135000, 2195000), [2135, 2155, 2175, 2195], (20, [0, 10, 20]), (10, [0, 5, 10])),
    ("C1", "Centromere 1", "AW2224_assembly", "chrI", "Chromosome I (kb)", (3677000, 3877000), list(range(3677, 3878, 20)), (25, [0, 10, 20]), (20, [0, 10, 20])),
    ("C2", "Centromere 2", "AW2224_assembly", "chrII", "Chromosome II (kb)", (1564000, 1764000), list(range(1564, 1765, 20)), (25, [0, 10, 20]), (20, [0, 10, 20])),
    ("C3", "Centromere 3", "AW2224_assembly", "chrIII", "Chromosome III (kb)", (1001000, 1201000), list(range(1001, 1202, 20)), (25, [0, 10, 20]), (20, [0, 10, 20])),
]
# axes frames measured on the submitted figure (pixels on a 1378 x 1949 image of the A4 page): x0, x1, then (top, bottom) of the three rows
FRAMES = {"A": (123, 840, [(46, 134), (155, 243), (265, 352)]), "B": (121, 837, [(441, 524), (545, 629), (650, 733)]),
          "C1": (121, 837, [(847, 931), (952, 1036), (1056, 1140)]), "C2": (127, 835, [(1204, 1295), (1310, 1401), (1415, 1506)]),
          "C3": (127, 835, [(1571, 1662), (1676, 1767), (1782, 1873)])}
PW, PH = 1378.0, 1949.0
LETTERS = {"A": ("A", 10), "B": ("B", 407), "C1": ("C", 816)}   # panel letter and the pixel row of its top

def bed(kind, ref):
    return pd.read_csv(f"{IN}{kind}-IDS_65-R9-{ref}.bed", sep=r"\s+", header=None, comment="#", usecols=[0, 1, 2], names=["c", "s", "e"])

def mean_forks_per_base(kind, ref, contig, nwin):
    f = bed(kind, ref); f = f[f.c == contig]; n = nwin * WIN
    d = np.zeros(n + 1); np.add.at(d, np.clip(f.s.values, 0, n), 1); np.add.at(d, np.clip(f.e.values, 0, n), -1)
    return np.cumsum(d)[:n].reshape(nwin, WIN).mean(axis=1)

def midpoint_counts(kind, ref, contig, nwin):
    b = bed(kind, ref); b = b[b.c == contig]; mid = (b.s.values + b.e.values + 1) // 2
    return np.bincount(mid // WIN, minlength=nwin)[:nwin]

half_up = lambda x: np.floor(x + 0.5)
rows = []
mpl.rcParams.update({"font.family": "DejaVu Sans", "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "svg.fonttype": "path"})
fig = plt.figure(figsize=(210 / 25.4, 297 / 25.4))
for key, title, ref, contig, xlabel, (lo, hi), xt, (ilim, itick), (tlim, ttick) in PANELS:
    nwin = hi // WIN + 2
    cov = half_up(mean_forks_per_base("left_forks", ref, contig, nwin)) + half_up(mean_forks_per_base("right_forks", ref, contig, nwin))
    ini, ter = midpoint_counts("initiations", ref, contig, nwin), midpoint_counts("terminations", ref, contig, nwin)
    with np.errstate(divide="ignore", invalid="ignore"):
        pini, pter = np.where(cov > 0, 100 * ini / cov, 0.0), np.where(cov > 0, 100 * ter / cov, 0.0)
    w = np.arange(lo // WIN, -(-hi // WIN)); x = w * WIN / 1000
    for i in w:
        rows.append(dict(panel=key, locus=title or "chromosome I locus of Figure 2E", reference=ref, contig=contig, window_start=int(i * WIN), window_end=int((i + 1) * WIN),
                         fork_coverage=int(cov[i]), initiations=int(ini[i]), terminations=int(ter[i]), initiation_pct=round(float(pini[i]), 3), termination_pct=round(float(pter[i]), 3)))
    x0, x1, yy = FRAMES[key]
    assert pini[w].max() <= ilim and pter[w].max() <= tlim, (key, pini[w].max(), pter[w].max())
    spec = [(cov[w], "#ffd5d6", "DNAscent\nfork coverage", max(212.0, 1.06 * cov[w].max()), [0, 100, 200]),
            (pini[w], "#000000", "DNAscent\nInitiation %", ilim, itick), (pter[w], "#a9a9a9", "DNAscent\nTermination %", tlim, ttick)]
    for (top, bot), (v, col, ylab, ymax, yt) in zip(yy, spec):
        ax = fig.add_axes([x0 / PW, 1 - bot / PH, (x1 - x0) / PW, (bot - top) / PH])
        ax.bar(x, v, width=WIN / 1000, align="edge", color=col, linewidth=0)
        ax.set_xlim(lo / 1000, hi / 1000); ax.set_ylim(0, ymax); ax.set_yticks(yt); ax.tick_params(labelsize=5, pad=2)
        ax.set_ylabel(ylab, fontsize=5, labelpad=2)
        if (top, bot) == yy[-1]:
            ax.set_xticks(xt); ax.set_xlabel(xlabel, fontsize=9.5, labelpad=1)
        else:
            ax.set_xticks([])
        if (top, bot) == yy[0] and title:
            ax.text(1.0, 1.03, title, transform=ax.transAxes, ha="right", va="bottom", fontsize=9.5)
    if key in LETTERS:
        fig.text(5 / PW, 1 - LETTERS[key][1] / PH, LETTERS[key][0], fontsize=20, fontweight="bold", ha="left", va="top")
fig.savefig(OUTP + ".svg"); fig.savefig(OUTP + ".png", dpi=300)
pd.DataFrame(rows).to_csv(OUTP + "_values.tsv", sep="\t", index=False)
t = pd.DataFrame(rows)
print(t.groupby("panel").agg(windows=("fork_coverage", "size"), cov_min=("fork_coverage", "min"), cov_max=("fork_coverage", "max"), ini_max=("initiation_pct", "max"), ter_max=("termination_pct", "max")).to_string())
