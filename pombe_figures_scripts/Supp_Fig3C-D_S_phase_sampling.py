#!/usr/bin/env python3
"""
Supplementary Figure S3, panels C and D: the part of the replication programme sampled in each experiment.

  C  percentage of the pauses of each dataset (IDS_52, IDS_65, IDS_126) in each replication-time decile
  D  the same for the midpoints of initiation and termination sites (IDS_65 and IDS_126)

USAGE
  python Supp_Fig3C-D_S_phase_sampling.py /path/to/input_dir /path/to/output_dir

INPUT FILES (all in input_dir)
  reference_AW2224_assembly.fasta                                    chromosome lengths
  replication_time_s_pombe.bed                                       median replication time, 1 kb windows, ASM294v2 coordinates
  count_pauses_500bpwindow-IDS_52-R9-AW2224_assembly.bedgraph        pauses per 500 bp window
  count_pauses_500bpwindow-IDS_65-R9-AW2224_assembly.bedgraph
  count_pauses_500bpwindow-IDS_126-R9-AW2224_assembly.bedgraph
  initiations-IDS_65-R9-AW2224_assembly.bed                          forkSense initiation sites (one row per site)
  terminations-IDS_65-R9-AW2224_assembly.bed                         forkSense termination sites
  initiations-IDS_126-R9-AW2224_assembly.bed
  terminations-IDS_126-R9-AW2224_assembly.bed
  left_forks-IDS_126-R9-AW2224_assembly.bed                          the next four files are used only to transfer
  right_forks-IDS_126-R9-AW2224_assembly.bed                         replication time from ASM294v2 to the AW2224
  left_forks-IDS_126-R9-ASM294v2.bed                                 assembly (same reads aligned to both references)
  right_forks-IDS_126-R9-ASM294v2.bed

OUTPUT FILES (written to output_dir)
  Supp_Fig3C-D.png, Supp_Fig3C-D.svg
  Supp_Fig3C-D_replication_time_deciles.tsv     per dataset and feature: n, percentage in each decile, ratio of the
                                                earliest to the latest fifth of the genome
  Supp_Fig3C-D_windows_with_replication_time.tsv  replication time and decile assigned to every 500 bp window

METHODS
  coordinate transfer  reads carrying a fork in IDS_126 were aligned to both references, so the alignment start of a
                       read in each gives the offset between the assemblies. Offsets are summarised per 2 kb of the
                       AW2224 assembly (median of at least 5 reads; bins whose median absolute deviation exceeds
                       200 bp are discarded) and interpolated over at most 20 neighbouring 500 bp windows.
  deciles              windows are ranked by replication time WITHIN EACH CHROMOSOME and divided into deciles
                       (decile 1 = earliest), because the replication-time profile has chromosome-specific offsets.

All AW2224 input files must be in the coordinates of reference_AW2224_assembly.fasta.
  The pause tracks and pause lists must hold the pauses used in the manuscript: pauses more than 5 kb from both ends of
  the molecule (read-end rule; made from the pipeline's pauseList_processed tables by apply_read_end_rule.py).
REQUIREMENTS  python >= 3.9, numpy, pandas, matplotlib
"""
import sys, os, warnings
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
if len(sys.argv) != 3: sys.exit(__doc__)
B = sys.argv[1].rstrip("/") + "/"; OUT = sys.argv[2].rstrip("/") + "/"; os.makedirs(OUT, exist_ok=True)
CH = ["chrI", "chrII", "chrIII"]; SHORT = {"chrI": "chr1", "chrII": "chr2", "chrIII": "chr3"}   # the bedgraph tracks name the chromosomes chr1-chr3
DS = ["IDS_52", "IDS_65", "IDS_126"]; DS_EVENTS = ["IDS_65", "IDS_126"]
ACC = {"NC_003424.3": "chrI", "NC_003423.3": "chrII", "NC_003421.2": "chrIII"}                  # ASM294v2 sequence names

# ------------------------------------------------------------------ 1. pause counts per 500 bp window
L = {}; nm = None
for line in open(B + "reference_AW2224_assembly.fasta"):
    if line[0] == ">": nm = line[1:].split()[0]; L[nm] = 0
    else: L[nm] += len(line.strip())
raw = {d: pd.read_csv(B + f"count_pauses_500bpwindow-{d}-R9-AW2224_assembly.bedgraph", sep=r"\s+", header=None, names=["c", "s", "e", "n"]) for d in DS}
P = {d: {ch: raw[d].n[raw[d].c == SHORT[ch]].values.astype(float) for ch in CH} for d in DS}
NW = {c: len(P["IDS_52"][c]) for c in CH}; bounds = np.cumsum([0] + [NW[c] for c in CH])
allc = {d: np.concatenate([P[d][c] for c in CH]) for d in DS}

# ------------------------------------------------------------------ 2. initiation and termination midpoints per 500 bp window
cols = ["c", "s", "e", "rid", "c2", "rs", "re", "strand"]
def load_bed(kind, d, asm="AW2224_assembly"): return pd.read_csv(B + f"{kind}-{d}-R9-{asm}.bed", sep=r"\s+", header=None, names=cols)
EV = {}
for d in DS_EVENTS:
    for kind in ["initiations", "terminations"]:
        g0 = load_bed(kind, d); EV[(d, kind)] = {}
        for ch in CH:
            g = g0[g0.c == ch]; mid = ((g.s + g.e) // 2).values
            EV[(d, kind)][ch] = np.bincount(np.clip(mid // 500, 0, NW[ch] - 1), minlength=NW[ch]).astype(float)

# ------------------------------------------------------------------ 3. replication time on the AW2224 grid
rt = pd.read_csv(B + "replication_time_s_pombe.bed", sep="\t", header=None, names=["c", "s", "e", "id", "t"]); rt["ch"] = rt.c.map(ACC)
def _rt_grid(g):   # 1 kb grid indexed by window start // 1000; the file lacks 14 windows, which stay NaN (a lookup by row number would shift every later window)
    a = np.full(int(g.s.max()) // 1000 + 1, np.nan); a[(g.s.values // 1000).astype(int)] = g.t.values; return a
RTASM = {ch: _rt_grid(g) for ch, g in rt.dropna(subset=["ch"]).groupby("ch")}
def anchors(d):
    aw = pd.concat([load_bed("left_forks", d), load_bed("right_forks", d)]).drop_duplicates("rid")[["rid", "c", "rs"]]
    am = pd.concat([load_bed("left_forks", d, "ASM294v2"), load_bed("right_forks", d, "ASM294v2")]).drop_duplicates("rid")[["rid", "c", "rs"]]; am["c"] = am.c.map(ACC)
    m = aw.merge(am, on="rid", suffixes=("_aw", "_asm")); return m[m.c_aw == m.c_asm]
M = anchors("IDS_126"); M["off"] = M.rs_asm - M.rs_aw
RTAW = {}
for ch in CH:
    g = M[M.c_aw == ch]; b_ = (g.rs_aw // 2000).values; so = pd.Series(g.off.values)
    med, cnt, mad = so.groupby(b_).median(), so.groupby(b_).size(), so.groupby(b_).apply(lambda x: np.median(np.abs(x - np.median(x))))
    wmid = np.arange(NW[ch]) * 500 + 250; offs = pd.Series(wmid // 2000).map(med[(cnt >= 5) & (mad <= 200)]).interpolate(limit=20, limit_direction="both").values
    asm = wmid + offs; t = np.full(NW[ch], np.nan); v_ = np.isfinite(asm); idx = (asm[v_] // 1000).astype(int); good = (idx >= 0) & (idx < len(RTASM[ch]))
    tt = np.full(v_.sum(), np.nan); tt[good] = RTASM[ch][idx[good]]; t[v_] = tt; RTAW[ch] = t
T = np.concatenate([RTAW[c] for c in CH]); valid = np.isfinite(T)
print(f"500 bp windows assigned a replication time: {100 * valid.mean():.1f}%")
decW = np.full(len(T), -1)
for i, c in enumerate(CH):
    t = RTAW[c]; v_ = np.isfinite(t); r = np.full(len(t), -1); e = np.quantile(t[v_], np.linspace(0, 1, 11)); r[v_] = np.clip(np.searchsorted(e, t[v_], side="right") - 1, 0, 9); decW[bounds[i]:bounds[i + 1]] = r
vv = valid & (decW >= 0)
pd.DataFrame({"chrom": np.concatenate([[c] * NW[c] for c in CH]), "start": np.concatenate([np.arange(NW[c]) * 500 for c in CH]),
              "replication_time_min": T, "decile": np.where(vv, decW + 1, 0)}).to_csv(OUT + "Supp_Fig3C-D_windows_with_replication_time.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 4. share of pauses, initiations and terminations per decile
def by_dec(x): return np.array([x[vv & (decW == i)].sum() for i in range(10)])
C = {(d, "pauses"): by_dec(allc[d]) for d in DS}
for d in DS_EVENTS:
    for kind in ["initiations", "terminations"]: C[(d, kind)] = by_dec(np.concatenate([EV[(d, kind)][c] for c in CH]))
rows = []
for (d, f), c in C.items():
    sh = 100 * c / c.sum(); row = {"dataset": d, "feature": f, "n": float(c.sum())}; row.update({f"decile_{i + 1}_pct": round(sh[i], 2) for i in range(10)})
    row["earliest_fifth_over_latest_fifth"] = c[:2].sum() / c[-2:].sum(); row["pct_in_early_half"] = 100 * c[:5].sum() / c.sum()
    rows.append(row)
S = pd.DataFrame(rows); S.to_csv(OUT + "Supp_Fig3C-D_replication_time_deciles.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(S[["dataset", "feature", "n", "earliest_fifth_over_latest_fifth", "pct_in_early_half"]].to_string(index=False, float_format=lambda v: f"{v:.2f}"))

# ------------------------------------------------------------------ 5. figure (panels C and D)
COL = {"IDS_52": "#1b4f8f", "IDS_65": "#56a3d9", "IDS_126": "#d9661a"}; TXT = dict(COL, IDS_65="#2f86c4")
PX = 1 / 96; W = 793.7008                                                               # A4 width in SVG user units (1/96 in)
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none", "savefig.bbox": "standard", "lines.linewidth": 1.2})
def dec(d, f): r = S[(S.dataset == d) & (S.feature == f)].iloc[0]; return np.array([r[f"decile_{i}_pct"] for i in range(1, 11)])
H3 = 300.0; fig = plt.figure(figsize=(W * PX, H3 * PX)); xd = np.arange(1, 11)
ax = fig.add_axes([78 / W, 0.20, 318 / W, 0.66]); ax.axhline(10, color="0.6", lw=0.6, ls="--")
for d in DS: ax.plot(xd, dec(d, "pauses"), "-o", color=COL[d], ms=3.2, label=d)
ax.set_xticks(xd); ax.set_ylim(4, 16); ax.set_yticks([4, 6, 8, 10, 12, 14]); ax.set_xlabel("Replication-time decile (1 = earliest)"); ax.set_ylabel("Pauses (% of dataset)")
lg = ax.legend(loc="lower left", frameon=False, fontsize=7.5, handlelength=1.6, labelspacing=0.3)
for t_, d in zip(lg.get_texts(), DS): t_.set_color(TXT[d])
ax2 = fig.add_axes([532 / W, 0.20, 228 / W, 0.66]); ax2.axhline(10, color="0.6", lw=0.6, ls="--")
for d in DS_EVENTS:
    ax2.plot(xd, dec(d, "initiations"), "-o", color=COL[d], ms=3.2); ax2.plot(xd, dec(d, "terminations"), "--s", color=COL[d], ms=2.8, lw=1.0, mfc="white")
ax2.set_xticks(xd); ax2.set_ylim(4, 16); ax2.set_yticks([4, 6, 8, 10, 12, 14]); ax2.set_xlabel("Replication-time decile (1 = earliest)"); ax2.set_ylabel("Events (% of dataset)")
ax2.plot([4.6, 5.7], [14.3, 14.3], "-o", color="0.25", ms=3.2); ax2.text(6.0, 14.3, "Initiations", fontsize=7.5, va="center"); ax2.plot([4.6, 5.7], [13.2, 13.2], "--s", color="0.25", ms=2.8, lw=1.0, mfc="white"); ax2.text(6.0, 13.2, "Terminations", fontsize=7.5, va="center")
ax2.text(1.0, 5.7, "IDS_65", color=TXT["IDS_65"], fontsize=7.5, va="center"); ax2.text(1.0, 4.7, "IDS_126", color=TXT["IDS_126"], fontsize=7.5, va="center")
for s_, x_ in [("C", 7.661201), ("D", 462.39203)]: fig.text(x_ / W, 0.985, s_, fontsize=27 * 0.75, fontweight="bold", ha="left", va="top")
fig.savefig(OUT + "Supp_Fig3C-D.svg"); fig.savefig(OUT + "Supp_Fig3C-D.png", dpi=300); plt.close(fig)
print("wrote figure and tables to", OUT)
