#!/usr/bin/env python3
"""
Supplementary Figure S7 (panels A-E): concordance of pause sites between datasets and frequency of fork pausing at MPS1.

Run after Supp_Fig7A-B_pause_concordance.py and Supp_Fig7D-E_MPS1_pause_frequency.py, with the same output_dir.

USAGE
  python Supp_Fig7_plot.py /path/to/input_dir /path/to/output_dir

INPUT FILES
  in output_dir (written by the two scripts named above)
    Supp_Fig7A_pairwise_concordance.tsv          panel A, solid lines and shaded bands
    Supp_Fig7A_equal_depth_concordance.tsv       panel A, dashed line and grey band
    Supp_Fig7B_enriched_loci.tsv                 panel B
    Supp_Fig7D-E_MPS1_pause_frequency.tsv        panels D and E (rows 'reads tested by the pipeline (>=30 kb)')
  in input_dir
    count_pauses_500bpwindow-IDS_52-R9-AW2224_assembly.bedgraph      panel C, pauses per 500 bp window
    count_pauses_500bpwindow-IDS_65-R9-AW2224_assembly.bedgraph
    count_pauses_500bpwindow-IDS_126-R9-AW2224_assembly.bedgraph
    annotation_mating-type_locus_AW2224_assembly.bed                 panel C, positions of RTS1, mat1 and MPS1

OUTPUT FILES (written to output_dir)
  Supp_Fig7.svg, Supp_Fig7.png

NOTE ON PANEL B
  The gene and feature names listed to the right of each enriched locus (GENE_NAMES below) were assigned by hand from
  the NCBI RefSeq annotation of ASM294v2 (GCF_000002945.1) after transferring gene coordinates to the AW2224 assembly,
  and from the annotation_*_AW2224_assembly.bed files. They are not recomputed here: a locus that is not in GENE_NAMES
  is drawn without a name and reported on the screen.

REQUIREMENTS  python >= 3.9, numpy, pandas, matplotlib (Arial is used if installed)
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
if len(sys.argv) != 3: sys.exit(__doc__)
B = sys.argv[1].rstrip("/") + "/"; OUT = sys.argv[2].rstrip("/") + "/"
FULL = pd.read_csv(OUT + "Supp_Fig7A_pairwise_concordance.tsv", sep="\t")
SUMM = pd.read_csv(OUT + "Supp_Fig7A_equal_depth_concordance.tsv", sep="\t"); REP = pd.read_csv(OUT + "Supp_Fig7B_enriched_loci.tsv", sep="\t")
DS = ["IDS_52", "IDS_65", "IDS_126"]; COL = {"IDS_52": "#1b4f8f", "IDS_65": "#56a3d9", "IDS_126": "#d9661a"}; TXT = dict(COL, IDS_65="#2f86c4")
PAIRS = [("IDS_52", "IDS_65"), ("IDS_65", "IDS_126"), ("IDS_52", "IDS_126")]; PCOL = {PAIRS[0]: "#1b4f8f", PAIRS[1]: "#d9661a", PAIRS[2]: "#e8a868"}
PX = 1 / 96; W = 793.7008                       # A4 width in SVG user units (1/96 in)
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none", "savefig.bbox": "standard", "lines.linewidth": 1.2})

Pc = {}
for d in DS:
    t = pd.read_csv(B + f"count_pauses_500bpwindow-{d}-R9-AW2224_assembly.bedgraph", sep=r"\s+", header=None, names=["c", "s", "e", "n"]); Pc[d] = t.n[t.c == "chr2"].values.astype(float)
mat = pd.read_csv(B + "annotation_mating-type_locus_AW2224_assembly.bed", sep="\t"); mat.columns = [c.strip() for c in mat.columns]; mat["feature_name"] = mat.feature_name.str.strip()
def span(sel): g = mat[sel]; return int(g.start.min()), int(g.end.max())
RTS1, MAT1, MPS1 = span(mat.feature_name == "RTS1"), span(mat.feature_name.str.startswith("mat1-")), span(mat.feature_name == "MPS1")
# names shown next to each enriched locus: (text, italic)
GENE_NAMES = {"chrII:2,162,000-2,163,500": [("MPS1,", 0), ("mat1", 1)], "chrII:2,162,500-2,164,000": [("MPS1,", 0), ("mat1", 1)], "chrII:2,505,000-2,506,500": [("fnx1, glo1", 1)], "chrI:3,772,500-3,774,000": [("centromere 1: imr, tRNA-Glu", 0)], "chrI:3,996,500-3,998,000": [("pfl2", 1)],
              "chrIII:830,500-832,000": [("sec59, prp28", 1)], "chrI:1,656,500-1,658,000": [("msc1", 1)], "chrI:2,709,000-2,710,500": [("pmc1", 1)],
              "chrII:2,959,500-2,961,000": [("intergenic,", 0), ("SPBP4H10.14c–aco2", 1)], "chrII:3,997,000-3,998,500": [("tRNA-Asp,", 0), ("thi2", 1)],
              "chrIII:162,000-163,500": [("fft2, vma21", 1)], "chrIII:1,955,000-1,956,500": [("SPCC74.04", 1)], "chrII:1,662,000-1,663,500": [("centromere 2: imr, cnt", 0)], "chrI:4,859,500-4,861,000": [("fta1,", 1), ("mpd2", 1)], "chrI:3,991,500-3,993,000": [("SPAPB18E9.04c", 1)], "chrII:1,640,500-1,642,000": [("centromere 2: flanking tRNA genes", 0)],
              # loci named for earlier versions of the pause lists are kept, so that the script also labels them if they reappear
              "chrI:5,160,000-5,161,500": [("SPAC26F1.11", 1)], "chrII:1,641,000-1,642,500": [("centromere 2: flanking tRNA genes", 0)], "chrIII:1,080,000-1,081,500": [("centromere 3: imr, tRNA genes", 0)]}
for l in REP.locus:
    if l not in GENE_NAMES: print(f"NOTE: enriched locus {l} has no entry in GENE_NAMES and is drawn without a name")
H = 1122.5197; fig = plt.figure(figsize=(W * PX, H * PX)); rend = fig.canvas.get_renderer()
def axpx(x0, y0, x1, y1): return fig.add_axes([x0 / W, 1 - y1 / H, (x1 - x0) / W, (y1 - y0) / H])
def letter(s, x, y): fig.text(x / W, 1 - y / H, s, fontsize=27 * 0.75, fontweight="bold", ha="left", va="baseline")

# ------------------------------------------------------------------ A: concordance against window size
letter("A", 7.661201, 30.6705); ax = axpx(66, 52, 318, 272)
Wn = SUMM[SUMM.type == "within"]; w52 = Wn[Wn.a == "IDS_52"].sort_values("window_kb"); w65 = Wn[Wn.a == "IDS_65"].sort_values("window_kb")
bt = SUMM[(SUMM.type == "between") & (SUMM.a == "IDS_52") & (SUMM.b == "IDS_65")].sort_values("window_kb")
ax.fill_between(bt.window_kb, w65.spearman.values, w52.spearman.values, color="0.82", lw=0); ax.plot(bt.window_kb, bt.spearman.values, "--", color="k", lw=1.1)
for pr in PAIRS:
    gg = FULL[(FULL.dataset_a == pr[0]) & (FULL.dataset_b == pr[1])].sort_values("window_kb")
    ax.fill_between(gg.window_kb, gg.ci_lo, gg.ci_hi, color=PCOL[pr], alpha=0.18, lw=0); ax.plot(gg.window_kb, gg.spearman, "-o", color=PCOL[pr], ms=3.2, lw=1.3)
ax.axhline(0, color="0.6", lw=0.6, ls="--", zorder=0); ax.set_xscale("log"); ax.set_xticks([0.5, 1.5, 5, 10, 25, 50, 100]); ax.set_xticklabels(["0.5", "1.5", "5", "10", "25", "50", "100"]); ax.minorticks_off()
ax.set_ylim(-0.36, 0.92); ax.set_xlim(0.4, 130); ax.set_xlabel("Window size (kb)"); ax.set_ylabel("Spearman's ρ of pause counts")
ax.text(0.45, 0.86, "IDS_52 vs IDS_65", color=PCOL[PAIRS[0]], fontsize=7.5, va="center"); ax.text(0.45, 0.78, "IDS_52 vs IDS_65, equal depth", color="k", fontsize=7.5, va="center")
ax.text(0.45, 0.70, "Within one dataset, equal depth", color="0.45", fontsize=7.5, va="center")
ax.text(120, 0.19, "IDS_65 vs IDS_126", color=PCOL[PAIRS[1]], fontsize=7.5, va="center", ha="right"); ax.text(0.45, -0.24, "IDS_52 vs IDS_126", color="#b9772f", fontsize=7.5, va="center")

# ------------------------------------------------------------------ B: enriched loci
letter("B", 350.0, 30.6705); x0, cw, y0, rh = 517, 34, 62, 20.5; n = len(REP); ax = axpx(x0, y0, x0 + 3 * cw, y0 + n * rh)
fold = np.array([[r[f"{d}_n"] / r[f"{d}_expected"] for d in DS] for _, r in REP.iterrows()]); sig = np.array([[bool(r[f"{d}_significant"]) for d in DS] for _, r in REP.iterrows()])
cmap = mpl.colors.LinearSegmentedColormap.from_list("w2p", ["#ffffff", "#d9d2e9", "#6a51a3"]); imh = ax.imshow(np.log2(np.maximum(fold, 1)), cmap=cmap, norm=mpl.colors.Normalize(0, np.log2(20)), aspect="auto")
for i in range(n):
    for j, d in enumerate(DS):
        ax.text(j, i, str(REP.loc[i, f"{d}_n"]), ha="center", va="center", fontsize=7.5, color="white" if np.log2(max(fold[i, j], 1)) > 3.3 else "k", fontweight="bold" if sig[i, j] else "normal")
        if sig[i, j]: ax.add_patch(mpl.patches.Rectangle((j - 0.46, i - 0.44), 0.92, 0.88, fill=False, ec="k", lw=0.9))
    xx = 2.62
    for txt, it in GENE_NAMES.get(REP.loc[i, "locus"], []):
        t = ax.text(xx, i, txt, va="center", ha="left", fontsize=7, fontstyle="italic" if it else "normal", color="0.1"); xx = ax.transData.inverted().transform((t.get_window_extent(rend).x1, 0))[0] + 0.07
ax.set_yticks(range(n)); ax.set_yticklabels([l.replace("-", "–") for l in REP.locus], fontsize=7); ax.set_xticks(range(3)); ax.set_xticklabels(DS, fontsize=7, rotation=90); ax.xaxis.tick_top(); ax.tick_params(length=0, pad=2)
for t_, d in zip(ax.get_xticklabels(), DS): t_.set_color(TXT[d])
for s_ in ax.spines.values(): s_.set_visible(False)
k3, k2 = int((REP.n_datasets == 3).sum()), int((REP.n_datasets == 2).sum()); ax.axhline(k3 - 0.5, color="0.3", lw=0.6); ax.axhline(k3 + k2 - 0.5, color="0.3", lw=0.6)
cax = axpx(x0, y0 + n * rh + 12, x0 + 3 * cw, y0 + n * rh + 18); cb = fig.colorbar(imh, cax=cax, orientation="horizontal"); cb.set_ticks(np.log2([1, 5, 20])); cb.set_ticklabels(["1", "5", "≥20"])
cb.ax.tick_params(labelsize=6.5, length=2, pad=1.5); cb.outline.set_linewidth(0.5); cb.set_label("Fold over local background", fontsize=7, labelpad=2)

# ------------------------------------------------------------------ C: pauses across the mating-type locus
letter("C", 7.661201, 362.0); xa, xb = 2158000, 2168000; i0, i1 = xa // 500, xb // 500; xx = np.arange(i0, i1 + 1) * 500 / 1e6; top, th, gap = 392, 64, 9
an = axpx(66, 372, 760, 388); an.set_xlim(xa / 1e6, xb / 1e6); an.set_ylim(0, 1); an.axis("off")
for (s_, e_), c_ in [(RTS1, "0.35"), (MAT1, "0.7"), (MPS1, "#e3c04a")]: an.add_patch(mpl.patches.Rectangle((s_ / 1e6, 0.0), (e_ - s_) / 1e6, 0.45, fc=c_, ec="none"))
an.text(sum(RTS1) / 2e6, 0.62, "RTS1", ha="center", va="bottom", fontsize=7); an.text(2162300 / 1e6, 0.62, "mat1", ha="center", va="bottom", fontsize=7, fontstyle="italic"); an.text(MPS1[1] / 1e6, 0.62, "MPS1", ha="left", va="bottom", fontsize=7)
for j, d in enumerate(DS):
    s_ = axpx(66, top + j * (th + gap), 760, top + j * (th + gap) + th); s_.axvspan(MPS1[0] / 1e6, MPS1[1] / 1e6, color="#f1d98a", lw=0, alpha=0.9)
    s_.stairs(Pc[d][i0:i1], xx, color=COL[d], fill=True, lw=0); s_.set_xlim(xa / 1e6, xb / 1e6); s_.set_ylim(0, 14.5); s_.set_yticks([0, 5, 10])
    s_.text(0.008, 0.82, d, transform=s_.transAxes, color=TXT[d], fontsize=7.5, va="center"); s_.set_xticks(np.arange(2.158, 2.1681, 0.001))
    if j < 2: s_.tick_params(labelbottom=False)
    if j == 1: s_.set_ylabel("Pauses per 500 bp")
    if j == 2: s_.set_xticklabels([f"{v:.3f}" for v in np.arange(2.158, 2.1681, 0.001)]); s_.set_xlabel("Chromosome II position (Mb)")

# ------------------------------------------------------------------ D and E: MPS1 pausing, observed and corrected for detectability
MP = pd.read_csv(OUT + "Supp_Fig7D-E_MPS1_pause_frequency.tsv", sep="\t"); MP = MP[MP.population.str.startswith("reads tested")].set_index("dataset")
letter("D", 7.661201, 688.0); ax = axpx(66, 706, 372, 846)
for i, d in enumerate(DS):
    r = MP.loc[d]; k, n, Dd = r.leftward_paused, r.leftward_unpaused, r.unpaused_in_which_pause_detectable; y = 2 - i
    ax.barh(y, k, color=COL[d], height=0.62, lw=0); ax.barh(y, Dd, left=k, color=COL[d], alpha=0.42, height=0.62, lw=0); ax.barh(y, n - Dd, left=k + Dd, color="0.88", height=0.62, lw=0)
    ax.text(k + n + 2, y, f"n = {int(k + n)}", va="center", ha="left", fontsize=7)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels(DS, fontsize=7.5); ax.tick_params(axis="y", length=0)
for t_, d in zip(ax.get_yticklabels(), DS): t_.set_color(TXT[d])
ax.set_xlim(0, 150); ax.set_ylim(-0.5, 3.45); ax.set_xlabel("Leftward-moving forks at MPS1 (molecules ≥ 30 kb)")
ax.text(1, 3.0, "Pause\ndetected", fontsize=6.5, va="center", ha="left"); ax.text(27, 3.0, "Pause would\nbe detected", fontsize=6.5, va="center", ha="left", color="0.3"); ax.text(74, 3.0, "Pause would not\nbe detected", fontsize=6.5, va="center", ha="left", color="0.45")
letter("E", 440.0, 688.0); ax = axpx(517, 706, 700, 846)
for j, d in enumerate(DS):
    r = MP.loc[d]; yv = np.array([r.pct_paused_uncorrected, r.pct_paused_corrected]); lo = np.array([r.unc_lo, r.corr_lo]); hi = np.array([r.unc_hi, r.corr_hi]); xv = np.arange(2) + (j - 1) * 0.09
    ax.plot(xv, yv, color=COL[d], lw=0.7, alpha=0.6, zorder=2); ax.errorbar(xv, yv, yerr=[yv - lo, hi - yv], fmt="o", ms=3.6, color=COL[d], lw=0.9, zorder=3)
    ax.text(1.24, yv[1], d, color=TXT[d], fontsize=7.5, va="center", ha="left")
ax.set_xticks([0, 1]); ax.set_xticklabels(["Observed", "Corrected for\ndetectability"], fontsize=7.5); ax.set_xlim(-0.35, 1.2); ax.set_ylim(0, 75); ax.set_yticks([0, 25, 50, 75])
ax.set_ylabel("Leftward-moving forks\npausing at MPS1 (%)")
fig.savefig(OUT + "Supp_Fig7.svg"); fig.savefig(OUT + "Supp_Fig7.png", dpi=300); plt.close(fig)
print("RTS1, mat1, MPS1 (from the annotation file):", RTS1, MAT1, MPS1)
print("written:", OUT + "Supp_Fig7.svg", OUT + "Supp_Fig7.png")
