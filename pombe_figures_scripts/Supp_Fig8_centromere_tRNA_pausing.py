#!/usr/bin/env python3
"""
Supplementary Figure S8: replication fork pausing in centromeres and at centromeric tRNA genes.

  A  pauses per kb in 10 kb windows genome-wide, centromeric vs arm, in IDS_52, IDS_65 and IDS_126
  B  pauses per kb at tRNA loci (gene +/- 1 kb, overlaps merged), centromeric vs arm, three datasets
  C  IDS_65 tRNA loci by fork-tRNA orientation (pauses per Mb of DNA traversed by forks)
  D  IDS_65 negative binomial rate ratios

USAGE
  python Supp_Fig8_centromere_tRNA_pausing.py /path/to/input_dir /path/to/output_dir

INPUT FILES (all in input_dir)
  reference_AW2224_assembly.fasta                                    chromosome lengths
  annotation_tRNA_AW2224_assembly.bed                                tRNA genes (tRNAscan-SE), with strand
  annotation_centromeres_AW2224_assembly.bed                         centromere elements (dg, dh, imr, cnt)
  count_pauses_500bpwindow-IDS_52-R9-AW2224_assembly.bedgraph        pauses per 500 bp window
  count_pauses_500bpwindow-IDS_65-R9-AW2224_assembly.bedgraph
  count_pauses_500bpwindow-IDS_126-R9-AW2224_assembly.bedgraph
  count_left_pauses-IDS_65-R9-AW2224_assembly.bedgraph               pauses on leftward-moving forks per 500 bp window
  count_right_pauses-IDS_65-R9-AW2224_assembly.bedgraph              pauses on rightward-moving forks per 500 bp window
  left_forks-IDS_65-R9-AW2224_assembly.bed                           forkSense leftward-moving forks (one row per fork)
  right_forks-IDS_65-R9-AW2224_assembly.bed                          forkSense rightward-moving forks (one row per fork)

OUTPUT FILES (written to output_dir)
  Supp_Fig8.png, Supp_Fig8.svg
  Supp_Fig8_models.tsv                    every rate ratio, confidence interval and p-value shown in the figure
  Supp_Fig8_panelA_10kb_windows.tsv       source data, panel A
  Supp_Fig8_panelB_tRNA_loci.tsv          source data, panel B (one row per tRNA locus)
  Supp_Fig8_panelC_IDS65_orientation.tsv  source data, panels C and D (one row per locus and fork direction)

DEFINITIONS
  A windows    10 kb windows built by summing the 500 bp windows whose midpoint lies inside; a window is
               centromeric if it overlaps the region spanned by the dg, dh, imr and cnt elements of a centromere.
  B loci       tRNA gene +/- 1 kb, overlapping intervals merged; centromeric if any tRNA gene of the locus lies in
               that region; a 500 bp window belongs to a locus if its midpoint lies inside the locus.
  head-on      + strand tRNA gene met by a leftward-moving fork, or - strand tRNA gene met by a rightward-moving fork.
  models       negative binomial regression (NB2); offset log(length) in A and B and log(bp traversed by forks of
               that direction) in C and D; standard errors clustered on locus where a locus contributes two rows.
               If the dispersion of a model is estimated as zero, a Poisson regression is fitted instead and this
               is recorded in the fit_note column of Supp_Fig8_models.tsv.

All input files must be in the coordinates of reference_AW2224_assembly.fasta.
The pause tracks must hold the pauses used in the manuscript: pauses more than 5 kb from both ends of
the molecule (read-end rule; made from the pipeline's pauseList_processed tables by apply_read_end_rule.py).
REQUIREMENTS  python >= 3.9, numpy, pandas, statsmodels, matplotlib
"""
import sys, os, warnings
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.discrete.discrete_model import NegativeBinomial
warnings.filterwarnings("ignore")
if len(sys.argv) != 3: sys.exit(__doc__)
D, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
P = lambda f: os.path.join(D, f)
CH = {"chr1": "chrI", "chr2": "chrII", "chr3": "chrIII", "chrI": "chrI", "chrII": "chrII", "chrIII": "chrIII"}
SHORT = {"chrI": "chr1", "chrII": "chr2", "chrIII": "chr3"}      # the bedgraph tracks name the chromosomes chr1-chr3
DS = ["IDS_52", "IDS_65", "IDS_126"]

# ---------------------------------------------------------------- annotation
L, name = {}, None
for line in open(P("reference_AW2224_assembly.fasta")):
    if line[0] == ">": name = line[1:].split()[0]; L[name] = 0
    else: L[name] += len(line.strip())
t = pd.read_csv(P("annotation_tRNA_AW2224_assembly.bed"), sep="\t", comment="#", header=None).iloc[:, :6]
t.columns = ["chrom", "start", "end", "name", "score", "strand"]
c = pd.read_csv(P("annotation_centromeres_AW2224_assembly.bed"), sep="\t"); c.columns = [x.strip() for x in c.columns]
cen = c[~c.feature.isin(["gene", "tRNA"])].groupby("chromosome").agg(s=("start", "min"), e=("end", "max"))

def bg(f):
    x = pd.read_csv(P(f), sep=r"\s+", header=None, names=["chrom", "start", "end", "v"])
    return {ch: g.sort_values("start").v.values.astype(float) for ch, g in x.groupby("chrom")}
TR = {d: bg(f"count_pauses_500bpwindow-{d}-R9-AW2224_assembly.bedgraph") for d in DS}
TR["L65"] = bg("count_left_pauses-IDS_65-R9-AW2224_assembly.bedgraph")
TR["R65"] = bg("count_right_pauses-IDS_65-R9-AW2224_assembly.bedgraph")

def fit(y, X, off, groups=None):
    X = sm.add_constant(X.astype(float)); kw = {} if groups is None else dict(cov_type="cluster", cov_kwds={"groups": np.asarray(groups)})
    m = NegativeBinomial(np.asarray(y), X, loglike_method="nb2", offset=np.asarray(off)).fit(disp=0, maxiter=500, **kw); m.fit_note = ""
    if not np.isfinite(np.asarray(m.bse)).all():
        # the dispersion estimate is at its lower bound (no overdispersion), so the negative binomial standard errors
        # cannot be computed; the model is then a Poisson regression, which is fitted instead
        m = sm.GLM(np.asarray(y), X, family=sm.families.Poisson(), offset=np.asarray(off)).fit(**kw)
        m.fit_note = "negative binomial dispersion estimated as zero; Poisson regression fitted"
    return m
R = []
def rec(panel, dataset, model, m, term, n_cen, n_arm, se):
    ci = m.conf_int()
    R.append(dict(panel=panel, dataset=dataset, model=model, term=term, rate_ratio=np.exp(m.params[term]), ci_low=np.exp(ci.loc[term, 0]),
                  ci_high=np.exp(ci.loc[term, 1]), p_value=m.pvalues[term], n_rows=int(m.nobs), n_centromeric=n_cen, n_arm=n_arm, se=se, fit_note=m.fit_note))

# ---------------------------------------------------------------- A. genome-wide 10 kb windows
def windows10(d):
    rows = []
    for ch in ["chrI", "chrII", "chrIII"]:
        v = TR[d][SHORT[ch]]; st = np.arange(len(v)) * 500; en = np.minimum(st + 500, L[ch])
        b = (((st + en) / 2) // 10000).astype(int); nb = int(np.ceil(L[ch] / 10000))
        cnt = np.bincount(b, weights=v, minlength=nb); ws = np.arange(nb) * 10000; we = np.minimum(ws + 10000, L[ch])
        rows.append(pd.DataFrame(dict(chrom=ch, start=ws, end=we, pauses=cnt,
                                      centromeric=(ws < cen.loc[ch, "e"]) & (we > cen.loc[ch, "s"]))))
    w = pd.concat(rows, ignore_index=True); w["length"] = w.end - w.start; w["per_kb"] = w.pauses / w.length * 1000; w["dataset"] = d
    return w
W = {d: windows10(d) for d in DS}
for d in DS:
    w = W[d]; rec("A", d, "10 kb windows ~ centromeric | offset log(window length)", fit(w.pauses, w[["centromeric"]].rename(columns={"centromeric": "cenX"}), np.log(w.length)),
                  "cenX", int(w.centromeric.sum()), int((~w.centromeric).sum()), "model")
pd.concat(W.values()).to_csv(os.path.join(OUT, "Supp_Fig8_panelA_10kb_windows.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- B. tRNA loci
loci = []
for ch, g in t.sort_values(["chrom", "start"]).groupby("chrom"):
    cur = None
    for r in g.itertuples():
        s, e = max(0, r.start - 1000), min(L[ch], r.end + 1000)
        if cur and s <= cur["end"]: cur["end"] = max(cur["end"], e); cur["g"].append(r)
        else:
            if cur: loci.append(cur)
            cur = dict(chrom=ch, start=s, end=e, g=[r])
    loci.append(cur)
T = pd.DataFrame([dict(chrom=l["chrom"], start=l["start"], end=l["end"], n_trna=len(l["g"]),
                       n_plus=sum(x.strand == "+" for x in l["g"]), n_minus=sum(x.strand == "-" for x in l["g"]),
                       centromeric=any((x.start < cen.loc[l["chrom"], "e"]) and (x.end > cen.loc[l["chrom"], "s"]) for x in l["g"]),
                       genes=";".join(x.name for x in l["g"])) for l in loci])
T.insert(0, "locus_id", [f"L{i+1:03d}" for i in range(len(T))])
print(f"{len(t)} tRNA genes -> {len(T)} loci, {int(T.centromeric.sum())} centromeric (manuscript: 171 genes, 123 loci, 13 centromeric)")
cols = ["chrom", "fs", "fe", "read", "rchrom", "rs", "re", "strand"]; FA = {}
for side in ["left", "right"]:
    x = pd.read_csv(P(f"{side}_forks-IDS_65-R9-AW2224_assembly.bed"), sep=r"\s+", header=None, names=cols)
    for ch, g in x.groupby("chrom"):
        if ch in CH: FA[(CH[ch], side)] = (g.fs.values, g.fe.values)
def win_idx(s, e):            # 500 bp windows whose midpoint lies in [s, e)
    return max(int(np.ceil((s - 250) / 500)), 0), int(np.floor((e - 250 - 1e-9) / 500)) + 1
def trav(ch, side, S, E):     # bp of [S, E) traversed by forks of one direction, summed over forks
    fs, fe = FA[(ch, side)]; ov = np.minimum(fe, E) - np.maximum(fs, S); return int(ov[ov > 0].sum())
rows = []
for r in T.itertuples():
    o = {}
    i0, i1 = win_idx(r.start, r.end); S, E = i0 * 500, min(i1 * 500, L[r.chrom])
    for d in DS:
        o[d] = int(TR[d][SHORT[r.chrom]][i0:i1].sum()); o[f"bp_{d}"] = E - S
        if d == "IDS_65":
            o["left_65"], o["right_65"] = int(TR["L65"][SHORT[r.chrom]][i0:i1].sum()), int(TR["R65"][SHORT[r.chrom]][i0:i1].sum())
            o["left_forkbp_65"], o["right_forkbp_65"] = trav(r.chrom, "left", S, E), trav(r.chrom, "right", S, E)
    rows.append(o)
T = pd.concat([T, pd.DataFrame(rows)], axis=1); T["cenX"] = T.centromeric.astype(int)
for d in DS:
    rec("B", d, "tRNA loci ~ centromeric | offset log(assayed bp)", fit(T[d], T[["cenX"]], np.log(T[f"bp_{d}"])), "cenX", int(T.cenX.sum()), int((1 - T.cenX).sum()), "model")
T.drop(columns="cenX").to_csv(os.path.join(OUT, "Supp_Fig8_panelB_tRNA_loci.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- C, D. IDS_65 by fork direction (single-orientation loci)
x = T[(T.n_plus == 0) | (T.n_minus == 0)].copy(); x["plus"] = (x.n_plus > 0).astype(int)
lg = pd.concat([x.assign(count=x.left_65, forkbp=x.left_forkbp_65, ho=x.plus, fork="left"),
                x.assign(count=x.right_65, forkbp=x.right_forkbp_65, ho=1 - x.plus, fork="right")], ignore_index=True)
lg = lg[lg.forkbp > 0].copy(); lg["per_mb"] = lg["count"] / (lg.forkbp / 1e6)
off, grp = np.log(lg.forkbp), lg.locus_id.values
n1, n0 = int(x.centromeric.sum()), int((~x.centromeric).sum())
rec("D", "IDS_65", "per fork direction ~ centromeric", fit(lg["count"], lg[["cenX"]], off, grp), "cenX", n1, n0, "cluster(locus)")
m2 = fit(lg["count"], lg[["cenX", "ho"]], off, grp)
rec("D", "IDS_65", "per fork direction ~ centromeric + head-on", m2, "cenX", n1, n0, "cluster(locus)")
rec("D", "IDS_65", "per fork direction ~ centromeric + head-on", m2, "ho", n1, n0, "cluster(locus)")
for hv, lab in [(0, "co-directional encounters only"), (1, "head-on encounters only")]:
    s_ = lg[lg.ho == hv]; rec("D", "IDS_65", f"per fork direction ~ centromeric, {lab}", fit(s_["count"], s_[["cenX"]], np.log(s_.forkbp)), "cenX", n1, n0, "model")
lg[["locus_id", "chrom", "start", "end", "centromeric", "fork", "ho", "count", "forkbp", "per_mb"]].to_csv(os.path.join(OUT, "Supp_Fig8_panelC_IDS65_orientation.tsv"), sep="\t", index=False)
res = pd.DataFrame(R); res.to_csv(os.path.join(OUT, "Supp_Fig8_models.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(res.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

# ---------------------------------------------------------------- figure
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 6,
                     "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "legend.frameon": False, "savefig.dpi": 300, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "mathtext.default": "regular"})
GREY, DARK, HO_C, CD_C = "#8A8A8A", "#222222", "#D55E00", "#0072B2"
ARM_C, CEN_C, CEN_EDGE = "#999999", "#FFAAAA", "#4D4D4D"
rng = np.random.default_rng(0)                  # horizontal jitter of the points only
fig = plt.figure(figsize=(7.2, 6.3))
gt = fig.add_gridspec(1, 2, left=0.075, right=0.985, top=0.935, bottom=0.575, wspace=0.24)
gb = fig.add_gridspec(1, 2, left=0.075, right=0.93, top=0.425, bottom=0.075, width_ratios=[1.0, 1.0], wspace=0.75)
aA, aB, aC, aD = fig.add_subplot(gt[0]), fig.add_subplot(gt[1]), fig.add_subplot(gb[0]), fig.add_subplot(gb[1])
def get(panel, dataset, model, term, exact=False):
    m = (res.model == model) if exact else res.model.str.startswith(model)
    return res[(res.panel == panel) & (res.dataset == dataset) & m & (res.term == term)].iloc[0]
def ptxt(p):
    if p >= 0.001: return f"(p = {p:.2g})"
    m, e = f"{p:.1e}".split("e"); return f"(p = {m} $\\times$ 10$^{{{int(e)}}}$)"

def paired_strip(ax, values, is_cen, panel, s_arm, a_arm):
    """arm vs centromeric strip for each dataset; median bars; rate ratio and p-value above each pair"""
    ymax = max(v.max() for v in values.values())
    for i, d in enumerate(DS):
        v, cm = values[d], is_cen[d]
        for off_, sel, col, s_, al, ec, ew in [(-0.21, ~cm, ARM_C, s_arm, a_arm, "none", 0), (0.21, cm, CEN_C, 11, 0.95, CEN_EDGE, 0.45)]:
            ax.scatter(rng.normal(i + off_, 0.055, sel.sum()), v[sel], s=s_, alpha=al, facecolor=col, edgecolor=ec, linewidth=ew,
                       label={ARM_C: f"arm (n = {int((~cm).sum()):,})", CEN_C: f"centromeric (n = {int(cm.sum())})"}[col] if i == 0 else None)
            ax.hlines(np.median(v[sel]), i + off_ - 0.16, i + off_ + 0.16, color="k", lw=1.8, zorder=5)
        r = get(panel, d, "", "cenX"); top = v.max() + 0.045 * ymax
        ax.plot([i - 0.21, i + 0.21], [top, top], color="k", lw=0.6)
        ax.text(i, top + 0.085 * ymax, f"ratio: {r.rate_ratio:.2f}", ha="center", va="bottom", fontsize=7)
        ax.text(i, top + 0.02 * ymax, ptxt(r.p_value), ha="center", va="bottom", fontsize=6)
    ax.set_xticks(range(len(DS))); ax.set_xticklabels(DS); ax.set_xlim(-0.6, len(DS) - 0.4); ax.set_ylim(-0.03 * ymax, ymax * 1.36)
    lg_ = ax.legend(loc="upper right", handletextpad=0.1, borderaxespad=0.0, labelspacing=0.25, bbox_to_anchor=(1.0, 1.0))
    for h in lg_.legend_handles: h.set_sizes([16]); h.set_alpha(1.0)

paired_strip(aA, {d: W[d].per_kb.values for d in DS}, {d: W[d].centromeric.values for d in DS}, "A", 2.5, 0.32)
aA.set_ylabel("Pauses per kb"); aA.set_title("Genome-wide, 10 kb windows", loc="left")
paired_strip(aB, {d: (T[d] / (T[f"bp_{d}"] / 1000)).values for d in DS}, {d: T.centromeric.values for d in DS}, "B", 8, 0.6)
aB.set_ylabel("Pauses per kb"); aB.set_title("tRNA loci (gene $\\pm$ 1 kb, merged)", loc="left")

# C  IDS_65, pauses per Mb of fork traversal by orientation, with the centromeric / arm ratios of panel D
PF = "per fork direction ~ centromeric"
pos = {(0, 0): 0.0, (0, 1): 0.6, (1, 0): 1.6, (1, 1): 2.2}
for (ce, ho), xp in pos.items():
    g = lg[(lg.cenX == ce) & (lg.ho == ho)].per_mb
    aC.scatter(rng.normal(xp, 0.07, len(g)), g, s=9, alpha=0.6, color=HO_C if ho else CD_C, lw=0)
    aC.hlines(g.median(), xp - 0.22, xp + 0.22, color="k", lw=1.8, zorder=5)
ytop = lg.per_mb.max()
for (x0, x1, col, lab, key, exact), yb in zip([(0.0, 1.6, CD_C, "co-directional", PF + ", co-directional", False),
                                               (0.6, 2.2, HO_C, "head-on", PF + ", head-on", False),
                                               (0.3, 1.9, DARK, "all encounters", PF, True)], [ytop + 4.5, ytop + 18.5, ytop + 32.5]):
    r = get("D", "IDS_65", key, "cenX", exact)
    aC.plot([x0, x0, x1, x1], [yb - 1.2, yb, yb, yb - 1.2], color=col, lw=0.9)
    aC.text((x0 + x1) / 2, yb + 5.6, f"{lab}, ratio: {r.rate_ratio:.2f}", color=col, ha="center", va="bottom", fontsize=7)
    aC.text((x0 + x1) / 2, yb + 0.8, ptxt(r.p_value), color=col, ha="center", va="bottom", fontsize=6)
aC.set_xticks([0.3, 1.9]); aC.set_xticklabels([f"arm\n(n = {n0})", f"centromeric\n(n = {n1})"]); aC.set_xlim(-0.5, 2.7)
aC.set_ylim(-2, ytop + 45); aC.set_yticks(range(0, 50, 10))
aC.set_ylabel("Pauses per Mb of fork traversal"); aC.set_title("tRNA loci by encounter orientation, IDS_65", loc="left")

# D  IDS_65 forest
blocks = [(f"Centromeric vs arm ({n0 + n1} loci, by fork direction)",
           [(PF, "cenX", "All encounters", True), (PF + " + head-on", "cenX", "All, orientation-adjusted", False),
            (PF + ", co-directional", "cenX", "Co-directional only", False), (PF + ", head-on", "cenX", "Head-on only", False)]),
          (f"Head-on vs co-directional ({n0 + n1} loci)", [(PF + " + head-on", "ho", "Arm and\ncentromeric", False)])]
y, yt, yl = 8.0, [], []
for header, rows_ in blocks:
    aD.text(0.56, y, header, fontsize=7, style="italic", va="center", ha="left"); y -= 0.9
    aD.plot([1, 1], [y + 0.45, y - (len(rows_) - 1) - 0.45], color=GREY, ls="--", lw=0.9, zorder=0)
    for mod, term, lab, exact in rows_:
        r = get("D", "IDS_65", mod, term, exact)
        aD.plot([r.ci_low, r.ci_high], [y, y], color=DARK, lw=1.4); aD.plot([r.rate_ratio], [y], "o", color=DARK, ms=4.5)
        aD.text(8.3, y, f"{r.rate_ratio:.2f}", va="center", ha="left", fontsize=7)
        yt.append(y); yl.append(lab); y -= 1.0
    y -= 0.35
aD.set_yticks(yt); aD.set_yticklabels(yl, fontsize=7)
aD.set_xscale("log"); aD.set_xlim(0.55, 7.7); aD.set_xticks([1, 2, 4]); aD.set_xticklabels(["1", "2", "4"]); aD.minorticks_off()   # the head-on interval reaches 6.7
aD.set_ylim(y + 0.6, 8.6); aD.set_xlabel("Pause rate ratio (95% CI)")
aD.set_title("Rate ratios at tRNA loci, IDS_65", loc="left")
for ax, lt in [(aA, "A"), (aB, "B"), (aC, "C"), (aD, "D")]:
    bb = ax.get_position(); fig.text(bb.x0 - (0.055 if ax is not aD else 0.2), bb.y1 + 0.03, lt, fontsize=11, fontweight="bold", ha="left", va="bottom")
fig.savefig(os.path.join(OUT, "Supp_Fig8.png"), dpi=300)
fig.savefig(os.path.join(OUT, "Supp_Fig8.svg"), dpi=300)
print("wrote figure and tables to", OUT)
