#!/usr/bin/env python3
"""
Supplementary Figure S7, panels A and B: concordance of pause sites between datasets and loci enriched for pauses.

  A  Spearman's correlation of pause counts between each pair of datasets (IDS_52, IDS_65, IDS_126) in windows of
     0.5 to 100 kb, and the correlation attainable at equal depth (two non-overlapping random subsets of one dataset).
  B  Loci enriched for pauses (1.5 kb windows sliding by 500 bp, Poisson test against the local background,
     Benjamini-Hochberg FDR < 5%), each tested for replication in the other datasets.

This script writes the tables; Supp_Fig7_plot.py draws the figure from them.

USAGE
  python Supp_Fig7A-B_pause_concordance.py /path/to/input_dir /path/to/output_dir

INPUT FILES (all in input_dir)
  reference_AW2224_assembly.fasta                                    chromosome lengths
  count_pauses_500bpwindow-IDS_52-R9-AW2224_assembly.bedgraph        pauses per 500 bp window
  count_pauses_500bpwindow-IDS_65-R9-AW2224_assembly.bedgraph
  count_pauses_500bpwindow-IDS_126-R9-AW2224_assembly.bedgraph
  pauses-IDS_52-R9-AW2224_assembly.tsv                               one row per pause (columns contig, pauseSite, read_id are used;
  pauses-IDS_65-R9-AW2224_assembly.tsv                               must hold the same pauses as the tracks above)
  pauses-IDS_126-R9-AW2224_assembly.tsv
  annotation_centromeres_AW2224_assembly.bed                         used to label the enriched loci
  annotation_mating-type_locus_AW2224_assembly.bed
  annotation_tRNA_AW2224_assembly.bed

OUTPUT FILES (written to output_dir)
  Supp_Fig7A_pairwise_concordance.tsv       Spearman's rho per pair of datasets and window size, 95% bootstrap interval
  Supp_Fig7A_equal_depth_concordance.tsv    the same after thinning every dataset to half the pauses of the smallest
                                            dataset: between datasets, and between two subsets of one dataset
  Supp_Fig7B_enriched_loci.tsv              one row per enriched locus: pauses, expected pauses, p-value and
                                            significance in each dataset

METHODS
  concordance   pause counts are summed in non-overlapping windows of 1 to 200 consecutive 500 bp windows; incomplete
                windows at chromosome ends are dropped. Confidence intervals: 1,000 bootstrap resamples of windows.
  equal depth   two non-overlapping sets of whole molecules are drawn at random from every dataset, each holding half
                the number of pauses of the smallest dataset (molecules are taken in random order until the set is
                full; only the last molecule is cut); mean over NREP random draws. Subsets are drawn by molecule and
                not by pause because one molecule can carry several pauses a few kb apart.
  enriched loci the count in each 1.5 kb window is compared with the local background (mean count of the 500 bp
                windows within 30 kb on either side, excluding those within 2 kb; never less than a quarter of the
                chromosome mean) by a one-sided Poisson test. Significant windows closer than 1.5 kb are grouped and
                groups from different datasets within 2 kb are merged into one locus. Each locus is tested in every
                dataset allowing the window to shift by +/-500 bp (p multiplied by three) and is called significant
                if it was detected in that dataset or if p < 0.05 / number of loci.

All input files must be in the coordinates of reference_AW2224_assembly.fasta.
The pause tracks and pause lists must hold the pauses used in the manuscript: pauses more than 5 kb from both ends of
the molecule (read-end rule; made from the pipeline's pauseList_processed tables by apply_read_end_rule.py).
REQUIREMENTS  python >= 3.9, numpy, pandas, scipy, statsmodels
"""
import sys, os, warnings
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import poisson
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
if len(sys.argv) != 3: sys.exit(__doc__)
B = sys.argv[1].rstrip("/") + "/"; OUT = sys.argv[2].rstrip("/") + "/"; os.makedirs(OUT, exist_ok=True)
SEED, NREP = 20261114, 300
rng = np.random.default_rng(SEED)
CH = ["chrI", "chrII", "chrIII"]; SHORT = {"chrI": "chr1", "chrII": "chr2", "chrIII": "chr3"}   # the bedgraph tracks name the chromosomes chr1-chr3
DS = ["IDS_52", "IDS_65", "IDS_126"]; PAIRS = [("IDS_52", "IDS_65"), ("IDS_65", "IDS_126"), ("IDS_52", "IDS_126")]
SCALES = [(1, 0.5), (3, 1.5), (10, 5), (20, 10), (50, 25), (100, 50), (200, 100)]       # (n 500-bp windows, kb)

# ------------------------------------------------------------------ 1. pause counts per 500 bp window
L = {}; nm = None
for line in open(B + "reference_AW2224_assembly.fasta"):
    if line[0] == ">": nm = line[1:].split()[0]; L[nm] = 0
    else: L[nm] += len(line.strip())
raw = {d: pd.read_csv(B + f"count_pauses_500bpwindow-{d}-R9-AW2224_assembly.bedgraph", sep=r"\s+", header=None, names=["c", "s", "e", "n"]) for d in DS}
P = {d: {ch: raw[d].n[raw[d].c == SHORT[ch]].values.astype(float) for ch in CH} for d in DS}
NW = {c: len(P["IDS_52"][c]) for c in CH}; bounds = np.cumsum([0] + [NW[c] for c in CH])
allc = {d: np.concatenate([P[d][c] for c in CH]) for d in DS}; tot = {d: allc[d].sum() for d in DS}
print("pauses per dataset:", {d: int(tot[d]) for d in DS})

def agg(x, k): n = len(x) // k * k; return x[:n].reshape(-1, k).sum(1)
def aggall(x, k): return np.concatenate([agg(x[bounds[i]:bounds[i + 1]], k) for i in range(3)])

# ------------------------------------------------------------------ 2. pairwise concordance at full depth (panel A, solid lines)
rows = []
for k, kb in SCALES:
    A = {d: aggall(allc[d], k) for d in DS}; n = len(A["IDS_52"])
    for x, y in PAIRS:
        r = stats.spearmanr(A[x], A[y])[0]; bs = []
        for _ in range(1000):
            ix = rng.integers(0, n, n); bs.append(stats.spearmanr(A[x][ix], A[y][ix])[0])
        rows.append((x, y, kb, n, r, *np.quantile(bs, [.025, .975]), np.corrcoef(A[x], A[y])[0, 1], A[x].mean(), A[y].mean()))
FULL = pd.DataFrame(rows, columns=["dataset_a", "dataset_b", "window_kb", "n_windows", "spearman", "ci_lo", "ci_hi", "pearson", "mean_count_a", "mean_count_b"])
FULL.to_csv(OUT + "Supp_Fig7A_pairwise_concordance.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 3. concordance at equal depth (panel A, dashed line and grey band)
target = int(min(tot.values()) // 2)
# Molecules: the 500 bp window and the molecule of every pause. The two subsets of a dataset are non-overlapping sets of whole
# molecules, because a molecule can carry several pauses a few kb apart: subsets drawn pause by pause share molecules, which
# inflates their agreement. Molecules are taken in random order until a subset holds n pauses (only the last molecule is cut).
MOL = {}
for d in DS:
    pl = pd.read_csv(B + f"pauses-{d}-R9-AW2224_assembly.tsv", sep="\t", comment="#", usecols=["contig", "pauseSite", "read_id"]); pl = pl[pl.contig.isin(CH)]
    ci = pl.contig.map({c: i for i, c in enumerate(CH)}).values
    MOL[d] = (bounds[ci] + np.minimum(pl.pauseSite.values.astype(int) // 500, np.array([NW[c] for c in CH])[ci] - 1), pd.factorize(pl.read_id)[0])
rng_sub = np.random.default_rng([SEED, 3]); short = {d: 0 for d in DS}
def two_subsets(d, n):
    win, mol = MOL[d]; rank = rng_sub.permutation(mol.max() + 1)[mol]; o = np.argsort(rank, kind="stable"); r = rank[o]
    s1 = o[:n]; s2 = o[np.searchsorted(r, r[n - 1], side="right"):][:n]; short[d] = max(short[d], n - len(s2))      # subset 2 starts with the next molecule
    return np.bincount(win[s1], minlength=bounds[-1]).astype(float), np.bincount(win[s2], minlength=bounds[-1]).astype(float)
rec = []
for rep in range(NREP):
    sub = {d: two_subsets(d, target) for d in DS}
    for k, kb in SCALES:
        A = {d: (aggall(sub[d][0], k), aggall(sub[d][1], k)) for d in DS}
        for d in DS: rec.append((rep, kb, "within", d, d, stats.spearmanr(*A[d])[0], np.corrcoef(*A[d])[0, 1]))
        for x, y in PAIRS: rec.append((rep, kb, "between", x, y, stats.spearmanr(A[x][0], A[y][0])[0], np.corrcoef(A[x][0], A[y][0])[0, 1]))
SH = pd.DataFrame(rec, columns=["rep", "window_kb", "type", "a", "b", "spearman", "pearson"])
SUMM = SH.groupby(["type", "a", "b", "window_kb"], sort=False).agg(spearman=("spearman", "mean"), sp_lo=("spearman", lambda x: np.quantile(x, .025)),
        sp_hi=("spearman", lambda x: np.quantile(x, .975)), pearson=("pearson", "mean")).reset_index()
SUMM["pauses_per_subset"] = int(round(target)); SUMM.to_csv(OUT + "Supp_Fig7A_equal_depth_concordance.tsv", sep="\t", index=False)
print("equal-depth subsets:", target, "pauses each; largest shortfall of the second subset:", short)

# ------------------------------------------------------------------ 4. enriched loci (panel B)
def local_bg(x, half, excl):
    n = len(x); cs = np.r_[0, np.cumsum(x)]; out = np.zeros(n)
    for i in range(n):
        lo, hi = max(0, i - half), min(n, i + half + 1); s = cs[hi] - cs[lo]; cnt = hi - lo
        elo, ehi = max(0, i - excl), min(n, i + excl + 1); s -= cs[ehi] - cs[elo]; cnt -= ehi - elo
        out[i] = s / cnt
    return out
def scan(d, w=3, half=60, excl=4):
    rows = []
    for c in CH:
        x = P[d][c]; s = np.convolve(x, np.ones(w), "same"); bg = np.maximum(local_bg(x, half, excl) * w, x.mean() * w * 0.25)
        rows.append(pd.DataFrame({"chrom": c, "start": np.arange(len(x)) * 500 - 500 * (w // 2), "n": s, "bg": bg}))
    r = pd.concat(rows, ignore_index=True); r["p"] = poisson.sf(r.n - 1, r.bg); r["q"] = multipletests(r.p, method="fdr_bh")[1]; return r
SC = {d: scan(d) for d in DS}
cand = []
for d in DS:
    sig = SC[d][SC[d].q < 0.05].copy(); sig["ds"] = d
    sig["grp"] = ((sig.chrom != sig.chrom.shift()) | (sig.start - sig.start.shift() > 1500)).cumsum(); cand.append(sig.loc[sig.groupby("grp").p.idxmin()])
cand = pd.concat(cand).sort_values(["chrom", "start"]).reset_index(drop=True)
loci = []
for r in cand.itertuples():
    if loci and loci[-1]["chrom"] == r.chrom and abs(r.start - loci[-1]["start"]) <= 2000: loci[-1]["disc"].append(r.ds); continue
    loci.append({"chrom": r.chrom, "start": int(r.start), "disc": [r.ds]})
cent = pd.read_csv(B + "annotation_centromeres_AW2224_assembly.bed", sep="\t"); cent.columns = [c.strip() for c in cent.columns]
mat = pd.read_csv(B + "annotation_mating-type_locus_AW2224_assembly.bed", sep="\t"); mat.columns = [c.strip() for c in mat.columns]; mat["feature_name"] = mat.feature_name.str.strip()
trna = pd.read_csv(B + "annotation_tRNA_AW2224_assembly.bed", sep="\t", comment="#", header=None, usecols=[0, 1, 2, 3], names=["chromosome", "start", "end", "nm"])
cen_span = cent[cent.feature.isin(["dg", "dh", "cnt1", "cnt2", "cnt3", "imr3", "imr_chr1", "imr_chr2"])].groupby("chromosome").agg(s=("start", "min"), e=("end", "max"))
def annot(ch, s, e, pad=500):
    out = []; cs = cen_span.loc[ch]
    if s < cs.e and e > cs.s:
        g = cent[(cent.chromosome == ch) & (cent.start < e + pad) & (cent.end > s - pad)]
        out.append("centromere %d (%s)" % ({"chrI": 1, "chrII": 2, "chrIII": 3}[ch], ",".join(sorted(set(g.feature.str.replace(r"_chr\d", "", regex=True))))))
    g = mat[(mat.chromosome == ch) & (mat.start < e + pad) & (mat.end > s - pad) & mat.feature.isin(["fork_pause", "fork_terminator"])]; out += list(g.feature_name)
    g = trna[(trna.chromosome == ch) & (trna.start < e + pad) & (trna.end > s - pad)]
    if len(g) and not out: out.append("tRNA gene")
    return "; ".join(out) if out else "unannotated"
rows = []; ncand = len(loci)
for l in loci:
    row = {"locus": f"{l['chrom']}:{l['start']:,}-{l['start'] + 1500:,}", "annotation": annot(l["chrom"], l["start"], l["start"] + 1500), "discovered_in": ",".join(d[4:] for d in l["disc"])}
    nrep = 0
    for d in DS:
        g = SC[d][(SC[d].chrom == l["chrom"]) & (SC[d].start >= l["start"] - 500) & (SC[d].start <= l["start"] + 500)]      # +-500 bp tolerance = 3 offsets
        best = g.loc[g.p.idxmin()]; padj = min(1, best.p * 3)
        row[d + "_n"] = int(best.n); row[d + "_expected"] = round(best.bg, 2); row[d + "_p"] = float("%.3g" % padj)
        row[d + "_significant"] = bool(d in l["disc"] or padj < 0.05 / ncand); nrep += row[d + "_significant"]
    row["n_datasets"] = nrep; rows.append(row)
REP = pd.DataFrame(rows); REP["maxfold"] = [max(r[f"{d}_n"] / r[f"{d}_expected"] for d in DS) for _, r in REP.iterrows()]
REP = REP.sort_values(["n_datasets", "maxfold"], ascending=[False, False]).drop(columns="maxfold").reset_index(drop=True)
REP.to_csv(OUT + "Supp_Fig7B_enriched_loci.tsv", sep="\t", index=False)
print(f"{ncand} enriched loci; detected per dataset at FDR < 5%:", {d: int((cand.ds == d).sum()) for d in DS})
pd.set_option("display.width", 250)
print(REP[["locus", "annotation", "discovered_in"] + [f"{d}_n" for d in DS] + [f"{d}_significant" for d in DS]].to_string(index=False))
print("wrote tables to", OUT)
