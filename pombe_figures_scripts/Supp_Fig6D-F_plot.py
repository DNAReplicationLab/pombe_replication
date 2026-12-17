#!/usr/bin/env python3
"""
Supplementary Figure S6, panels D-F: clusters of pause sites at the rDNA replication fork barriers.

Run after Supp_Fig6D-F_rDNA_pause_cluster_fits.py, with the same output_dir.

USAGE
  python Supp_Fig6D-F_plot.py /path/to/input_dir /path/to/output_dir

INPUT FILES
  in output_dir
    Supp_Fig6D-F_fits.pkl                  fitted mixture models (written by Supp_Fig6D-F_rDNA_pause_cluster_fits.py)
  in input_dir (one row per pause; column 2 = position on the rDNA reference, column 14 = pause score in SD units)
    leading_pauses-IDS_65-R9-rDNA.bed      lagging_pauses-IDS_65-R9-rDNA.bed
    leading_pauses-IDS_126-R9-rDNA.bed     lagging_pauses-IDS_126-R9-rDNA.bed
    leading_pauses-IDS_52-R9-rDNA.bed      lagging_pauses-IDS_52-R9-rDNA.bed

OUTPUT FILES (written to output_dir)
  Supp_Fig6D-F.png, Supp_Fig6D-F.svg

READING THE FIGURE
  Bars: pauses per bin. Solid line: mixture selected by BIC (expected count per bin, stepped, for bins >= 52 bp);
  dashed lines: its components. Dark grey bands: Ter1, Ter2 and Ter3 (positions 6,372-6,382, 6,594-6,611 and
  6,777-6,794 of the repeat unit). BIC plots: BIC minus the best BIC for K = 1-5 (capped at 30); line with markers,
  bin phase of the main figure, filled circle its selected K; faint lines, the other phases. Text: number of phases
  selecting each K; an asterisk marks a model with a component centred outside the plotted region.

REQUIREMENTS  python >= 3.9, numpy, pandas, matplotlib; rdna_pause_mixture_model.py in the same folder as this script
"""
import sys, os, pickle
from collections import Counter
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rdna_pause_mixture_model as rm
if len(sys.argv) != 3: sys.exit(__doc__)
IN, OUT = sys.argv[1], sys.argv[2]
mpl.rcParams.update({"font.family": "sans-serif", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "legend.fontsize": 6, "xtick.labelsize": 5, "ytick.labelsize": 5,
    "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 300, "lines.linewidth": 1.2, "patch.linewidth": 0.6,
    "pdf.fonttype": 42, "svg.fonttype": "none", "hatch.linewidth": 0.5})

UNIT = 10873
DS = ['IDS_65', 'IDS_126', 'IDS_52']; ST = ['lead', 'lag']; FILE = {'lead': 'leading', 'lag': 'lagging'}
def load(ds, st):
    d = pd.read_csv(os.path.join(IN, f'{FILE[st]}_pauses-{ds}-R9-rDNA.bed'), sep='\t', comment='#', header=None)
    return pd.DataFrame(dict(u=d[1] % UNIT, score=d[13]))
D = {(ds, st): load(ds, st) for ds in DS for st in ST}
def U(ds, st, smin=None):
    d = D[(ds, st)]
    if smin is not None: d = d[d.score >= smin]
    return d.u.values
def phases(b):
    ph = list(range(b)) if b <= 26 else [int(round(i * b / 13)) for i in range(13)]
    return sorted(set(ph + [12 % b]))
def best_by_K(results):
    Kmax = min(len(r['fits']) for r in results) - 1
    fits = [min((r['fits'][K] for r in results), key=lambda f: f['bic']) for K in range(Kmax + 1)]
    b = np.array([f['bic'] for f in fits]); o = np.argsort(b)
    return dict(fits=fits, K_best=int(o[0]), K_runner_up=int(o[1]), dBIC_runner_up=float(b[o[1]] - b[o[0]]), N=fits[0]['N'])
M = pickle.load(open(os.path.join(OUT, 'Supp_Fig6D-F_fits.pkl'), 'rb'))['M']
def thr(st, t): return best_by_K([M[('thr', 'IDS_65', st, t, s)] for s in (0, 1)])

# ---- plot helpers ----
C = {'lead': '#1f8f3f', 'lag': '#cf4a93'}
C_COMP = '#444444'; C_TERB = '#5a5a5a'
TERL = [(6372, 6382), (6594, 6611), (6777, 6794)]         # Ter1, Ter2, Ter3 in the repeat unit
XL = (5000, 8000)

def draw_dist(ax, u, fit, color, disp_bin, phase=0, stepped=False):
    N = len(u)
    edges = np.arange(phase - disp_bin * np.ceil(phase / disp_bin), UNIT + disp_bin, disp_bin)
    h, _ = np.histogram(u, edges)
    ax.bar(edges[:-1], h, width=disp_bin, align='edge', color=color, alpha=0.38, linewidth=0)
    sel = (edges[:-1] >= XL[0]) & (edges[:-1] < XL[1])
    if stepped:
        lo = edges[:-1].astype(float); hi = edges[1:].astype(float)
        base = fit['pi0'] * disp_bin / UNIT
        cm = rm.comp_mass(lo, hi, np.array(fit['mu']), np.array(fit['sd'])) if fit['K'] else np.zeros((len(lo), 0))
        tot = (base + (cm @ np.array(fit['pi']) if fit['K'] else 0)) * N * np.ones(len(lo))
        for k in range(cm.shape[1]):
            ax.stairs((base + cm[:, k] * fit['pi'][k]) * N, edges, color=C_COMP, lw=0.45, ls=(0, (3, 2)))
        ax.stairs(tot, edges, color=color, lw=0.9)
        cmax = tot[sel].max()
    else:
        g = np.linspace(XL[0], XL[1], 2000)
        tot_d, comps = rm.density(g, fit)
        for c in comps:
            ax.plot(g, (c + fit['pi0'] / UNIT) * N * disp_bin, color=C_COMP, lw=0.45, ls=(0, (3, 2)))
        ax.plot(g, tot_d * N * disp_bin, color=color, lw=0.9)
        cmax = (tot_d * N * disp_bin).max()
    top = max(h[sel].max(), cmax)
    ax.set_xlim(*XL); ax.set_ylim(0, top * 1.5)
    nice = [t for t in (1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150) if t <= top]
    ax.set_yticks([0, nice[-1] if nice else 1])
    ax.set_xticks(np.arange(XL[0], XL[1] + 1, 1000))
    ax.set_xticks(np.arange(XL[0], XL[1] + 1, 500), minor=True)
    for a, b in TERL:
        ax.axvspan(a, b, ymin=0, ymax=0.70, facecolor=C_TERB, edgecolor=C_TERB, alpha=0.8, lw=0.5, zorder=1.5)

def draw_bic(ax, fits, color, extra=None, cap=30):
    b = np.array([f['bic'] for f in fits]); K = np.arange(len(b)); kb = int(np.argmin(b))
    if extra is not None:
        for e in extra:
            e = np.asarray(e)
            ax.plot(K[1:], np.minimum(e[1:] - e.min(), cap), color=color, lw=0.35, alpha=0.35)
    d = b - b.min()
    ax.plot(K[1:], np.minimum(d[1:], cap), '-o', color=color, ms=1.8, lw=0.7, mfc='white', mew=0.5)
    if kb > 0:
        ax.plot([kb], [0], 'o', color=color, ms=3.2, mew=0)
    ax.set_ylim(-4, cap + 3); ax.set_yticks([0, 15, 30])
    ax.set_xlim(0.6, len(b) - 0.6); ax.set_xticks(K[1:])

def tally(rs, n):
    ks = Counter(r['K_best'] for r in rs)
    return '; '.join(f"K = {k}: {c}/{n}" for k, c in sorted(ks.items(), key=lambda t: -t[1])) + ' phases'
def star(res):
    f = res['fits'][res['K_best']]
    return '*' if any(not (XL[0] <= m <= XL[1]) for m in f['mu']) else ''
def cellspec(tag_fn, phs, pubph, u, disp, stepped):
    rs = [tag_fn(p) for p in phs]; res = tag_fn(pubph)
    return dict(u=u, res=res, disp=disp, phase=pubph, stepped=stepped, extra=[[f['bic'] for f in r['fits']] for r in rs], txt=tally(rs, len(phs)) + star(res))

# ---- rows of each panel ----
rowsD = []
for t in [3.0, 3.5, 3.75, 4.0, 4.5, 5.0]:
    row = dict(label=f'≥ {t:g} SD', bold=(t == 3.0))
    for st in ST:
        row[st] = cellspec(lambda p, st=st, t=t: M[('thr13', 'IDS_65', st, t, p)], phases(13), 12, U('IDS_65', st, t), 13, False)
    rowsD.append(row)
rowsE = []
for b in [1, 13, 26, 52, 104, 208]:
    row = dict(label=f'{b} bp', bold=(b == 13))
    for st in ST:
        if b == 1:
            r = thr(st, 3.0)
            row[st] = dict(u=U('IDS_65', st), res=r, disp=13, phase=12, stepped=False, txt=f"K = {r['K_best']} (unbinned){star(r)}")
        else:
            row[st] = cellspec(lambda p, st=st, b=b: M[('bin', 'IDS_65', st, b, p)], phases(b), 12 % b, U('IDS_65', st), b, b >= 52)
    rowsE.append(row)
rowsF = []
for ds in DS:
    for b in (13, 52):
        row = dict(label=f'{b} bp', bold=False, group=ds)
        for st in ST:
            row[st] = cellspec(lambda p, ds=ds, st=st, b=b: M[('bin', ds, st, b, p)], phases(b), 12 % b, U(ds, st), b, b >= 52)
        rowsF.append(row)

# ---- layout (inches) ----
W, H = 6.27, 8.87
PITCH, PH = 0.383, 0.305
X = {'lead': (0.76, 1.74), 'leadB': (0.76 + 1.74 + 0.28, 0.50)}
X['lag'] = (X['leadB'][0] + 0.50 + 0.30, 1.74)
X['lagB'] = (X['lag'][0] + 1.74 + 0.28, 0.50)
fig = plt.figure(figsize=(W, H)); fig.set_layout_engine('none')
def addax(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

def block(rows, ytop, letter, title):
    fig.text(0.06 / W, (ytop - 0.02) / H, letter, fontsize=10, fontweight='bold', ha='left', va='top')
    fig.text(0.30 / W, (ytop - 0.035) / H, title, fontsize=7, ha='left', va='top')
    y0 = ytop - 0.27
    for i, row in enumerate(rows):
        yb = y0 - (i + 1) * PITCH + (PITCH - PH); last = (i == len(rows) - 1)
        for st in ST:
            c = row[st]; f = c['res']['fits'][c['res']['K_best']]
            ax = addax(X[st][0], yb, X[st][1], PH)
            draw_dist(ax, c['u'], f, C[st], c['disp'], c['phase'], c['stepped'])
            ax.text(0.012, 0.96, f"n = {c['res']['N']}", transform=ax.transAxes, ha='left', va='top', fontsize=5)
            ax.text(0.988, 0.96, c['txt'], transform=ax.transAxes, ha='right', va='top', fontsize=5)
            ax.tick_params(axis='both', which='major', length=2, pad=1.5, width=0.5)
            ax.tick_params(axis='x', which='minor', length=1.2, width=0.4)
            ax.set_xticklabels([f'{t // 1000}' for t in np.arange(XL[0], XL[1] + 1, 1000)] if last else [])
            if i == 0:
                tr = ax.get_xaxis_transform()
                for k, (a, b) in enumerate(TERL):
                    ax.text((a + b) / 2, 1.05, str(k + 1), transform=tr, ha='center', va='bottom', fontsize=5, color=C_TERB, clip_on=False)
                ax.text(TERL[0][0] - 70, 1.05, 'Ter', transform=tr, ha='right', va='bottom', fontsize=5, color=C_TERB, clip_on=False)
            axb = addax(X[st + 'B'][0], yb, X[st + 'B'][1], PH)
            draw_bic(axb, c['res']['fits'], C[st], extra=c.get('extra'))
            axb.tick_params(axis='both', length=2, pad=1.5, width=0.5)
            if not last: axb.set_xticklabels([])
            for a_ in (ax, axb):
                for s in a_.spines.values(): s.set_linewidth(0.5)
            if last:
                ax.set_xlabel('Position in rDNA repeat unit (kb)', fontsize=6, labelpad=1)
                axb.set_xlabel('Clusters, K', fontsize=6, labelpad=1)
        fig.text(0.54 / W, (yb + PH / 2) / H, row['label'], ha='right', va='center', fontsize=6, fontweight='bold' if row['bold'] else 'normal')
        if row.get('group') and i % 2 == 0:
            fig.text(0.10 / W, (yb - (PITCH - PH) / 2) / H, row['group'], ha='center', va='center', rotation=90, fontsize=6)
    return y0 - len(rows) * PITCH

for st, lab in [('lead', 'Leading strand'), ('lag', 'Lagging strand')]:
    fig.text((X[st][0] + X[st][1] / 2) / W, (H - 0.05) / H, lab, ha='center', va='top', fontsize=7, color=C[st], fontweight='bold')
    fig.text((X[st + 'B'][0] + X[st + 'B'][1] / 2) / W, (H - 0.05) / H, 'BIC − best', ha='center', va='top', fontsize=6)
yb = block(rowsD, H - 0.20, 'D', 'IDS_65, all forks: pause-calling threshold. 13 bp bins; bars, pauses per bin')
yb = block(rowsE, yb - 0.34, 'E', 'IDS_65, all forks, ≥ 3 SD: bin size and bin phase. Bars, pauses per bin')
yb = block(rowsF, yb - 0.34, 'F', 'Three experiments, all forks, ≥ 3 SD: 13 and 52 bp bins. Bars, pauses per bin')
fig.savefig(os.path.join(OUT, 'Supp_Fig6D-F.png'), dpi=300); fig.savefig(os.path.join(OUT, 'Supp_Fig6D-F.svg'))
plt.close(fig)
print('written:', os.path.join(OUT, 'Supp_Fig6D-F.png'), os.path.join(OUT, 'Supp_Fig6D-F.svg'))
