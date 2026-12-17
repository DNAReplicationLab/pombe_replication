"""Figure 5, panels B-E: redraw inside the layout of the submitted figure (dataset IDS_65, AW2224 assembly).
NOT RE-RUN since the paths were made arguments (17 December 2026): the three files marked * are not deposited.

usage: python Fig5_redraw.py <input_dir> <candidate_meta.json*> <candidate_calls.npz*> <skeleton.svg*> <output prefix>
  input_dir             left_forks-, right_forks-, initiations-, terminations-IDS_65-R9-AW2224_assembly.bed,
                        annotation_centromeres_AW2224_assembly.bed and pauses-IDS_65-R9-AW2224_assembly.tsv
                        (the pauses that pass the read-end rule; apply_read_end_rule.py)
  candidate_meta.json,  alignment and per-thymidine BrdU calls of the centromere 1 molecule of panel B, extracted from
  candidate_calls.npz   IDS_65-R9-AW2224_assembly.mod.bam
  skeleton.svg          the submitted Fig5.svg with the panels to be redrawn removed (panel A, letters and labels kept)
Known difference from the figure in the manuscript: this script marks the pauses of panel B with diamonds; in the
manuscript figure they were changed by hand to triangles, as in Figure 4B."""
import os, re, copy, json, sys
if len(sys.argv) != 6: sys.exit(__doc__)
IN, CAND_META, CAND_CALLS, SKELETON, OUTP = sys.argv[1].rstrip("/") + "/", sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
PAUSE_LIST = IN + "pauses-IDS_65-R9-AW2224_assembly.tsv"
import matplotlib; matplotlib.use("Agg")
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from lxml import etree as LET

SVGNS = "{http://www.w3.org/2000/svg}"
XL = "{http://www.w3.org/1999/xlink}"

# Load data
meta = pd.DataFrame(json.load(open(CAND_META)))
calls = np.load(CAND_CALLS)

def loadf(f, kind):
    t = pd.read_csv(f, sep=r'\s+', header=None, usecols=range(8), names=["c","s","e","read","rc","rs","re","st"])
    t["kind"] = kind
    return t

LF = loadf(IN + 'left_forks-IDS_65-R9-AW2224_assembly.bed', 'left_fork')
RF = loadf(IN + 'right_forks-IDS_65-R9-AW2224_assembly.bed', 'right_fork')
INI = loadf(IN + 'initiations-IDS_65-R9-AW2224_assembly.bed', 'initiation')
TER = loadf(IN + 'terminations-IDS_65-R9-AW2224_assembly.bed', 'termination')

PL = pd.read_csv(PAUSE_LIST, sep='\t', comment='#')
ANN = pd.read_csv(IN + 'annotation_centromeres_AW2224_assembly.bed', sep='\t')

CHR_LEN = {"chrI": 5584642, "chrII": 4584222, "chrIII": 2458847}

ev = pd.concat([LF, RF, INI, TER])

FILL = {"dh": "#ffa500", "dg": "#ff8c00", "imr_chr1": "#90ee90", "imr_chr2": "#008000",
        "imr3": "#013220", "cnt1": "#cbc3e3", "cnt2": "#800080", "cnt3": "#301934", "gene": "#ffffff"}
GREY_SMALL_IMR3 = {("chrII", 1644459), ("chrIII", 1043903)}

PW, PH = 210.0, 297.0
PT = 72 / 25.4

PANELS = {
    "C": dict(contig="chrI", lo=3677500, rows=[(70.75, 81.33), (85.48, 95.64), (99.96, 110.17), (114.86, 125.45)], x=(11.47, 204.28), base=64.4, core="cnt1", roman="I"),
    "D": dict(contig="chrII", lo=1564610, rows=[(149.33, 159.24), (164.32, 173.84), (179.30, 189.21), (194.29, 204.20)], x=(11.47, 204.41), base=142.15, core="cnt2", roman="II"),
    "E": dict(contig="chrIII", lo=1001660, rows=[(233.46, 244.00), (248.15, 258.52), (262.80, 273.38), (277.45, 288.03)], x=(11.47, 203.69), base=227.10, core="cnt3", roman="III"),
}


def cov_frac(contig):
    L = CHR_LEN[contig]
    out = []
    for b in (LF, RF):
        d = np.zeros(L + 2)
        bb_ = b[b.c == contig]
        np.add.at(d, bb_.s.values, 1)
        np.add.at(d, np.minimum(bb_.e.values, L), -1)
        c = np.cumsum(d)[:L]
        out.append(np.add.reduceat(c, np.arange(0, L, 1000)))
    l, r_ = out
    return np.where(l + r_ > 0, l / np.maximum(l + r_, 1), np.nan)


def bin_all(b, contig, w):
    bb_ = b[b.c == contig]
    m = (bb_.s + bb_.e + 1) // 2   # midpoint rounded half up, as in the pipeline's count tracks
    return np.bincount((m // w).astype(int), minlength=CHR_LEN[contig] // w + 1)


def arrow_poly(s, e, strand, yt, yb, head_bp):
    ym = (yt + yb) / 2
    h = min(head_bp, e - s)
    if strand == "+":
        pts = [(s, yt), (e - h, yt), (e, ym), (e - h, yb), (s, yb)]
    else:
        pts = [(e, yt), (s + h, yt), (s, ym), (s + h, yb), (e, yb)]
    return pts


def add_ax(fig, x0, y0, x1, y1, **kw):
    return fig.add_axes([x0 / PW, 1 - y1 / PH, (x1 - x0) / PW, (y1 - y0) / PH], **kw)


def draw_annotation(ax, contig, xlim, ytop, ybot, ytr0, ytr1, base_y, lw_edge, lw_base, head_mm, mm_per_bp):
    ax.set_xlim(*xlim)
    ax.axis("off")
    ax.plot(xlim, [base_y, base_y], color="black", lw=lw_base, zorder=1, solid_capstyle="butt")
    a = ANN[(ANN.chromosome == contig)]
    for r_ in a.itertuples():
        if r_.feature == "tRNA":
            ax.add_patch(Rectangle((r_.start, ytr0), r_.end - r_.start, ytr1 - ytr0,
                                   facecolor="black", edgecolor="black", lw=lw_edge, zorder=3, joinstyle="round"))
        else:
            fc = "#808080" if (contig, int(r_.start)) in GREY_SMALL_IMR3 else FILL[r_.feature]
            ax.add_patch(Polygon(arrow_poly(r_.start, r_.end, r_.strand, ytop, ybot, head_mm / mm_per_bp),
                                 closed=True, facecolor=fc, edgecolor="black", lw=lw_edge, zorder=2, joinstyle="round"))


rc = {**mpl.rcParamsDefault, "svg.fonttype": "path", "font.family": "DejaVu Sans", "font.size": 6.9,
      "axes.linewidth": 0.55, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
      "xtick.major.size": 2.41, "ytick.major.size": 2.41, "xtick.labelsize": 6.9, "ytick.labelsize": 6.9,
      "xtick.major.pad": 2.4, "ytick.major.pad": 2.4, "savefig.transparent": True}

with mpl.rc_context(rc=rc):
    fig = plt.figure(figsize=(PW / 25.4, PH / 25.4))
    fig.patch.set_alpha(0)
    data_axes = []

    # panels C-E
    for letter, pn in PANELS.items():
        contig, lo = pn["contig"], pn["lo"]
        hi = lo + 200000
        xa, xb = pn["x"]
        mm_per_bp = (xb - xa) / (hi - lo)
        base = pn["base"]
        frac = cov_frac(contig)
        ini = bin_all(INI, contig, 2000)
        ter = bin_all(TER, contig, 2000)
        p = PL[PL.contig == contig]
        pau = np.bincount((p.pauseSite // 500).astype(int), minlength=CHR_LEN[contig] // 500 + 1)
        ticks = np.arange(lo, hi + 1, 20000)

        axA = add_ax(fig, xa, base - 7.0, xb, base + 3.6)
        axA.set_ylim(base + 3.6, base - 7.0)
        draw_annotation(axA, contig, (lo, hi), base - 1.70, base + 1.70, base - 6.20, base - 2.80, base, 0.69, 1.03, 2.04, mm_per_bp)
        axA.vlines(ticks, base + 2.2, base + 3.0, color="#808080", lw=0.55, zorder=1)

        axs = [add_ax(fig, xa, y0, xb, y1) for (y0, y1) in pn["rows"]]
        k1 = np.arange(len(frac))
        sel = (k1 * 1000 + 1000 > lo - 2000) & (k1 * 1000 < hi + 2000)
        axs[0].plot(k1[sel] * 1000 + 500, frac[sel], color="#0000ff", alpha=0.7, lw=0.69)
        axs[0].set_ylim(0, 1)
        axs[0].set_yticks([0, 0.5, 1.0])
        axs[0].set_yticklabels(["0.0", "0.5", "1.0"])

        for ax, v, w, col, al in [(axs[1], ini, 2000, "#000000", 0.7), (axs[2], ter, 2000, "#a9a9a9", 0.7), (axs[3], pau, 500, "#a52a2a", 0.7)]:
            k = np.arange(len(v))
            s_ = (k * w + w > lo) & (k * w < hi)
            ax.bar(k[s_] * w, v[s_], width=w, align="edge", color=col, alpha=al, lw=0)
            vmax = v[s_].max()
            ax.set_ylim(0, max(vmax * 1.1, 5.5 if w == 500 else 1))
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=2, integer=True, steps=[1, 2, 5, 10]))

        for i, (ax, lab) in enumerate(zip(axs, ["Left Forks", "Initiation", "Termination", "Pause"])):
            ax.set_xlim(lo, hi)
            ax.set_xticks(ticks)
            ax.set_xticklabels([str(int(t // 1000)) for t in ticks] if i == 3 else [])
            ax.set_ylabel(lab, fontsize=6.9)
            ax.yaxis.set_label_coords((3.6 - xa) / (xb - xa), 0.5)
            ax.set_facecolor("white")
            data_axes.append(ax)

        fig.text(((xa + xb) / 2) / PW, 1 - (pn["rows"][3][1] + 7.0) / PH,
                 f"Chromosome {pn['roman']} (kb)", ha="center", va="baseline", fontsize=10, family="Arial")

        cr = ANN[(ANN.chromosome == contig) & (ANN.feature == pn["core"])].iloc[0]
        cx0 = xa + (cr.start - lo) * mm_per_bp
        cx1 = xa + (cr.end - lo) * mm_per_bp
        fig.add_artist(Rectangle((cx0 / PW, 1 - pn["rows"][3][1] / PH), (cx1 - cx0) / PW,
                                  (pn["rows"][3][1] - base) / PH, transform=fig.transFigure,
                                  fill=False, edgecolor="#808080", lw=0.568, linestyle=(0, (3, 1)), zorder=10))

    # panel B
    RID = "54e8ac8a-6e87-4363-8a99-e42e84053d54"
    pos = calls[RID + "_pos"]
    ml = calls[RID + "_ml"]
    rs = int(meta[meta.read_id == RID].start.iloc[0])
    re_ = int(meta[meta.read_id == RID].end.iloc[0])
    Lr = re_ - rs
    xlimB = (rs - 0.048 * Lr, re_ + 0.048 * Lr)
    bx0, bx1 = 107.88, 204.30
    mmpbB = (bx1 - bx0) / (xlimB[1] - xlimB[0])

    axB = add_ax(fig, bx0, 8.50, bx1, 32.85)
    axB.set_facecolor("none")
    axB.scatter(pos, ml / 255.0, s=1.1, color="#7f7f7f", alpha=0.30, lw=0, rasterized=True, zorder=1)
    hard = (ml >= 128)
    n = len(hard) // 300
    w = hard[:n * 300].reshape(n, 300).mean(1)
    st = pos[:n * 300:300]
    en = pos[299:n * 300:300]
    xs = np.empty(2 * n)
    ys = np.empty(2 * n)
    xs[0::2] = st
    xs[1::2] = en
    ys[0::2] = w
    ys[1::2] = w
    axB.plot(xs, ys, color="black", lw=0.9, zorder=3, solid_joinstyle="miter")

    evB = ev[ev.read == RID]
    YA = 0.978
    for r_ in evB.itertuples():
        if r_.kind in ("left_fork", "right_fork"):
            a_, b_ = (r_.e, r_.s) if r_.kind == "left_fork" else (r_.s, r_.e)
            col = "#b0cdff" if r_.kind == "left_fork" else "#fbbab6"
            axB.annotate("", xy=(b_, YA), xytext=(a_, YA),
                         arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.22",
                                        color=col, lw=1.56, shrinkA=0, shrinkB=0, mutation_scale=6), zorder=4)
    for r_ in evB.itertuples():
        if r_.kind == "initiation":
            axB.add_patch(Rectangle((r_.s, 0.987), r_.e - r_.s, 0.027, facecolor="black", edgecolor="none", zorder=6))
        elif r_.kind == "termination":
            axB.add_patch(Rectangle((r_.s, 0.987), r_.e - r_.s, 0.027, facecolor="#bebebe", edgecolor="none", zorder=5))

    pB = PL[PL.read_id == RID].pauseSite.values
    axB.plot(pB, [YA] * len(pB), marker="D", ms=2.6, mfc="#a52a2a", mec="#a52a2a", mew=0, lw=0, zorder=7)
    axB.set_xlim(*xlimB)
    axB.set_ylim(-0.053, 1.040)
    for sp in ("top", "right"):
        axB.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        axB.spines[sp].set_linewidth(1.07)
    axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axB.set_yticklabels(["0.00", "0.25", "0.50", "0.75", "1.00"])
    xt = np.arange(np.ceil(xlimB[0] / 10000) * 10000, xlimB[1], 10000)
    axB.set_xticks(xt)
    axB.set_xticklabels([str(int(t // 1000)) for t in xt])
    axB.tick_params(axis="both", labelsize=8.9, labelcolor="#4d4d4d", width=1.07, length=2.6, pad=2.0)

    axBA = add_ax(fig, bx0, 3.9, bx1, 8.5)
    axBA.set_ylim(8.5, 3.9)
    draw_annotation(axBA, "chrI", xlimB, 6.90, 8.30, 4.90, 6.10, 7.60, 0.5, 0.5, 0.84, mmpbB)

    # fix y-axis limits
    for a_ in data_axes:
        lab = a_.get_ylabel()
        hs = [p_.get_height() for p_ in a_.patches]
        if lab == "Initiation":
            a_.set_ylim(0, max(hs) * 1.05)
        elif lab == "Termination":
            a_.set_ylim(0, (int(max(hs)) // 10 + 1) * 10)
        elif lab == "Pause":
            a_.set_ylim(0, max(6.0, max(hs) * 1.1))
        if lab != "Left Forks":
            a_.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=2, integer=True, steps=[1, 2, 5, 10]))
        a_.yaxis.label.set_verticalalignment("center")

    # fix ylabel positions to match original
    orig_lab = {"C": (2.3, 4.5), "D": (2.3, 4.5), "E": (2.3, 4.5)}
    for letter, pn in PANELS.items():
        xa, xb = pn["x"]
        cx = sum(orig_lab[letter]) / 2
        for a_ in data_axes:
            bx = a_.get_position().x0 * PW
            yy = (1 - a_.get_position().y1) * PH
            if pn["rows"][0][0] - 1 < yy < pn["rows"][3][0] + 1:
                a_.yaxis.set_label_coords((cx - xa) / (xb - xa), 0.5)

    # set z-order
    for a_ in fig.axes:
        if not a_.axison:
            a_.set_zorder(6)
    for art in fig.artists:
        art.set_zorder(5)

    fig.savefig(OUTP + "_new_panels.svg", dpi=600)


# compose: merge new_panels.svg into skeleton.svg
def compose(new_svg, skeleton, out_svg, prefix="n5_"):
    nt = LET.parse(new_svg, LET.XMLParser(huge_tree=True))
    nr = nt.getroot()
    ids = {u.get("id") for u in nr.iter() if isinstance(u.tag, str) and u.get("id")}
    for u in nr.iter():
        if not isinstance(u.tag, str):
            continue
        if u.get("id"):
            u.set("id", prefix + u.get("id"))
        for a, v in list(u.attrib.items()):
            if a.endswith("href") and v.startswith("#") and v[1:] in ids:
                u.set(a, "#" + prefix + v[1:])
            elif "url(#" in v:
                u.set(a, re.sub(r"url\(#([^)]+)\)",
                                lambda m_: "url(#" + (prefix + m_.group(1) if m_.group(1) in ids else m_.group(1)) + ")", v))
    st = LET.parse(skeleton, LET.XMLParser(huge_tree=True))
    sr = st.getroot()
    lay = [e for e in sr if isinstance(e.tag, str) and LET.QName(e).localname == "g"][0]
    g = LET.Element(SVGNS + "g")
    g.set("id", "redrawn_panels_B_to_E")
    g.set("transform", "scale(%.8f)" % (25.4 / 72))
    g.set("style", "stroke-linejoin:round;stroke-linecap:butt")
    for c in list(nr):
        if not isinstance(c.tag, str):
            continue
        nm = LET.QName(c).localname
        if nm == "metadata":
            continue
        if nm == "defs" and len(c) == 1 and LET.QName(c[0]).localname == "style":
            continue
        g.append(c)
    lay.insert(0, g)
    st.write(out_svg, xml_declaration=True, encoding="UTF-8")


compose(OUTP + "_new_panels.svg", SKELETON, OUTP + ".svg")
print("panel B pauses:", sorted(int(v) for v in pB)); print("wrote", OUTP + ".svg")