"""Figure 4, panels B and C: redraw inside a copy of the submitted Fig4.svg (dataset IDS_65, AW2224 assembly).
NOT RE-RUN since the paths were made arguments (17 December 2026): the submitted Fig4.svg is not deposited.

usage: python Fig4_redraw.py <input_dir> <submitted Fig4.svg> <reads.npz> <reads_meta.json> <output prefix>
  input_dir     left_forks-, right_forks-, initiations-, terminations-IDS_65-R9-AW2224_assembly.bed and
                pauses-IDS_65-R9-AW2224_assembly.tsv (the pauses that pass the read-end rule; apply_read_end_rule.py)
  reads.npz, reads_meta.json   written by Fig4_extract_reads.py from IDS_65-R9-AW2224_assembly.mod.bam
Panel A, the panel letters, the "Progressing/Paused left fork" labels and arcs, the legend, the y-axis title, both
"Chromosome II (kb)" titles and the dashed guide lines are kept from the submitted file. The five embedded rasters
(four single-molecule plots, one panel C image), the vector red bars drawn over panel C and the two hand-placed
pause triangles are removed and redrawn on the measured geometry of the original. Needs lxml and cairosvg."""
import re, sys, json
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from lxml import etree as LET
import cairosvg

if len(sys.argv) != 6: sys.exit(__doc__)
IN, SRC, NPZ, META, OUTP = sys.argv[1].rstrip("/") + "/", *sys.argv[2:6]
PAUSE_LIST = IN + "pauses-IDS_65-R9-AW2224_assembly.tsv"
SVGNS = "{http://www.w3.org/2000/svg}"
PW, PH = 210.0, 297.0
CONTIG, CHRLEN = "chrII", 4584222
LO, HI = 2135000, 2195000                       # plotted region of the original (panels A, B data, C)

# ---------------------------------------------------------------- data
calls = np.load(NPZ); meta = json.load(open(META))
def loadf(f, kind):
    t = pd.read_csv(f, sep=r"\s+", header=None, usecols=range(8), names=["c", "s", "e", "read", "rc", "rs", "re", "st"])
    t["kind"] = kind
    return t[t.c == CONTIG]
LF = loadf(IN + "left_forks-IDS_65-R9-AW2224_assembly.bed", "left_fork")
RF = loadf(IN + "right_forks-IDS_65-R9-AW2224_assembly.bed", "right_fork")
INI = loadf(IN + "initiations-IDS_65-R9-AW2224_assembly.bed", "initiation")
TER = loadf(IN + "terminations-IDS_65-R9-AW2224_assembly.bed", "termination")
ev = pd.concat([LF, RF, INI, TER])
PL = pd.read_csv(PAUSE_LIST, sep="\t", comment="#")
PL = PL[PL.contig == CONTIG].copy()
dm = PL.detectIndex.str.extract(r"_(fwd|rev)_([LR])_\d+_\d+$")
PL["read_strand"], PL["fork"] = dm[0], dm[1]
assert PL.fork.notna().all()
# leading-strand read: rightward fork on a forward read or leftward fork on a reverse read
PL["strand_class"] = np.where(((PL.fork == "R") & (PL.read_strand == "fwd")) | ((PL.fork == "L") & (PL.read_strand == "rev")), "leading", "lagging")

def cov(b):
    d = np.zeros(CHRLEN + 2)
    np.add.at(d, b.s.values, 1); np.add.at(d, np.minimum(b.e.values, CHRLEN), -1)
    return np.add.reduceat(np.cumsum(d)[:CHRLEN], np.arange(0, CHRLEN, 1000))
l_, r_ = cov(LF), cov(RF)
frac = np.where(l_ + r_ > 0, l_ / np.maximum(l_ + r_, 1), np.nan)          # fraction of leftward-fork coverage, 1 kb windows
def mid_counts(b, w):
    return np.bincount((((b.s + b.e + 1) // 2) // w).astype(int), minlength=CHRLEN // w + 1)
ini, ter = mid_counts(INI, 2000), mid_counts(TER, 2000)                    # midpoints, 2 kb windows from 0
def pc(sel):
    return np.bincount((PL.pauseSite[sel] // 500).astype(int), minlength=CHRLEN // 500 + 1)   # 500 bp windows from 0
PAU = {"leading": pc(PL.strand_class == "leading"), "lagging": pc(PL.strand_class == "lagging"),
       "left": pc(PL.fork == "L"), "right": pc(PL.fork == "R")}

# ---------------------------------------------------------------- geometry measured on the original (page mm)
XB_2140, XB_SCALE = 35.296, 1.49766             # panel B: page x of 2,140 kb and mm per kb (bottom sub-panel of the original)
XLIM_B = (2132000, 2198000)
def xb(bp):
    return XB_2140 + (bp / 1000 - 2140) * XB_SCALE
# drawn order top -> bottom, with page y of BrdU = 1.00 and of BrdU = 0.00 in each original raster
MOLS = [("fe381ba4-e800-4441-9b02-0d84fd5c1cc6", 43.916, 66.848),
        ("5081ecbb-dba7-4209-af97-a773782e2120", 70.865, 93.798),
        ("e6ce34c5-9d50-414b-8a8b-cdfbf1d72d14", 98.290, 121.222),
        ("6e1cb823-56ef-4f23-ad46-b1295cd193d4", 124.674, 147.587)]
XC = (24.04, 122.23)                            # panel C frame (2,135-2,195 kb)
ROWS_C = [("Left forks", 161.12, 173.21), ("Initiation", 179.73, 191.83), ("Termination", 198.34, 210.51),
          ("Leading\npause", 217.03, 229.14), ("Lagging\npause", 235.61, 247.72), ("Left\npause", 254.24, 266.42),
          ("Right\npause", 272.92, 285.02)]

def add_ax(fig, x0, y0, x1, y1, **kw):
    return fig.add_axes([x0 / PW, 1 - y1 / PH, (x1 - x0) / PW, (y1 - y0) / PH], **kw)

rc = {**mpl.rcParamsDefault, "svg.fonttype": "path", "font.family": "DejaVu Sans", "savefig.transparent": True}
triangles, molrows, clipped = [], [], []
with mpl.rc_context(rc=rc):
    fig = plt.figure(figsize=(PW / 25.4, PH / 25.4)); fig.patch.set_alpha(0)
    # ------------------------------------------------------------ panel B
    for k, (rid, y1, y0) in enumerate(MOLS):
        h = y0 - y1
        ax = add_ax(fig, xb(XLIM_B[0]), y1 - 0.05 * h, xb(XLIM_B[1]), y0 + 0.05 * h)
        ax.set_facecolor("none")
        pos, ml = calls[rid + "_pos"], calls[rid + "_ml"]
        inreg = (pos >= LO) & (pos <= HI)
        ax.scatter(pos[inreg], ml[inreg] / 255.0, s=1.1, color="#7f7f7f", alpha=0.30, lw=0, rasterized=True, zorder=1)
        hard = ml >= 128
        n = len(hard) // 300                    # non-overlapping windows of 300 thymidines from the left end of the read
        w = hard[:n * 300].reshape(n, 300).mean(1)
        st, en = pos[:n * 300:300], pos[299:n * 300:300]
        xs = np.empty(2 * n); ys = np.empty(2 * n)
        xs[0::2], xs[1::2], ys[0::2], ys[1::2] = st, en, w, w
        beyond = np.where(xs > HI)[0]
        if len(beyond):                         # cut the line at the edge of the plotted region
            j = beyond[0]
            xs, ys = (np.append(xs[:j], HI), np.append(ys[:j], ys[j])) if j % 2 == 1 else (xs[:j], ys[:j])
        ax.plot(xs, ys, color="black", lw=0.8, zorder=3, solid_joinstyle="miter")
        e_ = ev[ev.read == rid]
        YA, drawn, skipped = 0.980, [], []
        for q in e_.itertuples():
            inside = (q.s >= LO) and (q.e <= HI)   # the original shows only features lying wholly inside the plotted region
            (drawn if inside else skipped).append(f"{q.kind}:{q.s}-{q.e}")
            if not inside:
                continue
            if q.kind in ("left_fork", "right_fork"):
                a_, b_ = (q.e, q.s) if q.kind == "left_fork" else (q.s, q.e)
                ax.annotate("", xy=(b_, YA), xytext=(a_, YA),
                            arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.22",
                                            color="#b0cdff" if q.kind == "left_fork" else "#fbbab6",
                                            lw=1.6, shrinkA=0, shrinkB=0, mutation_scale=6), zorder=4)
            else:
                ax.add_patch(Rectangle((q.s, 0.987), q.e - q.s, 0.027, edgecolor="none", zorder=6 if q.kind == "initiation" else 5,
                                       facecolor="black" if q.kind == "initiation" else "#bebebe"))
        pm = PL[PL.read_id == rid]
        for q in pm.itertuples():
            cx = xb(q.pauseSite)
            if q.strand_class == "lagging":        # pink, pointing down (size and height of original polygon37882)
                pts, colr = [(cx - 1.29, y1 - 0.99), (cx + 1.29, y1 - 0.99), (cx, y1 + 1.24)], "#f984ef"
            else:                                  # green, pointing up (size and height of original polygon37884)
                pts, colr = [(cx - 1.24, y1 + 0.986), (cx + 1.24, y1 + 0.986), (cx, y1 - 1.154)], "#90ee90"
            triangles.append((pts, colr, f"pause_{rid[:8]}_{q.pauseSite}_{q.strand_class}"))
        molrows.append(dict(drawn_position=k + 1, read_id=rid, read_start_0based=meta[rid]["start"], read_end=meta[rid]["end"],
                            read_strand="-" if meta[rid]["rev"] else "+", features_drawn="; ".join(drawn),
                            features_not_drawn_outside_region="; ".join(skipped),
                            pauses_drawn="; ".join(f"{q.pauseSite} ({'leftward' if q.fork == 'L' else 'rightward'} fork, {q.strand_class})" for q in pm.itertuples())))
        ax.set_xlim(*XLIM_B); ax.set_ylim(-0.05, 1.05)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_linewidth(1.10)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_yticklabels(["0.00", "0.25", "0.50", "0.75", "1.00"])
        ax.set_xticks([2140000, 2160000, 2180000]); ax.set_xticklabels(["2140", "2160", "2180"] if k == 3 else [])
        ax.tick_params(axis="both", labelsize=8.9, labelcolor="#4d4d4d", color="#333333", width=1.10, length=2.3, pad=2.0)
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            t.set_family("Arial")
    # ------------------------------------------------------------ panel C
    K = 0.883                                   # page points per point of the original 300 dpi matplotlib image
    spec = [("line", None, (0, 1), [0, 1], None), ("bar", (ini, 2000), (0, 30), [0, 25], "#000000"),
            ("bar", (ter, 2000), (0, 20), [0, 20], "#a9a9a9"), ("bar", (PAU["leading"], 500), (0, 15), [0, 10], "#90ee90"),
            ("bar", (PAU["lagging"], 500), (0, 15), [0, 10], "#ffc0cb"), ("bar", (PAU["left"], 500), (0, 15), [0, 10], "#0000ff"),
            ("bar", (PAU["right"], 500), (0, 15), [0, 10], "#ff0000")]
    for i, ((lab, ya, yb_), (kind, dat, yl, yt, colr)) in enumerate(zip(ROWS_C, spec)):
        ax = add_ax(fig, XC[0], ya, XC[1], yb_); ax.set_facecolor("none")
        if kind == "line":
            k1 = np.arange(len(frac)); s_ = (k1 * 1000 + 1000 > LO - 2000) & (k1 * 1000 < HI + 2000)
            ax.plot(k1[s_] * 1000 + 500, frac[s_], color="#0000ff", lw=1.0 * K)
        else:
            v, w_ = dat
            kk = np.arange(len(v)); s_ = (kk * w_ + w_ > LO) & (kk * w_ < HI)
            # bars at their true windows (left edge k*w), drawn as one stepped area so that adjacent bars leave no seam
            ax.fill_between(np.append(kk[s_] * w_, kk[s_][-1] * w_ + w_), np.append(v[s_], v[s_][-1]), step="post", color=colr, lw=0)
            if v[s_].max() > yl[1]:
                clipped.append((lab.replace("\n", " "), int(v[s_].max()), yl[1]))
        for g_ in (2163000, 2163500):
            ax.axvline(g_, color="black", lw=0.5 * K, ls=(0, (3.7, 1.6)), zorder=5)
        ax.set_xlim(LO, HI); ax.set_ylim(*yl); ax.set_yticks(yt)
        ax.set_xticks(np.arange(LO, HI + 1, 10000)); ax.set_xticklabels([str(t // 1000) for t in range(LO, HI + 1, 10000)] if i == 6 else [])
        ax.set_ylabel(lab, fontsize=10 * K, labelpad=4 * K)
        ax.tick_params(axis="both", labelsize=10 * K, width=0.8 * K, length=3.5 * K, pad=3.5 * K)
        for sp in ax.spines.values():
            sp.set_linewidth(0.8 * K)
    fig.savefig(OUTP + "_new_panels.svg", dpi=600)
    plt.close(fig)

# ---------------------------------------------------------------- skeleton: original minus what is redrawn
def make_skeleton(src):
    t = LET.parse(src, LET.XMLParser(huge_tree=True)); r = t.getroot()
    removed = {"image": 0, "red_patch": 0, "triangle": 0}
    for e in list(r.iter()):
        if not isinstance(e.tag, str):
            continue
        i = e.get("id") or ""; nm = LET.QName(e).localname
        if nm == "image" and i in ("image19032", "image17192", "image17431", "image37721", "image37729"):
            removed["image"] += 1; e.getparent().remove(e)
        elif nm == "g" and i.startswith("patch_") and (e.get("transform") or "").startswith("matrix(0.31169259"):
            removed["red_patch"] += 1; e.getparent().remove(e)
        elif i in ("polygon37882", "polygon37884"):
            removed["triangle"] += 1; e.getparent().remove(e)
    assert removed == {"image": 5, "red_patch": 103, "triangle": 2}, removed
    defs = [d for d in r if isinstance(d.tag, str) and LET.QName(d).localname == "defs"]
    byid = {c.get("id"): c for d in defs for c in d if isinstance(c.tag, str) and c.get("id")}
    def refs(el):
        out = set()
        for u in el.iter():
            if not isinstance(u.tag, str):
                continue
            for a, v in u.attrib.items():
                if a.endswith("href") and v.startswith("#"):
                    out.add(v[1:])
                out.update(re.findall(r"url\(#([^)]+)\)", v))
        return out
    need = set()
    for c in r:
        if isinstance(c.tag, str) and LET.QName(c).localname != "defs":
            need |= refs(c)
    stack = list(need)
    while stack:
        k = stack.pop()
        if k in byid:
            for k2 in refs(byid[k]):
                if k2 not in need:
                    need.add(k2); stack.append(k2)
    for d in defs:
        for c in list(d):
            if isinstance(c.tag, str) and c.get("id") in byid and c.get("id") not in need:
                d.remove(c)
    return t

def compose(new_svg, skel, out_svg, prefix="n4_"):
    nr = LET.parse(new_svg, LET.XMLParser(huge_tree=True)).getroot()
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
                u.set(a, re.sub(r"url\(#([^)]+)\)", lambda m_: "url(#" + (prefix + m_.group(1) if m_.group(1) in ids else m_.group(1)) + ")", v))
    sr = skel.getroot()
    lay = [e for e in sr.iter() if isinstance(e.tag, str) and e.get("id") == "g189901"][0]
    anc = lay
    while anc is not None:                       # the insertion point must be in untransformed page millimetres
        assert not anc.get("transform"), (anc.get("id"), anc.get("transform"))
        anc = anc.getparent()
    g = LET.Element(SVGNS + "g"); g.set("id", "redrawn_panels_B_C"); g.set("transform", "scale(%.8f)" % (25.4 / 72))
    g.set("style", "stroke-linejoin:round;stroke-linecap:butt")
    for c in list(nr):
        if not isinstance(c.tag, str):
            continue
        nm = LET.QName(c).localname
        if nm == "metadata" or (nm == "defs" and len(c) == 1 and LET.QName(c[0]).localname == "style"):
            continue
        g.append(c)
    lay.insert(0, g)                             # beneath the kept labels, legend and guide lines
    gt = LET.Element(SVGNS + "g"); gt.set("id", "redrawn_pause_triangles")
    for pts, colr, pid in triangles:             # on top, as the original triangles were
        p = LET.SubElement(gt, SVGNS + "polygon")
        p.set("id", pid); p.set("points", " ".join("%.3f,%.3f" % xy for xy in pts)); p.set("style", f"fill:{colr};stroke:none")
    lay.append(gt)
    skel.write(out_svg, xml_declaration=True, encoding="UTF-8")

compose(OUTP + "_new_panels.svg", make_skeleton(SRC), OUTP + ".svg")
cairosvg.svg2png(url=OUTP + ".svg", write_to=OUTP + ".png", output_width=2480, output_height=3508, unsafe=True, background_color="white")

# ---------------------------------------------------------------- numbers behind the drawing
pd.DataFrame(molrows).to_csv(OUTP + "_panelB_molecules.tsv", sep="\t", index=False)
k5 = np.arange(LO // 500, HI // 500)
pd.DataFrame({"contig": CONTIG, "start": k5 * 500, "end": k5 * 500 + 500, **{f"{n_}_pauses": PAU[n_][k5] for n_ in PAU}}).to_csv(OUTP + "_panelC_pause_counts_500bp.tsv", sep="\t", index=False)
k2 = np.arange(LO // 2000, HI // 2000 + 1)
pd.DataFrame({"contig": CONTIG, "start": k2 * 2000, "end": k2 * 2000 + 2000, "initiations": ini[k2], "terminations": ter[k2]}).to_csv(OUTP + "_panelC_ini_ter_2kb.tsv", sep="\t", index=False)
k1 = np.arange(LO // 1000, HI // 1000)
pd.DataFrame({"contig": CONTIG, "start": k1 * 1000, "end": k1 * 1000 + 1000, "fraction_leftward": np.round(frac[k1], 4)}).to_csv(OUTP + "_panelC_fraction_leftward_1kb.tsv", sep="\t", index=False)
print("pauses on chrII in list:", len(PL), "| in plotted region:", int(((PL.pauseSite >= LO) & (PL.pauseSite < HI)).sum()))
print("triangles drawn:", [t[2] for t in triangles])
print("bars taller than the original axis limit (clipped):", clipped)
