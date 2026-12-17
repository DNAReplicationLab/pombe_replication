#!/usr/bin/env python3
"""
Figure 3C (IDS_65) and Supplementary Figure S6C (IDS_126): normalised pause count per rDNA unit, for pauses detected on
the leading strand, on the lagging strand, on leftward-moving forks and on rightward-moving forks.

The four tracks of a dataset are drawn as bars on one y-axis that is high enough for the tallest bin, so that no bin is
left out; an inset in the leading- and lagging-strand panels repeats the replication fork barrier region (6-7.5 kb).

USAGE
  python Fig3C_Supp_Fig6C_rDNA_pause_tracks.py /path/to/input_dir /path/to/output_dir

INPUT FILES (in input_dir; <ds> = IDS_65 and IDS_126)
  count_leading_pauses-<ds>-R9-rDNA.bedgraph     normalised pause count in 13 bp windows of one rDNA unit (output of
  count_lagging_pauses-<ds>-R9-rDNA.bedgraph     rDNA_pause_coverage.sh of the fork_arrest repository): pauses in the
  count_left_pauses-<ds>-R9-rDNA.bedgraph        window / (reads covering the window x 13 bp) x 10^6
  count_right_pauses-<ds>-R9-rDNA.bedgraph
  leading_pauses-<ds>-R9-rDNA.bed                optional: one row per pause (pauseFile_lead.bed / pauseFile_lag.bed of
  lagging_pauses-<ds>-R9-rDNA.bed                rDNA_pause_coverage.sh). If both are present, n (number of pauses) is
                                                 written in each panel and the tracks are checked against the lists.

OUTPUT FILES (written to output_dir)
  Fig3C_rDNA_pause_tracks-IDS_65.png, .svg
  Supp_Fig6C_rDNA_pause_tracks-IDS_126.png, .svg
  Fig3C_Supp_Fig6C_rDNA_pause_tracks.tsv         the plotted values (one row per 13 bp window and dataset)

CHECKS made on the tracks (the script stops if one fails)
  - the four tracks of a dataset are on the same windows;
  - leading + lagging = left + right in every window (each pause is in one track of each pair), to within rounding.
    A track that is on another scale (for example one not divided by the 13 bp window length) fails this check.

REQUIREMENTS  python >= 3.9, numpy, pandas, matplotlib
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) != 3: sys.exit(__doc__)
IN, OUT = [a.rstrip("/") + "/" for a in sys.argv[1:3]]; os.makedirs(OUT, exist_ok=True)
FIGS = {"IDS_65": "Fig3C_rDNA_pause_tracks-IDS_65", "IDS_126": "Supp_Fig6C_rDNA_pause_tracks-IDS_126"}
TRACKS = [("leading", "Leading strand", "#90ee90"), ("lagging", "Lagging strand", "#ffc0cb"), ("left", "Left fork", "#619cff"), ("right", "Right fork", "#f8766d")]
RFB = (6.0, 7.5)                                  # region repeated in the insets (kb)
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8, "axes.linewidth": 0.75,
                     "xtick.major.width": 0.75, "ytick.major.width": 0.75, "svg.fonttype": "none", "pdf.fonttype": 42})

def read_track(ds, kind):
    """one track; comment lines (#) and any track or browser header line are skipped."""
    rows = [l.split() for l in open(IN + f"count_{kind}_pauses-{ds}-R9-rDNA.bedgraph") if l.strip() and not l.startswith(("#", "track", "browser"))]
    assert all(len(r) == 4 for r in rows), f"{ds} {kind}: a data line does not have four columns"
    t = pd.DataFrame(rows, columns=["contig", "start", "end", "value"]); return t.astype({"start": int, "end": int, "value": float})

def n_pauses(ds):
    """number of pauses per track from the per-pause lists (direction = the L or R in the pause name), or None."""
    f = {k: IN + f"{k}_pauses-{ds}-R9-rDNA.bed" for k in ("leading", "lagging")}
    if not all(os.path.exists(v) for v in f.values()): return None
    n = {}; d = []
    for k, v in f.items():
        b = pd.read_csv(v, sep="\t", header=None, comment="#"); n[k] = len(b); d.append(b[6].astype(str).str.extract(r"_(?:fwd|rev)_([LR])_\d+_\d+$")[0])
    d = pd.concat(d); assert d.notna().all(), "column 7 of the per-pause lists must hold the pause name"
    n["left"] = int((d == "L").sum()); n["right"] = int((d == "R").sum()); return n

rows = []
for ds, name in FIGS.items():
    missing = [k for k, _, _ in TRACKS if not os.path.exists(IN + f"count_{k}_pauses-{ds}-R9-rDNA.bedgraph")]
    if missing: print(f"{ds}: skipped, no track for {', '.join(missing)}"); continue
    T = {k: read_track(ds, k) for k, _, _ in TRACKS}; ref = T["leading"]
    for k in T: assert len(T[k]) == len(ref) and (T[k].start.values == ref.start.values).all() and (T[k].end.values == ref.end.values).all(), f"{ds}: the {k} track is not on the windows of the leading track"
    a = ref.value.values + T["lagging"].value.values; b = T["left"].value.values + T["right"].value.values
    assert np.allclose(a, b, rtol=1e-3, atol=1e-3), f"{ds}: leading + lagging differs from left + right in {int((~np.isclose(a, b, rtol=1e-3, atol=1e-3)).sum())} windows (are the four tracks on one scale?)"
    n = n_pauses(ds); x = (ref.start.values + ref.end.values) / 2e3; width = (ref.end.values - ref.start.values) / 1e3; unit_kb = ref.end.max() / 1e3
    if n is not None:      # every pause adds the same amount to a track wherever read coverage is uniform, so the track sums must be in the ratio of the pause numbers
        sums = {k: T[k].value.sum() for k in T}; per = {k: sums[k] / n[k] for k in T}
        assert max(per.values()) / min(per.values()) < 1.25, f"{ds}: track sum per pause differs between tracks {per}"
    top = max(T[k].value.max() for k in T); step = 10 if top <= 60 else 20; ymax = step * (int(top // step) + 1)
    fig, axes = plt.subplots(4, 1, figsize=(3.3, 4.6), sharex=True, sharey=True); fig.subplots_adjust(left=0.17, right=0.985, top=0.99, bottom=0.10, hspace=0.07)
    for ax, (k, label, colour) in zip(axes, TRACKS):
        v = T[k].value.values
        ax.bar(x, v, width=width * 3.9, color=colour, alpha=0.8, linewidth=0)          # bars drawn wider than one window so that single bins are visible at print size
        ax.set_xlim(-0.05 * unit_kb, 1.05 * unit_kb); ax.set_ylim(0, ymax); ax.set_yticks(np.arange(0, ymax, step))
        ax.text(0.02, 0.93, label + (f"\nn = {n[k]}" if n is not None else ""), transform=ax.transAxes, va="top", ha="left", fontsize=8, linespacing=1.3)
        if k in ("leading", "lagging"):
            ins = ax.inset_axes([0.66, 0.52, 0.32, 0.44]); m = (x >= RFB[0]) & (x <= RFB[1])
            ins.bar(x[m], v[m], width=width[m], color=colour, alpha=0.8, linewidth=0); ins.set_xlim(*RFB); ins.set_ylim(0, ymax)
            ins.set_xticks([6, 6.5, 7, 7.5]); ins.set_xticklabels(["6", "6.5", "7", "7.5"], fontsize=6); ins.set_yticks([0, ymax]); ins.tick_params(labelsize=6, length=2, pad=1.5)
        for i in range(len(v)): rows.append((ds, k, int(ref.start.values[i]), int(ref.end.values[i]), float(v[i])))
        print(f"{ds} {k:8s} n = {n[k] if n is not None else 'not given'}; tallest window {v.max():.1f}; windows above 20: {int((v > 20).sum())}")
    axes[-1].set_xlabel("Position in rDNA unit (kb)"); fig.text(0.02, 0.545, "Normalised pause count", rotation=90, va="center", ha="left", fontsize=8)
    fig.savefig(OUT + name + ".png", dpi=400, facecolor="white"); fig.savefig(OUT + name + ".svg"); plt.close(fig)
pd.DataFrame(rows, columns=["dataset", "track", "start", "end", "normalised_pause_count"]).to_csv(OUT + "Fig3C_Supp_Fig6C_rDNA_pause_tracks.tsv", sep="\t", index=False)
print("wrote figures and table to", OUT)
