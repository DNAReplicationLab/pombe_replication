#!/usr/bin/env python3
"""
Supplementary Figure S7, panels D and E, and the MPS1 numbers quoted in the Results: frequency of fork pausing at
MPS1 (mating-type locus), observed and corrected for the forks on which a pause could not have been detected.

This script writes the tables; Supp_Fig7_plot.py draws the figure from them.

USAGE
  python Supp_Fig7D-E_MPS1_pause_frequency.py /path/to/input_dir /path/to/output_dir

INPUT FILES (all in input_dir; <ds> = IDS_52, IDS_65 and IDS_126)
  <ds>-R9-AW2224_assembly.mod.bam (+ index)        BrdU probability at every thymidine of every read (DNAscent mod.bam);
                                                   only reads overlapping chrII:2,161,000-2,165,500 are read.
                                                   Index first with: samtools index <file>
  pauses-<ds>-R9-AW2224_assembly.tsv               one row per called pause (the pauseList_processed table written by
                                                   the pause-detection pipeline); columns used: contig, pauseSite,
                                                   read_id, step, abs_step_normalized_by_sd
  left_forks-<ds>-R9-AW2224_assembly.bed           forkSense leftward-moving forks (one row per fork)
  right_forks-<ds>-R9-AW2224_assembly.bed          forkSense rightward-moving forks (one row per fork)

OUTPUT FILES (written to output_dir)
  Supp_Fig7D-E_MPS1_pause_frequency.tsv            per dataset: leftward-moving forks with and without a pause, forks
                                                   without a pause on which one would have been detected, observed
                                                   and corrected percentage with confidence intervals (panels D, E)
  Supp_Fig7D-E_MPS1_per_molecule.tsv               one row per molecule across MPS1 (source data)
  Supp_Fig7D-E_MPS1_fork_direction.tsv             leftward- and rightward-moving forks at MPS1, all molecules
  Supp_Fig7D-E_MPS1_pause_length_sensitivity.tsv   corrected percentage as a function of the assumed pause length
  Supp_Fig7D-E_MPS1_pause_caller_parameters.tsv    pause-calling settings and agreement with the pipeline's calls

METHODS
  1. Pause test, as in the pause-detection pipeline: at every thymidine, step = BrdU fraction (probability >= 0.5) in
     the W thymidines to the left minus that in the W thymidines to the right; peaks of |step| at least DIST thymidines
     apart are called if |step| >= 3 SD, where SD is the standard deviation of step sizes recorded by the pipeline
     (median of |step| / abs_step_normalized_by_sd). W and DIST per dataset are set in SETTINGS below. The pipeline
     tested only molecules with an aligned length >= 30 kb and a mean BrdU fraction >= 0.05.
  2. Every molecule spanning the imprint site (chrII:2,163,219) is classified by its forkSense fork calls (a molecule
     with a leftward-moving fork overlapping chrII:2,162,500-2,164,000 is a leftward-moving fork at MPS1). A pause at
     MPS1 is a pause with a negative step (leftward-moving fork) within chrII:2,162,500-2,164,000.
  3. Simulated pauses: for each leftward molecule without a pause, BrdU calls between the end of the fork and the
     imprint site are shifted by the distance L the fork would have travelled during the pause (calls beyond the end of
     the fork are set to the BrdU fraction of unlabelled molecules) and the test of step 1 is repeated.
  4. The length of each observed pause is estimated as the shortest L at which molecules without a pause and with a
     similar BrdU fraction before MPS1 (+/-0.10) reach the BrdU fraction observed after the pause. The corrected
     percentage is paused / (paused + expected number of unpaused forks on which a pause of the observed lengths would
     have been detected). Confidence intervals: Wilson (observed) and 4,000 bootstrap resamples of molecules (corrected).
  5. Read-end rule: as for the genome-wide pause lists used in the manuscript, a pause counts only if it lies more than
     5 kb from both alignment ends of the molecule. The rule is applied to the observed pauses and to the simulated
     pauses (a simulated pause is detectable only if it is called and passes the rule). The pause lists in input_dir
     must hold the pauses that pass the rule (made by apply_read_end_rule.py).

All input files must be in the coordinates of reference_AW2224_assembly.fasta.
REQUIREMENTS  python >= 3.9, numpy, pandas, scipy, pysam
"""
import sys, os, numpy as np, pandas as pd, pysam
from scipy.signal import find_peaks
if len(sys.argv) != 3: sys.exit(__doc__)
IN, OUT = [a.rstrip('/') + '/' for a in sys.argv[1:3]]; os.makedirs(OUT, exist_ok=True)
PAUSE_END_BP = 5000                                       # read-end rule: a pause must lie more than this far from both alignment ends
DS = ['IDS_52', 'IDS_65', 'IDS_126']
# pause-calling settings of each dataset: window = 3 x UNIT thymidines either side, minimum peak spacing = DISTU x UNIT thymidines
SETTINGS = {'IDS_52': dict(UNIT=300, DISTU=3), 'IDS_65': dict(UNIT=300, DISTU=3), 'IDS_126': dict(UNIT=300, DISTU=3)}
CHROM = 'chrII'; REGION = (2161000, 2165500)              # reads overlapping this interval are analysed
S0 = 2163219                                              # imprint site
DWIN = (2162500, 2164000)                                 # window in which a pause is counted as a pause at MPS1
LF = np.arange(0, 20001, 500); LSHOW = (2000, 4000, 6000, 8000, 12000)       # simulated pause lengths (bp of fork travel)
BED = ['chrom', 'fs', 'fe', 'read', 'rchrom', 'rs', 're', 'strand']

def read_modbam_region(bam, chrom, start, end):
    """BrdU calls of every primary alignment overlapping the region.
    Returns ids, rstart, rend, offsets (len n+1), pos (reference coordinate of each thymidine, ascending) and
    brdu (1 if the BrdU probability is >= 0.5, i.e. ML >= 128)."""
    ids = []; rs = []; re_ = []; off = [0]; P = []; Bq = []; rv = []
    with pysam.AlignmentFile(bam) as fh:
        for a in fh.fetch(chrom, start, end):
            if a.flag & 0x900: continue                                   # secondary or supplementary alignment
            mb = a.modified_bases
            if not mb: continue
            calls = next(iter(mb.values()))
            q = np.fromiter((c[0] for c in calls), dtype=np.int64, count=len(calls))
            ml = np.fromiter((c[1] for c in calls), dtype=np.int16, count=len(calls))
            ref = np.array([-1 if r is None else r for r in a.get_reference_positions(full_length=True)], dtype=np.int64)
            p = ref[q]; keep = p >= 0
            p = p[keep]; b = (ml[keep] >= 128).astype(np.uint8)
            o = np.argsort(p, kind='stable'); p = p[o]; b = b[o]
            ids.append(a.query_name); rs.append(a.reference_start); re_.append(a.reference_end); rv.append(a.is_reverse)
            P.append(p.astype(np.int32)); Bq.append(b); off.append(off[-1] + len(p))
    return dict(ids=np.array(ids), reverse=np.array(rv, dtype=bool), rstart=np.array(rs, dtype=np.int32), rend=np.array(re_, dtype=np.int32), offsets=np.array(off, dtype=np.int64),
                pos=np.concatenate(P) if P else np.zeros(0, np.int32), brdu=np.concatenate(Bq) if Bq else np.zeros(0, np.uint8))

def step_profile(x, W):
    n = len(x)
    if n < 2 * W + 1: return np.zeros(0, int), np.zeros(0)
    c = np.concatenate([[0], np.cumsum(x, dtype=float)]); j = np.arange(W, n - W + 1)
    return j, ((c[j] - c[j - W]) - (c[j + W] - c[j])) / W
def call(x, P):
    j, s = step_profile(x, P['W'])
    if len(s) == 0: return np.zeros(0, int), np.zeros(0)
    pk, _ = find_peaks(np.abs(s), distance=P['dist']); pk = pk[np.abs(s[pk]) >= P['thr']]
    return j[pk], s[pk]
def passes_read_end(pos, j, reverse, read_start, read_end):
    """Read-end rule for a step at thymidine index j. The pipeline reports the pause site as the reference coordinate of
    that thymidine, minus 5 for reverse-strand reads (DNAscent detect convention), and keeps the pause if the site is
    more than PAUSE_END_BP from both alignment ends (column keep_if_pause_not_close_to_end of pauseList_processed)."""
    site = int(pos[min(j, len(pos) - 1)]) - (5 if reverse else 0)
    return not (site - read_start <= PAUSE_END_BP or read_end - site <= PAUSE_END_BP)
def call_in_window(x, pos, P, meta=None):
    """Largest leftward step called in the MPS1 window. With meta = (reverse, read_start, read_end) only calls that pass
    the read-end rule count."""
    jj, ss = call(x, P)
    if not len(jj): return None
    mp = pos[np.minimum(jj, len(pos) - 1)]; k = (mp >= DWIN[0]) & (mp < DWIN[1]) & (ss < 0)
    if not k.any(): return None
    W = P['W']; jk = jj[k]; sk = ss[k]; order = np.argsort(-np.abs(sk), kind='stable')
    def res(b): j = jk[b]; return dict(pos=int(pos[min(j, len(pos) - 1)]), step=float(sk[b]), pre=float(x[j:j + W].mean()), post=float(x[j - W:j].mean()), n_called=int(k.sum()))
    if meta is None: return res(order[0])
    for b in order:
        if passes_read_end(pos, jk[b], *meta): return res(b)
    return None
def largest_call(x, pos, P, meta):
    """the largest leftward step in the MPS1 window and whether it passes the read-end rule (for the per-molecule table)."""
    c = call_in_window(x, pos, P)
    if c is None: return None
    jj, ss = call(x, P); mp = pos[np.minimum(jj, len(pos) - 1)]; k = (mp >= DWIN[0]) & (mp < DWIN[1]) & (ss < 0); j = jj[k][np.abs(ss[k]).argmax()]
    return dict(ok=passes_read_end(pos, j, *meta), pos=c['pos'], step=c['step'])
def implant(x, pos, fs, L, fill):
    xf = x.astype(float).copy(); j0 = np.searchsorted(pos, S0); jt = np.searchsorted(pos, fs)
    if jt >= j0 or L == 0: return xf
    m = j0 - np.searchsorted(pos, S0 - L); src = np.arange(jt, j0) - m
    xf[jt:j0] = np.where(src >= jt, x[np.maximum(src, jt)], fill)
    return xf
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return c - h, c + h

rng = np.random.default_rng(20261117); summ = []; mols = []; curves = []; params = []; fdir = []
for ds in DS:
    z = read_modbam_region(IN + f'{ds}-R9-AW2224_assembly.mod.bam', CHROM, *REGION)
    pp = pd.read_csv(IN + f'pauses-{ds}-R9-AW2224_assembly.tsv', sep='\t', comment='#')
    sd = float(np.median(pp.step.abs() / pp.abs_step_normalized_by_sd))        # |step| / (|step| in SD units) = the SD used by the pipeline
    assert pp.keep_if_pause_not_close_to_end.all(), 'the pause lists in input_dir must hold only pauses that pass the read-end rule (apply_read_end_rule.py)'
    P = dict(W=3 * SETTINGS[ds]['UNIT'], dist=SETTINGS[ds]['DISTU'] * SETTINGS[ds]['UNIT'], thr=3 * sd); W = P['W']
    # forkSense forks on chrII, leftward forks first: where a leftward and a rightward fork of one molecule both overlap
    # the MPS1 window, the molecule is classified by its leftward fork (the direction on which MPS1 acts)
    e = pd.concat([pd.read_csv(IN + f'{side}_forks-{ds}-R9-AW2224_assembly.bed', sep=r'\s+', header=None, names=BED).assign(d=d_)
                   for side, d_ in (('left', 'L'), ('right', 'R'))], ignore_index=True)
    e = e[e.chrom == CHROM][['read', 'd', 'fs', 'fe']].drop_duplicates().sort_values(['d', 'fs', 'fe'], kind='stable').reset_index(drop=True)
    # fork direction at MPS1, all molecules
    ov = e[(e.fs < DWIN[1]) & (e.fe > DWIN[0])]; nL, nR = int((ov.d == 'L').sum()), int((ov.d == 'R').sum())
    fdir.append(dict(dataset=ds, window=f'{CHROM}:{DWIN[0]:,}-{DWIN[1]:,}', leftward_forks=nL, rightward_forks=nR, pct_leftward=round(100 * nL / (nL + nR), 1)))
    fk = dict(tuple(e[e.read.isin(set(z['ids']))].groupby('read')))
    pz = pp[(pp.contig == CHROM) & (pp.pauseSite >= DWIN[0]) & (pp.pauseSite < DWIN[1])]; pzn = pz.groupby('read_id').size().to_dict()
    rows = []; unl = []
    for i, rid in enumerate(z['ids']):
        a, b = z['offsets'][i], z['offsets'][i + 1]; pos = z['pos'][a:b]; x = z['brdu'][a:b]; n = len(pos); mean = float(x.mean())
        if mean < 0.02: unl.append(mean)
        meta = (bool(z['reverse'][i]), int(z['rstart'][i]), int(z['rend'][i]))
        j0 = int(np.searchsorted(pos, S0)); c = call_in_window(x.astype(float), pos, P, meta)
        c0 = largest_call(x.astype(float), pos, P, meta)
        f = fk.get(rid); cls = 'no_fork_call'; fs = fe = -1
        if f is not None:
            ov = f[(f.fs < DWIN[1]) & (f.fe > DWIN[0])]
            if len(ov): r = ov.iloc[0]; cls = 'leftward_fork_at_site' if r.d == 'L' else 'rightward_fork_at_site'; fs, fe = r.fs, r.fe
            else:
                left = f[f.fe <= DWIN[0]]
                if len(left):
                    r = left.loc[left.fe.idxmax()]
                    if r.d == 'L': cls = 'leftward_fork_ending_left_of_site'; fs, fe = r.fs, r.fe
                    else: cls = 'rightward_fork_left_of_site'
                else: cls = 'forks_right_of_site_only'
        span = int(z['rend'][i] - z['rstart'][i])
        rows.append(dict(dataset=ds, read_id=rid, i=i, aligned_span=span, mean_BrdU=round(mean, 4), spans_imprint=bool(z['rstart'][i] <= S0 < z['rend'][i]),
                         tested_by_pipeline=bool(span >= 30000 and mean >= 0.05), fork_class=cls, fork_start=fs, fork_end=fe, nT=n, j0=j0,
                         BrdU_right_of_imprint=float(x[j0:j0 + W].mean()) if n - j0 >= W else np.nan, BrdU_left_of_imprint=float(x[j0 - W:j0].mean()) if j0 >= W else np.nan,
                         pipeline_pause_calls=pzn.get(rid, 0), called_before_read_end_rule=c0 is not None, largest_call_passes_read_end_rule=np.nan if c0 is None else c0['ok'],
                         pause_called=c is not None, pause_position=np.nan if c is None else c['pos'],
                         pause_step=np.nan if c is None else c['step'], pause_BrdU_before=np.nan if c is None else c['pre'], pause_BrdU_after=np.nan if c is None else c['post']))
    floor = float(np.mean(unl)); m = pd.DataFrame(rows)       # BrdU fraction of unlabelled molecules (false-positive rate of the BrdU calls)
    t = m[m.tested_by_pipeline]
    agree = dict(pipeline=int((t.pipeline_pause_calls > 0).sum()), mine=int(t.pause_called.sum()), both=int(((t.pipeline_pause_calls > 0) & t.pause_called).sum()))
    cand = m[(~m.pause_called) & m.fork_class.isin(['leftward_fork_at_site', 'leftward_fork_ending_left_of_site']) & m.spans_imprint].reset_index(drop=True)
    det = np.zeros((len(cand), len(LF)), float); det0 = np.zeros((len(cand), len(LF)), bool); post = np.full((len(cand), len(LF)), np.nan); why = []
    for ci, r in enumerate(cand.itertuples()):
        a, b = z['offsets'][r.i], z['offsets'][r.i + 1]; pos = z['pos'][a:b]; x = z['brdu'][a:b]
        for li, L in enumerate(LF):
            xi = implant(x, pos, r.fork_start, L, floor); det0[ci, li] = call_in_window(xi, pos, P) is not None
            if det0[ci, li]:
                meta = (bool(z['reverse'][r.i]), int(z['rstart'][r.i]), int(z['rend'][r.i])); det[ci, li] = float(call_in_window(xi, pos, P, meta) is not None)
            if r.j0 >= W: post[ci, li] = xi[r.j0 - W:r.j0].mean()
        why.append('' if det[ci].any() else ('called but within 5 kb of a molecule end' if det0[ci].any() else 'left flank shorter than window' if r.j0 < W else 'right flank shorter than window' if r.nT - r.j0 < W
                   else 'BrdU before site too low' if (r.BrdU_right_of_imprint - floor) < P['thr'] else 'larger step nearby or step below threshold'))
    cand['never_detectable_reason'] = why; cand['called_at_some_L_before_read_end_rule'] = det0.any(axis=1)
    obs = m[m.pause_called].copy(); Ls = []
    for o in obs.itertuples():
        sel = (np.abs(cand.BrdU_right_of_imprint.values - o.pause_BrdU_before) <= 0.10) & (cand.j0.values >= W) & (~cand.called_before_read_end_rule.values)   # reference molecules: no call at all
        if sel.sum() < 5: Ls.append(np.nan); continue
        k = np.where(np.nanmedian(post[sel], axis=0) <= o.pause_BrdU_after)[0]; Ls.append(float(LF[k[0]]) if len(k) else float(LF[-1]))
    obs['estimated_pause_length_bp'] = Ls
    for label, tm, om in (('reads tested by the pipeline (>=30 kb)', cand.tested_by_pipeline.values, obs.tested_by_pipeline.values), ('all reads, same test', np.ones(len(cand), bool), np.ones(len(obs), bool))):
        k = int(om.sum()); n = int(tm.sum()); lo, hi = wilson(k, k + n)
        Lo = obs.estimated_pause_length_bp.values[om]; Lo = Lo[~np.isnan(Lo)]; li = np.searchsorted(LF, Lo); dm = det[tm][:, li].mean(axis=1); Dm = float(dm.sum())
        bs = []
        for _ in range(4000):
            idx = rng.integers(0, k + n, k + n); kb = (idx < k).sum(); Db = dm[idx[idx >= k] - k].sum(); bs.append(kb / (kb + Db) if kb + Db > 0 else np.nan)
        row = dict(dataset=ds, population=label, leftward_paused=k, leftward_unpaused=n, pct_paused_uncorrected=round(100 * k / (k + n), 1), unc_lo=round(100 * lo, 1), unc_hi=round(100 * hi, 1),
                   median_estimated_pause_length_kb=float(np.median(Lo)) / 1000, unpaused_in_which_pause_detectable=round(Dm, 1), pct_paused_corrected=round(100 * k / (k + Dm), 1),
                   corr_lo=round(100 * np.nanpercentile(bs, 2.5), 1), corr_hi=round(100 * np.nanpercentile(bs, 97.5), 1))
        for L in LSHOW:
            D = float(det[tm][:, LF == L].sum()); D = round(D, 1); row[f'detectable_if_L_{L // 1000}kb'] = D; row[f'pct_if_L_{L // 1000}kb'] = round(100 * k / (k + D), 1) if k + D > 0 else np.nan
        # upper bound on undetermined molecules: labelled, tested, plateau at the imprint, no usable fork call, read ends within the median pause length to the left
        Lm = np.median(Lo); u = m[m.tested_by_pipeline & m.spans_imprint & (~m.pause_called) & m.fork_class.isin(['no_fork_call', 'forks_right_of_site_only']) & (m.j0 >= W) & (m.nT - m.j0 >= W)
                                   & ((m.BrdU_right_of_imprint - floor) >= P['thr']) & ((m.BrdU_right_of_imprint - m.BrdU_left_of_imprint) < P['thr'])]
        zs = z['rstart'][u.i.values] if len(u) else np.zeros(0); nu = int((S0 - zs < Lm).sum()) if label.startswith('reads tested') else np.nan
        row['unpaused_called_before_read_end_rule'] = round(float(det0[tm][:, li].mean(axis=1).sum()), 1) if len(li) else np.nan; row['leftward_called_but_within_5kb_of_end'] = int(((m.called_before_read_end_rule) & (~m.pause_called) & m.fork_class.isin(['leftward_fork_at_site', 'leftward_fork_ending_left_of_site']) & m.spans_imprint & (m.tested_by_pipeline if label.startswith('reads tested') else True)).sum())
        cbf = cand.called_before_read_end_rule.values[tm]; Dx = float(dm[~cbf].sum()) if len(li) else np.nan; nx = int((~cbf).sum())
        row['excl_called_but_within_5kb_of_end__unpaused'] = nx; row['excl_called_but_within_5kb_of_end__pct_uncorrected'] = round(100 * k / (k + nx), 1); row['excl_called_but_within_5kb_of_end__detectable'] = round(Dx, 1); row['excl_called_but_within_5kb_of_end__pct_corrected'] = round(100 * k / (k + Dx), 1) if k + Dx > 0 else np.nan
        row['undetermined_plateau_molecules'] = nu; row['pct_corrected_if_all_undetermined_detectable'] = round(100 * k / (k + Dm + nu), 1) if label.startswith('reads tested') else np.nan
        summ.append(row)
        for li_, L in enumerate(LF):
            D = float(det[tm][:, li_].sum()); D = round(D, 2); curves.append(dict(dataset=ds, population=label, L_bp=int(L), detectable=D, pct_paused=round(100 * k / (k + D), 2) if k + D > 0 else np.nan))
    cand2 = cand.copy()
    for L in LSHOW: cand2[f'detectable_if_L_{L // 1000}kb'] = det[:, LF == L][:, 0]
    mols.append(pd.concat([obs.assign(role='paused'), cand2.assign(role='unpaused leftward (implant)'), m[~m.read_id.isin(set(obs.read_id) | set(cand.read_id))].assign(role='not used')]))
    params.append(dict(dataset=ds, window_thymidines=P['W'], min_peak_spacing_thymidines=P['dist'], step_SD=round(sd, 4), threshold_3SD=round(P['thr'], 4), unlabelled_floor=round(floor, 4),
                       reads_in_region=len(m), reads_spanning_imprint=int(m.spans_imprint.sum()), tested_reads_pipeline_pauses=agree['pipeline'], tested_reads_my_calls=agree['mine'], tested_reads_agree=agree['both'],
                       never_detectable_reasons='; '.join(f'{k_}: {v}' for k_, v in pd.Series([q for q in why if q]).value_counts().items())))
MM = pd.concat(mols).drop(columns=['i', 'j0', 'nT'])
MM.to_csv(OUT + 'Supp_Fig7D-E_MPS1_per_molecule.tsv', sep='\t', index=False)
S = pd.DataFrame(summ); S.to_csv(OUT + 'Supp_Fig7D-E_MPS1_pause_frequency.tsv', sep='\t', index=False)
pd.DataFrame(curves).to_csv(OUT + 'Supp_Fig7D-E_MPS1_pause_length_sensitivity.tsv', sep='\t', index=False)
pd.DataFrame(params).to_csv(OUT + 'Supp_Fig7D-E_MPS1_pause_caller_parameters.tsv', sep='\t', index=False)
F = pd.DataFrame(fdir); F.to_csv(OUT + 'Supp_Fig7D-E_MPS1_fork_direction.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(F.to_string(index=False))
print(S[['dataset', 'population', 'leftward_paused', 'leftward_unpaused', 'pct_paused_uncorrected', 'unc_lo', 'unc_hi', 'median_estimated_pause_length_kb', 'unpaused_in_which_pause_detectable', 'pct_paused_corrected', 'corr_lo', 'corr_hi']].to_string(index=False))
print('wrote tables to', OUT)
