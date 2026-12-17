#!/usr/bin/env python3
"""
Supplementary Figure S6, panels D-F: number of clusters of pause sites at the rDNA replication fork barriers.

Pause positions are projected onto one rDNA repeat unit and modelled as a mixture of K Gaussian clusters plus a
uniform background (rdna_pause_mixture_model.py). Models with K = 0-5 are fitted by maximum likelihood to the binned
pause counts and compared by the Bayesian Information Criterion (BIC), across
  D  pause-calling thresholds from >= 3 SD to >= 5 SD (IDS_65, 13 bp bins, every bin phase)
  E  bin sizes of 1 to 208 bp and bin phases (IDS_65, >= 3 SD)
  F  the three experiments (IDS_65, IDS_126, IDS_52; >= 3 SD; 13 and 52 bp bins)
This script runs the fits; Supp_Fig6D-F_plot.py draws the figure from them.

USAGE
  python Supp_Fig6D-F_rDNA_pause_cluster_fits.py /path/to/input_dir /path/to/output_dir [number_of_processes]

INPUT FILES (all in input_dir; one row per pause called at >= 3 SD on reads aligned to the 22-copy rDNA reference,
             as written by rDNA_pause_coverage.sh of the fork_arrest repository)
  leading_pauses-IDS_65-R9-rDNA.bed      lagging_pauses-IDS_65-R9-rDNA.bed
  leading_pauses-IDS_126-R9-rDNA.bed     lagging_pauses-IDS_126-R9-rDNA.bed
  leading_pauses-IDS_52-R9-rDNA.bed      lagging_pauses-IDS_52-R9-rDNA.bed
  Columns used: 2 = pause position on the rDNA reference; 14 = pause score (step size in SD units).
  Lines starting with '#' are ignored.

OUTPUT FILES (written to output_dir)
  Supp_Fig6D-F_fits.pkl     every fitted model (python pickle; read by Supp_Fig6D-F_plot.py)
  Supp_Fig6D-F_fits.tsv     one row per panel row and strand: number of pauses, selected K, BIC for K = 0-5, cluster
                            centres and widths, and the number of bin phases selecting each K

METHODS
  position     position in the repeat unit = position on the rDNA reference modulo 10,873 bp
  thresholds   pauses with a score >= x SD are selected from the >= 3 SD lists
  bin phases   every phase for bins of 13 and 26 bp, 13 evenly spaced phases for larger bins, always including the
               grid of the main figure (which starts at position 12 of the repeat unit)
  fitting      single-base fits at >= 3 SD (three random seeds) provide starting values for all other fits; component
               widths are bounded below at 13 bp (or bin size / sqrt(12) if larger)
  The fits use fixed random seeds. About 500 fits are run; allow tens of minutes on a multi-core computer.

REQUIREMENTS  python >= 3.9, numpy, scipy, pandas; rdna_pause_mixture_model.py in the same folder as this script
"""
import sys, os, pickle
from collections import Counter
import multiprocessing as mp
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rdna_pause_mixture_model as rm

UNIT = 10873
DS = ['IDS_65', 'IDS_126', 'IDS_52']; ST = ['lead', 'lag']; FILE = {'lead': 'leading', 'lag': 'lagging'}
THR = [3.0, 3.25, 3.5, 3.75, 4.0, 4.5, 5.0]            # pause-calling thresholds (SD); 3.25 is fitted but not drawn in panel D
BINS_E = [13, 26, 52, 104, 208]                        # panel E (plus the single-base fit)
BINS_F = [13, 52]                                      # panel F

def load(indir, ds, st):
    d = pd.read_csv(os.path.join(indir, f'{FILE[st]}_pauses-{ds}-R9-rDNA.bed'), sep='\t', comment='#', header=None)
    return pd.DataFrame(dict(u=d[1] % UNIT, score=d[13]))
def phases(b):   # every phase for bins <= 26 bp, 13 evenly spaced otherwise; always include the main figure grid (starts at unit 12)
    ph = list(range(b)) if b <= 26 else [int(round(i * b / 13)) for i in range(13)]
    return sorted(set(ph + [12 % b]))
def best_by_K(results):
    Kmax = min(len(r['fits']) for r in results) - 1
    fits = [min((r['fits'][K] for r in results), key=lambda f: f['bic']) for K in range(Kmax + 1)]
    b = np.array([f['bic'] for f in fits]); o = np.argsort(b)
    return dict(fits=fits, K_best=int(o[0]), K_runner_up=int(o[1]), dBIC_runner_up=float(b[o[1]] - b[o[0]]), N=fits[0]['N'])

if __name__ == '__main__':
    if len(sys.argv) not in (3, 4): sys.exit(__doc__)
    IN, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
    NPROC = int(sys.argv[3]) if len(sys.argv) == 4 else max(1, (os.cpu_count() or 2) - 1)
    D = {(ds, st): load(IN, ds, st) for ds in DS for st in ST}
    def U(ds, st, smin=None):
        d = D[(ds, st)]
        if smin is not None: d = d[d.score >= smin]
        return d.u.values.tolist()
    def pool_run(jobs):
        with mp.get_context('fork').Pool(NPROC) as pool:
            return dict(pool.imap_unordered(rm.job, jobs, chunksize=1))
    for k, d in D.items(): print(k, len(d), 'pauses')

    # stage 1: single-base fits at >= 3 SD, three seeds; the best fit for each K gives the starting values used below
    base_jobs = [dict(tag=('base', ds, st, s), u=U(ds, st), b=1, phase=0, Kmax=5, sd_min=13.0, n_starts=40, seed=s * 101) for ds in DS for st in ST for s in range(3)]
    Bf = pool_run(base_jobs)
    BASE = {(ds, st): best_by_K([Bf[('base', ds, st, s)] for s in range(3)]) for ds in DS for st in ST}
    warm = {k: {K: [(v['fits'][K]['mu'], v['fits'][K]['sd'])] for K in range(1, 6)} for k, v in BASE.items()}
    print('stage 1 done:', len(base_jobs), 'fits', flush=True)

    # stage 2
    jobs = []
    for st in ST:
        for t in THR:
            for seed in (0, 1):          # IDS_65, thresholds, single-base fit
                jobs.append(dict(tag=('thr', 'IDS_65', st, t, seed), u=U('IDS_65', st, smin=t), b=1, phase=0, Kmax=5, sd_min=13.0, n_starts=40, seed=seed * 101, warm_by_K=warm[('IDS_65', st)]))
            for ph in phases(13):        # IDS_65, thresholds, 13 bp bins at every phase (panel D)
                jobs.append(dict(tag=('thr13', 'IDS_65', st, t, ph), u=U('IDS_65', st, smin=t), b=13, phase=ph, Kmax=5, sd_min=13.0, n_starts=30, seed=0, warm_by_K=warm[('IDS_65', st)]))
        for b in BINS_E:                 # IDS_65, bin size x phase (panel E)
            for ph in phases(b):
                jobs.append(dict(tag=('bin', 'IDS_65', st, b, ph), u=U('IDS_65', st), b=b, phase=ph, Kmax=5, sd_min=13.0, n_starts=30, seed=0, warm_by_K=warm[('IDS_65', st)]))
    for ds in ('IDS_126', 'IDS_52'):     # the other two experiments (panel F)
        for st in ST:
            for b in BINS_F:
                for ph in phases(b):
                    jobs.append(dict(tag=('bin', ds, st, b, ph), u=U(ds, st), b=b, phase=ph, Kmax=5, sd_min=13.0, n_starts=30, seed=0, warm_by_K=warm[(ds, st)]))
    M = pool_run(jobs)
    print('stage 2 done:', len(jobs), 'fits', flush=True)
    tmp = os.path.join(OUT, 'Supp_Fig6D-F_fits.pkl.tmp'); pickle.dump(dict(BASE=BASE, M=M), open(tmp, 'wb')); os.replace(tmp, os.path.join(OUT, 'Supp_Fig6D-F_fits.pkl'))

    # summary table
    def thr(st, t): return best_by_K([M[('thr', 'IDS_65', st, t, s)] for s in (0, 1)])
    recs = []
    def rec(panel, rowlab, ds, st, t, b, pubres, phs, drawn=True, sbK=None):
        f = pubres['fits'][pubres['K_best']]; bb = [x['bic'] for x in pubres['fits']]
        d = dict(panel=panel, drawn_in_figure=int(drawn), row=rowlab, dataset=ds, strand='leading' if st == 'lead' else 'lagging', forks='all',
                 threshold_SD=t, bin_bp=b, bin_phase_shown='' if b == 1 else 12 % b, n_pauses=pubres['N'], K_selected=pubres['K_best'],
                 margin_to_next_best_K=round(pubres['dBIC_runner_up'], 2), **{f'BIC_K{k}': round(bb[k], 2) for k in range(6)},
                 components_centre_sd_pauses='; '.join(f"{m:.0f} ± {s:.0f} ({p*pubres['N']:.0f})" for p, m, s in zip(f['pi'], f['mu'], f['sd'])),
                 uniform_weight=round(f['pi0'], 3), component_outside_5_8kb=int(any(not (5000 <= m <= 8000) for m in f['mu'])))
        if phs is not None:
            ks = Counter(x['K_best'] for x in phs); d['phases_tested'] = len(phs); d['K_tally_across_phases'] = '; '.join(f"K={k}: {v}" for k, v in sorted(ks.items()))
        if sbK is not None: d['K_selected_single_base_fit'] = sbK
        recs.append(d)
    for t in THR:
        for st in ST:
            rec('D', f'>= {t:g} SD', 'IDS_65', st, t, 13, M[('thr13', 'IDS_65', st, t, 12)], [M[('thr13', 'IDS_65', st, t, p)] for p in phases(13)], drawn=t != 3.25, sbK=thr(st, t)['K_best'])
    for b in [1] + BINS_E:
        for st in ST:
            if b == 1: rec('E', '1 bp (unbinned)', 'IDS_65', st, 3.0, 1, thr(st, 3.0), None)
            else: rec('E', f'{b} bp', 'IDS_65', st, 3.0, b, M[('bin', 'IDS_65', st, b, 12 % b)], [M[('bin', 'IDS_65', st, b, p)] for p in phases(b)])
    for ds in DS:
        for b in BINS_F:
            for st in ST:
                rec('F', f'{ds} {b} bp', ds, st, 3.0, b, M[('bin', ds, st, b, 12 % b)], [M[('bin', ds, st, b, p)] for p in phases(b)])
    T = pd.DataFrame(recs); T.to_csv(os.path.join(OUT, 'Supp_Fig6D-F_fits.tsv'), sep='\t', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 60)
    print(T[['panel', 'row', 'dataset', 'strand', 'n_pauses', 'K_selected', 'margin_to_next_best_K', 'components_centre_sd_pauses', 'K_tally_across_phases']].to_string(index=False))
    print('wrote fits and table to', OUT)
