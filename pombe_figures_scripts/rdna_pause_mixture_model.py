"""
Mixture model used to count clusters of pause sites on the rDNA repeat unit (Supplementary Figure S6D-F).
Imported by Supp_Fig6D-F_rDNA_pause_cluster_fits.py and Supp_Fig6D-F_plot.py; it reads no data files itself.

Model (on the circular repeat unit of length L):
    f(u) = pi0 / L  +  sum_k pi_k * WrappedNormal(u; mu_k, sd_k),   k = 1..K
Likelihood is the *binned* (multinomial) likelihood: for a bin [lo, hi) holding n_b pauses,
    P_b = pi0 * (hi-lo)/L + sum_k pi_k * [Phi((hi-mu_k)/sd_k) - Phi((lo-mu_k)/sd_k)]  (summed over wraps)
    logL = sum_b n_b * log(P_b / (hi-lo))
Dividing by the bin width expresses logL as a density, so a 1 bp bin is the base-resolution
likelihood and BIC values are on one scale across bin sizes.
    BIC = -2 logL + p ln N,  p = 3K (K weights + K means + K sds; pi0 = 1 - sum pi_k), N = number of pauses.

REQUIREMENTS  numpy, scipy
"""
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize

L_UNIT = 10873
WRAPS = np.array([-2, -1, 0, 1, 2]) * L_UNIT


def bin_positions(u, b, phase=0, L=L_UNIT):
    """Bin integer unit positions into width-b bins whose grid starts at `phase`.
    Returns lo, hi (unwrapped coords in [phase, phase+L]) and counts for occupied bins."""
    u = np.asarray(u)
    rel = (u - phase) % L
    j = rel // b
    idx, cnt = np.unique(j, return_counts=True)
    lo = phase + idx * b
    hi = np.minimum(lo + b, phase + L)          # last bin on the circle may be short
    return lo.astype(float), hi.astype(float), cnt.astype(float)


def comp_mass(lo, hi, mu, sd):
    """Mass of each wrapped-normal component in each bin. Returns (n_bins, K)."""
    a = (lo[:, None, None] - mu[None, :, None] + WRAPS[None, None, :]) / sd[None, :, None]
    b = (hi[:, None, None] - mu[None, :, None] + WRAPS[None, None, :]) / sd[None, :, None]
    return (ndtr(b) - ndtr(a)).sum(axis=2)


def loglik(lo, hi, cnt, pi0, pi, mu, sd, L=L_UNIT):
    w = hi - lo
    P = pi0 * w / L
    if len(pi):
        P = P + comp_mass(lo, hi, mu, sd) @ pi
    return float(np.sum(cnt * (np.log(np.maximum(P, 1e-300)) - np.log(w))))


def _unpack(theta, K):
    a = np.concatenate([[0.0], theta[:K]])
    a = a - a.max()
    w = np.exp(a); w /= w.sum()
    return w[0], w[1:], theta[K:2 * K], np.exp(theta[2 * K:3 * K])


def _nll(theta, K, lo, hi, cnt):
    pi0, pi, mu, sd = _unpack(theta, K)
    return -loglik(lo, hi, cnt, pi0, pi, mu, sd)


def _em_points(x, cnt, K, mu, sd, sd_min, sd_max, n_iter=300, L=L_UNIT):
    """Point-mass EM on bin midpoints (used only to get close; the exact binned likelihood is polished after)."""
    N = cnt.sum()
    pi = np.full(K, 0.6 / K); pi0 = 0.4
    for _ in range(n_iter):
        d = ((x[:, None] - mu[None, :] + L / 2) % L) - L / 2
        dens = pi[None, :] * np.exp(-0.5 * (d / sd[None, :]) ** 2) / (sd[None, :] * np.sqrt(2 * np.pi))
        tot = dens.sum(1) + pi0 / L
        r = dens / tot[:, None]
        nk = (cnt[:, None] * r).sum(0) + 1e-12
        mu_new = mu + (cnt[:, None] * r * d).sum(0) / nk
        d2 = ((x[:, None] - mu_new[None, :] + L / 2) % L) - L / 2
        sd = np.clip(np.sqrt((cnt[:, None] * r * d2 ** 2).sum(0) / nk), sd_min, sd_max)
        mu = mu_new % L
        pi = nk / N; pi0 = max(1 - pi.sum(), 1e-6)
    return pi0, pi, mu, sd


def fit_K(lo, hi, cnt, K, sd_min=13.0, sd_max=L_UNIT / 4, n_starts=30, n_polish=10, seed=0, warm=None, L=L_UNIT):
    """Best binned-likelihood fit with K Gaussian components + uniform. Returns dict."""
    N = cnt.sum()
    if K == 0:
        ll = loglik(lo, hi, cnt, 1.0, np.array([]), np.array([]), np.array([]))
        return dict(K=0, logL=ll, bic=-2 * ll, pi0=1.0, pi=[], mu=[], sd=[], n_at_best=1, N=int(N))
    rng = np.random.default_rng(seed)
    x = (lo + hi) / 2
    cands = []
    inits = []
    for _ in range(n_starts):
        mu0 = rng.choice(x, size=K, replace=False, p=cnt / N) if len(x) >= K else rng.uniform(0, L, K)
        sd0 = np.exp(rng.uniform(np.log(max(sd_min, 30)), np.log(600), K))
        inits.append((mu0 + rng.normal(0, 20, K), sd0))
    for w in (warm or []):                      # warm starts: (mu, sd) arrays of length K
        inits.append((np.asarray(w[0], float), np.asarray(w[1], float)))
    for mu0, sd0 in inits:
        pi0, pi, mu, sd = _em_points(x, cnt, K, mu0.copy(), np.clip(sd0, sd_min, sd_max), sd_min, sd_max)
        cands.append((loglik(lo, hi, cnt, pi0, pi, mu, sd), pi0, pi, mu, sd))
    cands.sort(key=lambda c: -c[0])
    # keep distinct candidates for polishing
    keep = []
    for c in cands:
        if all(abs(c[0] - k[0]) > 1e-3 for k in keep):
            keep.append(c)
        if len(keep) >= n_polish:
            break
    em_ll = np.array([c[0] for c in cands])
    best = None; lls = []; best_group = 0
    bounds = [(-15, 15)] * K + [(None, None)] * K + [(np.log(sd_min), np.log(sd_max))] * K
    for ll0, pi0, pi, mu, sd in keep:
        th0 = np.concatenate([np.clip(np.log(np.maximum(pi, 1e-6) / max(pi0, 1e-6)), -14, 14), mu, np.log(np.clip(sd, sd_min, sd_max))])
        res = minimize(_nll, th0, args=(K, lo, hi, cnt), method='L-BFGS-B', bounds=bounds,
                       options=dict(maxiter=500, ftol=1e-12, gtol=1e-8))
        ll = -res.fun
        if ll < ll0:                            # polishing must not make things worse
            ll, th = ll0, th0
        else:
            th = res.x
        lls.append(ll)
        if best is None or ll > best[0]:
            best = (ll, th); best_group = ll0
    ll, th = best
    n_same = int(np.sum(np.abs(em_ll - best_group) < 1e-3))   # starts that converged to the winning optimum
    pi0, pi, mu, sd = _unpack(th, K)
    o = np.argsort(mu % L)
    return dict(K=K, logL=ll, bic=-2 * ll + 3 * K * np.log(N), pi0=float(pi0), pi=pi[o].tolist(),
                mu=(mu[o] % L).tolist(), sd=sd[o].tolist(),
                n_at_best=n_same, n_starts=len(cands), N=int(N))


def fit_all(u, b=1, phase=0, Kmax=5, sd_min=13.0, sd_max=L_UNIT / 4, n_starts=30, seed=0, warm_by_K=None):
    """Fit K = 0..Kmax. sd_min is raised to b/sqrt(12) if the bin is coarser than the floor.
    Each K is also warm-started from the K-1 solution plus one new component at each of several data-dense positions."""
    lo, hi, cnt = bin_positions(u, b, phase)
    smin = max(sd_min, b / np.sqrt(12))
    fits = []
    rng = np.random.default_rng(seed + 991)
    x = (lo + hi) / 2
    for K in range(Kmax + 1):
        warm = []
        if K >= 2 and fits:
            prev = fits[-1]
            # (a) previous solution + one new component at each of 24 quantiles of the data, four widths
            xs = np.repeat(x, cnt.astype(int))
            for xn in np.quantile(xs, np.linspace(0.02, 0.98, 24)):
                for s in (20.0, 80.0, 250.0, 800.0):
                    warm.append((np.array(prev['mu'] + [xn]), np.array(prev['sd'] + [max(s, smin)])))
            # (a2) previous solution + a floor-width component on each of the 12 densest local windows
            #      (coincident calls produce needle-like optima that random starts rarely find)
            loc = np.array([cnt[np.abs(((x - xi + L_UNIT / 2) % L_UNIT) - L_UNIT / 2) <= max(smin, 3)].sum() for xi in x])
            taken = []
            for i in np.argsort(-loc):
                if all(abs(x[i] - t) > 2 * max(smin, 3) for t in taken):
                    taken.append(x[i])
                    warm.append((np.array(prev['mu'] + [x[i]]), np.array(prev['sd'] + [smin])))
                if len(taken) >= 12:
                    break
            # (b) previous solution with each component split in two
            for k in range(K - 1):
                mu_s = list(prev['mu']); sd_s = list(prev['sd'])
                m, s = mu_s.pop(k), sd_s.pop(k)
                warm.append((np.array(mu_s + [m - 0.6 * s, m + 0.6 * s]), np.array(sd_s + [max(0.6 * s, smin)] * 2)))
        if warm_by_K and K in warm_by_K:
            for mu_w, sd_w in warm_by_K[K]:
                warm.append((np.array(mu_w), np.maximum(np.array(sd_w), smin)))
        f = fit_K(lo, hi, cnt, K, sd_min=smin, sd_max=sd_max, n_starts=n_starts, seed=seed + K, warm=warm)
        f.update(bin=b, phase=phase, sd_min=smin)
        fits.append(f)
    bics = np.array([f['bic'] for f in fits])
    order = np.argsort(bics)
    return dict(fits=fits, K_best=int(order[0]), dBIC_runner_up=float(bics[order[1]] - bics[order[0]]),
                K_runner_up=int(order[1]), N=int(cnt.sum()), bin=b, phase=phase)


def density(grid, f, L=L_UNIT):
    """Mixture density (per bp) and per-component densities on `grid` for a fit dict."""
    grid = np.asarray(grid, float)
    comps = []
    for p, m, s in zip(f['pi'], f['mu'], f['sd']):
        d = (grid[:, None] - m + WRAPS[None, :]) / s
        comps.append(p * (np.exp(-0.5 * d ** 2) / (s * np.sqrt(2 * np.pi))).sum(1))
    comps = np.array(comps) if comps else np.zeros((0, len(grid)))
    return f['pi0'] / L + comps.sum(0), comps


def job(args):
    """Picklable worker: args = dict(tag=..., u=list, b, phase, Kmax, sd_min, n_starts, seed, warm_by_K). Returns (tag, result)."""
    tag = args.pop('tag')
    u = np.asarray(args.pop('u'))
    return tag, fit_all(u, **args)
