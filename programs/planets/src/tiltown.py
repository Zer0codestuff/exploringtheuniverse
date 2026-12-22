"""Tilt of the tertiaries of eclipsing binaries from our own refits of the raw epochs (out/tiltfit.parquet) against matched non-eclipsing orbits refitted by the same code (out/tiltfitctl.parquet).
Below ratio 200 only systems whose inner period TESS confirms (out/pincheck.csv). usage: tiltown.py -> out/tiltown.csv, printed tables"""
import sys, numpy as np, pandas as pd; sys.path.insert(0, 'programs/planets/src'); from tiltmix import templates, em, TB, X, iso; import tiltmix
from scipy.optimize import minimize
D = 'data/planets/eb/'; O = 'programs/planets/out/'; BINS = [10, 30, 100, 200, 400, 800, 1600, 3200, 1e4]
def load():
    g = pd.read_parquet(D + 'tiltsel.parquet').drop_duplicates('source_id').set_index('source_id'); f = pd.read_parquet(O + 'tiltfit.parquet').set_index('sid'); d = g.join(f, how='inner'); p = pd.read_csv(O + 'pincheck.csv').drop_duplicates('sid').set_index('sid')
    d['conf'] = ((p.s1 > .12) & (p.s1 > 1.4 * p.zmax)).reindex(d.index).fillna(False).astype(bool); d['tested'] = d.index.isin(p.index)
    k = pd.read_parquet(D + 'tiltctl.parquet').drop_duplicates('source_id').set_index('source_id'); 
    try: c = k.join(pd.read_parquet(O + 'tiltfitctl.parquet').set_index('sid'), how='inner'); own = True
    except FileNotFoundError: c = k.copy(); c['ci0'] = np.cos(np.radians(c.inclination)); c['eci0'] = np.radians(c.inclination_error); c['P0'] = c.period; c['S0'] = 99.; own = False
    c['ratio'] = c.period / c.pin; q = lambda x: x[(x.S0 > 22) & (abs(x.P0 / x.period - 1) < .1) & (x.eci0 < .2) & np.isfinite(x.ci0)].copy(); return q(d), q(c), own
def edge(x): v = abs(x.ci0) < .2588; return v.mean(), np.sqrt(v.mean() * (1 - v.mean()) / max(len(v), 1)), len(v)
def weights(c, x, lo, hi, w2):
    k = c.ratio.between(lo, hi).values; h = np.histogram(abs(c.ci0[k]), X)[0] + 1.; w = h / h.mean(); return np.convolve(np.r_[w[0], w, w[-1]], [.25, .5, .25], 'valid')
def decon(x, w, nb=60, seed=2):
    y = x.assign(inclination=np.degrees(np.arccos(np.clip(x.ci0, -1, 1))), inclination_error=np.degrees(x.eci0.clip(.0035, .2))).reset_index(drop=True); L, E = templates(y, w); rng = np.random.default_rng(seed)
    def go(ix): p, l = em(L[ix], 300); q = p / E; return q / q.sum()
    return go(np.arange(len(y))), np.array([go(rng.integers(0, len(y), len(y))) for _ in range(nb)]).std(0)
def logit(A, v, ctl):
    """edge-on probability = share s(x) of flat systems (each edge-on with pa = .93) plus isotropic ones (control share); s logistic in standardised columns"""
    def nll(b): s = 1 / (1 + np.exp(-A @ b)); q = np.clip(s * .93 + (1 - s) * ctl, 1e-6, 1 - 1e-6); return -np.where(v, np.log(q), np.log(1 - q)).sum() + .005 * (b[1:] ** 2).sum()
    r = minimize(nll, np.zeros(A.shape[1]), method='BFGS'); return r.x, np.sqrt(np.diag(r.hess_inv)), r.fun
if __name__ == '__main__':
    d, c, own = load(); print('systems', len(d), 'controls', len(c), 'own control refits' if own else 'CATALOGUE CONTROLS (own refits not ready)'); R = []
    d['use'] = (d.ratio >= 200) | d.conf; print('confirmed inner periods below ratio 200: %d of %d tested' % ((d.conf & (d.ratio < 200)).sum(), (d.tested & (d.ratio < 200)).sum()))
    print('controls overall edge-on share %.3f +- %.3f (n %d)' % edge(c))
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        x = d[d.use & d.ratio.between(lo, hi)]; a, b = edge(x), edge(c[c.ratio.between(lo, hi)]); w = weights(c, x, lo, hi, 0); p, e = decon(x, w)
        # pseudo-experiment: the controls themselves through the same deconvolution should look isotropic
        y = c[c.ratio.between(lo, hi)].copy(); y['M'] = d.M.median(); pc, ec = decon(y, w, 20); R.append(dict(lo=lo, hi=hi, n=a[2], edge=a[0], edge_err=a[1], ctl=b[0], ctl_err=b[1], n_ctl=b[2], **{f't{j}': p[j] for j in range(6)}, **{f'e{j}': e[j] for j in range(6)}, **{f'c{j}': pc[j] for j in range(6)}))
        print('%5d-%5d n %4d edge-on %.2f+-%.2f control %.2f+-%.2f (%d) | tilt shares 0-10,10-20,20-40,40-60,60-80,80-90: %s | controls %s' % (lo, hi, a[2], a[0], a[1], b[0], b[1], b[2], ' '.join('%.2f+-%.2f' % z for z in zip(p, e)), ' '.join('%.2f' % z for z in pc)), flush=True)
    print('isotropic shares', iso.round(3)); pd.DataFrame(R).to_csv(O + 'tiltown.csv', index=False)
    x = d[d.use & d.ratio.between(10, 1e4)].copy(); x['depth'] = x.derived_primary_ecl_depth.astype(float); x = x[np.isfinite(x.depth) & (x.depth > 0) & np.isfinite(x.m) & np.isfinite(x.M)]; z = lambda v: v - np.median(v); v = (abs(x.ci0) < .2588).values; ctl = edge(c)[0]
    print('regression sample', len(x)); C = dict(lPo=z(np.log10(x.period)), lPi=z(np.log10(x.pin)), lM=z(np.log10(x.M)), lm=z(np.log10(x.m)), ldep=z(np.log10(x.depth)), lsig=z(np.log10(x.significance)), ecc=z(x.e0), plx=z(np.log10(x.parallax)), lrat=z(np.log10(x.ratio)))
    for nm in (['lrat'], ['lPo', 'lPi'], ['lPo', 'lPi', 'lM'], ['lPo', 'lPi', 'lM', 'lm', 'ldep'], ['lPo', 'lPi', 'lM', 'lm', 'ldep', 'lsig', 'ecc', 'plx']): b, e, l = logit(np.column_stack([np.ones(len(x))] + [C[k] for k in nm]), v, ctl); print('  -lnL %.1f ' % l + '  '.join('%s %+.2f+-%.2f' % q for q in zip(nm, b[1:], e[1:])))
    print('edge-on share by eclipse depth tercile (rows) and ratio (columns 10-200, 200-800, 800-1e4)'); q = pd.qcut(x.depth, 3, labels=False)
    for j in range(3): print('  depth %.3f to %.3f mag:' % (x.depth[q == j].min(), x.depth[q == j].max()), '  '.join('%.2f+-%.2f (%d)' % edge(x[(q == j) & x.ratio.between(*r)]) for r in ((10, 200), (200, 800), (800, 1e4))))
    print('edge-on share by inner period (rows) at ratio 200-800, 800-1e4'); 
    for r in ((.1, .4), (.4, 1), (1, 3), (3, 12)): print('  P_in', r, '  '.join('%.2f+-%.2f (%d)' % edge(x[x.pin.between(*r) & x.ratio.between(*s)]) for s in ((200, 800), (800, 1e4))))
