"""True tilt distribution of the tertiaries of eclipsing binaries, by period ratio. Each tilt bin (isotropic inside the bin) is projected through the unknown node, the inner
inclination spread allowed by eclipses, the Gaia inclination error and the detection bias measured on controls; bin weights by EM; bootstrap errors."""
import sys, numpy as np, pandas as pd; from scipy.spatial import cKDTree
rng = np.random.default_rng(1); X = np.linspace(0, 1, 21); TB = np.radians([0, 10, 20, 40, 60, 80, 90]); NM = 400
def load():
    c = pd.read_parquet('data/planets/eb/ctlorb.parquet'); c = c[(c.parallax > 10 * c.parallax_error) & ~c.eb]
    d = pd.read_parquet('data/planets/eb/ebnss_all.parquet').sort_values('significance', ascending=False).drop_duplicates('source_id'); d = d[(d.solution_type == 'Orbital') & (d.significance > 12) & (d.period < 2500) & (d.inclination_error < 12)].copy()
    c = c[c.inclination_error < 12]; f = lambda x: np.column_stack([np.log(x.period) / .1, np.log(x.significance) / .1, np.log(x.semi_major_axis) / .2, np.log(x.parallax) / .3]); _, j = cKDTree(f(c)).query(f(d), k=10); d['ratio'] = d.period / d.pin
    return d.reset_index(drop=True), np.abs(np.cos(np.radians(c.inclination.values)))[j]
def cin(d):
    a = 4.21 * d.pin ** (2 / 3) * d.M ** (1 / 3); R = 2 * (d.M / 2) ** .85; return np.clip(.8 * R / a, .01, .6).values
def templates(d, w):
    """per object: probability of the observed |cos i| bin for every tilt bin, with the detection weight w(|cos i|)"""
    n = len(d); c = cin(d); e = np.radians(d.inclination_error.clip(.2, 12)).values; k = np.clip(np.digitize(np.abs(np.cos(np.radians(d.inclination.values))), X) - 1, 0, 19); L = np.zeros((n, len(TB) - 1)); Eff = np.zeros(len(TB) - 1)
    for j in range(len(TB) - 1):
        cm = rng.uniform(np.cos(TB[j + 1]), np.cos(TB[j]), (n, NM)); sm = np.sqrt(1 - cm ** 2); ci = rng.uniform(-1, 1, (n, NM)) * c[:, None]; si = np.sqrt(1 - ci ** 2); co = ci * cm + si * sm * np.cos(rng.uniform(0, 2 * np.pi, (n, NM)))
        io = np.arccos(np.clip(co, -1, 1)); wt = np.interp(np.abs(co), (X[1:] + X[:-1]) / 2, w); ob = np.abs(np.cos(io + rng.normal(size=(n, NM)) * e[:, None])); b = np.clip(np.digitize(ob, X) - 1, 0, 19); L[:, j] = ((b == k[:, None]) * wt).sum(1) / wt.sum(1); Eff[j] = wt.mean()
    return np.maximum(L, 1e-4), Eff
def em(L, it=400):
    p = np.ones(L.shape[1]) / L.shape[1]
    for _ in range(it): r = L * p; r /= r.sum(1, keepdims=True); p = r.mean(0)
    return p, np.log((L * p).sum(1)).sum()
iso = np.cos(TB[:-1]) - np.cos(TB[1:])
if __name__ == '__main__':
    d, C = load(); print(len(d), 'isotropic shares', iso.round(3)); print('tilt bins [deg]', np.degrees(TB).round())
    for lo, hi in ((10, 30), (30, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 3200), (3200, 1e4)):
        k = d.ratio.between(lo, hi).values; x = d[k].reset_index(drop=True); h = np.histogram(C[k], X)[0] + 1.; w = h / h.mean(); w = np.convolve(np.r_[w[0], w, w[-1]], [.25, .5, .25], 'valid'); L, E = templates(x, w)
        def go(ix): p, l = em(L[ix]); q = p / E; return q / q.sum(), l
        p, l = go(np.arange(len(x))); q0 = iso * E / (iso * E).sum(); l0 = np.log((L * q0).sum(1)).sum(); B = np.array([go(rng.integers(0, len(x), len(x)))[0] for _ in range(40)]); print('%5d-%5d n %4d dlnL vs isotropic %.1f' % (lo, hi, len(x), l - l0), ' '.join('%.2f+-%.2f' % (a, b) for a, b in zip(p, B.std(0))), '| relative to isotropic', (p / iso).round(2), flush=True)
