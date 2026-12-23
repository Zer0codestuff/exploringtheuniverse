"""Goal B1: density minimum, metallicity step and eccentricity step against companion mass, with all published orbits and with the clean ones; boundary against host mass."""
import numpy as np, pandas as pd; D = 'data/planets/'
c = pd.read_parquet(D + 'cand/crit.parquet').drop_duplicates('source_id').set_index('source_id'); p = pd.read_parquet(D + 'orb/prob.parquet'); t = pd.read_parquet(D + 'orb/tab.parquet'); h = pd.read_parquet(D + 'bd/mh.parquet'); u = c[c.p_dark > .9].join(t[['period', 'eccentricity', 'sig', 'parallax', 'm1']]).join(p[['pf']]).join(h); u['mh'] = u.mh_gspspec_calib; u = u[u.period.between(300, 3000)]; u['bad'] = u.period.between(330, 400) & (u.sig < 10); u['M1'] = u.m1_g_rp_eem.fillna(u.m1); u['w'] = u.pf.fillna(.9)
g = np.linspace(np.log10(3.5), np.log10(100), 600)
def kmean(m, y, w, h_=.075): K = np.exp(-.5 * ((g[:, None] - m[None]) / h_) ** 2) * w; return (K @ y) / K.sum(1)
def step(m, y, w, lo=10, hi=50): z = np.gradient(kmean(m, y, w), g); s = (g > np.log10(lo)) & (g < np.log10(hi)); i = np.flatnonzero(s)[z[s].argmin()]; return 10 ** g[i]
def dmin(m, w, lo=10, hi=50): d = (np.exp(-.5 * ((g[:, None] - m[None]) / .075) ** 2) * w).sum(1); s = (g > np.log10(lo)) & (g < np.log10(hi)); return 10 ** g[s][d[s].argmin()]
def boot(f, n, k=1000, seed=0): r = np.random.default_rng(seed); return np.percentile([f(r.integers(0, n, n)) for _ in range(k)], [16, 84, 2.5, 97.5])
def rep(lab, v, w):
    m = np.log10(v.m2_dark.values); q = v[v.mh.notna()]; mq, wq = np.log10(q.m2_dark.values), w[v.mh.notna().values]; a = lambda i: dmin(m[i], w[i]); b = lambda i: step(mq[i], q.mh.values[i], wq[i]); A, B = a(np.arange(len(m))), b(np.arange(len(mq))); r1, r2 = boot(a, len(m)), boot(b, len(mq)); lo, hi = q.m2_dark < B, q.m2_dark > B
    print('%-46s n %4d (with [M/H] %4d) minimum %.1f (%.1f to %.1f) | [M/H] step %.1f (%.1f to %.1f; 95%% %.1f to %.1f), mean below %.3f above %.3f' % (lab, len(m), len(mq), A, *r1[:2], B, *r2, np.average(q.mh[lo], weights=wq[lo.values]), np.average(q.mh[hi], weights=wq[hi.values])), flush=True)
if __name__ == '__main__':
    G = u[u.gold_sample == True]; one = lambda v: np.ones(len(v)); rep('gold as published', G, one(G)); rep('gold, one-year orbits out', G[~G.bad], one(G[~G.bad])); rep('gold, clean weights', G[~G.bad], G[~G.bad].w.values); y = G[G.bad & G.mh.notna()]; print('hosts of the one-year orbits: n %d mean [M/H] %.3f; same masses, other periods: %.3f' % (len(y), y.mh.mean(), G[~G.bad & G.m2_dark.between(13, 80)].mh.mean()))
    s = u[(u.strict_sample == True)]; rep('all strict, dark, 300 to 3000 d', s, one(s)); rep('all strict, clean', s[~s.bad], s[~s.bad].w.values)
    for a, b in ((.4, .6), (.6, .7), (.7, .8), (.8, .95), (.95, 1.4)): v = s[~s.bad & s.M1.between(a, b)]; rep('  M1 %.2f to %.2f (median %.2f)' % (a, b, v.M1.median()), v, one(v))
