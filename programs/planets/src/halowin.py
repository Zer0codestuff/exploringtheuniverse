"""Frozen halo statistic with the raw-window twin test as a likelihood (LOG.md, frozen 2026-12-22 23:58). -> out/halowin.csv (one row per companion), out/halowin_rates.csv"""
import numpy as np, pandas as pd; from scipy.special import gammaln; O = 'programs/planets/out/'; rng = np.random.default_rng(0); NS = 200000
w = pd.read_csv(O + 'winlight_halo.csv').set_index('source_id'); d = pd.read_pickle(O + 'halo_d.pkl')
q = np.linspace(.02, 1, 2000)
def lf(delta, n=4.):                                               # light fraction of the coeval pair whose light centre moves by delta (branch nearer to equality); nan if impossible
    y = q / (1 + q) - q ** n / (1 + q ** n); j = y.argmax(); return np.where(delta > y[j], np.nan, np.interp(-delta, -y[j:], (q ** n / (1 + q ** n))[j:]))
def verdict(w, n=4.):
    f = lf(w.a / w.sep, n); s = np.hypot(1.3 * w.eff, w.refsc); x = w.ff - w.refmed; xt = w.equal.clip(lower=.02) / .25 * f * (1 - f); st = np.hypot(s, .1 * xt); lr = np.log(s / st) - .5 * ((x - xt) / st) ** 2 + .5 * (x / s) ** 2; return pd.DataFrame(dict(fT=f, x=x, s=s, xT=xt, lnLR=np.where(np.isnan(f), -20, lr).clip(-20, 20)), index=w.index)
def mix(lnr, n):                                                   # posterior samples of the number of dark companions among n
    r = np.exp(np.r_[lnr, np.zeros(n - len(lnr))]); e = np.array([1.]); 
    for z in r: e = np.convolve(e, [z, 1.]); e /= e.sum()          # coefficient k = k dark, others twins
    k = np.arange(n + 1); p = np.log(e + 1e-300) + gammaln(k + .5) + gammaln(n - k + .5); p = np.exp(p - p.max()); return p / p.sum()
pc = lambda x: '%.2f (68%% %.2f to %.2f; 95%% %.2f to %.2f)' % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5]))
if __name__ == '__main__':
    v = verdict(w); v['verdict'] = np.select([v.lnLR > 3, v.lnLR < -3], ['twin', 'dark'], 'undecided'); ok = d.det & d.P.between(100, 2500); v['COL'] = 0.
    COL = pd.Series(0., d.index)                                   # colour: density of dM among quiet stars of the same population, for pairs shifted by the light of the second star
    from scipy.stats import gaussian_kde
    for c in ('halo', 'thick2', 'thin2'):
        z = d.dM[(d.cls == c) & (d.S < 12) & d.dM.between(-3, 3)]; K_ = gaussian_kde(z, .15); f_ = lambda y: K_(y) * .98 + .02 / 6; i = v.index.intersection(d.index[(d.cls == c) & d.dM.notna()]); sh = 2.5 * np.log10(1 / (1 - v.fT[i].fillna(.5))); COL[i] = np.where(v.fT[i].isna(), 0, np.log(f_((d.dM[i] + sh).values) / f_(d.dM[i].values)))
    print('CHECK 5: equal pair injected on each track into quiet stars of the own population')
    R = []
    for s, r in w.iterrows():
        z = np.array(str(r.own).split(), float).reshape(-1, 4) if isinstance(r.own, str) else np.zeros((0, 4)); fT = v.fT[s]
        for b in z:
            for k, (a, e) in (('blank', b[:2]), ('equal', b[2:])):
                t = verdict(pd.DataFrame([dict(a=.02 * r.sep, sep=r.sep, ff=a, eff=e, refmed=r.refmed, refsc=r.refsc, equal=r.equal)])).lnLR.iloc[0]; R.append((d.cls.get(s, '')[:4], d.m[s], k, t > 3, t < -3))
    R = pd.DataFrame(R, columns=['pop', 'm', 'kind', 'twin', 'dark']); R['box'] = pd.cut(R.m, [5, 25, 80, 150]); print(R.groupby(['kind', 'box', 'pop'], observed=True)[['twin', 'dark']].mean().round(2).unstack('pop').to_string())
    J = pd.read_parquet(O + 'halo_inj.parquet').merge(d[['cls']], left_on='sid', right_index=True); J['det'] = (J.S > 22) & (J.Sacc > 15) & J.Pf.between(100, 2500); W, T = {}, []
    for c in ('halo', 'thick2', 'thin2'):
        N = (d.cls == c).sum(); j = J[J.cls == c]
        for lo, hi in ((5, 25), (25, 80)):
            i = d.index[ok & (d.cls == c) & d.m.between(lo, hi)]; u = v.reindex(i); b = j.P.between(100, 2500) & j.m.between(lo, hi); C = (j.det & j.P.lt(2700) & j.mf.between(lo, hi)).sum() / b.sum()
            for lab, l in (('window', u.lnLR.fillna(0).values), ('window+colour', (u.lnLR.fillna(0) + COL.reindex(i).fillna(0)).values if 'COL' in globals() else None)):
                if l is None: continue
                p = mix(l, len(i)); k = rng.choice(len(p), NS, p=p); W[c, lo, lab] = 100 * rng.gamma(k + .5) / (N * C)
            W[c, lo, 'all'] = 100 * rng.gamma(len(i) + .5, 1, NS) / (N * C); x = W[c, lo, 'window']; T.append(dict(pop=c, box=f'{lo}-{hi}', stars=N, complete=round(C, 2), found=len(i), twin=(u.verdict == 'twin').sum(), dark=(u.verdict == 'dark').sum(), colour_too=p @ np.arange(len(p)), undecided=(u.verdict == 'undecided').sum(), no_window=u.verdict.isna().sum(), dark_rate='%.2f (%.2f to %.2f)' % tuple(np.percentile(x, [50, 16, 84]))))
    T = pd.DataFrame(T); print(T.to_string(index=False)); T.to_csv(O + 'halowin_rates.csv', index=False)
    for lab in ('window', 'window+colour', 'all'):
        for c in ('halo', 'thick2'): L, H = W[c, 5, lab] / W['thin2', 5, lab], W[c, 25, lab] / W['thin2', 25, lab]; print(lab, c, '/ thin2: LOW', pc(L), '| HIGH', pc(H), '| Q', pc(L / H), 'P(Q<1) %.3f' % (L < H).mean(), 'P(LOW<1) %.3f' % (L < 1).mean())
    v['COL'] = COL.reindex(v.index); o = v.join(w[['P', 'sep', 'a', 'ff', 'eff', 'equal']]).join(d[['cls', 'm', 'M', 'G', 'plx', 'dM', 'feh']]); o.to_csv(O + 'halowin.csv')
