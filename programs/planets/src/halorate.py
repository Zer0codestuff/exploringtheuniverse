"""Frozen halo statistic (LOG.md). usage: halorate.py [dM|dM2]  -> out/halorate_<guard>.csv"""
import sys; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd; O = 'programs/planets/out/'; GU = sys.argv[1] if len(sys.argv) > 1 else 'dM'; rng = np.random.default_rng(0); NS = 200000
d = pd.read_pickle(O + 'halo_d.pkl')
if GU == 'dM2': d = d.join(pd.read_parquet('data/planets/halo/light.parquet').set_index('source_id')[['dM2']])
i = pd.read_parquet(O + 'halo_inj.parquet').merge(d[['cls', 'born', 'acc', 'feh', 'fb', GU]], left_on='sid', right_index=True); i['det'] = (i.S > 22) & (i.Sacc > 15) & i.Pf.between(100, 2500); d['ok'] = d.det & d.P.between(100, 2500); d['single'] = d[GU] > -.35; drop = set(map(int, sys.argv[2].split(','))) if len(sys.argv) > 2 else set(); d = d[~d.index.isin(drop)]
import os
if os.environ.get('CLEAN'): d = d[d.rms1 / d.se < 1.5]; i = i[i.sid.isin(d.index)]          # robustness: only stars whose residuals after the best orbit look like noise
MB = [(1, 13), (5, 25), (25, 80), (80, 150), (150, 400)]
def grp(x, k):
    if k == 'accreted': return x.acc.isin(['GSE', 'retro', 'Helmi'])
    if k in ('GSE', 'retro', 'Helmi'): return x.acc.eq(k)
    if k == 'insitu': return x.born.eq('insitu')
    if k[:2] == 'z:': return x.fb.astype(str).eq(k[2:]) & x.cls.ne('mpoor')
    return x.cls.eq(k)
R, W = [], {}
for k in ('halo', 'thick2', 'thin2', 'accreted', 'GSE', 'retro', 'insitu', 'z:<-1.5', 'z:-1.5..-1', 'z:-1..-.5', 'z:>-.5'):
    a, j = d[grp(d, k)], i[grp(i, k)]; q = a[a.S < 15]; f1 = q.single.sum() / len(q)
    for lo, hi in MB:
        # found inside the box / injected inside the box, uniform in ln m, ln P; injections start at 1 M_J
        b = j.P.between(100, 2500) & j.m.between(lo, hi); C = (j.det & j.P.lt(2700) & j.mf.between(lo, hi)).sum() / b.sum() if hi < 100 else (j.det & b).sum() / b.sum() if b.sum() else np.nan
        if lo >= 80: C = j[j.P.between(100, 2500) & j.m.between(60, 120)].det.mean()
        u = a[a.ok & a.m.between(lo, hi)]; raw, n = len(u), int(u.single.sum()); r = 100 * rng.gamma(n + .5, 1, NS) / (len(a) * f1 * C); rr = 100 * rng.gamma(raw + .5, 1, NS) / (len(a) * C); W[k, lo, 'dark'], W[k, lo, 'raw'] = r, rr
        R.append(dict(pop=k, lo=lo, hi=hi, stars=len(a), complete=C, pass_single=f1, raw=raw, dark=n, rate=np.median(r), r16=np.percentile(r, 16), r84=np.percentile(r, 84), ul95=np.percentile(r, 95), raw_rate=np.median(rr)))
R = pd.DataFrame(R); R.to_csv(O + f'halorate_{GU}.csv', index=False); print(R[R['pop'].isin(['halo','thick2','thin2','accreted'])].round(2).to_string(index=False)) if not os.environ.get('Q') else 0; pc = lambda x: '%.2f (%.2f to %.2f; 95%% %.2f to %.2f)' % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5]))
for g in ('dark', 'raw'):
    for num in ('halo', 'accreted', 'GSE', 'insitu', 'thick2'):
        L, H = W[num, 5, g] / W['thin2', 5, g], W[num, 25, g] / W['thin2', 25, g]; print(g, num, '/ thin: LOW', pc(L), '| HIGH', pc(H), '| Q', pc(L / H), 'P(Q<1) %.3f' % (L < H).mean())
    L, H = W['halo', 5, g] / (.5 * (W['thin2', 5, g] + W['thick2', 5, g])), W['halo', 25, g] / (.5 * (W['thin2', 25, g] + W['thick2', 25, g])); print(g, 'halo / disc: LOW', pc(L), 'HIGH', pc(H), 'Q', pc(L / H))
