"""Robustness of the frozen statistic (window + colour) and the frozen Gaia-Enceladus against in-situ comparison."""
import runpy, numpy as np, pandas as pd, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): M = runpy.run_path('programs/planets/src/halowin.py', run_name='__main__')
globals().update({k: v for k, v in M.items() if not k.startswith('__')}); from scipy.stats import gaussian_kde
def colour(v, c, dcol='dM', bw=.15):
    z = d[dcol][(d.cls == c) & (d.S < 12) & d[dcol].between(-3, 3)]; K = gaussian_kde(z, bw); f = lambda y: K(y) * .98 + .02 / 6; i = v.index.intersection(d.index[(d.cls == c) & d[dcol].notna()]); sh = 2.5 * np.log10(1 / (1 - v.fT[i].fillna(.5))); return pd.Series(np.where(v.fT[i].isna(), 0, np.log(f((d[dcol][i] + sh).values) / f(d[dcol][i].values))), i)
def post(ix, stars, lo, hi, P1=2500, v=v, col=True, clean=False, wt=None, bw=.15, tot=None):
    """posterior rate (%) of dark companions among `stars`"""
    s = d.loc[stars]; s = s[s.rms1 / s.se < 1.5] if clean else s; i = s.index[s.det & s.P.between(100, P1) & s.m.between(lo, hi)]; j = J[J.sid.isin(s.index)]; b = j.P.between(100, P1) & j.m.between(lo, min(hi, 120)); h = j.det & (j.P.lt(P1 * 1.08) & j.mf.between(lo, hi) if hi <= 80 else True) & (b if hi > 80 else True); w_ = np.ones(len(j)) if wt is None else wt.reindex(j.sid).values; C = (h * w_).sum() / (b * w_).sum()
    l = v.lnLR.reindex(i).fillna(0) + (pd.concat([colour(v, c, bw=bw) for c in s.cls.unique()]).reindex(i).fillna(0) if col else 0); p = mix(l.values, len(i)); k = rng.choice(len(p), NS, p=p); return 100 * rng.gamma(k + .5) / (len(s) * C), len(i), p @ np.arange(len(p)), C, i
S = {c: d.index[d.cls == c] for c in ('halo', 'thick2', 'thin2')}
def Q(name, a=(5, 25), b=(25, 80), num='halo', den=('thin2',), **k):
    X = {}
    for c in (num,) + den: X[c] = [post(None, S[c], *z, **k) for z in (a, b)]
    f = lambda q, e: sum(X[c][q][e] for c in den) / len(den); L, H = X[num][0][0] / f(0, 0), X[num][1][0] / f(1, 0); print(f'{name:42s} dark {X[num][0][2]:.1f} of {X[num][0][1]} | control {f(0,2):.1f} of {f(0,1):.0f} | LOW {pc(L)[:22]} HIGH {pc(H)[:22]} Q {np.median(L/H):.2f} (<{np.percentile(L/H,95):.2f}) P(Q<1) {(L<H).mean():.3f} P(LOW<1) {(L<1).mean():.3f}')
Q('as frozen, window + colour'); Q('disc = mean of thick2 and thin2', den=('thick2', 'thin2')); Q('boundary 20 M_J', (5, 20), (20, 80)); Q('boundary 30 M_J', (5, 30), (30, 80)); Q('5 to 13 only', (5, 13)); Q('3 to 25', (3, 25)); Q('periods to 1500 d', P1=1500); Q('clean residuals only', clean=True); Q('wider colour kernel', bw=.35)
for n in (2.5, 6.): Q(f'light ~ mass^{n}', v=verdict(w, n))
g = pd.read_parquet('data/planets/halo/gse.parquet').drop_duplicates('source_id').set_index('source_id'); g = g[g.index.isin(d.index)]; J = pd.read_parquet(O + 'halo_inj.parquet'); J['det'] = (J.S > 22) & (J.Sacc > 15) & J.Pf.between(100, 2700); wt = g.w
ret = (g.cls == 'halo') & (g.Lz3 < -.5) & g.feh.between(-1.6, -.7); GR = dict(gse=g.index[g.grp == 'gse'], accreted=g.index[(g.grp == 'gse') | ret], insitu=g.index[g.grp == 'insitu'], insitu_new=g.index[(g.grp == 'insitu') & ~g.cls.isin(['thick', 'thin'])])
print('\nGAIA-ENCELADUS (frozen groups)'); Y = {}
for k, ix in GR.items():
    for lo, hi in ((1, 13), (13, 80), (80, 400)): r, n, nd, C, i = post(None, ix, lo, hi, wt=wt if k[:6] == 'insitu' else None); Y[k, lo] = r; print(f'{k:10s} {lo}-{hi}: stars {len(ix)}, completeness {C:.2f}, found {n}, dark {nd:.1f}, rate {pc(r)} %', list(map(int, i)) if hi < 80 and n < 6 else '')
for lo in (1, 13, 80): print(lo, 'gse / in situ', pc(Y['gse', lo] / Y['insitu', lo]), '| accreted / in situ', pc(Y['accreted', lo] / Y['insitu', lo]))
x2 = pd.read_parquet('data/planets/halo/xplight2.parquet'); x2 = x2[~x2.far & (x2.sX < .5)]; d['dX'] = x2.dX.reindex(d.index)
def post_x(ix, lo, hi, c):
    i = d.index[(d.cls == c) & d.det & d.P.between(100, 2500) & d.m.between(lo, hi)]; e = colour(v, c, 'dX').reindex(i); cM = colour(v, c).reindex(i); l = v.lnLR.reindex(i).fillna(0) + e.fillna(cM).fillna(0); j = J[J.sid.isin(ix)]; b = j.P.between(100, 2500) & j.m.between(lo, hi); C = (j.det & j.mf.between(lo, hi)).sum() / b.sum(); p = mix(l.values, len(i)); k = rng.choice(len(p), NS, p=p); return 100 * rng.gamma(k + .5) / (len(ix) * C), len(i), p @ np.arange(len(p)), pd.DataFrame(dict(m=d.m[i], win=v.lnLR.reindex(i), col=cM, xp=e, dX=d.dX[i], dM=d.dM[i])).sort_values('m')
print('\nWINDOW + SPECTRUM (dX in place of dM)'); X = {(c, lo): post_x(S[c], lo, hi, c) for c in S for lo, hi in ((5, 25), (25, 80))}
for k, z in X.items(): print(k, 'found', z[1], 'dark %.1f' % z[2], 'rate', pc(z[0]))
for c in ('halo', 'thick2'): L, H = X[c, 5][0] / X['thin2', 5][0], X[c, 25][0] / X['thin2', 25][0]; print(c, '/ thin2 LOW', pc(L), 'HIGH', pc(H), 'Q', pc(L / H), 'P(Q<1) %.3f P(LOW<1) %.3f' % ((L < H).mean(), (L < 1).mean()))
print(pd.concat({c: X[c, 5][3] for c in S}).round(2).to_string())
