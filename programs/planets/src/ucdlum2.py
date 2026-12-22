"""Second overluminosity measure that also works for L and T dwarfs: magnitudes above the median absolute magnitude at the same spectral type (UltracoolSheet) in M_J, M_H, M_Ks -> column over_spt; and a colour-space (G-J, J-K, W1-W2) neighbour regression -> over_nn. Added to out/ucd_lum.parquet"""
from ucdlum import *
g, D = run(); dm = 5 * np.log10(g.plx) - 10; q = ~g.known & (g.RUWE.fillna(1) < 1.4) & ~g.young; sp = pd.to_numeric(g.sptnum_formula, errors='coerce'); R = {}
for b in ('Jmag', 'Hmag', 'Ksmag'):
    y = g[b] + dm; o = q & sp.notna() & y.notna(); r = np.full(len(g), np.nan)
    for i, (a, z) in enumerate(zip(sp, y)):
        if np.isfinite(a + z): d = abs(sp[o] - a); k = d <= max(1., np.sort(d)[14]); r[i] = np.median(y[o][k]) - z
    R[b] = r
g['over_spt'] = pd.DataFrame(R, g.index).median(axis=1); X = pd.DataFrame(dict(a=(g.G - g.Jmag) / .15, b=(g.Jmag - g.Ksmag) / .12, c=(g.W1mag - g.W2mag) / .05)); Y = g.Hmag + dm; o = q & X.notna().all(axis=1) & Y.notna(); r = np.full(len(g), np.nan); Xo, Yo = X[o].values, Y[o].values
for i, (x, z) in enumerate(zip(X.values, Y.values)):
    if np.isfinite(x).all() and np.isfinite(z): d = np.sqrt(((Xo - x) ** 2).sum(1)); d[d == 0] = 99; k = np.argsort(d)[:25]; r[i] = np.median(Yo[k]) - z
g['over_nn'] = r; g['MGa'] = g.G + dm; late = g.MGa > 17.3
for c in ('over', 'over_spt', 'over_nn'):
    for nm, z in (('early', ~late), ('late', late)): s = g.loc[q & z, c].dropna(); print(c, nm, len(s), 'med %.2f mad %.2f p90 %.2f p95 %.2f' % (s.median(), 1.4826 * (s - s.median()).abs().median(), s.quantile(.9), s.quantile(.95)))
eq = g.known & (g.sep < 400); print(g[eq].sort_values('MGa')[['sheet', 'MGa', 'sptnum_formula', 'sep', 'dKb', 'over', 'over_spt', 'over_nn']].round(2).to_string(index=False))
L = pd.read_parquet(O + 'ucd_lum.parquet'); L['over_spt'], L['over_nn'], L['sp'] = g.over_spt, g.over_nn, sp; L.to_parquet(O + 'ucd_lum.parquet')
