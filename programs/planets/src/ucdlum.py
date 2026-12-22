"""Overluminosity of ultracool dwarfs against the single-star sequence -> out/ucd_lum.parquet (dG, dK: mag above(+) the median sequence, robust over several colours). Validated on UltracoolSheet pairs."""
from ucdbase import *; import warnings; warnings.filterwarnings('ignore')
def run():
    g = cat(); g['G'] = g.G.fillna(g.Gmag); g['MGa'] = g.G + 5 * np.log10(g.plx) - 10; g['MKa'] = g.Ksmag + 5 * np.log10(g.plx) - 10; g['MJ'] = g.Jmag + 5 * np.log10(g.plx) - 10
    b = pd.read_csv('data/planets/ucd/sheet/Binaries.csv', low_memory=False); b = b.drop_duplicates('name').set_index('name'); g['sep'] = g.sheet.map(b.sep_bin); g['dKb'] = g.sheet.map(b.DeltaK_MKO).fillna(g.sheet.map(b.DeltaKs_2MASS)); g['dF'] = g.sheet.map(b.DeltaF814W)
    g['known'] = g.sep.notna() | g.multiplesystem_unresolved_in_this_table.astype(str).str.match('Y(?!\?)'); g['young'] = ~g.youth_evidence.fillna('N').isin(['N', ''])
    cols = {'GJ': g.G - g.Jmag, 'GK': g.G - g.Ksmag, 'GW1': g.G - g.W1mag, 'GRP': g.grp}; q = ~g.known & (g.RUWE.fillna(1) < 1.4) & ~g.young & (g.phot_g_mean_mag < 20); off = {}
    for n, c in cols.items():
        for m in ('MGa', 'MJ'):
            y = g[m]; ok = q & c.notna() & y.notna(); x0, y0 = c[ok].values, y[ok].values; h = {'GRP': .03}.get(n, .12); d = np.full(len(g), np.nan)
            for i, (a, z) in enumerate(zip(c.values, y.values)):
                if not np.isfinite(a + z): continue
                h = max({'GRP': .03}.get(n, .12), np.sort(abs(x0 - a))[24] / 1.5)
                if h > .6: continue
                w = np.exp(-.5 * ((x0 - a) / h) ** 2)
                if w.sum() < 8: continue
                lo = np.median(np.repeat(y0, 1)[w > .3]) if (w > .3).sum() > 5 else np.nan; k = w > .3
                if k.sum() > 7: p = np.polyfit(x0[k] - a, y0[k], 1, w=w[k]); r = y0[k] - np.polyval(p, x0[k] - a); s = 1.4826 * np.median(abs(r - np.median(r))); k2 = abs(r - np.median(r)) < 2.5 * s + .02; p = np.polyfit((x0[k] - a)[k2], y0[k][k2], 1, w=w[k][k2]); d[i] = p[1] - z
            off[n + m] = d
    D = pd.DataFrame(off, g.index); g = g.join(D); g['over'] = D[['GJMGa', 'GKMGa', 'GW1MGa']].median(axis=1); return g, D
if __name__ == '__main__':
    g, D = run(); q = ~g.known & (g.RUWE.fillna(1) < 1.4) & ~g.young; eq = g.known & (g.sep < 400) & (g.dKb.abs() < .5); un = g.known & (g.sep < 400) & (g.dKb.abs() > 1)
    for c in [*D.columns, 'over']:
        s = g.loc[q, c].dropna(); e = g.loc[eq, c].dropna(); u = g.loc[un, c].dropna(); print(f"{c:7s} singles {len(s)} med {s.median():.2f} mad {1.4826*(s-s.median()).abs().median():.2f} p5 {s.quantile(.05):.2f} p95 {s.quantile(.95):.2f} | equal {len(e)} med {e.median():.2f} min {e.min():.2f} q10 {e.quantile(.1):.2f} | unequal {len(u)} med {u.median():.2f}")
    print(g[eq][['sheet', 'G', 'sep', 'dKb', 'dF', 'over', 'ruwe', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude']].round(2).to_string(index=False)); g[['sheet', 'G', 'grp', 'plx', 'MGa', 'mk', 'M', 'sep', 'dKb', 'dF', 'known', 'young', 'over', *D.columns, 'core']].to_parquet(O + 'ucd_lum.parquet')
