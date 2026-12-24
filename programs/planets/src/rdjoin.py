"""Do blue light (BP/RP spectra) and GALEX agree star by star? For every host with a blue excess: brightness at 487 nm of the extra light -> cooling age and temperature of a white dwarf of the orbit's mass -> predicted M_NUV, against what GALEX saw."""
import sys; sys.argv = ['x', 'light', '.95']; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd; import rdnuv as n, rdglow as W; D = n.D; O = 'programs/planets/out/'
R = pd.read_parquet(D + 'rdsel.parquet'); u = n.stars(D + 'nuv.parquet', R[['parallax', 'M2']])[['lim', 'Mlim', 'nuv', 'MN', 'sep']]; ages = np.geomspace(.03, 13, 300)
def teff(m, a): t = W.T[W.MS[np.argmin(abs(W.MS - m))]]; i = np.argsort(t[:, 48]); return np.interp(a * 1e9, t[i, 48], t[i, 0])
def pred(M2, Mg):
    m = min(M2, 1.33); g = W.wd(np.full(300, m), np.log10(ages * 1e9))['g']; k = np.argmin(abs(g - Mg)); return ages[k], teff(m, ages[k]), n.mnuv(m, ages[k:k + 1])[0]
def table(f):
    o = pd.read_csv(O + f).set_index('source_id'); o = o[o.good & (o.x > 0)] if 'hit' not in o or 'heavy' in f else o[o.hit]; o['Mex'] = o.Mhost - 2.5 * np.log10(o.x); o['dM'] = 1.086 * o.ex / o.x; o = o.drop(columns=[c for c in ('lim', 'Mlim') if c in o]).join(u); P = np.array([pred(r.M2, r.Mex) for r in o.itertuples()]); lo = np.array([pred(r.M2, r.Mex + max(r.dM, .3))[2] for r in o.itertuples()]); o['age'], o['T'], o['pN'], o['pN_faint'] = *P.T, lo; return o
if __name__ == '__main__':
    pd.set_option('display.width', 250); C = ['G', 'M2', 'x0', 'x1', 'x2', 'ex', 'Mex', 'age', 'T', 'pN', 'pN_faint', 'Mlim', 'MN', 'b']
    for f in ('rdblue_light.csv', 'rdblue_heavy.csv'):
        o = table(f); c = o[o.Mlim.notna()]; print(f, 'with blue light', len(o), 'covered by GALEX', len(c)); print((c if 'light' in f else o).sort_values('pN')[C].round(2).to_string())
        s = c.pN < c.Mlim - .3; s2 = c.pN_faint < c.Mlim - .3; print('should be seen:', s.sum(), 'seen', c.MN[s].notna().sum(), '| should be seen even if 1 sigma (0.3 mag at least) fainter:', s2.sum(), 'seen', c.MN[s2].notna().sum(), '| should not be seen', (~s).sum(), 'seen', c.MN[~s].notna().sum())
