"""Published rates with the two repairs: chance test on injected data (nullfix.py), and only stars where a planet could be seen in the denominator. fixrates.py ucd|m|halo"""
import sys, os; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd; from scipy.stats import gamma; np.seterr(all='ignore')
O, D = 'programs/planets/out/', 'data/planets/cj/'; w_ = sys.argv[1]
def q_(k, ne): return 100 * gamma.ppf([.5, .16, .84, .025, .975, .95], k + .5) / ne
def fx(s): f = pd.read_parquet(D + f'fix_{s}.parquet'); f = f[~f.bad.astype(bool)]; print(s, 'injections repeated', len(f), 'identical signal', f.same.mean().round(4), 'passed old cuts', f.passed.sum()); f['ok'] = f.lfn < -3; return f.set_index('k')
if w_ == 'ucd':
    from smpocc_cols import clean_ucd
if w_ in ('fgk', 'ucd'):
    sm = w_; b = pd.read_parquet(O + sm + '_b.parquet'); b = b[b.S.notna()].drop_duplicates('sid'); 
    if sm == 'ucd': b = clean_ucd(b)
    else: b['clean'] = b.n >= 22
    us = b[(b.rms1 < 2.2 * b.se) & b.clean].copy(); z = us.set_index('sid'); I = pd.read_parquet(O + sm + '_inj.parquet').reset_index(drop=True); f = fx(sm); I = I[I.sid.isin(us.sid)].copy(); I['lo'] = np.log10(np.maximum(-np.expm1(-np.exp(-(I.S - I.sid.map(z.mu)) / I.sid.map(z.beta))), 1e-99))
    me = (I.S > 22) & (I.Sacc > 15) & I.Pf.between(100, 1400) & (I.rr < 2.2); w = I.m ** -.3; J = I.index.isin(f.index); I['ok'] = f.ok.reindex(I.index).fillna(False).astype(bool); d = us[(us.S > 22) & (us.S_acc > 15) & (us.lfv < -3) & us.P.between(100, 1400)]
    for lo, hi in dict(ucd=((.02, .2), (.02, .075), (.075, .2)), fgk=((.6, 1.15), (.66, .85), (.85, 1.12)))[sm]:
        for m0, m1 in ((1, 13), (3, 13), (.3, 3)):
            i = I.M.between(lo, hi); bo = i & I.P.between(100, 1400) & I.m.between(m0, m1); mm = me & i & I.mf.between(m0, m1); C0 = w[mm & (I.lo < -3)].sum() / w[bo].sum(); C1 = w[mm & I.ok & J].sum() / w[bo & J].sum(); T = us[us.M.between(lo, hi)]; dd = d[d.M.between(lo, hi) & d.m.between(m0, m1)]; N1 = int(((T.lfv > -2) | T.sid.isin(dd.sid)).sum()); a, c = q_(len(dd), len(T) * C0), q_(len(dd), N1 * C1); print(f'{sm} {lo}-{hi} m {m0}-{m1}: found {len(dd)}; OLD {len(T)} x {C0:.2f}: {a[0]:.2f}% [{a[1]:.2f}, {a[2]:.2f}] 95% below {a[5]:.2f} | NEW {N1} x {C1:.2f} (n inj {int((bo & J).sum())}): {c[0]:.2f}% [{c[1]:.2f}, {c[2]:.2f}] 95% below {c[5]:.2f}; 3/N {300 / (N1 * C1):.2f}')
if w_ == 'm':
    b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid').set_index('sid'); r = pd.read_parquet(O + 'ratio.parquet').set_index('sid'); o = pd.read_csv(O + 'occ4.csv'); p = r.join(b[['lfap']]); M = pd.read_parquet(O + 'occ_inj2.parquet').drop_duplicates('sid').set_index('sid').M
    from occ import host; b2 = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid'); al, us = host(b2); us = us.merge(r.reset_index()[['sid', 'clean']], on='sid')
    for x in o[o.clean].itertuples():
        T = us[us.M.between(x.lo, x.hi) & us.clean]; N1 = int((T.lfap > -2).sum()) + x.k; a, c = q_(x.k, x.n * x.comp), q_(x.k, N1 * x.comp); print(f'M {x.lo}-{x.hi} {x.mass}: found {x.k}; OLD {x.n} (now counted {len(T)}) x {x.comp:.2f}: {a[0]:.2f}% [{a[1]:.2f}, {a[2]:.2f}] | NEW {N1}: {c[0]:.2f}% [{c[1]:.2f}, {c[2]:.2f}], 95% {c[3]:.2f} to {c[4]:.2f}')
