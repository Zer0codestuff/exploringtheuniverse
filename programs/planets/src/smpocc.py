"""Occurrence of companions for SMP=ucd|fgk from <SMP>_b.parquet and <SMP>_inj.parquet. Same cuts as occ4.py: S > 22, S_acc > 15, usable = residual rms after the best orbit < 2.2 noise; ultracool stars must also not be overluminous by 0.45 mag."""
from ucdbase import *; from scipy.stats import gamma
SC, SA, PL, PH, LV = 22., 15., 100, 1400, -3.; b = pd.read_parquet(O + SMP + '_b.parquet'); b = b[b.S.notna()].drop_duplicates('sid'); g = cat()
if SMP == 'ucd':
    L = pd.read_parquet(O + 'ucd_lum.parquet'); b['over'] = b.sid.map(L.over); b['known'] = b.sid.map(L.known); b['core'] = b.sid.map(g.core); b = b[b.core.fillna(False).astype(bool)]; b['clean'] = b.over.isna() | (b.over < .45)
else: b['clean'] = True; b['over'] = np.nan
us = b[(b.rms1 < 2.2 * b.se)].copy(); us['clean'] &= us.n >= 22; print(SMP, 'searched', len(b), 'usable', len(us), 'clean', us.clean.sum(), 'no colour test', int(us.over.isna().sum()))
d = us[(us.S > SC) & us.P.between(50, 6000) & us.m.between(.2, 40)].copy(); d['ok'] = (d.S_acc > SA) & d.P.between(PL, PH) & (d.lfv < LV); c = ['sid', 'name', 'G', 'plx', 'M', 'mk', 'n', 'P', 'e', 'a', 'm', 'S', 'lfv', 'S_acc', 'S_sa', 'S_f0', 'S_f1', 'over', 'ruwe', 'ok']; d.to_csv(O + SMP + '_det.csv', index=False); d.to_csv(O + SMP + '_det.csv', index=False); fa = -np.expm1(-np.exp(-(SC - us.mu) / us.beta)); print('expected false alarms above S and lfv cuts, any period', round(np.minimum(fa, 1e-3).sum(), 2)); print(d[d.ok].sort_values('m')[c].round(2).to_string(index=False) if '-v' in sys.argv else len(d))
f_ = O + SMP + '_inj.parquet'
if os.path.exists(f_):
    I = pd.read_parquet(f_); I = I[I.sid.isin(us[us.clean].sid)]; w = I.m ** -.3; z = us.set_index('sid'); I['lfv'] = np.log10(np.maximum(-np.expm1(-np.exp(-(I.S - I.sid.map(z.mu)) / I.sid.map(z.beta))), 1e-99)); me = (I.lfv < LV) & (I.S > SC) & (I.Sacc > SA) & I.Pf.between(PL, PH) & (I.rr < 2.2 if 'rr' in I else True); T0 = us[us.clean]; o = []
    for lo, hi in dict(ucd=((.02, .2), (.02, .0705), (.0705, .2), (.02, .075), (.075, .085), (.085, .2)), fgk=((.6, 1.15), (.66, .85), (.85, 1.1)))[SMP]:
        for lab, m0, m1 in (('0.3 to 3', .3, 3), ('1 to 13', 1, 13), ('3 to 13', 3, 13), ('0.3 to 13', .3, 13), ('13 to 40', 13, 40)):
            i = I.M.between(lo, hi); T = T0[T0.M.between(lo, hi)]; C = w[me & i & I.mf.between(m0, m1)].sum() / w[i & I.P.between(PL, PH) & I.m.between(m0, m1)].sum(); D = d[d.ok & d.clean & d.M.between(lo, hi) & d.m.between(m0, m1)]; k = len(D); ne = len(T) * C; q = gamma.ppf([.16, .5, .84, .025, .975, .95], k + .5) / ne
            o.append(dict(smp=SMP, lo=lo, hi=hi, mass=lab, n=len(T), medM=T.M.median(), k=k, comp=C, neff=ne, f=q[1], f16=q[0], f84=q[2], f025=q[3], f975=q[4], f95=q[5])); print(f'{lo}-{hi} {lab:9s} n {len(T)} k {k} comp {C:.2f} neff {ne:.0f}: {100*q[1]:.2f}% [{100*q[0]:.2f}, {100*q[2]:.2f}] 95% upper {100*q[5]:.2f}')
    pd.DataFrame(o).to_csv(O + SMP + '_occ.csv', index=False)
