"""Known hosts against the 40 quiet stars used for their expected chance: brightness, noise, number of transits, signal"""
import pandas as pd, numpy as np; D = 'data/planets/cj/'; O = 'programs/planets/out/'
n = pd.read_parquet(D + 'knownfgk.parquet'); b = pd.read_parquet(O + 'fgk_b.parquet').drop_duplicates('sid').set_index('sid'); I = pd.read_parquet(D + 'knownfgk_inj.parquet'); R = []
for i, x in n.iterrows():
    j = I[I.i == i]; m = b.loc[j.sid]; o = b.loc[x.sid]; a = x.pl_bmassj * 9.546e-4 / o.M * (o.M * (x.pl_orbper / 365.25) ** 2) ** (1 / 3) * o.plx
    R.append(dict(name=x.pl_name, G=o.G, Gm=m.G.median(), plx=o.plx, rms1=o.rms1 * 1e3 if o.rms1 < 5 else o.rms1, rms1m=m.rms1.median() * 1e3, se=o.se * 1e3, sem=m.se.median() * 1e3, a_pub=a * 1e3, S=o.S, Sm=j.S.median(), Pfit=o.P, P=x.pl_orbper, mfit=o.m, m=x.pl_bmassj, prov=x.pl_bmassprov, p=x.p))
R = pd.DataFrame(R); R['noise_ratio'] = R.rms1 / R.rms1m; print(R.sort_values('G').round(2).to_string()); print(b.columns.tolist())
us = b[b.S.notna() & (b.rms1 < 2.2 * b.se) & (b.n >= 22) & b.M.between(.66, 1.12)]; q = us.lfv > -2
print(us.groupby(pd.cut(us.G, [0, 5, 6, 7, 8, 9, 10, 12, 16])).apply(lambda z: pd.Series(dict(n=len(z), quiet=(z.lfv > -2).mean(), rms_all=z.rms1.median() * 1e3, rms_quiet=z.rms1[z.lfv > -2].median() * 1e3, rr_q=(z.rms1 / z.se)[z.lfv > -2].median(), rr_nq=(z.rms1 / z.se)[z.lfv <= -2].median()))).round(2))
