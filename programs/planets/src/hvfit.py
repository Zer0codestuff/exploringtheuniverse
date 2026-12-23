"""Heavy dark companions: own orbits from raw epochs for the targets (23 dark ones above 0.85 Msun) and controls (ordinary white dwarfs; companions that the infrared test calls luminous) -> out/win_hv.csv. usage: hvfit.py list | fit"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import os, numpy as np, pandas as pd; O = 'programs/planets/out/'; w = pd.read_csv(O + 'heavy_sep.csv').set_index('source_id')
h = w[(w.M2 > .85) & ((w.src == 'GAMS') | (w.dark == True) | (w.pA > .5) | (w.pB > .5))].assign(kind='heavy'); r = w[~w.index.isin(h.index) & w.G.between(9, 15.5) & (w.P < 3000)]; wd = r[r.M2.between(.5, .7) & (r.pA > .9) & (r.pB > .9)]; wd = wd.sample(min(25, len(wd)), random_state=1).assign(kind='white dwarf'); lu = r[r.M2.between(.5, 1.3) & (r.pd1 < .02) & (r.dark == False) & (r.M1 < 1.05)]; lu = lu.sample(min(25, len(lu)), random_state=1).assign(kind='luminous'); L = pd.concat([h, wd, lu])
if sys.argv[1] == 'list': L.reset_index()[['source_id']].to_csv(O + 'hvraw.csv', index=False); print(L.kind.value_counts().to_dict()); sys.exit()
from multiprocessing import Pool; import build; from bdfit import fit, m2
def one(a):
    s, r = a
    try:
        b = build.one(s); b = b.sort_values('t').reset_index(drop=True); c = lambda f: np.minimum((f['res'] / np.hypot(b.s, .1)) ** 2, 25).sum(); f = min((fit(b, (r.P, min(r.e, .9), p), .1) for p in (0, .2, .4, .6, .8)), key=c); k = abs(f['res']) < 6 * max(1.4826 * np.median(abs(f['res'])), .1); b = b[k].reset_index(drop=True); f = fit(b, (f['P'], f['e'], f['ph']), .1); f['rms'] = f['res'].std(); return s, f, len(b)
    except Exception as e: return s, repr(e)[:100], 0
if __name__ == '__main__':
    with Pool(2) as p: R = p.map(one, list(L.iterrows()), chunksize=2)
    o = []
    for s, f, n in R:
        if n == 0: print(s, f); continue
        r = L.loc[s]; M2 = m2(f['a'], f['plx'], f['P'], r.M1) / 1047.6; Mt = r.M1 + M2; o.append(dict(source_id=s, role='target', role2=r.kind, phot_g_mean_mag=r.G, parallax=f['plx'], period=f['P'], eccentricity=f['e'], ph=f['ph'], TA=f['ti'][0], TB=f['ti'][1], TF=f['ti'][2], TG=f['ti'][3], semi_major_axis=f['a'], inclination=f['inc'], M1=r.M1, M2=M2, M2_pub=r.M2, P_pub=r.P, e_pub=r.e, plx_pub=r.plx, rms=f['rms'], n=n, sep=f['plx'] * (Mt * (f['P'] / 365.25) ** 2) ** (1 / 3), Mt=Mt, pA=r.pA, pB=r.pB))
    d = pd.DataFrame(o); d.to_csv(O + 'win_hv.csv', index=False); print(d[['source_id', 'role2', 'phot_g_mean_mag', 'M1', 'M2', 'M2_pub', 'period', 'P_pub', 'eccentricity', 'e_pub', 'parallax', 'plx_pub', 'semi_major_axis', 'sep', 'rms', 'n']].round(3).to_string())
