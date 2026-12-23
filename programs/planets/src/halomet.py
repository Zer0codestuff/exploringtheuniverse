"""Metallicity (order: GSP-Spec calibrated, XP) and host mass for the halo project -> data/planets/halo/host.parquet
Mass: M_Ks relation of Mann+2019 (weakly metallicity dependent) for 4.6 < M_Ks < 10.4 when 2MASS exists, otherwise MIST v1.2 at M_G, [M/H] = [Fe/H] + 0.2 for [Fe/H] < -0.5 (alpha elements), 12 Gyr (thin: 5 Gyr)."""
import sys, glob, os; sys.path.insert(0, '.'); sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd; from gdr4 import tap
from scipy.interpolate import RegularGridInterpolator
H = 'data/planets/halo/'
def SEL(): return pd.concat([pd.read_parquet(H + 'sel3.parquet'), pd.read_parquet(H + 'sel.parquet'), pd.read_parquet(H + 'sel2.parquet').assign(added=True), pd.read_parquet(H + 'sel4.parquet').assign(added=True)], ignore_index=True).drop_duplicates('source_id')     # unbiased disc controls thick2, thin2 first
def aux():
    f = H + 'aux4.parquet'
    if os.path.exists(f): return pd.read_parquet(f)
    old = pd.read_parquet(H + 'aux3.parquet'); prev = pd.read_parquet(H + 'host.parquet').source_id; ids = SEL().source_id; ids = ids[~ids.isin(prev)].values; R = [old]
    for k in range(0, len(ids), 1500):
        q = ','.join(map(str, ids[k:k + 1500]))
        R.append(tap.tap(f"select n.source_id, t.ks_m, t.ks_msigcom, t.j_m, t.ph_qual, n.angular_distance from gaiadr3.tmass_psc_xsc_best_neighbour as n join gaiadr3.tmass_psc_xsc_join as x on x.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid join gaiadr1.tmass_original_valid as t on t.designation=x.original_psc_source_id where n.source_id in ({q})"))
        print(k, len(R[-1]), flush=True)
    r = pd.concat(R).drop_duplicates('source_id'); r.to_parquet(f); return r
def mist():
    fe = {}; ages = (9.70, 10.10)
    for p in glob.glob('data/planets/iso/x/*/*feh_*'):
        z = p.split('feh_')[1][:5]; z = float(z[1:]) * (-1 if z[0] == 'm' else 1); rows = [l.split() for l in open(p) if l[0] != '#' and l.strip()]; a = np.array([[float(x[1]), float(x[2]), float(x[30]), float(x[31]) - float(x[32]), float(x[33])] for x in rows]); fe[z] = a
    zs = sorted(fe); mg = np.arange(-1, 14.01, .1); T = np.full((len(ages), len(zs), len(mg)), np.nan); Cc = T.copy()
    for i, ag in enumerate(ages):
        for j, z in enumerate(zs):
            a = fe[z]; k = (abs(a[:, 0] - ag) < .011) & (a[:, 4] <= 2) & (a[:, 4] >= -1); b = a[k]; o = np.argsort(b[:, 1]); b = b[o]; g = np.minimum.accumulate(b[:, 2]); u = np.r_[True, np.diff(g) < 0]; T[i, j] = np.interp(-mg, -g[u], b[u, 1]); Cc[i, j] = np.interp(-mg, -g[u], b[u, 3])
    return [RegularGridInterpolator(([5., 12.5], zs, mg), X, bounds_error=False, fill_value=None) for X in (T, Cc)]
def mann(mk): x = mk - 7.5; return 10 ** np.polyval([-2.13e-4, 1.42e-4, 7.87e-3, -8.43e-4, -.208, -.642], x)
if __name__ == '__main__':
    g = SEL().merge(aux(), on='source_id', how='left'); m = g.mh_gspspec_calib.where((g.mh_gspspec_upper - g.mh_gspspec_lower) < .6); g['feh'], g['fsrc'] = m, np.where(m.notna(), 'gsp', '')
    for c, n in (('mh_xgboost', 'xp'),):
        k = g.feh.isna() & g[c].notna(); g.loc[k, 'feh'] = g[c][k]; g.loc[k, 'fsrc'] = n
    print(g.groupby(['cls', 'fsrc']).size().unstack()); k = m.notna() & g.mh_xgboost.notna(); print('gsp-xp', (m - g.mh_xgboost)[k].describe().round(2).to_dict()); k &= g.cls.eq('halo'); print('halo gsp-xp', (m - g.mh_xgboost)[k].describe().round(2).to_dict())
    d = dict(halo=-1.1, mpoor=-1.4, thick=-.5, thin=-.05, thick2=-.5, thin2=-.05); z = g.feh.fillna(g.cls.map(d)); z = (z + np.where(z < -.5, .2, 0)).clip(-2.5, .5); age = np.where(g.cls.isin(['thin', 'thin2']), 5., 12.5); I, CI = mist(); X = np.column_stack([age, z, g.MG.clip(-1, 14)]); g['Mi'], g['ci'] = I(X), CI(X); g['MK'] = g.ks_m + 5 * np.log10(g.parallax) - 10; km = (g.ks_msigcom < .1) & g.MK.between(4.6, 10.4); g['Mk'] = np.where(km, mann(g.MK), np.nan); g['M'] = g.Mk.fillna(g.Mi)
    q = g[km]; print((q.Mk / q.Mi).groupby([q.cls, pd.cut(q.MG, [6, 7, 8, 9, 10, 11, 12, 13])], observed=True).agg(['size', 'median', 'std']).round(3)); print('colour minus MIST', (g.bp_rp - g.ci).groupby([g.cls, pd.cut(g.MG, [2, 4, 5, 6, 7, 8, 9, 10, 12])], observed=True).median().unstack(0).round(2)); print(g.groupby('cls').M.describe().round(2)); g.to_parquet(H + 'host.parquet')
