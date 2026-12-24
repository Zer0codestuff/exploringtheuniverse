"""PS1 (dec > -29) or SkyMapper DR4 colours of HEAVY, LIGHT and single red dwarfs -> data/planets/red/{list,phot}.parquet; restartable"""
import os, time, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree; D = 'data/planets/red/'; os.makedirs(D, exist_ok=True); fl = D + 'list.parquet'; f = D + 'phot.parquet'
if not os.path.exists(fl):
    K = ['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'parallax', 'G', 'c', 'm1', 'm2', 'eccentricity', 'period', 'significance', 'grp']; g = pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz', low_memory=False).rename(columns=dict(parallax_corrected='parallax')); g['c'] = g.phot_bp_mean_mag - g.phot_rp_mean_mag; g['G'] = g.phot_g_mean_mag
    r = pd.read_parquet('data/planets/hv/rdsel.parquet'); r = r.reset_index() if 'source_id' not in r else r; r = r[~r.wdhost.astype(bool)]; r['m1'], r['m2'], r['G'] = r.M1, r.M2, r.phot_g_mean_mag; r['c'] = r.phot_bp_mean_mag - r.phot_rp_mean_mag; A = pd.concat([g[(g.m1 < .55)], r[(r.M1 < .55) & ~r.source_id.isin(g.source_id)]]); A = A[A.period > 100]; H = A[A.m2 >= .95].assign(grp='HEAVY'); L = A[A.m2.between(.5, .7)].assign(grp='LIGHT').reset_index(drop=True)
    s = pd.read_parquet('data/planets/hv/glow0.parquet'); s = s[s.kind == 'train'].assign(grp='SINGLE', m1=np.nan, m2=np.nan, eccentricity=np.nan, period=np.nan, significance=np.nan).rename(columns={'phot_g_mean_mag': 'G'}).reset_index(drop=True); s['c'] = s.phot_bp_mean_mag - s.phot_rp_mean_mag; s = s[~s.source_id.isin(A.source_id)].reset_index(drop=True); O = [H]; F = lambda d: np.column_stack([d.G / .3, d.c / .08, np.log(d.parallax) / .3])
    for P, n in ((L, 3), (s, 10)):
        P = P[np.isfinite(F(P)).all(1)].reset_index(drop=True); i = cKDTree(F(P)).query(F(H[np.isfinite(F(H)).all(1)]), k=min(200, len(P)))[1]; used = []; q = set()
        for _ in range(n):
            for z in i:
                for c in z:
                    if c not in q: q.add(c); used.append(c); break
        O.append(P.iloc[used])
    S = pd.concat(O)[K].reset_index(drop=True); S.to_parquet(fl); print(S.grp.value_counts().to_dict(), S.groupby('grp')[['G', 'c', 'parallax']].median().round(2).to_dict(), flush=True)
S = pd.read_parquet(fl)
def go(r):
    p = r.dec > -29; cat, y = ('II/349/ps1', 2012.5) if p else ('II/379/smssdr4', 2017.); ra = r.ra + (y - 2017.5) * np.nan_to_num(r.pmra) / 3.6e6 / np.cos(np.radians(r.dec)); de = r.dec + (y - 2017.5) * np.nan_to_num(r.pmdec) / 3.6e6
    for k in range(6):
        try:
            x = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': cat, '-c': f'{ra:.6f} {de:+.6f}', '-c.rs': 5, '-out.max': 20, '-out.add': '_r', '-out': 'gmag,e_gmag,rmag,e_rmag,imag,e_imag,zmag,ymag' if p else 'uPSF,vPSF,gPSF,e_gPSF,rPSF,e_rPSF,iPSF,e_iPSF,zPSF'}, timeout=90); x.raise_for_status(); t = [z for z in x.text.split('\n') if z and z[0] != '#']
            if 'INFO' not in x.text: raise IOError('no header')
            o = pd.DataFrame([[pd.to_numeric(z.strip(), errors='coerce') for z in w.split('\t')] for w in t[3:]], columns=t[0].split('\t')) if len(t) > 3 else pd.DataFrame({'_r': [np.nan]}); o = o.rename(columns={a: a.replace('PSF', 'mag') for a in o.columns}); o['source_id'] = r.source_id; o['sv'] = 'PS1' if p else 'SM'; return o
        except Exception as e: err = str(e)[:80]; time.sleep(2 * 2 ** k)
    print('failed', r.source_id, err, flush=True)
O = [pd.read_parquet(f)] if os.path.exists(f) else []; done = set(O[0].source_id) if O else set(); J = [r for r in S.itertuples() if r.source_id not in done]; t0 = time.time()
with ThreadPoolExecutor(3) as p:
    for i, o in enumerate(p.map(go, J)):
        if o is not None: O.append(o.astype({c: float for c in o.columns if c not in ('source_id', 'sv')}))
        if i % 100 == 99: pd.concat(O).to_parquet(f); print(i + 1, 'of', len(J), f'{time.time() - t0:.0f}s', flush=True)
pd.concat(O).to_parquet(f); print('REDGET DONE')
