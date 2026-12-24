"""Goal I, question 2: GALEX sources (II/335) within 6 arcmin of red dwarf orbit hosts, position moved to 2008 -> data/planets/hv/nuv.parquet. usage: rdnuvget.py"""
import requests, io, time, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; D = 'data/planets/hv/'
S = pd.read_parquet(D + 'rdsel.parquet'); S = S[~S.wdhost.astype(bool) & (S.period > 100)]; h = S[S.M2 > .85]; l = S[S.grp == 'LIGHT'].sample(500, random_state=8); S = pd.concat([h, l]); t = 2008 - 2017.5; S['r0'] = S.ra + t * S.pmra / 3.6e6 / np.cos(np.radians(S.dec)); S['d0'] = S.dec + t * S.pmdec / 3.6e6
def go(s):
    for k in range(5):
        try:
            r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': 'II/335/galex_ais', '-c': f'{S.r0[s]:.6f} {S.d0[s]:+.6f}', '-c.rm': '6', '-out.max': '3000', '-out': 'RAJ2000,DEJ2000,NUVmag,e_NUVmag,FUVmag,e_FUVmag,NUVexp,Nafl,r.fov'}, timeout=60); r.raise_for_status(); t = [x for x in r.text.split('\n') if x and x[0] != '#']
            if 'INFO' not in r.text: raise IOError('no header')
            o = pd.DataFrame([[pd.to_numeric(y.strip(), errors='coerce') for y in x.split('\t')] for x in t[3:]], columns=t[0].split('\t')) if len(t) > 3 else pd.DataFrame(dict(RAJ2000=[np.nan])); o['source_id'] = s; o['sep'] = 3600 * np.hypot((o.RAJ2000 - S.r0[s]) * np.cos(np.radians(S.d0[s])), o.get('DEJ2000', np.nan) - S.d0[s]); return o
        except Exception as e: err = str(e)[:80]; time.sleep(2 * 2 ** k)
    print('ERR', s, err, flush=True)
with ThreadPoolExecutor(2) as ex: R = [x for x in ex.map(go, S.index) if x is not None]
a = pd.concat(R, ignore_index=True); a.to_parquet(D + 'nuv.parquet'); print(a.source_id.nunique(), a[a.RAJ2000.notna()].source_id.nunique(), 'NUVGET DONE')
