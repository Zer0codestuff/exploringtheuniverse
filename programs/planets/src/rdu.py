"""SDSS and SkyMapper u of heavy hosts, 150 light hosts, 150 single red dwarfs (same brightness and colour), 3 arcsec cones at the epoch of the survey. -> data/planets/hv/sdssu.parquet"""
import requests, numpy as np, pandas as pd, time; from concurrent.futures import ThreadPoolExecutor; D = 'data/planets/hv/'
R = pd.read_parquet(D + 'rdsel.parquet'); a = pd.read_parquet(D + 'glow0.parquet').drop_duplicates('source_id').set_index('source_id'); R = R[~R.wdhost.astype(bool) & (R.period > 100)]; H = R.index[R.M2 > .85]; L = R[(R.grp == 'LIGHT')]; L = L[abs(L.b) > 25].sample(150, random_state=5).index; T = a[a.kind == 'train']; T['b'] = pd.read_parquet(D + 'glow0.parquet').drop_duplicates('source_id').set_index('source_id').get('b', np.nan); T = T.sample(150, random_state=6).index
def go(z):
    s, k = z; r = a.loc[s]; O = []
    for cat, ep, cols in (('V/154/sdss16', 2006, 'umag,e_umag,gmag,e_gmag,rmag,imag,zmag,mode'), ('II/379/smssdr4', 2017, 'uPSF,e_uPSF,vPSF,e_vPSF,gPSF,rPSF,iPSF,zPSF')):
        if (cat[0] == 'V' and r.dec < -12) or (cat[0] == 'I' and r.dec > 10): continue
        de = r.dec + (ep - 2017.5) * r.pmdec / 3.6e6; ra = r.ra + (ep - 2017.5) * r.pmra / 3.6e6 / np.cos(np.radians(r.dec))
        for n in range(3):
            try:
                t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': cat, '-c': f'{ra:.6f} {de:+.6f}', '-c.rs': 2, '-out': cols}, timeout=60).text; l = [x for x in t.split('\n') if x and x[0] != '#']
                for x in l[3:]: O.append(dict(source_id=s, kind=k, cat=cat[:2], **{c: pd.to_numeric(v.strip(), errors='coerce') for c, v in zip(l[0].split('\t'), x.split('\t'))}))
                break
            except Exception: time.sleep(4)
    return O
if __name__ == '__main__':
    J = [(s, 'heavy') for s in H] + [(s, 'light') for s in L] + [(s, 'single') for s in T]; Z = []
    with ThreadPoolExecutor(3) as ex:
        for i, o in enumerate(ex.map(go, J)):
            Z += o
            if i % 50 == 49: pd.DataFrame(Z).to_parquet(D + 'sdssu.parquet'); print(i + 1, len(Z), flush=True)
    pd.DataFrame(Z).to_parquet(D + 'sdssu.parquet'); print('U DONE', len(Z))
