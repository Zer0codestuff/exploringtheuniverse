"""Wide companions (same parallax and proper motion, up to 50,000 au) of the heavy red dwarf systems, from Gaia DR3 at the VizieR mirror; they date the systems. -> out/rdwide.csv. Control: the same search with the proper motion turned by 180 degrees."""
import requests, numpy as np, pandas as pd, time, io; R = pd.read_parquet('data/planets/hv/rdsel.parquet'); a = pd.read_parquet('data/planets/hv/glow0.parquet').drop_duplicates('source_id').set_index('source_id'); H = R[~R.wdhost.astype(bool) & (R.period > 100) & (R.M2 > .85)]; O = []; C = []
def viz(src, ra, dec, rad, out):
    for k in range(4):
        try: t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': src, '-c': f'{ra:.6f} {dec:+.6f}', '-c.rm': f'{rad:.2f}', '-out': out, '-out.max': 100000, 'Plx': f'>{plxmin:.2f}'}, timeout=100); t.raise_for_status(); L = [l for l in t.text.split('\n') if l and l[0] != '#']; return pd.DataFrame([[pd.to_numeric(y.strip(), errors='coerce') for y in l.split('\t')] for l in L[3:]], columns=L[0].split('\t')) if len(L) > 3 else pd.DataFrame()
        except Exception as e: err = e; time.sleep(5)
    print('ERR', err); return pd.DataFrame()
for s, r in H.iterrows():
    z = a.loc[s]; plxmin = z.parallax * .8; rad = min(50 * z.parallax / 60, 12); d = viz('I/355/gaiadr3', z.ra, z.dec, rad, 'Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BPmag,RPmag,RUWE,[Fe/H]')
    if not len(d): print(s, 'none'); continue
    d = d[d.Source.astype('int64') != s]; d['sep'] = 3600 * np.hypot((d.RA_ICRS - z.ra) * np.cos(np.radians(z.dec)), d.DE_ICRS - z.dec); d['au'] = d.sep * 1e3 / z.parallax
    for sg, B in ((1, O), (-1, C)):
        dv = 4.74 * np.hypot(d.pmRA - sg * z.pmra, d.pmDE - sg * z.pmdec) / z.parallax; ok = (abs(d.Plx - z.parallax) < 3 * np.hypot(d.e_Plx, .05) + .03 * z.parallax) & (dv < 2.5 + 40 / np.sqrt(d.au.clip(1)) + 3 * 4.74 * d.e_Plx / z.parallax)
        for q in d[ok].assign(dv=dv[ok]).itertuples(): B.append(dict(host=s, M2=r.M2, comp=q.Source, sep=q.sep, au=q.au, dv=q.dv, G=q.Gmag, MG=q.Gmag + 5 * np.log10(z.parallax / 100), bprp=q.BPmag - q.RPmag, plx=q.Plx, e=q.e_Plx, hplx=z.parallax)); print('PAIR' if sg > 0 else 'control', B[-1], flush=True)
pd.DataFrame(O).to_csv('programs/planets/out/rdwide.csv', index=False); print('WIDE DONE', len(H), len(O), 'control', len(C))
