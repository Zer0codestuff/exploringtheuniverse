import requests, numpy as np, pandas as pd
def viz(p, to=200): t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params=p, timeout=to).text; l = [x.split('\t') for x in t.split('\n') if x and x[0] != '#']; return pd.DataFrame(l[3:], columns=l[0]) if len(l) > 3 else pd.DataFrame()
d = viz({'-source': 'V/154/sdss16', '-c': '260.16581 +73.9805', '-c.rm': 25, '-out.max': 100000, 'mode': '1', 'gmag': '20.5..22.1', '-out': 'class,umag,gmag,rmag'}).apply(pd.to_numeric, errors='coerce'); b = d[(d.umag - d.gmag < .8) & d.gmag.between(20.7, 21.9)]; A = np.pi * (25 / 60) ** 2; print('SDSS sources g 20.7 to 21.9 with u - g < 0.8 (any shape): %d in %.2f sq deg = %.0f per sq deg; chance within 0.3 arcsec %.1e, within 1 arcsec %.1e' % (len(b), A, len(b) / A, len(b) / A * np.pi * (.3 / 3600) ** 2, len(b) / A * np.pi * (1 / 3600) ** 2))
x = viz({'-source': 'II/246/out', '-c': '260.16581 +73.9805', '-c.rs': 3, '-out': '2MASS,Jmag,Kmag'}); print(x.to_string())
for u, p in (('https://simbad.cds.unistra.fr/simbad/sim-id', dict(Ident='Gaia DR3 1655320150095987968')), ('https://simbad.u-strasbg.fr/simbad/sim-coo', dict(Coord='260.16581 +73.9805', Radius='5', **{'Radius.unit': 'arcsec'})), ('https://simbad.cfa.harvard.edu/simbad/sim-coo', dict(Coord='260.16581 +73.9805', Radius='5', **{'Radius.unit': 'arcsec', 'output.format': 'ASCII'}))):
    try: t = requests.get(u, params=p, timeout=25).text; print(u, len(t), 'not found' in t.lower() or 'No astronomical object' in t, t[:150].replace('\n', ' ') if 'ASCII' in str(p) else '')
    except Exception as e: print(u, str(e)[:70])
for c in ('I/358/varisum', 'J/MNRAS/518/2991', 'J/MNRAS/529/3729', 'I/357/tbooc', 'J/A+A/674/A34', 'IX/68/erass1m', 'B/wds/wds', 'J/ApJS/259/5'):
    try: z = viz({'-source': c, '-c': '260.16581 +73.9805', '-c.rs': 5, '-out.max': 5}, 40); print(c, len(z), z.iloc[0].to_dict() if len(z) and c != 'I/357/tbooc' else '')
    except Exception as e: print(c, str(e)[:50])
