"""how rare are such colours? SDSS point sources around 1655320150095987968 with the same r - i"""
import requests, io, numpy as np, pandas as pd
t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': 'V/154/sdss16', '-c': '260.16581 +73.9805', '-c.rm': 45, '-out.max': 100000, 'mode': '1', 'class': '6', 'rmag': '17.0..19.3', '-out': 'RA_ICRS,DE_ICRS,umag,gmag,rmag,imag,zmag,e_umag,e_gmag,pmRA,pmDE'}, timeout=600).text
l = [x.split('\t') for x in t.split('\n') if x and x[0] != '#']; d = pd.DataFrame(l[3:], columns=l[0]).apply(pd.to_numeric, errors='coerce'); d['ri'] = d.rmag - d.imag; d['gr'] = d.gmag - d.rmag; d['ug'] = d.umag - d.gmag; m = d[d.ri.between(1.08, 1.32) & (d.imag > 14.5)]
print(len(d), 'stars, red dwarfs', len(m), 'g-r median %.3f scatter %.3f; u-g median %.2f, scatter %.2f (u error < 0.2)' % (m.gr.median(), 1.48 * (m.gr - m.gr.median()).abs().median(), m[m.e_umag < .2].ug.median(), 1.48 * (m[m.e_umag < .2].ug - m[m.e_umag < .2].ug.median()).abs().median()))
print('g-r < 1.20:', (m.gr < 1.2).sum(), '; and u-g < 1.7:', ((m.gr < 1.2) & (m.ug < 1.7)).sum()); print(m[m.gr < 1.25].round(3).to_string())
