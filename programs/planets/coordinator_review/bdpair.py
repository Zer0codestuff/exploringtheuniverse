"""Coordinator check of the hidden brown dwarf pair 2MASS J16371189+6435475: mass from the published orbits (all solutions, DR3 and DR4), host mass from the infrared, neighbours."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, '.')
from gdr4 import tap
S = 1635111852228375168
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 60)
for t in ['nss_two_body_orbit', 'nss_two_body_orbit_supp']:
    try:
        o = tap.tap(f'select * from gaiadr4.{t} where source_id = {S}'); print(t); print(o.dropna(axis=1, how='all').T.to_string()[:3500])
    except Exception as e: print(t, str(e)[-150:])
try: print(tap.tap(f"select n.* from gaiadr3.nss_two_body_orbit n where source_id = {S}").dropna(axis=1, how='all').T.to_string()[:2000])
except Exception as e: print('dr3', str(e)[-150:])
print(tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as gmag, bp_rp, parallax, pmra, pmdec, 3600*distance(point(ra,dec),point(249.2996,64.5966)) as sepa from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(249.2996,64.5966,0.01))").to_string())
