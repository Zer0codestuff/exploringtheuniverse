"""Audit of Gaia DR4 4404112795931977984 (dusty K dwarf): all catalogues, own query -> out/dust1.txt"""
import sys; sys.path[:0] = ['.']; import requests, numpy as np, pandas as pd, healpy as hp; from gdr4 import tap; S = 4404112795931977984; out = open('programs/planets/out/dust1.txt', 'w'); pd.set_option('display.width', 250)
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
def q(t, c='*', k='source_id'):
    try: d = tap.tap(f'select {c} from gaiadr4.{t} where {k} = {S}'); return d
    except Exception as e: say(t, 'ERROR', str(e)[:150])
g = q('gaia_source'); r = g.iloc[0]; say({c: r[c] for c in g.columns if pd.notna(r[c]) and any(x in c for x in ('ra', 'dec', 'parallax', 'pm', 'ruwe', 'radial', 'vbroad', 'rv_', 'grvs', 'mag', 'excess', 'teff', 'logg', 'mh_', 'azero', 'ag_', 'non_single', 'variab', 'ipd', 'matched', 'visib', 'solved', 'distance')) and 'error' not in c or c in ('parallax_error', 'radial_velocity_error')})
for t in ('ap_xp', 'astrophysical_parameters', 'all_source_astrometry', 'nss_two_body_orbit', 'nss_acceleration_astro', 'vari_summary', 'vari_rotation_modulation', 'ap_esphs', 'ap_flame'):
    d = q(t)
    if d is not None: say('==', t, len(d)); [say({c: (round(x, 5) if isinstance(x, float) else x) for c, x in d.iloc[i].items() if pd.notna(x) and 'flags' not in c}) for i in range(min(len(d), 3))]
RA, DE = 236.96907, -1.49916
for cat, rs, o in (('V/154/sdss16', 5, 'umag,gmag,rmag,imag,zmag,mode,class'), ('II/349/ps1', 4, 'gmag,rmag,imag,zmag,ymag'), ('II/379/smssdr4', 4, 'uPSF,vPSF,gPSF,rPSF,iPSF,zPSF'), ('II/336/apass9', 5, 'Vmag,Bmag,g_mag,r_mag,i_mag'), ('II/246/out', 4, 'Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg'), ('II/365/catwise', 4, 'W1mproPM,W2mproPM'), ('II/328/allwise', 4, 'W1mag,W2mag,W3mag,W4mag,e_W3mag,e_W4mag,ex,var,qph'), ('II/335/galex_ais', 10, 'FUVmag,NUVmag,e_NUVmag'), ('II/297/irc', 10, 'S09,S18,e_S18'), ('II/125/main', 90, 'IRAS,Fnu_12,Fnu_25,Fnu_60,Fnu_100,q_Fnu_12,q_Fnu_25,q_Fnu_60,q_Fnu_100'), ('II/156A/main', 90, 'IRAS,Fnu_12,Fnu_25,Fnu_60,Fnu_100'), ('IX/68/erass1m', 30, '*'), ('J/A+A/588/A103/cat2rxs', 60, '*'), ('B/vsx/vsx', 10, 'Name,Type,max,min,Period'), ('V/164/dr5', 5, '*'), ('B/wds/wds', 20, '*')):
    try: t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': cat, '-c': f'{RA} {DE:+}', '-c.rs': rs, '-out': o, '-out.add': '_r'}, timeout=60).text; l = [x for x in t.split('\n') if x and x[0] != '#']; say('==', cat, '| '.join([l[0]] + l[3:7]) if len(l) > 3 else 'nothing')
    except Exception as e: say('==', cat, repr(e)[:80])
