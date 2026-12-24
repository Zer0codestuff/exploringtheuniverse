"""other surveys at the HEAVY hits that survive: X-rays, Swift, XMM-OM, u band, all GALEX visits"""
import sys, requests, json, numpy as np, pandas as pd
ids = [2919995917769953408, 1100973226624010240, 6391669140478986112, 4365445755120158208, 5750619883999186176, 4600723410759259264, 2682965155260322688, 1874366299690918656, 3722651565094601600, 1714727489195292032, 3847654354861919104, 1655320150095987968, 5088103345887995264, 668547707285277440, 1635907555050148992, 5136025521527939072]
S = pd.read_parquet('data/planets/uv/list.parquet').set_index('source_id')
def viz(cat, r, rs, y):
    ra = r.ra + (y - 2017.5) * np.nan_to_num(r.pmra) / 3.6e6 / np.cos(np.radians(r.dec)); de = r.dec + (y - 2017.5) * np.nan_to_num(r.pmdec) / 3.6e6
    try: t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': cat, '-c': f'{ra:.6f} {de:+.6f}', '-c.rs': rs, '-out.max': 5, '-out.add': '_r'}, timeout=60).text
    except Exception as e: return ['error ' + str(e)[:50]]
    l = [x for x in t.split('\n') if x and x[0] != '#']; return [dict(zip(l[0].split('\t'), [y.strip() for y in x.split('\t')])) for x in l[3:]] if len(l) > 3 else []
K = dict(eR=('J/A+A/682/A34/erass1-m', 15, 2020), RXS=('J/A+A/588/A103/cat2rxs', 40, 1990.5), XMM=('IX/69/xmm4d13s', 10, 2012), SW=('II/339/uvotssc1', 4, 2010), OM=('II/378/xmmom6s', 4, 2010), SM=('II/379/smssdr4', 3, 2018), SD=('V/154/sdss16', 3, 2008))
keep = ('_r', 'ML1', 'Flux1', 'CRate', 'Ct', 'Flux8', 'UVW2-AB', 'UVM2-AB', 'UVW1-AB', 'U-AB', 'UVW2mAB', 'UVM2mAB', 'UVW1mAB', 'umag', 'gmag', 'upsf', 'vpsf', 'gpsf', 'e_umag', 'uPSF', 'vPSF', 'gPSF', 'rPSF', 'e_uPSF', 'LikeT', 'expML', 'MLrate')
for i in ids:
    r = S.loc[i]; print('\n##', i, 'm2 %.2f G %.2f c %.2f d %.0f pc' % (r.m2, r.phot_g_mean_mag, r.phot_bp_mean_mag - r.phot_rp_mean_mag, 1000 / r.parallax), flush=True)
    for k, a in K.items():
        for x in viz(a[0], r, a[1], a[2])[:3]: print('  ', k, x if isinstance(x, str) else ({q: x[q] for q in x if q in keep} if any(q in x for q in keep[1:]) else dict(list(x.items())[:14])), flush=True)
