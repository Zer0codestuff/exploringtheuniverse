"""Independent check: do survey positions of asteroids lack the proper motions of the reference stars?

Shares nothing with the main analysis: observations straight from the Minor Planet Center, positions of the asteroids
from JPL Horizons (JPL's own orbits), mean star motions from Gaia DR3. Observed minus computed positions are compared
with (mean proper motion of the field stars) x (time since the catalogue epoch 2015.5).
If the stars are kept at their catalogue places, an asteroid is reported at (true place) - (star motion) x (elapsed time).
Factor 1: proper motions missing. Factor 0: applied. JPL fits its orbits partly to the same data, which can only pull the factor down.
"""
import io, sys, time, pathlib
import numpy as np, pandas as pd, requests
sys.path.insert(0, '.')
from gdr4 import tap

OUT = pathlib.Path('data/solarsystem/coord_atlas'); OUT.mkdir(parents=True, exist_ok=True)
STN = {'T05': 'ATLAS', 'T08': 'ATLAS', 'M22': 'ATLAS', 'W68': 'ATLAS', 'F51': 'Pan-STARRS', 'F52': 'Pan-STARRS', 'G96': 'Catalina', '703': 'Catalina', 'I41': 'ZTF'}
rng = np.random.default_rng(20261223)
nums = np.sort(rng.choice(np.arange(1500, 15000), int(sys.argv[1]) if len(sys.argv) > 1 else 40, replace=False))


def mpc(n):
    f = OUT / f'mpc_{n}.parquet'
    if f.exists(): return pd.read_parquet(f)
    r = requests.get('https://data.minorplanetcenter.net/api/get-obs', json=dict(desigs=[str(n)], output_format=['ADES_DF']), timeout=120)
    d = pd.DataFrame(r.json()[0]['ADES_DF'])[['obstime', 'stn', 'ra', 'dec', 'astcat', 'mag']]
    d = d[d.stn.isin(STN)].copy(); d['ra'] = d.ra.astype(float); d['dec'] = d.dec.astype(float)
    d['jd'] = pd.to_datetime(d.obstime, utc=True, format='ISO8601').dt.tz_localize(None).astype('datetime64[ns]').astype('int64') / 86400e9 + 2440587.5
    d = d.sort_values('jd').reset_index(drop=True); d.to_parquet(f); time.sleep(.5)
    return d


def horizons(n, stn, jd):
    out = []
    for i in range(0, len(jd), 400):
        t = '\n'.join(f"'{x:.8f}'" for x in jd[i:i + 400])
        inp = (f"!$$SOF\nCOMMAND='{n};'\nMAKE_EPHEM='YES'\nEPHEM_TYPE='OBSERVER'\nCENTER='{stn}@399'\nTLIST=\n{t}\nQUANTITIES='1'\n"
               "ANG_FORMAT='DEG'\nEXTRA_PREC='YES'\nCSV_FORMAT='YES'\nOBJ_DATA='NO'\n!$$EOF\n")
        for k in range(4):
            r = requests.post('https://ssd.jpl.nasa.gov/api/horizons_file.api', data={'format': 'text'}, files={'input': ('i.txt', inp)}, timeout=180)
            if '$$SOE' in r.text: break
            time.sleep(5 * (k + 1))
        rows = [x.split(',') for x in r.text.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]
        out += [(float(x[3]), float(x[4])) for x in rows]; time.sleep(.3)
    return np.array(out)


def table():
    T = []
    for n in nums:
        f = OUT / f'oc_{n}.parquet'
        if not f.exists():
            try:
                d = mpc(n); P = []
                for s, g in d.groupby('stn'):
                    g = g.copy(); e = horizons(n, s, g.jd.values); assert len(e) == len(g)
                    g['dra'] = ((g.ra - e[:, 0] + 180) % 360 - 180) * np.cos(np.radians(g.dec)) * 3.6e6; g['ddec'] = (g.dec - e[:, 1]) * 3.6e6; P.append(g)
                pd.concat(P).assign(num=n).to_parquet(f); print(n, len(d), flush=True)
            except Exception as ex: print(n, 'ERR', repr(ex)[:150], flush=True); continue
        T.append(pd.read_parquet(f))
    return pd.concat(T, ignore_index=True)


def starmap():
    f = OUT / 'pmmap.parquet'
    if not f.exists():
        L = []
        for i in range(12):  # random_index gives a random sample of the whole sky
            L.append(tap.tap_async(f"SELECT source_id, pmra, pmdec FROM gaiadr3.gaia_source WHERE random_index BETWEEN {i * 1000000} AND {(i + 1) * 1000000 - 1} AND phot_g_mean_mag BETWEEN 13 AND 17"))
        g = pd.concat(L).dropna(); g = g[(g.pmra.abs() < 50) & (g.pmdec.abs() < 50)]; g['hp'] = g.source_id.astype('int64') // 9007199254740992
        g.groupby('hp').agg(pmra=('pmra', 'mean'), pmdec=('pmdec', 'mean'), n=('pmra', 'size')).reset_index().to_parquet(f)
    return pd.read_parquet(f).set_index('hp')


if __name__ == '__main__':
    import healpy as hp
    d = table(); m = starmap()
    d['hp'] = hp.ang2pix(8, d.ra.values, d.dec.values, nest=True, lonlat=True)
    d['yr'] = 2000 + (d.jd - 2451545) / 365.25; d['sv'] = d.stn.map(STN)
    d['pa'] = m.pmra.reindex(d.hp).values; d['pd'] = m.pmdec.reindex(d.hp).values
    d = d[(d.dra.abs() < 1000) & (d.ddec.abs() < 1000)]
    print(len(d), 'positions,', d.num.nunique(), 'asteroids'); print(d.groupby(['sv', 'astcat']).size().to_string())
    # nightly means per asteroid and station, so that one bad night counts once
    d['night'] = np.floor(d.jd - .1); n = d.groupby(['sv', 'stn', 'astcat', 'num', 'night'])[['dra', 'ddec', 'yr', 'pa', 'pd', 'ra']].mean().reset_index()

    def fit(q, ep=2015.5):
        x = -np.r_[q.pa * (q.yr - ep), q['pd'] * (q.yr - ep)]; y = np.r_[q.dra, q.ddec]; c = np.r_[np.zeros(len(q)), np.ones(len(q))]
        A = np.c_[x, 1 - c, c]; w = np.ones(len(y))
        for _ in range(8):
            b = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]; r = y - A @ b; s = 1.4826 * np.median(np.abs(r)); w = np.sqrt(1 / np.maximum(1, np.abs(r) / (2 * s)))
        return b[0]
    for k, q in n[n.yr > 2017].groupby(['sv', 'astcat']):
        if len(q) < 300: continue
        u = q.num.unique(); B = [fit(pd.concat([q[q.num == a] for a in rng.choice(u, len(u))])) for _ in range(60)]
        print(f'{k[0]:11s} {str(k[1]):10s} nights {len(q):6d}  factor {fit(q):6.2f} +- {np.std(B):.2f}   (epoch 2016.0: {fit(q, 2016.):.2f})')
    a = n[n.sv == 'ATLAS']
    print('ATLAS, amplitude of the cos(RA) term in RA [mas] by year')
    for y, q in a.groupby(np.floor(a.yr)):
        if len(q) < 150: continue
        A = np.c_[np.cos(np.radians(q.ra)), np.sin(np.radians(q.ra)), np.ones(len(q))]; b, C = np.linalg.lstsq(A, q.dra.clip(-400, 400), rcond=None)[0], np.linalg.inv(A.T @ A)
        print(f'  {y:.0f}  {len(q):5d} nights  {b[0]:6.1f} +- {np.sqrt(C[0, 0]) * np.std(q.dra.clip(-400, 400) - A @ b):.1f}')
