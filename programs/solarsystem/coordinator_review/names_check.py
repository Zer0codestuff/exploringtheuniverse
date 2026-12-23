"""Coordinator check: ask JPL Horizons, with own code, where the named and the claimed asteroid were for random rows."""
import re, time, urllib.parse, urllib.request
import numpy as np, pandas as pd
from astropy.time import Time
ONLY_NUMBERED = False
t = pd.read_csv('nodes/gaia-dr4-wrong-asteroid-names/wrong_names.csv'); t = t[t.kind == 'asteroid'].sample(12, random_state=77); t = t[t.right_body.str.startswith('(')] if ONLY_NUMBERED else t
def place(name, jd):
    q = dict(format='text', COMMAND=f"'{name};'" if name.isdigit() else f"'DES={name};'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'OBSERVER'", CENTER="'500@-139479'", TLIST=f"'{jd:.8f}'", TIME_TYPE="'UT'", QUANTITIES="'1,9'", ANG_FORMAT="'DEG'", EXTRA_PREC="'YES'", CSV_FORMAT="'YES'")
    s = urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?' + urllib.parse.urlencode(q), timeout=60).read().decode(); time.sleep(1)
    m = re.search(r'\$\$SOE\n(.*?)\n\$\$EOE', s, re.S)
    if not m: return np.nan, np.nan, np.nan
    v = [x.strip() for x in m[1].split(',')]; return float(v[3]), float(v[4]), float(v[5]) if v[5] not in ('n.a.', '') else np.nan
for r in t.itertuples():
    jd = Time(r.jd_tcb, format='jd', scale='tcb').utc.jd; o = []
    for n in (r.right_body, r.name_in_dr4):
        a, d, V = place(re.sub(r'^\((\d+)\).*', r'\1', str(n)), jd); o += [np.hypot((a - r.ra) * np.cos(np.radians(r.dec)), d - r.dec) * 3600, V]
    print(f'{r.name_in_dr4:12s} -> {str(r.right_body):22s} claimed {o[0]:8.3f} arcsec V {o[1]:5.1f} | named {o[2]:10.1f} arcsec V {o[3]:5.1f} | table {r.place_right} {r.place_named}')
