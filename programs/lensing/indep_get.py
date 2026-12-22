"""Public ground-based light curves for the new events and matched comparison stars: ASAS-SN Sky Patrol V3 (anonymous limits) and ZTF through SNAD. -> data/lensing/indep/<event>/{asn,ztf}_<source>.*"""
import sys, os, time, json, requests; sys.path.insert(0, ".")
import numpy as np
from gdr4 import tap
EV = {4048964900863796992: 6, 5913863963069914368: 25, 1784457073519965824: 40, 1995583578305878528: 40, 2934883545734923392: 40}; B = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"; Z = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
def get(u, pause, **k):
    for _ in range(5):
        try: r = requests.get(u, timeout=90, **k)
        except requests.RequestException: time.sleep(45); continue
        time.sleep(pause)
        if r.status_code == 429: time.sleep(min(90, float(r.headers.get("Retry-After", 30)))); continue
        return r
def query(q):
    for _ in range(20):
        try: return tap.tap(q)
        except Exception: time.sleep(60)
for s, n in EV.items():
    o = f"data/lensing/indep/{s}"; os.makedirs(o, exist_ok=True); t = query(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,bp_rp AS col FROM gaiadr4.gaia_source WHERE source_id={s}").iloc[0]
    g = query(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,bp_rp AS col,phot_g_mean_flux_over_error AS fe,phot_g_n_obs AS nobs,ruwe,DISTANCE(POINT({t.ra},{t.dec}),POINT(ra,dec)) AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({t.ra},{t.dec},0.5)) AND phot_g_mean_mag BETWEEN {t.gm - .5} AND {t.gm + .5} AND bp_rp BETWEEN {t.col - .5} AND {t.col + .5}")
    g["rms"] = 1.0857 / g.fe * np.sqrt(g.nobs); c = g[(g.rms < .012) & (g.ruwe < 1.3) & (g.source_id != s)].sort_values("sep").head(n); g[g.source_id.isin([s, *c.source_id])].to_csv(o + "/stars.csv", index=False); print(s, len(c), "comparison stars to %.2f deg" % c.sep.max(), flush=True)
    for q in g[g.source_id.isin([s, *c.source_id])].sort_values("sep").itertuples():
        f = f"{o}/asn_{q.source_id}.csv"
        if not os.path.exists(f):
            r = get(f"{B}gaia/dr3/{q.source_id}", 4); m = r.json().get("matches", []) if r is not None and r.ok else []
            if m:
                r = get(f"{B}{m[0]['star_id']}/lc?format=csv", 4)
                if r is not None and r.ok: open(f, "w").write(r.text)
        f = f"{o}/ztf_{q.source_id}.json"
        if t.dec > -30 and not os.path.exists(f):
            r = get(Z, 2, params=dict(ra=q.ra, dec=q.dec, radius_arcsec=1.5))
            if r is not None and r.ok: open(f, "w").write(r.text)
    print(s, len(os.listdir(o)) - 1, "files", time.strftime("%H:%M"), flush=True)
