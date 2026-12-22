"""ASAS-SN Sky Patrol V3 light curves (public, anonymous limits: 500 requests a day, 30 a minute) of the event star and similar comparison stars."""
import sys; sys.path.insert(0, ".")
import os, time, requests, numpy as np
from gdr4 import tap
O = "data/lensing/asassn/v3"; os.makedirs(O, exist_ok=True); B = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"; TG = 6054502667204629760
g = tap.tap("SELECT source_id,ra,dec,phot_g_mean_mag AS gm,phot_bp_mean_mag-phot_rp_mean_mag AS col,phot_g_mean_flux_over_error AS fe,phot_g_n_obs AS nobs,ruwe FROM gaiadr4.gaia_source WHERE ra BETWEEN 183.8 AND 185.3 AND dec BETWEEN -62.73 AND -62.03 AND phot_g_mean_mag BETWEEN 14.5 AND 15.5")
g["rms"] = 1.0857 / g.fe * np.sqrt(g.nobs); t = g[g.source_id == TG].iloc[0]; g["sep"] = np.hypot((g.ra - t.ra) * np.cos(np.radians(62.378)), g.dec - t.dec) * 60
c = g[(g.sep < 20) & ((g.gm - t.gm).abs() < .3) & ((g.col - t.col).abs() < .35) & (g.rms < .012) & (g.ruwe < 1.3) & (g.source_id != TG)].sort_values("sep").head(70); print(len(c), "comparison stars, out to %.1f arcmin" % c.sep.max()); g[g.source_id.isin([TG, *c.source_id])].to_csv(O + "/stars.csv", index=False)
def get(u):
    for _ in range(5):
        r = None
        try: r = requests.get(u, timeout=60)
        except requests.RequestException: time.sleep(60); continue
        time.sleep(4)
        if r.status_code == 429: time.sleep(min(60, float(r.headers.get("Retry-After", 30)))); continue
        return r
for s in [TG, *c.source_id]:
    f = f"{O}/{s}.csv"
    if os.path.exists(f): continue
    r = get(f"{B}gaia/dr3/{s}"); m = r.json().get("matches", []) if r is not None and r.ok else []
    if not m: print(s, "no match"); continue
    r = get(f"{B}{m[0]['star_id']}/lc?format=csv")
    if r is not None and r.ok: open(f, "w").write(r.text)
    else: print(s, r is not None and r.status_code, r is not None and r.text[:120])
print("done", len(os.listdir(O)) - 1)
