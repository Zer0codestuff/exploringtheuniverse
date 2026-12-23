"""Quiet single field stars with GSP-Phot parameters and 2MASS + AllWISE photometry: zero point of the light test. 400 random pixels of 0.84 square degrees -> data/dynamics/light/quiet.parquet"""
import sys, time, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; sys.path[:0] = ["programs/dynamics", "."]; from gdr4 import tap; import ids, wise
g = np.random.default_rng(12); px = np.sort(g.choice(12 * 4**6, 400, replace=False)); S = 2**35 * 4**6
def one(p):
    for t in range(6):
        try: return tap.tap(f"select g.source_id, g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp, g.ruwe, g.ipd_frac_multi_peak, g.parallax, g.parallax_error, g.pmra, g.pmdec, a.mh_gspphot, a.azero_gspphot, a.ag_gspphot, a.ebpminrp_gspphot, a.teff_gspphot, a.logg_gspphot from gaiadr4.gaia_source as g join gaiadr4.ap_xp as a on g.source_id=a.source_id where g.source_id between {p * S} and {p * S + S - 1} and g.phot_g_mean_mag < 17.8 and g.parallax > 0.5 and g.parallax_over_error > 25 and g.ruwe < 1.1 and g.ipd_frac_multi_peak < 2", "light")
        except Exception as e: err = str(e)[-120:]; time.sleep(8)
    print("lost", p, err, flush=True)
if __name__ == "__main__":
    with ThreadPoolExecutor(3) as x: r = [z for z in x.map(one, px.tolist()) if z is not None and len(z)]
    d = pd.concat(r); d["mg0"] = d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10 - d.ag_gspphot.clip(0); d = d[d.mg0.between(2.5, 12.5) & (d.logg_gspphot > 3.8)]; print(len(r), "pixels", len(d), "stars", flush=True)
    w = np.where(d.phot_g_mean_mag < 15.5, 1., .35); d = d[g.random(len(d)) < w * min(1, 90000 / w.sum())]; print("kept", len(d), flush=True); ids.chk(d); d.to_parquet("data/dynamics/light/quiet0.parquet"); d = d.merge(wise.both(d), on="source_id", how="left"); d.to_parquet("data/dynamics/light/quiet.parquet"); print(d.k_m.notna().sum(), d.w1mpro.notna().sum())
