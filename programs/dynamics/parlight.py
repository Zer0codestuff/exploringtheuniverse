"""Goal G: photometry for the light test of the parents: every orbit around a host whose companion would weigh more than 0.40 Msun if dark, and 14,000 quiet hosts -> data/dynamics/par/{cand,quiet}_light.parquet"""
import sys, os, time; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; import wise; from gdr4 import tap; from scipy.optimize import brentq
D = "data/dynamics/par/"; m_ = pd.read_csv("nodes/light-test-dark-companions-dr4/lib/mass.csv"); mass = lambda MG: np.exp(np.interp(MG, m_.M_G.values, np.log(m_.mass.values)))
def m2dark(A, M1): x = np.geomspace(.01, 30, 3000); return np.array([np.interp(a, x / (x + m)**(2 / 3), x) for a, m in zip(A, M1)])
def tapr(q):
    for k in range(8):
        try: return tap.tap(q)
        except Exception as e: err = repr(e)[-150:]; time.sleep(10 * (k + 1))
    print("lost", err, flush=True)
def phot(d, tag):
    o = D + "lp/"; os.makedirs(o, exist_ok=True); d = d.sort_values("source_id").reset_index(drop=True); C = 800
    def one(i):
        f = o + f"{tag}{i:03d}.parquet"
        if os.path.exists(f): return
        q = d.iloc[i * C:(i + 1) * C]; s = ",".join(map(str, q.source_id)); g = tapr(f"select source_id, b, phot_g_mean_mag as g_, phot_bp_mean_mag, phot_rp_mean_mag, ipd_frac_multi_peak from gaiadr4.gaia_source where source_id in ({s})"); a = tapr(f"select source_id, mh_gspphot, azero_gspphot, logg_gspphot, teff_gspphot from gaiadr4.ap_xp where source_id in ({s})"); p = tapr(f"select source_id, pmra, pmdec from gaiadr4.all_source_astrometry where source_id in ({s})")
        q = q.drop(columns=["pmra", "pmdec"]).merge(p, on="source_id", how="left").merge(g, on="source_id", how="left").merge(a, on="source_id", how="left"); q = q.merge(wise.both(q), on="source_id", how="left"); q.to_parquet(f); print(tag, i, len(q), q.k_m.notna().sum(), q.w1mpro.notna().sum(), flush=True)
    with ThreadPoolExecutor(3) as x: list(x.map(one, range(int(np.ceil(len(d) / C)))))
    r = pd.concat([pd.read_parquet(o + f) for f in sorted(os.listdir(o)) if f.startswith(tag)]); r["phot_g_mean_mag"] = r.phot_g_mean_mag.fillna(r.g_); r.to_parquet(D + tag + "_light.parquet"); print("DONE", tag, len(r), r.k_m.notna().sum(), r.w1mpro.notna().sum(), r.mh_gspphot.notna().sum(), flush=True)
if __name__ == "__main__":
    q = pd.read_parquet(D + "orb5.parquet"); q = q[q.MG.between(3.2, 6.3) & q.Py.between(.05, 9)]; q["M1"] = mass(q.MG.values); q["m2"] = m2dark(q.A.values, q.M1.values); q = q[(q.m2 > .40) & (q.m2 < 5)]; print("candidates", len(q), flush=True)
    h = pd.read_parquet(D + "hosts.parquet"); h["MG"] = h.phot_g_mean_mag + 5 * np.log10(h.parallax) - 10; al = set(pd.read_parquet(D + "orb5.parquet", columns=["source_id"]).source_id); h = h[h.MG.between(3.0, 6.5) & h.ruwe.between(.7, 1.1) & ~h.source_id.isin(al)]; h = h.sample(min(10000, len(h)), random_state=8); phot(q, "cand"); phot(h, "quiet")
