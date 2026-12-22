"""Companion-aware flyby census: flyby.run on every credible encounter. census_run.py fetch | run. Output data/dynamics/census_fly.parquet"""
import sys, os, time, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), "."]
import cdnraw as C; from gdr4 import epochs as E
e = pd.read_parquet("data/dynamics/enc_mc.parquet"); r = pd.read_parquet("data/dynamics/census_preal.parquet"); d = e.merge(r, on="source_id", how="left"); d = d[((d.p1 > .02) | (d.d50 < 3)) & (d.preal > .1)].sort_values("d50"); O = "data/dynamics/census_fly.parquet"; print(len(d), "stars", (d.phot_g_mean_mag < 16).sum(), "bright")
def load(s): return C.load(s) if os.path.exists(f"{C.RAW}/{s}.parquet") else E.load(s)
if sys.argv[1] == "fetch":
    C.fetch(d.source_id[d.phot_g_mean_mag < 16.05].tolist(), 3); m = [int(x) for x in d.source_id if not os.path.exists(f"{C.RAW}/{x}.parquet")]; print(len(m), "through DataLink"); E.fetch(m)
if sys.argv[1] == "run":
    os.environ["NUMBA_NUM_THREADS"] = "4"; import flyby as F; R = []; t0 = time.time()
    for k, s in enumerate(d.itertuples()):
        try: o = F.run(int(s.source_id), s.ra, s.dec, s.phot_g_mean_mag, -np.nan_to_num(s.tentative_parallax_bias, nan=-.03), s.radial_velocity, max(s.rv_err, .3), n=1_000_000, load=load, nout=4000, verbose=False)
        except Exception as x: R.append(dict(source_id=s.source_id, err=repr(x)[:80])); continue
        fb = .45; w = fb * o["bf"] / (fb * o["bf"] + 1 - fb); g = np.random.default_rng(k); z = g.random(4000) < w; dd = np.where(z, o["d"], o["ds"]); q = np.percentile(dd, [5, 50, 95]); R.append(dict(source_id=s.source_id, G=s.phot_g_mean_mag, preal=s.preal, rv=s.radial_velocity, d_cat=s.d50, t=s.t50, n=o["n"], jit=o["jit"], acc=o["acc_sig"], mass=o["mass"], ds=o["d_single"][1], ds05=o["d_single"][0], ds95=o["d_single"][2], bf=o["bf"], neff=o["neff"], w=w, dc=o["d_comp"][1], dc05=o["d_comp"][0], dc95=o["d_comp"][2], d05=q[0], d50=q[1], d95=q[2], **{f"p{int(c*100):03d}": (dd < c).mean() for c in (.1, .25, .5, 1., 2.)}))
        if k % 50 == 49: pd.DataFrame(R).to_parquet(O); print(k + 1, "%.0fs" % (time.time() - t0), flush=True)
    pd.DataFrame(R).to_parquet(O); print("done", len(R), "%.0fs" % (time.time() - t0))
