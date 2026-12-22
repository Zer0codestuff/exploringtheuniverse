"""Published long events (item 3): theta_E and mass of every DR4 microlensing-table event with tE > 60 d (level 2) from the epoch astrometry, visit noise profiled, with and without a free offset blend.
long_events.py get   fetch missing epochs and G photometry (one connection)
long_events.py fit   -> data/lensing/long/fit.parquet (resumable): dL_n, dL_v = 2 ln likelihood ratio of theta_E (no blend, free offset blend), own whole-year null of the smaller one for events above 9
long_events.py rank  table of the heavy ones, with the 28 candidates of 2612.06217 marked"""
import os, sys, re, time, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
D = R + "/data/lensing/long"; os.makedirs(D, exist_ok=True); G = np.array([0., .1, .2, .3, .5, .8])
def table():
    V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet"); V["te"] = V.paczynski2_te.fillna(V.paczynski1_te); V["sn"] = V.paczynski3_einstein_radius / V.paczynski3_einstein_radius_error
    V["in28"] = V.source_id.isin(set(map(int, re.findall(r"\b\d{17,19}\b", open(R + "/data/papers/2612.06217.txt").read())))); return V[(V.te > 60) | V.in28].sort_values("sn", ascending=False)
def one(sid, null=True):
    import ownnull; a = ownnull.job((str(sid), 0)); r = {k: v for k, v in a.items() if k not in ("ev", "dt")}; r["source_id"] = sid; r["s"] = min(a["dL_n"], a["dL_v"]); r["own"] = np.nan
    if null and r["s"] > 9:
        o = [ownnull.job((str(sid), float(k))) for k in (-3, -2, -1, 1, 2, 3)]; o = [min(z["dL_n"], z["dL_v"]) for z in o if z]; r["own"] = max(o) if o else np.nan
    return r
if __name__ == "__main__":
    T = table(); ids = [int(i) for i in T.source_id]
    if sys.argv[1] == "get":
        import phot; from gdr4 import epochs
        print("missing photometry:", len(phot.fetch(ids, 1)), flush=True)
        for k in range(0, len(ids), 10):
            try: epochs.fetch(ids[k:k + 10], "EPOCH_ASTROMETRY", chunk=10)
            except Exception as e: print(k, repr(e)[:200], flush=True)
            if k % 100 == 0: print(time.strftime("%T"), k, "of", len(ids), flush=True)
    if sys.argv[1] == "fit":
        f = D + "/fit.parquet"; O = pd.read_parquet(f).to_dict("records") if os.path.exists(f) else []; done = {int(o["source_id"]) for o in O}; T0 = time.time(); from gdr4 import epochs
        for k, s in enumerate(ids):
            if s in done or not os.path.exists(f"{epochs.CACHE}/EPOCH_ASTROMETRY/{s}.parquet"): continue
            try: O.append(one(s))
            except Exception as e: print(s, repr(e)[:160], flush=True); continue
            if len(O) % 10 == 0: pd.DataFrame(O).to_parquet(f); print(time.strftime("%T"), len(O), f"{time.time()-T0:.0f} s", flush=True)
        pd.DataFrame(O).to_parquet(f)
    if sys.argv[1] == "rank":
        o = pd.read_parquet(D + "/fit.parquet").merge(T[["source_id", "paczynski0_g0", "te", "sn", "paczynski3_einstein_radius", "in28"]], on="source_id"); pd.set_option("display.width", 220); q = o[(o.s > 9)]; print(len(o), "fitted; s > 9:", len(q), "; s > 20:", (o.s > 20).sum(), "; s > 9 and 1.5 x own null:", (q.s > 1.5 * q.own.fillna(0)).sum())
        q = q[(q.s > 1.5 * q.own.fillna(0)) & (np.minimum(q.M_n, q.M_v) > 1)].sort_values("M_n"); print(q[["source_id", "paczynski0_g0", "te", "sn", "paczynski3_einstein_radius", "in28", "dL_n", "dL_v", "own", "th_n", "e_n", "M_n", "th_v", "e_v", "M_v"]].round(2).to_string())
