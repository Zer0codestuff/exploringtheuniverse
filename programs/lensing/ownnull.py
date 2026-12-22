"""Own null of the 28 candidates of 2612.06217: Gaia (and public OGLE) light curve shifted by whole years against the unshifted astrometry. -> data/lensing/ownnull28.parquet"""
import sys, os, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; G = np.array([0., .1, .2, .3, .5, .8])
def job(a):
    import mlsv
    ev, dt = a; A, S = mlsv.args(ev); t0 = S[0][0]
    if dt and not -2.9 < t0 + dt < 2.5: return None
    v, ph, og, ra, de = A; A = (v, (ph[0] + dt, ph[1], ph[2]), (og[0] + dt, *og[1:]) if len(og[0]) else og, ra, de); S = [[s[0] + dt, *s[1:]] for s in S]; m = mlsv.masks(A, S); r = dict(ev=ev, dt=dt)
    for n, mode in (("n", 1.), ("v", 0.)): a_, b_ = mlsv.prof(A, S, mode, 1, G, m), mlsv.prof(A, S, mode, 0, G, m); r.update({"dL_" + n: b_[0] - a_[0], "th_" + n: a_[2]["thE"], "e_" + n: a_[2]["ethE"], "M_" + n: a_[2]["thE"] / 8.144 / a_[2]["piE"]})
    return r
if __name__ == "__main__":
    E = open(R + "/data/lensing/prio.txt").read().split()[:28] + ["GD1382.18.3097"]
    with mp.get_context("spawn").Pool(4) as p: d = pd.DataFrame([z for z in p.imap_unordered(job, [(e, float(k)) for e in E for k in range(-5, 6)]) if z])
    d["s"] = np.where((d.th_v < 20) & (d.th_n < 20), np.minimum(d.dL_n, d.dL_v), 0); d.to_parquet(R + "/data/lensing/ownnull28.parquet"); r = d[d["dt"] == 0].set_index("ev"); o = d[d["dt"] != 0].groupby("ev").agg(nmax=("s", "max"), nmax_none=("dL_n", "max"), k=("s", "size")); r = r.join(o); r["ratio"] = r.s / r.nmax.clip(1); print(r.sort_values("s", ascending=False)["s dL_n dL_v th_n e_n M_n th_v e_v M_v nmax nmax_none k ratio".split()].round(2).to_string())
