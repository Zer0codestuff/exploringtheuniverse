"""Third stage, applied identically to data, sign-flip null and injections (cuts added AFTER seeing the first candidates, see LOG).
For stars that pass the frozen rule: drop transits with a neighbour in the window (nbmask), repeat the vet, and require
S_h23 > 50, s2 < 1.6, Amin9 > 1, no 1-yr alias, best A < 6, multi-peak < 10 percent, harmonic amplitude not above 0.2 (missing passes), n >= 40,
and no radial velocity more than 100 km/s from the cluster (a 30 Msun companion at P = 1 yr moves the star by at most 91 km/s if circular).
revet.py vet.parquet out nproc [FLIP env]   (injection files are recognised by the column iP)"""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import bhscan as B, vet as V, nbmask as N, inject as I
from concurrent.futures import ProcessPoolExecutor
def alias(d, p=""):
    al = np.zeros(len(d), bool)
    for n in range(1, 7): al |= (abs(d[p + "P"] * n - 1) < .03) | (abs(d[p + "P_h23"] * n - 1) < .03)
    return al
def frozen(d, p=""): return ((d[p + "S_h23"] > 50) & (d[p + "s2"] < 1.6) & (d[p + "Amin9"] > 1) & ~alias(d, p)).fillna(False).values
def final(d): return (frozen(d, "m_") & (d.m_A < 6) & (d.m_n >= 40) & (d.ipd_frac_multi_peak < 10) & ~(d.ipd_gof_harmonic_amplitude > .2) & ~(d.drv.abs() > 100)).values
def job(a):
    s, D, cl, g = a
    if B.FLIP: g = B.flip(g, D, (int(s) + B.FLIP) % (1 << 60))
    nb = N.neigh(cl, s); h = N.hit(nb, g.th.values); g = g[~h]; o = dict(source_id=s, nmask=h.sum(), nnb=-1 if nb is None else len(nb[0]))
    if (~g.bl).sum() < 15: return o
    try: o.update({"m_" + k: v for k, v in V.vet(g, D, 1.0).items()})
    except Exception as e: o["m_err"] = str(e)[:80]
    return o
def epochs(ids, grp):
    ids = set(ids); O = []
    for x in grp:
        for f in glob.glob(f"data/clusters/ep/{x}/*.parquet"):
            e = pd.read_parquet(f); e = e[e.source_id.isin(ids)]
            if len(e): O.append(e)
    return pd.concat(O).drop_duplicates(["source_id", "tid"])
if __name__ == "__main__":
    v = pd.read_parquet(sys.argv[1]).drop_duplicates("source_id"); st = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); v = v[v.source_id.isin(st.index[st.mem])]
    v = v.drop(columns="D").merge(st[["D", "cluster", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "phot_g_mean_mag", "rrh", "drv", "ruwe"]], left_on="source_id", right_index=True)
    c = v[frozen(v)]; print("members", len(v), "frozen rule", len(c), flush=True); e = epochs(c.source_id, ("g1", "g2"))
    with ProcessPoolExecutor(int(sys.argv[3])) as ex: r = pd.DataFrame(ex.map(job, [(s, st.D[s], st.cluster[s], g) for s, g in e.groupby("source_id")]))
    c = c.merge(r, on="source_id", how="left"); c["final"] = final(c); c.to_parquet(sys.argv[2]); pd.set_option("display.width", 250)
    print("final", c.final.sum()); print(c.sort_values("m_S_h23", ascending=False)[["source_id", "cluster", "phot_g_mean_mag", "rrh", "P", "A", "S_h23", "nmask", "m_n", "m_P", "m_e", "m_A", "m_Amin9", "m_S_h23", "m_S_h123", "m_s2", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "drv", "final"]].round(2).to_string())
