"""Injection and recovery: dark companion orbits added to the real transits of random cluster stars, same scan and vet code.
inject.py lists out n nproc seed M2"""
import sys, glob, time, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, bhscan as B, vet as V, nbmask as N
from concurrent.futures import ProcessPoolExecutor
def orbit(t, th, D, M1, M2, P, e, ph, ci, om, Om):
    a = (M2 / (M1 + M2) ** (2 / 3)) * P ** (2 / 3) / D
    A = a * (np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci); Bq = a * (np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci)
    Fq = a * (-np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci); G = a * (-np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci)
    E = np.array([F.ecc_E(2 * np.pi * (u / P - ph), e) for u in t]); X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    return np.cos(th) * (A * X + Fq * Y) + np.sin(th) * (Bq * X + G * Y)
def job(a):
    s, D, g, seed, M2, cl = a; r = np.random.default_rng(seed); g = g.copy()
    P = np.exp(r.uniform(np.log(20 / 365.25), np.log(100))); e = min(np.sqrt(r.uniform()), .95) if P > .1 else r.uniform(0, .5); ph, ci, om, Om = r.uniform(), r.uniform(-1, 1), r.uniform(0, 2 * np.pi), r.uniform(0, 2 * np.pi)
    o = dict(source_id=s, D=D, M2=M2, iP=P, ie=e, ici=ci, iA=M2 / (.8 + M2) ** (2 / 3))
    try:
        g["w"] = g.w + orbit(g.t.values, g.th.values, D, .8, M2, P, e, ph, ci, om, Om); z = B.star(*B.prep(g), D); o.update({k: z.get(k) for k in ("S", "SK", "S7", "sc", "n", "nk", "P", "acc")})
        if z["S"] > 30 or z["S7"] > 25: o.update({"v_" + k: v for k, v in V.vet(g, D, z["P"]).items()})
        # third stage, same as revet.py: only for orbits that pass the frozen rule
        if o.get("v_S_h23", 0) > 50 and o["v_s2"] < 1.6 and o.get("v_Amin9", 0) > 1:
            h = N.hit(N.neigh(cl, s), g.th.values); q = g[~h]; o["nmask"] = h.sum()
            if (~q.bl).sum() >= 15: o.update({"m_" + k: v for k, v in V.vet(q, D, 1.0).items()})
    except Exception as x: o["err"] = str(x)[:80]
    return o
if __name__ == "__main__":
    G, out, n, npr, seed, M2 = sys.argv[1].split(","), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]); r = np.random.default_rng(seed); t0 = time.time()
    st = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); fs = [f for x in G for f in glob.glob(f"data/clusters/ep/{x}/*.parquet")]; J = []
    for f in r.permutation(fs):
        e = pd.read_parquet(f); e = e[e.source_id.isin(st.index[st.mem])]; ids = e.source_id.unique()
        for s in r.choice(ids, min(len(ids), 12), replace=False):
            q = e[e.source_id == s]
            if (~q.bl).sum() >= 20: J.append((s, st.D[s], q, int(r.integers(1 << 40)), M2, st.cluster[s]))
        if len(J) >= n: break
    with ProcessPoolExecutor(npr) as ex: d = pd.DataFrame(ex.map(job, J[:n], chunksize=4))
    d.to_parquet(out); print(len(d), f"{time.time()-t0:.0f}s", flush=True)
