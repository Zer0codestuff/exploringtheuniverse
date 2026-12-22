"""Third pass of the 100 pc census: joint fits (velocities + Hipparcos) for the stars of vol_all.parquet above A = argv[1] not yet in census2. Output vol/census3.parquet"""
import sys, glob, os, io, requests, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, joint_run as JR, mlr
from concurrent.futures import ProcessPoolExecutor
HF = "data/dynamics/vol/hip.parquet"


def viz(cat, cols, extra):
    t = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": cat, "-out": cols, "-out.max": 200000, **extra}, timeout=300).text; L = [l for l in t.split("\n") if l and l[0] != "#"]; d = pd.DataFrame([l.split("\t") for l in L[3:]], columns=L[0].split("\t")); return d.apply(lambda c: pd.to_numeric(c.str.strip(), errors="coerce"))


def hiptab():
    if not os.path.exists(HF):
        a = viz("J/ApJS/254/42", "HIP Gaia pmRAhip pmDEhip e_pmRAhip e_pmDEhip", {"plx": ">8"}).astype({"HIP": "int64"}); g = viz("I/311/hip2", "HIP RArad DErad e_RArad e_DErad", {}); d = a.merge(g, on="HIP"); d.to_parquet(HF); print("HIP table", len(d), flush=True)
    return pd.read_parquet(HF).drop_duplicates("Gaia").set_index("Gaia")


def hipobs(sid, h):
    if sid not in h.index: return J.NOH
    r = h.loc[sid]; z = pd.read_parquet(f"{J.C.RAW}/{sid}.parquet", columns=["ra0", "dec0"]).iloc[0]; T = -26.25; k = np.pi / 180
    return np.array([[0, T, 0, (r.RArad - z.ra0) * np.cos(z.dec0 * k) * 3.6e6, np.hypot(r.e_RArad, .7)], [0, T, 1, (r.DErad - z.dec0) * 3.6e6, np.hypot(r.e_DErad, .7)], [1, T, 0, r.pmRAhip, 1.2 * r.e_pmRAhip], [1, T, 1, r.pmDEhip, 1.2 * r.e_pmDEhip]])


def go(a):
    sid, plx, M1, rv, h = a
    try:
        o, H = J.fit(sid, plx, M1, rv, ns=1200); o["hip"] = 0
        if len(h):
            i = np.argsort(H[:, 0]); X = H[i[np.linspace(0, len(i) - 1, 7).astype(int)], :12]; o2, H2 = J.fit(sid, plx, M1, rv, ns=1500, H_=h, extra=X); o2["hip"] = 1; o2["lnL_nohip"] = o["lnL"]; o2["P_nohip"] = o["P"]; o = o2
        o["M1"] = M1; return o
    except Exception as e: return dict(source_id=sid, err=repr(e)[:90])


if __name__ == "__main__":
    q = pd.read_parquet("data/dynamics/bhw/vol_all.parquet"); q = q[(q.Amin > float(sys.argv[1])) & (q.jit < .5) & (q.red < 2) & (q.e < .94) & (q.n >= 40) & ~q.source_id.isin(pd.read_parquet("data/dynamics/vol/census2.parquet").source_id)]; h = hiptab(); ids = q.source_id.astype("int64").tolist()
    f = "data/dynamics/vol/rv3.parquet"; rv = JR.rvs(ids, f, 2); g = {k: d for k, d in rv.groupby("source_id")}; e = np.empty(0); print(len(ids), "stars", sum(d.radial_velocity.notna().any() for d in g.values()), "with velocities", flush=True)
    Z = [(int(r.source_id), r.plxo, float(mlr.mass(np.clip(r.G + 5 * np.log10(r.plxo / 100), 1, 16))), J.rvget(g[r.source_id]) if r.source_id in g else (e, e, e), hipobs(int(r.source_id), h)) for r in q.itertuples()]
    with ProcessPoolExecutor(int(sys.argv[2])) as ex: r = pd.DataFrame(list(ex.map(go, Z)))
    r = r.merge(pd.read_parquet("data/dynamics/nssbulk/NssMasses.parquet", columns=["source_id", "m1", "m2"]).drop_duplicates("source_id").rename(columns=dict(m1="dm1", m2="dm2")), on="source_id", how="left").merge(q[["source_id", "G", "jit"]], on="source_id"); r.to_parquet("data/dynamics/vol/census3.parquet")
    print(r.sort_values("m2d_lo", ascending=False)[["source_id", "G", "plx", "M1", "n", "nrv", "hip", "lnL", "lnL_nohip", "P_lo", "P", "P_hi", "e", "f_lo", "f", "f_hi", "rvj", "A", "m2d_lo", "m2d", "m2", "dm2"]].round(2).head(60).to_string())
