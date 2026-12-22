"""Kill test A4: blind check of the efficiency. The injected orbits are the official DR4 orbits (NssTwoBodyOrbit, Orbital and AstroSpectroSB1, giants of the parent list), moved to the distance of the target star.
Geometry written independently of inject.py: 3-D rotation matrices and a bisection-safe Newton Kepler solver, no Thiele-Innes constants. Second, independent detector: growth of the plain 5-parameter unit-weight error.
a4inj.py nproc ninj -> data/clusters/a4inj.parquet"""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import bhscan as B, wide as WD, nbmask as N, compare as C
from concurrent.futures import ProcessPoolExecutor
def kepler(M, e):
    M = np.mod(M, 2 * np.pi); lo, hi = np.zeros_like(M), np.full_like(M, 2 * np.pi); E = M.copy()
    for _ in range(60):
        f = E - e * np.sin(E) - M; hi = np.where(f > 0, E, hi); lo = np.where(f <= 0, E, lo); n = E - f / (1 - e * np.cos(E)); E = np.where((n > lo) & (n < hi), n, (lo + hi) / 2)
    return E
def Rz(a): c, s = np.cos(a), np.sin(a); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
def Rx(a): c, s = np.cos(a), np.sin(a); return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
def sky(t, a, P, e, tp, i, w, O):
    """photocentre offset (east, north) in the unit of a; t, tp, P in years, angles in rad, north = x, east = y"""
    E = kepler(2 * np.pi * (t - tp) / P, e); r = a * (1 - e * np.cos(E)); nu = np.arctan2(np.sqrt(1 - e * e) * np.sin(E), np.cos(E) - e); v = np.vstack([r * np.cos(nu), r * np.sin(nu), 0 * r]); x = Rz(O) @ Rx(i) @ Rz(w) @ v; return x[1], x[0]
def uwe(t, th, fw, y, se):
    X = np.c_[np.sin(th), np.cos(th), fw, t * np.sin(th), t * np.cos(th)] / se[:, None]; p = np.linalg.lstsq(X, y / se, rcond=None)[0]; r = y / se - X @ p; return np.sqrt((r @ r) / (len(t) - 5))
def job(a):
    s, D, g, T, ni = a; g = g.sort_values("t"); r = np.random.default_rng(int(s) % 999999937); R = []; pr = B.prep(g); u0 = uwe(*pr)
    for _ in range(ni):
        q = T[r.integers(len(T))]; k = np.exp(r.uniform(np.log(.25), 0)); a0 = q[0] * k / D; h = g.copy(); x, y = sky(pr[0], a0, q[1], q[2], r.uniform(0, q[1]), np.arccos(r.uniform(-1, 1)), q[3], r.uniform(0, 2 * np.pi)); h["w"] = h.w + np.sin(pr[1]) * x + np.cos(pr[1]) * y
        o = WD.test(h, D); R.append(dict(source_id=s, iP=q[1], ie=q[2], aAU=q[0] * k, a=a0, u0=u0, u1=uwe(*B.prep(h)), **{z: o[z] for z in ("T7", "To", "P", "A", "s2")}))
    return pd.DataFrame(R)
if __name__ == "__main__":
    npr, ni = int(sys.argv[1]), int(sys.argv[2]); n = pd.read_parquet("data/clusters/nssb_NssTwoBodyOrbit.parquet"); n = n[n.solution_type.astype(str).str.contains("Orbital$|Astro") & (n.parallax / n.parallax_error > 7)]
    T = np.c_[n.semi_major_axis / (n.parallax + .035), n.period / 365.25, n.eccentricity, np.radians(n.arg_periastron)]; T = T[(T[:, 0] < 3 * T[:, 1] ** (2 / 3)) & np.isfinite(T).all(1)]; print("template orbits", len(T), "median a [AU], P", np.median(T, 0)[:2])
    c, f = C.load(); L = []
    for nm, d, eps in (("cluster", c, ("g1", "g2")), ("field", f, ("field",))):
        d = d[(d.kind == "data") & (d.T7 < 20) & (d.To < 30)].set_index("source_id"); fs = sorted(x for e in eps for x in glob.glob(f"data/clusters/ep/{e}/*.parquet"))
        with ProcessPoolExecutor(npr) as ex:
            for b in range(0, len(fs), 60):
                o = f"data/clusters/a4inj.{nm}.part{b//60}"
                if not os.path.exists(o):
                    e = pd.concat([pd.read_parquet(x) for x in fs[b:b + 60]]); e = e[e.source_id.isin(d.index)].drop_duplicates(["source_id", "tid"]); J = []
                    for i, g in e.groupby("source_id"):
                        if nm == "cluster": g = g[~N.hit(N.neigh(d.cluster[i], i), g.th.values)]
                        if (~g.bl).sum() >= 40: J.append((i, d.D[i], g, T, ni))
                    (pd.concat(ex.map(job, J, chunksize=8)) if J else pd.DataFrame()).to_parquet(o); print(nm, b, len(fs), len(J), flush=True)
                L.append(pd.read_parquet(o).assign(pop=nm))
    pd.concat(L).drop_duplicates(["source_id", "iP", "a"]).to_parquet("data/clusters/a4inj.parquet")
