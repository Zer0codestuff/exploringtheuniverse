"""Members and matched field controls of open clusters from the local all-sky store (all G < 16 stars), own membership with a wide velocity window.
ocsel.py nproc -> data/clusters/oc/sel/<ID>.parquet (role: 1 member, 0 control, 2 = annulus star inside the membership window, used for the contamination)."""
import os, sys, glob, time, numpy as np, pandas as pd, healpy as hp, pyarrow.parquet as pq
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "programs/allsky"); O = "data/clusters/oc/"; W0 = 6.0; NC = 2
def index():
    f = O + "storeidx.parquet"
    if not os.path.exists(f):
        R = []
        for x in sorted(glob.glob("data/allsky/src/*.parquet")): s = pq.read_table(x, columns=["source_id"])["source_id"].to_numpy(); R.append((os.path.basename(x)[:-8], s.min(), s.max(), len(s)))
        pd.DataFrame(R, columns=["name", "lo", "hi", "n"]).sort_values("lo").to_parquet(f)
    return pd.read_parquet(f)
def cone(X, v, rad):
    p = hp.query_disc(64, v, np.radians(rad), inclusive=True, nest=True); sh = 59 - 12; lo, hi = p.astype(np.int64) << sh, ((p.astype(np.int64) + 1) << sh) - 1; k = np.zeros(len(X), bool)
    for a, b in zip(lo, hi): k |= (X.lo.values <= b) & (X.hi.values >= a)
    R = []
    for n in X.name[k]:
        s = pq.read_table(f"data/allsky/src/{n}.parquet").to_pandas(); t = pq.read_table(f"data/allsky/stat/{n}.parquet", columns=["nt", "c5", "plx", "eplx", "pmra", "pmdec"]).to_pandas(); s = pd.concat([s.drop(columns=["ntot"]), t], axis=1); s["row"] = np.arange(len(s)); s["file"] = n
        u = hp.ang2vec(s.ra0.values, s.dec0.values, lonlat=True); s["sep"] = np.degrees(np.arccos(np.clip(u @ v, -1, 1))); R.append(s[(s.sep < rad) & (s.nt >= 40)])
    return pd.concat(R, ignore_index=True) if R else pd.DataFrame()
def expect(c, d):
    """expected proper motion of a co-moving star at each position (perspective) for parallax plx_c"""
    a, b = np.radians(c.RA_ICRS), np.radians(c.DE_ICRS); T = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1))
    e, n, r = T(a, b); V = 4.74047 / c.Plx * (c.pmRA * e + c.pmDE * n) + (c.RV if np.isfinite(c.RV) and c.n_RV >= 5 else 0) * r; E, N, _ = T(np.radians(d.ra0.values), np.radians(d.dec0.values)); return E @ V * c.Plx / 4.74047, N @ V * c.Plx / 4.74047
def cl0(nu): return np.interp(nu, [1.15, 1.25, 1.35, 1.40, 1.45, 1.50, 1.55, 1.60, 1.65, 1.70, 1.75, 1.8], [3.1, 2.35, 1.72, 1.45, 1.21, 1.0, .82, .65, .48, .30, .12, -.1])
def one(a):
    c, oth = a; f = f"{O}sel/{int(c.ID)}.parquet"
    if os.path.exists(f): return None
    X = pd.read_parquet(O + "storeidx.parquet"); v = hp.ang2vec(c.RA_ICRS, c.DE_ICRS, lonlat=True); rm = min(c.rJ, 12.); near = c.dist50 < 300; ro = max(2.5 * rm, rm + 1.0, 1.6) if not near else rm + 8.; d = cone(X, v, ro)
    if len(d) == 0: return None
    d["e"] = d.eplx * np.sqrt(np.maximum(d.c5 / d.nt, 1)); ex, ey = expect(c, d); pl = np.clip(d.plx, .5 * c.Plx, 2 * c.Plx); z = (pl / c.Plx) if near else 1.
    dep = c.Plx * 1.2 * c.rJpc / c.dist50; d["dplx"] = d.plx - c.Plx; inp = d.dplx.abs() < 3 * np.sqrt(d.e.clip(upper=.1) ** 2 + .03 ** 2 + dep ** 2); d["dv"] = 4.74047 / c.Plx * np.hypot(d.pmra - ex * z, d.pmdec - ey * z)
    W = np.sqrt(W0 ** 2 + (3 * .03 * 4.74 / c.Plx) ** 2); inv = d.dv < W; d["MG"] = d.g - 5 * np.log10(c.dist50 / 10) - .84 * c.AV50; d["c0"] = cl0(d.nueff.values) - .42 * c.AV50
    d["cls"] = np.where((d.MG > 3.2) & (d.MG < 7.5), "dwarf", np.where((d.MG <= 3.0) & (d.c0 > .8), "giant", np.where((d.MG <= 3.2) & (d.c0 < .7), "hot", np.where(d.MG >= 7.5, "late", "x")))); d["W"] = W; d["other"] = np.isin(d.source_id.values, oth)
    m = d[inp & inv & (d.sep < rm)].assign(role=1); an = d[inp & inv & (d.sep > 1.3 * rm) & ~d.other].assign(role=2); q = d[((d.plx / c.Plx - 1).abs() < np.maximum(.12 if c.dist50 > 100 else .3, 3 * .03 / c.Plx)) & (d.dv > 2 * W) & (d.dv < 80) & ~d.other]
    r = np.random.default_rng(int(c.ID)); S = []; used = set()                               # controls: same class, |dG| < 0.25, nearest NC in a random order
    for k in ("dwarf", "giant", "hot", "late"):
        a1, b1 = m[m.cls == k], q[q.cls == k].sample(frac=1, random_state=1); g = b1.g.values; u = np.zeros(len(b1), bool)
        for x in a1.g.values:
            j = np.flatnonzero((np.abs(g - x) < .25) & ~u)[:NC]; u[j] = True
        S.append(b1[u].assign(role=0))
    o = pd.concat([m] + S + [an]); o["ID"] = int(c.ID); o["area"] = (rm ** 2) / (ro ** 2 - (1.3 * rm) ** 2); o.reset_index(drop=True).to_parquet(f + ".tmp"); os.replace(f + ".tmp", f); return (c.Name, len(m), sum(map(len, S)), len(an) * o.area.iloc[0] if len(o) else 0)
if __name__ == "__main__":
    os.makedirs(O + "sel", exist_ok=True); index(); c = pd.read_parquet(O + "clusters.parquet"); m = pd.read_parquet(O + "members.parquet"); k = m[(m.Gmag < 16) & (m.Prob > .5) & (m.inrj == 1)].groupby("ID").size(); c["n16"] = c.ID.map(k).fillna(0)
    c = c[c.Type.isin(["o", "m"]) & (c.n16 >= 25) & c.MassJ.notna() & (c.CMDCl50 > .5)].sort_values("n16", ascending=False); c = c[c.Name.isin(sys.argv[2].split(","))] if len(sys.argv) > 2 else c; print(len(c), "clusters", flush=True); oth = np.sort(m.GaiaDR3.values); t = time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for i, r in enumerate(ex.map(one, ((x, oth) for _, x in c.iterrows()))):
            if r and (i % 25 == 0 or len(c) < 20): print(i, r, f"{time.time()-t:.0f}s", flush=True)
    print("DONE", f"{time.time()-t:.0f}s")
