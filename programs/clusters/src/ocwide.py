"""Wide-binary statistic of rounds 1 and 2 (wide.test, unchanged) for the open cluster members and controls, transits from the all-sky store.
ocwide.py out nproc nflip ninj -> kind data, flip, inj; for injections also the shift of the 5-parameter proper motion [mas/yr] and parallax, to know whether the star would leave the membership window."""
import sys, os, glob, time, zlib, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import wide as WD, bhscan as B, fitlib as F, inject as I, store, pyarrow.parquet as pq
from concurrent.futures import ProcessPoolExecutor
def flipfix(g, seed):                                              # visit sign flips around the 5-parameter fit with free parallax
    t, th, fw, y, se = B.prep(g); X = F.base(t, th, fw, 1); w = 1 / se ** 2; f = lambda k: X @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, 0, -1)[1]
    k, _ = B.robust(t, th, fw, y, se, lambda k: y - f(k)); m = f(k); v = np.r_[0, np.cumsum(np.diff(t) > 1 / 365.25)]; h = g.copy(); h["w"] = m + (y - m) * np.random.default_rng(seed).choice([-1, 1], v[-1] + 1)[v]; return h
def lin5(g): t, th, fw, y, se = B.prep(g); k = ~g.bl.values & ~g.mp.values; return F.lin(t[k], th[k], fw[k], y[k], 1 / se[k] ** 2, 1, 0, -1)[1]
def pure(s, f=.3, n=8):                                             # clusters and classes with at least 8 members and an expected contamination below 30 percent
    k = pd.MultiIndex.from_frame(s[["ID", "cls"]]); m = s[s.role == 1].groupby(["ID", "cls"]).size(); a = s[s.role == 2].groupby(["ID", "cls"]).area.sum().reindex(m.index).fillna(0); q = pd.DataFrame(dict(m=m, f=a / m)); s = s.assign(fc=q.f.reindex(k).values, nm=q.m.reindex(k).values); return s[(s.fc < f) & (s.nm >= n)]
def job(a):
    n, S, nf, ni = a; d, s = store.load(n); s["row"] = np.arange(len(s)); R = []
    for q in S.itertuples():
        i = slice(d["o"][q.row], d["o"][q.row + 1]); assert s.source_id.values[q.row] == q.source_id; f = d["q"][i]
        g = pd.DataFrame(dict(t=d["t"][i], th=d["th"][i], fw=d["fw"][i], w=d["w"][i], s=np.hypot(d["s"][i], .02), chi=d["x"][i], bl=(f & 64) > 0, mp=(f & 32) > 0)); g["bad"] = False; g = g.sort_values("t"); D = 1 / max(q.plx + .035, .02); k = dict(source_id=q.source_id, ID=q.ID)
        if (~g.bl).sum() < 40: continue
        try: r0 = WD.test(g, D)
        except Exception: continue
        R.append(dict(kind="data", **k, **r0)); r = np.random.default_rng(int(q.source_id) % (1 << 61))
        for f in range(1, nf + 1): R.append(dict(kind="flip", **k, **WD.test(flipfix(g, (int(q.source_id) * 7 + f) % (1 << 60)), D)))
        if ni and r0["T7"] < 20 and r0["To"] < 30:
            p0 = lin5(g)
            for _ in range(ni):
                P = np.exp(r.uniform(np.log(.4), np.log(400))); e = r.uniform(0, .95); ci = r.uniform(-1, 1); M2 = r.uniform(.1, .8); h = g.copy(); h["w"] = h.w + I.orbit(h.t.values, h.th.values, D, .8, M2, P, e, r.uniform(), ci, r.uniform(0, 6.2832), r.uniform(0, 6.2832)); p = lin5(h)
                R.append(dict(kind="inj", **k, iP=P, iM2=M2, ie=e, dpx=p[3] - p0[3], dpy=p[4] - p0[4], dpl=p[2] - p0[2], **WD.test(h, D)))
    return pd.DataFrame(R)
if __name__ == "__main__":
    out, npr, nf, ni = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); IDS = [int(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else None; L = [pd.read_parquet(f, columns=["source_id", "ID", "role", "cls", "file", "row", "plx", "area"]) for f in sorted(glob.glob("data/clusters/oc/sel/*.parquet")) if IDS is None or int(os.path.basename(f)[:-8]) in IDS]
    s = pd.concat(L); s = pure(s); s = s[(s.role < 2) & s.cls.isin(os.environ.get("CLS", "dwarf,giant,late").split(","))].drop_duplicates(["source_id", "ID"]); print("rows", len(s), "stars", s.source_id.nunique(), flush=True); s = s.drop_duplicates("source_id"); G = [(n, g, nf, ni) for n, g in s.groupby("file")]; G.sort(key=lambda x: zlib.crc32(x[0].encode())); C = max(8, 16 * npr); t0 = time.time()
    with ProcessPoolExecutor(npr) as ex:
        for b in range(0, len(G), C):
            o = f"{out}.part{b//C}"
            if not os.path.exists(o): pd.concat(ex.map(job, G[b:b + C])).to_parquet(o + ".tmp"); os.replace(o + ".tmp", o); print(b, len(G), sum(len(x[1]) for x in G[b:b + C]), f"{time.time()-t0:.0f}s", flush=True)
    pd.concat([pd.read_parquet(f"{out}.part{b//C}") for b in range(0, len(G), C)]).to_parquet(out); print("DONE", f"{time.time()-t0:.0f}s")
