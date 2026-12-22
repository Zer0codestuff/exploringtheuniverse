"""Goal B: statistic of wide.py on the light stream stars at 16 <= G0 < 17 (DataLink epochs). st17.py check | run | expected | open"""
import sys, glob, numpy as np, pandas as pd; sys.path[:0] = [".", "programs/clusters/src", "programs/allsky"]; import wide as WD, ocwide as OC, inject as I; from gdr4 import epochs as E; from concurrent.futures import ProcessPoolExecutor
def frame(s): g = E.load(int(s)); g = g[["t", "th", "fw", "w", "s", "chi"]].copy(); g["s"] = np.hypot(g.s, .02); g["bl"] = g["mp"] = g["bad"] = False; return g.sort_values("t")
def one(a):
    s, D, ni, nf = a; R = []
    try: g = frame(s); g = g[np.isfinite(g.w) & np.isfinite(g.s)]
    except Exception as x: return pd.DataFrame([dict(kind="err", source_id=s, err=repr(x)[:80])])
    if len(g) < 40: return pd.DataFrame([dict(kind="few", source_id=s, n=len(g))])
    r0 = WD.test(g, D); R.append(dict(kind="data", **r0)); r = np.random.default_rng(int(s) % (1 << 61))
    for f in range(nf): R.append(dict(kind="flip", **WD.test(OC.flipfix(g, (int(s) * 7 + f + 1) % (1 << 60)), D)))
    if r0["T7"] < 20 and r0["To"] < 30:
        for _ in range(ni): P = np.exp(r.uniform(np.log(.4), np.log(400))); e = r.uniform(0, .95); ci = r.uniform(-1, 1); M2 = r.uniform(.1, .8); h = g.copy(); h["w"] = h.w + I.orbit(h.t.values, h.th.values, D, .8, M2, P, e, r.uniform(), ci, r.uniform(0, 6.2832), r.uniform(0, 6.2832)); R.append(dict(kind="inj", iP=P, iM2=M2, **WD.test(h, D)))
    return pd.DataFrame(R).assign(source_id=s)
O = "data/clusters/st/wide17.parquet"
if __name__ == "__main__":
    m = sys.argv[1]; w = pd.read_parquet("data/clusters/st/want17.parquet").drop_duplicates("dr3")
    if m == "run": d = pd.concat(map(one, [(int(s), D, 20, 4) for s, D in zip(w.dr3, w.D)])); d.to_parquet(O); print(d.kind.value_counts().to_dict(), "median transits", d[d.kind == "data"].n.median())
    if m in ("expected", "open"):
        d = pd.read_parquet(O); al = ((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015); d["det"] = ((d.T7 > 35) | ((d.To > 45) & ~al)) & (d.s2 < 2.5) & (d.A < 1.3); i = d[d.kind == "inj"]; e = 3 * i.groupby("source_id").det.mean(); n = d.source_id[d.kind == "data"].nunique(); e = e.reindex(d.source_id[d.kind == "data"].unique()); x = e.fillna(e.mean()); f = d[d.kind == "flip"]; print("stars", n, "| exposure", round(x.sum(), 1), "star dex | false per star", round(f.det.mean(), 4), "expected false", round(f.det.mean() * n, 2))
        print("missing exposure (star itself above T7 20 or To 30):", e.isna().sum()); 
        if m == "open": q = d[(d.kind == "data") & d.det].merge(w[["dr3", "sid", "G0", "c0", "D"]], left_on="source_id", right_on="dr3"); print("FOUND", len(q)); print(q[["source_id", "sid", "G0", "c0", "D", "T7", "To", "P", "A", "s2", "nout"]].round(2).to_string())
