"""Round 10: second C-19 sample (Yuan+ 2025, sharp speeds), alone and with the DESI members. stjoint.py get | tab | fit new|both [floor] [pairs]"""
import sys, os; A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import numpy as np, pandas as pd; import stfit as F, ststream as S; O = S.O
Y = pd.read_csv(O + "yuan/members.csv", dtype={"source_id": "int64"}); T0 = S.table
if A[0] == "get":
    sys.path.insert(0, "nodes/star-stream-gd1-calm-sideways"); import importlib.util as iu; sp = iu.spec_from_file_location("bk", "nodes/star-stream-gd1-calm-sideways/bulk.py"); B = iu.module_from_spec(sp); sp.loader.exec_module(B); y = Y[Y.rv.notna()]; d = B.rows("GaiaSource/", np.unique(y.source_id.values), list(pd.read_parquet(O + "dr4.parquet").columns)); d.to_parquet(O + "yuan/dr4.parquet"); print(len(y), len(d), d.pmra_error.describe().round(3).to_dict()); sys.exit()
def new():
    y = Y[Y.rv.notna() & (Y.rv_err < 3)]; d = pd.read_parquet(O + "yuan/dr4.parquet").copy(); c = pd.DataFrame(dict(id=y.source_id, V=y.rv, eV=np.hypot(y.rv_err, .5), feh=y.feh, efeh=y.feh_err.fillna(.2), prob=1., dm=np.nan, p1=np.nan, p2=np.nan, note=y.note)).drop_duplicates("id"); r = c.merge(d, left_on="id", right_on="source_id")
    for k in ("pmra_error", "pmdec_error"): r[k] = np.hypot(r[k], .010 / 1.07)
    f1, f2 = S.frame(r.ra, r.dec, S.rot("C-19")); r["p1"], r["p2"] = f1, f2; return r[(f1 > -10) & (f1 < 40)]
def both(which, dropbin=False):
    a = T0("C-19"); b = new(); a["note"] = "DESI"; a["src"] = 0; b["src"] = 1
    if which == "new": return b[~b.id.isin(a.id)]
    if which == "desi": r = a
    else: r = pd.concat([a[~a.id.isin(b.id)], b])
    return r[~r.id.isin([2760807387346283648, 2658115921889849472, 2644950674600720512])] if dropbin else r
if __name__ == "__main__" and A[0] == "tab":
    b = new(); a = T0("C-19"); m = b.merge(a, on="id", suffixes=("", "_d")); print("new sample", len(b), "in common", len(m), "error mas/yr", np.round(np.sqrt(b.pmra_error * b.pmdec_error).median(), 3), b.note.value_counts().to_dict()); print(m.assign(dv=m.V_d - m.V, e=np.hypot(m.eV, m.eV_d))[["id", "p1", "V", "V_d", "dv", "e", "prob_d", "phot_g_mean_mag"]].round(2).to_string())
if __name__ == "__main__" and A[0] == "fit":
    w = A[1]; fl = float(A[2]) if len(A) > 2 else 0.92; fb = float(A[3]) if len(A) > 3 else 0.; db = len(A) > 4; tb = both(w, db); S.table = lambda n: tb; D = F.data("C-19", floor=0.); j = {i: s for i, s in zip(tb.id, tb.src)}; k = np.array([j[i] == 0 for i in D["id"]]); D["eV"] = np.where(k, np.hypot(D["eV"], fl), D["eV"]); X, p = F.fit(D, "C-19", 24000, 3, fb=fb); r = F.result(X, D, p); print(w, "floor", fl, "pairs", fb, "drop variable" if db else "", "stars", len(D["x"]), {q: r[q] for q in ("sight", "along", "across", "free", "toward", "wing", "theta")}); np.savez(O + "joint_%s_%g%s.npz" % (w, fb, "_d" if db else ""), X=X[::10], p=p, id=D["id"])
    t = np.median(X, 0); x = D["x"]; P = np.stack([x * 0 + 1, x, x * x])
    if fb == 0:
        for i in np.argsort(x): print("%5.1f %d %+6.1f+-%.1f along %+5.1f+-%.1f across %+5.1f+-%.1f" % (x[i] * 25 + F.ME["C-19"]["phi1"], k[i], D["V"][i] - t[1:4] @ P[:, i], D["eV"][i], D["al"][i] - t[4:7] @ P[:, i], D["ea"][i], D["ac"][i] - t[7:10] @ P[:, i], D["eb"][i]))
