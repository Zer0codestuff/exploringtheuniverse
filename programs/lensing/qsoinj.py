"""Hidden pairs in ordinary quasars: how large does the table column ipd_gof_harmonic_amplitude become, and does the image fit find them?
cal        own amplitude (2 th harmonic of ln chi2 of the one-point fit per visit) against the table column, for every source with images
amp        injected pairs: separation x share x source -> own amplitude"""
import sys, os; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, qsoimg as Q
D = "data/lensing/qso/"; T = np.load(D + "lsf.npz")["T"]
def chiwin(q):
    p, _ = q.shape(None, q.x0); W = 1 / (q.Y + 20); sw = W.sum(1)[:, None]; C = lambda a: a - (W * a).sum(1)[:, None] / sw; p, y = C(p), C(q.Y); F = np.bincount(q.tr, (W * p * y).sum(1), q.nt) / np.maximum(np.bincount(q.tr, (W * p * p).sum(1), q.nt), 1e-9)
    c = (W * (y - F[q.tr][:, None] * p) ** 2).sum(1) / 9.5; return c
def amp(q, how="median"):
    c = chiwin(q); v = pd.Series(np.log(np.clip(c, .05, 1e5))).groupby(q.tr).agg(how).values; h = q.th; A = np.column_stack([np.ones(len(h)), np.sin(2 * h), np.cos(2 * h)]); k = np.ones(len(h), bool)
    for _ in range(3): b = np.linalg.lstsq(A[k], v[k], rcond=None)[0]; r = v - A @ b; k = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[k])) + 1e-9
    return np.hypot(b[1], b[2]), b[0]
def inject(d, q, D_, f, pa, rg):
    Y, X, M = d; w = D_ * np.cos(q.th - pa); T2 = q.shape(("p", D_ * np.sin(pa), D_ * np.cos(pa), f, q.th), q.x0)[0]; T1 = q.shape(None, q.x0)[0]; n = q.F[q.tr][:, None] * f; U = q.shape(("p", 0., 0., 0., q.th), q.x0)[0]
    # replace the share f of the source's own light by the same light displaced: total flux and noise level stay
    y = Y + q.F[q.tr][:, None] * (T2 - T1); return np.maximum(y, 1.), X, M
def ex(s): f = f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet"; return os.path.exists(f) and os.path.getsize(f) > 5000
if __name__ == "__main__":
    S = pd.read_parquet(D + "S.parquet").set_index("source_id"); L = pd.read_csv(D + os.environ.get("LIST", "list2.csv")); L = L[[ex(s) for s in L.source_id]]; O = []
    if sys.argv[1] == "cal":
        for s, k in zip(L.source_id, L.kind):
            d = Q.read(s)
            if not d: continue
            q = Q.Src(d, T); O.append((s, k, S.G[s], S.ipd_gof_harmonic_amplitude[s], S.ipd_gof_harmonic_phase[s] if "ipd_gof_harmonic_phase" in S else 0, *amp(q), *amp(q, "mean")))
        o = pd.DataFrame(O, columns="source_id kind G table phase own med own2 med2".split()); o.to_csv(D + "ampcal.csv", index=False); c = o[o.kind == "c"]
        print("controls: table", c.table.quantile([.5, .9]).round(3).tolist(), "own", c.own.quantile([.5, .9]).round(3).tolist(), "mean version", c.own2.quantile([.5, .9]).round(3).tolist()); a = o[o.table > .3]; print(a.sort_values("table", ascending=False).round(2).to_string())
    else:
        rg = np.random.default_rng(2); C = L[L.kind == "c"].source_id.tolist()
        for s in C:
            d = Q.read(s)
            if not d: continue
            q = Q.Src(d, T); a0 = amp(q)[0]
            for D_ in (40, 60, 80, 100, 130, 160, 200, 260):
                for f in (.03, .06, .1, .2, .3, .45):
                    pa = rg.uniform(0, 6.283); z = Q.Src(inject(d, q, D_, f, pa, rg), T); O.append((s, S.G[s], D_, f, amp(z)[0], a0))
        o = pd.DataFrame(O, columns="source_id G D f amp amp0".split()); o.to_csv(D + os.environ.get("OUT", "injamp.csv"), index=False); o["g"] = np.where(o.G < 18.5, "bright", np.where(o.G < 19.2, "mid", "faint"))
        for g, x in o.groupby("g"): print(g, x.source_id.nunique()); print("median amplitude"); print(x.pivot_table(index="f", columns="D", values="amp", aggfunc="median").round(2).to_string()); print("share above 0.5"); print(x.assign(k=x.amp > .5).pivot_table(index="f", columns="D", values="k").round(2).to_string())
