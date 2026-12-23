"""Second look at every L1 peak and dip with the stored spectrum. Adds quality numbers and the Ca II / Paschen identification at free velocity.
q_loc  = 90th / 10th percentile of the error within +-20 bins (a broken deblending section or a flare in one CCD makes it large)
q_glob = fraction of bins whose error differs from the median error by more than a factor 2.5
vtri   = velocity at which the peak and two partners match the Ca II triplet, ztri = S sum of the two partners / sqrt 2 (same sign)
"""
import glob, os, sys, numpy as np, pandas as pd, rvsio as R, natural as N, linefind as L, collect
CA = np.array([850.036, 854.444, 866.452])
def lone(d):
    """Good peaks of stars without a Ca II triplet at free velocity and away from listed lines (frame of the star; also frame of the Sun if the velocity is invalid)."""
    nat = (d.w1.abs() < .08) | (((d.flag & 4) > 0) & (d.w2.abs() < .08))
    q = d[d.good & (d.wl > 846.5) & (d.wl < 869.7)].assign(nat=nat)
    g = q.groupby(["source_id", "sgn"]); q["tri"] = g.ztri.transform("max"); q["nn"] = g.nat.transform("sum"); q["npk"] = g.bin.transform("size")
    return q[(q.tri < 5) & ~q.nat]

def run():
    SP = {x[:-4] for x in os.listdir(R.D + 'out/spec')}
    d = collect.run(); Q = L.basis(40); out = []
    for b, g in d.groupby("file"):
        
        if b not in SP: continue
        z = np.load(R.D + "out/spec/" + b + ".npz"); id = z["id"]; F, Er, NN = z["f"], z["e"], z["n"]; pos = {int(i): k for k, i in enumerate(id)}
        k = np.array([pos.get(int(i), -1) for i in g.source_id]); g = g[k >= 0].copy(); k = k[k >= 0]
        if not len(g): continue
        f, e, n = F[k], Er[k], NN[k]
        r, w, ok, m, c, sn, err = L.residual(f, e, n, g.nccd.values, Q); S, _ = L.stat(r, w); S = S[1]
        q1, q2, vt, zt = [], [], [], []
        for i, (j, s) in enumerate(zip(g.bin.values, g.sgn.values)):
            a = e[i, max(0, j - 20):j + 21]; a = a[np.isfinite(a)]
            q1.append(np.percentile(a, 90) / max(np.percentile(a, 10), 1e-9)); med = np.nanmedian(e[i]); x = e[i][np.isfinite(e[i])]
            q2.append(((x > 2.5 * med) | (x < med / 2.5)).mean())
            wl = 846 + .025 * j; best = (-9, 0)
            for c0 in CA:
                p = [CA2 * wl / c0 for CA2 in CA if CA2 != c0]; v = 0; nn = 0
                for y in p:
                    t = int(round((y - 846) / .025))
                    if 2 <= t < 959: v += s * S[i, t - 2:t + 3][np.abs(S[i, t - 2:t + 3]).argmax()] if len(S[i, t - 2:t + 3]) else 0; nn += 1
                if nn and v / np.sqrt(nn) > best[0]: best = (v / np.sqrt(nn), ((wl / c0 - 1) * R.CC + g.rv.values[i]))
            zt.append(best[0]); vt.append(best[1])
        g["qloc"], g["qglob"], g["ztri"], g["vtri"] = q1, q2, zt, vt; out.append(g)
    d = pd.concat(out); d["w1"] = N.nearest(d.wl.values)[1]; d["w2"] = N.nearest(d.wb.values)[1]; d["l1"] = N.nearest(d.wl.values)[0]
    d["good"] = (d.qloc < 1.8) & (d.qglob < .03)
    d.to_parquet(R.D + "l1v.parquet"); return d
if __name__ == "__main__":
    d = run(); pd.set_option("display.width", 250)
    for s in (1, -1):
        q = d[d.sgn == s]; g = q[q.good]; print(s, len(q), "good", len(g), "triplet", (g.ztri > 5).sum())
        h = g[(g.ztri < 5) & (g.sn < 100)].sort_values("S1", key=abs, ascending=False)
        print(h[["source_id", "wl", "wb", "wid", "S0", "S1", "S2", "S3", "S4", "sn", "nccd", "grvs", "teff", "chi", "rv", "flag", "l1", "w1", "w2", "ztri", "vtri", "r", "e"]].head(60).round(2).to_string())
