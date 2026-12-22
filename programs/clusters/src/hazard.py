"""Poisson likelihood for the wide-binary rate. Expected detections = sum over injections of det * rate(star, orbit); ln L = sum ln rate(det) - expected.
Rate per star per dex of period: f0 * exp(sum b_k * z_k), optionally cut off at hardness x < xc."""
import sys, numpy as np, pandas as pd
from scipy.optimize import minimize
sys.path.insert(0, "programs/clusters/src"); import wideana as W, gctab as gt
def prepare(maxP=30):
    d = W.load(); d = d[d.pmok & ~d.rvbad & (d.cluster != "2MASS-GC01")]; c = gt.load().set_index("name"); d = d[~((d.bp_rp > 2.3))]
    d["lsig"] = np.log10(d.sl); rp = d.rrh; d["lrho"] = d.cluster.map(c.lrhoh) - 2.5 * np.log10((1 + d.rrh ** 2) / 2); d["lrhoc"] = d.cluster.map(c.lrhoc); d["lM"] = np.log10(d.cluster.map(c.M)); d["lr"] = np.log10(d.rrh.clip(lower=.1))
    d["lgam"] = d.lrho - d.lsig; m = pd.read_csv("programs/clusters/milone12.csv", index_col=0); d["lfm"] = np.log10(d.cluster.map(m.WFC)); d["MG"] = d.phot_g_mean_mag - 5 * np.log10(d.D * 100); return d
def fit(d, cols, dex=3.0):
    D = d[(d.kind == "data")]; S = D[D.det]; I = d[(d.kind == "inj") & d.det]; n = d[d.kind == "inj"].groupby("source_id").size(); wt = dex / I.source_id.map(n).values * (len(D) / D.source_id.isin(n.index).sum())
    mu = D[cols].mean().values; Zs, Zi = S[cols].values - mu, I[cols].values - mu
    f = lambda p: -(len(S) * p[0] + (Zs @ p[1:]).sum() - np.exp(p[0]) * (wt * np.exp(Zi @ p[1:])).sum()); r = minimize(f, np.r_[np.log(.01), np.zeros(len(cols))], method="BFGS"); return r, np.sqrt(np.diag(r.hess_inv)), len(S)
if __name__ == "__main__":
    d = prepare(); base = None; print("detections", (d.det & (d.kind == "data")).sum(), "stars", (d.kind == "data").sum())
    for cols in ([], ["lsig"], ["lM"], ["lrho"], ["lrhoc"], ["lr"], ["lgam"], ["MG"], ["lsig", "lrho"], ["lM", "lr"], ["lrho", "MG"], ["lsig", "lrho", "MG"]):
        r, e, n = fit(d, cols); base = r.fun if not cols else base; print(cols, "2dlnL %.1f" % (2 * (base - r.fun)), "f/dex %.2f%%" % (100 * np.exp(r.x[0])), " ".join(f"{a:+.2f}+-{b:.2f}" for a, b in zip(r.x[1:], e[1:])))
    q = d[d.lfm.notna()]; print("Milone clusters"); r0, _, n = fit(q, []); print(n)
    for cols in (["lfm"], ["lfm", "lrho"], ["lfm", "lsig"], ["lfm", "lr"], ["lsig"], ["lrho"]): r, e, n = fit(q, cols); print(cols, "2dlnL %.1f" % (2 * (r0.fun - r.fun)), " ".join(f"{a/np.log(10) if 1 else a:+.2f}+-{b/np.log(10):.2f}" for a, b in zip(r.x[1:], e[1:])), "(power-law index)")
    D = d[(d.kind == "data") & d.det]; I = d[(d.kind == "inj") & d.det]; b = [.4, 1, 2, 3.5, 6, 13]; print("fitted P: data", np.histogram(D.P, b)[0], "inj", np.round(np.histogram(I.P, b)[0] / len(I) * len(D), 1)); b = [0, .15, .3, .45, .6, .8, 1.3]; print("fitted A: data", np.histogram(D.A, b)[0], "inj", np.round(np.histogram(I.A, b)[0] / len(I) * len(D), 1))
