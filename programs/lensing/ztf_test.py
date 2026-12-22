"""Independent light curve of 1823388856154896768: the lens model fitted to Gaia alone (positions and G, posterior of nestA.py mode 1) predicts the ZTF light curve; only a baseline and a source flux share per ZTF series are free."""
import sys, json; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, ephem
S = 1823388856154896768; ra, de = 299.654683, 20.551126; d = pd.read_parquet(f"data/ogle/nest/A{S}_1.parquet").sample(400, random_state=1); J = json.load(open("data/lensing/known/ztf_1823.json"))
def A(q, t): E, N = ephem.factors(t * ephem.YR + ephem.TREF, ra, de); ph = np.arctan2(q.pE, q.pN); h = np.hypot(q.pE, q.pN); x = (t - q.t0) / (q.tE / 365.25); s, c = np.sin(ph), np.cos(ph); uE = x * s + q.u0 * c - h * E; uN = x * c - q.u0 * s - h * N; u2 = uE ** 2 + uN ** 2; return (u2 + 2) / np.sqrt(u2 * (u2 + 4))
if __name__ == "__main__":
    from gdr4 import epochs
    p = epochs.load_phot(S); best = d.iloc[d.lnL.argmax()]; a = A(best, p.t.values); r = (p.m + 2.5 * np.log10(a)); print("frame check, Gaia G residual scatter %.1f mmag (flat %.1f)" % (1.4826e3 * np.median(np.abs(r - r.median())), 1e3 * p.m.std())); F, ax = plt.subplots(figsize=(10, 4.5)); T = np.linspace(-2.9, 3.5, 1500); ax.plot(T + 2017.5, -2.5e3 * np.log10(A(best, T)), "k-", lw=.8); ax.plot(p.t + 2017.5, 1e3 * (p.m - r.median()), "ko", ms=4, label="Gaia G (fitted)"); tot = 0
    for k, v in J.items():
        if v["meta"]["filter"] == "zi": continue
        x = pd.DataFrame(v["lc"]); t = (x.mjd.values + .5 - 57936.875 + .5 - 0.) / 365.25; t = (x.mjd.values - 57936.375) / 365.25; m = x.mag.values; e = np.hypot(x.magerr.values, .01); w = 1 / e ** 2; f = 10 ** (-.4 * (m - np.median(m[t > 2.5]))); ef = f * e / 1.0857; g = np.ones(len(f), bool)
        def lin(X, g): c = np.linalg.lstsq(X[g] / ef[g, None], f[g] / ef[g], rcond=None)[0]; return c, ((f - X @ c) / ef)
        o = np.ones(len(f)); X = np.c_[A(best, t), o]
        for _ in range(4): c, z = lin(X, g); g = np.abs(z) < 5 * 1.4826 * np.median(np.abs(z[g]))
        s2 = z[g].var(); sh = [np.sum(lin(np.c_[A(q, t), o], g)[1][g] ** 2) / s2 for _, q in d.head(60).iterrows()]; c0 = np.sum(lin(o[:, None], g)[1][g] ** 2) / s2; quint = np.sum(lin(np.stack([((t - 2) / 3) ** i for i in range(6)], 1), g)[1][g] ** 2) / s2
        fr = np.sum(((f - A(best, t)) / ef)[g] ** 2) / s2; cv = np.linalg.inv((X[g] / ef[g, None]).T @ (X[g] / ef[g, None])) * s2; fs = c[0] / c.sum(); print("%s %s n %d (first MJD %.1f) error scale %.2f: flat %.0f, quintic %.0f, Gaia-only lens prediction %.0f (draws median %.0f); amplitude relative to prediction %.3f +- %.3f" % (k, v["meta"]["filter"], g.sum(), x.mjd.min(), s2 ** .5, c0, quint, np.sum(z[g] ** 2) / s2, np.median(sh), fs, np.sqrt(cv[0, 0]) / c.sum()))
        n = pd.DataFrame(dict(t=t[g], m=-2.5e3 * np.log10(f[g] / c.sum()), b=np.round(t[g] * 365.25 / 3))).groupby("b").median(); ax.plot(n.t + 2017.5, n.m, "." , ms=4, color={"zg": "tab:green", "zr": "tab:red"}[v["meta"]["filter"]], label="ZTF " + v["meta"]["filter"][1] + " " + str(v["meta"]["fieldid"]), alpha=.7)
    ax.set_xlim(2014.5, 2021); ax.set_ylim(60, -580); ax.legend(fontsize=8); ax.set_ylabel("mmag"); plt.savefig("data/lensing/ztf_1823.png", dpi=90, bbox_inches="tight")
