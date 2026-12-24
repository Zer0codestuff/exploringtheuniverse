"""Round 10: extra scatter in repeated DESI DR1 speeds of very metal-poor stars, against time apart; and the C-19 stars themselves."""
import sys, glob, numpy as np, pandas as pd; from scipy.optimize import minimize
O = "data/clusters/r11/"; d = pd.concat([pd.read_parquet(f) for f in glob.glob(O + "desiexp/*.parquet")]); c = pd.read_parquet(O + "c19.parquet").drop_duplicates("TARGETID").set_index("TARGETID")
e = pd.read_parquet(O + "expid.parquet") if glob.glob(O + "expid.parquet") else None; q = d[(d.RVS_WARN == 0) & (d.RR_SPECTYPE.str.strip() == "STAR") & (d.VRAD_ERR < 12)] if d.RR_SPECTYPE.dtype != object or True else d
m = q[q.TARGETID.isin(c.index)].merge(c[["VRAD", "VRAD_ERR", "stream_prob", "phi1", "GAIA_SOURCE_ID"]], left_on="TARGETID", right_index=True, suffixes=("", "_2")); print("C-19 stars in single exposures:", m.TARGETID.nunique()); g = m.sort_values(["phi1", "EXPID"]); print(g[["GAIA_SOURCE_ID", "phi1", "stream_prob", "pp", "EXPID", "VRAD", "VRAD_ERR", "VRAD_2", "VRAD_ERR_2", "SN_R"]].round(2).to_string())
def fit(z, e2, lab):
    nl = lambda p: -np.log(.995 * ((1 - 1 / (1 + np.exp(-p[1]))) * G(z, np.sqrt(e2 * np.exp(2 * p[3]) + 2 * np.exp(2 * p[0]))) + 1 / (1 + np.exp(-p[1])) * G(z, np.sqrt(e2 * np.exp(2 * p[3]) + 2 * np.exp(2 * p[0]) + 2 * np.exp(2 * p[2])))) + .005 / 400).sum() + .5 * ((p[2] - 2) / .7)**2 + .5 * (p[3] / .3)**2
    r = min((minimize(nl, [l, -2, 2, 0], method="Nelder-Mead", options=dict(maxiter=5000, maxfev=5000)) for l in (-1, .5)), key=lambda r: r.fun); p = r.x; return len(z), np.exp(p[0]), 1 / (1 + np.exp(-p[1])), np.exp(p[2])
G = lambda z, s: np.exp(-.5 * (z / s)**2) / s / 2.5066
if __name__ == "__main__":
    q = q[(q.REF_ID > 0) & (q.VRAD_ERR < 4)].copy(); rng = np.random.default_rng(1)
    for lab, k in (("[Fe/H] < -2.7, all", q.FEH < -2.7), ("[Fe/H] < -2.7, giants (log g < 3.5)", (q.FEH < -2.7) & (q.LOGG < 3.5)), ("[Fe/H] < -2.7, log g > 3.5", (q.FEH < -2.7) & (q.LOGG > 3.5)), ("[Fe/H] -2.7 to -2.2, giants", (q.FEH > -2.7) & (q.LOGG < 3.5)), ("[Fe/H] -2.7 to -2.2, log g > 3.5", (q.FEH > -2.7) & (q.LOGG > 3.5))):
        s = q[k].sort_values(["TARGETID", "EXPID"]); f, l = s.groupby("TARGETID").first(), s.groupby("TARGETID").last(); g = l.EXPID - f.EXPID
        for a, b in ((0, 30), (30, 2000), (2000, 10**7)):
            w = (g > a) & (g <= b); z = (l.VRAD - f.VRAD)[w].values; e2 = (l.VRAD_ERR**2 + f.VRAD_ERR**2)[w].values
            if len(z) < 60: print(lab, a, b, "only", len(z)); continue
            B = np.array([fit(z[i], e2[i], "")[1:] for i in (rng.integers(0, len(z), len(z)) for _ in range(20))]).std(0); r = fit(z, e2, ""); print("%-38s exposures apart %5d to %8d: n %5d floor %.2f, pairs %.3f +- %.3f of %.1f +- %.1f km/s" % (lab, a, b, r[0], r[1], r[2], B[1], r[3], B[2]), flush=True)
