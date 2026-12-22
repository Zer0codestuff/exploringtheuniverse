"""Kill test A1a: do the field binaries still pass the field cuts when parallax and proper motion come from the orbit fit instead of the single-star fit?
Free parallax everywhere. Kepler fit started at the detected period; for accelerations the 7-parameter solution is also tried. Catalogue values are corrected by (orbit fit - own single-star fit)."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, bhscan as B, compare as C
from concurrent.futures import ProcessPoolExecutor
def one(a):
    i, P0, g = a; g = g.sort_values("t"); t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; X = F.base(t, th, fw, 1); k = np.ones(len(t), bool)
    for _ in range(4):
        z = F.kfit(t[k], th[k], fw[k], y[k], w[k], 0., -1., [P0, P0 * 1.4, P0 * .75], pmax=40.); E = np.array([F.ecc_E(2 * np.pi * (u / z["P"] - z["ph"]), z["e"]) for u in t]); q = z["p"]; s = np.sqrt(1 - z["e"] ** 2)
        r = (y - X @ q[:5] - (np.cos(E) - z["e"]) * (q[5] * np.cos(th) + q[6] * np.sin(th)) - s * np.sin(E) * (q[7] * np.cos(th) + q[8] * np.sin(th))) / se; k2 = np.abs(r) < 4.5 * max(1, 1.4826 * np.median(np.abs(r)))
        if (k2 == k).all(): break
        k = k2
    c1, p1, _ = F.lin(t[k], th[k], fw[k], y[k], w[k], 1, 0., -1.); c2, p2, _ = F.lin(t[k], th[k], fw[k], y[k], w[k], 2, 0., -1.)
    M = np.hstack([X, ((np.cos(E) - z["e"]) * np.cos(th))[:, None], ((np.cos(E) - z["e"]) * np.sin(th))[:, None], (s * np.sin(E) * np.cos(th))[:, None], (s * np.sin(E) * np.sin(th))[:, None]])[k]; cv = np.linalg.pinv((M * w[k][:, None]).T @ M)
    # centre-of-mass motion of the Kepler fit: for P beyond the baseline the 5 linear terms stay well defined only through the orbit
    return dict(source_id=i, P=z["P"], e=z["e"], a=z["a"], c5=c1, c7=c2, ck=z["chi2"], plx5=p1[2], pmra5=p1[3], pmdec5=p1[4], plxk=q[2], pmrak=q[3], pmdeck=q[4], eplxk=np.sqrt(cv[2, 2]), epmk=np.sqrt((cv[3, 3] + cv[4, 4]) / 2), plx7=p2[2], pmra7=p2[3], pmdec7=p2[4])
if __name__ == "__main__":
    f = C.load()[1]; d = f[(f.kind == "data") & f.det].drop_duplicates("source_id").set_index("source_id"); ep = pd.concat([e[e.source_id.isin(d.index)] for e in map(pd.read_parquet, glob.glob("data/clusters/ep/field/*.parquet"))])
    with ProcessPoolExecutor(3) as ex: r = pd.DataFrame(ex.map(one, [(i, d.P[i], g) for i, g in ep.groupby("source_id")], chunksize=8)).set_index("source_id")
    s = pd.read_parquet("data/clusters/field_sel.parquet").set_index("source_id").loc[r.index]; r = r.join(s[["parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "vt"]]); r["Pdet"] = d.P; r.to_parquet("data/clusters/a1a.parquet")
    print("own single-star fit against catalogue parallax: median diff %.4f, scatter %.4f" % ((r.plx5 - r.parallax).median(), 1.4826 * (r.plx5 - r.parallax - (r.plx5 - r.parallax).median()).abs().median()))
    for n in ("k", "7"):
        p = r.parallax + r["plx" + n] - r.plx5; a, b = r.pmra + r["pmra" + n] - r.pmra5, r.pmdec + r["pmdec" + n] - r.pmdec5; D = 1 / (p + .035); vt = 4.7405 * D * np.hypot(a, b); MG = r.phot_g_mean_mag - 5 * np.log10(D.clip(.1) * 100)
        ok = (vt > 200) & (p > .03) & (p < .55) & (p / r.parallax_error > 7) & (MG < 2.5) & (MG > -3) & D.between(2.2, 9); r["vt" + n] = vt; print("fit", n, "still pass:", ok.sum(), "of", len(r), "| fail vt", (vt <= 200).sum(), "fail parallax S/N", (p / r.parallax_error <= 7).sum(), "| vt < 190:", (vt < 190).sum(), "vt<150:", (vt < 150).sum(), "| vt change median %.1f, 16-84%% %.1f %.1f km/s" % ((vt - r.vt).median(), *np.percentile(vt - r.vt, [16, 84])))
        for lo, hi in ((.3, .8), (.8, 1.3), (1.3, 2.2), (2.2, 4.5), (4.5, 13)): m = r.Pdet.between(lo, hi); print("   Pdet %.1f-%.1f: pass %d of %d, median |dplx| %.3f" % (lo, hi, ok[m].sum(), m.sum(), (p - r.parallax)[m].abs().median()))
    r.to_parquet("data/clusters/a1a.parquet")
