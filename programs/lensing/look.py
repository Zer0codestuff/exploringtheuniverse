"""Diagnostic of one channel A star: look.py source_id [plot]. Joint fit parameters, residual tables near the event, catalogue row, neighbours."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import chan_a as c, cuts_a, store, lc, scan, joint, refine, ephem, glob
def get(sid):
    for f in glob.glob(R + "/data/lensing/ja20/*.parquet"):
        d = pd.read_parquet(f, filters=[("source_id", "==", sid)])
        if len(d): r = d.iloc[0]; break
    d, s = store.load(r.file); i = int(r.i); v, bad = c.star(d, i); tp, m = c.clean(*lc.get([sid])[sid], bad); return r, v, tp, m, s.ra0[i], s.dec0[i]
def model(r, v, tp, m, ra, de, s="p"):
    pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); sg = 1. if s == "p" else -1.; q = np.array([r[s + "_t0"], np.log(r[s + "_tE"]), r[s + "_u0"], r[s + "_phi"], np.log(r[s + "_piE"])]); dm = np.empty(len(tp)); joint.dmag(q, tp, pE, pN, dm)
    t, th, w, e, x, fw, a, b = v; S, C = np.sin(th), np.cos(th); D = np.empty(len(t)); z = np.empty(len(t)); refine.lens_vec(q, t, S, C, a, b, len(t), D, z); W = 1 / np.sqrt(e ** 2 * np.maximum(x, 1) + scan.FLOOR ** 2)
    X = np.array([S, C, fw, t * S, t * C]); p, r5, *_ = scan.solve(X, w, W, np.ones(len(t), bool), len(t), 5); XL = np.vstack([X, D]); k = np.ones(len(t), bool)
    for i in range(5): pl, rl = scan.solve(XL, w, W, k, len(t), 6); k = np.abs(rl) < 5
    return dict(dm=sg * dm + r[s + "_G0"], r5=r5 / W, rl=rl / W, e=1 / W, lens=w - (X.T @ pl[:5]), D=D * pl[5], p=pl)
if __name__ == "__main__":
    sid = int(sys.argv[1]); r, v, tp, m, ra, de = get(sid); s = "p" if r.p_c < r.m_c else "m"; o = model(r, v, tp, m, ra, de, s); print(r.to_string()); print("ra dec", ra, de)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    f, a = plt.subplots(3, 1, figsize=(11, 9), sharex=True); a[0].errorbar(tp, m, r[s + "_noise"], fmt=".k", ms=4, lw=.6); j = np.argsort(tp); a[0].plot(tp[j], o["dm"][j], "r.-", lw=.7, ms=3); a[0].invert_yaxis(); a[0].set_ylabel("G")
    a[1].errorbar(v[0], o["lens"], o["e"], fmt=".k", ms=4, lw=.6); a[1].plot(v[0], o["D"], "r+", ms=7); a[1].set_ylabel("along-scan excess [mas]"); a[2].errorbar(v[0], o["rl"], o["e"], fmt=".k", lw=.6); a[2].axhline(0, c="r"); a[2].set_ylabel("lens residual [mas]"); a[2].set_xlabel("yr from J2017.5")
    a[0].set_title(f"{sid} G={r.g:.2f} t0={r[s+'_t0']:.2f} tE={r[s+'_tE']:.2f} u0={r[s+'_u0']:.2f} thE={r[s+'_thE']:.2f} piE={r[s+'_piE']:.3f} k={r[s+'_k']:.2f}+-{r[s+'_ek']:.2f}"); plt.tight_layout(); plt.savefig(R + f"/data/lensing/plots/{sid}.png", dpi=80)
