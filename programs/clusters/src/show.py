"""Residual plot of one star against the parallax-prior 5p fit: show.py id [P e]"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "programs/clusters/src"); import one, bhscan as B, fitlib as F
i = int(sys.argv[1]); s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); g = one.epochs([i]).sort_values("t"); D = s.D[i]; t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; pl = (1 / D + B.ZP, B.EPLX)
X = F.base(t, th, fw, 1); k, sc = B.robust(t, th, fw, y, se, lambda k: y - X @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, *pl)[1]); r = y - X @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, *pl)[1]
z = F.kfit(t[k], th[k], fw[k], y[k], w[k], *pl, [1, 2, 3, 4, 5, 7, 12, 25] if len(sys.argv) < 3 else [float(sys.argv[2])])
q = z["p"]; E = np.array([F.ecc_E(2 * np.pi * (u / z["P"] - z["ph"]), z["e"]) for u in t]); mod = X @ q[:5] + (np.cos(E) - z["e"]) * (q[5] * np.cos(th) + q[6] * np.sin(th)) + np.sqrt(1 - z["e"] ** 2) * np.sin(E) * (q[7] * np.cos(th) + q[8] * np.sin(th)); r2 = y - mod
c = np.where(g.bl, "r", np.where(g.mp, "orange", "k")); f, a = plt.subplots(3, 2, figsize=(13, 10)); T = t + 2017.5; ph = np.degrees(th) % 360
for ax, x, R, l in ((a[0, 0], T, r, "5p residual vs time"), (a[0, 1], ph, r, "5p residual vs scan angle"), (a[1, 0], T, r2, f"orbit residual P={z['P']:.2f} e={z['e']:.2f} a={z['a']:.2f}"), (a[1, 1], ph, r2, "orbit residual vs scan angle")):
    ax.errorbar(x, R, se, fmt="none", ecolor="0.8"); ax.scatter(x, R, c=c, s=12); ax.set_title(l); L = np.quantile(abs(r), .97) * 1.5; ax.set_ylim(-L, L); ax.axhline(0, lw=.5)
v = np.r_[0, np.cumsum(np.diff(t) > 20 / 365.25)]; 
for n, col, lab in ((np.sin(th), "C0", "RA"), (np.cos(th), "C1", "Dec")):          # local 2D offsets per visibility period
    pts = []
    for j in np.unique(v):
        m = (v == j) & k
        if m.sum() < 3: continue
        A = np.c_[np.sin(th[m]), np.cos(th[m])] / se[m][:, None]; N = A.T @ A + np.eye(2) / 25
        p = np.linalg.solve(N, A.T @ (r[m] / se[m])); C = np.linalg.inv(N); i0 = 0 if lab == "RA" else 1
        if C[i0, i0] < 1: pts.append((T[m].mean(), p[i0], np.sqrt(C[i0, i0])))
    pts = np.array(pts); a[2, 0].errorbar(pts[:, 0], pts[:, 1], pts[:, 2], fmt="o", color=col, label=lab, ms=4)
a[2, 0].legend(); a[2, 0].set_title("offset per visibility period"); a[2, 0].axhline(0, lw=.5); a[2, 1].scatter(g.ac, r, c=c, s=12); a[2, 1].set_title("5p residual vs across-scan position"); a[2, 1].set_ylim(-L, L)
f.suptitle(f"{i} {s.cluster[i]} G={s.phot_g_mean_mag[i]:.2f}  red blended, orange multi-peak"); f.tight_layout(); f.savefig(f"programs/clusters/fig/s{i}.png", dpi=70); print({k_: np.round(v_, 3) for k_, v_ in z.items()})
