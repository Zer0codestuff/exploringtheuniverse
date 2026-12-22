import os, sys, glob, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path[:0] = ["programs/dynamics", "."]
import cdnraw as C; from gdr4 import fit
b = C.load(510911618569239040); f = fit.linear(b, 2); p, v = f["p"], ("#257de0", "#191919", "#666666"); plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#9c9c9c", "axes.labelcolor": "#191919", "xtick.color": "#666666", "ytick.color": "#666666"})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw=dict(width_ratios=[1, 1.15]))
# normal points: remove parallax, position and the 2017.5 motion, then solve a 2D offset per time window
s, c = np.sin(b.th.values), np.cos(b.th.values); t = b.t.values; w = b.w.values - fit.design(b, 1) @ np.array([p[k] for k in ("ra", "dec", "plx", "pmra", "pmdec")]); r = f["res"]; e = np.hypot(b.s.values, .09)
ed = np.quantile(t, np.linspace(0, 1, 9)); ed[-1] += 1; T = []
for i in range(8):
    k = (t >= ed[i]) & (t < ed[i + 1]); A = np.c_[s[k], c[k]] / e[k, None]; q = np.linalg.lstsq(A, r[k] / e[k], rcond=None)[0]; Cc = np.sqrt(np.diag(np.linalg.inv(A.T @ A))); T.append([t[k].mean(), q[0] + .5 * p["accra"] * t[k].mean() ** 2, Cc[0]])
T = np.array(T); print(np.round(np.c_[T, (T[:, 1] - .5 * p["accra"] * T[:, 0] ** 2) / T[:, 2]], 2)); x = np.linspace(t.min(), t.max(), 200); a = ax[0]
a.axhline(0, color="#9c9c9c", lw=1); a.plot(2017.5 + x, .5 * p["accra"] * x ** 2, color=v[0], lw=2); a.errorbar(2017.5 + T[:, 0], T[:, 1], T[:, 2], fmt="o", ms=8, color=v[0], mec="white", mew=1.5, elinewidth=1.5)
a.text(2020.05, .06, "constant velocity (single star)", color=v[2], ha="right"); a.text(2017.5, -1.05, "acceleration\n$-0.51 \\pm 0.03$ mas/yr²", color=v[1], ha="center")
a.set_ylabel("RA offset from straight-line motion [mas]"); a.set_title("The star curves on the sky", loc="left", color=v[1], weight="bold"); a.set_ylim(-2.3, .45)
a = ax[1]; bins = np.logspace(-2.2, 1.2, 60)
for n, col, lab, lw in (("base2", v[0], "with the 1991 Tycho-2 position", 2.2), ("nt_b2*", v[2], "Gaia epochs only", 1.6)):
    d = np.concatenate([np.load(z)["dp"] for z in glob.glob(f"data/dynamics/hd7977_{n}.npz")]); h, _ = np.histogram(d, bins, density=False); h = h / h.max(); a.stairs(h, bins, color=col, lw=lw, fill=n == "base2", alpha=.9 if n == "base2" else 1, label=lab)
a.axvspan(.011, .064, color="#efefef", zorder=0); a.text(.0265, .9, "published before DR4\n0.011 to 0.064 pc", ha="center", va="top", color=v[1], fontsize=9)
a.plot([.62, .62], [0, 1.05], color=v[1], lw=1, ls="--"); a.text(.57, .72, "DR4 catalogue motion\nread at face value", ha="right", color=v[1], fontsize=9); a.text(1.85, .06, "1.8 pc", color="white", ha="center", weight="bold")
a.set_xscale("log"); a.set_xlim(.007, 15); a.set_ylim(0, 1.25); a.set_yticks([]); a.set_xticks([.01, .1, 1, 10], ["0.01", "0.1", "1", "10"]); a.set_xlabel("closest distance to the Sun, about 2.8 Myr ago [pc]"); a.set_ylabel("relative probability"); a.legend(frameon=False, loc="upper left", ncols=2, fontsize=9)
a.set_title("Systemic motion puts the flyby far away", loc="left", color=v[1], weight="bold")
for a in ax: a.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig("nodes/hd7977-no-close-flyby/figure1.png", dpi=170, facecolor="white")
