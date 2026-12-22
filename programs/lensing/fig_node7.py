"""Figure of the node position-led-microlensing-dr4: light curves (Gaia and ground) and position shifts of the eight stars."""
import sys, os; N = "nodes/position-led-microlensing-dr4/"; sys.path.insert(0, N); sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, verify as V
from scipy.optimize import least_squares
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False}); F, ax = plt.subplots(len(V.START), 2, figsize=(12, 2.2 * len(V.START)), sharex=True, gridspec_kw=dict(hspace=.32, wspace=.16)); INK, SEC, BL, OR = "#222222", "#777777", "#2a78d6", "#eb6834"
for (l, r_), s in zip(ax, V.START):
    a, g, z = (d[d.source_id == s] for d in (V.a_, V.g_, V.z_)); t, S, C, w, e = a.t.values, np.sin(a.scan_angle.values), np.cos(a.scan_angle.values), a.w.values, a.sigma.values; X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]); G = 1e3 * (g.mag.median() - g.mag.values); eg = 1e3 * g.err.values; tg, E, Nn = g.t.values, g.pE.values, g.pN.values; ok = np.ones(len(G), bool)
    def sh(q): x, y = V.u(q, t, a.pE.values, a.pN.values); return (S * x + C * y) / (x * x + y * y + 2)
    def lin(c): X = np.column_stack([X5, c]) / e[:, None]; b = np.linalg.lstsq(X, w / e, rcond=None)[0]; return w / e - X @ b, b
    def ph(q): y = G - V.mag(q, tg, E, Nn); b = np.average(y[ok], weights=eg[ok] ** -2); return (y - b) / eg, b
    q0 = V.START[s]; best = None
    for it in range(2):
        for sg in (1, -1):
            for h in np.arange(0, 6.2, .785):
                r = least_squares(lambda q: np.concatenate([lin(sh(q))[0] if lin(sh(q))[1][-1] > 0 else w / e, np.clip(ph(q)[0], -30, 30) * ok]), [q0[0], np.log(q0[1]), sg * q0[2], q0[3] * np.sin(h), q0[3] * np.cos(h)], x_scale=[.02, .1, .1, .1, .1], bounds=([-3.2, np.log(.01), -8, -3, -3], [2.8, 1.1, 8, 3, 3]), max_nfev=60)
                if lin(sh(r.x))[1][-1] > 0 and (best is None or r.cost < best.cost): best = r
        if it == 0: ok = np.abs(ph(best.x)[0]) < 5; q1 = best.x; best = None
    q = best.x; b = ph(q)[1]; T = np.linspace(-2.95, 3.4, 3000); m = V.mag(q, T, *V.sun(T, *V.POS[s])); pk = m.max(); l.plot(T + 2017.5, m, "-", c=INK, lw=.9, zorder=3, label="lens fitted to Gaia only")
    x = z[(z.t < 3.4)].copy(); sr = V.s_[V.s_.source_id == s].set_index("series").share; use = {1823388856154896768: ["ZTF g", "ZTF r"], 5913863963069914368: ["ASAS-SN V"], 4048964900863796992: [], 1784457073519965824: ["ASAS-SN V"], 1995583578305878528: ["ZTF g", "ZTF r"], 2934883545734923392: [], 6054502667204629760: [], 4092881048951298048: ["ZTF g", "ZTF r"]}[s]; x = x[x.series.isin(use)]
    if len(x):
        for cm in x.groupby(["series", "camera"]).groups: k = (x.series == cm[0]) & (x.camera == cm[1]); f = V.mag(q, x.t[k].values, *V.sun(x.t[k].values, *V.POS[s])); lo = sr[cm[0]]; ff = 2500 * np.log10(lo * (10 ** (f / 2500) - 1) + 1); x.loc[k, "y"] = -(x.star[k] - np.nanmedian(x.star[k] + ff)); x.loc[k, "y"] = 2500 * np.log10(np.maximum((10 ** (x.y[k] / 2500) - 1) / lo + 1, .2))
        W = .03 if pk > 100 else .1; n = x.assign(b=np.round(x.t / W)).groupby("b").agg(t=("t", "mean"), y=("y", "mean"), e=("y", "sem"), n=("y", "size")); n = n[n.n > (2 if pk > 100 else 8)]; l.errorbar(n.t + 2017.5, n.y, n.e, fmt="s", c=OR, ms=3.2, lw=.8, zorder=2, label=" and ".join(use) + ", binned (not fitted)")
    l.errorbar(tg[ok] + 2017.5, (G - b)[ok], eg[ok], fmt="o", c=BL, ms=3, lw=.6, zorder=4, label="Gaia G"); top = pk * 1.25 + 3; l.set_ylim(-max(.35 * pk, 5), top); l.set_title(f"{s}   G = {g.mag.median():.1f}", loc="left", fontsize=9, color=INK); l.legend(fontsize=7, frameon=False, loc="upper left" if q[0] > -.2 else "upper right"); l.set_ylabel("brighter by (mmag)")
    c = lin(sh(q))[1]; res = w - X5 @ c[:5]; mod = c[-1] * sh(q); r_.axhline(0, c=SEC, lw=.6); r_.vlines(t + 2017.5, res, mod, color="#cccccc", lw=.8); r_.errorbar(t + 2017.5, res, e, fmt="o", c=BL, ms=3, lw=.6); r_.plot(t + 2017.5, mod, "x", c=INK, ms=4, mew=1); r_.set_ylabel("shift along scan (mas)"); r_.set_title("Einstein radius %.2f mas" % c[-1], loc="left", fontsize=9, color=INK); lim = 1.25 * np.abs(np.r_[res, mod]).max(); r_.set_ylim(-lim, lim)
ax[0, 1].plot([], [], "o", c=BL, ms=3, label="Gaia visit"); ax[0, 1].plot([], [], "x", c=INK, ms=4, label="lens model"); ax[0, 1].legend(fontsize=7, frameon=False); ax[-1, 0].set_xlim(2014.4, 2021)
plt.savefig(N + "figure1.png", dpi=130, bbox_inches="tight", facecolor="white")
