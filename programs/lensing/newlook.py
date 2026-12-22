"""Light curves (G, BP, RP) and point-lens fits of the survivors outside the DR4 microlensing table."""
import sys; sys.path[:0] = [".", "programs/lensing", "programs/allsky"]
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from gdr4 import epochs, tap
import ephem
IDS = [int(x) for x in sys.argv[1:]] or [5913863963069914368, 1823388856154896768, 4048964900863796992, 1784457073519965824, 1995583578305878528, 2934883545734923392, 5639688987654007808, 5860090560255130624]
F, ax = plt.subplots(len(IDS), 2, figsize=(15, 2.7 * len(IDS)), gridspec_kw=dict(width_ratios=[2, 1])); ax = np.atleast_2d(ax)
for a, s in zip(ax, IDS):
    p = epochs.load_phot(s); g = tap.tap(f"SELECT source_id,ra,dec FROM gaiadr4.gaia_source WHERE source_id={s}").iloc[0]; t, m = p.t.values, p.m.values * 1e3; m = m - np.median(m); e = np.hypot(p.e.values * 1e3, 1.5); E, N = ephem.factors(t * ephem.YR + ephem.TREF, g.ra, g.dec)
    def A(q): x, y = (t - q[0]) / np.exp(q[1]), q[2]; a1, a2 = x - q[3] * E - q[4] * N, y + q[4] * E - q[3] * N; u2 = a1 ** 2 + a2 ** 2; return (u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-12)
    def mod(q): f = 1 / (1 + np.exp(-q[6])); return q[5] - 2500 * np.log10(np.maximum(f * A(q) + 1 - f, 1e-3))
    best = None
    for t0 in np.r_[t[np.argsort(m)[:3]], np.linspace(-2.7, 2.4, 9)]:
        for lt in np.log([.05, .15, .5]):
            for u0 in (.4, 2.):
                try: r = least_squares(lambda q: (m - mod(q)) / e, [t0, lt, u0, 0, 0, 0, 2.], loss="soft_l1", bounds=([-3.5, -5, -8, -3, -3, -900, -5], [3.5, 1.5, 8, 3, 3, 900, 8]), max_nfev=80)
                except Exception: continue
                if best is None or r.cost < best.cost: best = r
    q = best.x; res = (m - mod(q)) / e; mad = lambda z: 1.4826 * np.median(np.abs(z - np.median(z))); pk = np.abs(t - q[0]) < 2 * np.exp(q[1]); print(s, "n %d  rms %.1f mmag  fit residual mad %.1f mmag, soft chi2 flat %.0f lens %.0f | t0 %.3f tE %.0f d u0 %.2f fs %.2f points within 2 tE %d" % (len(t), m.std(), mad(m - mod(q)), 2 * least_squares(lambda c: (m - c) / e, [0.], loss="soft_l1").cost, 2 * best.cost, q[0], 365.25 * np.exp(q[1]), q[2], 1 / (1 + np.exp(-q[6])), pk.sum()))
    a[0].errorbar(t + 2017.5, m, e, fmt="k.", ms=4, lw=.6); T = np.argsort(t); a[0].plot(t[T] + 2017.5, mod(q)[T], "r-", lw=.8); a[0].invert_yaxis(); a[0].set_title(str(s), fontsize=8, loc="left"); a[0].set_ylabel("G mmag")
    for c, k in (("bp", "b"), ("rp", "r")): v = p[c].values.astype(float) * 1e3; a[1].plot(t + 2017.5, v - np.nanmedian(v), k + ".", ms=3)
    y = np.nanpercentile(np.abs(np.r_[p.bp - p.bp.median(), p.rp - p.rp.median()].astype(float) * 1e3), 97); a[1].set_ylim(y * 1.3, -y * 1.3)
plt.tight_layout(); plt.savefig("data/lensing/newlook.png", dpi=75)
