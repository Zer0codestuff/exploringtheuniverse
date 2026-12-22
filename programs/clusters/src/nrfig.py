import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from scipy.stats import gamma
N = "nodes/nitrogen-rich-giants-two-origins/"; S = pd.read_csv(N + "stars.csv.gz"); plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}); BL, OR, GR = "#2a6fbb", "#d1602a", "0.55"
def r(m, samp=None):
    K = E = 0
    for t, s in S.groupby("sample"):
        if samp and t != samp: continue
        c = s[(s.n_rich == 0) & (s.ce_fe <= .3)]; q = s[(s.n_rich == 1) & m(s)]; K += q.det.sum(); E += q.exposure.sum() * (c.det.sum() - c.false.sum()) / c.exposure.sum()
    return K / E, gamma.ppf(.025, max(K, 1e-9)) / E, gamma.ppf(.975, K + 1) / E, K, E
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained"); a = ax[0]
G = [("rich in cerium", lambda s: s.ce_fe > .3, OR), ("normal cerium", lambda s: s.ce_fe <= .3, BL), ("normal cerium,\nhalo orbits", lambda s: (s.ce_fe <= .3) & (s.vphi < 100), BL)]
for i, (n, m, c) in enumerate(G):
    for dx, t, mk in ((-.2, "first", "o"), (0, "new", "s"), (.2, None, "D")): y, lo, hi, k, E = r(m, t); a.errorbar(i + dx, y, [[y - lo], [hi - y]], fmt=mk, color=c, ms=8 if t is None else 6, mfc=c if t is None else "white", capsize=3); a.text(i + dx, hi * 1.08, f"{k}/{E:.0f}", ha="center", fontsize=8, color=c)
for mk, l, f in (("o", "first sample", "white"), ("s", "new sample, predicted before", "white"), ("D", "both", "k")): a.plot([], [], mk, color="k", mfc=f, label=l)
a.axhline(1, color=GR, lw=1); a.text(-.45, 1.04, "normal giants", ha="left", color="0.35", fontsize=9); a.axhspan(.13, .20, color="0.85", lw=0); a.text(-.45, .137, "globular clusters", ha="left", color="0.35", fontsize=9); a.set(yscale="log", ylim=(.08, 8), xlim=(-.5, 2.65), xticks=range(3), xticklabels=[g[0] for g in G], ylabel="pairs found / pairs expected for normal giants", title="Nitrogen-rich giants: many pairs or few"); a.set_yticks([.1, .2, .5, 1, 2, 5], ["0.1", "0.2", "0.5", "1", "2", "5"]); a.minorticks_off(); a.legend(frameon=False, fontsize=9, loc="upper right")
a = ax[1]; b = [-1.2, -.3, 0, .3, .6, 1.8]; x = np.arange(5)
for n, c, dx, l in ((1, BL, -.08, "nitrogen-rich"), (0, GR, .08, "normal nitrogen")):
    q = S[S.n_rich == n]; g = q.groupby(pd.cut(q.ce_fe, b)); k, E = g.det.sum().values, g.exposure.sum().values; y = 100 * k / E; a.errorbar(x + dx, y, [y - 100 * gamma.ppf(.16, np.maximum(k, 1e-9)) / E, 100 * gamma.ppf(.84, k + 1) / E - y], fmt="o", color=c, ms=7, capsize=3, label=l)
a.set(xticks=x, xticklabels=["below -0.3", "-0.3 to 0", "0 to 0.3", "0.3 to 0.6", "above 0.6"], xlabel="cerium against iron, [Ce/Fe]", ylabel="pairs per 100 stars and decade of period", ylim=(0, None), title="Cerium separates the two kinds"); a.legend(frameon=False, loc="upper left"); fig.savefig(N + "figure1.png", dpi=150)
