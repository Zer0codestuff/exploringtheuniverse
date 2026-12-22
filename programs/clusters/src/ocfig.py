"""Figure of nodes/open-clusters-keep-their-star-pairs (reads the node tables only)"""
import sys, io, contextlib, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.argv = ["verify.py"]; O_ = "nodes/open-clusters-keep-their-star-pairs/"; src = open(O_ + "verify.py").read().split("print(\"1. open")[0].replace("os.path.abspath(__file__)", "'" + O_ + "x'").replace("os.path.dirname('" + O_ + "x')", "'" + O_ + "'"); exec(src)
V = pd.read_csv(O_ + "survival.csv"); exec("trel" + open(O_ + "verify.py").read().split("; trel")[1].split("for v in (10, 20, 40)")[0])
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}); BL, OR, GR = "#2a6fbb", "#d1602a", "0.45"; fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), layout="constrained"); x = np.geomspace(.02, 8, 900); y = np.linspace(1e-4, 3, 3001)
def iv(L, x): L = np.array([L(v) for v in x]); L -= L.max(); k = x[L > -.5]; return x[L.argmax()], k[0], k[-1], x[L > -1.92][-1]
def pt(a, X, r, w, col, mk="o", lab=None):
    if r[0] < .02: a.annotate("", (X, .022), (X, r[3]), arrowprops=dict(arrowstyle="->", color=col, lw=1.2)); a.plot(X, r[3], marker="_", color=col, ms=9); return
    a.errorbar(X, r[0], [[r[0] - r[1]], [r[2] - r[0]]], xerr=None if w is None else [[X - w[0]], [w[1] - X]], fmt=mk, color=col, ms=6, capsize=0, lw=1.3, label=lab)
def bins(a, key, eo, eg):
    for i, (l, h) in enumerate(zip(eo[:-1], eo[1:])):
        o = O[O[key].between(l, h)]
        if len(o): pt(a, np.sqrt(l * h), iv(lambda v: lnl(v, o), x), (l, h), BL, lab="open clusters" if i == 0 else None)
    z = G[G.name != "NGC_6838"]
    for i, (l, h) in enumerate(zip(eg[:-1], eg[1:])): g = z[z[key].between(l, h)]; pt(a, np.sqrt(l * h), iv(lambda v: lng(v, g), y), (l, h), OR, lab="globular clusters" if i == 0 else None)
    m = G[G.name == "NGC_6838"]; pt(a, m[key].iloc[0], iv(lambda v: lng(v, m), y), None, OR, "D", "M71 (globular)")
bins(ax[0], "density", [.02, .1, .3, 1, 3, 10, 30], [5, 30, 60, 200, 400, 900, 1e4]); bins(ax[1], "initial_mass", [100, 300, 1e3, 3e3, 1e4, 3e4, 1.3e5], [2e5, 3.5e5, 6e5, 1e6, 1.5e6, 1e7])
M = np.geomspace(300, 1e7, 200);
C = [L * (f + (1 - f) * left(M, 12e9, s, c)) for s, L, f, c in ((1.56, 1.28, .09, "left_10kms"), (1.38, 1.28, .08, "left_20kms"), (1.16, 1.28, .08, "left_40kms"))]; ax[1].fill_between(M, np.min(C, 0), np.max(C, 0), color="0.8", lw=0, label="pairs broken up in a dense birth cluster (model)")
for a in ax[:2]: a.axhline(1, color=GR, lw=.8, ls=":"); a.set(xscale="log", yscale="log", ylim=(.02, 3)); a.set_yticks([.03, .1, .3, 1, 2], ["0.03", "0.1", "0.3", "1", "2"]); a.minorticks_off()
ax[0].set(xlabel="density today [solar masses per cubic parsec]", ylabel="companion rate relative to field stars", title="At the same density today, two different answers"); ax[1].set(xlabel="mass at birth, estimated [solar masses]", title="Orbits of 0.4 to 30 years against mass at birth"); ax[0].legend(frameon=False, loc="lower left"); h, l = ax[1].get_legend_handles_labels(); ax[1].legend(h[:1], l[:1], frameon=False, loc="lower left"); Y = pd.read_csv(O_ + "photometric_fractions.csv"); q = Y[Y.f_core_to_half_mass > 0]
for z, c, l in ((q[q.young == 0], OR, "old globular clusters"), (q[q.young == 1], "0.6", "four younger ones")): ax[2].errorbar(z.birth_mass, z.f_core_to_half_mass, z.e1, fmt="o", color=c, ms=5, lw=1, label=l)
m = q[q.name == "NGC_6838"]; ax[2].plot(m.birth_mass, m.f_core_to_half_mass, "D", color=OR, ms=9, mec="k", mew=.8, label="M71"); x3 = np.geomspace(1e4, 1e7, 50); ax[2].plot(x3, 10 ** (-1.5 - .46 * (np.log10(x3) - 5.7)), color=GR, lw=1, ls="--")
ax[2].set(xscale="log", yscale="log", ylim=(.004, .7), xlim=(1e4, 1e7), xlabel="mass at birth, estimated [solar masses]", ylabel="share of pairs with a mass ratio above 0.5", title="Independent: photometric pairs, Milone et al. 2012"); ax[2].set_yticks([.01, .03, .1, .3], ["1%", "3%", "10%", "30%"]); ax[2].minorticks_off(); ax[2].legend(frameon=False, loc="lower left"); fig.savefig(O_ + "figure1.png", dpi=150)
