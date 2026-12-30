"""figure of the node open-cluster-tails-cannot-decide-gravity, from its tables"""
import sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = "nodes/open-cluster-tails-cannot-decide-gravity/"; sys.path.insert(0, H); import tails as T
C = pd.read_csv(H + "clusters.csv").set_index("cluster"); P = pd.read_csv(H + "fake_places.csv"); L = list(C.index); rng = np.random.default_rng(5); PG = {n: x.reset_index(drop=True) for n, x in P.groupby("cluster")}; cp = C[["comp_lead", "comp_trail"]].values; g = lambda v, w: C[["%s_%s_lead" % (v, w), "%s_%s_trail" % (v, w)]].values.astype(float)
size = np.maximum((g("main", "N") - g("main", "F")).sum(1), 1); Q = {0: [], 1: []}
for r in (0, 1):
    for _ in range(400):
        N, F = [], []
        for n, s in zip(L, size): f = PG[n].iloc[rng.integers(len(PG[n]))]; b = f[["main_F_lead", "main_F_trail"]].values.astype(float); N.append((f[["main_N_lead", "main_N_trail"]].values.astype(float) if r else rng.poisson(b)) + rng.poisson(f[["even_lead", "even_trail"]].values.astype(float) * s)); F.append(b)
        Q[r].append(T.quick(N, F, cp))
red, blue, grey = "#c0392b", "#2c6fbb", "#9aa5b1"; plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False}); fig, ax = plt.subplots(1, 2, figsize=(12, 4.7), gridspec_kw=dict(width_ratios=[1.12, 1], wspace=.2)); a = ax[0]
b = np.arange(-1.61, 1.62, .06); a.hist(Q[0], b, color=grey, alpha=.55, label="counting noise only"); a.hist(Q[1], b, histtype="step", color=blue, lw=2, label="real fields at places without the cluster"); y = a.get_ylim()[1] * 1.22; a.set_ylim(0, y)
for x, t, c, h in ((-.36, "measured,\nour centres", red, .78), (-.12, "measured,\nother centres", "#e08a2e", .62)): a.axvline(x, color=c, lw=2); a.text(x - .04, y * h, t, color=c, ha="right", va="top", bbox=dict(fc="w", ec="none", pad=1))
a.axvspan(np.log(1.5), np.log(2), color="#6c4a9e", alpha=.15, lw=0); a.text(np.log(1.5) - .0, y * .55, "published\nMilgrom\nmodels", color="#6c4a9e", va="top"); tk = [.25, .5, 1, 2, 4]; a.set_xticks(np.log(tk), [str(t) for t in tk]); a.set(xlim=(-1.6, 1.6), xlabel="leading / trailing stars, all twelve clusters", yticks=[], title="What an EVEN tail looks like when it is measured"); a.spines["left"].set_visible(False); a.legend(frameon=False, loc="upper left", fontsize=9, bbox_to_anchor=(-.02, 1.0))
a = ax[1]; n = ["Hyades", "Praesepe", "ComaBer", "NGC752", "COINGaia13"]; lab = ["Hyades", "Praesepe", "Coma Ber", "NGC 752", "COIN-\nGaia 13"]; X = np.arange(5)
pub = [[162 / 64, 234 / 184, 40 / 38], [87 / 140, 214 / 124], [133 / 111, 44 / 21, 8 / 5], [56 / 43], [222 / 77]]
for i, p in enumerate(pub): a.scatter([i - .22] * len(p), np.log(p), color=grey, s=42, label="published counts" if i == 0 else None, zorder=3)
e = lambda x, y: np.sqrt(1 / x + 1 / y); s = C.loc[n]; a.errorbar(X, np.log(s.sky_lead / s.sky_trail), e(s.sky_lead, s.sky_trail), fmt="o", color=blue, label="our tube, position and sky motion"); a.errorbar(X + .22, np.log(s.main_N_lead / s.main_N_trail), e(s.main_N_lead, s.main_N_trail), fmt="s", color=red, label="our tube, with the third speed"); a.axhline(0, color="k", lw=.8)
tk = [.1, .25, .5, 1, 2, 4]; a.set_yticks(np.log(tk), [str(t) for t in tk]); a.set_xticks(X, lab); a.set(ylabel="leading / trailing stars (field not subtracted)", ylim=(np.log(.05), np.log(9)), title="The five clusters of the claim"); a.legend(frameon=False, loc="lower left", fontsize=9); fig.savefig(H + "figure1.png", dpi=150, bbox_inches="tight")
